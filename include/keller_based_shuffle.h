/*
 * Keller-based shuffle protocols. The semi-honest path is the linear-online
 * shuffle. The malicious path implements Algorithms 3–5 of
 * "Free Linear Online Phase for Secure Multiparty Shuffle".
 *
 * Offline: sample per-party masks and Keller permutations, then open z_i to P_i.
 * Online: run the linear chain y_i = pi_i(z_i + y_{i-1}) in the clear.
 */

#pragma once

#include <algorithm>
#include <limits>
#include <map>
#include <numeric>
#include <queue>
#include <utility>
#include <vector>

#include "keller_shuffle.h"
#include "mpc_communicator.h"
#include "mpc_global.h"
#include "mpc_manifest.h"
#include "polynomial.h"
#include "vectors.h"

template <typename mpc_int>
struct keller_based_shuffle_handle {
	int sz = 0;
	int len = 0;
	bool malicious = false;
	mpc_int beta;
	vectors<mpc_int> r1;
	vectors<mpc_int> beta_r1;
	vectors<mpc_int> r1_prime;
	vectors<mpc_int> pi_last_r_last;
	vectors<mpc_int> pi_last_rprime_last;
	vectors<mpc_int> local_z;
	vectors<mpc_int> local_z2;
	std::vector<int> local_perm;
	std::vector<int> participants;
	// Slot i holds shares of the private challenge and mask digest for rank i+1.
	std::vector<mpc_int> c;
	std::vector<mpc_int> d;
	bool has_local_z = false;

	bool valid() const {
		if (sz <= 0 || len <= 0 || participants.empty()
			|| r1.size() == 0 || pi_last_r_last.size() == 0) {
			return false;
		}
		if (!malicious) return true;
		return beta_r1.size() > 0 && r1_prime.size() > 0
			&& pi_last_rprime_last.size() > 0
			&& c.size() + 1 == participants.size() && d.size() == c.size();
	}
};

namespace keller_based_shuffle_detail {
	template <typename mpc_int>
	using pool_key = std::pair<int, int>;  // (sz, len)

	template <typename mpc_int>
	std::map<mpc_comm<mpc_int>*, std::map<pool_key<mpc_int>,
		std::queue<keller_based_shuffle_handle<mpc_int>>>>& get_pool_map() {
		static std::map<mpc_comm<mpc_int>*, std::map<pool_key<mpc_int>,
			std::queue<keller_based_shuffle_handle<mpc_int>>>> pool;
		return pool;
	}

	template <typename mpc_int>
	std::map<pool_key<mpc_int>, std::queue<keller_based_shuffle_handle<mpc_int>>>&
	get_pool(mpc_comm<mpc_int>* com) {
		return get_pool_map<mpc_int>()[com];
	}

	inline std::vector<int> majority_participants(int n) {
		std::vector<int> participants;
		const int majority = n / 2 + 1;
		participants.reserve(majority);
		for (int i = 0; i != majority; ++i) participants.push_back(i);
		return participants;
	}

	inline int participant_index(const std::vector<int>& participants, int party) {
		for (size_t idx = 0; idx != participants.size(); ++idx) {
			if (participants[idx] == party) return static_cast<int>(idx);
		}
		return -1;
	}

	template <typename mpc_int>
	void apply_public_perm_in_place(vectors<mpc_int>& val, const std::vector<int>& perm) {
		if (val.num != perm.size()) {
			throw std::runtime_error("keller_based_shuffle: permutation size mismatch");
		}
		vectors<mpc_int> tmp(val);
		for (size_t row = 0; row != val.num; ++row) {
			for (size_t col = 0; col != val.len; ++col) {
				val[row][col] = tmp[perm[row]][col];
			}
		}
	}

	template <typename mpc_int>
	std::vector<mpc_int> compute_power_table_parallel(
		mpc_comm<mpc_int>& com, const mpc_int& c, size_t count) {
		std::vector<mpc_int> powers(count, mpc_int(1));
		if (count <= 1) return powers;
		powers[1] = c;
		// From c^1,...,c^j, compute c^(j+1),...,c^(2j) in one batch.
		for (size_t highest = 1; highest < count - 1;) {
			const size_t batch = std::min(highest, count - 1 - highest);
			std::vector<mpc_int> factor(batch, powers[highest]);
			com.mul(factor.data(), powers.data() + 1, powers.data() + highest + 1, batch);
			highest += batch;
		}
		return powers;
	}

	template <typename mpc_int>
	void instantiate_semi_honest_resources(mpc_comm<mpc_int>& com,
		keller_based_shuffle_handle<mpc_int>& h,
		const keller_shuffle_handle<mpc_int>& perm_handle) {
		const int n = com.n;
		const int sz = h.sz;
		const int len = h.len;
		const size_t total = static_cast<size_t>(sz) * len;
		const std::vector<int>& participants = h.participants;
		const int k = static_cast<int>(participants.size());
		std::vector<vectors<mpc_int>> r(k), pi_r(k);
		mpc_manifest<mpc_int> saved_perm_stage = *com.runtime_mani;
		mpc_manifest<mpc_int> parallel_perm_stage(com.security());
		for (int idx = 0; idx != k; ++idx) {
			com.clear_run_mani();
			r[idx].init(sz, len);
			pi_r[idx].init(sz, len);
			com.fetch_rand(total, r[idx].data());
			for (size_t pos = 0; pos != total; ++pos) {
				pi_r[idx].at(pos) = r[idx].at(pos);
			}
			keller_shuffle_detail::keller_permute_row_online(
				com, pi_r[idx], perm_handle.perm_precomputed[idx]);
			parallel_perm_stage.parallel(*com.runtime_mani);
		}
		*com.runtime_mani = saved_perm_stage;
		com.runtime_mani->sum_up(parallel_perm_stage);

		h.r1 = r[0];
		h.pi_last_r_last = pi_r[k - 1];
		mpc_manifest<mpc_int> saved_open_stage = *com.runtime_mani;
		mpc_manifest<mpc_int> parallel_open_stage(com.security());
		for (int idx = 1; idx != k; ++idx) {
			const int party = participants[idx];
			com.clear_run_mani();
			vectors<mpc_int> z_i(sz, len);
			for (size_t pos = 0; pos != total; ++pos) {
				z_i.at(pos) = pi_r[idx - 1].at(pos) - r[idx].at(pos);
			}
			com.recon_for(party, z_i.data(), total);
			if (com.me == party) {
				h.local_z = z_i;
				h.has_local_z = true;
			}
			parallel_open_stage.parallel(*com.runtime_mani);
		}
		*com.runtime_mani = saved_open_stage;
		com.runtime_mani->sum_up(parallel_open_stage);
	}

	template <typename mpc_int>
	void instantiate_malicious_resources(mpc_comm<mpc_int>& com,
		keller_based_shuffle_handle<mpc_int>& h,
		const keller_shuffle_handle<mpc_int>& perm_handle) {
		const int sz = h.sz;
		const int len = h.len;
		const size_t total = static_cast<size_t>(sz) * len;
		h.malicious = true;
		h.beta = com.fetch_rand();

		const std::vector<int>& participants = h.participants;
		const int k = static_cast<int>(participants.size());
		std::vector<vectors<mpc_int>> r(k), rprime(k), pi_r(k), pi_rprime(k);
		mpc_manifest<mpc_int> saved_first_stage = *com.runtime_mani;
		mpc_manifest<mpc_int> parallel_first_stage(com.security());
		for (int idx = 0; idx != k; ++idx) {
			com.clear_run_mani();
			r[idx].init(sz, len);
			rprime[idx].init(sz, len);
			pi_r[idx].init(sz, len);
			pi_rprime[idx].init(sz, len);
			com.fetch_rand(total, r[idx].data());
			com.fetch_rand(total, rprime[idx].data());

			mpc_manifest<mpc_int> saved_party_stage = *com.runtime_mani;
			mpc_manifest<mpc_int> parallel_party_stage(com.security());

			com.clear_run_mani();
			if (idx == 0) {
				std::vector<mpc_int> beta_vec(total, h.beta);
				h.beta_r1.init(sz, len);
				com.mul(r[0].data(), beta_vec.data(), h.beta_r1.data(), total);
				parallel_party_stage.parallel(*com.runtime_mani);
			}

			com.clear_run_mani();
			vectors<mpc_int> paired(sz, 2 * len);
			for (int row = 0; row != sz; ++row) {
				for (int col = 0; col != len; ++col) {
					const size_t pos = static_cast<size_t>(row) * len + col;
					paired[row][col] = r[idx].at(pos);
					paired[row][len + col] = rprime[idx].at(pos);
				}
			}
			if (sz > 1) {
				keller_shuffle_detail::keller_permute_row_online(
					com, paired, perm_handle.perm_precomputed[idx]);
			}
			for (int row = 0; row != sz; ++row) {
				for (int col = 0; col != len; ++col) {
					const size_t pos = static_cast<size_t>(row) * len + col;
					pi_r[idx].at(pos) = paired[row][col];
					pi_rprime[idx].at(pos) = paired[row][len + col];
				}
			}
			parallel_party_stage.parallel(*com.runtime_mani);

			*com.runtime_mani = saved_party_stage;
			com.runtime_mani->sum_up(parallel_party_stage);
			parallel_first_stage.parallel(*com.runtime_mani);
		}
		*com.runtime_mani = saved_first_stage;
		com.runtime_mani->sum_up(parallel_first_stage);

		h.r1 = r[0];
		h.r1_prime = rprime[0];
		h.pi_last_r_last = pi_r[k - 1];
		h.pi_last_rprime_last = pi_rprime[k - 1];
		h.c.resize(k - 1);
		h.d.resize(k - 1);
		const size_t pair_size = 2 * total;
		std::vector<mpc_int> mask_pairs((k - 1) * pair_size);

		mpc_manifest<mpc_int> saved_link_stage = *com.runtime_mani;
		mpc_manifest<mpc_int> parallel_link_stage(com.security());
		for (int idx = 1; idx != k; ++idx) {
			com.clear_run_mani();
			const size_t link = idx - 1;
			mpc_int* z1 = mask_pairs.data() + link * pair_size;
			mpc_int* z2 = z1 + total;
			for (size_t pos = 0; pos != total; ++pos) {
				z1[pos] = pi_r[idx - 1].at(pos) - r[idx].at(pos);
			}

			mpc_manifest<mpc_int> saved_party_stage = *com.runtime_mani;
			mpc_manifest<mpc_int> parallel_party_stage(com.security());

			com.clear_run_mani();
			std::vector<mpc_int> beta_vec(total, h.beta);
			com.mul(z1, beta_vec.data(), z2, total);
			for (size_t pos = 0; pos != total; ++pos) {
				z2[pos] += pi_rprime[idx - 1].at(pos) - rprime[idx].at(pos);
			}
			parallel_party_stage.parallel(*com.runtime_mani);

			com.clear_run_mani();
			// Rows stay together under permutation. Each field element gets its own
			// exponent (row * len + column) in the verification polynomial.
			h.c[link] = com.fetch_rand();
			const auto powers = compute_power_table_parallel(com, h.c[link], total);
			std::vector<mpc_int> products(total);
			com.mul(powers.data(), pi_rprime[idx - 1].data(), products.data(), total);
			h.d[link] = std::accumulate(products.begin(), products.end(), mpc_int(0));
			parallel_party_stage.parallel(*com.runtime_mani);

			*com.runtime_mani = saved_party_stage;
			com.runtime_mani->sum_up(parallel_party_stage);
			parallel_link_stage.parallel(*com.runtime_mani);
		}
		*com.runtime_mani = saved_link_stage;
		com.runtime_mani->sum_up(parallel_link_stage);

		// Algorithm 4 opens the mask pairs after all correlations are fixed.
		const auto local_masks = com.recon_for_each_malicious(1, mask_pairs, pair_size);
		if (!local_masks.empty()) {
			h.local_z.init(sz, len);
			h.local_z2.init(sz, len);
			std::copy_n(local_masks.data(), total, h.local_z.data());
			std::copy_n(local_masks.data() + total, total, h.local_z2.data());
			h.has_local_z = true;
		}
	}

	// Algorithm 3. The last pair has already been broadcast. Each other pair
	// stays with the rank that received it until it is compressed locally.
	template <typename mpc_int>
	void verify_malicious(mpc_comm<mpc_int>& com, const keller_based_shuffle_handle<mpc_int>& h,
		const std::vector<mpc_int>& received, const std::vector<mpc_int>& final_pair) {
		const size_t total = h.r1.size();
		const int k = static_cast<int>(h.participants.size());
		const auto local_challenge = com.recon_for_each_malicious(1, h.c, 1);
		mpc_int local_digest[2]{};
		if (!local_challenge.empty()) {
			const mpc_int& c = local_challenge.front();
			for (size_t j = total; j > 0; --j) {
				local_digest[0] = local_digest[0] * c + received[j - 1];
				local_digest[1] = local_digest[1] * c + received[total + j - 1];
			}
		}
		std::vector<int> counts(com.n, 0);
		std::fill(counts.begin() + 1, counts.begin() + k, 2);
		const auto digests = com.broadcast_fields(local_digest, counts);

		polynomial<mpc_int> residuals(k - 1);
		for (int receiver = 1; receiver < k; ++receiver) {
			const size_t offset = 2 * static_cast<size_t>(receiver - 1);
			residuals[receiver - 1] = h.beta * digests[offset] - digests[offset + 1] - h.d[receiver - 1];
		}
		// All verifier broadcasts are fixed before the public challenges open.
		mpc_int e = com.fetch_rand();
		com.recon(e);
		mpc_int& last = residuals[k - 1];
		for (size_t j = total; j > 0; --j) {
			const size_t pos = j - 1;
			last = last * e + h.beta * final_pair[pos] - final_pair[total + pos]
				- h.pi_last_rprime_last.at(pos);
		}
		mpc_int rho = com.fetch_rand();
		com.recon(rho);
		const mpc_int gamma = com.fetch_rand();
		mpc_int f = com.mul(gamma, residuals(rho));
		com.recon(f);
		if (f.nonzero()) throw std::runtime_error("malicious shuffle verification failed");
	}
}

template <typename mpc_int>
inline void clear_keller_based_shuffle_resources(mpc_comm<mpc_int>* com) {
	keller_based_shuffle_detail::get_pool_map<mpc_int>().erase(com);
}

template <typename mpc_int>
inline void instantiate_keller_based_shuffle_resources(mpc_comm<mpc_int>& com,
	const keller_based_shuffle_descriptor& d) {
	const int n = com.n;
	const int sz = d.sz;
	const int len = d.len > 0 ? d.len : 1;
	if (len <= 0) {
		throw std::runtime_error("keller_based_shuffle: len must be positive");
	}

	keller_based_shuffle_handle<mpc_int> h{};
	h.sz = sz;
	h.len = len;
	h.participants = keller_based_shuffle_detail::majority_participants(n);
	keller_shuffle_handle<mpc_int> perm_handle;
	if (com.is_malicious() && sz == 1) {
		if (com.me < static_cast<int>(h.participants.size())) h.local_perm = {0};
	} else {
		perm_handle = instantiate_keller_shuffle_handle(com, sz, len, h.participants);
		h.local_perm = perm_handle.local_perm;
	}
	if (com.is_malicious()) {
		keller_based_shuffle_detail::instantiate_malicious_resources(com, h, perm_handle);
	} else {
		keller_based_shuffle_detail::instantiate_semi_honest_resources(com, h, perm_handle);
	}

	auto& pool = keller_based_shuffle_detail::get_pool<mpc_int>(&com);
	pool[std::make_pair(sz, len)].push(std::move(h));
}

template <typename mpc_int>
inline void keller_based_shuffle_off(mpc_comm<mpc_int>& com, int sz,
	mpc_manifest<mpc_int>* mani, int len = 1) {
	if (!mani) {
		throw std::runtime_error("keller_based_shuffle_off: mani must be non-null");
	}
	// The two halves of a malicious message travel in one MPI payload.
	if (com.is_malicious() && (sz < 1 || len < 1
		|| static_cast<size_t>(sz) * len > std::numeric_limits<int>::max() / 2)) {
		throw std::invalid_argument("malicious shuffle: invalid message dimensions");
	}
	mani->security = combine_security_model(mani->security, com.security());
	int logn = 0;
	while ((1 << logn) < sz) ++logn;
	if ((1 << logn) != sz) {
		throw std::runtime_error("keller_based_shuffle_off: sz must be power of 2");
	}
	const int depth = 2 * logn - 1;
	mani->keller_based_shuffle_descriptors.push_back({sz, len});
	const size_t total = static_cast<size_t>(sz) * len;
	const size_t switches_per_layer = static_cast<size_t>(sz / 2);
	if (!com.is_malicious()) {
		const size_t participants = static_cast<size_t>(com.n / 2 + 1);
		mani->cnt_rand += participants * total;
		mani->cnt_rand_double += participants * depth * switches_per_layer * len;
		return;
	}
	const size_t participants = com.n / 2 + 1;
	const size_t links = participants - 1;
	const size_t switches = sz > 1 ? participants * depth * switches_per_layer : 0;
	mani->cnt_rand += 1 + 2 * participants * total + links; // beta, masks, c_i
	mani->cnt_rand += 3; // e, rho, gamma
	mani->cnt_rand_double += switches * (1 + 2 * static_cast<size_t>(len)); // bit check and paired permutation
	mani->cnt_rand_double += total + links * total; // beta*r_1 and beta*z_i
	mani->cnt_rand_double += links * (total > 2 ? total - 2 : 0); // powers of c_i
	mani->cnt_rand_double += links * total; // d_i
	mani->cnt_rand_double += total + 1; // online beta*x and gamma*s
}

template <typename mpc_int>
inline void keller_based_shuffle_on(mpc_comm<mpc_int>& com, vectors<mpc_int>& val, int sz) {
	auto& pool = keller_based_shuffle_detail::get_pool<mpc_int>(&com);
	auto key = std::make_pair(sz, static_cast<int>(val.len));
	auto it = pool.find(key);
	if (it == pool.end() || it->second.empty()) {
		throw std::runtime_error("keller_based_shuffle_on: no prepared resource");
	}
	keller_based_shuffle_handle<mpc_int> h = std::move(it->second.front());
	it->second.pop();

	if (!h.valid()) {
		throw std::runtime_error("keller_based_shuffle_on: invalid handle");
	}
	if (val.num != static_cast<size_t>(sz) || val.len != static_cast<size_t>(h.len)) {
		throw std::runtime_error("keller_based_shuffle_on: val shape mismatch");
	}
	const std::vector<int>& participants = h.participants;
	const int k = static_cast<int>(participants.size());
	const int active_idx = keller_based_shuffle_detail::participant_index(participants, com.me);
	const int first_party = participants.front();
	const int last_party = participants.back();
	if (active_idx >= 0 && h.local_perm.empty()) {
		throw std::runtime_error("keller_based_shuffle_on: missing local permutation");
	}
	if (active_idx > 0 && !h.has_local_z) {
		throw std::runtime_error("keller_based_shuffle_on: missing local z_i");
	}

	const size_t total = val.size();
	if (com.is_malicious()) {
		vectors<mpc_int> beta_x(sz, h.len);
		std::vector<mpc_int> beta_vec(total, h.beta);
		com.mul(beta_vec.data(), val.data(), beta_x.data(), total);

		std::vector<mpc_int> pair(2 * total);
		for (size_t pos = 0; pos != total; ++pos) {
			pair[pos] = val.at(pos) - h.r1.at(pos);
			pair[total + pos] = beta_x.at(pos) - h.beta_r1.at(pos) - h.r1_prime.at(pos);
		}
		com.recon_for(first_party, pair.data(), pair.size());

		std::vector<mpc_int> received;
		vectors<mpc_int> first(sz, h.len), second(sz, h.len);
		if (active_idx == 0) {
			std::copy_n(pair.data(), total, first.data());
			std::copy_n(pair.data() + total, total, second.data());
		} else if (active_idx > 0) {
			received.resize(2 * total);
			com.recv(participants[active_idx - 1], 0, received.data(), received.size());
			for (size_t pos = 0; pos != total; ++pos) {
				first.at(pos) = h.local_z.at(pos) + received[pos];
				second.at(pos) = h.local_z2.at(pos) + received[total + pos];
			}
		}
		if (active_idx >= 0) {
			keller_based_shuffle_detail::apply_public_perm_in_place(first, h.local_perm);
			keller_based_shuffle_detail::apply_public_perm_in_place(second, h.local_perm);
			std::copy_n(first.data(), total, pair.data());
			std::copy_n(second.data(), total, pair.data() + total);
			if (active_idx + 1 < k) com.send(participants[active_idx + 1], 0, pair.data(), pair.size());
		}
		com.broadcast(pair.data(), pair.size(), last_party);
		com.runtime_mani->cnt_round += k; // k-1 private sends and the final broadcast
		keller_based_shuffle_detail::verify_malicious(com, h, received, pair);

		// Algorithm 5 inputs the verified public value as a constant Shamir polynomial.
		for (size_t pos = 0; pos != total; ++pos) {
			val.at(pos) = pair[pos] + h.pi_last_r_last.at(pos);
		}
		return;
	}

	for (size_t pos = 0; pos != total; ++pos) {
		val.at(pos) -= h.r1.at(pos);
	}
	com.recon_for(first_party, val.data(), total);

	std::vector<mpc_int> y_prev(total), y_curr(total);
	if (active_idx == 0) {
		keller_based_shuffle_detail::apply_public_perm_in_place(val, h.local_perm);
		for (size_t pos = 0; pos != total; ++pos) y_curr[pos] = val.at(pos);
		if (k > 1) {
			com.send(participants[1], 0, y_curr.data(), total);
		}
	} else if (active_idx > 0) {
		com.recv(participants[active_idx - 1], 0, y_prev.data(), total);
		for (size_t pos = 0; pos != total; ++pos) {
			y_curr[pos] = h.local_z.at(pos) + y_prev[pos];
		}
		vectors<mpc_int> tmp(sz, h.len);
		for (size_t pos = 0; pos != total; ++pos) tmp.at(pos) = y_curr[pos];
		keller_based_shuffle_detail::apply_public_perm_in_place(tmp, h.local_perm);
		for (size_t pos = 0; pos != total; ++pos) y_curr[pos] = tmp.at(pos);
		if (active_idx + 1 < k) {
			com.send(participants[active_idx + 1], 0, y_curr.data(), total);
		}
	}

	com.runtime_mani->cnt_round += static_cast<size_t>(k);
	com.broadcast(y_curr.data(), total, last_party);
	for (size_t pos = 0; pos != total; ++pos) {
		val.at(pos) = y_curr[pos] + h.pi_last_r_last.at(pos);
	}
}

template <typename mpc_int>
inline void keller_based_shuffle_on(mpc_comm<mpc_int>& com, vectors<mpc_int> val[], int sz) {
	size_t len = val[0].size();
	for (int i = 0; i != sz; ++i) {
		if (val[i].size() != len) {
			throw std::runtime_error("keller_based_shuffle_on: all vectors must have same length");
		}
	}
	vectors<mpc_int> flat_val(sz, len);
	for (int i = 0; i != sz; ++i) {
		for (size_t j = 0; j != len; ++j) {
			flat_val[i][j] = val[i].at(j);
		}
	}
	keller_based_shuffle_on(com, flat_val, sz);
	for (int i = 0; i != sz; ++i) {
		for (size_t j = 0; j != len; ++j) {
			val[i].at(j) = flat_val[i][j];
		}
	}
}

template <typename mpc_int>
inline void keller_based_our_shuffle(mpc_comm<mpc_int>& com, int sz,
	mpc_manifest<mpc_int>* mani, int len = 1) {
	keller_based_shuffle_off(com, sz, mani, len);
}

template <typename mpc_int>
inline void keller_based_our_shuffle(mpc_comm<mpc_int>& com, vectors<mpc_int>& val, int sz) {
	keller_based_shuffle_on(com, val, sz);
}

template <typename mpc_int>
inline void keller_based_our_shuffle(mpc_comm<mpc_int>& com, vectors<mpc_int> val[], int sz) {
	keller_based_shuffle_on(com, val, sz);
}

template <typename mpc_int>
inline void keller_based_our_shuffle_malicious(mpc_comm<mpc_int>& com, int sz,
	mpc_manifest<mpc_int>* mani, int len = 1) {
	if (!com.is_malicious()) throw std::invalid_argument("malicious shuffle requires a malicious communicator");
	keller_based_shuffle_off(com, sz, mani, len);
}

template <typename mpc_int>
inline void keller_based_our_shuffle_malicious(
	mpc_comm<mpc_int>& com, vectors<mpc_int>& val, int sz) {
	if (!com.is_malicious()) throw std::invalid_argument("malicious shuffle requires a malicious communicator");
	keller_based_shuffle_on(com, val, sz);
}
