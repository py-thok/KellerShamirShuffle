/*
 * Keller-based shuffle protocols. The semi-honest path is the linear-online
 * shuffle from mine.pdf. The malicious path uses the beta/r' pair-chain
 * verification correlation.
 *
 * Offline: sample per-party masks and Keller permutations, then open z_i to P_i.
 * Online: run the linear chain y_i = pi_i(z_i + y_{i-1}) in the clear.
 */

#pragma once

#include <algorithm>
#include <map>
#include <queue>
#include <string>
#include <utility>
#include <vector>

#include "keller_shuffle.h"
#include "mpc_communicator.h"
#include "mpc_global.h"
#include "mpc_manifest.h"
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
	std::vector<std::vector<mpc_int>> c_powers;
	std::vector<std::vector<mpc_int>> d;
	bool has_local_z = false;

	bool valid() const {
		if (sz <= 0 || len <= 0 || participants.empty()
			|| r1.size() == 0 || pi_last_r_last.size() == 0) {
			return false;
		}
		if (!malicious) return true;
		return beta_r1.size() > 0 && r1_prime.size() > 0
			&& pi_last_rprime_last.size() > 0
			&& c_powers.size() > 0 && d.size() > 0;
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
		mpc_comm<mpc_int>& com, const mpc_int& c, int sz) {
		std::vector<mpc_int> powers(sz, mpc_int(1));
		if (sz <= 1) return powers;
		powers[1] = c;
		if (sz == 2) return powers;

		const size_t width = static_cast<size_t>(sz);
		std::vector<mpc_int> scan(width, c);
		scan[width - 1] = mpc_int(1);

		for (size_t stride = 1; stride < width; stride <<= 1) {
			const size_t pairs = width / (stride << 1);
			std::vector<mpc_int> lhs(pairs), rhs(pairs), prod(pairs);
			for (size_t block = 0; block != pairs; ++block) {
				const size_t base = block * (stride << 1);
				lhs[block] = scan[base + stride - 1];
				rhs[block] = scan[base + (stride << 1) - 1];
			}
			com.mul(lhs.data(), rhs.data(), prod.data(), prod.size());
			for (size_t block = 0; block != pairs; ++block) {
				const size_t base = block * (stride << 1);
				scan[base + (stride << 1) - 1] = prod[block];
			}
		}

		scan[width - 1] = mpc_int(1);
		for (size_t stride = width >> 1;; stride >>= 1) {
			const size_t pairs = width / (stride << 1);
			std::vector<mpc_int> lhs(pairs), rhs(pairs), prod(pairs);
			for (size_t block = 0; block != pairs; ++block) {
				const size_t base = block * (stride << 1);
				const size_t left = base + stride - 1;
				const size_t right = base + (stride << 1) - 1;
				lhs[block] = scan[left];
				rhs[block] = scan[right];
				scan[left] = scan[right];
			}
			com.mul(lhs.data(), rhs.data(), prod.data(), prod.size());
			for (size_t block = 0; block != pairs; ++block) {
				const size_t base = block * (stride << 1);
				scan[base + (stride << 1) - 1] = prod[block];
			}
			if (stride == 1) break;
		}

		for (int row = 0; row != sz; ++row) {
			powers[row] = scan[static_cast<size_t>(row)];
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
		const int n = com.n;
		const int sz = h.sz;
		const int len = h.len;
		const size_t total = static_cast<size_t>(sz) * len;
		h.malicious = true;
		h.beta = com.fetch_rand();

		const std::vector<int>& participants = h.participants;
		const int k = static_cast<int>(participants.size());
		std::vector<vectors<mpc_int>> r(k), rprime(k), beta_r(k), pi_r(k), pi_rprime(k);
		mpc_manifest<mpc_int> saved_first_stage = *com.runtime_mani;
		mpc_manifest<mpc_int> parallel_first_stage(com.security());
		for (int idx = 0; idx != k; ++idx) {
			com.clear_run_mani();
			r[idx].init(sz, len);
			rprime[idx].init(sz, len);
			beta_r[idx].init(sz, len);
			pi_r[idx].init(sz, len);
			pi_rprime[idx].init(sz, len);
			com.fetch_rand(total, r[idx].data());
			com.fetch_rand(total, rprime[idx].data());

			mpc_manifest<mpc_int> saved_party_stage = *com.runtime_mani;
			mpc_manifest<mpc_int> parallel_party_stage(com.security());

			com.clear_run_mani();
			std::vector<mpc_int> beta_vec(total, h.beta);
			com.mul(r[idx].data(), beta_vec.data(), beta_r[idx].data(), total);
			parallel_party_stage.parallel(*com.runtime_mani);

			com.clear_run_mani();
			vectors<mpc_int> paired(sz, 2 * len);
			for (int row = 0; row != sz; ++row) {
				for (int col = 0; col != len; ++col) {
					const size_t pos = static_cast<size_t>(row) * len + col;
					paired[row][col] = r[idx].at(pos);
					paired[row][len + col] = rprime[idx].at(pos);
				}
			}
			keller_shuffle_detail::keller_permute_row_online(
				com, paired, perm_handle.perm_precomputed[idx]);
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
		h.beta_r1 = beta_r[0];
		h.r1_prime = rprime[0];
		h.pi_last_r_last = pi_r[k - 1];
		h.pi_last_rprime_last = pi_rprime[k - 1];
		h.c_powers.assign(n, {});
		h.d.assign(n, {});

		mpc_manifest<mpc_int> saved_link_stage = *com.runtime_mani;
		mpc_manifest<mpc_int> parallel_link_stage(com.security());
		for (int idx = 1; idx != k; ++idx) {
			const int party = participants[idx];
			com.clear_run_mani();
			vectors<mpc_int> z1(sz, len), z2(sz, len), beta_z1(sz, len);
			for (size_t pos = 0; pos != total; ++pos) {
				z1.at(pos) = pi_r[idx - 1].at(pos) - r[idx].at(pos);
			}

			mpc_manifest<mpc_int> saved_party_stage = *com.runtime_mani;
			mpc_manifest<mpc_int> parallel_party_stage(com.security());

			com.clear_run_mani();
			std::vector<mpc_int> beta_vec(total, h.beta);
			com.mul(z1.data(), beta_vec.data(), beta_z1.data(), total);
			for (size_t pos = 0; pos != total; ++pos) {
				z2.at(pos) = pi_rprime[idx - 1].at(pos) - rprime[idx].at(pos) + beta_z1.at(pos);
			}

			std::vector<mpc_int> packed_z(total * 2);
			for (size_t pos = 0; pos != total; ++pos) {
				packed_z[pos] = z1.at(pos);
				packed_z[total + pos] = z2.at(pos);
			}
			com.recon_for(party, packed_z.data(), packed_z.size());
			if (com.me == party) {
				h.local_z.init(sz, len);
				h.local_z2.init(sz, len);
				for (size_t pos = 0; pos != total; ++pos) {
					h.local_z.at(pos) = packed_z[pos];
					h.local_z2.at(pos) = packed_z[total + pos];
				}
				h.has_local_z = true;
			}
			parallel_party_stage.parallel(*com.runtime_mani);

			com.clear_run_mani();
			mpc_int c = com.fetch_rand();
			h.c_powers[party] =
				keller_based_shuffle_detail::compute_power_table_parallel(com, c, sz);

			std::vector<mpc_int> coeff(total), prod(total);
			for (int row = 0; row != sz; ++row) {
				for (int col = 0; col != len; ++col) {
					coeff[static_cast<size_t>(row) * len + col] = h.c_powers[party][row];
				}
			}
			com.mul(coeff.data(), pi_rprime[idx - 1].data(), prod.data(), total);
			h.d[party].assign(len, mpc_int(0));
			for (int row = 0; row != sz; ++row) {
				for (int col = 0; col != len; ++col) {
					h.d[party][col] += prod[static_cast<size_t>(row) * len + col];
				}
			}
			parallel_party_stage.parallel(*com.runtime_mani);

			*com.runtime_mani = saved_party_stage;
			com.runtime_mani->sum_up(parallel_party_stage);
			parallel_link_stage.parallel(*com.runtime_mani);
		}
		*com.runtime_mani = saved_link_stage;
		com.runtime_mani->sum_up(parallel_link_stage);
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

	keller_based_shuffle_handle<mpc_int> h;
	h.sz = sz;
	h.len = len;
	h.participants = keller_based_shuffle_detail::majority_participants(n);
	keller_shuffle_handle<mpc_int> perm_handle =
		instantiate_keller_shuffle_handle(com, sz, len, h.participants);
	h.local_perm = perm_handle.local_perm;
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
	const size_t participants = static_cast<size_t>(com.n / 2 + 1);
	const size_t links = participants - 1;
	if (!com.is_malicious()) {
		mani->cnt_rand += participants * total;
		mani->cnt_rand_double += participants * depth * switches_per_layer * len;
		return;
	}
	mani->cnt_rand += 1 + 2 * participants * total + links;
	// Permuting both r_i and r'_i, plus beta*r_i, beta*z_i, c-power,
	// d_i, partial verification, and online beta*x multiplications.
	mani->cnt_rand_double += participants * depth * switches_per_layer;
	mani->cnt_rand_double += 2 * participants * depth * switches_per_layer * len;
	mani->cnt_rand_double += participants * total;
	mani->cnt_rand_double += links * total;
	mani->cnt_rand_double += links * (sz > 2 ? 2 * static_cast<size_t>(sz) - 2 : 0);
	mani->cnt_rand_double += links * total;
	mani->cnt_rand_double += links * total;
	mani->cnt_rand_double += total;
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

		std::vector<mpc_int> z1_pack(total * 2);
		for (size_t pos = 0; pos != total; ++pos) {
			z1_pack[pos] = val.at(pos) - h.r1.at(pos);
			z1_pack[total + pos] = beta_x.at(pos) - h.beta_r1.at(pos) - h.r1_prime.at(pos);
		}
		com.recon_for(first_party, z1_pack.data(), z1_pack.size());

		std::vector<std::vector<mpc_int>> y_history(k, std::vector<mpc_int>(total * 2));
		std::vector<mpc_int> y_prev(total * 2), y_curr(total * 2);
		if (active_idx == 0) {
			vectors<mpc_int> tmp1(sz, h.len), tmp2(sz, h.len);
			for (size_t pos = 0; pos != total; ++pos) {
				tmp1.at(pos) = z1_pack[pos];
				tmp2.at(pos) = z1_pack[total + pos];
			}
			keller_based_shuffle_detail::apply_public_perm_in_place(tmp1, h.local_perm);
			keller_based_shuffle_detail::apply_public_perm_in_place(tmp2, h.local_perm);
			for (size_t pos = 0; pos != total; ++pos) {
				y_curr[pos] = tmp1.at(pos);
				y_curr[total + pos] = tmp2.at(pos);
			}
			if (k > 1) {
				com.send(participants[1], 0, y_curr.data(), y_curr.size());
			}
		} else if (active_idx > 0) {
			com.recv(participants[active_idx - 1], 0, y_prev.data(), y_prev.size());
			vectors<mpc_int> tmp1(sz, h.len), tmp2(sz, h.len);
			for (size_t pos = 0; pos != total; ++pos) {
				tmp1.at(pos) = h.local_z.at(pos) + y_prev[pos];
				tmp2.at(pos) = h.local_z2.at(pos) + y_prev[total + pos];
			}
			keller_based_shuffle_detail::apply_public_perm_in_place(tmp1, h.local_perm);
			keller_based_shuffle_detail::apply_public_perm_in_place(tmp2, h.local_perm);
			for (size_t pos = 0; pos != total; ++pos) {
				y_curr[pos] = tmp1.at(pos);
				y_curr[total + pos] = tmp2.at(pos);
			}
			if (active_idx + 1 < k) {
				com.send(participants[active_idx + 1], 0, y_curr.data(), y_curr.size());
			}
		}

		for (int idx = 0; idx != k; ++idx) {
			const int party = participants[idx];
			if (com.me == party) {
				y_history[idx] = y_curr;
			}
			com.broadcast(y_history[idx].data(), y_history[idx].size(), party);
		}
		com.runtime_mani->cnt_round += static_cast<size_t>(k);

		mpc_manifest<mpc_int> saved_verify_stage = *com.runtime_mani;
		mpc_manifest<mpc_int> parallel_verify_stage(com.security());
		for (int idx = 1; idx != k; ++idx) {
			const int party = participants[idx];
			com.clear_run_mani();
			std::vector<mpc_int> coeff(total), value(total), prod(total);
			const std::vector<mpc_int>& y = y_history[idx - 1];
			for (int row = 0; row != sz; ++row) {
				for (int col = 0; col != h.len; ++col) {
					size_t pos = static_cast<size_t>(row) * h.len + col;
					coeff[pos] = h.c_powers[party][row];
					value[pos] = h.beta * y[pos] - y[total + pos];
				}
			}
			com.mul(coeff.data(), value.data(), prod.data(), total);
			std::vector<mpc_int> check(h.len, mpc_int(0));
			for (int row = 0; row != sz; ++row) {
				for (int col = 0; col != h.len; ++col) {
					size_t pos = static_cast<size_t>(row) * h.len + col;
					check[col] += prod[pos];
				}
			}
			for (int col = 0; col != h.len; ++col) {
				check[col] -= h.d[party][col];
			}
			try {
				com.recon(check.data(), check.size());
			} catch (const std::exception& e) {
				throw std::runtime_error(std::string(
					"keller_based_our_shuffle malicious partial verification opening failed: ") + e.what());
			}
			for (mpc_int item : check) {
				if (item.nonzero()) {
					throw std::runtime_error("keller_based_our_shuffle malicious partial verification failed");
				}
			}
			parallel_verify_stage.parallel(*com.runtime_mani);
		}

		com.clear_run_mani();
		std::vector<mpc_int>& y_final = y_history[k - 1];
		std::vector<mpc_int> final_check(total);
		for (size_t pos = 0; pos != total; ++pos) {
			final_check[pos] = h.beta * y_final[pos] - y_final[total + pos]
				- h.pi_last_rprime_last.at(pos);
		}
		try {
			com.recon(final_check.data(), final_check.size());
		} catch (const std::exception& e) {
			throw std::runtime_error(std::string(
				"keller_based_our_shuffle malicious final verification opening failed: ") + e.what());
		}
		for (mpc_int item : final_check) {
			if (item.nonzero()) {
				throw std::runtime_error("keller_based_our_shuffle malicious final verification failed");
			}
		}
		parallel_verify_stage.parallel(*com.runtime_mani);
		*com.runtime_mani = saved_verify_stage;
		com.runtime_mani->sum_up(parallel_verify_stage);

		std::vector<mpc_int> y_share(total);
		if (com.me == last_party) {
			std::copy_n(y_final.data(), total, y_share.data());
		}
		com.share(last_party, y_share.data(), total);
		for (size_t pos = 0; pos != total; ++pos) {
			val.at(pos) = y_share[pos] + h.pi_last_r_last.at(pos);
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
	keller_based_shuffle_off(com, sz, mani, len);
}

template <typename mpc_int>
inline void keller_based_our_shuffle_malicious(
	mpc_comm<mpc_int>& com, vectors<mpc_int>& val, int sz) {
	keller_based_shuffle_on(com, val, sz);
}
