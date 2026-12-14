/*
 * Keller, Marcel, and Peter Scholl. “Efficient, Oblivious Data Structures for MPC.” In Advances in Cryptology – ASIACRYPT 2014, edited by Palash Sarkar and Tetsu Iwata. Springer, 2014. https://doi.org/10.1007/978-3-662-45608-8_27.
 *
 * Shuffle = P_0 ∘ P_1 ∘ ... ∘ P_{n-1} applied to data.
 * Each party's permutation is decomposed via Benes network.
 *
 * Offline (keller_shuffle_off): Registers in manifest. No execution.
 * Prepare: Instantiates keller shuffle resources.
 * Online (keller_shuffle_on): Applies precomputed shuffle.
 */

#pragma once

#include <vector>
#include <map>
#include <queue>
#include <utility>
#include <random>
#include <algorithm>

#include "mpc_global.h"
#include "mpc_communicator.h"
#include "mpc_manifest.h"
#include "random_dis.h"
#include "shuffle_menu.h"
#include "Benes_network.h"
#include "vectors.h"

namespace BenesNetwork {}  // ensure Benes_network.h is included

/*
 * Precomputed switch bits for one party (batch_size=1).
 * Each Benes layer degenerates to disjoint 2-input switches.
 */
template <typename mpc_int>
struct keller_perm_precomputed {
	int sz = 0;
	int batch = 1;  // always 1 for Keller
	std::vector<std::vector<mpc_int>> switch_bits;
};

/*
 * Handle to a keller shuffle resource. Contains n perm_precomputed (one per party).
 */
template <typename mpc_int>
struct keller_shuffle_handle {
	std::vector<keller_perm_precomputed<mpc_int>> perm_precomputed;
	std::vector<int> local_perm;

	bool valid() const { return !perm_precomputed.empty(); }
	int size() const { return static_cast<int>(perm_precomputed.size()); }
};

namespace keller_shuffle_detail {
	template <typename mpc_int>
	using keller_pool_key = std::pair<int, int>;  // (sz, len)

	inline std::vector<int> default_keller_participants(int n, int thres) {
		(void)thres;
		std::vector<int> participants;
		const int majority = n / 2 + 1;
		participants.reserve(majority);
		for (int i = 0; i != majority; ++i) {
			participants.push_back(i);
		}
		return participants;
	}

	inline std::vector<int> normalize_keller_participants(
		const std::vector<int>& participants, int n, int thres) {
		std::vector<int> normalized = participants;
		if (normalized.empty()) {
			normalized = default_keller_participants(n, thres);
		}
		std::vector<int> deduped;
		deduped.reserve(normalized.size());
		for (int party : normalized) {
			if (std::find(deduped.begin(), deduped.end(), party) == deduped.end()) {
				deduped.push_back(party);
			}
		}
		normalized.swap(deduped);
		for (int party : normalized) {
			if (party < 0 || party >= n) {
				throw std::runtime_error("keller_shuffle: participant index out of range");
			}
		}
		if ((int)normalized.size() <= n / 2) {
			throw std::runtime_error("keller_shuffle: participant subset must contain an honest majority");
		}
		return normalized;
	}

	template <typename mpc_int>
	std::map<mpc_comm<mpc_int>*, std::map<keller_pool_key<mpc_int>,
		std::queue<keller_shuffle_handle<mpc_int>>>>& get_keller_pool_map() {
		static std::map<mpc_comm<mpc_int>*, std::map<keller_pool_key<mpc_int>,
			std::queue<keller_shuffle_handle<mpc_int>>>> pool;
		return pool;
	}

	template <typename mpc_int>
	std::map<keller_pool_key<mpc_int>, std::queue<keller_shuffle_handle<mpc_int>>>&
	get_keller_pool(mpc_comm<mpc_int>* com) {
		return get_keller_pool_map<mpc_int>()[com];
	}

	template <typename mpc_int, typename Engine>
	std::vector<int> make_random_perm(int sz, Engine& eng) {
		std::vector<int> perm(sz);
		for (int i = 0; i < sz; ++i) perm[i] = i;
		std::shuffle(perm.begin(), perm.end(), eng);
		return perm;
	}

	/*
	 * Apply one party's precomputed permutation to val.
	 * With batch_size=1 each task is a 2-input switch controlled by one bit b.
	 */
	template <typename mpc_int>
	void keller_permute_row_online(mpc_comm<mpc_int>& com,
		vectors<mpc_int>& val, const keller_perm_precomputed<mpc_int>& precomputed) {
		int sz = precomputed.sz;
		int batch = precomputed.batch;
		if (val.num != (size_t)sz) {
			throw std::runtime_error("keller_permute_row_online: val.num must match precomputed.sz");
		}
		int logsz = 1;
		while ((1 << logsz) < sz) ++logsz;
		const auto& all_tasks = BenesNetwork::task_decompose(logsz, batch);
		for (size_t bat = 0; bat != all_tasks.size(); ++bat) {
			const auto& task = all_tasks[bat];
			const std::vector<mpc_int>& bits = precomputed.switch_bits[bat];
			if (bits.size() != task.size()) {
				throw std::runtime_error("keller_permute_row_online: switch bit count mismatch");
			}
			std::vector<mpc_int> bit_expanded(task.size() * val.len);
			std::vector<mpc_int> diff(task.size() * val.len);
			std::vector<mpc_int> switched(task.size() * val.len);
			for (size_t sw = 0; sw != task.size(); ++sw) {
				if (task[sw].size() != 2) {
					throw std::runtime_error("keller_permute_row_online: batch_size=1 must produce 2-input switches");
				}
				int left = task[sw][0];
				int right = task[sw][1];
				for (size_t pack = 0; pack != val.len; ++pack) {
					size_t pos = sw * val.len + pack;
					bit_expanded[pos] = bits[sw];
					diff[pos] = val[right][pack] - val[left][pack];
				}
			}
			com.mul(bit_expanded.data(), diff.data(), switched.data(), switched.size());
			for (size_t sw = 0; sw != task.size(); ++sw) {
				int left = task[sw][0];
				int right = task[sw][1];
				for (size_t pack = 0; pack != val.len; ++pack) {
					size_t pos = sw * val.len + pack;
					mpc_int left_val = val[left][pack];
					mpc_int right_val = val[right][pack];
					val[left][pack] = left_val + switched[pos];
					val[right][pack] = right_val - switched[pos];
				}
			}
		}
	}

	template <typename mpc_int>
	void verify_switch_bits_malicious(mpc_comm<mpc_int>& com,
		const keller_shuffle_handle<mpc_int>& h) {
		size_t total_bits = 0;
		for (const auto& precomputed : h.perm_precomputed) {
			for (const auto& batch : precomputed.switch_bits) {
				total_bits += batch.size();
			}
		}
		if (total_bits == 0) return;

		std::vector<mpc_int> bits;
		bits.reserve(total_bits);
		for (const auto& precomputed : h.perm_precomputed) {
			for (const auto& batch : precomputed.switch_bits) {
				bits.insert(bits.end(), batch.begin(), batch.end());
			}
		}
		std::vector<mpc_int> one_minus(total_bits), prod(total_bits);
		for (size_t i = 0; i != total_bits; ++i) {
			one_minus[i] = mpc_int(1) - bits[i];
		}
		com.mul(bits.data(), one_minus.data(), prod.data(), total_bits);

		const mpc_int alpha = com.public_challenge();
		mpc_int challenge = 1;
		mpc_int check = 0;
		for (size_t i = 0; i != total_bits; ++i) {
			check += challenge * prod[i];
			challenge *= alpha;
		}
		com.recon(check);
		if (check.nonzero()) {
			throw std::runtime_error("keller_shuffle malicious switch-bit verification failed");
		}
	}
}

/*
 * Clear keller shuffle resources for a communicator.
 */
template <typename mpc_int>
inline void clear_keller_shuffle_resources(mpc_comm<mpc_int>* com) {
	keller_shuffle_detail::get_keller_pool_map<mpc_int>().erase(com);
}

/*
 * Instantiate one Keller handle directly. The current party's local permutation is
 * recorded in local_perm when it participates in the shuffle.
 */
template <typename mpc_int>
inline keller_shuffle_handle<mpc_int> instantiate_keller_shuffle_handle(
	mpc_comm<mpc_int>& com, int sz, int len,
	const std::vector<int>& participants = {}) {
	const int n = com.n;
	(void)len;
	const int batch_size = 1;  // Keller: fixed
	const std::vector<int> normalized_participants =
		keller_shuffle_detail::normalize_keller_participants(participants, n, com.thres);

	int logn = 0;
	while ((1 << logn) < sz) ++logn;
	if ((1 << logn) != sz) {
		throw std::runtime_error("instantiate_keller_shuffle_handle: sz must be power of 2");
	}

	keller_shuffle_handle<mpc_int> h;
	h.perm_precomputed.reserve(normalized_participants.size());
	const auto& all_tasks = BenesNetwork::task_decompose(logn, batch_size);
	std::vector<std::vector<BenesNetwork::permutation>> perm_tasks(normalized_participants.size());
	for (size_t idx = 0; idx != normalized_participants.size(); ++idx) {
		const int party = normalized_participants[idx];
		std::vector<int> perm;
		if (!com.is_malicious())
			perm = keller_shuffle_detail::make_random_perm<mpc_int>(sz, com.eng);
		if (com.me == party) {
			if (com.is_malicious())
				perm = keller_shuffle_detail::make_random_perm<mpc_int>(sz, com.private_rng);
			h.local_perm = perm;
			std::vector<int> dest(sz);
			for (int j = 0; j != sz; ++j) dest[perm[j]] = j;
			BenesNetwork::Benes_network bn = BenesNetwork::route(logn, dest);
			perm_tasks[idx] = BenesNetwork::decompose(bn, batch_size);
			BenesNetwork::desttask_to_permtask(sz, perm_tasks[idx]);
		} else {
			perm_tasks[idx].resize(all_tasks.size(), BenesNetwork::permutation(sz));
		}
		keller_perm_precomputed<mpc_int> precomputed;
		precomputed.sz = sz;
		precomputed.batch = batch_size;
		precomputed.switch_bits.resize(all_tasks.size());
		for (size_t bat = 0; bat != all_tasks.size(); ++bat) {
			precomputed.switch_bits[bat].resize(all_tasks[bat].size());
		}
		h.perm_precomputed.push_back(std::move(precomputed));
	}

	if (com.is_malicious()) {
		size_t total_switches = 0;
		for (const auto& task : all_tasks) total_switches += task.size();
		if (total_switches > 0) {
			const size_t k = normalized_participants.size();
			const size_t msg_len = total_switches + 1; // M switch bits + 1 VSS mask
			std::vector<std::vector<mpc_int>> recv_bufs(k, std::vector<mpc_int>(msg_len));
			std::vector<std::vector<mpc_int>> send_bufs;
			std::vector<mpi::request> reqs;
			reqs.reserve(k + static_cast<size_t>(n));
			int my_dealer_idx = -1;
			for (size_t idx = 0; idx != k; ++idx) {
				const int dealer = normalized_participants[idx];
				if (dealer == com.me) {
					my_dealer_idx = static_cast<int>(idx);
				} else {
					reqs.push_back(com.world.irecv(dealer, 17, recv_bufs[idx].data(), msg_len));
				}
			}
			if (my_dealer_idx >= 0) {
				send_bufs.resize(n);
				for (int to = 0; to != n; ++to) {
					if (to != com.me) send_bufs[to].resize(msg_len);
				}
				std::vector<mpc_int> shares(n);
				size_t pos = 0;
				for (size_t bat = 0; bat != all_tasks.size(); ++bat) {
					const auto& task = all_tasks[bat];
					for (size_t sw = 0; sw != task.size(); ++sw, ++pos) {
						if (task[sw].size() != 2) {
							throw std::runtime_error("instantiate_keller_shuffle_handle: batch_size=1 must produce 2-input switches");
						}
						const int left = task[sw][0];
						const int right = task[sw][1];
						const int dest_left = perm_tasks[my_dealer_idx][bat][left];
						if (dest_left != left && dest_left != right) {
							throw std::runtime_error("instantiate_keller_shuffle_handle: invalid 2-input switch destination");
						}
						const mpc_int bit = (dest_left == right) ? mpc_int(1) : mpc_int(0);
						com.share_secret_fast_t(bit, shares.data());
						recv_bufs[my_dealer_idx][pos] = shares[com.me];
						for (int to = 0; to != n; ++to) {
							if (to != com.me) send_bufs[to][pos] = shares[to];
						}
					}
				}
				const mpc_int mask_secret = rand_uniform(mpc_int(), com.private_rng);
				com.share_secret_fast_t(mask_secret, shares.data());
				recv_bufs[my_dealer_idx][total_switches] = shares[com.me];
				for (int to = 0; to != n; ++to) {
					if (to != com.me) send_bufs[to][total_switches] = shares[to];
				}
				for (int to = 0; to != n; ++to) {
					if (to == com.me) continue;
					reqs.push_back(com.world.isend(to, 17, send_bufs[to].data(), msg_len));
					com.runtime_mani->cnt_comm += msg_len * sizeof(mpc_int);
				}
			}
			mpi::wait_all(reqs.begin(), reqs.end());
			com.runtime_mani->cnt_round += 1;

			// Batched Lindell-Nof / GSZ20 VSS consistency check across all k dealers.
			std::vector<const mpc_int*> batch_ptrs(k);
			std::vector<mpc_int> batch_masks(k);
			for (size_t idx = 0; idx != k; ++idx) {
				batch_ptrs[idx] = recv_bufs[idx].data();
				batch_masks[idx] = recv_bufs[idx][total_switches];
			}
			com.verify_batch_shares_malicious(batch_ptrs, batch_masks, total_switches,
				"keller_shuffle malicious switch-bit VSS failed");

			for (size_t idx = 0; idx != k; ++idx) {
				size_t pos = 0;
				for (size_t bat = 0; bat != all_tasks.size(); ++bat) {
					const size_t num_switches = all_tasks[bat].size();
					std::copy_n(recv_bufs[idx].data() + pos, num_switches,
						h.perm_precomputed[idx].switch_bits[bat].data());
					pos += num_switches;
				}
			}
		}
		keller_shuffle_detail::verify_switch_bits_malicious(com, h);
		return h;
	}

	for (size_t bat = 0; bat != all_tasks.size(); ++bat) {
		const auto& task = all_tasks[bat];
		const size_t num_switches = task.size();
		std::vector<mpi::request> req;
		std::vector<std::vector<std::vector<mpc_int>>> send_buffers(normalized_participants.size());
		for (size_t idx = 0; idx != normalized_participants.size(); ++idx) {
			const int dealer = normalized_participants[idx];
			std::vector<mpc_int>& bits = h.perm_precomputed[idx].switch_bits[bat];
			if (com.me == dealer) {
				send_buffers[idx].assign(n, std::vector<mpc_int>(num_switches));
				for (size_t sw = 0; sw != num_switches; ++sw) {
					if (task[sw].size() != 2) {
						throw std::runtime_error("instantiate_keller_shuffle_handle: batch_size=1 must produce 2-input switches");
					}
					int left = task[sw][0];
					int right = task[sw][1];
					int dest_left = perm_tasks[idx][bat][left];
					if (dest_left != left && dest_left != right) {
						throw std::runtime_error("instantiate_keller_shuffle_handle: invalid 2-input switch destination");
					}
					mpc_int bit = (dest_left == right) ? mpc_int(1) : mpc_int(0);
					polynomial<mpc_int> P = com.sss.share(bit, com.eng);
					bits[sw] = P(dealer + 1);
					for (int to = 0; to != n; ++to) {
						if (to == dealer) continue;
						send_buffers[idx][to][sw] = P(to + 1);
					}
				}
				for (int to = 0; to != n; ++to) {
					if (to == dealer) continue;
					com.isend(req, to, 0, send_buffers[idx][to].data(), num_switches, nullptr);
				}
			} else {
				com.recv(dealer, 0, bits.data(), num_switches, nullptr);
			}
		}
		mpi::wait_all(req.begin(), req.end());
		com.runtime_mani->cnt_round += 1;
	}
	return h;
}

/*
 * Instantiate keller shuffle resources from descriptor. Called from mpc_comm::prepare.
 * Uses Benes_network: route, decompose, task_decompose, desttask_to_permtask.
 */
template <typename mpc_int>
inline void instantiate_keller_shuffle_resources(mpc_comm<mpc_int>& com,
	const keller_shuffle_descriptor& d) {
	auto& pool = keller_shuffle_detail::get_keller_pool<mpc_int>(&com);
	const int sz = d.sz;
	const int len = d.len > 0 ? d.len : 1;
	auto key = std::make_pair(sz, len);
	pool[key].push(instantiate_keller_shuffle_handle(com, sz, len, d.participants));
}


/*
 * Offline: registers keller shuffle resource in manifest. No execution.
 */
template <typename mpc_int>
void keller_shuffle_off(mpc_comm<mpc_int>& com, int sz,
	mpc_manifest<mpc_int>* mani, int len = 1,
	const std::vector<int>& participants = {}) {
	if (!mani) {
		throw std::runtime_error("keller_shuffle_off: mani must be non-null (use prepare flow)");
	}
	mani->security = combine_security_model(mani->security, com.security());
	int logn = 0;
	while ((1 << logn) < sz) ++logn;
	int depth = 2 * logn - 1;
	const int batch_size = 1;
	size_t num_batches = static_cast<size_t>((depth + batch_size - 1) / batch_size);
	keller_shuffle_descriptor d;
	d.sz = sz;
	d.len = len;
	d.participants = keller_shuffle_detail::normalize_keller_participants(
		participants, com.n, com.thres);
	mani->keller_shuffle_descriptors.push_back(d);
	// One multiplication per 2-input switch per vector slot.
	mani->cnt_rand_double += d.participants.size() * num_batches * (sz / 2) * len;
	if (com.is_malicious()) {
		// Packed b(1-b)=0 check for all switch bits during prepare.
		mani->cnt_rand_double += d.participants.size() * num_batches * (sz / 2);
	}
}

/*
 * Online phase: fetches stored handle and applies shuffle.
 */
template <typename mpc_int>
void keller_shuffle_on(mpc_comm<mpc_int>& com, vectors<mpc_int>& val, int sz) {
	auto& pool = keller_shuffle_detail::get_keller_pool<mpc_int>(&com);
	auto key = std::make_pair(sz, val.len);
	auto it = pool.find(key);
	if (it == pool.end() || it->second.empty()) {
		throw std::runtime_error("keller_shuffle_on: no shuffle resource (call prepare after keller_shuffle_off)");
	}
	keller_shuffle_handle<mpc_int> h = std::move(it->second.front());
	it->second.pop();
	for (const auto& precomputed : h.perm_precomputed) {
		keller_shuffle_detail::keller_permute_row_online(com, val, precomputed);
	}
	if (com.is_malicious()) {
		com.flush_malicious_verifications();
	}
}

/*
 * Overload for array of vectors.
 */
template <typename mpc_int>
void keller_shuffle_on(mpc_comm<mpc_int>& com, vectors<mpc_int> val[], int sz) {
	auto& pool = keller_shuffle_detail::get_keller_pool<mpc_int>(&com);
	size_t len = val[0].size();
	for (int i = 0; i < sz; ++i) {
		if ((size_t)val[i].size() != len) {
			throw std::runtime_error("keller_shuffle_on: all vectors must have same length");
		}
	}
	auto key = std::make_pair(sz, static_cast<int>(len));
	auto it = pool.find(key);
	if (it == pool.end() || it->second.empty()) {
		throw std::runtime_error("keller_shuffle_on: no shuffle resource (call prepare after keller_shuffle_off)");
	}
	keller_shuffle_handle<mpc_int> h = std::move(it->second.front());
	it->second.pop();
	vectors<mpc_int> flat_val(sz, len);
	for (int i = 0; i < sz; ++i) {
		for (size_t j = 0; j != len; ++j) {
			flat_val[i][j] = val[i].at(j);
		}
	}
	for (const auto& precomputed : h.perm_precomputed) {
		keller_shuffle_detail::keller_permute_row_online(com, flat_val, precomputed);
	}
	if (com.is_malicious()) {
		com.flush_malicious_verifications();
	}
	for (int i = 0; i < sz; ++i) {
		for (size_t j = 0; j != len; ++j) {
			val[i].at(j) = flat_val[i][j];
		}
	}
}

/*
 * Offline phase: registers keller shuffle resource. Requires mani != nullptr.
 */
template <typename mpc_int>
void keller_shuffle(mpc_comm<mpc_int>& com, int sz,
	mpc_manifest<mpc_int>* mani, int len = 1,
	const std::vector<int>& participants = {}) {
	if (!mani) {
		throw std::runtime_error("keller_shuffle: mani must be non-null for offline");
	}
	keller_shuffle_off(com, sz, mani, len, participants);
}

/*
 * Online phase: fetches handle from pool and applies shuffle.
 */
template <typename mpc_int>
void keller_shuffle(mpc_comm<mpc_int>& com, vectors<mpc_int>& val, int sz) {
	keller_shuffle_on(com, val, sz);
}

template <typename mpc_int>
void keller_shuffle(mpc_comm<mpc_int>& com, vectors<mpc_int> val[], int sz) {
	keller_shuffle_on(com, val, sz);
}
