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
#include "shuffle_menu.h"
#include "Benes_network.h"
#include "vectors.h"

namespace BenesNetwork {}  // ensure Benes_network.h is included

/*
 * Precomputed permutation matrices for one party (batch_size=1).
 * Equivalent to permute_row_precomputed but defined here to avoid shuffle.h.
 */
template <typename mpc_int>
struct keller_perm_precomputed {
	int sz = 0;
	int batch = 1;  // always 1 for Keller
	std::vector<vectors<mpc_int>> permat_batches;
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
		std::vector<int> participants;
		participants.reserve(thres + 1);
		for (int i = 0; i <= thres; ++i) {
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
		if ((int)normalized.size() < thres + 1) {
			throw std::runtime_error("keller_shuffle: participant subset must contain at least t+1 parties");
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

	template <typename mpc_int>
	std::vector<int> make_random_perm(int sz, std::mt19937& eng) {
		std::vector<int> perm(sz);
		for (int i = 0; i < sz; ++i) perm[i] = i;
		std::shuffle(perm.begin(), perm.end(), eng);
		return perm;
	}

	/*
	 * Apply one party's precomputed permutation to val.
	 * Uses BenesNetwork::task_decompose(logn, 1) and permat_batches.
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
			vectors<mpc_int> vec(val.len, sz), next_vec(val.len, sz);
			std::vector<int> map(sz);
			int next = 0;
			int batch_sz = static_cast<int>(task[0].size());
			for (const std::vector<int>& touched : task) {
				for (int v : touched) {
					for (size_t pack = 0; pack != val.len; ++pack) {
						vec[pack][next] = val[v][pack];
					}
					map[v] = next;
					++next;
				}
			}
			const vectors<mpc_int>& permat = precomputed.permat_batches[bat];
			for (size_t pack = 0; pack != val.len; ++pack) {
				for (int i = 0; i != sz; ++i) {
					int base = (i / batch_sz) * batch_sz;
					for (int j = 0; j != batch_sz; ++j) {
						next_vec[pack][i] += permat[i][j] * vec[pack][base + j];
					}
				}
			}
			com.reduce(next_vec.data(), next_vec.size());
			for (size_t pack = 0; pack != val.len; ++pack) {
				for (int i = 0; i != sz; ++i) {
					val[i][pack] = next_vec[pack][map[i]];
				}
			}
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
	std::vector<std::vector<int>> maps(all_tasks.size(), std::vector<int>(sz));
	std::vector<int> batch_sizes(all_tasks.size(), 0);
	for (size_t bat = 0; bat != all_tasks.size(); ++bat) {
		const auto& task = all_tasks[bat];
		int next = 0;
		batch_sizes[bat] = static_cast<int>(task[0].size());
		for (const std::vector<int>& touched : task) {
			for (int v : touched) {
				maps[bat][v] = next++;
			}
		}
	}
	for (size_t idx = 0; idx != normalized_participants.size(); ++idx) {
		const int party = normalized_participants[idx];
		std::vector<int> perm = keller_shuffle_detail::make_random_perm<mpc_int>(sz, com.eng);
		if (com.me == party) {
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
		precomputed.permat_batches.resize(all_tasks.size());
		for (size_t bat = 0; bat != all_tasks.size(); ++bat) {
			precomputed.permat_batches[bat].init(sz, batch_sizes[bat]);
		}
		h.perm_precomputed.push_back(std::move(precomputed));
	}

	for (size_t bat = 0; bat != all_tasks.size(); ++bat) {
		const int batch_sz = batch_sizes[bat];
		const size_t flat_sz = static_cast<size_t>(sz) * batch_sz;
		std::vector<mpi::request> req;
		std::vector<std::vector<std::vector<mpc_int>>> send_buffers(normalized_participants.size());
		for (size_t idx = 0; idx != normalized_participants.size(); ++idx) {
			const int dealer = normalized_participants[idx];
			vectors<mpc_int>& permat = h.perm_precomputed[idx].permat_batches[bat];
			if (com.me == dealer) {
				send_buffers[idx].assign(n, std::vector<mpc_int>(flat_sz));
				for (int row = 0; row != sz; ++row) {
					for (int col = 0; col != batch_sz; ++col) {
						permat[row][col] = mpc_int(0);
					}
				}
				for (int row = 0; row != sz; ++row) {
					permat[maps[bat][row]][maps[bat][perm_tasks[idx][bat][row]] % batch_sz] = mpc_int(1);
				}
				for (size_t pos = 0; pos != flat_sz; ++pos) {
					polynomial<mpc_int> P = com.sss.share(permat.data()[pos], com.eng);
					permat.data()[pos] = P(dealer + 1);
					for (int to = 0; to != n; ++to) {
						if (to == dealer) continue;
						send_buffers[idx][to][pos] = P(to + 1);
					}
				}
				for (int to = 0; to != n; ++to) {
					if (to == dealer) continue;
					com.isend(req, to, 0, send_buffers[idx][to].data(), flat_sz, nullptr);
				}
			} else {
				com.recv(dealer, 0, permat.data(), flat_sz, nullptr);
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
	// rand_double for reduce in online phase: one Beaver triple per element per batch.
	mani->cnt_rand_double += d.participants.size() * num_batches * sz * len;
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
