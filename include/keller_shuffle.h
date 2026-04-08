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

	bool valid() const { return !perm_precomputed.empty(); }
	int size() const { return static_cast<int>(perm_precomputed.size()); }
};

namespace keller_shuffle_detail {
	template <typename mpc_int>
	using keller_pool_key = std::pair<int, int>;  // (sz, len)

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
 * Instantiate keller shuffle resources from descriptor. Called from mpc_comm::prepare.
 * Uses Benes_network: route, decompose, task_decompose, desttask_to_permtask.
 */
template <typename mpc_int>
inline void instantiate_keller_shuffle_resources(mpc_comm<mpc_int>& com,
	const keller_shuffle_descriptor& d) {
	const int n = com.n;
	const int sz = d.sz;
	const int len = d.len > 0 ? d.len : 1;
	const int batch_size = 1;  // Keller: fixed
	auto& pool = keller_shuffle_detail::get_keller_pool<mpc_int>(&com);
	auto key = std::make_pair(sz, len);

	int logn = 0;
	while ((1 << logn) < sz) ++logn;
	if ((1 << logn) != sz) {
		throw std::runtime_error("instantiate_keller_shuffle_resources: sz must be power of 2");
	}

	keller_shuffle_handle<mpc_int> h;
	h.perm_precomputed.reserve(n);
	mpc_manifest<mpc_int>* mani = nullptr;
	DECLARE_MANIFEST(mpc_int);
	DO_PARALLEL_MANI(com);
	for (int i = 0; i < n; ++i) {
		std::vector<int> perm = keller_shuffle_detail::make_random_perm<mpc_int>(sz, com.eng);
		keller_perm_precomputed<mpc_int> precomputed;
		{
			const int me = com.me;
			std::vector<BenesNetwork::permutation> perm_task;
			if (me == i) {
				std::vector<int> dest(sz);
				for (int j = 0; j != sz; ++j) dest[perm[j]] = j;
				BenesNetwork::Benes_network bn = BenesNetwork::route(logn, dest);
				perm_task = BenesNetwork::decompose(bn, batch_size);
				BenesNetwork::desttask_to_permtask(sz, perm_task);
			} else {
				perm_task.resize(2 * logn - 1, BenesNetwork::permutation(sz));
			}
			const auto& all_tasks = BenesNetwork::task_decompose(logn, batch_size);
			precomputed.sz = sz;
			precomputed.batch = batch_size;
			precomputed.permat_batches.clear();
			for (size_t bat = 0; bat != all_tasks.size(); ++bat) {
				const auto& task = all_tasks[bat];
				std::vector<int> map(sz);
				int next = 0;
				int batch_sz = static_cast<int>(task[0].size());
				for (const std::vector<int>& touched : task) {
					for (int v : touched) {
						map[v] = next;
						++next;
					}
				}
				vectors<mpc_int> permat(sz, task[0].size());
				if (me == i) {
					for (int j = 0; j != sz; ++j) {
						permat[map[j]][map[perm_task[bat][j]] % batch_sz] = mpc_int(1);
					}
				}
				com.share(i, permat.data(), permat.size());
				precomputed.permat_batches.push_back(std::move(permat));
			}
		}
		h.perm_precomputed.push_back(std::move(precomputed));
		STAGE_PARALLEL_MANI(com);
	}
	END_PARALLEL_MANI(com);
	pool[key].push(std::move(h));
}


/*
 * Offline: registers keller shuffle resource in manifest. No execution.
 */
template <typename mpc_int>
void keller_shuffle_off(mpc_comm<mpc_int>& com, int sz,
	mpc_manifest<mpc_int>* mani, int len = 1) {
	if (!mani) {
		throw std::runtime_error("keller_shuffle_off: mani must be non-null (use prepare flow)");
	}
	int logn = 0;
	while ((1 << logn) < sz) ++logn;
	int depth = 2 * logn - 1;
	const int batch_size = 1;
	size_t num_batches = static_cast<size_t>((depth + batch_size - 1) / batch_size);
	keller_shuffle_descriptor d;
	d.sz = sz;
	d.len = len;
	mani->keller_shuffle_descriptors.push_back(d);
	// rand_double for reduce in online phase: one Beaver triple per element per batch.
	mani->cnt_rand_double += com.n * num_batches * sz * len;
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
	mpc_manifest<mpc_int>* mani, int len = 1) {
	if (!mani) {
		throw std::runtime_error("keller_shuffle: mani must be non-null for offline");
	}
	keller_shuffle_off(com, sz, mani, len);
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
