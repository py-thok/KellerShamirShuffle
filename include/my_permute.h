/*
 * Permutation protocol based on Benes network decomposition.
 *
 * Offline (permute_off): Only registers resource in manifest. No execution.
 * Prepare: Instantiates perm_mat resources (Benes + share matrices).
 * Online (permute_on): Applies precomputed matrices. Assumes prepare was run;
 *   throws if resource not instantiated.
 *
 * Permutation format: perm[i] = j means output i gets from input j (destination form).
 */

#pragma once

#include <vector>
#include <map>

#include "mpc_global.h"
#include "mpc_communicator.h"
#include "mpc_manifest.h"
#include "Benes_network.h"
#include "shuffle.h"

/*
 * Precomputed data from permute_off (internal type).
 */
template <typename mpc_int>
using perm_mat = my::permute_row_precomputed<mpc_int>;

/*
 * Handle to a perm_mat resource. Returned by permute_off; used by permute_on.
 * Resource is instantiated when prepare(mani) is called.
 */
template <typename mpc_int>
struct perm_mat_handle {
	mpc_comm<mpc_int>* com = nullptr;
	size_t index = 0;

	bool valid() const { return com != nullptr; }
	const perm_mat<mpc_int>& get() const;
};

namespace my_permute_detail {
	template <typename mpc_int>
	std::map<mpc_comm<mpc_int>*, std::vector<perm_mat<mpc_int>>>& get_perm_mat_store_map() {
		static std::map<mpc_comm<mpc_int>*, std::vector<perm_mat<mpc_int>>> store;
		return store;
	}
	template <typename mpc_int>
	std::vector<perm_mat<mpc_int>>& get_perm_mat_store(mpc_comm<mpc_int>* com) {
		return get_perm_mat_store_map<mpc_int>()[com];
	}
}

template <typename mpc_int>
inline const perm_mat<mpc_int>& perm_mat_handle<mpc_int>::get() const {
	auto& store = my_permute_detail::get_perm_mat_store<mpc_int>(com);
	if (index >= store.size()) {
		throw std::runtime_error("perm_mat_handle: resource not instantiated (call prepare first)");
	}
	return store[index];
}

/*
 * Clear perm_mat resources for a communicator. Called from mpc_comm::clear_resource.
 */
template <typename mpc_int>
inline void clear_perm_mat_resources(mpc_comm<mpc_int>* com) {
	my_permute_detail::get_perm_mat_store_map<mpc_int>().erase(com);
}

/*
 * Offline: registers perm_mat resource in manifest. No execution.
 * Returns handle for permute_on. Resource instantiated in prepare().
 */
template <typename mpc_int>
perm_mat_handle<mpc_int> permute_off(mpc_comm<mpc_int>& com, int permuter,
	const std::vector<int>& perm, int sz, int batch_size,
	mpc_manifest<mpc_int>* mani, int len) {
	if (!mani) {
		throw std::runtime_error("permute_off: mani must be non-null (use prepare flow)");
	}
	if (com.me == permuter && (int)perm.size() != sz) {
		throw std::runtime_error("permute_off: perm size must match sz");
	}
	int logn = 0;
	while ((1 << logn) < sz) ++logn;
	if ((1 << logn) != sz) {
		throw std::runtime_error("permute_off: sz must be power of 2");
	}
	int depth = 2 * logn - 1;
	size_t num_batches = static_cast<size_t>((depth + batch_size - 1) / batch_size);
	perm_mat_descriptor d;
	d.permuter = permuter;
	d.perm = perm;
	d.sz = sz;
	d.batch_size = batch_size;
	d.len = len;
	mani->perm_mat_descriptors.push_back(d);
	// permute_row_online uses reduce: num_batches * sz * len (Beaver triples)
	mani->cnt_rand_double += num_batches * sz * len;
	return perm_mat_handle<mpc_int>{&com, mani->perm_mat_descriptors.size() - 1};
}

/*
 * Instantiate perm_mat resource. Called only from mpc_comm::prepare.
 * Performs the actual work (Benes decomposition + share permutation matrices).
 */
template <typename mpc_int>
inline perm_mat_handle<mpc_int> create_perm_mat_resource(mpc_comm<mpc_int>& com,
	int permuter, const std::vector<int>& perm, int sz, int batch_size) {
	const int me = com.me;
	if (me == permuter && (int)perm.size() != sz) {
		throw std::runtime_error("create_perm_mat_resource: perm size must match sz");
	}
	int logn = 0;
	while ((1 << logn) < sz) ++logn;
	if ((1 << logn) != sz) {
		throw std::runtime_error("create_perm_mat_resource: sz must be power of 2");
	}
	std::vector<BenesNetwork::permutation> perm_task;
	if (me == permuter) {
		std::vector<int> dest(sz);
		for (int i(0); i != sz; ++i) dest[perm[i]] = i;
		BenesNetwork::Benes_network bn = BenesNetwork::route(logn, dest);
		perm_task = BenesNetwork::decompose(bn, batch_size);
		BenesNetwork::desttask_to_permtask(sz, perm_task);
	} else {
		perm_task.resize((2 * logn - 1 + batch_size - 1) / batch_size,
			BenesNetwork::permutation(sz));
	}
	perm_mat<mpc_int> precomputed;
	{
		int batch = batch_size;
		int logsz = logn;
		const auto& all_tasks = BenesNetwork::task_decompose(logsz, batch);
		precomputed.sz = sz;
		precomputed.batch = batch;
		precomputed.permat_batches.clear();
		for (int bat(0); bat != (int)all_tasks.size(); ++bat) {
			const auto& task = all_tasks[bat];
			std::vector<int> map(sz);
			int next(0), batch_sz((int)task[0].size());
			for (const std::vector<int>& touched : task) {
				for (int v : touched) {
					map[v] = next;
					++next;
				}
			}
			vectors<mpc_int> permat(sz, task[0].size());
			if (me == permuter) {
				for (int i(0); i != sz; ++i) {
					permat[map[i]][map[perm_task[bat][i]] % batch_sz] = mpc_int(1);
				}
			}
			com.share(permuter, permat.data(), permat.size());
			precomputed.permat_batches.push_back(std::move(permat));
		}
	}
	auto& store = my_permute_detail::get_perm_mat_store<mpc_int>(&com);
	size_t idx = store.size();
	store.push_back(std::move(precomputed));
	return perm_mat_handle<mpc_int>{&com, idx};
}

/*
 * Instantiate perm_mat resource from descriptor. Called from mpc_comm::prepare.
 */
template <typename mpc_int>
inline void instantiate_perm_mat_resources(mpc_comm<mpc_int>& com,
	const perm_mat_descriptor& d) {
	create_perm_mat_resource(com, d.permuter, d.perm, d.sz, d.batch_size);
}

/*
 * Online: apply precomputed permutation matrices to val.
 * Assumes prepare() was executed. Throws if resource not instantiated.
 */
template <typename mpc_int>
void permute_on(mpc_comm<mpc_int>& com, vectors<mpc_int>& val,
	const perm_mat_handle<mpc_int>& handle) {
	my::permute_row_online(com, val, handle.get());
}

/*
 * Offline phase (manifest mode): registers perm_mat resource. Returns handle for permute_on.
 * Requires mani != nullptr.
 */
template <typename mpc_int>
perm_mat_handle<mpc_int> my_permute(mpc_comm<mpc_int>& com, int sz,
	int permuter, const std::vector<int>& perm, int batch_size,
	mpc_manifest<mpc_int>* mani, int len) {
	if (!mani) {
		throw std::runtime_error("my_permute: mani must be non-null for offline");
	}
	return permute_off(com, permuter, perm, sz, batch_size, mani, len);
}

/*
 * Online phase: applies precomputed permutation. Requires handle from permute_off.
 * Does not take mani.
 */
template <typename mpc_int>
void my_permute(mpc_comm<mpc_int>& com, vectors<mpc_int>& val,
	const perm_mat_handle<mpc_int>& handle) {
	permute_on(com, val, handle);
}

/*
 * Overload for array of vectors: val[i] is the i-th vector (length len).
 */
template <typename mpc_int>
void permute_on(mpc_comm<mpc_int>& com, vectors<mpc_int> val[],
	const perm_mat_handle<mpc_int>& handle) {
	const perm_mat<mpc_int>& precomputed = handle.get();
	int sz = precomputed.sz;
	size_t len(val[0].size());
	for (int i(0); i != sz; ++i) {
		if ((size_t)val[i].size() != len) {
			throw std::runtime_error("permute_on: all vectors must have same length");
		}
	}
	vectors<mpc_int> flat_val(sz, len);
	for (int i(0); i != sz; ++i) {
		for (size_t j(0); j != len; ++j) {
			flat_val[i][j] = val[i].at(j);
		}
	}
	permute_on(com, flat_val, handle);
	for (int i(0); i != sz; ++i) {
		for (size_t j(0); j != len; ++j) {
			val[i].at(j) = flat_val[i][j];
		}
	}
}

/*
 * Online phase (array of vectors overload). Does not take mani.
 */
template <typename mpc_int>
void my_permute(mpc_comm<mpc_int>& com, vectors<mpc_int> val[],
	const perm_mat_handle<mpc_int>& handle) {
	permute_on(com, val, handle);
}
