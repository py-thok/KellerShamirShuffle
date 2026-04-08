/*
 * Shuffle protocol with linear online communication (semi-honest chain).
 *
 * Offline (shuffle_2 with mani): Only registers in manifest. No execution.
 * Prepare: Instantiates shuffle_2 resources.
 * Online: Assumes prepare was run. Throws if resource not available.
 */

#pragma once

#include <vector>
#include <map>
#include <queue>
#include <utility>
#include <tuple>

#include "mpc_global.h"
#include "mpc_communicator.h"
#include "mpc_manifest.h"
#include "shuffle_menu.h"
#include "Benes_network.h"
#include "my_permute.h"
#include "shuffle.h"

/*
 * Handle to a shuffle_2 resource. Contains:
 * - r_1, pi_n_r_n: secret shared (same on all)
 * - perm_handles: for permute_on during prepare instantiation (π_i(r_i))
 * - my_perm: this party's permutation (plaintext, for online local apply)
 * - my_z: this party's z_i (plaintext, P_2..P_n only; P_1 has empty)
 */
template <typename mpc_int>
struct shuffle_2_handle {
	vectors<mpc_int> r_1;           // ⟦r_1⟧
	vectors<mpc_int> pi_n_r_n;      // ⟦π_n(r_n)⟧
	std::vector<perm_mat_handle<mpc_int>> perm_handles;  // for offline permute_on
	std::vector<int> my_perm;      // this party's π (destination form)
	vectors<mpc_int> my_z;         // this party's z_i (P_2..P_n only)

	bool valid() const { return !perm_handles.empty() && r_1.size() > 0; }
	int size() const { return static_cast<int>(perm_handles.size()); }
};

namespace my_shuffle_2_detail {
	template <typename mpc_int>
	using shuffle_2_pool_key = std::tuple<int, int, int>;  // (sz, len, batch_size)

	template <typename mpc_int>
	std::map<mpc_comm<mpc_int>*, std::map<shuffle_2_pool_key<mpc_int>,
		std::queue<shuffle_2_handle<mpc_int>>>>& get_shuffle_2_pool_map() {
		static std::map<mpc_comm<mpc_int>*, std::map<shuffle_2_pool_key<mpc_int>,
			std::queue<shuffle_2_handle<mpc_int>>>> pool;
		return pool;
	}

	template <typename mpc_int>
	std::map<shuffle_2_pool_key<mpc_int>, std::queue<shuffle_2_handle<mpc_int>>>&
	get_shuffle_2_pool(mpc_comm<mpc_int>* com) {
		return get_shuffle_2_pool_map<mpc_int>()[com];
	}

	template <typename mpc_int>
	std::vector<int> make_random_perm(int sz, std::mt19937& eng) {
		std::vector<int> perm(sz);
		for (int i = 0; i < sz; ++i) perm[i] = i;
		std::shuffle(perm.begin(), perm.end(), eng);
		return perm;
	}
}

/*
 * Clear shuffle_2 resources for a communicator. Called from mpc_comm::clear_resource.
 */
template <typename mpc_int>
inline void clear_shuffle_2_resources(mpc_comm<mpc_int>* com) {
	my_shuffle_2_detail::get_shuffle_2_pool_map<mpc_int>().erase(com);
}

namespace my_shuffle_2_detail {
	template <typename mpc_int>
	inline void apply_perm_local(const std::vector<int>& perm, mpc_int* val, size_t sz, size_t len) {
		std::vector<mpc_int> tmp(sz * len);
		for (size_t i = 0; i < sz; ++i) {
			int src = perm[i];
			for (size_t k = 0; k < len; ++k) {
				tmp[i * len + k] = val[src * len + k];
			}
		}
		for (size_t i = 0; i < sz * len; ++i) val[i] = tmp[i];
	}
}

/*
 * Instantiate shuffle_2 resources from descriptor. Called from mpc_comm::prepare.
 */
template <typename mpc_int>
inline void instantiate_shuffle_2_resources(mpc_comm<mpc_int>& com,
	const shuffle_descriptor& d) {
	const int n = com.n;
	const int sz = d.sz;
	const int len = d.len > 0 ? d.len : 1;
	const int batch_size = d.batch_size;
	auto& pool = my_shuffle_2_detail::get_shuffle_2_pool<mpc_int>(&com);
	auto key = std::make_tuple(sz, len, batch_size);

	int logn = 0;
	while ((1 << logn) < sz) ++logn;
	if ((1 << logn) != sz) {
		throw std::runtime_error("instantiate_shuffle_2_resources: sz must be power of 2");
	}
	if (len <= 0) {
		throw std::runtime_error("instantiate_shuffle_2_resources: len must be positive");
	}

	const size_t total = static_cast<size_t>(sz) * len;

	shuffle_2_handle<mpc_int> h;

	// Each P_i samples π_i uniformly
	std::vector<std::vector<int>> perms(n);
	for (int i = 0; i < n; ++i) {
		if (com.me == i) {
			perms[i] = my_shuffle_2_detail::make_random_perm<mpc_int>(sz, com.eng);
		} else {
			perms[i].resize(sz);
		}
	}
	h.my_perm = perms[com.me];

	// Π_perm: create perm_mat for each party (for offline permute_on)
	h.perm_handles.reserve(n);
	mpc_manifest<mpc_int>* mani = nullptr;  // prepare context: rounds go to runtime_mani
	DECLARE_MANIFEST(mpc_int);
	DO_PARALLEL_MANI(com);
	for (int i = 0; i < n; ++i) {
		auto ph = create_perm_mat_resource(com, i, perms[i], sz, batch_size);
		h.perm_handles.push_back(std::move(ph));
		STAGE_PARALLEL_MANI(com);
	}
	END_PARALLEL_MANI(com);

	// Generate ⟦r_i⟧ for i=1..n
	std::vector<vectors<mpc_int>> r(n + 1);
	for (int i = 1; i <= n; ++i) {
		r[i].init(sz, len);
		com.fetch_rand(total, r[i].data());
	}

	// ⟦π_i(r_i)⟧ ← Π_perm(P_i: π_i, ⟦r_i⟧) for i=1..n (permute_on in offline)
	std::vector<vectors<mpc_int>> pi_r(n + 1);
	DO_PARALLEL_MANI(com);
	for (int i = 1; i <= n; ++i) {
		pi_r[i].init(sz, len);
		for (size_t j = 0; j < total; ++j) pi_r[i].at(j) = r[i].at(j);
		permute_on(com, pi_r[i], h.perm_handles[i - 1]);
		STAGE_PARALLEL_MANI(com);
	}
	END_PARALLEL_MANI(com);

	// Store r_1 and π_n(r_n)
	h.r_1.init(sz, len);
	for (size_t j = 0; j < total; ++j) h.r_1.at(j) = r[1].at(j);
	h.pi_n_r_n.init(sz, len);
	for (size_t j = 0; j < total; ++j) h.pi_n_r_n.at(j) = pi_r[n].at(j);

	// z_i = π_{i-1}(r_{i-1}) - r_i for i=2..n; open ⟦z_i⟧ to P_i (party i-1)
	DO_PARALLEL_MANI(com);
	for (int i = 2; i <= n; ++i) {
		vectors<mpc_int> z_i(sz, len);
		for (size_t j = 0; j < total; ++j) {
			z_i.at(j) = pi_r[i - 1].at(j) - r[i].at(j);
		}
		com.recon_for(i - 1, z_i.data(), total);  // P_i = party i-1
		if (com.me == i - 1) {
			h.my_z.init(sz, len);
			for (size_t j = 0; j < total; ++j) h.my_z.at(j) = z_i.at(j);
		}
		STAGE_PARALLEL_MANI(com);
	}
	END_PARALLEL_MANI(com);

	pool[key].push(std::move(h));
}

/*
 * shuffle_2(mani != nullptr): Manifest mode. Registers shuffle_2 resource in manifest.
 * shuffle_2(mani == nullptr): Online execution. Fetches handle from pool and applies.
 *
 * All offline resource instantiation is done by mpc_comm::prepare via
 * instantiate_shuffle_2_resources.
 */
template <typename mpc_int>
void shuffle_2(mpc_comm<mpc_int>& com, int sz, int len, int batch_size,
	mpc_manifest<mpc_int>* mani) {
	if (!mani) {
		throw std::runtime_error("shuffle_2: use shuffle_2(com, val, sz, batch_size) for online execution");
	}
	int logn = 0;
	while ((1 << logn) < sz) ++logn;
	int depth = 2 * logn - 1;
	size_t num_batches = static_cast<size_t>((depth + batch_size - 1) / batch_size);
	shuffle_descriptor d;
	d.sz = sz;
	d.len = len;
	d.batch_size = batch_size;
	mani->shuffle_2_descriptors.push_back(d);
	mani->cnt_rand += com.n * sz * len;
	// permute_row_online uses reduce which needs rand_double: n * num_batches * sz * len
	mani->cnt_rand_double += com.n * num_batches * sz * len;
}

template <typename mpc_int>
void shuffle_2(mpc_comm<mpc_int>& com, vectors<mpc_int>& val,
	int sz, int batch_size) {
	const int n = com.n;
	const int me = com.me;
	const size_t len = val.len;
	const size_t total = static_cast<size_t>(sz) * len;

	auto& pool = my_shuffle_2_detail::get_shuffle_2_pool<mpc_int>(&com);
	auto key = std::make_tuple(sz, static_cast<int>(len), batch_size);
	auto it = pool.find(key);
	if (it == pool.end() || it->second.empty()) {
		throw std::runtime_error("shuffle_2: no shuffle_2 resource (call prepare after shuffle_2 offline)");
	}
	shuffle_2_handle<mpc_int> h = std::move(it->second.front());
	it->second.pop();

	if (h.r_1.len != len) {
		throw std::runtime_error("shuffle_2: handle len mismatch");
	}

	// ⟦z_1⟧ = ⟦x⟧ - ⟦r_1⟧
	for (size_t j = 0; j < total; ++j) val.at(j) -= h.r_1.at(j);

	// Open z_1 to P_1 (party 0)
	com.recon_for(0, val.data(), total);

	// P_1 (me==0): y_1 = π_1(z_1), send to P_2
	// P_i (me=1..n-2): recv y_{i-1}, y_i = π_i(z_i + y_{i-1}), send to P_{i+1}
	// P_n (me==n-1): recv y_{n-1}, y_n = π_n(z_n + y_{n-1}), broadcast y_n
	std::vector<mpc_int> y_prev(total), y_curr(total);

	if (me == 0) {
		// P_1: val contains z_1 (plaintext after recon_for)
		my_shuffle_2_detail::apply_perm_local<mpc_int>(h.my_perm, val.data(), sz, len);
		for (size_t j = 0; j < total; ++j) y_curr[j] = val.at(j);
		com.send(1, 0, y_curr.data(), total);
	} else if (me >= 1 && me <= n - 2) {
		// P_i: recv y_{i-1} from P_{i-1}
		com.recv(me - 1, 0, y_prev.data(), total);
		// y_i = π_i(z_i + y_{i-1})
		for (size_t j = 0; j < total; ++j) y_curr[j] = h.my_z.at(j) + y_prev[j];
		my_shuffle_2_detail::apply_perm_local<mpc_int>(h.my_perm, y_curr.data(), sz, len);
		com.send(me + 1, 0, y_curr.data(), total);
	} else if (me == n - 1) {
		// P_n: recv y_{n-1} from P_{n-1}
		com.recv(n - 2, 0, y_prev.data(), total);
		// y_n = π_n(z_n + y_{n-1})
		for (size_t j = 0; j < total; ++j) y_curr[j] = h.my_z.at(j) + y_prev[j];
		my_shuffle_2_detail::apply_perm_local<mpc_int>(h.my_perm, y_curr.data(), sz, len);
	}
	// send/recv don't update cnt_round; chain has n-1 rounds, broadcast adds 1
	com.runtime_mani->cnt_round += (n - 1) + 1;

	// All: P_n broadcasts y_n; others receive
	com.broadcast(y_curr.data(), total, n - 1);

	// ⟦x'⟧ = y_n + ⟦π_n(r_n)⟧
	for (size_t j = 0; j < total; ++j) val.at(j) = y_curr[j] + h.pi_n_r_n.at(j);
}

/*
 * Overload for array of vectors. Does not take mani.
 */
template <typename mpc_int>
void shuffle_2(mpc_comm<mpc_int>& com, vectors<mpc_int> val[],
	int sz, int batch_size) {
	size_t len = val[0].size();
	for (int i = 0; i < sz; ++i) {
		if (val[i].size() != len) {
			throw std::runtime_error("shuffle_2: all vectors must have same length");
		}
	}
	vectors<mpc_int> flat_val(sz, len);
	for (int i = 0; i < sz; ++i) {
		for (size_t j = 0; j != len; ++j) {
			flat_val[i][j] = val[i].at(j);
		}
	}
	shuffle_2(com, flat_val, sz, batch_size);
	for (int i = 0; i < sz; ++i) {
		for (size_t j = 0; j != len; ++j) {
			val[i].at(j) = flat_val[i][j];
		}
	}
}

/*
 * Offline phase: registers shuffle_2 resource. Requires mani != nullptr.
 */
template <typename mpc_int>
void my_shuffle_2(mpc_comm<mpc_int>& com, int sz, int len, int batch_size,
	mpc_manifest<mpc_int>* mani) {
	if (!mani) {
		throw std::runtime_error("my_shuffle_2: mani must be non-null for offline");
	}
	shuffle_2(com, sz, len, batch_size, mani);
}

/*
 * Online phase: fetches handle from pool and applies shuffle. Does not take mani.
 */
template <typename mpc_int>
void my_shuffle_2(mpc_comm<mpc_int>& com, vectors<mpc_int>& val,
	int sz, int batch_size) {
	shuffle_2(com, val, sz, batch_size);
}

template <typename mpc_int>
void my_shuffle_2(mpc_comm<mpc_int>& com, vectors<mpc_int> val[],
	int sz, int batch_size) {
	shuffle_2(com, val, sz, batch_size);
}
