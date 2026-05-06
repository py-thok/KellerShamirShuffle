/*
 * Semi-honest linear-online shuffle from mine.pdf, instantiated with the
 * Keller permutation protocol as the offline permutation backend.
 *
 * Offline: sample per-party masks and Keller permutations, then open z_i to P_i.
 * Online: run the linear chain y_i = pi_i(z_i + y_{i-1}) in the clear.
 */

#pragma once

#include <map>
#include <queue>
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
	vectors<mpc_int> r1;
	vectors<mpc_int> pi_last_r_last;
	vectors<mpc_int> local_z;
	std::vector<int> local_perm;
	bool has_local_z = false;

	bool valid() const {
		return sz > 0 && len > 0 && !local_perm.empty()
			&& r1.size() > 0 && pi_last_r_last.size() > 0;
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

	inline std::vector<int> all_participants(int n) {
		std::vector<int> participants;
		participants.reserve(n);
		for (int i = 0; i != n; ++i) participants.push_back(i);
		return participants;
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
	const size_t total = static_cast<size_t>(sz) * len;

	keller_based_shuffle_handle<mpc_int> h;
	h.sz = sz;
	h.len = len;
	keller_shuffle_handle<mpc_int> perm_handle =
		instantiate_keller_shuffle_handle(com, sz, len,
			keller_based_shuffle_detail::all_participants(n));
	h.local_perm = perm_handle.local_perm;

	std::vector<vectors<mpc_int>> r(n), pi_r(n);
	for (int party = 0; party != n; ++party) {
		r[party].init(sz, len);
		pi_r[party].init(sz, len);
		com.fetch_rand(total, r[party].data());
		for (size_t pos = 0; pos != total; ++pos) {
			pi_r[party].at(pos) = r[party].at(pos);
		}
		keller_shuffle_detail::keller_permute_row_online(
			com, pi_r[party], perm_handle.perm_precomputed[party]);
	}

	h.r1 = r[0];
	h.pi_last_r_last = pi_r[n - 1];
	for (int party = 1; party != n; ++party) {
		vectors<mpc_int> z_i(sz, len);
		for (size_t pos = 0; pos != total; ++pos) {
			z_i.at(pos) = pi_r[party - 1].at(pos) - r[party].at(pos);
		}
		com.recon_for(party, z_i.data(), total);
		if (com.me == party) {
			h.local_z = z_i;
			h.has_local_z = true;
		}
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
	mani->cnt_rand += static_cast<size_t>(com.n) * sz * len;
	mani->cnt_rand_double += static_cast<size_t>(com.n) * depth * sz * len;
}

template <typename mpc_int>
[[noreturn]] inline void keller_based_shuffle_on_malicious(
	mpc_comm<mpc_int>&, vectors<mpc_int>&, int) {
	throw std::logic_error(
		"keller_based_our_shuffle malicious online chain verification is not implemented");
}

template <typename mpc_int>
inline void keller_based_shuffle_on(mpc_comm<mpc_int>& com, vectors<mpc_int>& val, int sz) {
	if (com.is_malicious()) {
		keller_based_shuffle_on_malicious(com, val, sz);
	}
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
	if (com.me > 0 && !h.has_local_z) {
		throw std::runtime_error("keller_based_shuffle_on: missing local z_i");
	}

	const size_t total = val.size();
	for (size_t pos = 0; pos != total; ++pos) {
		val.at(pos) -= h.r1.at(pos);
	}
	com.recon_for(0, val.data(), total);

	std::vector<mpc_int> y_prev(total), y_curr(total);
	if (com.me == 0) {
		keller_based_shuffle_detail::apply_public_perm_in_place(val, h.local_perm);
		for (size_t pos = 0; pos != total; ++pos) y_curr[pos] = val.at(pos);
		if (com.n > 1) {
			com.send(1, 0, y_curr.data(), total);
		}
	} else if (com.me < com.n - 1) {
		com.recv(com.me - 1, 0, y_prev.data(), total);
		for (size_t pos = 0; pos != total; ++pos) {
			y_curr[pos] = h.local_z.at(pos) + y_prev[pos];
		}
		vectors<mpc_int> tmp(sz, h.len);
		for (size_t pos = 0; pos != total; ++pos) tmp.at(pos) = y_curr[pos];
		keller_based_shuffle_detail::apply_public_perm_in_place(tmp, h.local_perm);
		for (size_t pos = 0; pos != total; ++pos) y_curr[pos] = tmp.at(pos);
		com.send(com.me + 1, 0, y_curr.data(), total);
	} else if (com.n > 1) {
		com.recv(com.n - 2, 0, y_prev.data(), total);
		for (size_t pos = 0; pos != total; ++pos) {
			y_curr[pos] = h.local_z.at(pos) + y_prev[pos];
		}
		vectors<mpc_int> tmp(sz, h.len);
		for (size_t pos = 0; pos != total; ++pos) tmp.at(pos) = y_curr[pos];
		keller_based_shuffle_detail::apply_public_perm_in_place(tmp, h.local_perm);
		for (size_t pos = 0; pos != total; ++pos) y_curr[pos] = tmp.at(pos);
	}

	com.runtime_mani->cnt_round += static_cast<size_t>(com.n);
	com.broadcast(y_curr.data(), total, com.n - 1);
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
[[noreturn]] inline void keller_based_our_shuffle_malicious(
	mpc_comm<mpc_int>& com, vectors<mpc_int>& val, int sz) {
	keller_based_shuffle_on_malicious(com, val, sz);
}
