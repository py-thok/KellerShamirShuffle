/*
 * @article{lu2023rpm,
 *	title={Rpm: Robust anonymity at scale},
 *	author={Lu, Donghang and Kate, Aniket},
 *	journal={Proceedings on Privacy Enhancing Technologies},
 *	year={2023}
 *	}
 *
 * - n parties, m inputs
 * - q=16 iterations (fixed constant)
 * - Each iteration: sqrt(m) many sqrt(m)×sqrt(m) permutation matrices
 * - Each matrix = product of n permutation matrices (one per party)
 * - Verify each party's matrix: boolean, exactly one 1 per row and column
 * - Chunk m-long input into sqrt(m) segments of sqrt(m) length
 * - Apply permutation matrix to each segment, then public transpose
 *
 * Offline: O(m^2) computation, O(m^1.5) communication.
 * Does not use my_permute.h or Benes_network.
 */

#pragma once

#include <vector>
#include <map>
#include <queue>
#include <utility>
#include <random>
#include <algorithm>
#include <cmath>

#include "mpc_global.h"
#include "mpc_communicator.h"
#include "mpc_manifest.h"
#include "shuffle_menu.h"
#include "vectors.h"

constexpr int RPM_Q = 16;

/*
 * One precomputed composite permutation matrix (product of n parties' matrices)
 * for a single segment in one iteration.
 */
template <typename mpc_int>
struct rpm_segment_matrix {
	vectors<mpc_int> permat;  // sqrt_m × sqrt_m
};

/*
 * Handle to one rpm shuffle resource. Contains q iterations of sqrt_m composite matrices.
 */
template <typename mpc_int>
struct rpm_shuffle_handle {
	int sz = 0;
	std::vector<std::vector<rpm_segment_matrix<mpc_int>>> iteration_matrices;
	// iteration_matrices[iter][seg] = composite matrix for segment seg in iteration iter

	bool valid() const { return !iteration_matrices.empty(); }
};

namespace rpm_shuffle_detail {
	template <typename mpc_int>
	std::map<mpc_comm<mpc_int>*, std::map<int, std::queue<rpm_shuffle_handle<mpc_int>>>>&
	get_rpm_pool_map() {
		static std::map<mpc_comm<mpc_int>*, std::map<int, std::queue<rpm_shuffle_handle<mpc_int>>>> pool;
		return pool;
	}

	template <typename mpc_int>
	std::map<int, std::queue<rpm_shuffle_handle<mpc_int>>>&
	get_rpm_pool(mpc_comm<mpc_int>* com) {
		return get_rpm_pool_map<mpc_int>()[com];
	}

	template <typename mpc_int>
	std::vector<int> make_random_perm(int sz, std::mt19937& eng) {
		std::vector<int> perm(sz);
		for (int i = 0; i < sz; ++i) perm[i] = i;
		std::shuffle(perm.begin(), perm.end(), eng);
		return perm;
	}

	/*
	 * Create permutation matrix from permutation: perm[i]=j means row i has 1 at column j.
	 * Matrix M[i][j] = 1 iff perm[i] == j.
	 */
	template <typename mpc_int>
	vectors<mpc_int> perm_to_matrix(const std::vector<int>& perm) {
		const int s = static_cast<int>(perm.size());
		vectors<mpc_int> mat(s, s);
		for (int i = 0; i < s; ++i) {
			for (int j = 0; j < s; ++j) {
				mat[i][j] = (j == perm[i]) ? mpc_int(1) : mpc_int(0);
			}
		}
		return mat;
	}

	/*
	 * Verify that a reconstructed matrix is a valid permutation matrix:
	 * - each entry 0 or 1
	 * - each row has exactly one 1
	 * - each column has exactly one 1 (for square matrix)
	 */
	template <typename mpc_int>
	bool verify_perm_mat_structure(const vectors<mpc_int>& mat, int rows, int cols) {
		if (mat.num != (size_t)rows || mat.len != (size_t)cols) return false;
		for (int i = 0; i < rows; ++i) {
			mpc_int row_sum = 0;
			for (int j = 0; j < cols; ++j) {
				mpc_int x = mat[i][j];
				if (x != mpc_int(0) && x != mpc_int(1)) return false;
				row_sum += x;
			}
			if (row_sum != mpc_int(1)) return false;
		}
		if (rows == cols) {
			for (int j = 0; j < cols; ++j) {
				mpc_int col_sum = 0;
				for (int i = 0; i < rows; ++i) col_sum += mat[i][j];
				if (col_sum != mpc_int(1)) return false;
			}
		}
		return true;
	}

	/*
	 * Verify secret-shared permutation matrix: boolean and row/col sums.
	 * Uses x*(x-1)=0 for boolean; random linear combination for row/col sums.
	 */
	template <typename mpc_int>
	void verify_perm_mat_mpc(mpc_comm<mpc_int>& com, const vectors<mpc_int>& permat,
		mpc_manifest<mpc_int>* mani) {
		const int s = static_cast<int>(permat.num);
		if (permat.len != (size_t)s) {
			throw std::runtime_error("rpm: permat must be square");
		}
		// Boolean: x*(x-1)=0 for each entry
		std::vector<mpc_int> diff(s * s);
		for (int i = 0; i < s; ++i) {
			for (int j = 0; j < s; ++j) {
				diff[i * s + j] = permat[i][j];
			}
		}
		std::vector<mpc_int> prod(s * s);
		com.mul(diff.data(), diff.data(), prod.data(), s * s, mani);
		for (int i = 0; i < s * s; ++i) {
			prod[i] -= diff[i];
		}
		com.recon(prod.data(), s * s, mani);
		for (int i = 0; i < s * s; ++i) {
			if (prod[i] != mpc_int(0)) {
				throw std::runtime_error("rpm: permutation matrix verification failed (boolean)");
			}
		}
		// Row sums = 1: use random linear combination
		std::vector<mpc_int> row_sums(s);
		for (int i = 0; i < s; ++i) {
			row_sums[i] = 0;
			for (int j = 0; j < s; ++j) row_sums[i] += permat[i][j];
		}
		for (int i = 0; i < s; ++i) row_sums[i] -= mpc_int(1);
		std::vector<mpc_int> r_row(s);
		com.fetch_rand(s, r_row.data(), mani);
		com.recon(r_row.data(), s, mani);
		mpc_int check_row = 0;
		for (int i = 0; i < s; ++i) {
			check_row += r_row[i] * row_sums[i];
		}
		com.recon(check_row, mani);
		if (check_row != mpc_int(0)) {
			throw std::runtime_error("rpm: permutation matrix verification failed (row sum)");
		}
		// Column sums = 1: use random linear combination
		std::vector<mpc_int> col_sums(s);
		for (int j = 0; j < s; ++j) {
			col_sums[j] = 0;
			for (int i = 0; i < s; ++i) col_sums[j] += permat[i][j];
		}
		for (int j = 0; j < s; ++j) col_sums[j] -= mpc_int(1);
		std::vector<mpc_int> r_col(s);
		com.fetch_rand(s, r_col.data(), mani);
		com.recon(r_col.data(), s, mani);
		mpc_int check_col = 0;
		for (int j = 0; j < s; ++j) {
			check_col += r_col[j] * col_sums[j];
		}
		com.recon(check_col, mani);
		if (check_col != mpc_int(0)) {
			throw std::runtime_error("rpm: permutation matrix verification failed (col sum)");
		}
	}

	/*
	 * Matrix multiply: C = A * B, where A is s×s, B is s×s.
	 * C[i][j] = sum_k A[i][k] * B[k][j]
	 */
	template <typename mpc_int>
	vectors<mpc_int> matmul_mpc(mpc_comm<mpc_int>& com,
		const vectors<mpc_int>& A, const vectors<mpc_int>& B,
		mpc_manifest<mpc_int>* mani) {
		const int s = static_cast<int>(A.num);
		vectors<mpc_int> C(s, s);
		if (!mani) {
			for (int i = 0; i < s; ++i) {
				for (int j = 0; j < s; ++j) {
					C[i][j] = 0;
					for (int k = 0; k < s; ++k) {
						C[i][j] += A[i][k] * B[k][j];
					}	
				}
			}
		}
		com.reduce(C.data(), C.size(), mani);
		return C;
	}

	/*
	 * Apply permutation matrix permat (s×s) to segment of val.
	 * val has shape (total_sz, len). Segment seg covers rows [seg*s, (seg+1)*s).
	 * out[i] = sum_j permat[i][j] * val[seg*s + j]  for each column.
	 */
	template <typename mpc_int>
	void apply_segment_perm(mpc_comm<mpc_int>& com, vectors<mpc_int>& val,
		const rpm_segment_matrix<mpc_int>& segmat, int seg, int sqrt_m, int len,
		mpc_manifest<mpc_int>* mani = nullptr) {
		const int s = sqrt_m;
		const int base = seg * s;
		vectors<mpc_int> next_vec(s, len);
		for (size_t pack = 0; pack != (size_t)len; ++pack) {
			for (int i = 0; i < s; ++i) {
				next_vec[i][pack] = 0;
				for (int j = 0; j < s; ++j) {
					next_vec[i][pack] += segmat.permat[i][j] * val[base + j][pack];
				}
			}
		}
		com.reduce(next_vec.data(), next_vec.size(), mani);
		for (size_t pack = 0; pack != (size_t)len; ++pack) {
			for (int i = 0; i < s; ++i) {
				val[base + i][pack] = next_vec[i][pack];
			}
		}
	}

	/*
	 * Public transpose: treat val (m = sqrt_m^2 elements, each of len) as sqrt_m×sqrt_m matrix
	 * and transpose. val[i][pack] -> val[j][pack] where i = row*cols+col, j = col*rows+row.
	 */
	template <typename mpc_int>
	void apply_public_transpose(vectors<mpc_int>& val, int sqrt_m, int len) {
		const int s = sqrt_m;
		const int m = s * s;
		vectors<mpc_int> tmp(val);
		for (int i = 0; i < m; ++i) {
			int row = i / s, col = i % s;
			int j = col * s + row;
			for (size_t pack = 0; pack != (size_t)len; ++pack) {
				val[j][pack] = tmp[i][pack];
			}
		}
	}
}

/*
 * Clear rpm shuffle resources for a communicator.
 */
template <typename mpc_int>
inline void clear_rpm_shuffle_resources(mpc_comm<mpc_int>* com) {
	rpm_shuffle_detail::get_rpm_pool_map<mpc_int>().erase(com);
}

/*
 * Instantiate rpm shuffle resources from descriptor. Called from mpc_comm::prepare.
 */
template <typename mpc_int>
inline void instantiate_rpm_shuffle_resources(mpc_comm<mpc_int>& com,
	const rpm_shuffle_descriptor& d) {
	const int n = com.n;
	const int m = d.sz;

	int sqrt_m = static_cast<int>(std::sqrt(m));
	if (sqrt_m * sqrt_m != m) {
		throw std::runtime_error("rpm_shuffle: sz must be a perfect square");
	}
	int log_sqrt = 0;
	while ((1 << log_sqrt) < sqrt_m) ++log_sqrt;
	if ((1 << log_sqrt) != sqrt_m) {
		throw std::runtime_error("rpm_shuffle: sqrt(sz) must be power of 2");
	}

	auto& pool = rpm_shuffle_detail::get_rpm_pool<mpc_int>(&com);

	rpm_shuffle_handle<mpc_int> h;
	h.sz = m;
	h.iteration_matrices.resize(RPM_Q);

	mpc_manifest<mpc_int>* mani = nullptr;

	DECLARE_MANIFEST(mpc_int);
	DO_PARALLEL_MANI(com);

	for (int iter = 0; iter < RPM_Q; ++iter) {
		h.iteration_matrices[iter].resize(sqrt_m);
		for (int seg = 0; seg < sqrt_m; ++seg) {
			std::vector<vectors<mpc_int>> party_mats(n);
			{
				DECLARE_MANIFEST(mpc_int);
				DO_PARALLEL_MANI(com);
				for (int party = 0; party < n; ++party) {
					std::vector<int> perm = rpm_shuffle_detail::make_random_perm<mpc_int>(
						sqrt_m, com.eng);
					vectors<mpc_int> mat = rpm_shuffle_detail::perm_to_matrix<mpc_int>(perm);
					com.share(party, mat.data(), mat.size(), mani);
					rpm_shuffle_detail::verify_perm_mat_mpc(com, mat, mani);
					party_mats[party] = std::move(mat);
					STAGE_PARALLEL_MANI(com);
				}
				END_PARALLEL_MANI(com);
			}
			vectors<mpc_int> composite = party_mats[0];
			for (int party = 1; party < n; ++party) {
				composite = rpm_shuffle_detail::matmul_mpc(com, composite, party_mats[party], mani);
			}
			h.iteration_matrices[iter][seg].permat = std::move(composite);
			STAGE_PARALLEL_MANI(com);
		}
	}
	END_PARALLEL_MANI(com);

	pool[m].push(std::move(h));
}

/*
 * Offline: registers rpm shuffle resource in manifest. No execution.
 * len: vector length for rand_double (online phase reduce).
 */
template <typename mpc_int>
void rpm_shuffle_off(mpc_comm<mpc_int>& com, int sz, mpc_manifest<mpc_int>* mani, int len = 1) {
	if (!mani) {
		throw std::runtime_error("rpm_shuffle_off: mani must be non-null (use prepare flow)");
	}
	int sqrt_m = static_cast<int>(std::sqrt(sz));
	if (sqrt_m * sqrt_m != sz) {
		throw std::runtime_error("rpm_shuffle_off: sz must be a perfect square");
	}
	int log_sqrt = 0;
	while ((1 << log_sqrt) < sqrt_m) ++log_sqrt;
	if ((1 << log_sqrt) != sqrt_m) {
		throw std::runtime_error("rpm_shuffle_off: sqrt(sz) must be power of 2");
	}
	rpm_shuffle_descriptor d;
	d.sz = sz;
	d.len = len;
	mani->rpm_shuffle_descriptors.push_back(d);

	/*
	 * MPC resources consumed by instantiate_rpm_shuffle_resources (prepare phase).
	 * Per (iteration, segment): n verify_perm_mat_mpc + (n-1) matmul_mpc.
	 *
	 * verify_perm_mat_mpc (per party): mul(s^2) for boolean check -> s^2 rand_double;
	 *   fetch_rand(s) twice for row/col sum checks -> 2s rand.
	 * matmul_mpc (n-1 products): reduce(s^2) each -> s^2 rand_double.
	 *
	 * Total: RPM_Q * s segments * [n*s^2 + (n-1)*s^2] rand_double = RPM_Q*(2n-1)*s^3
	 *        RPM_Q * s segments * 2*n*s rand = RPM_Q*2*n*s^2
	 */
	int s = sqrt_m;
	int n = com.n;
	mani->cnt_rand_double += static_cast<size_t>(RPM_Q) * (2 * n - 1) * s * s * s;
	mani->cnt_rand += static_cast<size_t>(RPM_Q) * 2 * n * s * s;

	// rand_double for online phase: apply_segment_perm reduce uses s*len per segment
	mani->cnt_rand_double += static_cast<size_t>(RPM_Q) * s * s * len;
}

/*
 * Online phase: fetches stored handle and applies rpm shuffle.
 */
template <typename mpc_int>
void rpm_shuffle_on(mpc_comm<mpc_int>& com, vectors<mpc_int>& val, int sz) {
	auto& pool = rpm_shuffle_detail::get_rpm_pool<mpc_int>(&com);
	int len = static_cast<int>(val.len);
	auto it = pool.find(sz);
	if (it == pool.end() || it->second.empty()) {
		throw std::runtime_error("rpm_shuffle_on: no shuffle resource (call prepare after rpm_shuffle_off)");
	}
	rpm_shuffle_handle<mpc_int> h = std::move(it->second.front());
	it->second.pop();

	int sqrt_m = static_cast<int>(std::sqrt(sz));
	if (val.num != (size_t)sz || val.len != (size_t)len) {
		throw std::runtime_error("rpm_shuffle_on: val shape must match (sz, len)");
	}

	mpc_manifest<mpc_int>* mani = nullptr;
	DECLARE_MANIFEST(mpc_int);
	for (int iter = 0; iter < RPM_Q; ++iter) {
		DO_PARALLEL_MANI(com);
		for (int seg = 0; seg < sqrt_m; ++seg) {
			rpm_shuffle_detail::apply_segment_perm(com, val,
				h.iteration_matrices[iter][seg], seg, sqrt_m, len);
			STAGE_PARALLEL_MANI(com);
		}
		END_PARALLEL_MANI(com);
		rpm_shuffle_detail::apply_public_transpose(val, sqrt_m, len);
	}
}

/*
 * Overload for flat vectors: converts to (sz, len) and back.
 */
template <typename mpc_int>
void rpm_shuffle_on(mpc_comm<mpc_int>& com, vectors<mpc_int> val[], int sz) {
	size_t len = val[0].size();
	for (int i = 0; i < sz; ++i) {
		if (val[i].size() != len) {
			throw std::runtime_error("rpm_shuffle_on: all vectors must have same length");
		}
	}
	vectors<mpc_int> flat_val(sz, len);
	for (int i = 0; i < sz; ++i) {
		for (size_t j = 0; j != len; ++j) {
			flat_val[i][j] = val[i].at(j);
		}
	}
	rpm_shuffle_on(com, flat_val, sz);
	for (int i = 0; i < sz; ++i) {
		for (size_t j = 0; j != len; ++j) {
			val[i].at(j) = flat_val[i][j];
		}
	}
}

/*
 * Offline phase: registers rpm shuffle resource. Requires mani != nullptr.
 */
template <typename mpc_int>
void rpm_shuffle(mpc_comm<mpc_int>& com, int sz, mpc_manifest<mpc_int>* mani, int len = 1) {
	if (!mani) {
		throw std::runtime_error("rpm_shuffle: mani must be non-null for offline");
	}
	rpm_shuffle_off(com, sz, mani, len);
}

/*
 * Online phase: fetches handle from pool and applies shuffle.
 */
template <typename mpc_int>
void rpm_shuffle(mpc_comm<mpc_int>& com, vectors<mpc_int>& val, int sz) {
	rpm_shuffle_on(com, val, sz);
}

template <typename mpc_int>
void rpm_shuffle(mpc_comm<mpc_int>& com, vectors<mpc_int> val[], int sz) {
	rpm_shuffle_on(com, val, sz);
}
