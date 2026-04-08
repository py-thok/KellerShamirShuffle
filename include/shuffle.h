#pragma once

#include "mpc_communicator.h"
#include "Benes_network.h"
#include "math_gadget.h"

namespace my {
	/*
	* Create a random permutation matrix for m elements.
	*/
	template <typename mpc_int>
	vectors<mpc_int> fetch_big_permat(mpc_comm<mpc_int>& com, int m, 
		mpc_manifest<mpc_int>* mani = nullptr)
	{
		const int a = 2, b = 3;
		int N = 1, M = b * m, logN = 0;
		while (N < a * m) {
			N <<= 1;
			++logN;
		}
		vectors<mpc_int> mat(M, N);
		com.fetch_rand_selvec(M, logN, mat.data(), nullptr, mani);
		vectors<mpc_int> summat = mat;

		// Step 1 : pre-sum along each column
		for (int i(0); i != N; ++i) { // column
			for (int j(1); j != M; ++j) { // row
				summat[j][i] += summat[j - 1][i];
			}
		}
		com.mul(mat.data(), summat.data(), summat.data(), mat.size(), mani);
		
		// Step 2 : sum along each row of summat.
		std::vector<mpc_int> rowsum(M);
		for (int i(0); i != M; ++i) { // row
			for (int j(0); j != N; ++j) { // column
				rowsum[i] += summat[i][j];
			}
		}
		com.recon(rowsum, M, mani);

		//// Step 3 �� pick out the rows with element 1.
		std::vector<int> rowind;
		rowind.reserve(m);
		for (int i(0); i != M; ++i) {
			if (rowsum[i] == mpc_int(1) || mani) {
				rowind.push_back(i);
				if (rowind.size() == m) break;
			}
		}
		if (rowind.size() != m) {
			// Fail. Retry.
			return fetch_big_permat(com, m, mani);
		}

		//// Step 4 : sum along the column.
		std::vector<mpc_int> colsum(N);
		for (int i(0); i != N; ++i) { // column
			for (int j(0); j != m; ++j) { // row
				colsum[i] += mat[rowind[j]][i];
			}
		}

		// Step 5 : pick out the columns with elemen 1.
		com.recon(colsum, N, mani);
		std::vector<int> colind;
		colind.reserve(m);
		for (int i(0); i != N; ++i) {
			if (colsum[i] == mpc_int(1) || mani) {
				colind.push_back(i);
				if (colind.size() == m) break;
			}
		}
		
		// Step 6 : pick out the elements at cross and return.
		for (int i(0); i != m; ++i) {
			for (int j(0); j != m; ++j) {
				mat[i][j] = mat[rowind[i]][colind[j]];
			}
		}
		mat.resize(m, m);
		return mat;
	}

	/*
	* Use the big permutation matrix to shuffle vector val[].
	* I.e. apply matrix product by (permat x val)
	*/
	template <typename mpc_int>
	void bit_permat_shuffle(mpc_comm<mpc_int>& com, 
		mpc_int val[], const vectors<mpc_int>& permat,
		int m, mpc_manifest<mpc_int> *mani = nullptr)
	{
		std::vector<mpc_int> res(m);
		for (int i(0); i != m; ++i) {
			for (int j(0); j != m; ++j) {
				res[i] += permat[i][j] * val[j];
			}
		}
		com.reduce(res.data(), m, mani);
		if (!mani) {
			memcpy(res.data(), val, m * sizeof(mpc_int));
		}
	}

	template <typename mpc_int>
	void permute(mpc_comm<mpc_int>& com, int who,
		mpc_int val[], std::vector<BenesNetwork::permutation>& perm_task,
		int sz, int batch, mpc_manifest<mpc_int> *mani = nullptr)
	{
		int logsz(1);
		while ((1 << logsz) < sz) ++logsz;
		if ((1 << logsz) != sz) {
			std::cerr << "my::permute: sz must be power of two." << std::endl;
			throw std::runtime_error("my::permute: sz must be power of two.");
		}
		const auto& all_tasks = BenesNetwork::task_decompose(logsz, batch);
		std::vector<int> inv_map(sz), map(sz);
		for (int bat(0); bat != all_tasks.size(); ++bat) {
			const auto& task = all_tasks[bat];
			std::vector<mpc_int> vec(sz), next_vec(sz);
			int next(0), batch_sz(task[0].size());
			for (const std::vector<int>& touched : task) {
				for (int v : touched) {
					vec[next] = val[v];
					inv_map[next] = v; // map the position back.
					map[v] = next;
					++next;
				}
			}
			vectors<mpc_int> permat(sz, task[0].size());
			if (com.me == who) { // the one that possesses the permutation as input.
				for (int i(0); i != sz && !mani; ++i) {
					permat[map[i]][map[perm_task[bat][i]] % batch_sz] = mpc_int(1);
				}
			}
			com.share(who, permat.data(), permat.size(), mani);
			// permute according to permat.
			for (int i(0); i != sz; ++i) {
				int base(i / batch_sz * batch_sz);
				for (int j(0); j != batch_sz; ++j) {
					next_vec[i] += permat[i][j] * vec[base + j];
				}
			}
			com.reduce(next_vec.data(), sz, mani);
			// map the element back to their position.
			for (int i(0); i != sz && !mani; ++i) {
				val[i] = next_vec[map[i]];
			}
		}
	}

	template <typename mpc_int>
	void permute_row(mpc_comm<mpc_int>& com, int who,
		vectors<mpc_int>& val, std::vector<BenesNetwork::permutation>& perm_task,
		int batch, mpc_manifest<mpc_int>* mani = nullptr)
	{
		int sz = val.num;
		int logsz(1);
		while ((1 << logsz) < sz) ++logsz;
		if ((1 << logsz) != sz) {
			std::cerr << "my::permute: sz must be power of two." << std::endl;
			throw std::runtime_error("my::permute: sz must be power of two.");
		}
		const auto& all_tasks = BenesNetwork::task_decompose(logsz, batch);
		std::vector<int> inv_map(sz), map(sz);
		for (int bat(0); bat != all_tasks.size(); ++bat) {
			const auto& task = all_tasks[bat];
			vectors<mpc_int> vec(val.len, sz), next_vec(val.len, sz);
			int next(0), batch_sz(task[0].size());
			for (const std::vector<int>& touched : task) {
				for (int v : touched) {
					for (int pack(0); pack != val.len; ++pack) {
						vec[pack][next] = val[v][pack];
					}
					inv_map[next] = v; // map the position back.
					map[v] = next;
					++next;
				}
			}
			vectors<mpc_int> permat(sz, task[0].size());
			if (com.me == who) { // the one that possesses the permutation as input.
				for (int i(0); i != sz && !mani; ++i) {
					permat[map[i]][map[perm_task[bat][i]] % batch_sz] = mpc_int(1);
				}
			}
			com.share(who, permat.data(), permat.size(), mani);
			// permute according to permat.
			for (int pack(0); pack != val.len; ++pack) {
				for (int i(0); i != sz; ++i) {
					int base(i / batch_sz * batch_sz);
					for (int j(0); j != batch_sz; ++j) {
						next_vec[pack][i] += permat[i][j] * vec[pack][base + j];
					}
				}
			}
			com.reduce(next_vec.data(), next_vec.size(), mani);
			// map the element back to their position.
			for (int pack(0); pack != val.len; ++pack) {
				for (int i(0); i != sz && !mani; ++i) {
					val[i][pack] = next_vec[pack][map[i]];
				}
			}
		}
	}

	/*
	 * Precomputed perm_mat resource. Instantiated in mpc_comm::prepare.
	 * Holds secret-shared permutation matrices for each batch.
	 */
	template <typename mpc_int>
	struct permute_row_precomputed {
		int sz = 0;
		int batch = 0;
		std::vector<vectors<mpc_int>> permat_batches;
	};

	/*
	 * Online phase: apply precomputed permutation matrices to val.
	 * Requires precomputed from prepare instantiation (perm_mat resource).
	 */
	template <typename mpc_int>
	void permute_row_online(mpc_comm<mpc_int>& com,
		vectors<mpc_int>& val, const permute_row_precomputed<mpc_int>& precomputed)
	{
		int sz = precomputed.sz;
		int batch = precomputed.batch;
		if (val.num != (size_t)sz) {
			throw std::runtime_error("my::permute_row_online: val.num must match precomputed.sz");
		}
		int logsz(1);
		while ((1 << logsz) < sz) ++logsz;
		const auto& all_tasks = BenesNetwork::task_decompose(logsz, batch);
		for (int bat(0); bat != all_tasks.size(); ++bat) {
			const auto& task = all_tasks[bat];
			vectors<mpc_int> vec(val.len, sz), next_vec(val.len, sz);
			std::vector<int> map(sz);
			int next(0), batch_sz(task[0].size());
			for (const std::vector<int>& touched : task) {
				for (int v : touched) {
					for (int pack(0); pack != val.len; ++pack) {
						vec[pack][next] = val[v][pack];
					}
					map[v] = next;
					++next;
				}
			}
			const vectors<mpc_int>& permat = precomputed.permat_batches[bat];
			for (int pack(0); pack != val.len; ++pack) {
				for (int i(0); i != sz; ++i) {
					int base(i / batch_sz * batch_sz);
					for (int j(0); j != batch_sz; ++j) {
						next_vec[pack][i] += permat[i][j] * vec[pack][base + j];
					}
				}
			}
			com.reduce(next_vec.data(), next_vec.size());
			for (int pack(0); pack != val.len; ++pack) {
				for (int i(0); i != sz; ++i) {
					val[i][pack] = next_vec[pack][map[i]];
				}
			}
		}
	}


	//template <typename mpc_int>
	//void shuffle(mpc_comm<mpc_int>& com,
	//	mpc_int val[],
	//	shuffle_menu<mpc_int>& menu,
	//	mpc_manifest<mpc_int>* mani = nullptr)
	//{
	//	int logsz = menu.logsz, batch = menu.batch;
	//	int sz(1 << logsz);
	//	const auto& all_tasks = BenesNetwork::task_decompose(logsz, batch);
	//	std::vector<int> inv_map(sz), map(sz);
	//	for (auto& mult : menu.multiplier) {
	//		for (int bat(0); bat != all_tasks.size(); ++bat) {
	//			const auto& task = all_tasks[bat];
	//			std::vector<mpc_int> vec(sz), next_vec(sz);
	//			int next(0), batch_sz(task[0].size());
	//			for (const std::vector<int>& touched : task) {
	//				for (int v : touched) {
	//					vec[next] = val[v];
	//					inv_map[next] = v; // map the position back.
	//					map[v] = next;
	//					++next;
	//				}
	//			}
	//			vectors<mpc_int>& permat(mult[bat]);
	//			// permute according to permat.
	//			for (int i(0); i != sz; ++i) {
	//				int base(i / batch_sz * batch_sz);
	//				for (int j(0); j != batch_sz; ++j) {
	//					next_vec[i] += permat[i][j] * vec[base + j];
	//				}
	//			}
	//			com.reduce(next_vec.data(), sz, mani);
	//			// map the element back to their position.
	//			for (int i(0); i != sz && !mani; ++i) {
	//				val[i] = next_vec[map[i]];
	//			}
	//		}
	//	}
	//}

	//template <typename mpc_int>
	//void shuffle(mpc_comm<mpc_int>& com,
	//	mpc_int val[],
	//	int sz, int batch, mpc_manifest<mpc_int>* mani = nullptr)
	//{
	//	int logsz = math_gadget::log2(sz);
	//	shuffle_menu<mpc_int> menu = com.fetch_rand_shuffle(sz, 1, batch, com.n - 1, mani);
	//	shuffle(com, val, menu, mani);
	//}

}
