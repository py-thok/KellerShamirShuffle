#pragma once

#include <vector>
#include "mpc_communicator.h"
#include "shuffle.h"


template <typename mpc_int>
bool test_my_big_matrix_shuffle(mpc_comm<mpc_int>& com)
{
	const int num_test(100), max_len(100);
	for (int _(0); _ != num_test; ++_) {
		int len = std::uniform_int_distribution<int>(2, max_len)(com.eng);
		mpi::broadcast(com.world, len, 0);
		std::cout << "Test my::shuffle: " << _ << ", len = " << len << std::endl;
		std::vector<mpc_int> vec(len), ans;
		for (int i(0); i != len; ++i) {
			vec[i] = rand_uniform(mpc_int(), com.eng);
		}
		com.share(0, vec.data(), len);
		ans = vec;
		mpc_manifest<mpc_int> mani = {};
		
		// simulate
		auto permat = my::fetch_big_permat(com, len, &mani);
		my::bit_permat_shuffle(com, vec.data(), permat, len, &mani);

		// real
		com.prepare(mani, false, false);
		permat = my::fetch_big_permat(com, len);
		my::bit_permat_shuffle(com, vec.data(), permat, len);
		// check
		com.recon(vec, vec.size());
		com.recon(ans, ans.size());
		if (!check_shuffle(ans, vec)) {
			std::cout << "Failed." << std::endl;
			return false;
		}
		std::cout << "Passed." << std::endl;
	}
	return true;
}

template <typename mpc_int>
bool test_my_permute(mpc_comm<mpc_int>& com)
{
	const int num_test(100), max_len(15);
	for (int _(0); _ != num_test; ++_) {
		int loglen = std::uniform_int_distribution<int>(2, max_len)(com.eng);
		mpi::broadcast(com.world, loglen, 0);
		int len = 1 << loglen;
		const int batch = 4;
		int who = std::uniform_int_distribution<int>(0, com.n - 1)(com.eng);
		mpi::broadcast(com.world, who, 0);

		if (com.me == 0) std::cout << "Test my::permute: " << _ << ", len = " << len << ", who = " << who << "          \r" << std::flush;
		std::vector<mpc_int> vec(len), ans;
		for (int i(0); i != len; ++i) {
			vec[i] = rand_uniform(mpc_int(), com.eng);
		}
		std::vector<int> perm(len);
		for (int i(0); i != len; ++i) perm[i] = i;
		std::shuffle(perm.begin(), perm.end(), com.eng);
		mpi::broadcast(com.world, perm.data(), len, 0);

		com.share(0, vec.data(), len);
		ans = vec;
		mpc_manifest<mpc_int> mani = {};

		// simulate
		//for (int i(0); i != len; ++i) std::cout << perm[i] << " ";
		//std::cout << std::endl;
		std::vector<BenesNetwork::permutation> perm_task;
		if (com.me == who) {
			std::vector<int> dest(len);
			for (int i(0); i != len; ++i) dest[perm[i]] = i;
			BenesNetwork::Benes_network net = BenesNetwork::route(loglen, dest);
			perm_task = BenesNetwork::decompose(net, batch);
			BenesNetwork::desttask_to_permtask(len, perm_task);
		}
		my::permute(com, who, vec.data(), perm_task, len, batch, &mani);
		// real
		com.prepare(mani);
		my::permute(com, who, vec.data(), perm_task, len, batch);

		// check
		com.recon(vec, vec.size());
		com.recon(ans, ans.size());
		for (int i(0); i != len; ++i) {
			if (ans[perm[i]] != vec[i]) {
				if (com.me == 0) {
					std::cout << "Failed." << std::endl;
					for (int i(0); i != len; ++i) std::cout << vec[i] << " ";
					std::cout << std::endl;
				}
				return false;
			}
		}
	}
	if (com.me == 0) std::cout << std::endl << "Passed." << std::endl;
	return true;
}
