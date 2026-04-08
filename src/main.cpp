#include <iostream>
#include <boost/mpi.hpp>
#include <boost/numeric/ublas/matrix.hpp>
#include <boost/numeric/ublas/io.hpp>
#include <boost/qvm/mat_operations.hpp>

#include "global.h"
#include "field_int.h"
#include "secret_share.h"
#include "random_dis.h"
#include "mpc_communicator.ipp"
#include "field_matrix.h"
#include "or_polynomial.h"
#include "Benes_network.h"
#include "my_permute.h"
#include "shuffle.h"
#include "test_shuffle.h"

namespace mpi = boost::mpi;
std::mt19937 eng;

template <typename mpc_int>
bool test_mpc_recon(mpc_comm<mpc_int>& com) {
	mpc_int val[100];

	for (int _(0); _ != 100; ++_) {
		for (int i(0); i != 100; ++i) val[i] = i;
		com.share(0, val, 100);
		std::vector<int> who;
		bool used[10] = {};
		while (who.size() <= com.thres + 1) {
			int r = rand() % 10;
			if (used[r]) continue;
			used[r] = true;
			who.push_back(r);
		}
		for (int i : who) std::cout << i << " ";
		com.recon(who, val, 100);
		std::cout << ": " << val[99] << std::endl;
	}
	return false;
}

#include "example.h"

int main(int argc, char* argv[]) {
	mpi::environment env;
	mpi::communicator world;

#ifdef RUN_EXAMPLE
	exmaple_mul(env, world);
#endif

	return 0;
}
