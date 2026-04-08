/**
 * GTest suite for keller_shuffle (batch_size=1 fixed).
 * Run with: mpiexec -n 5 test_keller_shuffle
 * Requires at least 3 parties (n>=3).
 */

#include <gtest/gtest.h>
#include <boost/mpi.hpp>

#include "global.h"
#include "field_int.h"
#include "secret_share.h"
#include "random_dis.h"
#include "mpc_communicator.h"
#include "mpc_communicator.ipp"
#include "mpc_manifest.h"
#include "keller_shuffle.h"

namespace mpi = boost::mpi;

using mpc_int = field_int_128;

static mpi::environment* g_env = nullptr;
static mpi::communicator* g_world = nullptr;

class KellerShuffleTest : public ::testing::Test {
protected:
    void SetUp() override {
        if (!g_env || !g_world) {
            GTEST_SKIP() << "MPI not initialized (run with mpiexec)";
        }
        if (g_world->size() < 3) {
            GTEST_SKIP() << "Need at least 3 MPI ranks, got " << g_world->size();
        }
        com = std::make_unique<mpc_comm<mpc_int>>(*g_env, *g_world);
    }

    std::unique_ptr<mpc_comm<mpc_int>> com;
};

TEST_F(KellerShuffleTest, PrepareThenShuffle) {
    const int sz = 64, len = 2;

    std::vector<mpc_int> plain(sz * len);
    if (com->me == 0) {
        for (int i = 0; i < sz * len; ++i) plain[i] = static_cast<int>(i + 1);
    }
    mpi::broadcast(com->world, plain.data(), sz * len, 0);

    mpc_manifest<mpc_int> mani = {};
    keller_shuffle(*com, sz, &mani, len);
    com->prepare(mani);

    vectors<mpc_int> val(sz, len);
    for (int i = 0; i < sz; ++i)
        for (int j = 0; j < len; ++j)
            val[i][j] = plain[i * len + j];
    com->share(0, val.data(), sz * len);

    keller_shuffle(*com, val, sz);

    com->recon(val.data(), sz * len);

    std::vector<mpc_int> sorted_plain(plain.begin(), plain.end());
    std::vector<mpc_int> sorted_val(val.size());
    for (size_t i = 0; i < val.size(); ++i) sorted_val[i] = val.data()[i];
    std::sort(sorted_plain.begin(), sorted_plain.end());
    std::sort(sorted_val.begin(), sorted_val.end());
    EXPECT_EQ(sorted_plain, sorted_val);
}

TEST_F(KellerShuffleTest, PrepareThenShuffleArrayOfVectors) {
    const int sz = 64, len = 2;

    std::vector<mpc_int> plain(sz * len);
    if (com->me == 0) {
        for (int i = 0; i < sz * len; ++i) plain[i] = static_cast<int>(i + 100);
    }
    mpi::broadcast(com->world, plain.data(), sz * len, 0);

    mpc_manifest<mpc_int> mani = {};
    keller_shuffle(*com, sz, &mani, len);
    com->prepare(mani);

    vectors<mpc_int> flat_val(sz, len);
    for (int i = 0; i < sz; ++i)
        for (int j = 0; j < len; ++j)
            flat_val[i][j] = plain[i * len + j];
    com->share(0, flat_val.data(), sz * len);

    std::vector<vectors<mpc_int>> val(sz);
    for (int i = 0; i < sz; ++i) {
        val[i].init(1, len);
        for (int j = 0; j < len; ++j)
            val[i].at(j) = flat_val[i][j];
    }

    keller_shuffle(*com, val.data(), sz);

    for (int i = 0; i < sz; ++i)
        for (int j = 0; j < len; ++j)
            flat_val[i][j] = val[i].at(j);
    com->recon(flat_val.data(), sz * len);

    std::vector<mpc_int> sorted_plain(plain.begin(), plain.end());
    std::vector<mpc_int> sorted_result(flat_val.size());
    for (size_t i = 0; i < flat_val.size(); ++i) sorted_result[i] = flat_val.data()[i];
    std::sort(sorted_plain.begin(), sorted_plain.end());
    std::sort(sorted_result.begin(), sorted_result.end());
    EXPECT_EQ(sorted_plain, sorted_result);
}

int main(int argc, char* argv[]) {
    ::testing::InitGoogleTest(&argc, argv);
    mpi::environment env(argc, argv);
    mpi::communicator world;
    g_env = &env;
    g_world = &world;
    int result = RUN_ALL_TESTS();
    g_env = nullptr;
    g_world = nullptr;
    return result;
}
