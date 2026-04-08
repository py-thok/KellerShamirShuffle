/**
 * GTest suite for my_shuffle_2_auto.
 * Run with: mpiexec -n 5 test_my_shuffle_auto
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
#include "opt_batch_table.h"
#include "my_shuffle_auto.h"

namespace mpi = boost::mpi;

using mpc_int = field_int_128;

static mpi::environment* g_env = nullptr;
static mpi::communicator* g_world = nullptr;

class MyShuffleAutoTest : public ::testing::Test {
protected:
    void SetUp() override {
        if (!g_env || !g_world) {
            GTEST_SKIP() << "MPI not initialized (run with mpiexec)";
        }
        if (g_world->size() < 3) {
            GTEST_SKIP() << "Need at least 3 MPI ranks, got " << g_world->size();
        }
        com = std::make_unique<mpc_comm<mpc_int>>(*g_env, *g_world);
        // Build table with entries needed for tests
        table.data[{64, 1}] = 6;
        table.data[{64, 2}] = 6;
        table.data[{32, 2}] = 5;
    }

    std::unique_ptr<mpc_comm<mpc_int>> com;
    opt_batch_table table;
};

TEST_F(MyShuffleAutoTest, Shuffle2AutoPrepareThenShuffle) {
    const int sz = 64, len = 2;

    mpc_manifest<mpc_int> mani = {};
    my_shuffle_2_auto(*com, sz, len, &mani, table);
    com->prepare(mani);

    std::vector<mpc_int> plain(sz * len);
    if (com->me == 0) {
        for (int i = 0; i < sz * len; ++i) plain[i] = static_cast<int>(i + 1);
    }
    mpi::broadcast(com->world, plain.data(), sz * len, 0);

    vectors<mpc_int> val(sz, len);
    for (int i = 0; i < sz; ++i)
        for (int j = 0; j < len; ++j)
            val[i][j] = plain[i * len + j];
    com->share(0, val.data(), sz * len);

    my_shuffle_2_auto(*com, val, sz, table);

    com->recon(val.data(), sz * len);

    std::vector<mpc_int> sorted_plain(plain.begin(), plain.end());
    std::vector<mpc_int> sorted_val(val.size());
    for (size_t i = 0; i < val.size(); ++i) sorted_val[i] = val.data()[i];
    std::sort(sorted_plain.begin(), sorted_plain.end());
    std::sort(sorted_val.begin(), sorted_val.end());
    EXPECT_EQ(sorted_plain, sorted_val);
}

TEST_F(MyShuffleAutoTest, Shuffle2AutoThrowsWhenNotFound) {
    opt_batch_table empty_table;
    empty_table.data[{64, 1}] = 6;  // has (64,1) but not (64, 999)

    mpc_manifest<mpc_int> mani = {};
    EXPECT_THROW(
        my_shuffle_2_auto(*com, 64, 999, &mani, empty_table),
        std::runtime_error
    );
}

TEST_F(MyShuffleAutoTest, Shuffle2AutoBatchSizeCappedAtDepth) {
    // Table has batch_size=99 for sz=4 (depth=3). Should cap to 3.
    opt_batch_table cap_table;
    cap_table.data[{4, 1}] = 99;  // batch_size 99 > depth 3

    mpc_manifest<mpc_int> mani = {};
    my_shuffle_2_auto(*com, 4, 1, &mani, cap_table);
    com->prepare(mani);

    std::vector<mpc_int> plain(4);
    if (com->me == 0) {
        for (int i = 0; i < 4; ++i) plain[i] = static_cast<int>(i + 1);
    }
    mpi::broadcast(com->world, plain.data(), 4, 0);

    vectors<mpc_int> val(4, 1);
    for (int i = 0; i < 4; ++i) val[i][0] = plain[i];
    com->share(0, val.data(), 4);

    my_shuffle_2_auto(*com, val, 4, cap_table);

    com->recon(val.data(), 4);

    std::vector<mpc_int> sorted_plain(plain.begin(), plain.end());
    std::vector<mpc_int> sorted_val(val.size());
    for (size_t i = 0; i < val.size(); ++i) sorted_val[i] = val.data()[i];
    std::sort(sorted_plain.begin(), sorted_plain.end());
    std::sort(sorted_val.begin(), sorted_val.end());
    EXPECT_EQ(sorted_plain, sorted_val);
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
