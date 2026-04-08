/**
 * GTest suite for my_permute.
 * Run with: mpiexec -n 5 test_my_permute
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
#include "my_permute.h"

namespace mpi = boost::mpi;

using mpc_int = field_int_128;

static mpi::environment* g_env = nullptr;
static mpi::communicator* g_world = nullptr;

class MyPermuteTest : public ::testing::Test {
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

TEST_F(MyPermuteTest, VectorsOverload) {
    const int sz = 64, len = 2, permuter = 0, batch_size = 2;
    std::vector<mpc_int> plain(sz * len);
    std::vector<int> perm(sz);

    if (com->me == 0) {
        for (int i = 0; i < sz * len; ++i) plain[i] = static_cast<int>(i + 1);
        for (int i = 0; i < sz; ++i) perm[i] = i;
        std::shuffle(perm.begin(), perm.end(), com->eng);
    }
    mpi::broadcast(com->world, plain.data(), sz * len, 0);
    mpi::broadcast(com->world, perm.data(), sz, 0);

    mpc_manifest<mpc_int> mani = {};
    auto handle = permute_off(*com, permuter, perm, sz, batch_size, &mani, len);
    com->prepare(mani);

    vectors<mpc_int> val(sz, len);
    for (int i = 0; i < sz; ++i)
        for (int j = 0; j < len; ++j)
            val[i][j] = plain[i * len + j];

    com->share(0, val.data(), sz * len);

    my_permute(*com, val, handle);

    com->recon(val.data(), sz * len);

    for (int i = 0; i < sz; ++i) {
        for (int k = 0; k < len; ++k) {
            EXPECT_EQ(val[i][k], plain[perm[i] * len + k])
                << "i=" << i << " k=" << k;
        }
    }
}

TEST_F(MyPermuteTest, OfflineOnlinePhase) {
    const int sz = 64, len = 2, permuter = 0, batch_size = 2;
    std::vector<mpc_int> plain(sz * len);
    std::vector<int> perm(sz);

    if (com->me == 0) {
        for (int i = 0; i < sz * len; ++i) plain[i] = static_cast<int>(i + 100);
        for (int i = 0; i < sz; ++i) perm[i] = i;
        std::shuffle(perm.begin(), perm.end(), com->eng);
    }
    mpi::broadcast(com->world, plain.data(), sz * len, 0);
    mpi::broadcast(com->world, perm.data(), sz, 0);

    mpc_manifest<mpc_int> mani = {};
    auto handle = permute_off(*com, permuter, perm, sz, batch_size, &mani, len);
    com->prepare(mani);

    vectors<mpc_int> val(sz, len);
    for (int i = 0; i < sz; ++i)
        for (int j = 0; j < len; ++j)
            val[i][j] = plain[i * len + j];
    com->share(0, val.data(), sz * len);

    permute_on(*com, val, handle);

    com->recon(val.data(), sz * len);

    for (int i = 0; i < sz; ++i) {
        for (int k = 0; k < len; ++k) {
            EXPECT_EQ(val[i][k], plain[perm[i] * len + k])
                << "i=" << i << " k=" << k;
        }
    }
}

TEST_F(MyPermuteTest, PrepareThenOnline) {
    const int sz = 64, len = 2, permuter = 0, batch_size = 2;
    std::vector<mpc_int> plain(sz * len);
    std::vector<int> perm(sz);

    if (com->me == 0) {
        for (int i = 0; i < sz * len; ++i) plain[i] = static_cast<int>(i + 200);
        for (int i = 0; i < sz; ++i) perm[i] = i;
        std::shuffle(perm.begin(), perm.end(), com->eng);
    }
    mpi::broadcast(com->world, plain.data(), sz * len, 0);
    mpi::broadcast(com->world, perm.data(), sz, 0);

    // Manifest phase: register perm_mat resource
    mpc_manifest<mpc_int> mani = {};
    auto handle = permute_off(*com, permuter, perm, sz, batch_size, &mani, len);

    // Prepare: instantiate perm_mat resources
    com->prepare(mani);

    // Online: share val, then apply precomputed permutation
    vectors<mpc_int> val(sz, len);
    for (int i = 0; i < sz; ++i)
        for (int j = 0; j < len; ++j)
            val[i][j] = plain[i * len + j];
    com->share(0, val.data(), sz * len);

    permute_on(*com, val, handle);

    com->recon(val.data(), sz * len);

    for (int i = 0; i < sz; ++i) {
        for (int k = 0; k < len; ++k) {
            EXPECT_EQ(val[i][k], plain[perm[i] * len + k])
                << "i=" << i << " k=" << k;
        }
    }
}

// Helper: expected offline round complexity for single perm_mat (num_batches of share + prepare_rand_double).
static size_t expected_permute_rounds(int sz, int batch_size, int len) {
    int logn = 0;
    while ((1 << logn) < sz) ++logn;
    int depth = 2 * logn - 1;
    size_t num_batches = static_cast<size_t>((depth + batch_size - 1) / batch_size);
    size_t perm_mat_rounds = num_batches;
    size_t rand_double_rounds = (num_batches * sz * len * 2 > 0) ? 1u : 0u;
    return perm_mat_rounds + rand_double_rounds;
}

TEST_F(MyPermuteTest, OnlineRoundComplexity) {
    const int sz = 64, len = 2, permuter = 0, batch_size = 2;

    std::vector<int> perm(sz);
    if (com->me == 0) {
        for (int i = 0; i < sz; ++i) perm[i] = i;
        std::shuffle(perm.begin(), perm.end(), com->eng);
    }
    mpi::broadcast(com->world, perm.data(), sz, 0);

    mpc_manifest<mpc_int> mani = {};
    auto handle = permute_off(*com, permuter, perm, sz, batch_size, &mani, len);
    com->prepare(mani, false, false);

    // Expected: permute_row_online does one reduce (2 rounds) per batch.
    // Must pass len to permute_off so cnt_rand_double is allocated correctly.
    size_t num_batches = handle.get().permat_batches.size();
    size_t expected_online = num_batches * 2u;

    std::vector<mpc_int> plain(sz * len);
    if (com->me == 0) {
        for (int i = 0; i < sz * len; ++i) plain[i] = static_cast<int>(i + 1);
    }
    mpi::broadcast(com->world, plain.data(), sz * len, 0);

    vectors<mpc_int> val(sz, len);
    for (int i = 0; i < sz; ++i)
        for (size_t j = 0; j < len; ++j)
            val[i][j] = plain[i * len + j];
    com->share(0, val.data(), sz * len);

    com->clear_run_mani();
    size_t before = com->runtime_mani->cnt_round;
    permute_on(*com, val, handle);
    size_t after = com->runtime_mani->cnt_round;
    size_t actual_online = after - before;
    EXPECT_EQ(actual_online, expected_online)
        << "permute online: expected " << expected_online << " rounds (" << num_batches
        << " batches * 2), got " << actual_online;
}

TEST_F(MyPermuteTest, RoundComplexity) {
    const int sz = 64, len = 2, permuter = 0, batch_size = 2;
    std::vector<int> perm(sz);
    if (com->me == 0) {
        for (int i = 0; i < sz; ++i) perm[i] = i;
        std::shuffle(perm.begin(), perm.end(), com->eng);
    }
    mpi::broadcast(com->world, perm.data(), sz, 0);

    mpc_manifest<mpc_int> mani = {};
    auto handle = permute_off(*com, permuter, perm, sz, batch_size, &mani, len);
    size_t before = com->runtime_mani->cnt_round;
    com->prepare(mani, false, false);
    size_t after = com->runtime_mani->cnt_round;
    size_t expected = expected_permute_rounds(sz, batch_size, len);
    EXPECT_EQ(after - before, expected)
        << "permute prepare: expected " << expected << " rounds, got " << (after - before);
}

TEST_F(MyPermuteTest, ArrayOfVectorsOverload) {
    const int sz = 64, len = 2, permuter = 0, batch_size = 2;
    std::vector<vectors<mpc_int>> val(sz);
    std::vector<mpc_int> plain(sz * len);
    std::vector<int> perm(sz);

    if (com->me == 0) {
        for (int i = 0; i < sz * len; ++i) plain[i] = static_cast<int>(i + 10);
        for (int i = 0; i < sz; ++i) perm[i] = i;
        std::shuffle(perm.begin(), perm.end(), com->eng);
    }
    mpi::broadcast(com->world, plain.data(), sz * len, 0);
    mpi::broadcast(com->world, perm.data(), sz, 0);

    mpc_manifest<mpc_int> mani = {};
    auto handle = permute_off(*com, permuter, perm, sz, batch_size, &mani, len);
    com->prepare(mani);

    for (int i = 0; i < sz; ++i) {
        val[i].init(1, len);
        for (int j = 0; j < len; ++j) val[i].at(j) = plain[i * len + j];
    }
    for (int i = 0; i < sz; ++i)
        com->share(0, val[i].data(), len);

    my_permute(*com, val.data(), handle);

    for (int i = 0; i < sz; ++i)
        com->recon(val[i].data(), len);

    for (int i = 0; i < sz; ++i) {
        for (int k = 0; k < len; ++k) {
            EXPECT_EQ(val[i].at(k), plain[perm[i] * len + k])
                << "i=" << i << " k=" << k;
        }
    }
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
