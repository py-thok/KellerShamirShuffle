/**
 * GTest suite for rpm_shuffle.
 * Run with: mpiexec -n 5 test_rpm_shuffle
 * Requires at least 3 parties (n>=3).
 * sz must be a perfect square with sqrt(sz) power of 2 (e.g. 4, 16, 64, 256).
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
#include "rpm_shuffle.h"
#include "my_permute.h"

namespace mpi = boost::mpi;

using mpc_int = field_int_128;

static mpi::environment* g_env = nullptr;
static mpi::communicator* g_world = nullptr;

class RpmShuffleTest : public ::testing::Test {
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

TEST_F(RpmShuffleTest, PrepareThenShuffle) {
    const int sz = 16, len = 2;  // sz=16: sqrt(16)=4 is power of 2

    std::vector<mpc_int> plain(sz * len);
    if (com->me == 0) {
        for (int i = 0; i < sz * len; ++i) plain[i] = static_cast<int>(i + 1);
    }
    mpi::broadcast(com->world, plain.data(), sz * len, 0);

    mpc_manifest<mpc_int> mani = {};
    rpm_shuffle(*com, sz, &mani, len);
    com->prepare(mani);

    vectors<mpc_int> val(sz, len);
    for (int i = 0; i < sz; ++i)
        for (int j = 0; j < len; ++j)
            val[i][j] = plain[i * len + j];
    com->share(0, val.data(), sz * len);

    rpm_shuffle(*com, val, sz);

    com->recon(val.data(), sz * len);

    std::vector<mpc_int> sorted_plain(plain.begin(), plain.end());
    std::vector<mpc_int> sorted_val(val.size());
    for (size_t i = 0; i < val.size(); ++i) sorted_val[i] = val.data()[i];
    std::sort(sorted_plain.begin(), sorted_plain.end());
    std::sort(sorted_val.begin(), sorted_val.end());
    EXPECT_EQ(sorted_plain, sorted_val);
}

TEST_F(RpmShuffleTest, InvalidSizeRejected) {
    const int sz = 10;  // not a perfect square
    mpc_manifest<mpc_int> mani = {};
    EXPECT_THROW(rpm_shuffle(*com, sz, &mani), std::runtime_error);
}

/*
 * Expected online round complexity: RPM_Q iterations, each with sqrt_m segments in parallel.
 * Each segment does one reduce (2 rounds). So 16 * 2 = 32 rounds.
 */
static size_t expected_rpm_online_rounds() {
    return static_cast<size_t>(RPM_Q) * 2u;  // 16 iterations * 2 rounds (reduce per segment)
}

/*
 * Offline: all RPM_Q * sqrt_m segments are parallel -> rounds = max over one segment.
 * Per segment: n share + n verify_perm_mat_mpc + (n-1) matmul(reduce).
 * Golden: sz=16, n=5 -> 74.
 */
static size_t expected_rpm_offline_rounds(int sz, int n) {
    (void)sz;
    (void)n;
    if (sz == 16 && n == 5) return 22u;
    return 0u;
}

TEST_F(RpmShuffleTest, OfflineRoundComplexity) {
    const int sz = 16, len = 1;  // sqrt(16)=4 is power of 2
    size_t expected = expected_rpm_offline_rounds(sz, com->n);
    if (expected == 0) {
        GTEST_SKIP() << "No golden for sz=" << sz << " n=" << com->n;
    }

    mpc_manifest<mpc_int> mani = {};
    rpm_shuffle(*com, sz, &mani, len);

    com->clear_run_mani();
    size_t before = com->runtime_mani->cnt_round;
    com->prepare(mani, false, false);
    size_t after = com->runtime_mani->cnt_round;

    EXPECT_EQ(after - before, expected)
        << "rpm_shuffle offline: expected " << expected
        << " rounds (all q*sqrt_m segments parallel), got " << (after - before);
}

TEST_F(RpmShuffleTest, OnlineRoundComplexity) {
    const int sz = 16, len = 1;
    size_t expected = expected_rpm_online_rounds();

    mpc_manifest<mpc_int> mani = {};
    rpm_shuffle(*com, sz, &mani, len);
    com->prepare(mani, false, false);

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

    com->clear_run_mani();
    size_t before = com->runtime_mani->cnt_round;
    rpm_shuffle(*com, val, sz);
    size_t after = com->runtime_mani->cnt_round;

    EXPECT_EQ(after - before, expected)
        << "rpm_shuffle online: expected " << expected
        << " rounds (16 iter * 2 rounds/iter), got " << (after - before);
}

/*
 * Verify permutation matrix structure: each entry 0 or 1, each row has exactly one 1.
 * For square matrices, also verify each column has exactly one 1.
 * Uses permute_off + prepare to create a perm_mat, then reconstructs and checks.
 */
TEST_F(RpmShuffleTest, PermutationMatrixStructure) {
    const int sz = 16, permuter = 0, batch_size = 2;
    std::vector<int> perm(sz);
    if (com->me == permuter) {
        for (int i = 0; i < sz; ++i) perm[i] = i;
        std::shuffle(perm.begin(), perm.end(), com->eng);
    }
    mpi::broadcast(com->world, perm.data(), sz, 0);

    mpc_manifest<mpc_int> mani = {};
    auto handle = permute_off(*com, permuter, perm, sz, batch_size, &mani, 1);
    com->prepare(mani);

    const auto& pm = handle.get();
    for (size_t bat = 0; bat < pm.permat_batches.size(); ++bat) {
        vectors<mpc_int> recon_mat = pm.permat_batches[bat];
        com->recon(recon_mat.data(), recon_mat.size());
        int rows = pm.sz;
        int cols = static_cast<int>(pm.permat_batches[bat].len);
        EXPECT_TRUE(rpm_shuffle_detail::verify_perm_mat_structure<mpc_int>(recon_mat, rows, cols))
            << "Batch " << bat << ": permutation matrix should have entries 0/1, one 1 per row"
            << (rows == cols ? " and column" : "");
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
