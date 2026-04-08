/**
 * GTest suite for my_shuffle_2 (linear online communication).
 * Run with: mpiexec -n 5 test_my_shuffle_2
 * Requires at least 3 parties (n>=3).
 *
 * All resources are instantiated via mpc_comm::prepare; no direct offline execution.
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
#include "my_shuffle_2.h"

namespace mpi = boost::mpi;

using mpc_int = field_int_128;

static mpi::environment* g_env = nullptr;
static mpi::communicator* g_world = nullptr;

class MyShuffle2Test : public ::testing::Test {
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

// Helper: expected offline round complexity for shuffle_2.
// Includes: n perm_mat (parallel), n permute_on (parallel), n-1 recon_for (parallel), plus prepare_rand.
static size_t expected_shuffle_2_rounds(int sz, int len, int batch_size, int n) {
    int logn = 0;
    while ((1 << logn) < sz) ++logn;
    int depth = 2 * logn - 1;
    size_t num_batches = static_cast<size_t>((depth + batch_size - 1) / batch_size);
    size_t shuffle_rounds = num_batches + num_batches * 2 + 1;  // perm_mat + permute_on + recon_for
    size_t rand_rounds = (n * sz * len > 0) ? 1u : 0u;  // one prepare_rand block
    return rand_rounds + shuffle_rounds;
}

TEST_F(MyShuffle2Test, OnlineRoundComplexity) {
    const int sz = 64, len = 2, batch_size = 2;
    size_t expected_online = 1 + (com->n - 1) + 1;  // recon_for(1) + chain(n-1) + broadcast(1)

    mpc_manifest<mpc_int> mani = {};
    my_shuffle_2(*com, sz, len, batch_size, &mani);
    com->prepare(mani, false, false);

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
    my_shuffle_2(*com, val, sz, batch_size);
    size_t after = com->runtime_mani->cnt_round;
    EXPECT_EQ(after - before, expected_online)
        << "shuffle_2 online: expected " << expected_online << " rounds, got " << (after - before);
}

TEST_F(MyShuffle2Test, RoundComplexity) {
    const int sz = 64, len = 2, batch_size = 2;
    mpc_manifest<mpc_int> mani = {};
    my_shuffle_2(*com, sz, len, batch_size, &mani);
    size_t before = com->runtime_mani->cnt_round;
    com->prepare(mani, false, false);
    size_t after = com->runtime_mani->cnt_round;
    size_t expected = expected_shuffle_2_rounds(sz, len, batch_size, com->n);
    EXPECT_EQ(after - before, expected)
        << "shuffle_2 prepare: expected " << expected << " rounds, got " << (after - before);
}

TEST_F(MyShuffle2Test, PrepareThenShuffle2) {
    const int sz = 64, len = 2, batch_size = 2;

    mpc_manifest<mpc_int> mani = {};
    my_shuffle_2(*com, sz, len, batch_size, &mani);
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

    my_shuffle_2(*com, val, sz, batch_size);

    com->recon(val.data(), sz * len);

    std::vector<mpc_int> sorted_plain(plain.begin(), plain.end());
    std::vector<mpc_int> sorted_val(val.size());
    for (size_t i = 0; i < val.size(); ++i) sorted_val[i] = val.data()[i];
    std::sort(sorted_plain.begin(), sorted_plain.end());
    std::sort(sorted_val.begin(), sorted_val.end());
    EXPECT_EQ(sorted_plain, sorted_val);
}

TEST_F(MyShuffle2Test, LargeSize) {
    const int sz = 256, len = 4, batch_size = 4;

    mpc_manifest<mpc_int> mani = {};
    my_shuffle_2(*com, sz, len, batch_size, &mani);
    com->prepare(mani);

    std::vector<mpc_int> plain(sz * len);
    if (com->me == 0) {
        for (int i = 0; i < sz * len; ++i) plain[i] = static_cast<int>((i * 7919 + 1) % 10007);
    }
    mpi::broadcast(com->world, plain.data(), sz * len, 0);

    vectors<mpc_int> val(sz, len);
    for (int i = 0; i < sz; ++i)
        for (int j = 0; j < len; ++j)
            val[i][j] = plain[i * len + j];
    com->share(0, val.data(), sz * len);

    my_shuffle_2(*com, val, sz, batch_size);

    com->recon(val.data(), sz * len);

    std::vector<mpc_int> sorted_plain(plain.begin(), plain.end());
    std::vector<mpc_int> sorted_val(val.size());
    for (size_t i = 0; i < val.size(); ++i) sorted_val[i] = val.data()[i];
    std::sort(sorted_plain.begin(), sorted_plain.end());
    std::sort(sorted_val.begin(), sorted_val.end());
    EXPECT_EQ(sorted_plain, sorted_val);
}

TEST_F(MyShuffle2Test, VariousVectorLengths) {
    const int sz = 64, batch_size = 2;

    for (int len : {1, 4, 8}) {
        mpc_manifest<mpc_int> mani = {};
        my_shuffle_2(*com, sz, len, batch_size, &mani);
        com->prepare(mani);

        std::vector<mpc_int> plain(sz * len);
        if (com->me == 0) {
            for (int i = 0; i < sz * len; ++i) plain[i] = static_cast<int>(i * 17 + len);
        }
        mpi::broadcast(com->world, plain.data(), sz * len, 0);

        vectors<mpc_int> val(sz, len);
        for (int i = 0; i < sz; ++i)
            for (int j = 0; j < len; ++j)
                val[i][j] = plain[i * len + j];
        com->share(0, val.data(), sz * len);

        my_shuffle_2(*com, val, sz, batch_size);

        com->recon(val.data(), sz * len);

        std::vector<mpc_int> sorted_plain(plain.begin(), plain.end());
        std::vector<mpc_int> sorted_val(val.size());
        for (size_t i = 0; i < val.size(); ++i) sorted_val[i] = val.data()[i];
        std::sort(sorted_plain.begin(), sorted_plain.end());
        std::sort(sorted_val.begin(), sorted_val.end());
        EXPECT_EQ(sorted_plain, sorted_val);
    }
}

TEST_F(MyShuffle2Test, MultipleShufflesInSequence) {
    const int sz = 64, len = 2, batch_size = 2;
    const int num_shuffles = 4;

    mpc_manifest<mpc_int> mani = {};
    for (int i = 0; i < num_shuffles; ++i) {
        my_shuffle_2(*com, sz, len, batch_size, &mani);
    }
    com->prepare(mani);

    std::vector<mpc_int> plain(sz * len);
    if (com->me == 0) {
        for (int i = 0; i < sz * len; ++i) plain[i] = static_cast<int>(i + 1);
    }
    mpi::broadcast(com->world, plain.data(), sz * len, 0);

    for (int s = 0; s < num_shuffles; ++s) {
        vectors<mpc_int> val(sz, len);
        for (int i = 0; i < sz; ++i)
            for (int j = 0; j < len; ++j)
                val[i][j] = plain[i * len + j];
        com->share(0, val.data(), sz * len);

        my_shuffle_2(*com, val, sz, batch_size);

        com->recon(val.data(), sz * len);

        std::vector<mpc_int> sorted_plain(plain.begin(), plain.end());
        std::vector<mpc_int> sorted_val(val.size());
        for (size_t i = 0; i < val.size(); ++i) sorted_val[i] = val.data()[i];
        std::sort(sorted_plain.begin(), sorted_plain.end());
        std::sort(sorted_val.begin(), sorted_val.end());
        EXPECT_EQ(sorted_plain, sorted_val) << "Shuffle " << s << " must be valid permutation";
    }
}

TEST_F(MyShuffle2Test, PrepareMultipleThenConsumeAll) {
    const int sz = 32, len = 2, batch_size = 2;
    const int num_resources = 3;

    mpc_manifest<mpc_int> mani = {};
    for (int i = 0; i < num_resources; ++i) {
        my_shuffle_2(*com, sz, len, batch_size, &mani);
    }
    com->prepare(mani);

    std::vector<mpc_int> plain(sz * len);
    if (com->me == 0) {
        for (int i = 0; i < sz * len; ++i) plain[i] = static_cast<int>(i + 200);
    }
    mpi::broadcast(com->world, plain.data(), sz * len, 0);

    for (int r = 0; r < num_resources; ++r) {
        vectors<mpc_int> val(sz, len);
        for (int i = 0; i < sz; ++i)
            for (int j = 0; j < len; ++j)
                val[i][j] = plain[i * len + j];
        com->share(0, val.data(), sz * len);

        my_shuffle_2(*com, val, sz, batch_size);

        com->recon(val.data(), sz * len);

        std::vector<mpc_int> sorted_plain(plain.begin(), plain.end());
        std::vector<mpc_int> sorted_val(val.size());
        for (size_t i = 0; i < val.size(); ++i) sorted_val[i] = val.data()[i];
        std::sort(sorted_plain.begin(), sorted_plain.end());
        std::sort(sorted_val.begin(), sorted_val.end());
        EXPECT_EQ(sorted_plain, sorted_val) << "Shuffle " << r << " must be a valid permutation";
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
