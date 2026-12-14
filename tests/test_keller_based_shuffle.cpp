/**
 * GTest suite for the Keller-based linear-online shuffle.
 * Run with: mpiexec -n 5 test_keller_based_shuffle
 */

#include <algorithm>
#include <memory>
#include <vector>

#include <gtest/gtest.h>
#include <boost/mpi.hpp>

#include "field_int.h"
#include "global.h"
#include "keller_based_shuffle.h"
#include "mpc_communicator.h"
#include "mpc_communicator.ipp"
#include "mpc_manifest.h"
#include "random_dis.h"
#include "secret_share.h"

namespace mpi = boost::mpi;

using mpc_int = field_int_128;

static mpi::environment* g_env = nullptr;
static mpi::communicator* g_world = nullptr;

class KellerBasedShuffleTest : public ::testing::Test {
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

TEST_F(KellerBasedShuffleTest, PrepareThenShuffle) {
    const int sz = 64;
    const int len = 2;

    std::vector<mpc_int> plain(sz * len);
    if (com->me == 0) {
        for (int i = 0; i < sz * len; ++i) {
            plain[i] = static_cast<int>(i + 1);
        }
    }
    mpi::broadcast(com->world, plain.data(), sz * len, 0);

    mpc_manifest<mpc_int> mani = {};
    keller_based_our_shuffle(*com, sz, &mani, len);
    com->prepare(mani);

    vectors<mpc_int> val(sz, len);
    for (int i = 0; i < sz; ++i) {
        for (int j = 0; j < len; ++j) {
            val[i][j] = plain[i * len + j];
        }
    }
    com->share(0, val.data(), sz * len);

    keller_based_our_shuffle(*com, val, sz);
    com->recon(val.data(), sz * len);

    std::vector<mpc_int> sorted_plain(plain.begin(), plain.end());
    std::vector<mpc_int> sorted_val(val.size());
    for (size_t i = 0; i < val.size(); ++i) {
        sorted_val[i] = val.data()[i];
    }
    std::sort(sorted_plain.begin(), sorted_plain.end());
    std::sort(sorted_val.begin(), sorted_val.end());
    EXPECT_EQ(sorted_plain, sorted_val);
}

TEST_F(KellerBasedShuffleTest, MaliciousPrepareThenShuffle) {
    const int sz = 8;
    const int len = 3;

    mpc_comm<mpc_int> malicious_com(*g_env, *g_world, security_model::malicious);
    std::vector<mpc_int> plain(sz * len);
    if (malicious_com.me == 0) {
        for (int i = 0; i < sz * len; ++i) {
            plain[i] = static_cast<int>(i + 1);
        }
    }
    mpi::broadcast(malicious_com.world, plain.data(), sz * len, 0);

    mpc_manifest<mpc_int> mani(security_model::malicious);
    keller_based_our_shuffle_malicious(malicious_com, sz, &mani, len);
    EXPECT_EQ(mani.security, security_model::malicious);
    malicious_com.prepare(mani, false, false);

    auto& handle = keller_based_shuffle_detail::get_pool<mpc_int>(&malicious_com)
        .at({sz, len}).front();
    const int k = malicious_com.n / 2 + 1;
    ASSERT_EQ(handle.participants.size(), k);
    EXPECT_EQ(handle.local_perm.empty(), malicious_com.me >= k);
    EXPECT_EQ(handle.has_local_z, malicious_com.me > 0 && malicious_com.me < k);
    EXPECT_EQ(handle.c.size(), k - 1);
    auto remaining = malicious_com.get_rand_resource_counts();
    EXPECT_EQ(remaining.rand_size, 3u);
    EXPECT_EQ(remaining.rand_double_pairs, sz * len + 1);

    // Compose the test permutations on whole plaintext rows.
    std::vector<mpc_int> expected = plain;
    for (int party = 0; party < k; ++party) {
        EXPECT_EQ(handle.participants[party], party);
        std::vector<int> perm(sz);
        if (malicious_com.me == party) perm = handle.local_perm;
        mpi::broadcast(malicious_com.world, perm.data(), sz, party);
        const auto previous = expected;
        for (int row = 0; row < sz; ++row) {
            std::copy_n(previous.data() + perm[row] * len, len, expected.data() + row * len);
        }
    }

    vectors<mpc_int> val(sz, len);
    for (int i = 0; i < sz; ++i) {
        for (int j = 0; j < len; ++j) {
            val[i][j] = plain[i * len + j];
        }
    }
    malicious_com.share(0, val.data(), sz * len);

    keller_based_our_shuffle_malicious(malicious_com, val, sz);
    remaining = malicious_com.get_rand_resource_counts();
    EXPECT_EQ(remaining.rand_size, 0u);
    EXPECT_EQ(remaining.rand_double_pairs, 0u);
    malicious_com.recon(val.data(), sz * len);
    EXPECT_EQ(expected, std::vector<mpc_int>(val.data(), val.data() + val.size()));
}

TEST_F(KellerBasedShuffleTest, MaliciousEntryRequiresMaliciousCommunicator) {
    mpc_manifest<mpc_int> mani;
    vectors<mpc_int> values(2, 1);
    EXPECT_THROW(keller_based_our_shuffle_malicious(*com, 2, &mani), std::invalid_argument);
    EXPECT_THROW(keller_based_our_shuffle_malicious(*com, values, 2), std::invalid_argument);
}

TEST_F(KellerBasedShuffleTest, MaliciousBatchPrivateOpenings) {
    mpc_comm<mpc_int> mc(*g_env, *g_world, security_model::malicious);
    const size_t width = 2;
    std::vector<mpc_int> blocks((mc.n - 1) * width);
    for (size_t j = 0; j < blocks.size(); ++j) blocks[j] = static_cast<int>(j + 1);
    mc.share(0, blocks.data(), blocks.size());

    std::vector<mpc_int> expected;
    if (mc.me > 0) expected = {mpc_int(2 * mc.me - 1), mpc_int(2 * mc.me)};
    EXPECT_EQ(mc.recon_for_each_malicious(1, blocks, width), expected);

    // Every rank must see the rejection even when only one receiver has inconsistent shares.
    if (mc.me == 0) blocks.back() += mpc_int(1);
    EXPECT_THROW(mc.recon_for_each_malicious(1, blocks, width), std::runtime_error);
}

TEST_F(KellerBasedShuffleTest, MaliciousPrepareUsesParallelPowerTableRounds) {
    mpc_comm<mpc_int> mc(*g_env, *g_world, security_model::malicious);
    auto rounds = [&](size_t count) {
        mc.prepare_rand_double(count - 2);
        mc.clear_run_mani();
        auto powers = keller_based_shuffle_detail::compute_power_table_parallel(mc, mpc_int(2), count);
        const auto measured = mc.runtime_mani->cnt_round;
        mc.recon(powers.data(), powers.size());
        mpc_int expected = 1;
        for (auto x : powers) { EXPECT_EQ(x, expected); expected *= mpc_int(2); }
        return measured;
    };
    auto three_layers = rounds(8);
    auto six_layers = rounds(64);
    EXPECT_GT(three_layers, 0u);
    EXPECT_EQ(six_layers, 2 * three_layers);
}

TEST_F(KellerBasedShuffleTest, MaliciousOnlineVectorCommunication) {
    mpc_comm<mpc_int> mc(*g_env, *g_world, security_model::malicious);
    auto online_bytes = [&](int rows) {
        mpc_manifest<mpc_int> mani(mc.security());
        keller_based_our_shuffle(mc, rows, &mani);
        mc.prepare(mani, false, false);
        vectors<mpc_int> values(rows, 1);
        for (int i = 0; i < rows; ++i) values[i][0] = i + 1;
        mc.share(0, values.data(), values.size());
        mc.clear_run_mani();
        keller_based_our_shuffle(mc, values, rows);
        const size_t sent = mc.runtime_mani->cnt_comm;
        mc.recon(values.data(), values.size());
        if (rows == 1) EXPECT_EQ(values[0][0], mpc_int(1));
        return mpi::all_reduce(mc.world, sent, std::plus<size_t>());
    };

    // Compare 64 vs 16 rows (both >= n, exercising load-balanced DN07 King mul).
    // Linear per-element network cost:
    //   (2t + n - 1) for DN07 beta*x, 2(n-1) initial opening, 2(n-1) final broadcast,
    //   and 2(k-1) private hops. GSZ20/BGIN19 folding adds only O(log N) bytes.
    const size_t small_run = online_bytes(16);
    const size_t large_run = online_bytes(64);
    const size_t k = mc.n / 2 + 1;
    const size_t linear_per_elem =
        sizeof(mpc_int) * ((2 * mc.thres + mc.n - 1) + 4 * (mc.n - 1) + 2 * (k - 1));
    const size_t expected_linear = (64 - 16) * linear_per_elem;
    const size_t diff = large_run - small_run;
    const size_t log_verify_bound = 32 * static_cast<size_t>(mc.n) * static_cast<size_t>(mc.n - 1) * sizeof(mpc_int);
    EXPECT_GE(diff, expected_linear);
    EXPECT_LE(diff, expected_linear + log_verify_bound);
}

TEST_F(KellerBasedShuffleTest, MaliciousKellerShufflePrepareThenShuffle) {
    const int sz = 16;
    const int len = 2;

    mpc_comm<mpc_int> mc(*g_env, *g_world, security_model::malicious);
    std::vector<mpc_int> plain(sz * len);
    if (mc.me == 0) {
        for (int i = 0; i < sz * len; ++i) plain[i] = static_cast<int>(i + 10);
    }
    mpi::broadcast(mc.world, plain.data(), sz * len, 0);

    mpc_manifest<mpc_int> mani(security_model::malicious);
    keller_shuffle(mc, sz, &mani, len);
    mc.prepare(mani, false, false);

    vectors<mpc_int> val(sz, len);
    for (int i = 0; i < sz; ++i)
        for (int j = 0; j < len; ++j)
            val[i][j] = plain[i * len + j];
    mc.share(0, val.data(), sz * len);

    keller_shuffle(mc, val, sz);
    auto remaining = mc.get_rand_resource_counts();
    EXPECT_EQ(remaining.rand_double_pairs, 0u);

    mc.recon(val.data(), sz * len);
    std::vector<std::vector<mpc_int>> in_rows(sz, std::vector<mpc_int>(len));
    std::vector<std::vector<mpc_int>> out_rows(sz, std::vector<mpc_int>(len));
    for (int i = 0; i < sz; ++i) {
        for (int j = 0; j < len; ++j) {
            in_rows[i][j] = plain[i * len + j];
            out_rows[i][j] = val[i][j];
        }
    }
    std::sort(in_rows.begin(), in_rows.end());
    std::sort(out_rows.begin(), out_rows.end());
    EXPECT_EQ(in_rows, out_rows);
}

TEST_F(KellerBasedShuffleTest, MaliciousDetectsCorruptedPartialVerificationDigest) {
    const int sz = 8;
    const int len = 1;

    mpc_comm<mpc_int> malicious_com(*g_env, *g_world, security_model::malicious);
    mpc_manifest<mpc_int> mani(security_model::malicious);
    keller_based_our_shuffle(malicious_com, sz, &mani, len);
    malicious_com.prepare(mani, false, false);

    auto& pool = keller_based_shuffle_detail::get_pool<mpc_int>(&malicious_com);
    auto key = std::make_pair(sz, len);
    ASSERT_FALSE(pool[key].empty());
    pool[key].front().d.front() += mpc_int(1);

    vectors<mpc_int> val(sz, len);
    for (int i = 0; i < sz; ++i) {
        val[i][0] = static_cast<int>(i + 1);
    }
    malicious_com.share(0, val.data(), sz * len);

    const vectors<mpc_int> before = val;
    try {
        keller_based_our_shuffle(malicious_com, val, sz);
        FAIL() << "Expected rejection of the invalid correlation";
    } catch (const std::runtime_error& error) {
        EXPECT_STREQ(error.what(), "malicious shuffle verification failed");
    }
    EXPECT_TRUE(std::equal(val.data(), val.data() + val.size(), before.data()));
    EXPECT_TRUE(pool[key].empty());
}

TEST_F(KellerBasedShuffleTest, MaliciousDetectsCorruptedOpenedZ) {
    const int sz = 8;
    const int len = 1;

    mpc_comm<mpc_int> malicious_com(*g_env, *g_world, security_model::malicious);
    mpc_manifest<mpc_int> mani(security_model::malicious);
    keller_based_our_shuffle(malicious_com, sz, &mani, len);
    malicious_com.prepare(mani, false, false);

    auto& pool = keller_based_shuffle_detail::get_pool<mpc_int>(&malicious_com);
    auto key = std::make_pair(sz, len);
    ASSERT_FALSE(pool[key].empty());
    if (malicious_com.me == 1) {
        pool[key].front().local_z.at(0) += mpc_int(1);
    }

    vectors<mpc_int> val(sz, len);
    for (int i = 0; i < sz; ++i) {
        val[i][0] = static_cast<int>(i + 1);
    }
    malicious_com.share(0, val.data(), sz * len);

    EXPECT_THROW(keller_based_our_shuffle(malicious_com, val, sz), std::runtime_error);
}

TEST_F(KellerBasedShuffleTest, MaliciousDetectsCorruptedFinalVerificationMask) {
    const int sz = 8;
    const int len = 3;

    mpc_comm<mpc_int> malicious_com(*g_env, *g_world, security_model::malicious);
    mpc_manifest<mpc_int> mani(security_model::malicious);
    keller_based_our_shuffle(malicious_com, sz, &mani, len);
    malicious_com.prepare(mani, false, false);

    auto& pool = keller_based_shuffle_detail::get_pool<mpc_int>(&malicious_com);
    auto key = std::make_pair(sz, len);
    ASSERT_FALSE(pool[key].empty());
    pool[key].front().pi_last_rprime_last.at(sz * len - 1) += mpc_int(1);

    vectors<mpc_int> val(sz, len);
    for (int i = 0; i < sz; ++i) {
        val[i][0] = static_cast<int>(i + 1);
    }
    malicious_com.share(0, val.data(), sz * len);

    EXPECT_THROW(keller_based_our_shuffle(malicious_com, val, sz), std::runtime_error);
}

TEST_F(KellerBasedShuffleTest, MaliciousDetectsNonBitKellerSwitch) {
    const int sz = 8;
    const int len = 1;

    mpc_comm<mpc_int> malicious_com(*g_env, *g_world, security_model::malicious);
    mpc_manifest<mpc_int> mani(security_model::malicious);
    std::vector<int> participants(malicious_com.n);
    for (int i = 0; i < malicious_com.n; ++i) {
        participants[i] = i;
    }
    keller_shuffle(malicious_com, sz, &mani, len, participants);
    malicious_com.prepare(mani, false, false);

    auto& pool = keller_shuffle_detail::get_keller_pool<mpc_int>(&malicious_com);
    auto key = std::make_pair(sz, len);
    ASSERT_FALSE(pool[key].empty());
    auto& handle = pool[key].front();
    ASSERT_FALSE(handle.perm_precomputed.empty());
    ASSERT_FALSE(handle.perm_precomputed[0].switch_bits.empty());
    ASSERT_FALSE(handle.perm_precomputed[0].switch_bits[0].empty());

    size_t total_bits = 0;
    for (const auto& precomputed : handle.perm_precomputed) {
        for (const auto& batch : precomputed.switch_bits) {
            total_bits += batch.size();
        }
    }
    malicious_com.prepare_rand_double(total_bits);
    handle.perm_precomputed[0].switch_bits[0][0] = mpc_int(2);

    EXPECT_THROW(
        keller_shuffle_detail::verify_switch_bits_malicious(malicious_com, handle),
        std::runtime_error);
}

int main(int argc, char* argv[]) {
    ::testing::InitGoogleTest(&argc, argv);
    mpi::environment env(argc, argv);
    mpi::communicator world;
    g_env = &env;
    g_world = &world;
    const int result = RUN_ALL_TESTS();
    g_env = nullptr;
    g_world = nullptr;
    return result;
}
