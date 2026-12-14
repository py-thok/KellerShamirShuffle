/**
 * GTest suite for mpc_communicator primitives.
 * Run with: mpiexec -n 5 test_mpc_communicator
 * Requires at least 3 parties (n>=3).
 */

#include <gtest/gtest.h>
#include <numeric>
#include <boost/mpi.hpp>

#include "global.h"
#include "field_int.h"
#include "secret_share.h"
#include "random_dis.h"
#include "mpc_communicator.h"
#include "mpc_communicator.ipp"

namespace mpi = boost::mpi;

using mpc_int = field_int_128;

// MPI environment and communicator - must outlive all tests
static mpi::environment* g_env = nullptr;
static mpi::communicator* g_world = nullptr;

class MpcCommunicatorTest : public ::testing::Test {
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

class ExposedMpcComm : public mpc_comm<mpc_int> {
public:
    using mpc_comm<mpc_int>::mpc_comm;

    bool inject_mul_additive_error = false;
    bool inject_king_equivocation = false;

    void corrupt_latest_rand_double_share() {
        ASSERT_FALSE(rand_double.empty());
        rand_double.back() += 1;
    }

protected:
    void test_hook_after_dn_reduce(mpc_int* res, size_t sz) override {
        if (inject_mul_additive_error && sz > 0) {
            // Every party adds +1 to res[0], shifting the shared secret by +1
            // (a pure additive attack that keeps all shares on a valid degree-t polynomial).
            res[0] += mpc_int(1);
            inject_mul_additive_error = false;
        }
    }

    void test_hook_corrupt_dn_king_broadcast(int peer, mpc_int* slice, size_t len) override {
        if (inject_king_equivocation && me == 0 && peer == 1 && len > 0) {
            slice[0] += mpc_int(1);
            inject_king_equivocation = false;
        }
    }
};

TEST(MpcManifestTest, DefaultsToSemiHonestSecurity) {
    mpc_manifest<mpc_int> mani;
    EXPECT_EQ(mani.security, security_model::semi_honest);
}

TEST(MpcManifestTest, AggregatesSecurityConservatively) {
    mpc_manifest<mpc_int> semi_honest;
    mpc_manifest<mpc_int> malicious(security_model::malicious);

    semi_honest.sum_up(malicious);
    EXPECT_EQ(semi_honest.security, security_model::malicious);

    mpc_manifest<mpc_int> parallel;
    parallel.parallel(malicious);
    EXPECT_EQ(parallel.security, security_model::malicious);

    mpc_manifest<mpc_int> combined =
        mpc_manifest<mpc_int>(security_model::semi_honest) + malicious;
    EXPECT_EQ(combined.security, security_model::malicious);
}

TEST_F(MpcCommunicatorTest, DefaultsToSemiHonestSecurity) {
    EXPECT_EQ(com->security(), security_model::semi_honest);
    EXPECT_FALSE(com->is_malicious());
    EXPECT_EQ(com->runtime_mani->security, security_model::semi_honest);
    EXPECT_EQ(com->backup_mani->security, security_model::semi_honest);
}

TEST_F(MpcCommunicatorTest, RecordsExplicitMaliciousSecurity) {
    mpc_comm<mpc_int> malicious_com(*g_env, *g_world, security_model::malicious);
    EXPECT_EQ(malicious_com.security(), security_model::malicious);
    EXPECT_TRUE(malicious_com.is_malicious());
    EXPECT_EQ(malicious_com.runtime_mani->security, security_model::malicious);
    EXPECT_EQ(malicious_com.backup_mani->security, security_model::malicious);

    malicious_com.clear_run_mani();
    EXPECT_EQ(malicious_com.runtime_mani->security, security_model::malicious);
}

TEST_F(MpcCommunicatorTest, PrepareRejectsSecurityMismatch) {
    mpc_manifest<mpc_int> mani(security_model::malicious);
    EXPECT_THROW(com->prepare(mani, false, false), std::runtime_error);
}

TEST_F(MpcCommunicatorTest, MaliciousSubsetRecon) {
    mpc_comm<mpc_int> malicious_com(*g_env, *g_world, security_model::malicious);
    std::vector<mpc_int> vals = {1, 2, 3, 4, 5, 6};
    malicious_com.share(0, vals.data(), vals.size());
    std::vector<int> who(malicious_com.thres + 1);
    std::iota(who.begin(), who.end(), 0);
    malicious_com.recon(who, vals.data(), vals.size());
    for (size_t i = 0; i != vals.size(); ++i) {
        EXPECT_EQ(vals[i], static_cast<int>(i + 1));
    }
}

TEST_F(MpcCommunicatorTest, MaliciousShareReconSingle) {
    mpc_comm<mpc_int> malicious_com(*g_env, *g_world, security_model::malicious);
    mpc_int secret = 42;
    malicious_com.share(0, secret);
    malicious_com.recon(secret);
    EXPECT_EQ(secret, 42);
}

TEST_F(MpcCommunicatorTest, MaliciousShareReconArray) {
    mpc_comm<mpc_int> malicious_com(*g_env, *g_world, security_model::malicious);
    std::vector<mpc_int> vals = {1, 2, 3, 4, 5, 6, 7};
    malicious_com.share(0, vals.data(), vals.size());
    malicious_com.recon(vals.data(), vals.size());
    for (size_t i = 0; i != vals.size(); ++i) {
        EXPECT_EQ(vals[i], static_cast<int>(i + 1));
    }
}

TEST_F(MpcCommunicatorTest, MaliciousShareReconPackedBatchBoundaries) {
    mpc_comm<mpc_int> malicious_com(*g_env, *g_world, security_model::malicious);
    const size_t pack_width = static_cast<size_t>(malicious_com.thres + 1);
    const std::vector<size_t> sizes = {
        1,
        pack_width - 1,
        pack_width,
        pack_width + 1,
        2 * pack_width + 3,
    };
    for (size_t case_idx = 0; case_idx != sizes.size(); ++case_idx) {
        std::vector<mpc_int> vals(sizes[case_idx]);
        for (size_t i = 0; i != vals.size(); ++i) {
            vals[i] = static_cast<int>(100 * (case_idx + 1) + i);
        }
        malicious_com.share(0, vals.data(), vals.size());
        malicious_com.recon(vals.data(), vals.size());
        for (size_t i = 0; i != vals.size(); ++i) {
            EXPECT_EQ(vals[i], static_cast<int>(100 * (case_idx + 1) + i));
        }
    }
}

TEST_F(MpcCommunicatorTest, MaliciousShareManifestMatchesIndependentSharings) {
    mpc_comm<mpc_int> malicious_com(*g_env, *g_world, security_model::malicious);
    const size_t pack_width = static_cast<size_t>(malicious_com.thres + 1);
    const size_t sz = 3 * pack_width + 1;
    std::vector<mpc_int> vals(sz, 0);
    mpc_manifest<mpc_int> mani(security_model::malicious);

    malicious_com.share(0, vals.data(), vals.size(), &mani);
    malicious_com.share(0, vals.data(), vals.size());

    EXPECT_EQ(mani.cnt_round, malicious_com.runtime_mani->cnt_round);
    EXPECT_EQ(mani.cnt_comm, malicious_com.runtime_mani->cnt_comm);
}

TEST_F(MpcCommunicatorTest, MaliciousBatchVssDetectsInconsistentShares) {
    mpc_comm<mpc_int> malicious_com(*g_env, *g_world, security_model::malicious);
    const size_t count = 8;
    std::vector<mpc_int> vals(count);
    for (size_t i = 0; i < count; ++i) vals[i] = static_cast<int>(i + 1);
    malicious_com.share(0, vals.data(), count);
    mpc_int mask = 77;
    malicious_com.share(0, mask);
    // Corrupt one honest party's share so the vector is no longer on a degree-t polynomial.
    if (malicious_com.me == malicious_com.n - 1) {
        vals[3] += mpc_int(1);
    }
    std::vector<const mpc_int*> batches{vals.data()};
    std::vector<mpc_int> masks{mask};
    EXPECT_THROW(
        malicious_com.verify_batch_shares_malicious(batches, masks, count),
        std::runtime_error);
}

TEST_F(MpcCommunicatorTest, MaliciousMulDetectsAdditiveErrorSingleAndBatched) {
    // Works for ALL n >= 2t+1, including odd n = 2t+1 where degree-2t openings have 0 redundancy.
    {
        ExposedMpcComm mc(*g_env, *g_world, security_model::malicious);
        mpc_int lhs = 6, rhs = 7;
        mc.share(0, lhs);
        mc.share(1, rhs);
        mc.inject_mul_additive_error = true;
        mpc_int prod = mc.mul(lhs, rhs);
        EXPECT_THROW(mc.recon(prod), std::runtime_error);
    }
    {
        ExposedMpcComm mc(*g_env, *g_world, security_model::malicious);
        const size_t sz = 37; // exercises multi-step B-way inner-product folding
        std::vector<mpc_int> lhs(sz), rhs(sz), prod(sz);
        for (size_t i = 0; i < sz; ++i) {
            lhs[i] = static_cast<int>(i + 2);
            rhs[i] = static_cast<int>(3 * i + 5);
        }
        mc.share(0, lhs.data(), sz);
        mc.share(1, rhs.data(), sz);
        mc.inject_mul_additive_error = true;
        mc.mul(lhs.data(), rhs.data(), prod.data(), sz);
        EXPECT_THROW(mc.flush_malicious_verifications(), std::runtime_error);
    }
}

TEST_F(MpcCommunicatorTest, MaliciousMulDetectsEquivocatingDn07King) {
    ExposedMpcComm mc(*g_env, *g_world, security_model::malicious);
    const size_t sz = 16;
    std::vector<mpc_int> lhs(sz), rhs(sz), prod(sz);
    for (size_t i = 0; i < sz; ++i) {
        lhs[i] = static_cast<int>(i + 1);
        rhs[i] = static_cast<int>(i + 10);
    }
    mc.share(0, lhs.data(), sz);
    mc.share(1, rhs.data(), sz);
    mc.inject_king_equivocation = true;
    mc.mul(lhs.data(), rhs.data(), prod.data(), sz);
    EXPECT_THROW(mc.flush_malicious_verifications(), std::runtime_error);
}

TEST_F(MpcCommunicatorTest, MaliciousReconForSingle) {
    mpc_comm<mpc_int> malicious_com(*g_env, *g_world, security_model::malicious);
    mpc_int secret = 99;
    malicious_com.share(0, secret);
    malicious_com.recon_for(1, secret);
    if (malicious_com.me == 1) {
        EXPECT_EQ(secret, 99);
    }
}

TEST_F(MpcCommunicatorTest, MaliciousReconDetectsInconsistentShares) {
    mpc_comm<mpc_int> malicious_com(*g_env, *g_world, security_model::malicious);
    mpc_int secret = 42;
    malicious_com.share(0, secret);
    if (malicious_com.me == 2) {
        secret += 1;
    }
    EXPECT_THROW(malicious_com.recon(secret), std::runtime_error);
}

TEST_F(MpcCommunicatorTest, MaliciousMulSingle) {
    mpc_comm<mpc_int> malicious_com(*g_env, *g_world, security_model::malicious);
    mpc_int lhs = 6;
    mpc_int rhs = 7;
    malicious_com.share(0, lhs);
    malicious_com.share(1, rhs);
    mpc_int product = malicious_com.mul(lhs, rhs);
    malicious_com.recon(product);
    EXPECT_EQ(product, 42);
}

TEST_F(MpcCommunicatorTest, MaliciousMulArray) {
    mpc_comm<mpc_int> malicious_com(*g_env, *g_world, security_model::malicious);
    std::vector<mpc_int> lhs = {1, 2, 3, 4};
    std::vector<mpc_int> rhs = {5, 6, 7, 8};
    std::vector<mpc_int> product(lhs.size());
    malicious_com.share(0, lhs.data(), lhs.size());
    malicious_com.share(1, rhs.data(), rhs.size());
    malicious_com.mul(lhs.data(), rhs.data(), product.data(), product.size());
    malicious_com.recon(product.data(), product.size());
    for (size_t i = 0; i != product.size(); ++i) {
        EXPECT_EQ(product[i], static_cast<int>((i + 1) * (i + 5)));
    }
}

TEST_F(MpcCommunicatorTest, MaliciousReduceDetectsInconsistentDegreeTwoShares) {
    mpc_comm<mpc_int> malicious_com(*g_env, *g_world, security_model::malicious);
    if (malicious_com.n <= malicious_com.mul_thres + 1) {
        GTEST_SKIP() << "degree-2t opening has no redundant shares at this party count";
    }
    mpc_int lhs = 6;
    mpc_int rhs = 7;
    malicious_com.share(0, lhs);
    malicious_com.share(1, rhs);
    mpc_int product = lhs * rhs;
    if (malicious_com.me == 2) {
        product += 1;
    }
    EXPECT_THROW(malicious_com.reduce(&product, 1), std::runtime_error);
}

TEST_F(MpcCommunicatorTest, MaliciousReduceDetectsInconsistentRandDouble) {
    ExposedMpcComm malicious_com(*g_env, *g_world, security_model::malicious);
    mpc_int lhs = 6;
    mpc_int rhs = 7;
    malicious_com.share(0, lhs);
    malicious_com.share(1, rhs);
    malicious_com.prepare_rand_double(1);
    if (malicious_com.me == 2) {
        malicious_com.corrupt_latest_rand_double_share();
    }
    mpc_int product = lhs * rhs;
    EXPECT_THROW(malicious_com.reduce(&product, 1), std::runtime_error);
}

TEST_F(MpcCommunicatorTest, MaliciousPrepareFetchRand) {
    mpc_comm<mpc_int> malicious_com(*g_env, *g_world, security_model::malicious);
    malicious_com.prepare_rand(4);
    std::vector<mpc_int> r(4);
    malicious_com.fetch_rand(4, r.data());
    malicious_com.recon(r.data(), r.size());
}

TEST_F(MpcCommunicatorTest, PrivateRandomnessIsIndependentOfTheBenchmarkSeed) {
    auto sample = [&] {
        mpc_comm<mpc_int> mc(*g_env, *g_world, security_model::malicious);
        mc.eng.seed(7);
        mc.prepare_rand(4);
        std::vector<mpc_int> values(4);
        mc.fetch_rand(values.size(), values.data());
        mc.recon(values.data(), values.size());
        values.push_back(mc.public_challenge());
        return values;
    };
    auto first = sample();
    auto second = sample();
    EXPECT_FALSE(std::equal(first.begin(), first.begin() + 4, second.begin()));
    EXPECT_NE(first.back(), second.back());
}

TEST_F(MpcCommunicatorTest, DegreeReductionMasksAreIndependentlyShared) {
    mpc_comm<mpc_int> mc(*g_env, *g_world, security_model::malicious);
    mc.prepare_rand_double(1);
    auto pair = mc.fetch_rand_double();
    EXPECT_NE(pair[0], pair[1]);
    mc.recon(pair[0]);
    mc.recon2(pair[1]);
    EXPECT_EQ(pair[0], pair[1]);
}

TEST_F(MpcCommunicatorTest, SignedBroadcastAgreesOnTranscriptsAndRejections) {
    authenticated_broadcast channel(*g_world, com->thres, std::chrono::milliseconds(400));
    size_t bytes = 0;
    const std::vector<unsigned char> common{7, 0, 91};
    EXPECT_TRUE(channel.certify(common, true, bytes));
    auto different = common;
    if (com->me == com->n - 1) different.back() = 3;
    EXPECT_FALSE(channel.certify(different, true, bytes));
    EXPECT_FALSE(channel.certify(common, com->me != 1, bytes));
    EXPECT_FALSE(channel.agree(com->me != com->n - 1, bytes));
    EXPECT_TRUE(channel.agree(true, bytes));

    // One receiver expects a payload that was omitted. Its timeout must enter
    // the same signed abort rounds as peers which received their entire view.
    std::vector<size_t> lengths(com->n, 0);
    if (com->me == com->n - 1) lengths[0] = 2;
    EXPECT_THROW(channel.publish({}, lengths, bytes), std::runtime_error);
    EXPECT_TRUE(channel.certify(common, true, bytes));
}

TEST_F(MpcCommunicatorTest, BroadcastRequiresThePrivateKeyMatchingEachRank) {
    ASSERT_NE(std::getenv("KSS_SIGNING_KEY"), nullptr);
    ASSERT_NE(std::getenv("KSS_BROADCAST_ROSTER"), nullptr);
    const std::string original = std::getenv("KSS_SIGNING_KEY");
    if (com->me == 0) setenv("KSS_SIGNING_KEY", std::getenv("KSS_BROADCAST_ROSTER"), 1);
    EXPECT_THROW((authenticated_broadcast(*g_world, com->thres)), std::runtime_error);
    if (com->me == 0) setenv("KSS_SIGNING_KEY", original.c_str(), 1);
}

TEST_F(MpcCommunicatorTest, MaliciousPrepareRandRoundsUseParallelDealers) {
    mpc_comm<mpc_int> malicious_com(*g_env, *g_world, security_model::malicious);
    // 1 DN07 Vandermonde round + batched VSS (1 chal share + 1 chal open + 1 check open + (t+2) certify).
    const size_t expected_rounds = 1 + 3 + static_cast<size_t>(malicious_com.thres + 2);

    mpc_manifest<mpc_int> rand_mani(security_model::malicious);
    malicious_com.prepare_rand(4, &rand_mani);
    malicious_com.prepare_rand(4);
    EXPECT_EQ(malicious_com.runtime_mani->cnt_round, expected_rounds);
    EXPECT_EQ(malicious_com.runtime_mani->cnt_round, rand_mani.cnt_round);
    EXPECT_EQ(malicious_com.runtime_mani->cnt_comm, rand_mani.cnt_comm);

    malicious_com.clear_run_mani();
    mpc_manifest<mpc_int> dou_mani(security_model::malicious);
    malicious_com.prepare_rand_double(4, &dou_mani);
    malicious_com.prepare_rand_double(4);
    EXPECT_EQ(malicious_com.runtime_mani->cnt_round, expected_rounds);
    EXPECT_EQ(malicious_com.runtime_mani->cnt_round, dou_mani.cnt_round);
    EXPECT_EQ(malicious_com.runtime_mani->cnt_comm, dou_mani.cnt_comm);
}

TEST_F(MpcCommunicatorTest, MaliciousPrepareFetchRandBit) {
    mpc_comm<mpc_int> malicious_com(*g_env, *g_world, security_model::malicious);
    malicious_com.prepare_rand(16);
    malicious_com.prepare_rand_bit(4);
    std::vector<mpc_int> bits(4);
    malicious_com.fetch_rand_bit(4, bits.data());
    malicious_com.recon(bits.data(), bits.size());
    for (mpc_int bit : bits) {
        int b = static_cast<int>(bit);
        EXPECT_TRUE(b == 0 || b == 1);
    }
}

TEST_F(MpcCommunicatorTest, MaliciousPrepareFetchRandDigit) {
    mpc_comm<mpc_int> malicious_com(*g_env, *g_world, security_model::malicious);
    int base = 10;
    malicious_com.prepare_rand(128);
    malicious_com.prepare_rand_bit(64);
    malicious_com.prepare_rand_digit(2, base);
    std::vector<mpc_int> r(2);
    malicious_com.fetch_rand_digit(2, base, r.data());
    malicious_com.recon(r.data(), r.size());
    for (mpc_int digit : r) {
        int d = static_cast<int>(digit);
        EXPECT_GE(d, 0);
        EXPECT_LT(d, base);
    }
}

// --- Share & Recon (Shamir) ---
TEST_F(MpcCommunicatorTest, ShareReconSingle) {
    mpc_int secret = 42;
    int sharer = 0;
    com->share(sharer, secret);
    com->recon(secret);
    EXPECT_EQ(secret, 42);
}

TEST_F(MpcCommunicatorTest, ShareReconArray) {
    const size_t sz = 10;
    std::vector<mpc_int> vals(sz);
    for (size_t i = 0; i < sz; ++i) vals[i] = static_cast<int>(i);
    int sharer = 1;
    com->share(sharer, vals.data(), sz);
    com->recon(vals.data(), sz);
    for (size_t i = 0; i < sz; ++i) {
        EXPECT_EQ(vals[i], static_cast<int>(i));
    }
}

TEST_F(MpcCommunicatorTest, ShareReconVector) {
    std::vector<mpc_int> vals = {1, 2, 3, 4, 5};
    int sharer = 0;
    com->share(sharer, vals, vals.size());
    com->recon(vals, vals.size());
    EXPECT_EQ(vals.size(), 5u);
    for (size_t i = 0; i < vals.size(); ++i) {
        EXPECT_EQ(vals[i], static_cast<int>(i + 1));
    }
}

TEST_F(MpcCommunicatorTest, ReconForWho) {
    mpc_int val = 100;
    int sharer = 0;
    com->share(sharer, val);
    int recon_who = com->n - 1;
    com->recon(recon_who, &val, 1);
    com->broadcast(val, recon_who);
    EXPECT_EQ(val, 100);
}

TEST_F(MpcCommunicatorTest, ReconWithWho) {
    const size_t sz = 5;
    std::vector<mpc_int> vals(sz);
    for (size_t i = 0; i < sz; ++i) vals[i] = static_cast<int>(i * 10);
    int sharer = 0;
    com->share(sharer, vals.data(), sz);
    std::vector<int> who;
    for (int i = 0; i <= com->thres + 1 && i < com->n; ++i) who.push_back(i);
    if (who.size() <= static_cast<size_t>(com->thres + 1)) return;  // need enough parties
    com->recon(who, vals.data(), sz);
    for (size_t i = 0; i < sz; ++i) {
        EXPECT_EQ(vals[i], static_cast<int>(i * 10));
    }
}

TEST_F(MpcCommunicatorTest, ReconVectors) {
    vectors<mpc_int> vec(3, 4);
    for (size_t i = 0; i < vec.size(); ++i) vec.data()[i] = static_cast<int>(i);
    int sharer = 0;
    com->share(sharer, vec.data(), vec.size());
    com->recon(vec);
    for (size_t i = 0; i < vec.size(); ++i) {
        EXPECT_EQ(vec.data()[i], static_cast<int>(i));
    }
}

// --- Recon2 (2t-degree) ---
TEST_F(MpcCommunicatorTest, Recon2Single) {
    mpc_int a = 2, b = 3;
    com->share(0, a);
    com->share(1, b);
    mpc_int c = a * b;  // 2t-degree
    com->recon2(c);
    EXPECT_EQ(c, 6);
}

TEST_F(MpcCommunicatorTest, Recon2Array) {
    const size_t sz = 4;
    std::vector<mpc_int> a(sz), b(sz);
    for (size_t i = 0; i < sz; ++i) {
        a[i] = static_cast<int>(i + 1);
        b[i] = static_cast<int>(i + 2);
    }
    com->share(0, a.data(), sz);
    com->share(1, b.data(), sz);
    std::vector<mpc_int> c(sz);
    for (size_t i = 0; i < sz; ++i) c[i] = a[i] * b[i];
    com->recon2(c.data(), sz);
    for (size_t i = 0; i < sz; ++i) {
        EXPECT_EQ(c[i], static_cast<int>((i + 1) * (i + 2)));
    }
}

// --- Mul ---
TEST_F(MpcCommunicatorTest, Mul) {
    mpc_int a = 4, b = 5;
    com->share(0, a);
    com->share(1, b);
    mpc_int c = com->mul(a, b);
    com->reduce(&c, 1);
    com->recon(c);
    EXPECT_EQ(c, 20);
}

TEST_F(MpcCommunicatorTest, MulArray) {
    const size_t sz = 4;
    std::vector<mpc_int> a(sz), b(sz), res(sz);
    for (size_t i = 0; i < sz; ++i) {
        a[i] = static_cast<int>(i + 1);
        b[i] = static_cast<int>(i + 1);
    }
    com->share(0, a.data(), sz);
    com->share(1, b.data(), sz);
    com->mul(a.data(), b.data(), res.data(), sz);
    com->reduce(res.data(), sz);
    com->recon(res.data(), sz);
    for (size_t i = 0; i < sz; ++i) {
        EXPECT_EQ(res[i], static_cast<int>((i + 1) * (i + 1)));
    }
}

TEST_F(MpcCommunicatorTest, MulPub) {
    mpc_int a = 6, b = 7;
    com->share(0, a);
    com->share(1, b);
    mpc_int c = com->mul_pub(a, b);
    EXPECT_EQ(c, 42);
}

// --- Reduce ---
TEST_F(MpcCommunicatorTest, Reduce) {
    mpc_int a = 2, b = 3;
    com->share(0, a);
    com->share(1, b);
    mpc_int c = a * b;
    com->reduce(&c, 1);
    com->recon(c);
    EXPECT_EQ(c, 6);
}

// --- prepare_rand / fetch_rand ---
TEST_F(MpcCommunicatorTest, PrepareFetchRand) {
    com->prepare_rand(10);
    std::vector<mpc_int> r(5);
    com->fetch_rand(5, r.data());
    EXPECT_EQ(r.size(), 5u);
    com->clear_resource();
}

TEST_F(MpcCommunicatorTest, FetchRandSingle) {
    com->prepare_rand(1);
    mpc_int r = com->fetch_rand();
    (void)r;
    com->clear_resource();
}

// --- prepare_rand_double / fetch_rand_double ---
TEST_F(MpcCommunicatorTest, PrepareFetchRandDouble) {
    com->prepare_rand_double(5);
    std::vector<mpc_int> r(10);  // 2 per pair
    com->fetch_rand_double(5, r.data());
    com->clear_resource();
}

// --- prepare_rand_bit / fetch_rand_bit ---
TEST_F(MpcCommunicatorTest, PrepareFetchRandBit) {
    com->prepare_rand(20);  // rand_bit needs rand
    com->prepare_rand_bit(5);
    std::vector<mpc_int> bits(5);
    com->fetch_rand_bit(5, bits.data());
    // bits are shares - reconstruct and verify they are 0 or 1
    com->recon(bits.data(), bits.size());
    for (size_t i = 0; i < 5; ++i) {
        int b = static_cast<int>(bits[i]);
        EXPECT_TRUE(b == 0 || b == 1) << "bit " << i << " = " << b;
    }
    com->clear_resource();
}

// --- prepare_rand_digit / fetch_rand_digit ---
TEST_F(MpcCommunicatorTest, PrepareFetchRandDigit) {
    int base = 10;
    com->prepare_rand_bit(100);  // rand_digit needs rand_bit
    com->prepare_rand_digit(3, base);
    std::vector<mpc_int> r(3);
    com->fetch_rand_digit(3, base, r.data());
    // Reconstruct and verify values are in [0, base)
    com->recon(r.data(), r.size());
    for (size_t i = 0; i < 3; ++i) {
        int v = static_cast<int>(r[i]);
        EXPECT_GE(v, 0);
        EXPECT_LT(v, base);
    }
    com->clear_resource();
}

// --- Demux ---
TEST_F(MpcCommunicatorTest, Demux) {
    vectors<mpc_int> bits(2, 2);  // 2 numbers, 2 bits each
    bits[0][0] = 0; bits[0][1] = 1;
    bits[1][0] = 1; bits[1][1] = 0;
    com->share(0, bits.data(), bits.size());
    vectors<mpc_int> onehot = com->demux(bits);
    com->recon(onehot);
    // onehot should be 2x4 (one-hot encoding of 2-bit values)
    EXPECT_EQ(onehot.num, 2u);
    EXPECT_EQ(onehot.len, 4u);
}

// --- Peek ---
TEST_F(MpcCommunicatorTest, Peek) {
    mpc_int val = 999;
    com->share(0, val);
    mpc_int peeked = com->peek(val);
    EXPECT_EQ(peeked, 999);
}

TEST_F(MpcCommunicatorTest, PeekArray) {
    std::vector<mpc_int> vals = {10, 20, 30};
    com->share(0, vals.data(), vals.size());
    std::vector<mpc_int> peeked = com->peek(vals.data(), vals.size());
    EXPECT_EQ(peeked.size(), 3u);
    EXPECT_EQ(peeked[0], 10);
    EXPECT_EQ(peeked[1], 20);
    EXPECT_EQ(peeked[2], 30);
}

// --- Broadcast ---
TEST_F(MpcCommunicatorTest, Broadcast) {
    mpc_int val = com->me;
    com->broadcast(val, 0);
    EXPECT_EQ(val, 0);
}

TEST_F(MpcCommunicatorTest, BroadcastArray) {
    std::vector<mpc_int> vals(4);
    for (size_t i = 0; i < 4; ++i) vals[i] = static_cast<int>(i);
    com->broadcast(vals.data(), vals.size(), 0);
    for (size_t i = 0; i < 4; ++i) {
        EXPECT_EQ(vals[i], static_cast<int>(i));
    }
}

// --- recon_for ---
TEST_F(MpcCommunicatorTest, ReconForSingle) {
    mpc_int val = 42;
    com->share(0, val);
    int who = 1;
    com->recon_for(who, val);
    com->broadcast(val, who);
    EXPECT_EQ(val, 42);
}

TEST_F(MpcCommunicatorTest, ReconForArray) {
    const size_t sz = 4;
    std::vector<mpc_int> vals(sz);
    for (size_t i = 0; i < sz; ++i) vals[i] = static_cast<int>(i);
    com->share(0, vals.data(), sz);
    int who = 0;
    com->recon_for(who, vals.data(), sz);
    com->broadcast(vals.data(), sz, who);
    for (size_t i = 0; i < sz; ++i) {
        EXPECT_EQ(vals[i], static_cast<int>(i));
    }
}

// --- prepare_rand(who) ---
TEST_F(MpcCommunicatorTest, PrepareRandWho) {
    int who = 0;
    com->prepare_rand(who, 5);
    std::vector<mpc_int> r(5);
    com->fetch_rand(5, r.data());
    com->clear_resource();
}

// --- clear_run_mani / clear_resource ---
TEST_F(MpcCommunicatorTest, ClearResource) {
    com->prepare_rand(5);
    com->clear_resource();
    // After clear, fetch would need to auto-prepare (if ALLOW_AUTO_FIX) or throw
    // Just verify clear_resource executes without crash
    com->prepare_rand(1);
    mpc_int r = com->fetch_rand();
    (void)r;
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
