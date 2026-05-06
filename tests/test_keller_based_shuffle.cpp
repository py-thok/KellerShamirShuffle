/**
 * GTest suite for the Keller-based semi-honest linear-online shuffle.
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

TEST_F(KellerBasedShuffleTest, MaliciousPathRejectsUntilOnlineChainVerificationExists) {
    const int sz = 8;
    const int len = 1;

    mpc_comm<mpc_int> malicious_com(*g_env, *g_world, security_model::malicious);
    mpc_manifest<mpc_int> mani;
    keller_based_our_shuffle(malicious_com, sz, &mani, len);
    EXPECT_EQ(mani.security, security_model::malicious);
    malicious_com.prepare(mani, false, false);

    vectors<mpc_int> val(sz, len);
    for (int i = 0; i < sz; ++i) {
        val[i][0] = static_cast<int>(i + 1);
    }
    malicious_com.share(0, val.data(), sz * len);

    EXPECT_THROW(keller_based_our_shuffle(malicious_com, val, sz), std::logic_error);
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
