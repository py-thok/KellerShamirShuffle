/**
 * Test that shuffle protocols do not dramatically waste random resources.
 * For each protocol: run offline -> prepare -> online, then verify leftover
 * rand resources are within acceptable bound (waste < 20% of allocated).
 *
 * Allocation/consumption summary (n=parties, sz=size, len=vector length):
 * cnt_rand_double counts Beaver triples (each triple = 2 mpc_int in storage).
 *
 * my_shuffle: cnt_rand_double = n * num_batches * sz * len
 *
 * rpm_shuffle: cnt_rand_double = RPM_Q*(2n-1)*s^3 + RPM_Q*s^2*len,
 *   cnt_rand = RPM_Q*2*n*s^2
 *
 * Run with: mpiexec -n 5 test_rand_waste
 */

#include <gtest/gtest.h>
#include <boost/mpi.hpp>
#include <functional>
#include <utility>
#include <vector>

#include "global.h"
#include "field_int.h"
#include "secret_share.h"
#include "random_dis.h"
#include "mpc_communicator.h"
#include "mpc_communicator.ipp"
#include "mpc_manifest.h"
#include "my_shuffle.h"
#include "rpm_shuffle.h"

namespace mpi = boost::mpi;

using mpc_int = field_int_128;

static mpi::environment* g_env = nullptr;
static mpi::communicator* g_world = nullptr;

static constexpr double MAX_WASTE_RATIO = 0.20;

static const std::vector<std::pair<int, int>> SZ_LEN_COMBOS = {
    {4, 1}, {4, 2}, {4, 16},
    {8, 1}, {8, 2}, {8, 16},
    {16, 1}, {16, 2}, {16, 16},
    {32, 1}, {32, 2}, {32, 16},
    {64, 1}, {64, 2}, {64, 16},
};

static const std::vector<std::pair<int, int>> RPM_SZ_LEN_COMBOS = {
    {4, 1}, {4, 2}, {4, 16},
    {16, 1}, {16, 2}, {16, 16},
    {64, 1}, {64, 2}, {64, 16},
};

class RandWasteTest : public ::testing::Test {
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

    void run_and_check_waste(const char* name, int sz, int len,
            std::function<void(mpc_manifest<mpc_int>&)> build_mani,
            std::function<void()> run_online) {
        com->clear_resource();
        mpc_manifest<mpc_int> mani = {};
        build_mani(mani);

        size_t alloc_rand = mani.cnt_rand;
        size_t alloc_rand_double = mani.cnt_rand_double;
        size_t alloc_rand_bit = mani.cnt_rand_bit;
        size_t alloc_rand_sum = mani.cnt_rand_sum;
        size_t alloc_rand_inv = mani.cnt_rand_inv;

        com->prepare(mani, false, false);
        run_online();

        auto rem = com->get_rand_resource_counts();
        if (com->me == 0) {
            std::string ctx = std::string(name) + " sz=" + std::to_string(sz) + " len=" + std::to_string(len);
            auto check = [&](const char* res_name, size_t leftover, size_t allocated) {
                if (allocated > 0 && leftover > static_cast<size_t>(allocated * MAX_WASTE_RATIO)) {
                    ADD_FAILURE() << ctx << ": " << res_name << " waste " << leftover
                        << " leftover vs " << allocated << " allocated ("
                        << (100.0 * leftover / allocated) << "%)";
                }
            };
            check("rand_double", rem.rand_double_pairs, alloc_rand_double);
            check("rand", rem.rand_size, alloc_rand);
            check("rand_bit", rem.rand_bit_size, alloc_rand_bit);
            check("rand_sum", rem.rand_sum_size, alloc_rand_sum);
            check("rand_inv", rem.rand_inv_pairs, alloc_rand_inv);
        }
    }

    std::unique_ptr<mpc_comm<mpc_int>> com;
};

TEST_F(RandWasteTest, MyShuffle) {
    for (const auto& [sz, len] : SZ_LEN_COMBOS) {
        std::vector<mpc_int> plain(sz * len);
        if (com->me == 0) {
            for (int i = 0; i < sz * len; ++i) plain[i] = static_cast<int>(i + 1);
        }
        mpi::broadcast(com->world, plain.data(), sz * len, 0);

        run_and_check_waste("my_shuffle", sz, len,
            [&](mpc_manifest<mpc_int>& mani) {
                my_shuffle(*com, sz, &mani, len);
            },
            [&]() {
                vectors<mpc_int> val(sz, len);
                for (int i = 0; i < sz; ++i)
                    for (int j = 0; j < len; ++j)
                        val[i][j] = plain[i * len + j];
                com->share(0, val.data(), sz * len);
                my_shuffle(*com, val, sz);
                com->recon(val.data(), sz * len);
            });
    }
}

TEST_F(RandWasteTest, RpmShuffle) {
    for (const auto& [sz, len] : RPM_SZ_LEN_COMBOS) {
        std::vector<mpc_int> plain(sz * len);
        if (com->me == 0) {
            for (int i = 0; i < sz * len; ++i) plain[i] = static_cast<int>(i + 1);
        }
        mpi::broadcast(com->world, plain.data(), sz * len, 0);

        run_and_check_waste("rpm_shuffle", sz, len,
            [&](mpc_manifest<mpc_int>& mani) {
                rpm_shuffle(*com, sz, &mani, len);
            },
            [&]() {
                vectors<mpc_int> val(sz, len);
                for (int i = 0; i < sz; ++i)
                    for (int j = 0; j < len; ++j)
                        val[i][j] = plain[i * len + j];
                com->share(0, val.data(), sz * len);
                rpm_shuffle(*com, val, sz);
                com->recon(val.data(), sz * len);
            });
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
