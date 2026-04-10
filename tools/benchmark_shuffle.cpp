/**
 * Benchmark shuffle protocols:
 * - keller_shuffle: serial Keller permutation baseline
 * - keller_based_our_shuffle: Keller permutation + semi-honest linear-online shuffle
 * - rpm_shuffle
 */

#include <chrono>
#include <cmath>
#include <ctime>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <boost/mpi.hpp>
#include <boost/serialization/vector.hpp>

#include "global.h"
#include "field_int.h"
#include "secret_share.h"
#include "random_dis.h"
#include "mpc_communicator.h"
#include "mpc_communicator.ipp"
#include "keller_based_shuffle.h"
#include "mpc_manifest.h"
#include "my_shuffle.h"
#include "rpm_shuffle.h"

namespace mpi = boost::mpi;

using mpc_int = field_int_128;

static constexpr double NET_TRANS_RATE = 1e8;
static constexpr double NET_DELAY = 0.02;

static std::vector<int> all_participants(int n) {
    std::vector<int> participants;
    participants.reserve(n);
    for (int i = 0; i < n; ++i) participants.push_back(i);
    return participants;
}

struct BenchmarkResult {
    std::string protocol;
    int sz = 0;
    int len = 0;
    size_t offline_comm = 0;
    size_t online_comm = 0;
    size_t offline_round = 0;
    size_t online_round = 0;
    double offline_time_sec = 0;
    double online_time_sec = 0;
    double wall_clock_sec = 0;
    std::string status = "OK";
};

static void print_csv(const BenchmarkResult& r) {
    double total = r.offline_time_sec + r.online_time_sec;
    std::cout << r.protocol << "," << r.sz << "," << r.len << ","
              << r.offline_comm << "," << r.online_comm << ","
              << r.offline_round << "," << r.online_round << ","
              << r.offline_time_sec << "," << r.online_time_sec << ","
              << total << "," << r.wall_clock_sec << ","
              << r.status << "\n";
}

static bool is_perfect_square(int x) {
    int s = static_cast<int>(std::sqrt(x));
    return s * s == x;
}

static bool is_sqrt_power_of_2(int x) {
    if (!is_perfect_square(x)) return false;
    int s = static_cast<int>(std::sqrt(x));
    return s > 0 && (s & (s - 1)) == 0;
}

static BenchmarkResult run_my_shuffle(mpc_comm<mpc_int>& com, int sz, int len,
        const std::string& protocol_name) {
    BenchmarkResult r;
    r.protocol = protocol_name;
    r.sz = sz;
    r.len = len;

    mpc_manifest<mpc_int> mani = {};
    my_shuffle(com, sz, &mani, len);

    com.clear_run_mani();
    std::clock_t t0 = std::clock();
    com.prepare(mani, false, false);
    std::clock_t t1 = std::clock();

    r.offline_comm = com.runtime_mani->cnt_comm;
    r.offline_round = com.runtime_mani->cnt_round;
    double offline_cpu = (t1 - t0) / static_cast<double>(CLOCKS_PER_SEC);

    std::vector<mpc_int> plain(sz * len);
    if (com.me == 0) {
        for (int i = 0; i < sz * len; ++i) plain[i] = static_cast<int>(i + 1);
    }
    mpi::broadcast(com.world, plain.data(), sz * len, 0);

    vectors<mpc_int> val(sz, len);
    for (int i = 0; i < sz; ++i)
        for (int j = 0; j < len; ++j)
            val[i][j] = plain[i * len + j];
    com.share(0, val.data(), sz * len);

    com.clear_run_mani();
    std::clock_t t2 = std::clock();
    my_shuffle(com, val, sz);
    std::clock_t t3 = std::clock();

    r.online_comm = com.runtime_mani->cnt_comm;
    r.online_round = com.runtime_mani->cnt_round;
    double online_cpu = (t3 - t2) / static_cast<double>(CLOCKS_PER_SEC);

    r.offline_time_sec = offline_cpu + r.offline_comm / NET_TRANS_RATE + NET_DELAY * r.offline_round;
    r.online_time_sec = online_cpu + r.online_comm / NET_TRANS_RATE + NET_DELAY * r.online_round;
    return r;
}

static BenchmarkResult run_keller_shuffle(mpc_comm<mpc_int>& com, int sz, int len) {
    BenchmarkResult r;
    r.protocol = "keller_shuffle";
    r.sz = sz;
    r.len = len;

    mpc_manifest<mpc_int> mani = {};
    keller_shuffle(com, sz, &mani, len, all_participants(com.n));

    com.clear_run_mani();
    std::clock_t t0 = std::clock();
    com.prepare(mani, false, false);
    std::clock_t t1 = std::clock();

    r.offline_comm = com.runtime_mani->cnt_comm;
    r.offline_round = com.runtime_mani->cnt_round;
    double offline_cpu = (t1 - t0) / static_cast<double>(CLOCKS_PER_SEC);

    std::vector<mpc_int> plain(sz * len);
    if (com.me == 0) {
        for (int i = 0; i < sz * len; ++i) plain[i] = static_cast<int>(i + 1);
    }
    mpi::broadcast(com.world, plain.data(), sz * len, 0);

    vectors<mpc_int> val(sz, len);
    for (int i = 0; i < sz; ++i)
        for (int j = 0; j < len; ++j)
            val[i][j] = plain[i * len + j];
    com.share(0, val.data(), sz * len);

    com.clear_run_mani();
    std::clock_t t2 = std::clock();
    keller_shuffle(com, val, sz);
    std::clock_t t3 = std::clock();

    r.online_comm = com.runtime_mani->cnt_comm;
    r.online_round = com.runtime_mani->cnt_round;
    double online_cpu = (t3 - t2) / static_cast<double>(CLOCKS_PER_SEC);

    r.offline_time_sec = offline_cpu + r.offline_comm / NET_TRANS_RATE + NET_DELAY * r.offline_round;
    r.online_time_sec = online_cpu + r.online_comm / NET_TRANS_RATE + NET_DELAY * r.online_round;
    return r;
}

static BenchmarkResult run_keller_based_our_shuffle(mpc_comm<mpc_int>& com, int sz, int len) {
    BenchmarkResult r;
    r.protocol = "keller_based_our_shuffle";
    r.sz = sz;
    r.len = len;

    mpc_manifest<mpc_int> mani = {};
    keller_based_our_shuffle(com, sz, &mani, len);

    com.clear_run_mani();
    std::clock_t t0 = std::clock();
    com.prepare(mani, false, false);
    std::clock_t t1 = std::clock();

    r.offline_comm = com.runtime_mani->cnt_comm;
    r.offline_round = com.runtime_mani->cnt_round;
    double offline_cpu = (t1 - t0) / static_cast<double>(CLOCKS_PER_SEC);

    std::vector<mpc_int> plain(sz * len);
    if (com.me == 0) {
        for (int i = 0; i < sz * len; ++i) plain[i] = static_cast<int>(i + 1);
    }
    mpi::broadcast(com.world, plain.data(), sz * len, 0);

    vectors<mpc_int> val(sz, len);
    for (int i = 0; i < sz; ++i)
        for (int j = 0; j < len; ++j)
            val[i][j] = plain[i * len + j];
    com.share(0, val.data(), sz * len);

    com.clear_run_mani();
    std::clock_t t2 = std::clock();
    keller_based_our_shuffle(com, val, sz);
    std::clock_t t3 = std::clock();

    r.online_comm = com.runtime_mani->cnt_comm;
    r.online_round = com.runtime_mani->cnt_round;
    double online_cpu = (t3 - t2) / static_cast<double>(CLOCKS_PER_SEC);

    r.offline_time_sec = offline_cpu + r.offline_comm / NET_TRANS_RATE + NET_DELAY * r.offline_round;
    r.online_time_sec = online_cpu + r.online_comm / NET_TRANS_RATE + NET_DELAY * r.online_round;
    return r;
}

static BenchmarkResult run_rpm_shuffle(mpc_comm<mpc_int>& com, int sz, int len) {
    BenchmarkResult r;
    r.protocol = "rpm_shuffle";
    r.sz = sz;
    r.len = len;

    mpc_manifest<mpc_int> mani = {};
    rpm_shuffle(com, sz, &mani, len);

    com.clear_run_mani();
    std::clock_t t0 = std::clock();
    com.prepare(mani, false, false);
    std::clock_t t1 = std::clock();

    r.offline_comm = com.runtime_mani->cnt_comm;
    r.offline_round = com.runtime_mani->cnt_round;
    double offline_cpu = (t1 - t0) / static_cast<double>(CLOCKS_PER_SEC);

    std::vector<mpc_int> plain(sz * len);
    if (com.me == 0) {
        for (int i = 0; i < sz * len; ++i) plain[i] = static_cast<int>(i + 1);
    }
    mpi::broadcast(com.world, plain.data(), sz * len, 0);

    vectors<mpc_int> val(sz, len);
    for (int i = 0; i < sz; ++i)
        for (int j = 0; j < len; ++j)
            val[i][j] = plain[i * len + j];
    com.share(0, val.data(), sz * len);

    com.clear_run_mani();
    std::clock_t t2 = std::clock();
    rpm_shuffle(com, val, sz);
    std::clock_t t3 = std::clock();

    r.online_comm = com.runtime_mani->cnt_comm;
    r.online_round = com.runtime_mani->cnt_round;
    double online_cpu = (t3 - t2) / static_cast<double>(CLOCKS_PER_SEC);

    r.offline_time_sec = offline_cpu + r.offline_comm / NET_TRANS_RATE + NET_DELAY * r.offline_round;
    r.online_time_sec = online_cpu + r.online_comm / NET_TRANS_RATE + NET_DELAY * r.online_round;
    return r;
}

int main(int argc, char* argv[]) {
    mpi::environment env(argc, argv);
    mpi::communicator world;

    std::string protocol;
    int sz = 0;
    int len = 0;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--protocol" && i + 1 < argc) {
            protocol = argv[++i];
        } else if (arg == "--sz" && i + 1 < argc) {
            sz = std::stoi(argv[++i]);
        } else if (arg == "--len" && i + 1 < argc) {
            len = std::stoi(argv[++i]);
        }
    }

    if (world.rank() != 0) {
        std::cout.setstate(std::ios_base::failbit);
        std::cerr.setstate(std::ios_base::failbit);
    }

    if (world.size() < 3) {
        if (world.rank() == 0) {
            std::cerr << "Need at least 3 MPI ranks, got " << world.size() << std::endl;
        }
        return 1;
    }

    if (protocol.empty() || sz <= 0 || len <= 0) {
        if (world.rank() == 0) {
            std::cerr << "Usage: mpiexec -n 5 benchmark_shuffle --protocol <name> --sz <n> --len <m>\n"
                      << "  Protocols: keller_shuffle, keller_based_our_shuffle, rpm_shuffle\n";
        }
        return 1;
    }

    if (protocol == "rpm_shuffle" && !is_sqrt_power_of_2(sz)) {
        if (world.rank() == 0) {
            BenchmarkResult err;
            err.protocol = protocol;
            err.sz = sz;
            err.len = len;
            err.status = "SKIP:sz_not_perfect_square";
            print_csv(err);
        }
        return 0;
    }

    mpc_comm<mpc_int> com(env, world);

    try {
        BenchmarkResult r;
        auto wall_start = std::chrono::high_resolution_clock::now();
        com.clear_resource();
        com.clear_run_mani();
        if (protocol == "my_shuffle") {
            r = run_my_shuffle(com, sz, len, protocol);
        } else if (protocol == "keller_shuffle") {
            r = run_keller_shuffle(com, sz, len);
        } else if (protocol == "keller_based_our_shuffle") {
            r = run_keller_based_our_shuffle(com, sz, len);
        } else if (protocol == "rpm_shuffle") {
            r = run_rpm_shuffle(com, sz, len);
        } else {
            if (world.rank() == 0) {
                std::cerr << "Unknown protocol: " << protocol << std::endl;
            }
            return 1;
        }

        auto wall_end = std::chrono::high_resolution_clock::now();
        r.wall_clock_sec = std::chrono::duration<double>(wall_end - wall_start).count();

        if (world.rank() == 0) {
            print_csv(r);
        }
    } catch (const std::exception& e) {
        if (world.rank() == 0) {
            BenchmarkResult err;
            err.protocol = protocol;
            err.sz = sz;
            err.len = len;
            err.status = std::string("ERROR:") + e.what();
            std::cerr << "ERROR: " << e.what() << std::endl;
            print_csv(err);
        }
        return 1;
    }

    return 0;
}
