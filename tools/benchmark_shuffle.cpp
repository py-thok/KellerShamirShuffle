/**
 * Benchmark shuffle protocols:
 * - keller_shuffle: serial Keller permutation baseline
 * - keller_based_our_shuffle: Keller permutation + semi-honest linear-online shuffle
 */

#include <algorithm>
#include <chrono>
#include <ctime>
#include <functional>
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
#include "security_model.h"

namespace mpi = boost::mpi;

#ifdef KSS_FIELD_64
using mpc_int = field_int_64;
#elif defined(KSS_FIELD_61)
using mpc_int = field_int_61;
#else
using mpc_int = field_int_128;
#endif

struct BenchmarkResult {
    std::string protocol;
    std::string security;
    int n = 0;
    int sz = 0;
    int len = 0;
    int run_id = 1;
    double offline_comm_avg_bytes = 0;
    double online_comm_avg_bytes = 0;
    double offline_comm_max_bytes = 0;
    double online_comm_max_bytes = 0;
    double offline_rounds_max = 0;
    double online_rounds_max = 0;
    double offline_cpu_avg_sec = 0;
    double online_cpu_avg_sec = 0;
    double offline_cpu_max_sec = 0;
    double online_cpu_max_sec = 0;
    double offline_wall_max_sec = 0;
    double online_wall_max_sec = 0;
    double wall_clock_max_sec = 0;
    std::string status = "OK";
};

static void print_csv(const BenchmarkResult& r) {
    std::cout << r.protocol << "," << r.security << "," << r.n << ","
              << r.sz << "," << r.len << "," << r.run_id << ","
              << r.offline_comm_avg_bytes << "," << r.online_comm_avg_bytes << ","
              << r.offline_comm_max_bytes << "," << r.online_comm_max_bytes << ","
              << r.offline_rounds_max << "," << r.online_rounds_max << ","
              << r.offline_cpu_avg_sec << "," << r.online_cpu_avg_sec << ","
              << r.offline_cpu_max_sec << "," << r.online_cpu_max_sec << ","
              << r.wall_clock_max_sec << ","
              << r.status << "\n";
}

static double average_across_parties(const mpi::communicator& world, double value) {
    double sum = 0;
    mpi::all_reduce(world, value, sum, std::plus<double>());
    return sum / world.size();
}

static double maximum_across_parties(const mpi::communicator& world, double value) {
    double maximum = 0;
    mpi::all_reduce(world, value, maximum, mpi::maximum<double>());
    return maximum;
}

static void reduce_result_across_parties(const mpi::communicator& world, BenchmarkResult& r) {
    const double offline_comm = r.offline_comm_avg_bytes;
    const double online_comm = r.online_comm_avg_bytes;
    const double offline_rounds = r.offline_rounds_max;
    const double online_rounds = r.online_rounds_max;
    const double offline_cpu = r.offline_cpu_avg_sec;
    const double online_cpu = r.online_cpu_avg_sec;

    r.offline_comm_avg_bytes = average_across_parties(world, offline_comm);
    r.online_comm_avg_bytes = average_across_parties(world, online_comm);
    r.offline_comm_max_bytes = maximum_across_parties(world, offline_comm);
    r.online_comm_max_bytes = maximum_across_parties(world, online_comm);
    r.offline_rounds_max = maximum_across_parties(world, offline_rounds);
    r.online_rounds_max = maximum_across_parties(world, online_rounds);
    r.offline_cpu_avg_sec = average_across_parties(world, offline_cpu);
    r.online_cpu_avg_sec = average_across_parties(world, online_cpu);
    r.offline_cpu_max_sec = maximum_across_parties(world, offline_cpu);
    r.online_cpu_max_sec = maximum_across_parties(world, online_cpu);
    r.offline_wall_max_sec = maximum_across_parties(world, r.offline_wall_max_sec);
    r.online_wall_max_sec = maximum_across_parties(world, r.online_wall_max_sec);
    r.wall_clock_max_sec = maximum_across_parties(world, r.wall_clock_max_sec);
}

static BenchmarkResult run_my_shuffle(mpc_comm<mpc_int>& com, int sz, int len,
        const std::string& protocol_name) {
    BenchmarkResult r;
    r.protocol = protocol_name;
    r.sz = sz;
    r.len = len;

    mpc_manifest<mpc_int> mani(com.security());
    my_shuffle(com, sz, &mani, len);

    com.clear_run_mani();
    std::clock_t t0 = std::clock();
    com.prepare(mani, false, false);
    std::clock_t t1 = std::clock();

    r.offline_comm_avg_bytes = com.runtime_mani->cnt_comm;
    r.offline_rounds_max = com.runtime_mani->cnt_round;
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

    r.online_comm_avg_bytes = com.runtime_mani->cnt_comm;
    r.online_rounds_max = com.runtime_mani->cnt_round;
    double online_cpu = (t3 - t2) / static_cast<double>(CLOCKS_PER_SEC);

    r.offline_cpu_avg_sec = offline_cpu;
    r.online_cpu_avg_sec = online_cpu;
    return r;
}

static BenchmarkResult run_keller_shuffle(mpc_comm<mpc_int>& com, int sz, int len) {
    BenchmarkResult r;
    r.protocol = "keller_shuffle";
    r.sz = sz;
    r.len = len;

    mpc_manifest<mpc_int> mani(com.security());
    keller_shuffle(com, sz, &mani, len);

    com.clear_run_mani();
    com.world.barrier();
    auto w0 = std::chrono::steady_clock::now();
    std::clock_t t0 = std::clock();
    com.prepare(mani, false, false);
    std::clock_t t1 = std::clock();
    auto w1 = std::chrono::steady_clock::now();

    r.offline_comm_avg_bytes = com.runtime_mani->cnt_comm;
    r.offline_rounds_max = com.runtime_mani->cnt_round;
    double offline_cpu = (t1 - t0) / static_cast<double>(CLOCKS_PER_SEC);
    r.offline_wall_max_sec = std::chrono::duration<double>(w1 - w0).count();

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
    com.world.barrier();
    auto w2 = std::chrono::steady_clock::now();
    std::clock_t t2 = std::clock();
    keller_shuffle(com, val, sz);
    std::clock_t t3 = std::clock();
    auto w3 = std::chrono::steady_clock::now();

    r.online_comm_avg_bytes = com.runtime_mani->cnt_comm;
    r.online_rounds_max = com.runtime_mani->cnt_round;
    double online_cpu = (t3 - t2) / static_cast<double>(CLOCKS_PER_SEC);
    r.online_wall_max_sec = std::chrono::duration<double>(w3 - w2).count();

    r.offline_cpu_avg_sec = offline_cpu;
    r.online_cpu_avg_sec = online_cpu;
    return r;
}

static BenchmarkResult run_keller_based_our_shuffle(mpc_comm<mpc_int>& com, int sz, int len) {
    BenchmarkResult r;
    r.protocol = "keller_based_our_shuffle";
    r.sz = sz;
    r.len = len;

    mpc_manifest<mpc_int> mani(com.security());
    keller_based_our_shuffle(com, sz, &mani, len);

    com.clear_run_mani();
    com.world.barrier();
    auto w0 = std::chrono::steady_clock::now();
    std::clock_t t0 = std::clock();
    com.prepare(mani, false, false);
    std::clock_t t1 = std::clock();
    auto w1 = std::chrono::steady_clock::now();

    r.offline_comm_avg_bytes = com.runtime_mani->cnt_comm;
    r.offline_rounds_max = com.runtime_mani->cnt_round;
    double offline_cpu = (t1 - t0) / static_cast<double>(CLOCKS_PER_SEC);
    r.offline_wall_max_sec = std::chrono::duration<double>(w1 - w0).count();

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
    com.world.barrier();
    auto w2 = std::chrono::steady_clock::now();
    std::clock_t t2 = std::clock();
    keller_based_our_shuffle(com, val, sz);
    std::clock_t t3 = std::clock();
    auto w3 = std::chrono::steady_clock::now();

    r.online_comm_avg_bytes = com.runtime_mani->cnt_comm;
    r.online_rounds_max = com.runtime_mani->cnt_round;
    double online_cpu = (t3 - t2) / static_cast<double>(CLOCKS_PER_SEC);
    r.online_wall_max_sec = std::chrono::duration<double>(w3 - w2).count();

    r.offline_cpu_avg_sec = offline_cpu;
    r.online_cpu_avg_sec = online_cpu;
    return r;
}

int main(int argc, char* argv[]) {
    mpi::environment env(argc, argv);
    mpi::communicator world;

    std::string protocol;
    security_model security = security_model::semi_honest;
    int sz = 0;
    int len = 0;
    int run_id = 1;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--protocol" && i + 1 < argc) {
            protocol = argv[++i];
        } else if (arg == "--security" && i + 1 < argc) {
            security = parse_security_model(argv[++i]);
        } else if (arg == "--sz" && i + 1 < argc) {
            sz = std::stoi(argv[++i]);
        } else if (arg == "--len" && i + 1 < argc) {
            len = std::stoi(argv[++i]);
        } else if (arg == "--run-id" && i + 1 < argc) {
            run_id = std::stoi(argv[++i]);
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

    if (protocol.empty() || sz <= 0 || len <= 0 || run_id <= 0) {
        if (world.rank() == 0) {
            std::cerr << "Usage: mpiexec -n 5 benchmark_shuffle --protocol <name> --security <semi_honest|malicious> --sz <n> --len <m> [--run-id <positive integer>]\n"
                      << "  Protocols: keller_shuffle, keller_based_our_shuffle\n";
        }
        return 1;
    }

    try {
        mpc_comm<mpc_int> com(env, world, security);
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
        } else {
            if (world.rank() == 0) {
                std::cerr << "Unknown protocol: " << protocol << std::endl;
            }
            return 1;
        }

        auto wall_end = std::chrono::high_resolution_clock::now();
        r.security = to_string(security);
        r.n = world.size();
        r.run_id = run_id;
        r.wall_clock_max_sec = std::chrono::duration<double>(wall_end - wall_start).count();
        reduce_result_across_parties(world, r);

        if (world.rank() == 0) {
            std::cerr << "PHASE_WALL offline_wall_max_sec=" << r.offline_wall_max_sec
                      << " online_wall_max_sec=" << r.online_wall_max_sec << "\n";
            print_csv(r);
        }
    } catch (const std::exception& e) {
        if (world.rank() == 0) {
            BenchmarkResult err;
            err.protocol = protocol;
            err.security = to_string(security);
            err.n = world.size();
            err.sz = sz;
            err.len = len;
            err.run_id = run_id;
            err.status = std::string("ERROR:") + e.what();
            std::cerr << "ERROR: " << e.what() << std::endl;
            print_csv(err);
        }
        return 1;
    }

    return 0;
}
