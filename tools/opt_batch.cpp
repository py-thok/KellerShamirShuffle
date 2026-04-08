/**
 * Find optimal batch_size for my_shuffle_2.
 *
 * By default, generates (sz, len) pairs required by run_benchmarks_sz and
 * run_benchmarks_len:
 *   - run_benchmarks_sz: sz in {256,1024,4096,16384,65536,262144}, len=1
 *   - run_benchmarks_len: sz=4096, len in {1,2,4,8,16,32,64,128,256,512,1024,2048}
 *
 * Run: mpiexec -n 5 opt_batch [--net-rate RATE] [--net-delay DELAY] [--output FILE]
 */

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iostream>
#include <set>
#include <string>
#include <vector>

#include <boost/mpi.hpp>
#include <boost/serialization/utility.hpp>
#include <boost/serialization/vector.hpp>

#include "field_int.h"
#include "global.h"
#include "mpc_communicator.h"
#include "mpc_communicator.ipp"
#include "mpc_manifest.h"
#include "my_shuffle_2.h"
#include "opt_batch_table.h"
#include "random_dis.h"
#include "secret_share.h"

namespace mpi = boost::mpi;

using mpc_int = field_int_128;

static int get_depth(int sz) {
    int logn = 0;
    while ((1 << logn) < sz) ++logn;
    return 2 * logn - 1;
}

struct Shuffle2Metrics {
    size_t offline_comm = 0;
    size_t online_comm = 0;
    size_t offline_round = 0;
    size_t online_round = 0;
    double offline_time_sec = 0;
    double online_time_sec = 0;
};

static Shuffle2Metrics measure_shuffle_2(
    mpc_comm<mpc_int>& com, int sz, int len, int batch_size) {
    Shuffle2Metrics m;

    mpc_manifest<mpc_int> mani = {};
    my_shuffle_2(com, sz, len, batch_size, &mani);

    com.clear_run_mani();
    auto t0 = std::chrono::high_resolution_clock::now();
    com.prepare(mani, false, false);
    auto t1 = std::chrono::high_resolution_clock::now();

    m.offline_comm = com.runtime_mani->cnt_comm;
    m.offline_round = com.runtime_mani->cnt_round;
    m.offline_time_sec = std::chrono::duration<double>(t1 - t0).count();

    std::vector<mpc_int> plain(sz * len);
    if (com.me == 0) {
        for (int i = 0; i < sz * len; ++i) plain[i] = static_cast<int>(i + 1);
    }
    mpi::broadcast(com.world, plain.data(), sz * len, 0);

    vectors<mpc_int> val(sz, len);
    for (int i = 0; i < sz; ++i) {
        for (int j = 0; j < len; ++j) {
            val[i][j] = plain[i * len + j];
        }
    }
    com.share(0, val.data(), sz * len);

    com.clear_run_mani();
    auto t2 = std::chrono::high_resolution_clock::now();
    my_shuffle_2(com, val, sz, batch_size);
    auto t3 = std::chrono::high_resolution_clock::now();

    m.online_comm = com.runtime_mani->cnt_comm;
    m.online_round = com.runtime_mani->cnt_round;
    m.online_time_sec = std::chrono::duration<double>(t3 - t2).count();
    return m;
}

static int max_batch_to_try(int sz, int depth) {
    int max_by_power = 0;
    while ((1 << (max_by_power + 1)) <= sz) ++max_by_power;
    return std::min({7, depth, max_by_power});
}

static int find_opt_batch_2(mpc_comm<mpc_int>& com, int sz, int len, int depth,
    double net_trans_rate, double net_delay) {
    double best_time = 1e30;
    int best_batch = 1;
    int max_batch = max_batch_to_try(sz, depth);

    for (int batch_size = 1; batch_size <= max_batch; ++batch_size) {
        com.clear_resource();
        Shuffle2Metrics m = measure_shuffle_2(com, sz, len, batch_size);
        double sim_offline = m.offline_comm / net_trans_rate + net_delay * m.offline_round;
        double sim_online = m.online_comm / net_trans_rate + net_delay * m.online_round;
        double total = m.offline_time_sec + m.online_time_sec + sim_offline + sim_online;
        if (total < best_time) {
            best_time = total;
            best_batch = batch_size;
        }
    }
    return best_batch;
}

int main(int argc, char* argv[]) {
    mpi::environment env(argc, argv);
    mpi::communicator world;

    double net_trans_rate = 1e8;
    double net_delay = 0.02;
    std::string output_file = "opt_batch_table.csv";

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--net-rate" && i + 1 < argc) {
            net_trans_rate = std::stod(argv[++i]);
        } else if (arg == "--net-delay" && i + 1 < argc) {
            net_delay = std::stod(argv[++i]);
        } else if (arg == "--output" && i + 1 < argc) {
            output_file = argv[++i];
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

    mpc_comm<mpc_int> com(env, world);

    std::vector<std::pair<int, int>> existing_keys;
    if (world.rank() == 0) {
        opt_batch_table existing_table = load_opt_batch_table(output_file);
        for (const auto& [k, v] : existing_table.data) {
            (void)v;
            existing_keys.push_back(k);
        }
        std::cerr << "Loaded " << existing_keys.size() << " existing (sz,len) entries from "
                  << output_file << std::endl;
    }
    mpi::broadcast(world, existing_keys, 0);

    std::set<std::pair<int, int>> skip_set(existing_keys.begin(), existing_keys.end());

    std::ofstream ofs;
    if (world.rank() == 0) {
        ofs.open(output_file, std::ios::app);
        if (!ofs) {
            std::cerr << "Failed to open " << output_file << " for appending" << std::endl;
            return 1;
        }
        if (skip_set.empty()) {
            ofs << "sz,len,opt_batch\n";
            ofs.flush();
        }
    }

    static const std::vector<int> BENCH_SZ = {256, 1024, 4096, 16384, 65536, 262144};
    static const std::vector<int> BENCH_LEN = {1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048};

    std::set<std::pair<int, int>> to_compute;
    for (int sz : BENCH_SZ) to_compute.insert({sz, 1});
    for (int len : BENCH_LEN) to_compute.insert({4096, len});

    std::vector<std::pair<int, int>> ordered(to_compute.begin(), to_compute.end());
    std::sort(ordered.begin(), ordered.end(),
              [](const std::pair<int, int>& a, const std::pair<int, int>& b) {
                  return a.first * a.second < b.first * b.second;
              });

    for (const auto& [sz, len] : ordered) {
        if (skip_set.count({sz, len})) {
            if (world.rank() == 0) {
                std::cerr << "sz=" << sz << " len=" << len << " (skip, already in table)"
                          << std::endl;
            }
            continue;
        }

        int depth = get_depth(sz);
        if (depth < 1) continue;

        if (world.rank() == 0) {
            std::cerr << "sz=" << sz << " len=" << len << " ... " << std::flush;
        }

        int opt_batch = find_opt_batch_2(com, sz, len, depth, net_trans_rate, net_delay);

        if (world.rank() == 0) {
            ofs << sz << "," << len << "," << opt_batch << "\n";
            ofs.flush();
            skip_set.insert({sz, len});
            std::cerr << "opt_batch=" << opt_batch << std::endl;
        }
    }

    if (world.rank() == 0) {
        ofs.close();
        std::cerr << "Done. Results written to " << output_file << std::endl;
    }

    return 0;
}
