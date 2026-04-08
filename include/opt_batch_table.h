/*
 * Load optimal batch_size table from opt_batch_table.csv.
 * The table is produced by tools/opt_batch.cpp (run: mpiexec -n 5 opt_batch).
 *
 * The preferred format is:
 *   sz,len,opt_batch
 *
 * For backward compatibility the loader also accepts the legacy format:
 *   sz,len,opt_batch_1,opt_batch_2
 * and uses opt_batch_2.
 */

#pragma once

#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <utility>

struct opt_batch_table {
    std::map<std::pair<int, int>, int> data;

    int get_opt_batch(int sz, int len) const {
        auto it = data.find({sz, len});
        if (it != data.end()) return it->second;
        return 1;
    }

    bool has(int sz, int len) const {
        return data.count({sz, len}) > 0;
    }
};

inline opt_batch_table load_opt_batch_table(const std::string& path) {
    opt_batch_table table;
    std::ifstream ifs(path);
    if (!ifs) return table;

    std::string line;
    if (!std::getline(ifs, line)) return table;
    const bool new_format = (line == "sz,len,opt_batch");
    const bool legacy_format = (line == "sz,len,opt_batch_1,opt_batch_2");
    if (!new_format && !legacy_format) return table;

    while (std::getline(ifs, line)) {
        if (line.empty()) continue;
        std::istringstream iss(line);
        int sz = 0, len = 0, opt = 0, unused = 0;
        char comma = '\0';
        if (new_format) {
            if (iss >> sz >> comma >> len >> comma >> opt) {
                table.data[{sz, len}] = opt;
            }
        } else {
            if (iss >> sz >> comma >> len >> comma >> unused >> comma >> opt) {
                table.data[{sz, len}] = opt;
            }
        }
    }
    return table;
}
