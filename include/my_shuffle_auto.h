/*
 * Auto batch_size wrapper for my_shuffle_2.
 * Look up optimal batch_size from opt_batch_table. If (sz, len) is not found,
 * output a warning and throw std::runtime_error.
 */

#pragma once

#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <string>

#include "my_shuffle_2.h"
#include "opt_batch_table.h"

namespace my_shuffle_auto_detail {

inline int get_depth(int sz) {
    int logn = 0;
    while ((1 << logn) < sz) ++logn;
    return 2 * logn - 1;
}

inline int lookup_batch(const opt_batch_table& table, int sz, int len) {
    if (!table.has(sz, len)) {
        std::cerr << "my_shuffle_2_auto: WARNING: (sz=" << sz << ", len=" << len
                  << ") not found in opt_batch_table. Run opt_batch to generate the table."
                  << std::endl;
        throw std::runtime_error("my_shuffle_2_auto: (sz=" + std::to_string(sz) +
            ", len=" + std::to_string(len) + ") not in opt_batch_table");
    }
    return std::min(table.get_opt_batch(sz, len), get_depth(sz));
}

}  // namespace my_shuffle_auto_detail

template <typename mpc_int>
void my_shuffle_2_auto(mpc_comm<mpc_int>& com, int sz, int len,
    mpc_manifest<mpc_int>* mani, const opt_batch_table& table) {
    int batch_size = my_shuffle_auto_detail::lookup_batch(table, sz, len);
    my_shuffle_2(com, sz, len, batch_size, mani);
}

template <typename mpc_int>
void my_shuffle_2_auto(mpc_comm<mpc_int>& com, vectors<mpc_int>& val,
    int sz, const opt_batch_table& table) {
    int len = static_cast<int>(val.len);
    int batch_size = my_shuffle_auto_detail::lookup_batch(table, sz, len);
    my_shuffle_2(com, val, sz, batch_size);
}

template <typename mpc_int>
void my_shuffle_2_auto(mpc_comm<mpc_int>& com, vectors<mpc_int> val[],
    int sz, const opt_batch_table& table) {
    int len = static_cast<int>(val[0].len);
    int batch_size = my_shuffle_auto_detail::lookup_batch(table, sz, len);
    my_shuffle_2(com, val, sz, batch_size);
}
