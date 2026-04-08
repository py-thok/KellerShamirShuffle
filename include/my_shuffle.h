/*
 * Public shuffle interface.
 *
 * The current my_shuffle implementation uses the Keller-style shuffle
 * precomputation and online application path.
 */

#pragma once

#include "keller_shuffle.h"

template <typename mpc_int>
inline void my_shuffle(mpc_comm<mpc_int>& com, int sz,
    mpc_manifest<mpc_int>* mani, int len = 1) {
    keller_shuffle(com, sz, mani, len);
}

template <typename mpc_int>
inline void my_shuffle(mpc_comm<mpc_int>& com, vectors<mpc_int>& val, int sz) {
    keller_shuffle(com, val, sz);
}

template <typename mpc_int>
inline void my_shuffle(mpc_comm<mpc_int>& com, vectors<mpc_int> val[], int sz) {
    keller_shuffle(com, val, sz);
}
