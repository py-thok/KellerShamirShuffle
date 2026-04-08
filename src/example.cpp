#include "example.h"
#include "mpc_communicator.ipp"

void exmaple_mul(
	mpi::environment& env,
	mpi::communicator& world
) {
    typedef field_int_128 mpc_int;
    mpc_comm<mpc_int> com(env, world); // env and world are from MPI
    if (com.n < 3) {
        throw std::invalid_argument("example_mul: need at least 3 parties.");
    }
    mpc_int a = com.me, b = com.me;
    com.share(2, a); // party P0 shares its a = 2
    com.share(3, b); // party P1 shares its b = 3
    mpc_int c = a * b; // parties compute c = ab = 6, shared as 2t-degree polynomial
    com.reduce(&c, 1); // reduce c to t-degree polynomial
    com.recon(c); // reconstruct c
    std::cout << "Party " << com.me << ": a * b = " << c << std::endl;
}