#pragma once

#include <boost/mpi.hpp>

#include "global.h"
#include "field_int.h"
#include "secret_share.h"
#include "random_dis.h"

#define MAX_THRES(n) ((n+1)/2-1)
#define SHOULD_SEND(n, me, who, thres) ((((me) >= (who)) && (((me) - (who)) <= (thres))) || (((me) + (n) - (who)) <= (thres)))

const bool DEBUG_MPC_COMM = false;

#define DEBUG_TIMER


/*
* In case of real execution, ALLOW_AUTO_FIX should be defined as true.
* This micro allows mpc_comm.prepare_rand_xxx to fetch extra random bits when needed.
* Since, e.g. prepare_rand_inv and prepare_rand_bit has negligible probability (1/mod) to fail.
*/
#define ALLOW_AUTO_FIX true


const int MAXLEN_SELVEC(20);
const int LAMBDA(40);

//typedef field_int_128 mpc_int;


const int num_test(1);

namespace mpi = boost::mpi;

