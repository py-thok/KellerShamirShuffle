#pragma once

#include "Benes_network.h"

#define DECLARE_MANIFEST(mpc_int) mpc_manifest<mpc_int> submani = {}, temmani = {}, temrun_mani = {}
#define DO_PARALLEL_MANI(COM) \
if (mani) submani.security = mani->security, temmani.security = mani->security;\
else temrun_mani = *(COM).runtime_mani, (COM).clear_run_mani()
#define STAGE_PARALLEL_MANI(COM) \
if (mani) submani.parallel(temmani), temmani = {}, temmani.security = mani->security;\
else submani.parallel(*(COM).runtime_mani), (COM).clear_run_mani()
#define END_PARALLEL_MANI(COM)\
if (mani) mani->sum_up(submani), submani = {}, submani.security = mani->security;\
else *(COM).runtime_mani = temrun_mani, (COM).runtime_mani->sum_up(submani), submani = {}
#define PARALLEL_MANI (mani ? &temmani : mani)
