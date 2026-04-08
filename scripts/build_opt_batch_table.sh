#!/usr/bin/env bash
# Precompute optimal batch sizes for my_shuffle_2.
# Writes opt_batch_table.csv with all (sz,len) where sz*len < 2^20, sz power of 2.
#
# Usage: ./build_opt_batch_table.sh [output_file] [--force] [--n-parties N]
#   output_file: default opt_batch_table.csv in project root
#   --force: re-run even when output file already exists
#   --n-parties N: number of MPI parties (default: 5, or MPI_NUM_PARTIES env)
#
# Run from project root or build directory.
# Can take a long time for large sz; use --mca btl tcp,self if vader/shm fails.

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
BUILD_DIR="${BUILD_DIR:-$PROJECT_ROOT/build}"

OUTPUT_FILE="${PROJECT_ROOT}/opt_batch_table.csv"
N_PARTIES="${MPI_NUM_PARTIES:-5}"
FORCE=0
while [[ $# -gt 0 ]]; do
    case $1 in
        --force) FORCE=1; shift ;;
        --n-parties) N_PARTIES="$2"; shift 2 ;;
        *)       OUTPUT_FILE="$1"; shift ;;
    esac
done

BENCH_BIN=""
for p in "$BUILD_DIR/benchmark_shuffles" "$PROJECT_ROOT/build/benchmark_shuffles" "./benchmark_shuffles"; do
    if [[ -x "$p" ]]; then
        BENCH_BIN="$p"
        break
    fi
done
if [[ -z "$BENCH_BIN" ]]; then
    echo "Error: benchmark_shuffles not found. Build with: cd build && make benchmark_shuffles" >&2
    exit 1
fi

if [[ $FORCE -eq 0 ]] && [[ -f "$OUTPUT_FILE" ]] && [[ -s "$OUTPUT_FILE" ]]; then
    echo "Skipping (already exists: $OUTPUT_FILE). Use --force to re-run."
    exit 0
fi

echo "Building opt_batch_table -> $OUTPUT_FILE"
echo "Benchmark: $BENCH_BIN"
echo "This may take a long time for large sz..."

# Limit sz and len so it completes in ~5-15 min. Use OPT_BATCH_MAX_SZ, OPT_BATCH_MAX_LEN for more.
# Use BTL=tcp,self if vader/shm fails (e.g. /dev/shm full); omit for faster default.
MAX_SZ="${OPT_BATCH_MAX_SZ:-64}"
MAX_LEN="${OPT_BATCH_MAX_LEN:-256}"
MPI_EXTRA="${BTL:+--mca btl $BTL}"
OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1 \
    mpiexec $MPI_EXTRA -n "$N_PARTIES" "$BENCH_BIN" --opt-batch "$OUTPUT_FILE" "$MAX_SZ" "$MAX_LEN"

echo "Done. Table written to $OUTPUT_FILE"
