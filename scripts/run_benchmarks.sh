#!/bin/bash
#
# Run shuffle benchmarks with timeout. Generates one CSV per (sz, len) in
# results/ folder.
#
# Prerequisites:
#   - opt_batch_table is built (run: make run_opt_batch)
#   - benchmark_shuffle is built (run: make benchmark_shuffle)
#
# Usage: ./scripts/run_benchmarks.sh --sz "S1,S2,..." --len "L1,L2,..." [options]
#
# Required:
#   --sz    Comma-separated sz values (e.g. "16,256,1024")
#   --len   Comma-separated len values (e.g. "1,16")
#
# Optional: [--n-parties N] [--time-limit SEC] [--build-dir DIR] [--opt-table PATH] [--force]

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
BUILD_DIR="${PROJECT_ROOT}/build"
OUTPUT_DIR="${BUILD_DIR}/results"
OPT_TABLE="${PROJECT_ROOT}/opt_batch_table.csv"
N_PARTIES=5
TIME_LIMIT=3600
FORCE=0
SZ_LIST=()
LEN_LIST=()

PROTOCOLS=(my_shuffle_2_auto keller_shuffle rpm_shuffle)

while [[ $# -gt 0 ]]; do
    case $1 in
        --sz)
            [[ -z "${2:-}" ]] && { echo "ERROR: --sz requires a value"; exit 1; }
            IFS=',;' read -ra SZ_LIST <<< "$2"
            shift 2
            ;;
        --len)
            [[ -z "${2:-}" ]] && { echo "ERROR: --len requires a value"; exit 1; }
            IFS=',;' read -ra LEN_LIST <<< "$2"
            shift 2
            ;;
        --time-limit)
            TIME_LIMIT="$2"
            shift 2
            ;;
        --build-dir)
            BUILD_DIR="$2"
            shift 2
            ;;
        --opt-table)
            OPT_TABLE="$2"
            shift 2
            ;;
        --n-parties)
            N_PARTIES="$2"
            shift 2
            ;;
        --force)
            FORCE=1
            shift
            ;;
        *)
            echo "Unknown option: $1"
            exit 1
            ;;
    esac
done

if [[ ${#SZ_LIST[@]} -eq 0 ]] || [[ ${#LEN_LIST[@]} -eq 0 ]]; then
    echo "ERROR: --sz and --len are required (no default values)"
    echo "Usage: $0 --sz \"16,256,1024\" --len \"1,16\" [--n-parties 5] [--time-limit 600] [--build-dir DIR] [--opt-table PATH] [--force]"
    exit 1
fi

OUTPUT_DIR="${BUILD_DIR}/results"
BENCHMARK_BIN="${BUILD_DIR}/benchmark_shuffle"

if [[ ! -f "$BENCHMARK_BIN" ]]; then
    echo "ERROR: benchmark_shuffle not found at $BENCHMARK_BIN"
    echo "Run: cd build && make benchmark_shuffle"
    exit 1
fi

if [[ ! -f "$OPT_TABLE" ]]; then
    echo "ERROR: opt_batch_table not found at $OPT_TABLE"
    echo "Run: make run_opt_batch"
    exit 1
fi

mkdir -p "$OUTPUT_DIR"

# Sort sz and len numerically so we process smaller (sz, len) first
SZ_LIST=($(printf '%s\n' "${SZ_LIST[@]}" | sort -n))
LEN_LIST=($(printf '%s\n' "${LEN_LIST[@]}" | sort -n))

CSV_HEADER="protocol,sz,len,offline_comm,online_comm,offline_round,online_round,offline_time_sec,online_time_sec,total_time_sec,wall_clock_sec,status"

# Track failed (sz, len) per protocol: "sz1:len1 sz2:len2 ..."
declare -A PROTOCOL_FAILURES

has_strictly_smaller_failure() {
    local protocol="$1" sz="$2" len="$3"
    local pairs="${PROTOCOL_FAILURES[$protocol]:-}"
    for pair in $pairs; do
        [[ -z "$pair" ]] && continue
        local s="${pair%%:*}" l="${pair##*:}"
        if [[ "$s" -le "$sz" && "$l" -le "$len" ]]; then
            return 0
        fi
    done
    return 1
}

record_failure() {
    local protocol="$1" sz="$2" len="$3"
    local key="${sz}:${len}"
    local existing="${PROTOCOL_FAILURES[$protocol]:-}"
    if [[ -z "$existing" ]]; then
        PROTOCOL_FAILURES[$protocol]="$key"
    else
        PROTOCOL_FAILURES[$protocol]="$existing $key"
    fi
}

run_one() {
    local protocol="$1"
    local sz="$2"
    local len="$3"
    local output exit_code
    set +e
    # Use mpiexec --timeout so MPI processes are cleanly terminated; timeout -k 2 as backup
    output=$(timeout -k 2 "$TIME_LIMIT" env OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1 \
        mpiexec --timeout "$TIME_LIMIT" -n "$N_PARTIES" "$BENCHMARK_BIN" \
        --protocol "$protocol" --sz "$sz" --len "$len" \
        --opt-table "$OPT_TABLE" 2>/dev/null)
    exit_code=$?
    set -e
    # 124 = timeout(1) killed; 110 = mpiexec ETIMEDOUT
    if [[ $exit_code -eq 124 ]] || [[ $exit_code -eq 110 ]]; then
        echo "$protocol,$sz,$len,0,0,0,0,0,0,0,0,TIMEOUT"
        return 1
    elif [[ -n "$output" ]]; then
        local line
        line=$(echo "$output" | tail -1)
        if [[ -n "$line" ]] && [[ "$line" == *","* ]]; then
            echo "$line"
            local status="${line##*,}"
            if [[ "$status" == TIMEOUT ]] || [[ "$status" == ERROR* ]]; then
                return 1
            fi
            return 0
        fi
    fi
    # No valid output (crash, kill, malformed, etc.)
    echo "$protocol,$sz,$len,0,0,0,0,0,0,0,0,UNEXPECTED_ERROR"
    return 1
}

for sz in "${SZ_LIST[@]}"; do
    for len in "${LEN_LIST[@]}"; do
        CSV_FILE="${OUTPUT_DIR}/sz${sz}_len${len}.csv"
        if [[ $FORCE -eq 0 ]] && [[ -f "$CSV_FILE" ]] && [[ -s "$CSV_FILE" ]]; then
            echo "Skipping sz=$sz len=$len (already exists: $CSV_FILE)"
            continue
        fi
        echo "Benchmarking sz=$sz len=$len -> $CSV_FILE"
        echo "$CSV_HEADER" > "$CSV_FILE"
        for protocol in "${PROTOCOLS[@]}"; do
            # rpm_shuffle requires sz to be perfect square with sqrt(sz) power of 2 (e.g. 4, 16, 64)
            if [[ "$protocol" == "rpm_shuffle" ]]; then
                if ! python3 -c "
import math, sys
sz = $sz
s = int(math.sqrt(sz))
valid = (s * s == sz and s > 0 and (s & (s - 1)) == 0)
sys.exit(0 if valid else 1)
" 2>/dev/null; then
                    echo "$protocol,$sz,$len,0,0,0,0,0,0,0,0,SKIP:sz_not_perfect_square" >> "$CSV_FILE"
                    continue
                fi
            fi
            if has_strictly_smaller_failure "$protocol" "$sz" "$len"; then
                echo "$protocol,$sz,$len,0,0,0,0,0,0,0,0,EXPECTING_TIMEOUT" >> "$CSV_FILE"
                continue
            fi
            if run_one "$protocol" "$sz" "$len" >> "$CSV_FILE"; then
                :
            else
                record_failure "$protocol" "$sz" "$len"
            fi
        done
        echo "  -> $(wc -l < "$CSV_FILE") lines"
    done
done

echo "Done. Results in $OUTPUT_DIR/"
