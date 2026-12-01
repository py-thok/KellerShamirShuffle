#!/bin/bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

BUILD_DIR=""
OUTPUT_DIR="${PROJECT_ROOT}/results"
TIME_LIMIT=3600
FORCE=0
SECURITY_MODEL="semi_honest"
REPETITIONS=1

OUTPUT_PROTOCOLS=("keller_shuffle" "keller_based_our_shuffle")
BENCHMARK_PROTOCOLS=("keller_shuffle" "keller_based_our_shuffle")
PARTY_CASES=(3 6 9 12 15)
SIZE_CASES=(16384 65536 262144 1048576 4194304)
FIXED_LEN=1
FIXED_SIZE=65536
FIXED_PARTIES=3
RUN_PARTY_SWEEP=1
RUN_SIZE_SWEEP=1

usage() {
    cat <<EOF
Usage: $0 [options]

Run two benchmark suites and write one CSV per (n, sz, len):
  1. n = 3,6,9,12,15 ; sz = 65536 ; len = 1
  2. n = 3 ; sz = 16384,65536,262144,1048576,4194304 ; len = 1

CSV columns are:
  protocol,security,n,sz,len,run_id,
  offline_comm_avg_bytes,online_comm_avg_bytes,
  offline_comm_max_bytes,online_comm_max_bytes,
  offline_rounds_max,online_rounds_max,
  offline_cpu_avg_sec,online_cpu_avg_sec,
  offline_cpu_max_sec,online_cpu_max_sec,wall_clock_max_sec,status

Options:
  --build-dir DIR     Path containing benchmark_shuffle
  --output-dir DIR    Directory for CSV results (default: PROJECT_ROOT/results)
  --time-limit SEC    Timeout per benchmark process (default: 3600)
  --party-cases LIST  Override party sweep list, comma-separated
  --size-cases LIST   Override size sweep list, comma-separated
  --fixed-size SZ     Override fixed size for party sweep (default: 65536)
  --fixed-parties N   Override fixed party count for size sweep (default: 3)
  --len L             Override len for both sweeps (default: 1)
  --security MODEL    Security model for benchmark_shuffle: semi_honest or malicious (default: semi_honest)
  --repetitions N     Independent raw executions per protocol and base case (default: 1)
  --only-party-sweep  Run only the party-count sweep
  --only-size-sweep   Run only the size sweep
  --force             Overwrite existing CSV files
  --help              Show this message
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --build-dir)
            BUILD_DIR="${2:-}"
            shift 2
            ;;
        --output-dir)
            OUTPUT_DIR="${2:-}"
            shift 2
            ;;
        --time-limit)
            TIME_LIMIT="${2:-}"
            shift 2
            ;;
        --party-cases)
            IFS=',;' read -ra PARTY_CASES <<< "${2:-}"
            shift 2
            ;;
        --size-cases)
            IFS=',;' read -ra SIZE_CASES <<< "${2:-}"
            shift 2
            ;;
        --fixed-size)
            FIXED_SIZE="${2:-}"
            shift 2
            ;;
        --fixed-parties)
            FIXED_PARTIES="${2:-}"
            shift 2
            ;;
        --len)
            FIXED_LEN="${2:-}"
            shift 2
            ;;
        --security)
            SECURITY_MODEL="${2:-}"
            shift 2
            ;;
        --repetitions)
            REPETITIONS="${2:-}"
            shift 2
            ;;
        --only-party-sweep)
            RUN_PARTY_SWEEP=1
            RUN_SIZE_SWEEP=0
            shift
            ;;
        --only-size-sweep)
            RUN_PARTY_SWEEP=0
            RUN_SIZE_SWEEP=1
            shift
            ;;
        --force)
            FORCE=1
            shift
            ;;
        --help)
            usage
            exit 0
            ;;
        *)
            echo "Unknown option: $1" >&2
            usage >&2
            exit 1
            ;;
    esac
done

if [[ -z "$BUILD_DIR" ]]; then
    if [[ -x "${PROJECT_ROOT}/build/benchmark_shuffle" ]]; then
        BUILD_DIR="${PROJECT_ROOT}/build"
    elif [[ -x "/tmp/build-semi-keller/benchmark_shuffle" ]]; then
        BUILD_DIR="/tmp/build-semi-keller"
    else
        echo "ERROR: benchmark_shuffle not found. Pass --build-dir DIR." >&2
        exit 1
    fi
fi

if ! [[ "$REPETITIONS" =~ ^[1-9][0-9]*$ ]]; then
    echo "ERROR: --repetitions must be a positive integer" >&2
    exit 1
fi

BENCHMARK_BIN="${BUILD_DIR}/benchmark_shuffle"
if [[ ! -x "$BENCHMARK_BIN" ]]; then
    echo "ERROR: benchmark_shuffle not executable at $BENCHMARK_BIN" >&2
    exit 1
fi

mkdir -p "$OUTPUT_DIR"

CSV_HEADER="protocol,security,n,sz,len,run_id,offline_comm_avg_bytes,online_comm_avg_bytes,offline_comm_max_bytes,online_comm_max_bytes,offline_rounds_max,online_rounds_max,offline_cpu_avg_sec,online_cpu_avg_sec,offline_cpu_max_sec,online_cpu_max_sec,wall_clock_max_sec,status"

run_one() {
    local n="$1"
    local output_protocol="$2"
    local benchmark_protocol="$3"
    local sz="$4"
    local len="$5"
    local run_id="$6"
    local output exit_code
    local launcher=(mpiexec)
    if [[ "$SECURITY_MODEL" == malicious ]]; then
        launcher=(python3 "$SCRIPT_DIR/run_signed_mpi.py")
    fi

    set +e
    output=$(timeout -k 2 "$TIME_LIMIT" env OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1 \
        "${launcher[@]}" --timeout "$TIME_LIMIT" -n "$n" "$BENCHMARK_BIN" \
        --protocol "$benchmark_protocol" --security "$SECURITY_MODEL" --sz "$sz" --len "$len" \
        --run-id "$run_id" 2>/dev/null)
    exit_code=$?
    set -e

    if [[ $exit_code -eq 124 ]] || [[ $exit_code -eq 110 ]]; then
        echo "$output_protocol,$SECURITY_MODEL,$n,$sz,$len,$run_id,0,0,0,0,0,0,0,0,0,0,0,TIMEOUT"
        return 1
    fi

    if [[ -n "$output" ]]; then
        local line
        line="$(echo "$output" | tail -1)"
        if [[ -n "$line" && "$line" == *","* ]]; then
            echo "${output_protocol},${line#*,}"
            local status="${line##*,}"
            [[ "$status" == "OK" ]]
            return
        fi
    fi

    echo "$output_protocol,$SECURITY_MODEL,$n,$sz,$len,$run_id,0,0,0,0,0,0,0,0,0,0,0,UNEXPECTED_ERROR"
    return 1
}

run_case() {
    local n="$1"
    local sz="$2"
    local len="$3"
    local csv_file="${OUTPUT_DIR}/n${n}_sz${sz}_len${len}.csv"
    if [[ "$SECURITY_MODEL" != "semi_honest" && "$SECURITY_MODEL" != "semi-honest" ]]; then
        csv_file="${OUTPUT_DIR}/n${n}_sz${sz}_len${len}_${SECURITY_MODEL}.csv"
    fi
    local tmp_file="${csv_file}.tmp"

    if [[ $FORCE -eq 0 && -s "$csv_file" ]]; then
        echo "Skipping n=$n sz=$sz len=$len (already exists: $csv_file)"
        return
    fi

    echo "Benchmarking n=$n sz=$sz len=$len -> $csv_file"
    echo "$CSV_HEADER" > "$tmp_file"
    for run_id in $(seq 1 "$REPETITIONS"); do
        for idx in "${!OUTPUT_PROTOCOLS[@]}"; do
            run_one "$n" "${OUTPUT_PROTOCOLS[$idx]}" "${BENCHMARK_PROTOCOLS[$idx]}" "$sz" "$len" "$run_id" >> "$tmp_file" || true
        done
    done
    mv -f "$tmp_file" "$csv_file"
}

if [[ $RUN_PARTY_SWEEP -eq 1 ]]; then
    for n in "${PARTY_CASES[@]}"; do
        run_case "$n" "$FIXED_SIZE" "$FIXED_LEN"
    done
fi

if [[ $RUN_SIZE_SWEEP -eq 1 ]]; then
    for sz in "${SIZE_CASES[@]}"; do
        run_case "$FIXED_PARTIES" "$sz" "$FIXED_LEN"
    done
fi

echo "Done. Results in $OUTPUT_DIR"
