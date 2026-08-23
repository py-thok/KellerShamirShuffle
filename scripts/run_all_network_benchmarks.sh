#!/usr/bin/env bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

BUILD_DIR="${PROJECT_ROOT}/build"
RESULT_ROOT="${PROJECT_ROOT}/results"
SETTINGS_FILE="${PROJECT_ROOT}/config/network_sweeps.csv"
REPETITIONS=3
SEMI_TIME_LIMIT=3600
MALICIOUS_TIME_LIMIT=7200
FORCE=0
PRINT_PLAN=0

SEMI_PARTIES="3,6,9,12,15"
SEMI_SIZES="16384,65536,262144,1048576,4194304"
SEMI_FIXED_SIZE=65536
MALICIOUS_PARTIES="3,6,9,12,15"
MALICIOUS_SIZES="1024,4096,16384,65536,262144"
MALICIOUS_FIXED_SIZE=4096
FIXED_PARTIES=3
FIXED_LEN=1

usage() {
    cat <<EOF
Usage: $0 [options]

Run every semi-honest and malicious base case once per repetition, then expand
each raw row into the MiB/s-based network settings in config/network_sweeps.csv.

Options:
  --build-dir DIR              Path containing benchmark_shuffle
  --result-root DIR            Root for raw, projected, and summary outputs
  --settings FILE              Network sweep CSV
  --repetitions N              Raw executions per protocol/base case (default: 3)
  --semi-time-limit SEC        Timeout per semi-honest execution (default: 3600)
  --malicious-time-limit SEC   Timeout per malicious execution (default: 7200)
  --force                      Replace existing raw case CSV files
  --print-plan                 Print all cases and network settings, then exit
  --help                       Show this message
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --build-dir) BUILD_DIR="${2:-}"; shift 2 ;;
        --result-root) RESULT_ROOT="${2:-}"; shift 2 ;;
        --settings) SETTINGS_FILE="${2:-}"; shift 2 ;;
        --repetitions) REPETITIONS="${2:-}"; shift 2 ;;
        --semi-time-limit) SEMI_TIME_LIMIT="${2:-}"; shift 2 ;;
        --malicious-time-limit) MALICIOUS_TIME_LIMIT="${2:-}"; shift 2 ;;
        --force) FORCE=1; shift ;;
        --print-plan) PRINT_PLAN=1; shift ;;
        --help) usage; exit 0 ;;
        *) echo "Unknown option: $1" >&2; usage >&2; exit 1 ;;
    esac
done

if ! [[ "$REPETITIONS" =~ ^[1-9][0-9]*$ ]]; then
    echo "ERROR: --repetitions must be a positive integer" >&2
    exit 1
fi

print_plan() {
    cat <<EOF
Protocols: keller_shuffle, keller_based_our_shuffle
Length: len=${FIXED_LEN}
Repetitions: ${REPETITIONS}

Semi-honest base cases:
  party sweep: n={${SEMI_PARTIES}}, sz=${SEMI_FIXED_SIZE}
  size sweep:  n=${FIXED_PARTIES}, sz={${SEMI_SIZES}}

Malicious base cases:
  party sweep: n={${MALICIOUS_PARTIES}}, sz=${MALICIOUS_FIXED_SIZE}
  size sweep:  n=${FIXED_PARTIES}, sz={${MALICIOUS_SIZES}}

Unique base cases: 9 semi-honest + 9 malicious
Raw protocol executions: $((36 * REPETITIONS))
Projected rows: $((396 * REPETITIONS)) total
  RTT sweep: $((216 * REPETITIONS))
  bandwidth sweep: $((180 * REPETITIONS))
  canonical 80 MiB/s, 60 ms subset: $((36 * REPETITIONS))

Network settings (MiB/s is 1024-based):
EOF
    column -s, -t < "$SETTINGS_FILE" 2>/dev/null || cat "$SETTINGS_FILE"
}

if [[ $PRINT_PLAN -eq 1 ]]; then
    print_plan
    exit 0
fi

if [[ ! -x "${BUILD_DIR}/benchmark_shuffle" ]]; then
    echo "ERROR: benchmark_shuffle not executable at ${BUILD_DIR}/benchmark_shuffle" >&2
    exit 1
fi

mkdir -p "$RESULT_ROOT"
print_plan > "${RESULT_ROOT}/run_plan.txt"
cp "$SETTINGS_FILE" "${RESULT_ROOT}/network_sweeps.csv"
GIT_COMMIT="$(git -C "$PROJECT_ROOT" rev-parse HEAD)"
GIT_STATUS="$(git -C "$PROJECT_ROOT" status --short | tr '\n' ';')"
{
    echo "started_at=$(date --iso-8601=seconds)"
    echo "git_commit=${GIT_COMMIT}"
    echo "git_status=${GIT_STATUS}"
    echo "host=$(hostname)"
    echo "kernel=$(uname -srmo)"
    echo "build_dir=${BUILD_DIR}"
    echo "repetitions=${REPETITIONS}"
    echo "semi_time_limit=${SEMI_TIME_LIMIT}"
    echo "malicious_time_limit=${MALICIOUS_TIME_LIMIT}"
} > "${RESULT_ROOT}/run_metadata.txt"

SEMI_RAW="${RESULT_ROOT}/raw/semi_honest"
MALICIOUS_RAW="${RESULT_ROOT}/raw/malicious"
SEMI_PROJECTED="${RESULT_ROOT}/projected/semi_honest"
MALICIOUS_PROJECTED="${RESULT_ROOT}/projected/malicious"
FORCE_ARGS=()
if [[ $FORCE -eq 1 ]]; then FORCE_ARGS+=(--force); fi

bash "${SCRIPT_DIR}/run_target_benchmarks.sh" \
    --build-dir "$BUILD_DIR" \
    --output-dir "$SEMI_RAW" \
    --party-cases "$SEMI_PARTIES" \
    --size-cases "$SEMI_SIZES" \
    --fixed-size "$SEMI_FIXED_SIZE" \
    --fixed-parties "$FIXED_PARTIES" \
    --len "$FIXED_LEN" \
    --security semi_honest \
    --repetitions "$REPETITIONS" \
    --time-limit "$SEMI_TIME_LIMIT" \
    "${FORCE_ARGS[@]}"

bash "${SCRIPT_DIR}/run_malicious_benchmarks.sh" \
    --build-dir "$BUILD_DIR" \
    --output-dir "$MALICIOUS_RAW" \
    --party-cases "$MALICIOUS_PARTIES" \
    --size-cases "$MALICIOUS_SIZES" \
    --fixed-size "$MALICIOUS_FIXED_SIZE" \
    --fixed-parties "$FIXED_PARTIES" \
    --len "$FIXED_LEN" \
    --repetitions "$REPETITIONS" \
    --time-limit "$MALICIOUS_TIME_LIMIT" \
    "${FORCE_ARGS[@]}"

python3 "${SCRIPT_DIR}/expand_network_sweeps.py" \
    --input-dir "$SEMI_RAW" --settings "$SETTINGS_FILE" --output-dir "$SEMI_PROJECTED"
python3 "${SCRIPT_DIR}/expand_network_sweeps.py" \
    --input-dir "$MALICIOUS_RAW" --settings "$SETTINGS_FILE" --output-dir "$MALICIOUS_PROJECTED"

python3 "${SCRIPT_DIR}/summarize_benchmarks.py" \
    --input-dir "$SEMI_RAW" \
    --output "${RESULT_ROOT}/summary_semi_honest.md" \
    --title "Semi-honest benchmark summary" \
    --size-cases "$SEMI_SIZES" --size-fixed-parties "$FIXED_PARTIES" \
    --party-cases "$SEMI_PARTIES" --party-fixed-size "$SEMI_FIXED_SIZE" --len "$FIXED_LEN"
python3 "${SCRIPT_DIR}/summarize_benchmarks.py" \
    --input-dir "$MALICIOUS_RAW" \
    --output "${RESULT_ROOT}/summary_malicious.md" \
    --title "Malicious benchmark summary" \
    --size-cases "$MALICIOUS_SIZES" --size-fixed-parties "$FIXED_PARTIES" \
    --party-cases "$MALICIOUS_PARTIES" --party-fixed-size "$MALICIOUS_FIXED_SIZE" --len "$FIXED_LEN"

echo "All raw and projected benchmark data are under ${RESULT_ROOT}"
