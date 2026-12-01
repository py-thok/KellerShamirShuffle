#!/bin/bash
# 2^61 field variant: N=2^20, n=3/10, semi-honest + malicious, Keller + AC26.
set -u
export PATH=/home/zhuyujie/.conda/envs/kssh/bin:$PATH
export LD_LIBRARY_PATH=/home/zhuyujie/.conda/envs/kssh/lib:${LD_LIBRARY_PATH:-}
cd /home/zhuyujie/Covert-3PC/KellerShamirShuffle-m61 || exit 1

BIN=./build_m61/benchmark_shuffle_m61
SZ=1048576
OUT=results_m61
mkdir -p "$OUT"
CSV="$OUT/runs_csv"
HEADER="protocol,security,n,sz,len,run_id,offline_comm_avg_bytes,online_comm_avg_bytes,offline_comm_max_bytes,online_comm_max_bytes,offline_rounds_max,online_rounds_max,offline_cpu_avg_sec,online_cpu_avg_sec,offline_cpu_max_sec,online_cpu_max_sec,wall_clock_max_sec,status"
[ -f "$CSV" ] || echo "$HEADER" > "$CSV"

run_one() {
  local proto=$1 sec=$2 n=$3 tmo=$4
  grep -q "^$proto,$sec,$n,$SZ,1,1," "$CSV" 2>/dev/null && { echo "[skip] done $proto $sec n=$n"; return; }
  echo "[start $(date '+%F %T')] $proto $sec n=$n"
  timeout "$tmo" mpiexec --oversubscribe -n "$n" "$BIN" \
    --protocol "$proto" --security "$sec" --sz "$SZ" --len 1 --run-id 1 \
    >> "$CSV" 2>> "$OUT/stderr.log"
  local rc=$?
  echo "[done $(date '+%F %T')] $proto $sec n=$n rc=$rc"
  [ $rc -ne 0 ] && echo "ERROR,$sec,$n,$SZ,1,1,,,,,,,,,,,rc=$rc" >> "$CSV"
}

# Light cells first.
run_one keller_based_our_shuffle semi_honest 3 7200
run_one keller_based_our_shuffle malicious   3 14400
run_one keller_based_our_shuffle semi_honest 10 14400
# Heaviest last (may take many hours).
run_one keller_based_our_shuffle malicious   10 43200
echo "[finished $(date '+%F %T')]"
