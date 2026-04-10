# Benchmark

本项目的 benchmark 入口是 `benchmark_shuffle`，批量运行脚本是 `scripts/run_target_benchmarks.sh`。

## Build

```bash
cmake -S . -B build
cmake --build build --target benchmark_shuffle
```

## Run

批量运行目标 benchmark：

```bash
bash scripts/run_target_benchmarks.sh --build-dir build
```

当前 target benchmark 会比较两个协议：

- `keller_shuffle`：Keller permutation protocol 串行执行，作为 baseline
- `keller_based_our_shuffle`：Keller permutation + `mine.pdf` 中的 semi-honest linear 方案

也可以手动运行单个 case：

```bash
OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1 \
mpiexec -n 5 build/benchmark_shuffle --protocol keller_shuffle --sz 4096 --len 1

OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1 \
mpiexec -n 5 build/benchmark_shuffle --protocol keller_based_our_shuffle --sz 4096 --len 1
```

## Results

已有 benchmark 结果保存在仓库根目录的 `results/` 下。

常见文件名格式为：

```text
results/n{N}_sz{SZ}_len{LEN}.csv
```

每个 CSV 包含以下字段：

```text
protocol,sz,len,offline_comm,online_comm,offline_round,online_round,
offline_time_sec,online_time_sec,total_time_sec,wall_clock_sec,status
```

## Security Note

当前实现仍然只是 `semi-honest` 原型。

- benchmark 结果仅用于协议性能评估
- 代码目前不应被视为 malicious-secure 实现
