# ShamirShuffle

This is the code for paper *Free Linear Online Phase for Secure Multiparty Shuffle*.

The code implements Shamir secret sharing schemes with shuffle protocols built around Keller-style permutation backends.

The protocols are implemented with semi-honest security for benchmarking efficiency. Please note that this code has not undergone a formal security audit and is intended for research and experimental purposes only.

**Our benchmark results can be found under** `results/` **directory.**


## Current results

The following tables are generated from the CSV files currently under `results/`.

**Varying by number of parties** (`sz = 4096`, `len = 1`)

| n | Keller offline (s) | Keller online (s) | Keller total (s) | Our offline (s) | Our online (s) | Our total (s) |
|---|---:|---:|---:|---:|---:|---:|
| 3  | 1.665 | 3.165 | 4.830 | 5.219 | 0.086 | 5.306 |
| 6  | 7.372 | 6.486 | 13.858 | 14.260 | 0.154 | 14.414 |
| 9  | 24.967 | 10.078 | 35.045 | 37.069 | 0.226 | 37.295 |
| 12 | 50.142 | 13.692 | 63.834 | 64.794 | 0.296 | 65.090 |
| 15 | 106.321 | 17.209 | 123.529 | 124.384 | 0.369 | 124.753 |

**Varying by number of items** (`n = 3`, `len = 1`)

| sz | Keller offline (s) | Keller online (s) | Keller total (s) | Our offline (s) | Our online (s) | Our total (s) |
|---:|---:|---:|---:|---:|---:|---:|
| 1024   | 0.750 | 2.371 | 3.121 | 3.137 | 0.082 | 3.219 |
| 4096   | 1.665 | 3.165 | 4.830 | 5.219 | 0.086 | 5.306 |
| 16384  | 6.375 | 4.946 | 11.321 | 11.154 | 0.106 | 11.260 |
| 65536  | 26.040 | 11.479 | 37.519 | 39.078 | 0.192 | 39.270 |
| 262144 | 119.780 | 39.812 | 159.592 | 159.523 | 0.507 | 160.030 |


---

## Prerequisites

- **CMake** (3.0+)
- **C++20** compiler (e.g., GCC 10+, Clang 10+)
- **MPI** (OpenMPI recommended)
- **Boost** (mpi, serialization)
- **GTest** (optional, for unit tests)

---

## Building the Project

```bash
mkdir build
cd build
cmake ..
make
```

This builds the main executable `ShamirShuffle` and `benchmark_shuffle`.

**Number of parties:** The number of MPI parties is controlled by `MPI_NUM_PARTIES` in `CMakeLists.txt` (default: 5). Configure at build time:

```bash
cmake -DMPI_NUM_PARTIES=5 ..
```

Note that since the code is based on Shamir secret sharing, `MPI_NUM_PARTIES` must be larger than or equal to 3.

---

## Benchmarks


### Run benchmarks

**Option A — Using the Make targets:**

Two preset target-benchmark configurations are available:

| Target | Description |
|--------|-------------|
| `make run_benchmarks_n` | Vary **n** = 3, 6, 9, 12, 15 with **sz** = 4096 and **len** = 1 |
| `make run_benchmarks_sz` | Vary **sz** = 1024, 4096, 16384, 65536, 262144 with **n** = 3 and **len** = 1 |

```bash
make run_benchmarks_n     # scaling by number of parties
make run_benchmarks_sz    # scaling by number of rows
```

**Option B — Using the script directly:**

```bash
./scripts/run_target_benchmarks.sh --build-dir build
```

This compares:

- `keller_shuffle`: Keller permutation protocol serially executed as the baseline
- `keller_based_our_shuffle`: Keller permutation + the semi-honest transformation in our paper.

**Optional arguments:**
- `--time-limit SEC` — Timeout per (sz, len) run (default: 3600)
- `--build-dir DIR` — Build directory (default: `build`)
- `--party-cases LIST` — Override the `n` sweep
- `--size-cases LIST` — Override the `sz` sweep
- `--security MODEL` — Run `semi_honest` or `malicious` benchmark paths (default: `semi_honest`)
- `--force` — Re-run even if result files already exist

**Example:**

```bash
./scripts/run_target_benchmarks.sh --build-dir build --only-size-sweep --size-cases "4096,16384" --time-limit 1200
```

Results from `run_target_benchmarks.sh` are written under `results/`, typically named `n{N}_sz{SZ}_len{LEN}.csv`.
Malicious runs use a security suffix such as `n{N}_sz{SZ}_len{LEN}_malicious.csv`.

### Interpret results

Each CSV contains columns:
- `protocol`, `sz`, `len`
- `offline_comm`, `online_comm` (bytes)
- `offline_round`, `online_round`
- `offline_time_sec`, `online_time_sec`, `total_time_sec`, `wall_clock_sec`
- `status` (OK, TIMEOUT, SKIP, etc.)

---

## Running a single benchmark manually

```bash
cd build
mpiexec -n 5 ./benchmark_shuffle --protocol keller_shuffle --sz 4096 --len 1

mpiexec -n 5 ./benchmark_shuffle --protocol keller_based_our_shuffle --sz 4096 --len 1

mpiexec -n 5 ./benchmark_shuffle --protocol keller_based_our_shuffle --security malicious --sz 4096 --len 1
```

Protocols commonly used for benchmarking: `keller_shuffle`, `keller_based_our_shuffle`.
The malicious `keller_based_our_shuffle` entry runs the separate malicious shuffle path with pair-chain verification.

---

## Running tests

```bash
cd build
make check
```

Requires GTest. Runs unit tests for MPC primitives and shuffle protocols.

## Security Note

The default benchmark path is `semi_honest`. The `keller_based_our_shuffle` protocol also has an experimental `malicious` path with online-chain verification.

- Benchmark results are intended for protocol performance evaluation.
- The repository has not undergone a formal malicious-security audit.
