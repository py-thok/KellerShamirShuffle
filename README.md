# SLIDE: Shamir Secret Sharing Shuffle

This is the code for paper *SLIDE: Shuffle Shamir Secret Shares Uniformly with Linear Online Communication and Guaranteed Output Delivery*.

The code implements Shamir secret sharing schemes with several shuffle protocols: `my_shuffle_2_auto`, `keller_shuffle`, and `rpm_shuffle`.

The protocols are implemented with semi-honest security for benchmarking efficiency. Please note that this code has not undergone a formal security audit and is intended for research and experimental purposes only.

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

This builds the main executable `SLIDE`, the `opt_batch` tool, and `benchmark_shuffle`.

**Number of parties:** The number of MPI parties is controlled by `MPI_NUM_PARTIES` in `CMakeLists.txt` (default: 5). Configure at build time:

```bash
cmake -DMPI_NUM_PARTIES=5 ..
```

Note that since the code is based on Shamir secret sharing, `MPI_NUM_PARTIES` must be larger than or equal to 3.

---

## Running Benchmarks



Benchmarks compare shuffle protocols across different `sz` (number of rows) and `len` (row length) parameters. Benchmarking relies on an additional config file `opt_batch_table.csv` which lists the optimal `batch_size` for `my_shuffle_2_auto` across different sz-and-len pair. **You can either use the default csv file already contained in the repo, or delete it and re-generate it**. 

The variable `batch_size` corresponds to the tunable parameter `k` in the paper, which trades off between communication and computation cost.

### Step 1: Generate the optimal batch table [OPTIONAL]

```bash
rm opt_batch_table.csv
cd build
make run_opt_batch
```

This runs `opt_batch` with `MPI_NUM_PARTIES` processes (default: 5) and writes `opt_batch_table.csv` to the project root. The tool may take a while for large `sz` values.

### Step 2: Run benchmarks

**Option A — Using the Make targets:**

Two preset benchmark configurations are available:

| Target | Description |
|--------|-------------|
| `make run_benchmarks_sz` | Vary **sz** = 256, 1024, 4096, 16384, 65536, 262144 with **len** = 1 |
| `make run_benchmarks_len` | Vary **len** = 1, 2, 4, 8, …, 2048 with **sz** = 4096 |

```bash
make run_benchmarks_sz    # scaling by number of rows
make run_benchmarks_len   # scaling by row length
```

**Option B — Using the script directly:**

```bash
./scripts/run_benchmarks.sh --sz "4096,16384,65536" --len "1,16,256"
```

**Required arguments:**
- `--sz` — Comma-separated sizes (e.g. `"16,256,1024"`)
- `--len` — Comma-separated row lengths (e.g. `"1,16"`)

**Optional arguments:**
- `--n-parties N` — Number of MPI parties (default: 5)
- `--time-limit SEC` — Timeout per (sz, len) run (default: 600)
- `--build-dir DIR` — Build directory (default: `build`)
- `--opt-table PATH` — Path to `opt_batch_table.csv` (default: project root)
- `--force` — Re-run even if result files already exist

**Example:**

```bash
./scripts/run_benchmarks.sh --sz "4096,16384" --len "1,16,64" --time-limit 1200
```

Results are written to `build/results/` as `sz{SZ}_len{LEN}.csv`, one file per (sz, len) combination.

### Step 3: Interpret results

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
mpiexec -n 5 ./benchmark_shuffle --protocol my_shuffle_2_auto --sz 4096 --len 16 --opt-table ../opt_batch_table.csv
```

Protocols: `my_shuffle_2_auto`, `keller_shuffle`, `rpm_shuffle`.

**Note:** `rpm_shuffle` requires `sz` to be a perfect square whose square root is a power of 2 (e.g., 4, 16, 64).

---

## Running tests

```bash
cd build
make check
```

Requires GTest. Runs unit tests for MPC primitives and shuffle protocols.

## 26/2/25 Benchmark Result

The benchmark result can be found in `./results`.
