# ShamirShuffle

This is the code for paper *Free Linear Online Phase for Secure Multiparty Shuffle*.

## Repository history

This repository was split from the `semi-honest-keller` branch of
[`GJCPP/MaliciousShamirShuffle`](https://github.com/GJCPP/MaliciousShamirShuffle)
at commit `10402c1ffe63f73386ef8c81988682650dc8f7bc`.

The code implements Shamir secret sharing schemes with shuffle protocols built around Keller-style permutation backends.

The default benchmark path is semi-honest. The repository also contains an experimental malicious-security path for the Keller-based shuffle protocol. Please note that this code has not undergone a formal security audit and is intended for research and experimental purposes only.

## Prerequisites

- **CMake** (3.12+)
- **C++20** compiler (e.g., GCC 10+, Clang 10+)
- **MPI** (OpenMPI recommended)
- **Boost** (mpi, serialization)
- **OpenSSL** 1.1.1 or later with Ed25519 support (libcrypto and the `openssl` CLI)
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

The main benchmark targets are:

| Target | Description |
|--------|-------------|
| `make benchmark-semi` | Run both semi-honest sweeps and write `results/summary_semi_honest.md` |
| `make benchmark-mali` | Run both malicious sweeps and write `results/malicious/summary_malicious.md` |
| `make benchmark` | Run semi-honest and malicious benchmarks sequentially |
| `make benchmark-network-sweeps` | Measure raw costs and expand all MiB/s-based RTT and bandwidth settings |

```bash
make benchmark-semi
make benchmark-mali
make benchmark
make benchmark-network-sweeps
```

Semi-honest sweeps:

- Fix **n** = 3 and scale **sz** = 2^14, 2^16, 2^18, 2^20, 2^22.
- Fix **sz** = 2^16 and scale **n** = 3, 6, 9, 12, 15.

Malicious sweeps:

- Fix **n** = 3 and scale **sz** = 2^10, 2^12, 2^14, 2^16, 2^18.
- Fix **sz** = 2^12 and scale **n** = 3, 6, 9, 12, 15.

**Option B — Using the script directly:**

```bash
./scripts/run_target_benchmarks.sh --build-dir build
```

This compares:

- `keller_shuffle`: Keller permutation protocol as the baseline. Keller has no tunable benchmark parameter, so the summaries report a single baseline row.
- `keller_based_our_shuffle`: Keller permutation + our linear shuffle transformation, with semi-honest or malicious behavior selected by `--security`.

**Optional arguments:**
- `--time-limit SEC` — Timeout per (sz, len) run (default: 3600)
- `--build-dir DIR` — Build directory (default: `build`)
- `--party-cases LIST` — Override the `n` sweep
- `--size-cases LIST` — Override the `sz` sweep
- `--security MODEL` — Run `semi_honest` or `malicious` benchmark paths (default: `semi_honest`)
- `--repetitions N` — Independent raw executions per protocol and base case (default: `1`)
- `--force` — Re-run even if result files already exist

**Example:**

```bash
./scripts/run_target_benchmarks.sh --build-dir build --only-size-sweep --size-cases "4096,16384" --time-limit 1200
```

Results from `run_target_benchmarks.sh` are written under `results/`, typically named `n{N}_sz{SZ}_len{LEN}.csv`.
Malicious runs from `run_malicious_benchmarks.sh` are written under `results/malicious/`.
Generated benchmark CSV and summary files are local artifacts. The `results/` directory is ignored by Git and is not tracked in the repository.

### Raw measurements and modeled network sweeps

The benchmark binary records computation time, communication volume, and
sequential communication rounds without hard-coding a network setting. Raw CSV
files contain:

- protocol, security model, party count, shape, and repetition ID;
- average and maximum bytes sent across parties;
- maximum sequential communication rounds;
- average and maximum process CPU time across parties; and
- maximum unshaped local wall-clock time.

Run the complete raw benchmark and derive every configured network setting with:

```bash
bash scripts/run_all_network_benchmarks.sh --build-dir build --repetitions 3
```

Use `--print-plan` to inspect every base case and network setting without running
the benchmark. Network settings are versioned in `config/network_sweeps.csv`.
Bandwidth uses MiB/s throughout, where `1 MiB = 1024^2 bytes`.

For each offline or online phase, the projected latency is

```text
maximum CPU time
+ maximum bytes sent / (bandwidth_MiBps * 1024^2)
+ maximum sequential rounds * RTT_ms / 1000
```

Projected outputs are written as long-form CSV files under
`results/projected/{semi_honest,malicious}/`:

- `rtt_sweep.csv`
- `bandwidth_sweep.csv`
- `canonical_80MiBps_60ms.csv`

These are analytical projections from raw local measurements, not separate
Linux `tc` executions. The common `(80 MiB/s, 0.5 ms)` anchor intentionally
appears in both sweep files.

Communication tables use average bytes per party. Projected latency uses the
maximum bytes, rounds, and CPU time across parties to approximate the critical
path.

---

## Running a single benchmark manually

```bash
cd build
mpiexec -n 5 ./benchmark_shuffle --protocol keller_shuffle --sz 4096 --len 1

mpiexec -n 5 ./benchmark_shuffle --protocol keller_based_our_shuffle --sz 4096 --len 1

python3 ../scripts/run_signed_mpi.py -n 5 ./benchmark_shuffle --protocol keller_based_our_shuffle --security malicious --sz 4096 --len 1
```

Protocols commonly used for benchmarking: `keller_shuffle`, `keller_based_our_shuffle`.
Both modes of `keller_based_our_shuffle` use the first `k = floor(n/2) + 1`
ranks as permutation contributors. All `n` ranks hold Shamir shares. In the
malicious mode, rank `k-1` broadcasts its masked pair to all ranks. Each of
the `k-1` chain receivers privately opens its challenge and broadcasts two
field elements computed from its saved incoming pair (Algorithm 3). For
multi-column rows, the verification polynomials use row-major order. The
parties open one blinded aggregate residual before adding the verified public
output to their mask shares. The offline round counter models independent
permutations and digest computations as parallel rounds. The Shamir backend
executes these calls in party order.

### Malicious randomness and broadcast

Each process uses OpenSSL's private DRBG for permutation sampling, masks and
Shamir coefficients. Field sampling uses rejection to avoid modular bias. Each
dealer shares each secret at the origin of an independent symmetric bivariate
polynomial. Public challenges are jointly shared before being opened. The two
degree-reduction masks have the same constant and independent coefficients.
[OpenSSL private randomness](https://docs.openssl.org/3.0/man3/RAND_bytes/)

Public openings, the final masked vector and the verifier digests use the same
broadcast channel. The ranks sign a SHA-256 digest of the ordered, length-framed
transcript with Ed25519. A signature is bound to the job, communicator instance
and invocation. Before using a value, all ranks run `t+1` signed abort rounds,
where `t = floor((n-1)/2)` is the backend's corruption bound. A valid abort
certificate received in round `r` contains `r` distinct endorsements.
Certification traffic is independent of the length of the masked vector.
The backend requires reliable, source-bound, private MPI links and synchronous
delivery between honest ranks. The default timing bound is 120 seconds. Missing
payloads or signatures enter abort agreement. Missing alarm messages count as
empty certificates. An unrecoverable MPI error requests job termination.
[Dolev and Strong, authenticated Byzantine agreement](https://doi.org/10.1137/0212045)

The local launcher above creates temporary Ed25519 credentials and a fresh
session ID. It is intended for a single trusted host. For independently
administered ranks, provision the same read-only PEM public-key roster in rank
order via `KSS_BROADCAST_ROSTER` and deliver each rank only its own PEM private
key via `KSS_SIGNING_KEY` (the path may contain `{rank}`). With both variables
set, the launcher uses the supplied keys. For direct `mpiexec` launches also
set `KSS_SESSION_ID` to the same fresh 32-byte lowercase hex value on every
rank, e.g. `openssl rand -hex 32` once on the launcher. Each malicious
communicator is constructed collectively in the same order on all ranks.

The security model here is the repository's honest-majority Shamir backend.
Permutation privacy requires at least one honest contributor in the fixed
subset. The paper's general theorem assumes ideal malicious MPC.

---

## Running tests

```bash
cd build
make check
```

Requires GTest. Runs unit tests for MPC primitives and shuffle protocols.
