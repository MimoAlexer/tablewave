# Reproducing Tablewave

These commands use a POSIX shell in the extracted `tablewave` folder. Each Rust command can also be run separately in a terminal. Python and Node.js are optional for packaging, measurement batches and their checks. No network services or third-party crates are needed.

## 1. Build and test

```sh
rustc -Vv
cargo -V
export CARGO_ENCODED_RUSTFLAGS="--remap-path-prefix=$PWD=."
cargo test --locked --offline
cargo test --release --locked --offline
cargo build --release --locked --offline
cargo build --release --locked --offline --examples
sha256sum target/release/tablewave
./target/release/tablewave --version
```

The release test command includes integration tests that execute the actual CLI and two Rust documentation examples. The remap flag removes the absolute project path from the measured Linux build. Other host toolchains can produce different checksums. To display refinement errors and integral checks, append `-- --nocapture --test-threads=1` to the release test command. For additional development checks with rustfmt and Clippy available, run

```sh
cargo fmt --check
cargo clippy --locked --offline --all-targets -- -D warnings
RUSTDOCFLAGS=-Dwarnings cargo doc --locked --offline --no-deps
```

The reference and fast implementations use the same grid, boundary conditions, CFL factor, output times and floating-point operation order. The tests exercise exact vacuum, irregular grids, inputs with signed zeros, uneven row bands, rejected candidates after odd and even numbers of accepted steps, and alternating engines. The result checks require exact bit equality within one build and machine. Cross-platform math library and compiler differences can affect the last digits, especially for the initial Gaussian. Compare physical quantities and tolerances across systems.

## 2. Check the portable demo

```sh
./target/release/tablewave demo ripple --out sample-reference
./target/release/tablewave demo ripple --workers 4 --out sample-parallel
diff -qr sample-reference sample-parallel
./target/release/tablewave demo dam --size 160 --frames 81 --duration 0.8 --out sample-wet
./target/release/tablewave demo dry --size 160 --frames 81 --duration 0.8 --out sample-dry
```

Identical folders give no `diff` output. Set `--size` from 2 to 2048, `--frames` from 2 to 10001 and `--duration` from 0.000001 to 100 s. Endpoints are included. Plan for approximately `3 × N² × frames` bytes of image data plus the two CSVs. The CLI prints a warning for images above one billion bytes. Use the trajectory study for large meshes when images are unnecessary.

To reproduce the offline HTML file from the CLI with Python 3.9+ and validate its payload and control logic with Node.js 18+, run

```sh
python3 tools/lab.py --output rebuilt.html
python3 tools/lab.py --workers 4 --output rebuilt-fast.html
cmp rebuilt.html rebuilt-fast.html
node tools/check-lab.mjs rebuilt.html
```

The generator runs three 160² simulations with 81 frames each. It converts P6 to PNG losslessly, embeds the centre profiles and exact overlays, and includes three static views for readers with JavaScript disabled. It uses a temporary output folder. The Node check decompresses every image, compares the centre row against the colour scale and numerical profile, and exercises controls with simulated DOM elements. This check cannot assess layout, browser rendering or assistive-technology behaviour.

## 3. Recreate numerical evidence

All examples write CSV to standard output. Choose unused output filenames for shell redirection. The small commands below establish a quick baseline.

```sh
./target/release/examples/convergence 1024 > convergence-small.csv
./target/release/examples/trajectory 128 4 > trajectory-128.csv
./target/release/examples/dry_edge 128 > dry-edge-small.csv
./target/release/examples/standing 64 > standing-64.csv
```

The following studies can take several minutes or longer. The largest square in these recorded trajectories contains 262,144 cells. A solver stores two arrays of three doubles per cell, about 12 MiB for a 512² grid. The trajectory study holds two solvers. Worker scratch space, output and run-time allocations are additional.

```sh
mkdir repeated-studies
./target/release/examples/convergence 16384 > repeated-studies/convergence.csv
./target/release/examples/dry_edge 2048 > repeated-studies/dry_edge.csv
for n in 128 256 512; do
  ./target/release/examples/trajectory "$n" 4 > "repeated-studies/trajectory-$n.csv"
done
for n in 16 32 64 128 256 512; do
  ./target/release/examples/standing "$n" > "repeated-studies/standing-$n.csv"
done
```

| Program | What it checks |
| --- | --- |
| `convergence` | Wet gate at 0.20 s on four rows spanning 0.125 m and dry gate at 0.18 s on two rows spanning 0.25 m. It doubles the column count from 128. Both L¹ errors must decrease. Each run advances directly to its target without intermediate frames. |
| `trajectory` | Reference and fast solvers retain their own states for 41 outputs through 0.80 s. Every field and the clock are compared at each output. Drift, available energy and any valid gate errors are reported. |
| `dry_edge` | Runs every size from 2 through the chosen maximum on a single row with dy = dx, preserving the square-grid CFL rule. The initial state is invariant in y. Tests compare this reduction with full odd and even trays. Peak drift, speed and minimum positive depth use the first 21 standard frames through 0.40 s. Wall and contour columns are for 0.20 s. |
| `standing` | A tiny two-dimensional wave evolves on the full square for four periods. The nonlinear reference solution is projected onto its initial spatial mode and compared at eighth-period intervals with an independently linearized update using the same step lengths. |

The [method notes](method.md) derive the equations and state when the exact profiles apply. The thin-grid and square-grid gate errors can differ even at the same column count. The y contribution to the CFL rule and the output cadence differ.

## 4. Time matched work

For one comparison, use the release binary directly.

```sh
./target/release/tablewave bench ripple --size 1024 --steps 20 --runs 15 \
  --compare 1,2,4,8 > ripple-timing.csv
```

Run with neither worker option for the direct reference. `--workers W` runs the fast engine alone and checks repeatability against its first trial. `--compare 1,2,4,8` starts with the reference and checks every engine against its full state. The first reference trial supplies that state. All subsequent trials check every bit of h, hu, hv, time, last step, last Courant number and step count. The short CSV fingerprint summarizes the fields across trials. It is insufficient by itself to establish equality.

Each engine receives one untimed warm-up of up to ten steps per CLI call. Each trial initializes fresh buffers and advances the requested number of adaptive steps. The timer starts immediately before advancement and stops once all workers have returned. It includes the CFL calculations, candidate validation, scratch allocation, worker creation, synchronization and teardown. It excludes initialization, rendering, I/O, field comparison, diagnostic sums and fingerprinting. The benchmark does no frame output. A demo reuses the same worker team across frames and also pays for rendering and file I/O.

The metric is `10³ × N² × steps / elapsed_ns` in millions of cell updates per second. Grids with equal step counts can span different physical times. A throughput ratio measures fixed work. It does not measure time to reach a given physical time or accuracy.

### Recorded benchmark matrix

The optional standard-library Python runner collects all samples in a new directory. A workload token gives grid side followed by step count. Each batch shuffles workload order with a seeded generator. The Rust program rotates the five engines once per round. Five rounds put each engine in each order position once per batch.

```sh
python3 tools/benchmark.py run measured --batches 1 --runs 5 \
  --workers 1,2,4,8 --scenes ripple,dam,dry --seed 20261219 \
  --workloads 16x120,128x60,512x30,1024x20,128x2
python3 tools/benchmark.py summarize measured > rechecked.csv
cmp measured/summary.csv rechecked.csv
python3 tools/benchmark.py summarize evidence/benchmarks > archived-summary.csv
cmp evidence/benchmarks/summary.csv archived-summary.csv
python3 -B tools/check-benchmark.py
```

- `metadata.json` identifies the program, executable SHA-256, Rust and Cargo on the path, processor, available logical CPUs, schedule and seed. Build the measured binary with that toolchain first. Path metadata alone cannot establish which compiler built an arbitrary binary.
- `raw.csv` retains all elapsed times in nanoseconds, batch and trial numbers, and the one-minute system load at job launch where available. No samples are discarded. Jobs on the shared test host could encounter different scheduling conditions.
- `summary.csv` contains median rates, inclusive 25th and 75th percentiles, median milliseconds, and ratios of median throughputs to the CPU reference and fast serial engine. Win counts compare elapsed times within each matching batch and round, with ties excluded. A ratio above one means faster. Differences near one can be dominated by host variation.
- `summarize` rejects missing or repeated trials, malformed samples, inconsistent fingerprints, nonfinite diagnostics, excessive drift, negative depth or throughput that disagrees with the timer. The benchmark checker runs a tiny real batch and verifies that damaged inputs are rejected.

Output directories and filenames for the optional scripts must be new. The raw timing values will vary on another run. The stored measurements can be re-summarized without rerunning the simulations.

The one-CPU comparison used Linux affinity. Select a logical CPU permitted by the current session. The shared host could still schedule other tasks on that CPU.

```sh
first_cpu=$(python3 -c 'import os; print(min(os.sched_getaffinity(0)))')
taskset --cpu-list "$first_cpu" python3 -B tools/benchmark.py run constrained --batches 3 --runs 5 \
  --workers 1,2,4,8 --scenes ripple,dam,dry --seed 20261219 --workloads 128x60,512x30,1024x20
python3 -B tools/benchmark.py summarize constrained > constrained-check.csv
cmp constrained/summary.csv constrained-check.csv
```

Run `python3 -B tools/check-evidence.py` from the source folder to audit the archived CSVs without repeating the long simulations. It checks the recorded grids, consistency of derived errors, times and conservation diagnostics, and recomputes both timing summaries from the raw trials. The audit expects the recorded host metadata. Replaying field-by-field comparisons requires the Rust programs above.
