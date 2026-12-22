# Tablewave

Release 1.1.0 · A self-contained Rust lab for waves in a one-metre square tabletop tray.

Start a ripple, lift a gate between two water levels or let water spread over a dry half-tray. Compare the numerical depth profile with exact cell averages and see how much disturbance energy survives on different grids. The synthetic examples use a flat bed and four reflecting walls. They have no terrain, structures, real-world locations, calibration or external data.

## First run

Use Rust 1.85 or later and Cargo. The solver, demos, tests and benchmark have no third-party dependencies. All commands below start in the folder containing `Cargo.toml`.

```sh
cargo test --release --locked --offline
cargo build --release --locked --offline
./target/release/tablewave demo ripple --out frames-ripple
./target/release/tablewave demo dam --out frames-dam
./target/release/tablewave demo dry --out frames-dry
./target/release/tablewave bench ripple --size 128 --steps 60 --runs 5 --compare 1,2,4,8
```

Each demo requires a **new directory**. Interrupted runs can leave partial output. Use a fresh name for a repeat. On Windows use `target\release\tablewave.exe`. Run `tablewave --help` for options.

| Scene | Initial water depth, all at rest | Fixed image scale |
| --- | --- | --- |
| `ripple` | 40 mm plus a 12 mm Gaussian bump at the centre, σ = 55 mm | 37–43 mm to reveal the moving ring |
| `dam` | 80 mm on the left and 20 mm on the right | 0–80 mm |
| `dry` | 80 mm on the left and an empty right half | 0–80 mm |

The gate is an initial jump at x = 0.5 m. On odd grids the middle column holds the average of both sides. The Gaussian uses cell-centre samples.

## Explore a run

Defaults produce 41 equally spaced frames from rest through 0.80 s on 128 × 128 cells. The last step before each frame is shortened to hit its time. Keep the output cadence fixed when comparing engines or grids.

```sh
./target/release/tablewave demo dam --size 256 --frames 21 --duration 0.20 --out wet-early
./target/release/tablewave demo dry --size 256 --workers 4 --out dry-parallel
```

- `frame-00000.ppm` is the initial state. Each P6 portable pixmap has one RGB pixel per cell, top row first. Dark blue is shallower and pale yellow deeper. Colours saturate at the scale endpoints. A Netpbm viewer opens individual frames. With FFmpeg installed, `ffplay -framerate 25 -i frames-ripple/frame-%05d.ppm` plays a sequence.
- `summary.csv` records time, step count, last step and Courant number, volume drift, extrema, exact-zero count, momentum, energy, scale limits and any available exact comparisons. The fraction of disturbance energy remaining makes small changes easier to see.
- `centerline.csv` records coordinates, depth and both discharges at row `floor(N/2)` from the bottom. The last columns contain exact depth and x discharge for the two gate cases through first wall contact. Blank fields mean the comparison is unavailable. At rest the relative discharge error has a zero denominator.

**Try this experiment.** At 0.20 s the exact dry front is at x = 0.854 m. Compare the last cell with positive depth to the last one deeper than 1 mm. The numerical method spreads a trace of water well ahead of the visible wave. Even a nearly perfect volume balance can coexist with an inaccurate front.

### Optional offline viewer

If you have the companion `Tablewave-lab.html`, open it locally in a browser. Choose a scene and press Play. Move the probe on the map, graph or slider. The dashed curve shows the exact cell averages while the early gate solution applies. The file contains every image and measurement it displays. No server is required.

To rebuild it with Python 3.9+ and the release executable, choose an unused filename. Node.js 18+ is optional for checking the PNG payloads and JavaScript controls with a simulated DOM.

```sh
python3 tools/lab.py --output my-lab.html
node tools/check-lab.mjs my-lab.html
```

## How it works

The [finite-volume reference](src/reference.rs) applies the Rusanov flux in both directions and takes an unsplit forward Euler step. The time step is at most `0.80 / (Ax/dx + Ay/dy)`, where `Ax` and `Ay` are the separate grid maxima of the absolute directional velocity plus `√(gh)`. The [method notes](docs/method.md) derive the nonnegative-depth bound and describe independent wave, wall-force and convergence checks.

The default engine is the direct CPU reference. `--workers 1` selects the optimized serial implementation. Larger values up to `min(N, 64)` split rows among scoped CPU workers, including the caller. Both implementations use double precision and the same ordered fluxes. The [fast implementation](src/fast.rs) reuses primitive values and interior face fluxes while streaming through rows.

`--compare 1,2,4,8` includes the reference, rotates engine order, and compares **every** depth, discharge and clock value bit for bit at the end of each trial. Benchmark CSV goes to standard output and medians to standard error. Small grids and short batches can be slower with extra workers. Compare with the fast serial engine to isolate the benefit of threading. Timings depend on host load and the processor.

## Reproduce the measurements

- [Reproduction commands and measurement definitions](docs/reproduce.md) cover offline builds, analytic studies, trajectory checks, benchmark schedules and interpretation.
- [Observed results and limitations](docs/results.md) link to the raw measurements and summarize where more workers helped or hurt.
- [Library API](src/lib.rs) exposes rectangular grids and custom initial states. `cargo doc --locked --offline --no-deps` generates the local API reference.

The original CPU-only checkpoint is tagged `v1.0.0` in the project history. Its [initial timing samples](evidence/reference-128.csv) are kept separate from the matched release comparisons.

The Library ZIP includes `Tablewave-history.bundle` beside the source folder. From that parent directory, `git clone Tablewave-history.bundle tablewave-git` restores both release tags offline.
