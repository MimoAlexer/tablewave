# Tablewave 1.1.0 · Reproducibility summary

19 December 2026 · Synthetic one-metre tray · Linux x86-64 · Rust and Cargo 1.85.1

**For the 128² ripple, four workers gave the best median over 60 steps. For two steps, one optimized worker was fastest.** Try both on the machine where you plan to run the lab. The direct reference remains the default for instruction.

## Run the release

Extract `Tablewave-source.zip`, enter `tablewave/` and choose fresh demo directory names. Rust 1.85 or later suffices. Python 3.9+ is optional for auditing the recorded data.

```sh
export CARGO_ENCODED_RUSTFLAGS="--remap-path-prefix=$PWD=."
cargo test --locked --offline --release
cargo build --locked --offline --release
./target/release/tablewave demo ripple --out sample-ripple
./target/release/tablewave demo dam --out sample-dam
./target/release/tablewave demo dry --out sample-dry
./target/release/tablewave bench ripple --size 128 --steps 60 --runs 5 --compare 1,2,4,8
python3 -B tools/check-evidence.py
```

Each demo creates 41 P6 images, a time series and centre profiles through 0.80 s. The companion `Tablewave-lab.html` plays three precomputed 81-frame runs offline. The source folder contains the equations and CFL bound in `docs/method.md` and exact study commands in `docs/reproduce.md`. The bundled Git history retains the initial CPU release as `v1.0.0`.

## Accuracy and consistency

- The release suite passed 38 tests, including executable-level CLI tests, wet and dry analytical gate comparisons, wall forces, conservation, nonnegative depths, equilibrium, worker agreement and two documentation tests.
- Across ripple, wet gate and dry gate, the 128², 256² and 512² trajectories matched bit for bit at every recorded output between the reference and four workers. This covered 369 states and 42,319,872 cell comparisons. The largest sampled absolute relative volume drift was 1.735 × 10⁻¹⁶. All sampled depths were nonnegative.
- In thin trays with 128 to 16,384 columns, relative L¹ depth error against exact cell averages fell from 1.5988% to 0.0386% for the wet gate at 0.20 s and from 2.7526% to 0.0703% for the dry gate at 0.18 s.
- The first-order scheme spreads sharp fronts and damps waves. In a 2,048-cell dry strip at 0.20 s the far wall had a trace depth of 2.93 × 10⁻³⁰² m while the exact front was at 0.8544 m. The last cell deeper than 1 mm ended at 0.7837 m, versus the exact contour at 0.7949 m. Counting every positive trace as a wet cell overstates the reach.
- After four periods of a small standing wave, disturbance energy retention increased from 1.48% on 16² to 87.73% on 512². The method conserves water despite numerical damping.

## Matched CPU timings

Median millions of cell updates per second for the ripple on a shared AMD EPYC 9V74 host with nine logical CPUs allowed. Higher is faster. The fast columns count workers including the caller.

| Grid | Steps | Direct reference | Fast 1 | Fast 2 | Fast 4 | Fast 8 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16² | 120 | 27.80 | **71.27** | 12.09 | 6.84 | 2.44 |
| 128² | 2 | 31.61 | **77.19** | 64.04 | 50.50 | 33.32 |
| 128² | 60 | 26.04 | 67.11 | 92.50 | **138.91** | 113.61 |
| 512² | 30 | 27.26 | 63.93 | 120.84 | **204.52** | 165.08 |
| 1024² | 20 | 24.85 | 55.93 | 90.95 | 159.52 | **175.20** |

At 512², four workers delivered 7.50× the direct reference and 3.20× the optimized single worker. Eight workers lost to four there. At 1024², eight workers reached 3.13× the optimized single worker. Their middle 50% of rates overlapped the four-worker range. On 16² every threaded variant lost to the direct reference. Eight workers also lost to the reference for the two-step wet and dry gates. Thread creation and synchronization are included in these timings.

The shared-host run covers 375 trials, with five rotated rounds for each of five engines, five workloads and three scenes. Another 675 trials used one logical CPU, three workloads and 15 rounds. The single-CPU run was subject to contention. On the 1024² ripple its four-worker median was 48.34 versus 30.34 for fast serial, with overlapping interquartile ranges. That comparison cannot establish multicore scaling. Avoid extrapolating these short measurements to dedicated machines, larger grids, or end-to-end rendering.

Both runs used seed `20261219` and the same release executable. The Rust command compares complete final states and clocks during each comparison. The timer excludes initialization, file I/O, rendering and result checks. Raw samples, quartiles, matched wins, executable metadata and schedules are in `evidence/benchmarks/` and `evidence/single-cpu/`. Measured executable SHA-256 is `953674088743939f360e6f5788081b445bf2f7d386644774e0b1ba20b043a561`.

## Verification limits

The retained full trajectories and standing waves end at 512². Interrupted larger studies are excluded. The 1024² figures above cover short fixed-step trials only. The offline viewer was checked by decoding all 243 PNGs and exercising its JavaScript controls in a simulated DOM. Live browser layout, other platforms and the recipient's own hardware remain unverified. These examples use a flat synthetic tray with reflecting walls and have no real-world calibration.
