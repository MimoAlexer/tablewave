#!/usr/bin/env python3
"""Audit recorded evidence without replaying the expensive simulations."""
import argparse
import cmath
import csv
import io
import json
import math
from pathlib import Path

import benchmark
from benchmark import require as check


def rows(path, count):
    with path.open(encoding="utf-8", newline="") as src:
        data = list(csv.DictReader(src))
    check(len(data) == count, f"{path} has {len(data)} samples, expected {count}")
    for i, r in enumerate(data, 2):
        check(None not in r and all(v is not None for v in r.values()), f"malformed row {path}:{i}")
        check(all(math.isfinite(float(v)) for k, v in r.items() if k != "scene" and v),
              f"nonfinite field {path}:{i}")
    return data


def gate_checks(root):
    data = rows(root / "convergence.csv", 16)
    for i, scene in enumerate(("dam", "dry")):
        series = data[i*8:(i+1)*8]
        for k, r in enumerate(series):
            check(r["scene"] == scene and int(r["nx"]) == 128 * 2**k, "wrong gate resolution")
            check((int(r["ny"]), float(r["width_m"]), float(r["time_s"])) ==
                  ((4, 0.125, 0.20) if scene == "dam" else (2, 0.25, 0.18)),
                  "wrong gate geometry or time")
            check(float(r["min_h_m"]) >= 0 and abs(float(r["relative_volume_drift"])) < 1e-11
                  and int(r["steps"]) > 0 and float(r["linf_h_m"]) > 0, "invalid gate profile")
            for name in ("h", "hu"):
                current = float(r["relative_l1_" + name])
                check(current > 0, "invalid gate error")
                check(bool(r["observed_order_" + name]) == (k > 0), "wrong order window")
                if k:
                    previous = float(series[k-1]["relative_l1_" + name])
                    observed = float(r["observed_order_" + name])
                    check(previous > current and abs(math.log2(previous/current)-observed) < 5.1e-7,
                          "invalid gate convergence rate")
        print(f"{scene} depth L1 from {float(series[0]['relative_l1_h']):.4%} "
              f"to {float(series[-1]['relative_l1_h']):.4%}")

    edges = rows(root / "dry_edge.csv", 2047)
    for n, r in enumerate(edges, 2):
        first = float(r["first_full_frame_s"]) * 50
        check(int(r["n"]) == n and float(r["min_h_m"]) == 0 and
              0 <= float(r["peak_abs_volume_drift"]) < 1e-11 and
              0 < float(r["min_positive_h_m"]) <= float(r["wall_h_at_020_m"]) and
              0 < first <= 10 and abs(first-round(first)) < 1e-12 and
              int(r["steps"]) >= 20 and float(r["max_speed_m_s"]) > 0, f"bad dry row {n}")
        last = 1.
        for name, level in (("positive", 0.), ("1um", 1e-6), ("100um", 1e-4), ("1mm", 1e-3)):
            exact = 0.5 + 0.2 * (2*math.sqrt(9.81*0.08) - 3*math.sqrt(9.81*level))
            edge = float(r[f"edge_{name}_m"])
            check(0 < edge <= last and abs(edge*n-round(edge*n)) < 1.1e-7 and
                  abs(float(r[f"exact_{name}_m"])-exact) < 5.1e-11, f"bad dry contour at {n}")
            check((edge == 1.) == (float(r["wall_h_at_020_m"]) > level),
                  f"wall depth and contour disagree at {n}")
            last = edge
    reached = sum(float(r["edge_positive_m"]) == 1. for r in edges)
    print(f"{reached}/{len(edges)} dry strips had some water in the last cell at 0.20 s")
    return {int(r["n"]): r for r in edges}


def trajectory_checks(root, edges):
    count, cells, peak = 0, 0, 0.
    for n in (128, 256, 512):
        data = rows(root / "trajectories" / f"{n}.csv", 123)
        for i, r in enumerate(data):
            frame = i % 41
            scene = ("ripple", "dam", "dry")[i // 41]
            check((r["scene"], int(r["frame"]), int(r["n"]), int(r["workers"])) ==
                  (scene, frame, n, 4), f"missing trajectory frame at {n}")
            check(abs(float(r["time_s"])-0.02*frame) < 1e-14 and int(r["matched_cells"]) == n*n,
                  "incorrect time or cell count")
            check(0 <= float(r["last_courant"]) <= 0.8 and 0 <= float(r["min_h_m"]) <=
                  float(r["max_h_m"]) and 0 <= float(r["available_fraction"]) <= 1.0000001,
                  "invalid trajectory diagnostics")
            volume = float(r["volume_m3"])
            initial = float(data[i-frame]["volume_m3"])
            drift = float(r["relative_volume_drift"])
            check(initial > 0 and abs((volume-initial)/initial-drift) < 1e-14,
                  "reported volume drift disagrees with volumes")
            if frame:
                check(int(r["steps"]) > int(data[i-1]["steps"]) and
                      float(r["last_courant"]) > 0 and float(r["max_speed_m_s"]) >= 0,
                      "trajectory did not advance")
            else:
                check(int(r["steps"]) == 0 and float(r["last_courant"]) == 0 and
                      float(r["max_speed_m_s"]) == 0 and float(r["available_fraction"]) == 1,
                      "invalid initial condition")
            active = (scene == "dam" and frame <= 28) or (scene == "dry" and frame <= 14)
            check(bool(r["relative_l1_h"]) == active and
                  bool(r["relative_l1_hu"]) == (active and frame > 0), "wrong comparison window")
            cells += n*n
            count += 1
            peak = max(peak, abs(drift))
        strip = edges[n]
        dry = data[82:103]
        check(int(dry[-1]["steps"]) == int(strip["steps"]) and
              math.isclose(float(dry[10]["min_h_m"]), float(strip["wall_h_at_020_m"]),
                           rel_tol=1e-8, abs_tol=0.) and
              abs(max(float(r["max_speed_m_s"]) for r in dry) -
                  float(strip["max_speed_m_s"])) < 6e-9, f"dry strip and square disagree at {n}")
        print(f"Ripple {n}² retained {float(data[40]['available_fraction']):.2%} at 0.80 s")
    check(peak < 1e-11, "trajectory drift too large")
    print(f"{count:,} matched states, {cells:,} cell comparisons, peak sampled drift {peak:.3e}")


def standing_checks(root):
    peak = nominal_error = 0.
    previous = 0.
    for n in (16, 32, 64, 128, 256, 512):
        data = rows(root / "standing" / f"{n}.csv", 33)
        # Independent approximation using the still-water step and a short
        # last step per eighth-period. Rust uses every actual accepted dt.
        c = math.sqrt(9.81 * 0.04)
        interval = math.sqrt(2) / (8*c)
        dt = 0.4 / (c*n)
        full = math.floor(interval/dt)
        angle = math.pi/n
        rate = c*n * complex(2*(math.cos(angle)-1), math.sqrt(2)*math.sin(angle))
        gain = (1 + dt*rate)**full * (1 + (interval-full*dt)*rate)
        relative_gain = gain * cmath.exp(-1j*math.pi/4)
        for frame, r in enumerate(data):
            cycles = frame / 8
            t = cycles * math.sqrt(2/(9.81*0.04))
            check(n == int(r["n"]) and float(r["cycles"]) == cycles and
                  abs(float(r["time_s"])-t) < 1e-11, "wrong standing-wave clock")
            energy = float(r["available_fraction"])
            observed = cmath.rect(float(r["amplitude"]), math.radians(float(r["phase_error_deg"])))
            predicted = cmath.rect(float(r["linearized_amplitude"]),
                                   math.radians(float(r["linearized_phase_error_deg"])))
            discrepancy = float(r["projection_error"])
            check(int(r["steps"]) == frame*(full+1) and abs(float(r["relative_volume_drift"])) < 1e-11,
                  "wrong mode step count or volume drift")
            check(0 <= energy <= 1 and abs(energy - abs(observed)**2) < 1e-5,
                  "mode and integrated energy disagree")
            check(discrepancy >= 0 and abs(abs(observed-predicted)-discrepancy) < 3e-12,
                  "amplitude, phase and projection error are inconsistent")
            peak = max(peak, discrepancy)
            nominal_error = max(nominal_error, abs(relative_gain**frame - predicted))
        check(previous < energy <= 1., "standing-wave retention failed to improve")
        previous = energy
        print(f"Standing wave {n}² retained {energy:.2%} after four periods")
    check(peak < 1e-4 and nominal_error < 1e-6, "standing wave prediction disagrees")
    print(f"Largest modal error {peak:.3e}, near-rest difference {nominal_error:.3e}")


def timing_checks(root):
    hashes, signatures = set(), {}
    for name, count, cpus in (("benchmarks", 375, 9), ("single-cpu", 675, 1)):
        folder = root / name
        info = json.loads((folder / "metadata.json").read_text(encoding="utf-8"))
        hashes.add(info["executable_sha256"])
        check(info["allowed_logical_cpus"] == cpus and info["seed"] == 20261219,
              f"wrong archived CPU budget or seed in {name}")
        check(info["program"] == "tablewave 1.1.0", "unexpected program version")
        result = io.StringIO()
        benchmark.summarize(folder, result)
        expected = (folder / "summary.csv").read_text(encoding="utf-8")
        check(result.getvalue() == expected, f"{name} summary differs from raw timings")
        summary = list(csv.DictReader(io.StringIO(expected)))
        trials = sum(int(r["trials"]) for r in summary)
        check(trials == count, f"wrong trial count in {name}")
        for r in summary:
            key = r["scene"], r["n"], r["steps"]
            check(signatures.setdefault(key, r["fingerprint"]) == r["fingerprint"],
                  f"different states under CPU affinity at {key}")
        print(f"Recomputed {name} summary from all {trials:,} trials")
    check(len(hashes) == 1 and len(signatures) == 15, "inconsistent binaries or workloads")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parents[1] / "evidence")
    root = parser.parse_args().directory
    edges = gate_checks(root)
    trajectory_checks(root, edges)
    standing_checks(root)
    timing_checks(root)


if __name__ == "__main__":
    main()
