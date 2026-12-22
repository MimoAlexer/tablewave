#!/usr/bin/env python3
"""Collect and verify interleaved fixed-work Tablewave comparisons."""
import argparse
import csv
import datetime
import hashlib
import io
import json
import math
import os
from pathlib import Path
import platform
import random
import re
import statistics as stats
import subprocess
import sys
from collections import defaultdict

COLUMNS = ("scene,n,engine,workers,steps,trial,elapsed_ns,mcell_s,time_s,"
           "relative_volume_drift,min_h_m,fingerprint").split(",")
GROUP = "scene,n,steps,engine,workers".split(",")
SUMMARY = GROUP + ("trials,median_mcell_s,q1_mcell_s,q3_mcell_s,median_ms,"
                   "vs_reference,vs_fast_1,wins_vs_reference,wins_vs_fast_1,"
                   "max_abs_volume_drift,fingerprint").split(",")
DEFAULT = "16x120,32x120,64x90,128x60,256x40,512x30"
BINARY = Path("target/release") / ("tablewave.exe" if sys.platform == "win32" else "tablewave")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def validate(info):
    jobs = [tuple(j) for j in info["jobs"]]
    workers = info["workers"]
    require(jobs and len(jobs) == len(set(jobs)), "empty or duplicate jobs")
    require(all(type(info[k]) is int and 1 <= info[k] <= limit
                for k, limit in (("batches", 100), ("runs", 101))), "invalid sample counts")
    require(1 in workers and len(workers) == len(set(workers)) and
            all(type(w) is int and 1 <= w <= 64 for w in workers), "include workers=1")
    require(all(scene in ("ripple", "dam", "dry") and type(n) is int and type(steps) is int
                and max(2, max(workers)) <= n <= 2048 and 1 <= steps <= 1_000_000
                for scene, n, steps in jobs), "invalid workload")
    return jobs, [("reference", 1)] + [("fast", w) for w in workers]


def system_info(binary):
    def version(*command):
        try:
            return subprocess.check_output(command, text=True).strip()
        except (OSError, subprocess.CalledProcessError):
            return "unavailable"

    cpu = platform.processor()
    if Path("/proc/cpuinfo").exists():
        cpu = next((line.split(":", 1)[1].strip() for line in
                    Path("/proc/cpuinfo").read_text().splitlines()
                    if line.startswith("model name")), cpu)
    return {
        "program": version(str(binary), "--version"),
        "executable_sha256": hashlib.sha256(binary.read_bytes()).hexdigest(),
        "rustc_on_path": version("rustc", "-Vv"),
        "cargo_on_path": version("cargo", "-V"),
        "os": platform.system(),
        "arch": platform.machine(),
        "processor": cpu,
        "allowed_logical_cpus": len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity")
        else os.cpu_count(),
        "start_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
    }


def run(opts):
    binary = opts.binary.resolve(strict=True)
    cases = [tuple(map(int, item.split("x"))) for item in opts.workloads.split(",")]
    jobs = [(sc.strip(), n, steps) for sc in opts.scenes.split(",") for n, steps in cases]
    workers = list(map(int, opts.workers.split(",")))
    info = system_info(binary)
    info.update({"jobs": jobs, "workers": workers, "batches": opts.batches,
                 "runs": opts.runs, "seed": opts.seed})
    validate(info)
    if opts.runs % (1 + len(workers)):
        print("Warning: use a multiple of the engine count for complete rotations.", file=sys.stderr)
    opts.directory.mkdir()
    (opts.directory / "metadata.json").write_text(json.dumps(info, indent=2)+"\n", encoding="utf-8")
    rng = random.Random(opts.seed)
    with (opts.directory / "raw.csv").open("x", newline="", encoding="utf-8") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(["batch", "load1"] + COLUMNS)
        for batch in range(1, opts.batches + 1):
            order = jobs.copy()
            rng.shuffle(order)
            for scene, n, steps in order:
                cmd = [str(binary), "bench", scene, "--size", str(n), "--steps", str(steps),
                       "--runs", str(opts.runs), "--compare", ",".join(map(str, workers))]
                load = round(os.getloadavg()[0], 3) if hasattr(os, "getloadavg") else ""
                print(f"Batch {batch}/{opts.batches}  {scene}  {n}²  {steps} steps", file=sys.stderr, flush=True)
                result = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, check=True)
                rows = csv.reader(io.StringIO(result.stdout))
                require(next(rows, []) == COLUMNS, "unexpected benchmark CSV header")
                for row in rows:
                    require(len(row) == len(COLUMNS), "malformed CSV row")
                    writer.writerow([batch, load] + row)
                out.flush()
    with (opts.directory / "summary.csv").open("x", newline="", encoding="utf-8") as out:
        summarize(opts.directory, out)


def summarize(path, output):
    info = json.loads((path / "metadata.json").read_text(encoding="utf-8"))
    jobs, engines = validate(info)
    groups = defaultdict(dict)
    signatures = {}
    drifts = defaultdict(float)
    with (path / "raw.csv").open(newline="", encoding="utf-8") as src:
        rows = csv.DictReader(src)
        require(rows.fieldnames == ["batch", "load1"] + COLUMNS, "unexpected raw header")
        for i, r in enumerate(rows):
            require(None not in r and all(v is not None for v in r.values()), "malformed raw row")
            require(re.fullmatch(r"[0-9a-f]{16}", r["fingerprint"]), "invalid fingerprint")
            job = r["scene"], int(r["n"]), int(r["steps"])
            engine = r["engine"], int(r["workers"])
            pair = int(r["batch"]), int(r["trial"])
            require(job in jobs and engine in engines, "configuration absent from metadata")
            require(engine == engines[(i + pair[1] - 1) % len(engines)], "bad engine rotation")
            key = job + engine
            require(pair not in groups[key], "duplicate run within batch")
            fields = ("time_s", "min_h_m", "relative_volume_drift", "mcell_s")
            require(all(math.isfinite(float(r[k])) for k in fields), "nonfinite result")
            require(float(r["min_h_m"]) >= 0 and float(r["time_s"]) > 0, "invalid physical state")
            drift = abs(float(r["relative_volume_drift"]))
            require(drift < 1e-11, "excessive relative volume drift")
            drifts[key] = max(drifts[key], drift)
            elapsed = int(r["elapsed_ns"])
            require(elapsed > 0, "invalid timer reading")
            rate = 1e3 * job[1] * job[1] * job[2] / elapsed
            require(abs(rate - float(r["mcell_s"])) <= 5.01e-7, "inconsistent throughput")
            signature = tuple(r[f] for f in ("time_s", "min_h_m", "relative_volume_drift", "fingerprint"))
            require(signatures.setdefault(job, signature) == signature, "repeated states disagree")
            groups[key][pair] = elapsed
    expected = {(b, t) for b in range(1, info["batches"]+1) for t in range(1, info["runs"]+1)}
    for job in jobs:
        for engine in engines:
            key = job + engine
            require(set(groups[key]) == expected, f"missing or unexpected trials for {key}")
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(SUMMARY)
    for job in sorted(jobs):
        scale = 1e3 * job[1] * job[1] * job[2]
        throughputs = {e: [scale/t for t in groups[job+e].values()] for e in engines}
        med = {e: stats.median(v) for e, v in throughputs.items()}
        for e in engines:
            key = job + e
            rates = throughputs[e]
            elapsed = groups[key]
            if len(rates) >= 2:
                q1, _, q3 = stats.quantiles(rates, n=4, method="inclusive")
            else:
                q1 = q3 = rates[0]
            comparisons = [("reference", 1), ("fast", 1)]
            wins = [sum(elapsed[p] < groups[job+base][p] for p in expected) for base in comparisons]
            values = [med[e], q1, q3, stats.median(elapsed.values())/1e6]
            values.extend(med[e]/med[base] for base in comparisons)
            writer.writerow(list(key) + [len(rates)] + [f"{v:.6f}" for v in values] +
                            wins + [f"{drifts[key]:.6e}", signatures[job][-1]])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    runner = actions.add_parser("run", help="measure in a new output directory")
    runner.add_argument("directory", type=Path)
    runner.add_argument("--binary", type=Path, default=BINARY)
    runner.add_argument("--batches", type=int, default=3)
    runner.add_argument("--runs", type=int, default=5)
    runner.add_argument("--workloads", default=DEFAULT, help="comma-separated SIDE x STEPS pairs")
    runner.add_argument("--workers", default="1,2,4,8")
    runner.add_argument("--scenes", default="ripple,dam,dry")
    runner.add_argument("--seed", type=int, default=20261219)
    analyzer = actions.add_parser("summarize", help="check raw measurements and summarize")
    analyzer.add_argument("directory", type=Path)
    args = parser.parse_args()
    try:
        if args.action == "run":
            run(args)
        else:
            summarize(args.directory, sys.stdout)
    except (OSError, ValueError, TypeError, KeyError, OverflowError, csv.Error,
            subprocess.CalledProcessError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
