#!/usr/bin/env python3
"""Exercise real CLI batches, independent medians and intentionally malformed copies."""
import argparse
import csv
import io
import json
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile
import unittest

import benchmark


class BenchmarkCheck(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(prefix="tablewave-bench-")
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name) / "run"
        subprocess.run([sys.executable, str(Path(benchmark.__file__)), "run", str(self.path),
                        "--binary", str(BINARY), "--scenes", "ripple,dry", "--workloads", "8x3",
                        "--workers", "1, 2", "--runs", "3", "--batches", "2"],
                       check=True, stderr=subprocess.PIPE, text=True)
        self.raw = self.path / "raw.csv"
        self.rows = list(csv.reader(io.StringIO(self.raw.read_text(encoding="utf-8"))))

    def test_median_and_replay(self):
        self.assertEqual(len(self.rows), 1 + 2 * 3 * 3 * 2)
        output = io.StringIO()
        benchmark.summarize(self.path, output)
        self.assertEqual(output.getvalue(), (self.path / "summary.csv").read_text(encoding="utf-8"))
        raw = [dict(zip(self.rows[0], r)) for r in self.rows[1:]]
        summary = list(csv.DictReader(io.StringIO(output.getvalue())))
        self.assertEqual(len(summary), 6)
        for entry in summary:
            subset = [r for r in raw if all(r[k] == entry[k] for k in benchmark.GROUP)]
            self.assertEqual(len(subset), 6)
            rates = [8 * 8 * 3 * 1e3 / int(r["elapsed_ns"]) for r in subset]
            self.assertAlmostEqual(statistics.median(rates), float(entry["median_mcell_s"]), delta=5.01e-7)

    def test_bad_samples_are_rejected(self):
        def replace(rows):
            with self.raw.open("w", encoding="utf-8", newline="") as out:
                csv.writer(out, lineterminator="\n").writerows(rows)

        def bad(rows):
            replace(rows)
            with self.assertRaises(ValueError):
                benchmark.summarize(self.path, io.StringIO())

        bad(self.rows[:-1])
        bad(self.rows + [self.rows[-1]])
        for malformed in ([], ["extra"], ["X" * 16], [""]):
            bad([self.rows[0]] + [r[:-1] + malformed for r in self.rows[1:]])
        bad([self.rows[0]] + [r + ["extra"] for r in self.rows[1:]])
        for column, value in (("elapsed_ns", "0"), ("mcell_s", "1.23"),
                              ("time_s", "nan"), ("relative_volume_drift", "0.1"),
                              ("min_h_m", "-0.1"), ("batch", "5"),
                              ("fingerprint", "0000000000000000")):
            rows = [r.copy() for r in self.rows]
            rows[1][rows[0].index(column)] = value
            bad(rows)
        replace(self.rows)
        metadata = self.path / "metadata.json"
        info = json.loads(metadata.read_text(encoding="utf-8"))
        info["jobs"].append(info["jobs"][0])
        metadata.write_text(json.dumps(info), encoding="utf-8")
        with self.assertRaises(ValueError):
            benchmark.summarize(self.path, io.StringIO())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=benchmark.BINARY)
    BINARY = parser.parse_args().binary
    unittest.main(argv=[sys.argv[0]])
