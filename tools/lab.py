#!/usr/bin/env python3
"""Create the self-contained, offline lab from Tablewave's P6 and CSV output."""
import argparse
import base64
import csv
import json
import math
from pathlib import Path
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory
import zlib

SCENES = {"ripple": "Ripple", "dam": "Wet dam break", "dry": "Dry dam break"}


def png(path, n):
    header = f"P6\n{n} {n}\n255\n".encode()
    content = path.read_bytes()
    if len(content) != len(header) + 3*n*n or not content.startswith(header):
        raise ValueError(f"unexpected pixmap in {path}")
    rgb = content[len(header):]
    scan = b"".join(b"\0" + rgb[i:i+3*n] for i in range(0, len(rgb), 3*n))

    def chunk(name, data):
        return struct.pack(">I", len(data)) + name + data + struct.pack(">I", zlib.crc32(name+data))

    result = (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">2I5B", n, n, 8, 2, 0, 0, 0))
              + chunk(b"IDAT", zlib.compress(scan, 9)) + chunk(b"IEND", b""))
    return base64.b64encode(result).decode("ascii")


def number(value):
    return float(value) if value else None


def millimetres(value):
    h = float(value)*1000
    return h if 0 < h < 0.001 else round(h, 6)


def collect(path, name, n, count):
    with (path/"summary.csv").open(newline="", encoding="utf-8") as f:
        summary = list(csv.DictReader(f))
    if len(summary) != count:
        raise ValueError("incomplete frame summary")
    initial = float(summary[0]["available_m5_s2"])
    frames = []
    with (path/"centerline.csv").open(newline="", encoding="utf-8") as f:
        profiles = csv.DictReader(f)
        for i, row in enumerate(summary):
            cut = [next(profiles) for _ in range(n)]
            if int(row["frame"]) != i or any(int(v["frame"]) != i for v in cut):
                raise ValueError("frame index disagrees with the centre section")
            t = float(row["time_s"])
            front = number(row["exact_front_x_m"])
            h = [millimetres(v["h_m"]) for v in cut]
            exact = [millimetres(v["exact_h_m"]) for v in cut] if front is not None else None
            frame = dict(time=t, steps=int(row["steps"]), volume=float(row["volume_m3"])*1000,
                         drift=float(row["relative_volume_drift"]), min=float(row["min_h_m"])*1000,
                         max=float(row["max_h_m"])*1000, energy=number(row["available_fraction"]),
                         kinetic=float(row["kinetic_m5_s2"])/initial if initial else 0.,
                         cfl=float(row["last_courant"]), err=number(row["relative_l1_h"]),
                         front=front, h=h, exact=exact, image=png(path/f"frame-{i:05}.ppm", n))
            if name == "dry" and front is not None:
                frame["edge_mm"] = max(j+1 for j, q in enumerate(cut) if float(q["h_m"]) > 0.001)/n
                frame["ideal_mm"] = front - 3*math.sqrt(9.81*0.001)*t
            frames.append(frame)
        if next(profiles, None) is not None:
            raise ValueError("unexpected extra profile")
    return frames


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--size", type=int, default=160)
    parser.add_argument("--frames", type=int, default=81)
    parser.add_argument("--workers", type=int)
    parser.add_argument("--binary", type=Path, default=Path("target/release") /
                        ("tablewave.exe" if sys.platform == "win32" else "tablewave"))
    parser.add_argument("--output", type=Path, default=Path("Tablewave-lab.html"))
    opt = parser.parse_args()
    n, count = opt.size, opt.frames
    if not 2 <= n <= 2048 or not 2 <= count <= 10001 or n*n*count > 25_000_000:
        parser.error("use 2 to 2048 cells per side, 2 to 10001 frames and at most 25 million pixels per scene")
    if opt.output.exists():
        parser.error("choose a new output filename")
    binary = opt.binary.resolve(strict=True)
    data = {"size": n, "count": count, "scenes": {}}
    for name in SCENES:
        with TemporaryDirectory(prefix="tablewave-lab-") as tmp:
            folder = Path(tmp)/name
            command = [str(binary), "demo", name, "--size", str(n), "--duration", "0.8",
                       "--frames", str(count), "--out", str(folder)]
            if opt.workers is not None:
                command.extend(["--workers", str(opt.workers)])
            subprocess.run(command, check=True, stdout=subprocess.DEVNULL)
            data["scenes"][name] = collect(folder, name, n, count)
    sample = round((count-1)/4)
    captions = []
    for key, title in SCENES.items():
        frame = data["scenes"][key][sample]
        scale = "37–43" if key == "ripple" else "0–80"
        captions.append(f'<figure><img alt="{title} water depth" src="data:image/png;base64,{frame["image"]}">'
                        f'<figcaption><b>{title}</b><br>Scale {scale} mm<br>{frame["volume"]:.3f} L</figcaption></figure>')
    template = Path(__file__).with_name("lab-template.html").read_text(encoding="utf-8")
    result = (template.replace("@@SNAPSHOTS@@", "".join(captions))
              .replace("@@SAMPLE@@", f'{data["scenes"]["ripple"][sample]["time"]:.3f}')
              .replace("@@PAYLOAD@@", json.dumps(data, separators=(",", ":"), allow_nan=False)))
    with opt.output.open("x", encoding="utf-8", newline="\n") as out:
        out.write(result)
    print(f"Created {opt.output} from {3*count} frames")


if __name__ == "__main__":
    main()
