"""Check the published R36 archive using only Python's standard library."""
import argparse
import csv
import hashlib
import io
import itertools
import json
import math
from pathlib import Path
import struct
import zipfile

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "DLA_4B_Complete.zip"
DIGEST = "30d1345a6b1696f787a50982baae8fc9405b433c0b2d5d9f968cd2b5bbf3bc04"
SUP = "DLA_4B_Supplement/"
PAR = "DLA_4B_Parallel/"
TOTAL = 4_000_000_000


def check(condition, message):
    if not condition:
        raise ValueError(message)


def rows(z, name):
    with z.open(name) as stream:
        return list(csv.DictReader(io.TextIOWrapper(stream, encoding="utf-8-sig")))


def check_bundle(z, check_source):
    entries = z.read("SHA256SUMS.txt").decode("utf-8-sig").splitlines()
    for entry in entries:
        digest, name = entry.split("  ", 1)
        check(hashlib.sha256(z.read(name)).hexdigest() == digest, name)
        if check_source and name.startswith("DLA_4B_Source/") and name.endswith((".cpp", ".hpp")):
            path = ROOT / "src" / name.split("/")[1] / Path(name).name
            check(path.read_bytes() == z.read(name), f"Source differs from R36: {path}")
    for name in ("fig1.png", "fig2.png", "fig5.png", "benchmarks.csv", "fits.csv",
                 "square_manifest.json", "tri_manifest.json"):
        check((ROOT / "results" / name).read_bytes() == z.read(SUP + name), name)
    print(f"Archive OK: {len(entries)} checksums and 7 published result files")
    if check_source:
        print("Source matches the archived R36 snapshot")


def regression(x, y):
    lx, ly = list(map(math.log, x)), list(map(math.log, y))
    mx, my = sum(lx) / len(lx), sum(ly) / len(ly)
    xx = sum((v - mx) ** 2 for v in lx)
    yy = sum((v - my) ** 2 for v in ly)
    xy = sum((a - mx) * (b - my) for a, b in zip(lx, ly))
    return xy / xx, xy ** 2 / (xx * yy)


def check_fits(z, kind, history, hist):
    fits = [r for r in rows(z, SUP + "fits.csv") if r["lattice"] == kind]
    check(len(fits) == 18, f"{kind} fit count")
    mass = list(itertools.accumulate(hist))
    for r in fits:
        obs = r["observable"]
        a, b = int(r["start"]), int(r["end"])
        if obs != "mass":
            a, b = a // 1_000_000, b // 1_000_000
        # The paper samples 61 log-spaced points, then rounds to integer bins.
        grid = sorted({round(a * (b / a) ** (i / 60)) for i in range(61)})
        check(len(grid) == int(r["n_points"]), f"{kind} grid: {r}")
        if obs == "mass":
            x, y = grid, [mass[i - 1] for i in grid]
        else:
            x = [int(history[i - 1]["N"]) for i in grid]
            y = [float(history[i - 1][obs]) for i in grid]
        slope, r2 = regression(x, y)
        for value, key in ((slope, "slope"), (r2, "R2")):
            check(abs(value - float(r[key])) < 1e-8, f"{kind} {key}: {r}")


def check_parallel(z, kind):
    record, = [r for r in json.loads(z.read(PAR + "comparison.json")) if r["lattice"] == kind]
    tests = [r for r in rows(z, SUP + "benchmarks.csv")
             if r["lattice"] == kind and int(r["N"]) == 1_000_000]
    check(len(tests) == 16 and record["serial_equal"] and
          all(r["prefix_match"] == "True" and r["sha256"] == record["sha256"]
              for r in tests), f"{kind} recorded 1M comparisons")
    counts = rows(z, PAR + kind + "_counts.csv")
    check(sum(int(r["decisions"]) for r in counts) == 999_999 and
          sum(int(r["decisions"]) for r in counts if int(r["mask"])) == record["retries"],
          f"{kind} parallel counts")
    events = rows(z, PAR + kind + "_events.csv")
    next_id = 1
    for event in events:
        check(int(event["id"]) == next_id, f"{kind} event order at {next_id}")
        if event["status"] == "discard":
            remaining = int(event["base"]) + int(event["len"]) - next_id
            check(int(event["discard_count"]) == remaining, f"{kind} discard at {next_id}")
        else:
            check(event["status"] in ("accept", "retry"), f"{kind} event type")
            next_id += 1
    check(next_id == 3001, f"{kind} event count")


def check_run(z, kind):
    prefix = SUP + kind + "_"
    meta = json.loads(z.read(prefix + "manifest.json"))
    history = rows(z, prefix + "history.csv")
    timing = rows(z, prefix + "performance.csv")
    check(len(history) == 4000 and len(timing) == 4002, f"{kind} checkpoints")
    for i, (h, t) in enumerate(zip(history, timing[2:]), 1):
        check(int(h["N"]) == int(t["completed"]) == i * 1_000_000, f"{kind} checkpoint {i}")
    check(all(float(v) == meta[k] for k, v in timing[-1].items()), f"{kind} final counters")
    check(abs(float(history[-1]["Rmax"]) - meta["Rmax"]) < 1e-5, f"{kind} radius")
    hist = [v for v, in struct.iter_unpack("<I", z.read(prefix + "hist.u32"))]
    image = z.read(prefix + "map.u32")
    check(len(hist) == 600_000 and sum(hist) == meta["completed"] == TOTAL, kind + " mass")
    check(len(image) == 2400 * 2400 * 4 and
          sum(v for v, in struct.iter_unpack("<I", image)) == TOTAL, kind + " map")
    check_fits(z, kind, history, hist)
    check_parallel(z, kind)
    print(f"{kind}: {TOTAL:,} sites, {meta['seconds']/3600:.3f} h, "
          f"{meta['peak_bytes']/2**30:.2f} GiB peak, 18 fits and parallel records OK")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-source", action="store_true",
                        help="also require byte-identical C++ files from the archive")
    args = parser.parse_args()
    check(hashlib.sha256(ARCHIVE.read_bytes()).hexdigest() == DIGEST, "Archive SHA-256 mismatch")
    with zipfile.ZipFile(ARCHIVE) as z:
        check_bundle(z, args.check_source)
        for kind in ("square", "tri"):
            check_run(z, kind)
    print("All checks passed")


if __name__ == "__main__":
    main()
