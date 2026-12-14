"""Reproduce the controlled integration times and paired speedups in Table 5(b)."""
import csv
import hashlib
import math
from pathlib import Path
from statistics import median, quantiles

# Use LF for the content check regardless of the checkout's line endings.
source = Path(__file__).with_name("timing_raw.csv")
digest = "579bf3178c5125c35c8545ab18e7d3346056535b04012755d026819b686f191d"
if hashlib.sha256(source.read_bytes().replace(b"\r\n", b"\n")).hexdigest() != digest:
    raise SystemExit("Unexpected timing data")

# Table 5(b) display precision, using unrounded ratios for each statistic.
expected = {
    "ng_prc": (0.119, (1.83, 1.81, 1.86)),
    "ng_prc_local_dt18": (0.193, (1.12, 1.11, 1.13)),
    "ng_moc": (0.218, None),
    "h2_prc": (0.351, (1.67, 1.65, 1.70)),
    "h2_prc_local_dt6": (0.550, (1.07, 1.05, 1.08)),
    "h2_moc": (0.586, None),
}
blocks = [{} for _ in range(30)]
with source.open(newline="", encoding="ascii") as stream:
    for row in csv.DictReader(stream):
        i, name, t = int(row["block"]), row["name"], float(row["integration_s"])
        if not 0 <= i < len(blocks) or name not in expected or name in blocks[i]:
            raise SystemExit(f"Invalid or duplicate run in block {i} for {name}")
        if not math.isfinite(t) or t <= 0:
            raise SystemExit(f"Invalid integration time in block {i} for {name}")
        blocks[i][name] = t
if any(block.keys() != expected.keys() for block in blocks):
    raise SystemExit("Incomplete block")

print("Configuration       Median (s)   MOC/PRC median [Q1, Q3]")
for name, (seconds, target) in expected.items():
    t = median(block[name] for block in blocks)
    if round(t, 3) != seconds:
        raise SystemExit(f"Time mismatch for {name}")
    result = "-"
    if target is not None:
        moc = name.split("_")[0] + "_moc"
        ratios = [block[moc] / block[name] for block in blocks]
        q1, _, q3 = quantiles(ratios, n=4, method="inclusive")
        stats = (median(ratios), q1, q3)
        if tuple(round(v, 2) for v in stats) != target:
            raise SystemExit(f"Speedup mismatch for {name}")
        result = "{:.6f} [{:.6f}, {:.6f}]".format(*stats)
    print(f"{name:20} {t:.6f}     {result}")
print("Verified six configurations in 30 complete blocks (180 runs).")
