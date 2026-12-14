"""Check water records and recompute all scores and paired summaries."""
import csv
import hashlib
import math
import os
from pathlib import Path
import shutil
from statistics import median
import subprocess
import sys
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parent


def same_table(left, right):
    def table(path):
        with path.open(newline="") as handle:
            return list(csv.reader(handle))
    old, new = table(left), table(right)
    assert len(old) == len(new), left
    for a, b in zip(old, new):
        assert len(a) == len(b), left
        for x, y in zip(a, b):
            if x != y:
                assert math.isclose(float(x), float(y), rel_tol=1e-11,
                                    abs_tol=1e-11), (left, x, y)


def main():
    if not __debug__:
        raise SystemExit("Run Python without -O so the checks are active.")
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        with zipfile.ZipFile(ROOT / "records.zip") as archive:
            for item in archive.namelist():
                assert item.startswith(("reference/", "results/")) and ".." not in Path(item).parts
            archive.extractall(root)
        target = root / "results"
        for script in ("run.py", "crosscheck.py"):
            shutil.copyfile(ROOT / script, root / script)
        shutil.copytree(ROOT / "inputs", root / "inputs")
        with (target / "repeat_hashes.csv").open() as f:
            rows = list(csv.reader(f))[1:]
        assert len(rows) == len(set((b, key) for b, key, _ in rows)) == 560
        for block, name, digest in rows:
            src = target / "screen" / name / "native_heads.csv"
            assert hashlib.sha256(src.read_bytes()).hexdigest() == digest
            shutil.copyfile(src, target / "paired" / block / name / "native_heads.csv")
        env = dict(os.environ, WATER_OUT=str(target))
        for command in [["run.py", "analyse"], ["crosscheck.py"]]:
            subprocess.run([sys.executable] + command, cwd=root, env=env, check=True)
        for name in ("comparison", "medians", "probes", "hold", "timings"):
            same_table(ROOT / "expected" / (name + ".csv"), target / (name + ".csv"))
        with (target / "comparison.csv").open() as f:
            for row in csv.DictReader(f):
                if row["criterion"] == "matched":
                    ratio = float(row["comp_over_prc"])
                    print(f"{row['event']}: iMOC/PRC {ratio:.4f}, PRC time reduction {100*(1-1/ratio):.2f}%")
        with (ROOT / "pilot" / "timings.csv").open() as f:
            times = {(r["event"], r["method"], r["block"]): float(r["inclusive_s"])
                     for r in csv.DictReader(f)}
        assert len(times) == 40
        with (ROOT / "pilot" / "comparison.csv").open() as f:
            for row in csv.DictReader(f):
                ev = row["event"]
                ratios = [times[ev, "comp", str(k)] / times[ev, "prc", str(k)] for k in range(10)]
                assert abs(median(ratios) - float(row["comp_over_prc"])) < 1.e-12
        print("Water checks passed for 560 timing records and 28 scored conditions.")


if __name__ == "__main__":
    main()
