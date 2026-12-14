"""Verify the complete numerical addendum, with no network or compilation."""
import csv
import gzip
import hashlib
import json
import math
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
S6 = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else ROOT.parent / "comparison-S6/Table_S6"


def run(cwd, *args, output=None):
    subprocess.run([sys.executable, "-B", *args], cwd=cwd, check=True, stdout=output)


def table(filename):
    with filename.open(newline="") as f:
        return list(csv.DictReader(f))


def same(a, b):
    left, right = table(a), table(b)
    assert len(left) == len(right) > 0, a
    for x, y in zip(left, right):
        assert x.keys() == y.keys(), a
        for k in x:
            if x[k] != y[k]:
                assert math.isclose(float(x[k]), float(y[k]), rel_tol=1e-11,
                                    abs_tol=1e-10), (a, k, x[k], y[k])


def history(f):
    with gzip.open(f, "rt", newline="") as stream:
        reader = csv.reader(stream)
        headings = next(reader)
        cols = dict(zip(headings, zip(*(list(map(float, r)) for r in reader))))
    assert len(cols["time_s"]) == 5764
    assert list(zip(cols["time_s"], cols[headings[1]])) == [
        (t, n) for t in range(0, 86401, 60) for n in range(2, 6)]
    return cols


def check_reference(gas, filename):
    grids = history(ROOT / "rk4" / (gas + ".csv.gz"))
    data = history(ROOT / filename)
    assert grids["78.125"] == data["rk4_78.125" if gas == "ng" else "RK4"]
    diffs = []
    for coarse, fine in zip(["2500", "1250", "625", "312.5", "156.25"],
                            ["1250", "625", "312.5", "156.25", "78.125"]):
        diffs.append(math.sqrt(math.fsum((x-y)**2 for x, y in
                                         zip(grids[coarse], grids[fine])) / 5764))
    assert abs(diffs[-1] - {"ng": 0.11056949, "h2": 0.08651859}[gas]) < 1e-7
    print(gas, "RK4 successive differences, Pa RMS", *[round(v, 6) for v in diffs], flush=True)


def check_times():
    measured = json.loads((S6 / "records/timing_records.json").read_bytes())
    times = {(r["id"], r["block"]): r["integration_s"] for r in measured}
    ng = json.loads((ROOT / "ng/data/records.json").read_bytes())["cases"]
    h2 = json.loads((ROOT / "h2/records.json").read_bytes())["screen"]
    count = 0
    for row in ng + h2:
        if not row.get("completed", True):
            continue
        values = row.get("ms", row.get("time_s"))
        assert len(values) == 20
        for j, x in enumerate(values):
            assert math.isclose(times[row["id"], j], x / (1000 if "ms" in row else 1), rel_tol=1e-13)
            count += 1
    assert count == 1940
    print("Verified all 1940 timing records for 97 completed gas cases.", flush=True)


def main():
    if not __debug__:
        raise SystemExit("Run without the -O option.")
    if not (S6 / "records/screen.json").is_file():
        raise SystemExit("Usage: python3 verify.py /path/to/comparison-S6/Table_S6")
    for line in (ROOT / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split("  ", 1)
        assert hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == digest, name
    for line in (ROOT / "inputs.sha256").read_text().splitlines():
        digest, name = line.split("  ", 1)
        assert hashlib.sha256((S6 / name).read_bytes()).hexdigest() == digest, name
    check_reference("ng", "ng/data/pressures.csv.gz")
    check_reference("h2", "h2/pressures_pa.csv.gz")
    check_times()
    with tempfile.TemporaryDirectory() as name:
        tmp = Path(name)
        comp = ROOT / "comparison"
        with (tmp / "paired.csv").open("wb") as f:
            run(comp, "compare_implicit.py", S6, output=f)
        same(comp / "implicit_comparison.csv", tmp / "paired.csv")
        run(comp, "pressure_curve.py", S6, tmp, output=subprocess.DEVNULL)
        for f in ("curve_points.csv", "curve_steps.csv"):
            same(comp / f, tmp / f)
        assert (tmp / "figure_S1.tex").read_text() == (comp / "figure_S1.tex").read_text()
        print("Reproduced 32 gas comparisons and the pressure-cost curves.", flush=True)
        for folder in ("event", "ng", "comparison"):
            shutil.copytree(ROOT / folder, tmp / folder)
        run(tmp / "event", "reproduce.py", output=subprocess.DEVNULL)
        same(tmp / "event/check.csv", ROOT / "event/decomposition.csv")
        run(tmp / "ng", "reproduce.py", output=subprocess.DEVNULL)
        results = tmp / "ng/results"
        for f in (ROOT / "ng/expected").glob("*.csv"):
            same(f, results / f.name)
        errors = {e["case"]: float(e["rms_plusminus_5min_pa"])
                  for e in table(results / "events_signed.csv")
                  if e["reference"] == "RK4" and e["align"] == "L"}
        for row in table(results / "selection.csv"):
            if (row["reference"] == "RK4" and row["criterion"] == "PM_P"
                    and row["tau_pct"] == "0.5" and row["rule"] in ("guarded", "raw")):
                print("NG", row["rule"], "PRC / compensated iMOC / Implicit FDM", flush=True)
                for m in ("prc", "yow", "box"):
                    case = row[m + "_case"]
                    print(case, "dt %.3f s, median %.3f ms, 44-sample RMS %.4f kPa" %
                          (float(row[m + "_dt_s"]), float(row[m + "_median_ms"]),
                           errors[case] / 1000), flush=True)
    run(ROOT / "h2", "reproduce.py")
    run(ROOT / "water", "replay.py")
    print("All reproducibility checks passed.")


if __name__ == "__main__":
    main()
