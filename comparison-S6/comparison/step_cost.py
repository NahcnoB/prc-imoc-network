"""Decompose the paired PM_P timing ratios using the two recorded searches."""

import argparse
import csv
from math import isclose, isfinite
from pathlib import Path
from statistics import median, quantiles

HERE = Path(__file__).resolve().parent


def read(folder, name):
    with (folder / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def check(test, message):
    if not test:
        raise ValueError(message)


def times(rows, field, multiplier=1.0):
    ordered = sorted(rows, key=lambda row: int(row["block"]))
    check([int(r["block"]) for r in ordered] == list(range(20)), "Expected blocks 0 to 19")
    ms = [float(r[field]) * multiplier for r in ordered]
    check(all(isfinite(t) and t > 0 for t in ms), "Invalid wall time")
    return ms


def report(label, prc, imoc):
    dt_p, n_p, p = prc
    dt_i, n_i, i = imoc
    ratios = [b / a for a, b in zip(p, i)]
    cost = median((b / n_i) / (a / n_p) for a, b in zip(p, i))
    q1, ratio, q3 = quantiles(ratios, n=4, method="inclusive")
    check(isclose(cost / (n_p / n_i), ratio), "Inconsistent decomposition")
    print(f"{label} PM_P")
    print(f"  Nominal step (s)      {dt_p:.6f} / {dt_i:.6f}")
    print(f"  Steps                 {n_p} / {n_i}")
    print(f"  Run time (ms)         {median(p):.3f} / {median(i):.3f}")
    print(f"  Mean time/step (us)   {1000*median(p)/n_p:.3f} / {1000*median(i)/n_i:.3f}")
    print(f"  PRC/iMOC step count   {n_p / n_i:.6f}")
    print(f"  iMOC/PRC time/step    {cost:.6f}")
    print(f"  iMOC/PRC run time     {ratio:.3f} [{q1:.3f}, {q3:.3f}]")
    print(f"  Blocks favouring PRC  {sum(v > 1 for v in ratios)}/20")
    return ratio


def s5():
    folder = HERE / "S5"
    screen = read(folder, "screen_summary.csv")
    timing = read(folder, "timing_raw.csv")
    chosen, = [r for r in read(folder, "selected_comparison.csv")
               if r["fluid"] == "ng" and r["criterion"] == "pipewise"]

    def select(method):
        candidates = [r for r in screen if r["fluid"] == "ng" and r["method"] == method]
        winner = max((r for r in candidates if r["pass_pipewise"] == "True"),
                     key=lambda r: float(r["dt_s"]))
        dt, steps = float(winner["dt_s"]), int(float(winner["steps"]))
        check(dt == float(chosen[method + "_dt_s"]), "S5 step mismatch")
        runs = [r for r in timing if r["name"] == winner["name"]]
        check(all(r["succeeded"] == r["output_identical"] == "True"
                  and float(r["steps"]) == steps and float(r["dt_s"]) == dt for r in runs),
              "Inconsistent S5 run")
        ms = times(runs, "integration_s", 1000)
        check(isclose(median(ms), float(chosen[method + "_time_s"]) * 1000), "S5 time mismatch")
        return dt, steps, ms

    prc, imoc = select("prc"), select("yow")
    report("S5 NG", prc, imoc)
    reverse = median(a / b for a, b in zip(prc[2], imoc[2]))
    check(isclose(reverse, float(chosen["prc_over_yow_median"])), "S5 reverse ratio mismatch")
    upper = min((r for r in screen if r["fluid"] == "ng" and r["method"] == "yow"
                 and float(r["dt_s"]) > imoc[0]), key=lambda r: float(r["dt_s"]))
    dt, error = float(upper["dt_s"]), float(upper["inflated_max_pct"])
    check(dt == 155.625 and error > 2 and upper["pass_sensitive_pressure"] == "False"
          and upper["pass_pipewise"] == "False", "Unexpected S5 bracket")
    print(f"  Next iMOC step tested above {imoc[0]:.5f} s in S5 (ordered by size)")
    print(f"  {dt:g} s fails with guarded maximum pressure error {error:.6f}% > 2%")


def s6(folder, gas):
    screen = read(folder, "screen.csv")
    timing = read(folder, "timing.csv")
    chosen, = [r for r in read(folder, "summary.csv")
               if r["gas"] == gas and r["condition"] == "PM_P"]

    def select(method, prefix):
        candidates = [r for r in screen if r["gas"] == gas and r["method"] == method]
        check(len(candidates) == 17, "Unexpected S6 search size")
        passing = []
        for r in candidates:
            if r["completed"] != "1":
                continue
            if any(float(r[col]) > limit for col, limit in (
                    ("rms_guarded_pct", 0.5), ("max_guarded_pct", 2.0),
                    ("global_pct", 0.1), ("pipe_pct", 0.1))):
                continue
            runs = [t for t in timing if t["case"] == r["case"] and int(t["block"]) >= 0]
            check(all(t["output_identity"] == "1" for t in runs), "S6 output mismatch")
            passing.append((r, times(runs, "integration_ms")))
        winner, ms = min(passing, key=lambda item: median(item[1]))
        check(float(winner["CFL"]) == float(chosen[prefix + "_cfl"])
              and isclose(median(ms), float(chosen[prefix + "_ms"])), "S6 winner mismatch")
        return float(winner["step_s"]), int(winner["steps"]), ms

    ratio = report("S6 " + gas.upper(), select("PRC", "prc"), select("compensated iMOC", "comp"))
    check(isclose(ratio, float(chosen["paired_median"])), "S6 ratio mismatch")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--s6", type=Path, default=HERE.parent / "Table_S6",
                        help="Location of the Table_S6 folder")
    args = parser.parse_args()
    print("Pairs list PRC first, then compensated iMOC. Brackets give the IQR.")
    s5()
    for fluid in ("ng", "h2"):
        s6(args.s6, fluid)
