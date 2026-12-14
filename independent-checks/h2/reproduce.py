"""Re-score hydrogen pressure histories. Requires only Python 3.8+."""
import csv
import hashlib, gzip
import json
import math
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent
METHODS = ("prc", "yow", "box")  # original PRC, compensated iMOC, Implicit FDM
N = 4 * 1441

def check(ok, message):
    if not ok:
        raise ValueError(message)

def diff(a, b):
    return [x - y for x, y in zip(a, b)]

def rms(y):
    return math.sqrt(math.fsum(t * t for t in y) / len(y))

def peak(y):
    return max(map(abs, y))

def read_data():
    for line in (ROOT / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split("  ")
        check(hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == digest,
              "SHA256 mismatch for " + name)
    meta = json.loads((ROOT / "records.json").read_text())
    with gzip.open(ROOT / "pressures_pa.csv.gz", "rt", newline="") as f:
        rows = csv.reader(f)
        head = next(rows)
        p = {k: [] for k in head[2:]}
        for j, row in enumerate(rows):
            check(len(row) == len(head) and int(row[0]) == (j // 4) * 60
                  and int(row[1]) == j % 4 + 2, "Unexpected time/node index")
            for key, x in zip(p, row[2:]):
                p[key].append(float(x))
    check(all(len(y) == N for y in p.values()), "Incomplete time series")
    return p, meta

def screen(pressure, meta, reference, den, baseline):
    candidates = []
    for r in meta["screen"]:
        if not r["completed"]:
            continue
        i = r["id"]
        d = diff(pressure[i], reference)
        align = pressure[i + "_dQ"]
        er = 100 * (rms(d) + rms(align) + meta["ref_rms_allowance_pa"]) / den
        em = 100 * (peak(d) + peak(align) + meta["ref_max_allowance_pa"]) / den
        if baseline:
            old = r["gts_guarded_pct"]
            check(abs(er - old["rms"]) < 1e-8 and abs(em - old["maximum"]) < 1e-8,
                  "Archived pressure check failed for " + i)
        check(len(r["time_s"]) == 20, "Incomplete timing records")
        candidates.append(dict(r, method=i.split("_")[1], rms_pct=er, max_pct=em,
                               ms=1000 * median(r["time_s"])))
    check(len(candidates) == 48 and len(meta["screen"]) == 51, "Campaign coverage")
    return candidates

def select(candidates, tau, mode="PM_P"):
    """PM_P requires both pressure norms, global balance and pipewise balance."""
    chosen = []
    for m in METHODS:
        ok = [x for x in candidates
              if x["method"] == m and x["rms_pct"] <= tau and x["max_pct"] <= 4 * tau
              and (mode == "P" or x["global_pct"] <= 0.1)
              and (mode != "PM_P" or x["pipe_pct"] <= 0.1)]
        chosen.append(min(ok, key=lambda x: x["ms"]))
    ratios = [median(t1 / t0 for t1, t0 in zip(y["time_s"], chosen[0]["time_s"]))
              for y in chosen[1:]]
    return chosen, ratios

def main():
    p, meta = read_data()
    c, m, f = p["G125"], p["G0625"], p["G03125"]
    q = math.log2(rms(diff(c, m)) / rms(diff(m, f)))
    ext = [x + (x - y) / (2**q - 1) for x, y in zip(f, m)]
    den = rms([x - f[i % 4] for i, x in enumerate(f)])
    print(f"Observations {len(f)}    q {q:.8f}    fixed scale {den:.6f} Pa")
    print(f"RMS difference between RK4 and extrapolation {rms(diff(p['RK4'], ext)):.4f} Pa")
    print("All triples: PRC / compensated iMOC / Implicit FDM. Time ratios: iMOC and FDM to PRC.")
    for k, ref in enumerate((f, ext, p["RK4"])):
        name = ["GasTranSim", "Extrapolated", "RK4"][k]
        values = screen(p, meta, ref, den, k == 0)
        c12 = next(x for x in values if x["id"] == "h2_yow_k2_C12")
        fine_error = rms(diff(p["PRC250"], ref))
        print(f"\n{name}: fine PRC RMS {fine_error:.5f} Pa")
        print(f"5 km compensated iMOC at CFL 12 with allowances, RMS {c12['rms_pct']:.6f}%"
              f", maximum {c12['max_pct']:.6f}%")
        check(abs(fine_error - (220.42451, 12.56637, 11.99965)[k]) < 0.0001,
              "Fine PRC diagnostic")
        check(abs(c12["max_pct"] - (1.252645, 1.191050, 1.190887)[k]) < 1e-5,
              "CFL 12 diagnostic")
        for mode, expected in [("P", [3, 48, 16]), ("PM_G", [2, 48, 12])]:
            chosen, _ = select(values, 0.50, mode)
            check([x["cfl"] for x in chosen] == expected, "Unexpected " + mode + " selection")
        for tau in (0.30, 0.50):
            winners, ratios = select(values, tau)
            cfl = [x["cfl"] for x in winners]
            expected = [1.25, 48 if tau > .3 else (4 if k == 0 else 12), 4]
            check(cfl == expected, "Unexpected PM_P selection")
            ms = " / ".join(f"{x['ms']:.3f}" for x in winners)
            print(f"PM_P {tau:.2f}% RMS, {4*tau:.2f}% maximum: CFL {cfl}, ms {ms},"
                  f" paired ratios {ratios[0]:.3f} / {ratios[1]:.3f}")
    print("\nAll checks passed.")

if __name__ == "__main__":
    main()

