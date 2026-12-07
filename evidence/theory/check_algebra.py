#!/usr/bin/env python3
"""Independent finite-dimensional sanity checks; no production solver imports.

These checks corroborate identities and sufficient conditions. They do not
establish nonlinear convergence or replace the accompanying proof.
"""
import json
import math
import random
from pathlib import Path


def inverse(a):
    n = len(a)
    b = [row[:] + [float(i == j) for j in range(n)] for i, row in enumerate(a)]
    for k in range(n):
        pivot = max(range(k, n), key=lambda i: abs(b[i][k]))
        b[k], b[pivot] = b[pivot], b[k]
        q = b[k][k]
        assert abs(q) > 1e-15
        b[k] = [x / q for x in b[k]]
        for i in range(n):
            if i != k:
                q = b[i][k]
                b[i] = [x - q * y for x, y in zip(b[i], b[k])]
    return [row[n:] for row in b]


def stage_check(n, alpha_scale, with_source):
    # Two pressure boundaries, two ideal junctions, parallel paths and a loop.
    specs = [(0, 2, 1.0, 0.8), (2, 3, 1.3, 1.2),
             (2, 3, 0.9, 0.7), (3, 1, 1.1, 1.0), (2, 1, 1.4, 0.9)]
    dt = alpha_scale / n
    links = []
    count = 4
    for pipe, (s, t, length, beta) in enumerate(specs):
        nodes = [s] + list(range(count, count + n - 1)) + [t]
        count += n - 1
        dx = length / n
        for j in range(n):
            chi = 1.0 + 0.2 * math.sin((j + 0.5) / n * math.pi + pipe)
            k = beta * (dt / dx + dx * chi / dt) / 2
            ell = beta * (dt / dx - dx * chi / dt) / 2
            alpha = dt / (dx * math.sqrt(chi))
            links.append((nodes[j], nodes[j + 1], k, ell, alpha, pipe))
    a = [[0.0] * count for _ in range(count)]
    gaps = []
    for s, t, k, ell, alpha, pipe in links:
        gaps.append(k - abs(ell))
        for i, j in [(s, t), (t, s)]:
            # Source cancels in ordinary interior pressure rows. At a physical
            # junction, mean-value derivatives produce D(k-Gp), -D ell.
            gp = 0.5 * dt * 0.02 * math.cos(pipe + i) if with_source and i < 4 else 0.0
            gr = 1.0 + 0.5 * dt * (0.3 + pipe / 10) if with_source and i < 4 else 1.0
            a[i][i] += (k - gp) / gr
            a[i][j] -= ell / gr
    # Exact pressure boundary errors are zero; eliminate vertices 0 and 1.
    a = [row[2:] for row in a[2:]]
    margins = [row[i] - sum(abs(x) for j, x in enumerate(row) if j != i)
               for i, row in enumerate(a)]
    assert min(margins) > 0
    inv = inverse(a)
    invnorm = max(sum(abs(x) for x in row) for row in inv)
    bound = 1 / min(margins)
    assert invnorm <= bound * (1 + 1e-11)
    return dict(n_per_pipe=n, nominal_alpha=alpha_scale, source=with_source,
                unknowns=len(a), min_alpha=min(x[4] for x in links),
                max_alpha=max(x[4] for x in links), min_segment_gap=min(gaps),
                min_row_margin=min(margins), inverse_inf_norm=invnorm,
                diagonal_dominance_bound=bound, bound_ratio=invnorm / bound)


def energy_check(dt):
    rng = random.Random(20261207)
    specs = [(3, 1.1, 1.0, 0.7), (5, 0.9, 1.4, 1.2), (7, 1.3, 0.8, 0.9)]
    shared_y = rng.uniform(-1, 1)
    port_v = [rng.uniform(-1, 1), rng.uniform(-1, 1)]
    port_v.append(-sum(port_v))
    ap, dp, cross, ip, deriv = 0.0, 0.0, 0.0, 0.0, 0.0
    lplus, lminus = 0.0, 0.0
    exact_ip_from_cells = 0.0
    h = max(length / n for n, length, _, _ in specs)
    for e, (n, length, c, beta) in enumerate(specs):
        dx, a = length / n, beta / c**2
        y = [shared_y] + [rng.uniform(-1, 1) for _ in range(n - 1)] + [0.0]
        v = [port_v[e]] + [rng.uniform(-1, 1) for _ in range(n)]
        for j in range(n):
            ay, av = (y[j] + y[j + 1]) / 2, (v[j] + v[j + 1]) / 2
            dy, dv = (y[j + 1] - y[j]) / dx, (v[j + 1] - v[j]) / dx
            d1, d2 = dv / a, beta * dy
            ap += dx * (a * ay**2 + av**2 / beta)
            dp += dx * (a * d1**2 + d2**2 / beta)
            cross += dx * (a * ay * d1 + av * d2 / beta)
            lplus += dx * (a * (ay + dt * d1 / 2)**2 + (av + dt * d2 / 2)**2 / beta)
            lminus += dx * (a * (ay - dt * d1 / 2)**2 + (av - dt * d2 / 2)**2 / beta)
            ip += dx / 3 * (a * (y[j]**2 + y[j]*y[j+1] + y[j+1]**2)
                           + (v[j]**2 + v[j]*v[j+1] + v[j+1]**2) / beta)
            exact_ip_from_cells += dx * (a * ay**2 + av**2 / beta
                                         + dx**2 / 12 * (a * dy**2 + dv**2 / beta))
            deriv += dx * (a * dy**2 + dv**2 / beta)
    pnorm = ap + dt**2 * dp / 4
    defect = max(abs(lplus - pnorm), abs(lminus - pnorm)) / max(1.0, pnorm)
    cmin = min(s[2] for s in specs)
    assert defect < 1e-13
    assert abs(ip - exact_ip_from_cells) < 1e-13
    assert ip <= ap + h**2 / (12*cmin**2) * dp + 1e-13
    assert deriv <= dp / cmin**2 + 1e-13
    return dict(dt=dt, cross_term=cross, energy_relative_defect=defect,
                interpolant_identity_defect=abs(ip - exact_ip_from_cells),
                interpolant_bound_slack=ap + h**2 / (12*cmin**2) * dp - ip,
                derivative_bound_slack=dp / cmin**2 - deriv)


results = {
    "scope": "Independent algebra checks only; no production solver or simulations.",
    "energy": [energy_check(dt) for dt in [1e-6, 0.1, 1.0, 100.0]],
    "stage": [stage_check(n, alpha, source) for n in [4, 8, 16]
              for alpha in [0.25, 1.0, 4.0] for source in [False, True]],
}
out = Path(__file__).with_name("algebra_results.json")
out.write_text(json.dumps(results, indent=2) + "\n")
print(json.dumps({"energy_checks": len(results["energy"]),
                  "stage_checks": len(results["stage"]),
                  "max_energy_relative_defect": max(r["energy_relative_defect"] for r in results["energy"]),
                  "max_inverse_bound_ratio": max(r["bound_ratio"] for r in results["stage"]),
                  "output": str(out)}, indent=2))
