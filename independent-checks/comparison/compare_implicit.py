#!/usr/bin/env python3
"""Reconstruct paired integration times from the public 5 km network records."""
# SPDX-License-Identifier: MIT
import argparse
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path
from statistics import median, quantiles
import sys

HASHES = {
    'records/provenance.json': '4c6057025614ab9782a9b1a9a813c096c66e96684bbe3cc38bb062ea58e28eb6',
    'records/screen.json': '172be26ed2dc840ed17c10a6b0810993daeec9e052b6e1d9d93be8db1de1a681',
    'records/timing_records.json': 'dbc3b96d1da7eca5b244a86f8c80587c4883be31e2aee9ff837bcea318e4fe1a',
    'reference_parameters.json': 'd9c51c2e5541025bb2ca3198c8372848dca0de04bb6e693233e740c2c8041a74',
    'summary.csv': '3b8409f38f94234b0444bb96a52982e269e1432d2723663f6370c46b827d9f3b',
}
GASES = ('ng', 'h2')
METHODS = {'prc': 'PRC', 'box': 'Implicit FDM', 'yow': 'compensated iMOC'}
CFLS = (.5, .75, 1, 1.25, 1.5, 2, 3, 4, 6, 8, 10, 12, 16, 24, 32, 48, 64)
CONDITIONS = ('CFL1', 'P', 'PM_G', 'PM_P')


def require(test, message):
    if not test:
        raise ValueError(message)


def close(a, b):
    require(math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-12), (a, b))


def read_records(root):
    for path, digest in HASHES.items():
        require(hashlib.sha256((root / path).read_bytes()).hexdigest() == digest, path)
    hashes = json.loads((root / 'records/provenance.json').read_bytes())['original_sha256']
    screen = json.loads((root / 'records/screen.json').read_bytes())
    timings = json.loads((root / 'records/timing_records.json').read_bytes())
    ref = json.loads((root / 'reference_parameters.json').read_bytes())
    for row in screen:
        require(row['binary_sha256'] == hashes['runner executable'], row['id'])
        require(row['plan_sha256'] == hashes['network plan'], row['id'])
    complete = {r['id'] for r in screen if r['success']}
    require(len(screen) == 114 and len(complete) == 109, 'campaign size')
    times = {}
    for block in range(-1, 20):
        subset = [t for t in timings if t['block'] == block]
        require(len(subset) == 109 and {t['id'] for t in subset} == complete, block)
        require({t['order'] for t in subset} == set(range(109)), block)
        for t in subset:
            require(t['output_identity'] and t['integration_s'] > 0, t['id'])
            if block >= 0:
                times.setdefault(t['id'], []).append(t['integration_s'])
    require(len(timings) == 21 * 109, 'incomplete timing data')

    grid = [r for r in screen if r['k'] == 2]
    keys = {(r['fluid'], r['method'], r['cfl']) for r in grid}
    require(len(grid) == 102 and keys == set(itertools.product(GASES, METHODS, CFLS)), 'grid')
    cases = [r for r in grid if r['success']]
    require(len(cases) == 97, '5 km screen')
    for r in cases:
        gas, t = r['fluid'], r['timing']
        close(r['dt_s'], r['cfl'] * 5000 / ref['speeds_m_s'][gas])
        close(t['trap_global_pct'], 100 * t['trap_global_kg'] / t['mass0_kg'])
        allowance = ref['reference_sensitivity'][gas]
        for norm, short, key in [('rms', 'rms', 'rms_sensitivity_pa'),
                                 ('maximum', 'max', 'maximum_sensitivity_pa_rounded_up')]:
            raw = r['pressure'][norm]
            guarded = raw + allowance[key] + t['output_interp_' + short + '_pa']
            close(r['pressure_percent'][norm], 100 * raw / r['excursion_pa'])
            close(r['pressure_guarded_percent'][norm], 100 * guarded / r['excursion_pa'])
        r['times'] = times[r['id']]
        r['ms'] = 1000 * median(r['times'])
    return cases


def passes(r, condition, rule):
    if condition == 'CFL1':
        return r['cfl'] == 1
    p = r['pressure_guarded_percent' if rule == 'guarded' else 'pressure_percent']
    return (p['rms'] <= .5 and p['maximum'] <= 2
            and (condition == 'P' or r['timing']['trap_global_pct'] <= .1)
            and (condition != 'PM_P' or r['timing']['trap_pipe_pct'] <= .1))


def compare(cases, method, rule, gas, condition):
    out = dict(comparator=METHODS[method], rule=rule, gas=gas, condition=condition)
    pair = []
    for name, solver in [('prc_', 'prc'), ('comp_', method)]:
        pool = [r for r in cases if r['fluid'] == gas and r['method'] == solver
                and passes(r, condition, rule)]
        r = min(pool, key=lambda c: c['ms'])
        pair.append(r['times'])
        out[name + 'eligible'] = len(pool)
        for field in ('cfl', 'dt_s', 'ms'):
            out[name + field] = r[field]
        out[name + 'steps'] = int(r['timing']['steps'])
        out[name + 'us_per_step'] = 1000 * r['ms'] / r['timing']['steps']
        for key, label in [('rms', 'rms'), ('maximum', 'max')]:
            out[name + label + '_kpa'] = r['pressure'][key] / 1000
            out[name + label + '_pct'] = r['pressure_percent'][key]
            out[name + label + '_guarded_pct'] = r['pressure_guarded_percent'][key]
        for key in ('output_interp_rms_pa', 'output_interp_max_pa', 'trap_global_pct', 'trap_pipe_pct'):
            out[name + key] = r['timing'][key]
    ratios = [b / a for a, b in zip(*pair)]
    out['blocks'] = len(ratios)
    out['q1'], out['paired_median'], out['q3'] = quantiles(ratios, method='inclusive')
    out['prc_faster_count'] = sum(ratio > 1 for ratio in ratios)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path, help='Path to the original Table_S6 directory')
    root = parser.parse_args().root
    cases = read_records(root)
    rows = [compare(cases, *choice) for choice in itertools.product(
        ('box', 'yow'), ('guarded', 'raw'), GASES, CONDITIONS)]
    # Cross-check the published pairs only after computing every selection.
    original = {(r['gas'], r['condition']): r for r in rows
                if r['comparator'] == METHODS['yow'] and r['rule'] == 'guarded'}
    with (root / 'summary.csv').open(newline='', encoding='utf-8') as file:
        for line in csv.DictReader(file):
            r = original.pop((line.pop('gas'), line.pop('condition')))
            for key, value in line.items():
                close(r[key], float(value))
    require(not original, 'summary coverage')
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)


if __name__ == '__main__':
    main()
