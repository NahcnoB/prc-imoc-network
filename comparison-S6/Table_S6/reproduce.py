#!/usr/bin/env python3
"""Regenerate Table S6 from the records. No simulator is called."""
import argparse
import csv
import gzip
from hashlib import sha256
from itertools import groupby
import json
from math import fsum, isclose, sqrt
from pathlib import Path
from statistics import median, quantiles
import sys

ROOT = Path(__file__).resolve().parent
FIELDS = ('gas condition prc_cfl comp_cfl prc_ms comp_ms q1 paired_median q3 '
          'prc_rms_kpa prc_max_kpa comp_rms_kpa comp_max_kpa prc_faster_count').split()
GASES = ('ng', 'h2')
METHODS = ('prc', 'yow')
LADDER = [.5, .75, 1, 1.25, 1.5, 2, 3, 4, 6, 8, 10, 12, 16, 24, 32, 48, 64]


def check(ok, label):
    if not ok:
        raise ValueError('Failed check for ' + str(label))


def same(a, b, label):
    check(isclose(float(a), float(b), rel_tol=1e-11, abs_tol=1e-10), (label, a, b))


def rows(path):
    with (ROOT / path).open(encoding='utf-8', newline='') as f:
        yield from csv.DictReader(f)


def observations(name):
    if name == 'pipes':
        yield from rows('records/pipes.csv')
    else:
        for gas in GASES:
            path = ROOT / 'records' / ('pressures_'+gas+'.csv.gz')
            with gzip.open(path, 'rt', encoding='utf-8', newline='') as f:
                yield from csv.DictReader(f)


def load(path):
    return json.loads((ROOT / path).read_text(encoding='utf-8'))


def norms(errors):
    return sqrt(fsum(x*x for x in errors)/len(errors)), max(map(abs, errors))


def case(r):
    return r['id'].replace('_yow_', '_comp_')


def audit(data, records, times):
    """Check the public extracts and recalculate pressure and mass diagnostics."""
    prov = load('records/provenance.json')
    for path, digest in prov['unchanged_files_sha256'].items():
        check(sha256((ROOT/path).read_bytes()).hexdigest() == digest, path)
    check(len(records) == 114 and len(times) == 109*21, 'full campaign')
    for r in records:
        check(r['binary_sha256'] == prov['original_sha256']['runner executable']
              and r['plan_sha256'] == prov['original_sha256']['network plan'], r['id'])
    for b in range(-1, 20):
        group = [r for r in times if r['block'] == b]
        check([r['order'] for r in group] == list(range(109)), b)
        check({r['id'] for r in group} == {r['id'] for r in records if r['success']}, b)
    success = {k for k in data if data[k]['success']}
    check(len(success) == 63 and len(data) == 68, 'coverage')
    timer = [r for r in times if case(r) in data]
    extract = list(rows('timing.csv'))
    check(len(timer) == len(extract) == 63*21, 'paired timings')
    for r, x in zip(timer, extract):
        check((case(r), r['block'], r['order'], r['integration_s']*1000, r['output_identity'])
              == (x['case'], int(x['block']), int(x['order']), float(x['integration_ms']),
                  bool(int(x['output_identity']))), x)
    params = load('reference_parameters.json')
    ref, den = {}, {}
    for gas in GASES:
        ref[gas] = v = {(round(float(x['time_s']), 6), x['node_id']): float(x['pressure_pa'])
                        for x in rows('reference/'+gas+'/nodes.csv') if x['node_id'] in ('2','3','4','5')}
        check(len(v) == 1441*4, gas)
        den[gas] = norms([p-v[0,j] for (t,j),p in v.items()])[0]
    screen = list(rows('screen.csv'))
    check(len(screen) == 68 and {x['case'] for x in screen} == set(data), 'screen extract')
    for x in screen:
        key = x['case']
        r = data[key]
        gas = r['fluid']
        check((x['gas'], x['method'], int(x['completed']), float(x['CFL']), float(x['step_s']))
              == (gas, {'prc':'PRC','yow':'compensated iMOC'}[r['method']], int(r['success']),
                  r['cfl'], r['dt_s']), key)
        same(r['dt_s'], r['cfl']*5000/params['speeds_m_s'][gas], key)
        if not r['success']:
            check(r['returncode'] == 1 and 'endpoint linearized residual' in r['message'], key)
            continue
        t = r['timing']
        s = params['reference_sensitivity'][gas]
        for field in ('steps', 'unknowns'):
            same(x[field], t[field], key)
        same(x['D_p_Pa'], den[gas], key)
        same(r['excursion_pa'], den[gas], key)
        for short, name, allowance in [('rms','rms',s['rms_sensitivity_pa']),
                                       ('max','maximum',s['maximum_sensitivity_pa_rounded_up'])]:
            raw, align = r['pressure'][name], t['output_interp_'+short+'_pa']
            for part, value in [('raw',raw), ('ref',allowance), ('alignment',align)]:
                same(x[short+'_'+part+'_Pa'], value, key)
            guarded = 100*(raw+allowance+align)/den[gas]
            same(x[short+'_guarded_pct'], guarded, key)
            same(r['pressure_guarded_percent'][name], guarded, key)
        same(x['global_pct'], 100*t['trap_global_kg']/t['mass0_kg'], key)
        same(x['global_pct'], t['trap_global_pct'], key)
        same(x['pipe_pct'], t['trap_pipe_pct'], key)
    for name in ('pressures', 'pipes'):
        seen = set()
        for k, group in groupby(observations(name), lambda x:x['case']):
            check(k in success and k not in seen, k)
            seen.add(k)
            r = data[k]
            t = r['timing']
            if name == 'pipes':
                group = list(group)
                check(len(group) == 5 and len({x['pipe_id'] for x in group}) == 5, k)
                same(fsum(float(x['initial_mass_kg']) for x in group), t['mass0_kg'], k)
                for x in group:
                    same(100*float(x['max_trap_residual_kg'])/float(x['initial_mass_kg']),
                         x['max_trap_pct'], k)
                same(max(float(x['max_trap_pct']) for x in group), t['trap_pipe_pct'], k)
                continue
            v = ref[r['fluid']]
            p = {(int(x['time_s']), x['node_id']):(float(x['linear_pa']),float(x['quadratic_pa']))
                 for x in group}
            check(p.keys() == v.keys(), k)
            raw = norms([p[i][0]-v[i] for i in v])
            align = norms([a-b for a,b in p.values()])
            for j, field in enumerate(['rms','maximum']):
                same(raw[j], r['pressure'][field], k)
                same(align[j], t['output_interp_'+['rms','max'][j]+'_pa'], k)
        check(seen == success, name)


def passes(r, condition):
    if not r['success']:
        return False
    if condition == 'CFL1':
        return r['cfl'] == 1
    err, t = r['pressure_guarded_percent'], r['timing']
    return (err['rms'] <= .5 and err['maximum'] <= 2
            and (condition == 'P' or t['trap_global_pct'] <= .1)
            and (condition != 'PM_P' or t['trap_pipe_pct'] <= .1))


def compute(directory, frozen):
    records = load(directory/'screen.json')
    times = load(directory/'timing_records.json')
    data = {case(r):r for r in records if r['k'] == 2 and r['method'] in METHODS}
    if frozen:
        audit(data, records, times)
    samples = {}
    for k, r in data.items():
        a = sorted((x['block'], x['integration_s']*1000) for x in times if x['id'] == r['id']
                   and x['output_identity'] and x['integration_s'] > 0)
        check([b for b,_ in a] == (list(range(-1,20)) if r['success'] else []), k)
        samples[k] = [ms for b,ms in a if b >= 0]
    for gas in GASES:
        for condition in ('CFL1', 'P', 'PM_G', 'PM_P'):
            pair = []
            for m in METHODS:
                group = [r for r in data.values() if r['fluid'] == gas and r['method'] == m]
                check(sorted(r['cfl'] for r in group) == LADDER, (gas,m))
                pair.append(min((r for r in group if passes(r,condition)),
                                key=lambda r:median(samples[case(r)])))
            a,b = [samples[case(r)] for r in pair]
            ratios = [y/x for x,y in zip(a,b)]
            yield [gas,condition,*[r['cfl'] for r in pair],median(a),median(b),
                   *quantiles(ratios, n=4, method='inclusive'),
                   *[r['pressure'][e]/1000 for r in pair for e in ('rms','maximum')],
                   sum(x > 1 for x in ratios)]


def sensitivity(result):
    """Use only historical repeat blocks for the fixed pressure-only winners."""
    meta = load('records/sensitivity_P.json')
    source = list(rows('records/sensitivity_P.csv'))
    check(len(source) == 4*21, 'sensitivity size')
    check(meta['runner_sha256'] == load('records/provenance.json')['original_sha256']['runner executable'],
          'sensitivity executable')
    expected = {v[0]:v[1:] for v in meta['paired_compensated_imoc_over_prc']}
    out = []
    for gas, condition, x, y, *_ in result:
        if condition != 'P':
            continue
        ids = (f'{gas}_prc_k2_C{x:g}', f'{gas}_yow_k2_C{y:g}')
        pair = []
        for key in ids:
            obs = sorted((int(r['block']), float(r['integration_s'])) for r in source
                         if r['id'] == key and r['output_identity'] == 'True'
                         and float(r['integration_s']) > 0)
            check([b for b,_ in obs] == list(range(-1,20)), ('sensitivity',key))
            pair.append([v for b,v in obs if b >= 0])
        a,b = pair
        stats = quantiles([j/i for i,j in zip(a,b)], n=4, method='inclusive')
        for value, ref in zip(stats,expected[gas]):
            same(value,ref,('sensitivity',gas))
        out.append([gas,'P',x,y,median(a)*1000,median(b)*1000,*stats])
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--csv', action='store_true', help='write full precision CSV to stdout')
    parser.add_argument('--new-runs', action='store_true', help='use separate fresh campaign output')
    parser.add_argument('--sensitivity', action='store_true',
                        help='show separate historical timing repeat for fixed P winners only')
    args = parser.parse_args()
    if args.sensitivity and args.new_runs:
        parser.error('The P sensitivity records apply only to the historical campaign.')
    if not args.new_runs:
        for line in (ROOT/'SHA256SUMS').read_text(encoding='utf-8').splitlines():
            digest, path = line.split('  ',1)
            check(sha256((ROOT/path).read_bytes()).hexdigest() == digest, path)
    result = list(compute(Path('new_runs' if args.new_runs else 'records'), not args.new_runs))
    if not args.new_runs:
        expected = list(rows('summary.csv'))
        check(len(expected) == len(result) == 8, 'summary size')
        for ref, row in zip(expected, result):
            check(list(ref.keys()) == FIELDS and list(ref.values())[:2] == row[:2], row[:2])
            for field, value in zip(FIELDS[2:], row[2:]):
                same(value, ref[field], (row[:2],field))
    fields = FIELDS
    if not args.new_runs:
        repeated = sensitivity(result)
        if args.sensitivity:
            result, fields = repeated, FIELDS[:9]
    if args.csv:
        csv.writer(sys.stdout, lineterminator='\n').writerows([fields]+result)
    else:
        if args.sensitivity:
            print('Separate historical timing repeat for fixed P winners only')
        print('Gas   Criterion    CFL pair      Time pair (ms)    Ratio [Q1, Q3]')
        for g,c,x,y,a,b,q,m,h,*_ in result:
            print(f'{g.upper():<6}{c:<13}{x:g} / {y:g}'.ljust(33)
                  + f'{a:.3g} / {b:.3g}'.ljust(18) + f'{m:.3f} [{q:.3f}, {h:.3f}]')


if __name__ == '__main__':
    main()
