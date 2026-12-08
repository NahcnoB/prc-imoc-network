"""Prespecified PRC/Yow iMOC comparison on the retained public gas cases.

Stages: prepare, screen, prepare-timing, timing, analyze.
Preparation must follow compilation. No campaign stage rebuilds a solver.
Existing evidence and all hydraulic production sources are preserved.
"""
from pathlib import Path
import argparse
import csv
import datetime
import hashlib
import json
import math
import os
import random
import shutil
import statistics
import subprocess
import tempfile
import time

D = Path(__file__).resolve().parent
R = D.parents[1]
E = Path(os.environ.get('PRC_YOW_EVIDENCE_ROOT', str(R / 'evidence/yow_comparison_reproduction'))).resolve()
B = R / 'experiments/public_gas_mass_audit'
RECORDED = R / 'evidence/yow_comparison_recorded'
THREAD_ENV = {k: '1' for k in (
    'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',
    'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS')}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def dump(path, data, exclusive=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(data, indent=2, allow_nan=False) + '\n'
    if exclusive:
        with path.open('x') as f:
            f.write(text)
    else:
        temporary = path.with_name(path.name + '.tmp')
        temporary.write_text(text)
        temporary.replace(path)


def write_csv(path, rows):
    if not rows:
        path.write_text('')
        return
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)


def context():
    out = {'captured_utc': now()}
    commands = [('load', ['uptime']), ('processes', ['ps', '-axo', 'pid,pcpu,comm']),
                ('system', ['sw_vers']),
                ('hardware', ['sysctl', '-n', 'hw.model', 'hw.memsize',
                              'hw.physicalcpu', 'hw.logicalcpu'])]
    for key, command in commands:
        try:
            q = subprocess.run(command, capture_output=True, text=True)
            out[key] = {'returncode': q.returncode, 'stdout': q.stdout,
                        'stderr': q.stderr}
        except OSError as exc:
            out[key] = {'error': str(exc)}
    return out


def verify_hashes(root, entries):
    for file, digest in entries.items():
        if sha(root / file) != digest:
            raise RuntimeError('Frozen file changed: ' + str(root / file))


def prepare():
    if (E / 'plan.json').exists():
        raise RuntimeError('Plan exists; choose a fresh PRC_YOW_EVIDENCE_ROOT.')
    p = json.loads((RECORDED / 'plan.json').read_text())
    # Base-release sanitation changed one provenance manifest, not physical input.
    for f, digest in list(p['input_sha256'].items()):
        actual = sha(B / 'inputs' / f)
        if actual != digest:
            if f != 'ng/conversion_manifest.json' or actual != 'e96cdd458bc5fa2221d8134190d1c8c7fe44a66a8d6dd5b9a0e42840a77c18f7':
                raise RuntimeError('Historical input differs: ' + f)
            p['input_sha256'][f] = actual
    # Require every base hydraulic source to match the historical experiment.
    for f, digest in p['source_sha256'].items():
        if 'public_gas_mass_audit/source/' in f and sha(R/f) != digest:
            raise RuntimeError('Base hydraulic source differs: ' + f)
    paths = [D/n for n in ('runner.cpp','yow.hpp','build.sh','campaign.py')]
    paths += [B/'source/src/gas.cpp', B/'source/src/gas_io.cpp']
    paths += sorted((B/'source/include').rglob('*.hpp'))
    p['historical_binary_sha256'] = p['binary_sha256']
    p['source_sha256'] = {str(q.relative_to(R)):sha(q) for q in paths}
    p['binary_sha256'] = sha(D/'runner')
    p['compiler'] = (D/'compiler.txt').read_text()
    p['created_utc'] = now()
    p['status'] = 'Portable reproduction; original search and acceptance protocol retained.'
    p['binary_policy'] = 'Current rebuilt binary frozen before screening; wall times are platform specific.'
    E.mkdir(parents=True,exist_ok=True)
    dump(E/'plan.json',p,exclusive=True)
    dump(E/'context_prepare.json',context(),exclusive=True)
    loadplan()
    print('Prepared eight symmetric searches; no solver run.',flush=True)


def loadplan():
    p=json.loads((E/'plan.json').read_text())
    if sha(D/'runner') != p['binary_sha256']:
        raise RuntimeError('Executable changed after plan freeze.')
    verify_hashes(R,p['source_sha256'])
    verify_hashes(B/'inputs',p['input_sha256'])
    for f,digest in p['reference_sha256'].items():
        if sha(B/'reference'/f/'nodes.csv') != digest:
            raise RuntimeError('Reference changed: ' + f)
    return p


def name(fluid, method, dt):
    return f'{fluid}_{method}_dt{dt:.17g}'.replace('.', 'p')


def nodes(path):
    out = {}
    with path.open() as f:
        for row in csv.DictReader(f):
            if row['node_id'] not in ['2', '3', '4', '5']:
                continue
            time_s = float(row['time_s'])
            key = (int(round(time_s)), row['node_id'])
            if abs(time_s - key[0]) > 1e-6 or key in out:
                raise ValueError('Noninteger or duplicate output time/node: ' + str(key))
            value = float(row['pressure_pa'])
            if not math.isfinite(value):
                raise ValueError('Nonfinite pressure: ' + str(key))
            out[key] = value
    return out


def parse_timing(row, method):
    """Permit only the explicitly inapplicable PRC/MOC Yow diagnostic as null."""
    t = {k: (v if k == 'method' else float(v)) for k, v in row.items()}
    if t['method'] != method:
        raise ValueError('Runner method identity mismatch')
    for key, value in list(t.items()):
        if isinstance(value, float) and not math.isfinite(value):
            if key == 'max_yow_mass_identity_kg' and method in ('prc', 'moc') and math.isnan(value):
                t[key] = None
            else:
                raise ValueError('Nonfinite timing or diagnostic value: ' + key)
    return t


def callrun(binary, inputs, fluid, method, dt, dest, duration, timeout_s):
    if dest.exists():
        raise RuntimeError('Refusing to overwrite run: ' + str(dest))
    command = [str(binary), '--case', str(inputs / fluid), '--output', str(dest),
               '--method', method, '--dt', format(dt, '.17g'), '--duration', str(duration)]
    start = now()
    try:
        q = subprocess.run(command, capture_output=True, text=True,
                           env={**os.environ, **THREAD_ENV}, timeout=timeout_s)
        result = dict(started_utc=start, completed_utc=now(), command=command,
                      returncode=q.returncode, succeeded=q.returncode == 0,
                      failure_reason='' if q.returncode == 0 else 'solver_nonzero_exit')
        stdout, stderr = q.stdout, q.stderr
    except subprocess.TimeoutExpired as exc:
        decode = lambda x: x.decode(errors='replace') if isinstance(x, bytes) else (x or '')
        stdout, stderr = decode(exc.stdout), decode(exc.stderr)
        result = dict(started_utc=start, completed_utc=now(), command=command,
                      returncode=None, succeeded=False, failure_reason='run_timeout')
    except OSError as exc:
        stdout, stderr = '', str(exc)
        result = dict(started_utc=start, completed_utc=now(), command=command,
                      returncode=None, succeeded=False, failure_reason='execution_error')
    dest.mkdir(parents=True, exist_ok=True)
    (dest / 'stdout.txt').write_text(stdout)
    (dest / 'stderr.txt').write_text(stderr)
    if result['succeeded']:
        try:
            result['timing'] = next(csv.DictReader((dest / 'timing.csv').open()))
            result['output_sha256'] = {f: sha(dest / f) for f in ['nodes.csv', 'pipes.csv']}
        except (OSError, StopIteration, ValueError) as exc:
            result.update(succeeded=False, failure_reason='missing_or_invalid_output', detail=str(exc))
    dump(dest / 'run_status.json', result, exclusive=True)
    return result


def search_bracket(spec, evaluate, policy, events):
    fluid, method, criterion = (spec[k] for k in ['fluid', 'method', 'criterion'])
    gate = 'pass_' + criterion
    lo, hi = spec['lower'], spec['upper']
    lower_halvings = upper_doublings = bisections = 0
    lo_row, hi_row = evaluate(fluid, method, lo), evaluate(fluid, method, hi)
    while not lo_row[gate] and lower_halvings < policy['max_lower_halvings']:
        lo *= .5
        lower_halvings += 1
        lo_row = evaluate(fluid, method, lo)
    while hi_row[gate] and upper_doublings < policy['max_upper_doublings'] and hi < policy['maximum_dt_s']:
        hi = min(2 * hi, policy['maximum_dt_s'])
        upper_doublings += 1
        hi_row = evaluate(fluid, method, hi)
    base = dict(**spec, lower_halvings=lower_halvings, upper_doublings=upper_doublings)
    if not lo_row[gate]:
        return dict(**base, status='no_lower_pass_within_expansion_budget',
                    bracket_pass_dt=None, bracket_fail_dt=hi if not hi_row[gate] else None,
                    relative_width=None, bisections=0)
    if hi_row[gate]:
        status = 'upper_cap_pass' if hi >= policy['maximum_dt_s'] else 'upper_expansion_budget_exhausted'
        return dict(**base, status=status, bracket_pass_dt=hi, bracket_fail_dt=None,
                    relative_width=None, bisections=0)
    while (hi - lo) / lo > policy['relative_width_target'] and bisections < policy['max_bisections']:
        mid = (lo + hi) / 2
        row = evaluate(fluid, method, mid)
        events.append(dict(search=f'{fluid}_{criterion}_{method}', iteration=bisections,
                           lower_before=lo, upper_before=hi, test=mid, passed=row[gate],
                           solver_succeeded=row.get('solver_succeeded', True),
                           failure_reason=row.get('failure_reason', '')))
        if row[gate]:
            lo = mid
        else:
            hi = mid
        bisections += 1
    width = (hi - lo) / lo
    return dict(**base, status='bracket_resolved' if width <= policy['relative_width_target']
                else 'bisection_budget_exhausted', bracket_pass_dt=lo, bracket_fail_dt=hi,
                relative_width=width, bisections=bisections)


def screen():
    p = loadplan()
    if (E / 'screen_complete.json').exists():
        raise RuntimeError('Screening already completed.')
    out = E / 'screen'
    out.mkdir(exist_ok=True)
    refs = {f: nodes(B / 'reference' / f / 'nodes.csv') for f in ['ng', 'h2']}
    denominators = {f: math.sqrt(math.fsum((v - a[(0, k[1])])**2 for k, v in a.items()) / len(a))
                    for f, a in refs.items()}
    rows, searches, events = {}, [], []
    threshold = p['thresholds']

    def evaluate(fluid, method, dt):
        n = name(fluid, method, dt)
        if n in rows:
            return rows[n]
        dest = out / n
        if dest.exists():
            if not (dest / 'run_status.json').exists():
                raise RuntimeError('Incomplete run folder retained; inspect before resuming: ' + str(dest))
            result = json.loads((dest / 'run_status.json').read_text())
            if result['succeeded']:
                verify_hashes(dest, result['output_sha256'])
        else:
            result = callrun(D / 'runner', B / 'inputs', fluid, method, dt, dest,
                             p['duration_s'], p['run_timeout_s'])
        r = dict(name=n, fluid=fluid, method=method, dt=dt,
                 solver_succeeded=result['succeeded'], failure_reason=result['failure_reason'],
                 pass_sensitive_pressure=False, pass_global_mass=False, pass_pipe_mass=False,
                 pass_global=False, pass_pipewise=False)
        if result['succeeded']:
            try:
                t = parse_timing(result['timing'], method)
                actual, reference = nodes(dest / 'nodes.csv'), refs[fluid]
                if actual.keys() != reference.keys():
                    raise ValueError('Output samples differ from reference samples')
                err = [actual[k] - reference[k] for k in reference]
                rms = math.sqrt(math.fsum(x*x for x in err) / len(err))
                maximum = max(map(abs, err))
                sensitivity, denominator = p['reference_sensitivity'][fluid], denominators[fluid]
                r.update(t, pressure_rms_pa=rms, pressure_max_pa=maximum,
                    reference_excursion_pa=denominator,
                    pressure_rms_pct=100*rms/denominator,
                    pressure_max_pct=100*maximum/denominator,
                    inflated_rms_pct=100*(rms + sensitivity['rms_sensitivity_pa'] + t['output_interp_rms_pa'])/denominator,
                    inflated_max_pct=100*(maximum + sensitivity['maximum_sensitivity_pa_rounded_up'] + t['output_interp_max_pa'])/denominator)
                r['pass_sensitive_pressure'] = (r['inflated_rms_pct'] <= threshold['pressure_rms_pct']
                    and r['inflated_max_pct'] <= threshold['pressure_max_pct'])
                r['pass_global_mass'] = r['trap_global_pct'] <= threshold['global_consistency_pct']
                r['pass_pipe_mass'] = r['trap_pipe_pct'] <= threshold['pipe_consistency_pct']
                r['pass_global'] = r['pass_sensitive_pressure'] and r['pass_global_mass']
                r['pass_pipewise'] = r['pass_global'] and r['pass_pipe_mass']
            except (ValueError, KeyError, OSError, ZeroDivisionError) as exc:
                r.update(solver_succeeded=False, failure_reason='invalid_diagnostic_output', detail=str(exc))
                for key in ['pass_sensitive_pressure', 'pass_global_mass', 'pass_pipe_mass', 'pass_global', 'pass_pipewise']:
                    r[key] = False
        rows[n] = r
        dump(E / 'screen_progress.json', dict(updated_utc=now(), rows=list(rows.values()), searches=searches, events=events))
        print(n, 'PASS G/P', r['pass_global'], r['pass_pipewise'],
              'reason', r['failure_reason'] or 'evaluated', flush=True)
        return r

    for spec in p['brackets']:
        searches.append(search_bracket(spec, evaluate, p['policy'], events))
    violations = []
    for search in searches:
        a = sorted((r for r in rows.values() if r['fluid'] == search['fluid'] and r['method'] == search['method']),
                   key=lambda r: r['dt'])
        gate = 'pass_' + search['criterion']
        local_violations = [dict(fluid=search['fluid'], method=search['method'], criterion=search['criterion'],
                                failed_dt=x['dt'], passed_larger_dt=y['dt'],
                                failure_reason=x['failure_reason'] or 'accuracy_or_consistency_gate')
                            for i, x in enumerate(a) if not x[gate] for y in a[i+1:] if y[gate]]
        violations.extend(local_violations)
        passing = [r for r in a if r[gate]]
        selected = max(passing, key=lambda r: r['dt']) if passing else None
        search.update(selected=selected['name'] if selected else None,
                      largest_observed_pass_dt=selected['dt'] if selected else None,
                      monotonicity_violations=local_violations,
                      claim_scope='largest observed passing candidate; local bracket only' if local_violations
                      else 'largest observed passing candidate within the finite prespecified search')
    result = dict(completed_utc=now(), denominators=denominators, rows=list(rows.values()),
                  searches=searches, events=events, monotonicity_violations=violations,
                  failed_solver_runs=[r['name'] for r in rows.values() if not r['solver_succeeded']])
    dump(E / 'screen_summary.json', result)
    write_csv(E / 'screen_summary.csv', list(rows.values()))
    loadplan()
    dump(E / 'screen_complete.json', dict(completed_utc=now(), runs=len(rows), searches=len(searches),
         selected_searches=sum(s['selected'] is not None for s in searches),
         failed_solver_runs=result['failed_solver_runs'], monotonicity_violations=violations,
         frozen_hashes_unchanged=True), exclusive=True)


def prepare_timing():
    p = loadplan()
    if (E / 'timing_plan.json').exists():
        raise RuntimeError('Timing selections already frozen.')
    if not (E / 'screen_complete.json').exists():
        raise RuntimeError('Complete screening before freezing timing.')
    s = json.loads((E / 'screen_summary.json').read_text())
    rows = {r['name']: r for r in s['rows']}
    configurations, selection = {}, {}
    for search in s['searches']:
        n = search['selected']
        selection[f"{search['fluid']}_{search['criterion']}_{search['method']}"] = n
        if n is not None:
            configurations[n] = {k: rows[n][k] for k in ['name', 'fluid', 'method', 'dt']}
    if not configurations:
        raise RuntimeError('No passing candidate in any search; no timing campaign is meaningful.')
    rng = random.Random(p['timing']['seed'])
    orders = []
    for _ in range(p['timing']['blocks']):
        order = list(configurations)
        rng.shuffle(order)
        orders.append(order)
    result = dict(created_utc=now(), configs=list(configurations.values()), selection=selection,
        blocks=p['timing']['blocks'], orders=orders, warmups=p['timing']['warmups'],
        binary_sha256=p['binary_sha256'], screen_sha256=sha(E / 'screen_summary.json'),
        scope=p['timing']['scope'], statistics=p['timing']['statistics'],
        monotonicity_violations=s['monotonicity_violations'],
        selection_scope='Largest verified passing candidates within the finite search; no universal optimum claim.')
    dump(E / 'timing_plan.json', result, exclusive=True)
    print('Timing frozen:', len(configurations), 'configurations,', len(configurations)*result['blocks'],
          'measurements plus warmups.', flush=True)


def timing():
    source_plan = loadplan()
    p = json.loads((E / 'timing_plan.json').read_text())
    if (E / 'timing_complete.json').exists():
        raise RuntimeError('Timing already completed.')
    if (E / 'timing_scratch.json').exists():
        raise RuntimeError('A timing attempt is already retained. Inspect it; do not silently restart or replace blocks.')
    if sha(E / 'screen_summary.json') != p['screen_sha256']:
        raise RuntimeError('Screening changed after timing selections were frozen.')
    local = Path(tempfile.mkdtemp(prefix='prc_yow_20261208_'))
    shutil.copy2(D / 'runner', local / 'runner')
    shutil.copytree(B / 'inputs', local / 'inputs')
    out = local / 'runs'
    out.mkdir()
    dump(E / 'timing_scratch.json', dict(root=str(local), created_utc=now()), exclusive=True)
    configurations = {c['name']: c for c in p['configs']}
    before, rows, warmups = context(), [], []
    start = time.monotonic()

    def run(n, tag):
        c = configurations[n]
        dest = out / f'{tag}_{n}'
        result = callrun(local / 'runner', local / 'inputs', c['fluid'], c['method'], c['dt'], dest,
                         source_plan['duration_s'], source_plan['run_timeout_s'])
        identical = (result['succeeded'] and all(sha(dest/f) == sha(E/'screen'/n/f)
                                                for f in ['nodes.csv', 'pipes.csv']))
        r = dict(name=n, succeeded=result['succeeded'], output_identical=identical,
                 failure_reason=result['failure_reason'])
        if result['succeeded']:
            r.update(result['timing'])
            if not identical:
                r['failure_reason'] = 'output_identity_failure'
        return r

    for n in configurations:
        warmups.append(run(n, 'warmup'))
    for block, order in enumerate(p['orders']):
        for slot, n in enumerate(order):
            rows.append(dict(block=block, order_index=slot, **run(n, f'b{block:02d}')))
        write_csv(local / 'timing_raw.csv', rows)
        print('Timing block', block+1, '/', p['blocks'], '; elapsed', round(time.monotonic()-start, 1), 's', flush=True)
    after, elapsed = context(), time.monotonic()-start
    shutil.copytree(out, E / 'timing_runs')
    shutil.copy2(local / 'timing_raw.csv', E / 'timing_raw.csv')
    dump(E / 'timing_warmups.json', warmups, exclusive=True)
    dump(E / 'timing_context_before.json', before, exclusive=True)
    dump(E / 'timing_context_after.json', after, exclusive=True)
    loadplan()
    dump(E / 'timing_complete.json', dict(completed_utc=now(), measured_runs=len(rows), blocks=p['blocks'],
         warmups=len(warmups), elapsed_session_s=elapsed,
         all_runs_succeeded=all(r['succeeded'] for r in rows+warmups),
         all_node_and_pipe_outputs_identical=all(r['output_identical'] for r in rows+warmups),
         binary_sha256=sha(D/'runner'), scratch_root=str(local)), exclusive=True)


def distribution(values):
    values = sorted(values)
    def quantile(q):
        i = (len(values)-1)*q
        lo, hi = math.floor(i), math.ceil(i)
        return values[lo] + (i-lo)*(values[hi]-values[lo])
    return dict(median=statistics.median(values), q1=quantile(.25), q3=quantile(.75),
                minimum=min(values), maximum=max(values))


def analyze():
    loadplan()
    p = json.loads((E / 'timing_plan.json').read_text())
    complete = json.loads((E / 'timing_complete.json').read_text())
    raw = list(csv.DictReader((E / 'timing_raw.csv').open()))
    if len(raw) != p['blocks']*len(p['configs']):
        raise RuntimeError('Incomplete timing records.')
    by = {}
    for r in raw:
        by.setdefault(r['name'], {})[int(r['block'])] = r
    warmups = {r['name']: r for r in json.loads((E/'timing_warmups.json').read_text())}
    config_stats, pairs = {}, []
    fields = ['integration_s', 'cpu_s', 'init_s', 'assembly_s', 'factor_s', 'linear_s', 'audit_s']
    for n, blocks in by.items():
        valid = (len(blocks) == p['blocks'] and warmups[n]['succeeded'] and warmups[n]['output_identical']
                 and all(r['succeeded'] == 'True' and r['output_identical'] == 'True' for r in blocks.values()))
        config_stats[n] = dict(valid_complete_blocks=valid)
        if valid:
            config_stats[n]['statistics'] = {f: distribution([float(v[f]) for v in blocks.values()])
                                            for f in fields if all(v.get(f, '') != '' for v in blocks.values())}
    for fluid in ['ng', 'h2']:
        for criterion in ['global', 'pipewise']:
            yn = p['selection'][f'{fluid}_{criterion}_yow']
            pn = p['selection'][f'{fluid}_{criterion}_prc']
            pair = dict(fluid=fluid, criterion=criterion, yow=yn, prc=pn)
            valid = (yn is not None and pn is not None and config_stats[yn]['valid_complete_blocks']
                     and config_stats[pn]['valid_complete_blocks'])
            pair['valid_comparison'] = valid
            if valid:
                ratios = [float(by[yn][i]['integration_s'])/float(by[pn][i]['integration_s'])
                          for i in range(p['blocks'])]
                pair.update(paired_ratios=ratios, ratio=distribution(ratios),
                            interpretation='Yow/PRC time ratio; above one favours PRC.')
            else:
                pair['reason'] = 'No passing selection or incomplete/failed/nonidentical timing records.'
            pairs.append(pair)
    result = dict(completed_utc=now(), configs=config_stats, pairs=pairs, blocks=p['blocks'],
                  measured_runs=len(raw), all_outputs_identical=complete['all_node_and_pipe_outputs_identical'],
                  monotonicity_violations=p['monotonicity_violations'])
    dump(E / 'timing_summary.json', result)
    for pair in pairs:
        print(pair['fluid'], pair['criterion'], pair.get('ratio', pair.get('reason')), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=['prepare', 'screen', 'prepare-timing', 'timing', 'analyze'])
    args = parser.parse_args()
    globals()[args.stage.replace('-', '_')]()
