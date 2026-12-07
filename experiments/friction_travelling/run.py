"""Registered travelling-wave refinement; elapsed values are NOT timings."""
from pathlib import Path
import argparse, concurrent.futures, hashlib, json, os, subprocess, time

D = Path(__file__).resolve().parent
ROOT = D.parent.parent
TABLE = D.parent / 'friction_diagnostics/harness/ng_eos.csv'
BASE = ROOT / 'results/friction_travelling'
PLAN = {
    'date': '2026-12-07', 'purpose': 'R2.9 travelling-wave control in the existing C++ PRC kernel',
    'N': '10*m', 'grids_m': [16, 32, 64, 128, 256, 512],
    'epsilon_kg_s': [0, 25, 150], 'cfl': 2, 'end_tau': 8,
    'primary_tau': [0.5, 1, 2.1, 4.3, 6.5, 7.7], 'dense_tau': '0.1,0.2,...,8',
    'p_initial': '5e6 + 1e6*sin(2*pi*x/1000) Pa',
    'M_initial': '(A*1e6/c0)*sin(2*pi*x/1000) kg/s',
    'geometry': {'length_m': 1000, 'diameter_m': 0.5, 'periodic_self_loop': True},
    'EOS': 'affine rho(p), matched to archived NG HEOS rho and drho/dp at 5MPa and 283.15K',
    'source': '0.01*M*sqrt(M*M+epsilon*epsilon)/(2*D*A*rho(p)); gravity off',
    'method': 'PC-PRC, exactly two property stages, original PRC spatial equations and source quadrature',
    'norms': 'separate pressure and mass-flow RMS and maximum over exact shared nodes; per-time and pooled',
    'scope': 'joint space/time self-convergence, not LTE, not a proof or full real-gas network test; epsilon>0 changes the PDE',
    'invariance': 'new initializer with zero flow-wave factor vs archived standing eps0 m16',
    'runtime': 'concurrent accuracy runs with diagnostic output; no performance interpretation'
}

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def one(eps, m, factor=1, name=None):
    name = name or f'eps{eps}_m{m}'
    out = BASE / name
    out.mkdir(parents=True, exist_ok=True)
    exe = D / 'build' / f'runner_eps{eps}'
    cmd = [str(exe), '--topology', 'periodic', '--eos', 'linear', '--mode', 'pc',
           '--fluid', 'ng', '--m', str(m), '--cfl', '2', '--friction', '0.01',
           '--initial-M', '0', '--initial-amplitude', '1000000',
           '--flow-wave-factor', str(factor), '--end-tau', '8',
           '--output-tau', '0.5,1,2.1,4.3,6.5,7.7', '--sample-every', '0.1',
           '--table', str(TABLE), '--out', str(out)]
    recipe = {'command': cmd, 'binary_sha256': sha(exe), 'table_sha256': sha(TABLE),
              'plan_sha256': sha(D / 'plan.json')}
    if (out / 'done.json').exists():
        old = json.loads((out / 'done.json').read_text())
        assert old['recipe'] == recipe, ('stale completed run', name)
        return old
    start = time.monotonic()
    env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
               VECLIB_MAXIMUM_THREADS='1', MKL_NUM_THREADS='1')
    with (out / 'stdout.txt').open('w') as so, (out / 'stderr.txt').open('w') as se:
        run = subprocess.run(cmd, env=env, stdout=so, stderr=se)
    if run.returncode:
        raise RuntimeError(f'{name}: {(out / "stderr.txt").read_text()}')
    meta = json.loads((out / 'run.json').read_text())
    assert meta['steps'] == 40*m
    assert meta['total_property_stages'] == 2*meta['steps']
    assert meta['max_property_stages'] == 2
    assert abs(meta['max_dt_s'] / meta['min_dt_s'] - 1) < 1e-9
    (out / 'actual_source.json').write_text(json.dumps({
        'epsilon_kg_s': eps, 'wave_factor': factor, 'plan': PLAN,
        'important': 'run.json inherited source label is generic; this file defines the actual source and initial flow.'
    }, indent=2) + '\n')
    record = {'name': name, 'recipe': recipe, 'elapsed_with_output_s': time.monotonic()-start,
              'exit_code': run.returncode, 'steps': meta['steps'],
              'fields_sha256': sha(out / 'fields.csv')}
    (out / 'done.json').write_text(json.dumps(record, indent=2) + '\n')
    print(name, round(record['elapsed_with_output_s'], 2), 's (accuracy run)', flush=True)
    return record

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--workers', type=int, default=2)
    args = parser.parse_args()
    plan = D / 'plan.json'
    if plan.exists():
        assert json.loads(plan.read_text()) == PLAN
    else:
        plan.write_text(json.dumps(PLAN, indent=2) + '\n')
    check = one(0, 16, 0, 'standing_invariance_m16')
    # Verify the initialization extension leaves the existing standing run intact.
    import numpy as np
    old = np.genfromtxt(ROOT / 'results/friction_regularization/eps0_m16/fields.csv',
                        delimiter=',', names=True, dtype=None, encoding='utf8')
    new = np.genfromtxt(BASE / 'standing_invariance_m16/fields.csv',
                        delimiter=',', names=True, dtype=None, encoding='utf8')
    assert len(old) == len(new)
    assert np.max(np.abs(old['tau']-new['tau'])) < 1e-12
    delta = {k: float(np.max(np.abs(old[k]-new[k]))) for k in ['p_pa', 'm_kg_s']}
    assert delta['p_pa'] < 1e-6 and delta['m_kg_s'] < 1e-8, delta
    (D / 'initialization_invariance.json').write_text(json.dumps(delta, indent=2)+'\n')
    records = [check]
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(one, eps, m) for m in PLAN['grids_m'] for eps in PLAN['epsilon_kg_s']]
        for future in concurrent.futures.as_completed(futures):
            records.append(future.result())
            (D / 'execution.json').write_text(json.dumps(sorted(records,key=lambda r:r['name']),indent=2)+'\n')
    print('ALL ACCURACY RUNS COMPLETE', flush=True)

if __name__ == '__main__':
    main()
