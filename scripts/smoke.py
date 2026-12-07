#!/usr/bin/env python3
"""Synthetic linear-EOS smoke check; Python standard library only."""
from pathlib import Path
import argparse, csv, hashlib, json, math, os, platform, subprocess

ROOT = Path(__file__).resolve().parents[1]

def require(condition, message):
    if not condition:
        raise RuntimeError(message)

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', default='build/smoke')
    args = parser.parse_args()
    relout = Path(args.out)
    require(not relout.is_absolute() and '..' not in relout.parts,
            'Output must be a relative path inside this package')
    out = ROOT / relout
    require(not out.exists(), 'Output exists; choose a new --out directory to prevent stale reuse')
    require((ROOT/'build/network_runner').is_file(), 'First run: sh scripts/build.sh')
    out.mkdir(parents=True)
    table = relout/'synthetic_linear_eos.csv'
    # Constant c and susceptibility; density is NOT constant.
    # This analytic synthetic input uses no external material-property database.
    with (ROOT/table).open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['pressure_pa', 'density_kg_m3'])
        for pressure in range(1000000, 10000001, 500000):
            writer.writerow([pressure, format(pressure/(400.0**2), '.17g')])
    commands, cases, fields = [], [], {}
    for topology, pipe_count, node_count in [('star', 3, 4), ('loop', 6, 6)]:
        for mode in ['pc', 'prc']:
            name = topology+'_'+mode
            case_rel = relout/name
            command = ['./build/network_runner', '--out', case_rel.as_posix(),
                '--table', table.as_posix(), '--fluid', 'ng', '--topology', topology,
                '--friction', '0', '--cfl', '1', '--m', '1', '--mode', mode,
                '--end-tau', '4', '--output-tau', '2,4']
            (ROOT/case_rel).mkdir()
            result = subprocess.run(command, cwd=ROOT, capture_output=True, text=True)
            (ROOT/case_rel/'stdout.txt').write_text(result.stdout)
            (ROOT/case_rel/'stderr.txt').write_text(result.stderr)
            require(result.returncode == 0, name+' solver failed; see case stderr.txt')
            commands.append(command)
            case = ROOT/case_rel
            meta = json.loads((case/'run.json').read_text())
            audit = json.loads((case/'mass_audit_check.json').read_text())
            require(meta['steps'] == 40, name+' unexpected step count')
            require(meta['snapshot_count_including_initial'] == 3, name+' snapshots missing')
            require(abs(meta['c0_m_s']-400.0) < 1e-8, name+' wrong synthetic wave speed')
            require(meta['darcy_friction'] == 0, name+' friction enabled')
            require(meta['max_boundary_error_pa'] < 1e-5, name+' boundary residual too large')
            require(meta['max_junction_balance_kg_s'] < 1e-7, name+' junction residual too large')
            require(audit['max_global_step_crosscheck_kg'] < 1e-8, name+' mass audit mismatch')
            require(audit['max_source_step_crosscheck_kg'] < 1e-8, name+' source audit mismatch')
            if mode == 'pc':
                require(meta['total_property_stages'] == 80 and meta['max_property_stages'] == 2,
                        name+' does not use two PC stages per step')
            with (case/'pipes.csv').open() as f:
                require(len(list(csv.DictReader(f))) == pipe_count, name+' wrong pipe count')
            with (case/'nodes.csv').open() as f:
                require(len({r['node'] for r in csv.DictReader(f)}) == node_count, name+' wrong node count')
            with (case/'fields.csv').open() as f:
                rows = list(csv.DictReader(f))
            require(len(rows) == (99 if topology=='star' else 198), name+' field grid count mismatch')
            for csvfile in case.glob('*.csv'):
                with csvfile.open() as f:
                    for row in csv.DictReader(f):
                        for value in row.values():
                            try:
                                number = float(value)
                            except ValueError:
                                continue
                            require(math.isfinite(number), name+' non-finite numeric output')
            require(max(abs(float(r['p_pa'])-5e6) for r in rows) > 1000,
                    name+' pulse did not produce a nontrivial response')
            fields[name] = rows
            cases.append({'case': name, 'steps': meta['steps'],
                'total_property_stages': meta['total_property_stages'],
                'max_boundary_error_pa': meta['max_boundary_error_pa'],
                'max_junction_balance_kg_s': meta['max_junction_balance_kg_s'],
                'max_global_step_crosscheck_kg': audit['max_global_step_crosscheck_kg'],
                'elapsed_with_output_s': meta['elapsed_with_output_s']})
    differences = []
    for topology in ['star', 'loop']:
        pc, prc = fields[topology+'_pc'], fields[topology+'_prc']
        require(len(pc) == len(prc), topology+' state count mismatch')
        p_error = m_error = 0.0
        for a, b in zip(pc, prc):
            require(all(a[key] == b[key] for key in ['tau', 'pipe', 'index']), topology+' output alignment mismatch')
            p_error = max(p_error, abs(float(a['p_pa'])-float(b['p_pa'])))
            m_error = max(m_error, abs(float(a['m_kg_s'])-float(b['m_kg_s'])))
        require(p_error < 1e-5 and m_error < 1e-7, topology+' constant-property PC/PRC consistency failed')
        differences.append({'topology': topology, 'max_pressure_difference_pa': p_error,
                            'max_mass_flow_difference_kg_s': m_error})
    summary = {'status': 'passed', 'scope': 'four synthetic constant-susceptibility frictionless smoke runs',
        'not_claimed': ['full paper reproduction', 'nonlinear real-gas validation', 'convergence order', 'runtime speedup'],
        'environment': {'system': platform.system(), 'release': platform.release(), 'machine': platform.machine(),
                        'python': platform.python_version()},
        'synthetic_eos': {'formula': 'rho=p/c^2', 'c_m_s': 400, 'pressure_range_pa': [1000000,10000000],
                          'spacing_pa': 500000, 'sha256': hashlib.sha256((ROOT/table).read_bytes()).hexdigest()},
        'commands': commands, 'cases': cases, 'pc_prc_comparison': differences,
        'tolerances': {'boundary_pa': 1e-5, 'junction_kg_s': 1e-7, 'audit_crosscheck_kg': 1e-8,
                       'pc_prc_pressure_pa': 1e-5, 'pc_prc_mass_flow_kg_s': 1e-7},
        'tolerance_basis': 'loose floating-point smoke thresholds for this linear case; not a physical uncertainty estimate'}
    (out/'summary.json').write_text(json.dumps(summary, indent=2)+'\n')
    print('PASS: synthetic star/loop, PC/PRC; see '+(relout/'summary.json').as_posix())

if __name__ == '__main__':
    main()
