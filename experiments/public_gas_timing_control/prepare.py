"""Freeze the six configurations and randomized order before measuring them."""
from pathlib import Path
import datetime, hashlib, json, random, subprocess

D = Path(__file__).resolve().parent
R = D.parents[1]
OLD = R / 'experiments/public_gas_mass_audit'
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
names = ['ng_prc', 'ng_prc_local_dt18', 'ng_moc',
         'h2_prc', 'h2_prc_local_dt6', 'h2_moc']
source = {r['name']: r for r in json.loads((OLD/'summary.json').read_text())['rows']}
fields = ['name', 'fluid', 'method', 'dt', 'steps', 'last_step',
          'pressure_rms_pct', 'pressure_max_pct', 'global_initial_pct',
          'worst_pipe_initial_pct', 'pass_pressure', 'pass_pressure_sensitivity',
          'pass_global_mass', 'pass_local_mass']
configs = []
for name in names:
    row = {k: source[name][k] for k in fields}
    row['selection'] = ('MOC common comparator' if row['method']=='moc' else
                        'additional pipewise gate' if '_local_' in name else
                        'original whole-network gate')
    row['baseline_nodes_sha256'] = sha(R/'results/public_gas_mass_audit'/name/'nodes.csv')
    assert row['pass_pressure'] and row['pass_pressure_sensitivity'] and row['pass_global_mass']
    assert row['pass_local_mass'] == (row['method']=='moc' or '_local_' in name)
    configs.append(row)
seed = 2026120702
rng = random.Random(seed)
orders = []
for block in range(30):
    order = list(names)
    rng.shuffle(order)
    orders.append(order)
oldplan = json.loads((OLD/'plan.json').read_text())
for rel, expected in oldplan['input_sha256'].items():
    assert sha(OLD/'inputs'/rel) == expected, rel
plan = dict(
    created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
    scope='Same-session controlled re-timing of six already selected configurations, not a new optimization or change of tolerances.',
    duration_s=86400, mesh='Existing public 8-node, 5-km reach mesh',
    pressure_gate='RMS <= 0.5% and maximum <= 2% of the unchanged pressure-excursion reference normalization',
    mass_gates=dict(global_pm='max_t abs(sum_e R_e(t)) / sum_e m_e(0) <= 0.001',
                    pipewise='max_e max_t abs(R_e(t)) / m_e(0) <= 0.001'),
    configs=configs, blocks=30, warmups_per_config=1, seed=seed, orders=orders,
    binary_path=str(OLD/'runner_original'), binary_sha256=sha(OLD/'runner_original'),
    source_and_input_manifest=str(OLD/'plan.json'), source_and_input_manifest_sha256=sha(OLD/'plan.json'),
    summary_sha256=sha(OLD/'summary.json'),
    input_sha256=oldplan['input_sha256'],
    source_sha256=oldplan['source_sha256'],
    benchmark_driver_sha256=sha(OLD/'matched_runner_original.cpp'),
    compiler=(OLD/'compiler.txt').read_text(),
    flags='-O3 -DNDEBUG -std=c++17 -DEIGEN_DONT_PARALLELIZE',
    thread_environment={k:'1' for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS']},
    timing_scope='Original integration timer, unchanged every-step residual checks and in-memory native node recording included; additional pipewise observer, input parsing, initialization, output-time alignment and disk writes excluded.',
    end_time_policy='Original solver policy, including shortened final steps; exact dt passed with 17 significant digits.',
    statistics='All 30 complete randomized blocks retained; median, inclusive IQR, min/max, within-block MOC/PRC and local/global PRC time ratios, CPU-time ratios and seconds per accepted step; no deletion or post-hoc selection.',
    start_rule='Run only after root confirms that competing numerical work has stopped. Capture process/load context before and after; ordinary OS activity is not controlled.',
)
dest=D/'timing_plan.json'
if dest.exists():
    raise RuntimeError('Refuse to overwrite a predeclared plan')
dest.write_text(json.dumps(plan,indent=2)+'\n')
hardware={}
for key in ['hw.model','hw.memsize','hw.physicalcpu','hw.logicalcpu','machdep.cpu.brand_string']:
    q=subprocess.run(['sysctl','-n',key],capture_output=True,text=True)
    hardware[key]=q.stdout.strip() if q.returncode==0 else 'unavailable'
hardware['os']=subprocess.run(['sw_vers'],capture_output=True,text=True).stdout
(D/'hardware.json').write_text(json.dumps(hardware,indent=2)+'\n')
print('Prepared',len(configs),'configurations;',len(orders),'blocks. No solver run performed.')
