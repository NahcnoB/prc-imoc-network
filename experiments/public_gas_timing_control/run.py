"""Run the immutable timing plan only when competing numerical work has stopped."""
from pathlib import Path
import csv, datetime, hashlib, json, os, subprocess, time

D=Path(__file__).resolve().parent; R=D.parents[1]
OLD=R/'experiments/public_gas_mass_audit'
OUT=R/'results/public_gas_timing_control'
plan=json.loads((D/'timing_plan.json').read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(Path(plan['binary_path']))==plan['binary_sha256']
assert sha(OLD/'summary.json')==plan['summary_sha256']
for rel, expected in plan['input_sha256'].items():
    assert sha(OLD/'inputs'/rel)==expected, rel
for rel, expected in plan['source_sha256'].items():
    assert sha(OLD/'source'/rel)==expected, rel
assert sha(OLD/'matched_runner_original.cpp')==plan['benchmark_driver_sha256']
if OUT.exists() or (D/'timing_raw.csv').exists():
    raise RuntimeError('Refuse to overwrite timing data')
OUT.mkdir(parents=True)
env=os.environ.copy();env.update(plan['thread_environment'])
lookup={r['name']:r for r in plan['configs']}
def context(label):
    data={}
    for name,cmd in [('processes',['ps','-axo','pid,pcpu,comm']),('load',['uptime'])]:
        data[name]=subprocess.run(cmd,capture_output=True,text=True).stdout
    (D/f'context_{label}.json').write_text(json.dumps(data,indent=2)+'\n')
def run(name,dest):
    c=lookup[name]
    cmd=[plan['binary_path'],'--case',str(OLD/'inputs'/c['fluid']),
         '--method',c['method'],'--dt',format(c['dt'],'.17g'),
         '--duration',format(plan['duration_s'],'.17g'),'--output',str(dest)]
    result=subprocess.run(cmd,text=True,capture_output=True,env=env)
    if result.returncode: raise RuntimeError(f'{name}: {result.stderr}')
    (dest/'stdout.txt').write_text(result.stdout)
    (dest/'stderr.txt').write_text(result.stderr)
    assert sha(dest/'nodes.csv')==c['baseline_nodes_sha256'],name
    meta=json.loads((dest/'run.json').read_text())
    assert meta['dt_s']==c['dt'] and meta['duration_s']==plan['duration_s']
    assert meta['method']==c['method'] and meta['samples']==1441
    row=next(csv.DictReader((dest/'timing.csv').open()))
    assert int(row['steps'])==c['steps'],name
    return row
context('before')
started=time.time()
for c in plan['configs']:
    run(c['name'],OUT/('warmup_'+c['name']))
rows=[]
for block,order in enumerate(plan['orders']):
    for pos,name in enumerate(order):
        row=run(name,OUT/f'block_{block:02d}'/name)
        rows.append(dict(block=block,position=pos,name=name,**row))
    with (D/'timing_raw.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    if block==14:
        context('midpoint')
    print('block',block+1,'/',plan['blocks'],'elapsed',round(time.time()-started,1),flush=True)
context('after')
assert sha(Path(plan['binary_path']))==plan['binary_sha256']
(D/'completion.json').write_text(json.dumps(dict(
    completed_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
    measured_runs=len(rows),warmups=len(plan['configs']),
    all_output_histories_byte_identical=True,
    binary_sha256=plan['binary_sha256'],
    total_session_seconds_not_the_integration_metric=time.time()-started),indent=2)+'\n')
