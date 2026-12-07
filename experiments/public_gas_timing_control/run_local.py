"""Repeat the same timing plan with output writes confined to local scratch.

Only run after root confirms the numerical-work window is available. Every
warm-up and measured history is retained. Cloud artifacts are copied only after
the timing session and context snapshots have finished.
"""
from pathlib import Path
import csv, datetime, hashlib, json, os, shutil, subprocess, tarfile, tempfile, time

D=Path(__file__).resolve().parent;R=D.parents[1]
OLD=R/'experiments/public_gas_mass_audit'
DEST=D/'local_output_session'
plan=json.loads((DEST/'timing_plan.json').read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
if (DEST/'completion.json').exists():raise RuntimeError('Refuse to overwrite completed local session')
assert sha(Path(plan['binary_path']))==plan['binary_sha256']
assert sha(OLD/'summary.json')==plan['summary_sha256']
local=Path(tempfile.mkdtemp(prefix='prc_imoc_timing_20261207_'))
binary=local/'runner_original';shutil.copy2(plan['binary_path'],binary)
shutil.copytree(OLD/'inputs',local/'inputs')
assert sha(binary)==plan['binary_sha256']
for rel,expected in plan['input_sha256'].items():
    assert sha(local/'inputs'/rel)==expected,rel
out=local/'runs';out.mkdir()
env=os.environ.copy();env.update(plan['thread_environment'])
lookup={r['name']:r for r in plan['configs']}
def context(label):
    data={}
    for name,cmd in [('processes',['ps','-axo','pid,pcpu,comm']),('load',['uptime'])]:
        data[name]=subprocess.run(cmd,capture_output=True,text=True).stdout
    (local/f'context_{label}.json').write_text(json.dumps(data,indent=2)+'\n')
def run(name,dest):
    c=lookup[name]
    cmd=[str(binary),'--case',str(local/'inputs'/c['fluid']),
         '--method',c['method'],'--dt',format(c['dt'],'.17g'),
         '--duration',format(plan['duration_s'],'.17g'),'--output',str(dest)]
    result=subprocess.run(cmd,text=True,capture_output=True,env=env)
    if result.returncode:raise RuntimeError(f'{name}: {result.stderr}')
    (dest/'stdout.txt').write_text(result.stdout);(dest/'stderr.txt').write_text(result.stderr)
    assert sha(dest/'nodes.csv')==c['baseline_nodes_sha256'],name
    meta=json.loads((dest/'run.json').read_text())
    assert meta['dt_s']==c['dt'] and meta['duration_s']==plan['duration_s']
    assert meta['method']==c['method'] and meta['samples']==1441
    row=next(csv.DictReader((dest/'timing.csv').open()))
    assert int(row['steps'])==c['steps'],name
    return row
context('before');started=time.time()
print('Local scratch:',local,flush=True)
for c in plan['configs']:run(c['name'],out/('warmup_'+c['name']))
rows=[]
for block,order in enumerate(plan['orders']):
    for pos,name in enumerate(order):
        row=run(name,out/f'block_{block:02d}'/name)
        rows.append(dict(block=block,position=pos,name=name,**row))
    with (local/'timing_raw.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    if block==14:context('midpoint')
    print('local block',block+1,'/',plan['blocks'],'elapsed',round(time.time()-started,1),flush=True)
context('after')
assert sha(binary)==plan['binary_sha256']==sha(Path(plan['binary_path']))
completion=dict(completed_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                measured_runs=len(rows),warmups=len(plan['configs']),
                all_output_histories_byte_identical=True,
                raw_output_root=str(out),binary_sha256=plan['binary_sha256'],
                total_session_seconds_not_the_integration_metric=time.time()-started,
                cloud_write_policy='No CloudDocs artifact writes during warm-ups or timing; compact artifacts and raw archive copied after final process/load context.')
# No numerical timers are active past this point.
archive=R/'results/public_gas_timing_control_local_runs.tar.gz'
if archive.exists():raise RuntimeError('Refuse to overwrite raw archive')
with tarfile.open(archive,'w:gz') as tf:tf.add(out,arcname='runs')
completion['raw_archive_path']=str(archive)
completion['raw_archive_sha256']=sha(archive)
for name in ['timing_raw.csv','context_before.json','context_midpoint.json','context_after.json']:
    shutil.copy2(local/name,DEST/name)
(DEST/'completion.json').write_text(json.dumps(completion,indent=2)+'\n')
print('Finished; compact records and full raw archive preserved.',flush=True)
