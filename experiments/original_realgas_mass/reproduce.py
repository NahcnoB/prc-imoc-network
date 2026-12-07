#!/usr/bin/env python3
"""Original PRC real-gas loop mass audit; fixed source/solver, not a timing test."""
from pathlib import Path
import csv, hashlib, itertools, json, math, subprocess

ROOT=Path(__file__).resolve().parents[2]
TASK=Path(__file__).resolve().parent
OUT=ROOT/'results/original_realgas_mass'
EV=ROOT/'evidence/original_realgas_mass'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def run(fluid,cfl,m):
    name=f'{fluid}_loop_f0.01_cfl{cfl:g}_m{m}'
    out=OUT/name
    args=[str(ROOT/'build/original_realgas_mass'),'--out',str(out),
          '--table',str(ROOT/'experiments/pc_network/harness'/f'{fluid}_eos.csv'),
          '--fluid',fluid,'--topology','loop','--friction','0.01','--cfl',str(cfl),'--m',str(m),'--mode','prc']
    sources=[TASK/'network_runner.cpp',TASK/'mass_audit.hpp',TASK/'build.sh',Path(__file__),
             ROOT/'experiments/pc_network/harness'/f'{fluid}_eos.csv']
    sources+=list((ROOT/'experiments/pc_network/solver').rglob('*.cpp'))
    sources+=list((ROOT/'experiments/pc_network/solver').rglob('*.hpp'))
    manifest={'sources':{str(p.relative_to(ROOT)):sha(p) for p in sorted(sources)},'args':args}
    if (out/'run.json').exists():
        assert json.loads((out/'input_manifest.json').read_text())==manifest,'Stale run; preserve old outputs and use new output directory'
    else:
        out.mkdir(parents=True,exist_ok=True)
        proc=subprocess.run(args,capture_output=True,text=True)
        (out/'stdout.txt').write_text(proc.stdout);(out/'stderr.txt').write_text(proc.stderr)
        if proc.returncode:raise RuntimeError(proc.stderr)
        (out/'input_manifest.json').write_text(json.dumps(manifest,indent=2))
    check=json.loads((out/'mass_audit_check.json').read_text())
    assert max(check.values())<1e-8,(name,check)
    print(name,flush=True)

def summarize(folder,method):
    with (folder/'pipe_mass_summary.csv').open() as f: pipes={r['pipe']:r for r in csv.DictReader(f)}
    per={key:dict(change=0.,lo=0.,hi=0.,R=0.,Rmax=0.,source=0.,density=0.,unequal=0.,throughput=0.) for key in pipes}
    global_max=0.;absolute_max=0.;global_lo=0.;global_hi=0.;time=None
    def close_step():
        nonlocal global_max,absolute_max,global_lo,global_hi
        global_max=max(global_max,abs(sum(p['R'] for p in per.values())))
        absolute_max=max(absolute_max,sum(abs(p['R']) for p in per.values()))
        mass_change=sum(p['change'] for p in per.values())
        global_lo=min(global_lo,mass_change);global_hi=max(global_hi,mass_change)
    with (folder/'mass_history.csv').open() as f:
        for row in csv.DictReader(f):
            t=float(row['time_s'])
            if time is not None and t!=time:close_step()
            p=per[row['pipe']];time=t
            p['change']+=float(row['mass_increment_kg']);p['lo']=min(p['lo'],p['change']);p['hi']=max(p['hi'],p['change'])
            p['R']+=float(row['residual_kg']);p['Rmax']=max(p['Rmax'],abs(p['R']))
            p['source']+=float(row['source_correction_kg'])
            if method=='PRC':
                p['density']+=float(row['density_correction_kg']);p['unequal']+=float(row['unequal_coefficient_correction_kg'])
                p['throughput']+=float(row['throughput_increment_kg'])
            assert abs(p['R']-float(row['cumulative_residual_kg']))<1e-10
    close_step()
    meta=json.loads((folder/'run.json').read_text())
    pipe_rows=[]
    for key,p in per.items():
        initial=float(pipes[key]['initial_mass_kg']);swing=p['hi']-p['lo']
        # Ratios with a near-zero denominator are not reported as meaningful.
        tiny=1e-10*initial
        assert abs(p['Rmax']-float(pipes[key]['max_abs_cumulative_residual_kg']))<1e-10
        pipe_rows.append(dict(case=folder.name,method=method,fluid=meta['fluid'],topology=meta['topology'],m=meta['m'],cfl=meta['nominal_cfl'],pipe=key,
            initial_mass_kg=initial,excursion_kg=swing,max_cumulative_residual_kg=p['Rmax'],
            residual_initial_percent=100*p['Rmax']/initial,
            residual_excursion_percent=100*p['Rmax']/swing if swing>tiny else None,
            final_residual_kg=p['R'],final_source_kg=p['source'],
            final_density_kg=p['density'] if method=='PRC' else None,
            final_unequal_kg=p['unequal'] if method=='PRC' else None,
            final_other_kg=p['R']-p['source'] if method=='PC-PRC' else None,
            throughput_kg=p['throughput'] if method=='PRC' else None))
    initial=sum(r['initial_mass_kg'] for r in pipe_rows);swing=global_hi-global_lo
    result=dict(case=folder.name,method=method,fluid=meta['fluid'],topology=meta['topology'],m=meta['m'],cfl=meta['nominal_cfl'],
        global_initial_percent=100*global_max/initial,global_excursion_percent=100*global_max/swing if swing>1e-10*initial else None,
        worst_pipe_initial_percent=max(r['residual_initial_percent'] for r in pipe_rows),
        worst_pipe_excursion_percent=max((r['residual_excursion_percent'] for r in pipe_rows if r['residual_excursion_percent'] is not None),default=None),
        max_pipe_abs_sum_kg=absolute_max,max_global_cumulative_kg=global_max,
        final_source_kg=sum(r['final_source_kg'] for r in pipe_rows),
        final_residual_kg=sum(r['final_residual_kg'] for r in pipe_rows))
    return result,pipe_rows

def write_csv(path,rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def main():
    OUT.mkdir(parents=True,exist_ok=True);EV.mkdir(parents=True,exist_ok=True)
    for spec in itertools.product(('ng','h2'),(1.,2.),(4,8,16)):run(*spec)
    rows=[];pipe_rows=[]
    for folder in sorted(OUT.iterdir()):
        if (folder/'run.json').exists():
            a,b=summarize(folder,'PRC');rows.append(a);pipe_rows+=b
            a,b=summarize(ROOT/'results/mass_campaign'/folder.name,'PC-PRC');rows.append(a);pipe_rows+=b
    write_csv(EV/'summary.csv',rows);write_csv(EV/'pipe_summary.csv',pipe_rows)
    orders=[]
    for method,fluid,cfl in itertools.product(('PRC','PC-PRC'),('ng','h2'),(1.,2.)):
        rr=sorted([r for r in rows if (r['method'],r['fluid'],r['cfl'])==(method,fluid,cfl)],key=lambda r:r['m'])
        for a,b in zip(rr,rr[1:]):
            orders.append(dict(method=method,fluid=fluid,cfl=cfl,m0=a['m'],m1=b['m'],
                global_order=math.log2(a['max_global_cumulative_kg']/b['max_global_cumulative_kg']),
                pipe_abs_order=math.log2(a['max_pipe_abs_sum_kg']/b['max_pipe_abs_sum_kg'])))
    (EV/'orders.json').write_text(json.dumps(orders,indent=2))
    (EV/'campaign.json').write_text(json.dumps({'runs':12,'method':'PRC','comparison':'existing 12 PC-PRC loop runs',
        'source_manifest_per_run':'results/original_realgas_mass/*/input_manifest.json',
        'new_timing_claim':False,'frozen_solver_edited':False},indent=2))
    # Supplemental normalization of ALL prior 48 PC cases; no new solver execution.
    prior=[];pp=[]
    for folder in sorted((ROOT/'results/mass_campaign').iterdir()):
        if (folder/'run.json').exists():
            a,b=summarize(folder,'PC-PRC');prior.append(a);pp+=b
    dest=ROOT/'evidence/mass_campaign_normalization';dest.mkdir(exist_ok=True)
    write_csv(dest/'summary.csv',prior);write_csv(dest/'pipe_summary.csv',pp)
    print('Completed 12 PRC runs, 12 PC comparisons, 48 prior-case normalization checks')

if __name__=='__main__':main()
