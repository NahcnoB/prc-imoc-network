#!/usr/bin/env python3
"""Same-amplitude Darcy diagnostic; no modified source and no timing claim."""
from pathlib import Path
import argparse,csv,hashlib,json,math,subprocess

D=Path(__file__).resolve().parent
ROOT=D.parents[1]
PRIMARY=[2.1,4.3,6.5,7.7]

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()

def validate_frozen():
    baseline=json.loads((ROOT/'evidence/frozen_solver_manifest.json').read_text())
    assert all(sha(ROOT/x['path'])==x['sha256'] for x in baseline['files'])

def run(mean,m,phase):
    name=f'M{mean:g}_m{m}'
    folder=D/'runs'/phase/name
    if folder.exists(): raise RuntimeError('Refusing stale output reuse: '+str(folder))
    folder.mkdir(parents=True)
    cmd=['./build/periodic_runner','--topology','periodic','--eos','linear','--fluid','ng',
         '--m',str(m),'--cfl','2','--friction','0.01','--initial-M',str(mean),
         '--initial-amplitude','1000000','--mode','pc','--end-tau','8',
         '--output-tau',','.join(map(str,PRIMARY)),'--sample-every','0.1',
         '--table','inputs/ng_eos.csv','--out',folder.relative_to(D).as_posix()]
    result=subprocess.run(cmd,cwd=D,capture_output=True,text=True)
    (folder/'stdout.txt').write_text(result.stdout);(folder/'stderr.txt').write_text(result.stderr)
    actual={'name':name,'phase':phase,'command':cmd,'amplitude_pa':1000000,'initial_mean_M_kg_s':mean,
        'p0_pa':5000000,'length_m':1000,'diameter_m':0.5,'friction':0.01,'cfl':2,'m':m,
        'primary_snapshots':PRIMARY,'dense_snapshots_interval_tau':0.1,'end_tau':8,
        'pressure_initial':'p0 + 1 MPa sin(2 pi x/L)','source':'original f M abs(M)/(2 D A rho(p))',
        'equilibrium':False,'eos':'affine rho0+chi0*(p-p0), matched to copied HEOS table at p0',
        'returncode':result.returncode,'harness_sha256':sha(D/'harness/periodic_runner.cpp'),
        'binary_sha256':sha(D/'build/periodic_runner'),'input_table_sha256':sha(D/'inputs/ng_eos.csv')}
    (folder/'actual_input.json').write_text(json.dumps(actual,indent=2)+'\n')
    if result.returncode:
        return dict(name=name,m=m,mean_M=mean,status='solver_failed',returncode=result.returncode,
                    stderr=result.stderr.strip())
    with (folder/'flow_extrema.csv').open() as f: extrema=list(csv.DictReader(f))
    meta=json.loads((folder/'run.json').read_text())
    assert len(extrema)==meta['steps']+1 and meta['steps']==40*m
    assert meta['total_property_stages']==2*meta['steps'] and meta['max_property_stages']==2
    for e in extrema: assert all(math.isfinite(float(v)) for v in e.values())
    min_m=min(float(e['min_M']) for e in extrema);max_mach=max(float(e['max_Mach']) for e in extrema)
    first_nonpositive=next((float(e['tau']) for e in extrema if float(e['min_M'])<=0),None)
    row={'name':name,'m':m,'mean_M':mean,'status':'completed','steps':meta['steps'],
         'all_step_min_M':min_m,'all_step_max_M':max(float(e['max_M']) for e in extrema),
         'all_step_max_Mach':max_mach,'initial_max_Mach':float(extrema[0]['max_Mach']),
         'all_step_min_pressure_pa':min(float(e['min_p_pa']) for e in extrema),
         'all_step_max_pressure_pa':max(float(e['max_p_pa']) for e in extrema),
         'first_nonpositive_tau':first_nonpositive,'positive_all_steps':min_m>0,
         'within_Mach_guard':max_mach<0.5,'max_characteristic_residual_kg_s':meta['max_characteristic_residual_kg_s'],
         'max_junction_balance_kg_s':meta['max_junction_balance_kg_s']}
    (folder/'checks.json').write_text(json.dumps(row,indent=2)+'\n')
    return row

def main():
    p=argparse.ArgumentParser();p.add_argument('--phase',choices=['pilot','limit','main'],required=True)
    p.add_argument('--mean',type=float);a=p.parse_args();validate_frozen()
    if a.phase=='pilot': specs=[(M,32) for M in [500,650,800,1000]]
    elif a.phase=='limit':
        if a.mean is None: raise RuntimeError('--mean is required for limit')
        specs=[(a.mean,32)]
    else:
        if a.mean is None: raise RuntimeError('--mean is required for main')
        specs=[(a.mean,m) for m in [32,64,128]]
    rows=[]
    for M,m in specs:
        row=run(M,m,a.phase);rows.append(row)
        (D/(a.phase+'_results.json')).write_text(json.dumps(rows,indent=2)+'\n')
        print(json.dumps(row),flush=True)
    validate_frozen()
    if a.phase=='pilot':
        eligible=[r for r in rows if r['status']=='completed' and r['positive_all_steps'] and r['within_Mach_guard']]
        decision={'amplitude_fixed_pa':1000000,'selection_rule':'lowest tested mean with min M>0 at every step and max Mach<0.5',
                  'selected_mean_M_kg_s':eligible[0]['mean_M'] if eligible else None,
                  'note':'finite candidate scan; lack of a passing candidate is not an impossibility theorem'}
        (D/'pilot_selection.json').write_text(json.dumps(decision,indent=2)+'\n');print(json.dumps(decision),flush=True)

if __name__=='__main__':main()
