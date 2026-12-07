#!/usr/bin/env python3
"""Compare nested-grid fields at exact common times without interpolation."""
from pathlib import Path
import csv,hashlib,json,math

D=Path(__file__).resolve().parent
PRIMARY=[2.1,4.3,6.5,7.7]
METRICS=['p_rms','p_max','M_rms','M_max']

def read(m):
    folder=D/'runs/main'/f'M1000_m{m}'
    grouped={}
    with (folder/'fields.csv').open() as f:
        for row in csv.DictReader(f):
            t=round(float(row['tau']),10)
            grouped.setdefault(t,[]).append((float(row['x_m']),float(row['p_pa']),float(row['m_kg_s'])))
    assert len(grouped)==81
    assert all(len(rows)==10*m+1 for rows in grouped.values())
    assert all(math.isfinite(v) for rows in grouped.values() for row in rows for v in row)
    for rows in grouped.values():
        assert abs(rows[0][0])<1e-12 and abs(rows[-1][0]-1000)<1e-9
    return grouped

def differences(a,b):
    out=[]
    for t in sorted(set(a)-{0.0}):
        left=a[t];right=b[t][::2]
        assert len(left)==len(right)
        assert all(abs(x[0]-y[0])<1e-9 for x,y in zip(left,right))
        row={'tau':t}
        for variable,column in [('p',1),('M',2)]:
            delta=[x[column]-y[column] for x,y in zip(left,right)]
            dx=left[1][0]-left[0][0]
            row[variable+'_rms']=math.sqrt(dx*(sum(e*e for e in delta)-0.5*(delta[0]**2+delta[-1]**2))/1000)
            index=max(range(len(delta)),key=lambda j:abs(delta[j]))
            row[variable+'_max']=abs(delta[index]);row[variable+'_max_x_m']=left[index][0]
        out.append(row)
    return out

def pool(rows):
    return {k:math.sqrt(sum(r[k]**2 for r in rows)/len(rows)) if k.endswith('_rms')
            else max(r[k] for r in rows) for k in METRICS}

def main():
    checks=json.loads((D/'main_results.json').read_text())
    assert len(checks)==3 and all(r['status']=='completed' and r['within_Mach_guard'] for r in checks)
    first=min(r['first_nonpositive_tau'] for r in checks if r['first_nonpositive_tau'] is not None)
    data={m:read(m) for m in [32,64,128]}
    coarse=differences(data[32],data[64]);fine=differences(data[64],data[128])
    time_rows=[]
    for c,f in zip(coarse,fine):
        assert c['tau']==f['tau']
        r={'tau':c['tau'],'regime':'before_first_reversal' if c['tau']<first else 'after_first_reversal'}
        for k in METRICS:
            assert c[k]>0 and f[k]>0
            r[k+'_diff_32_64']=c[k];r[k+'_diff_64_128']=f[k];r[k+'_order']=math.log2(c[k]/f[k])
        time_rows.append(r)
    grouped={}
    for label,taus in [('primary',PRIMARY),('dense_before_reversal',[r['tau'] for r in time_rows if r['tau']<first]),
                       ('dense_after_reversal',[r['tau'] for r in time_rows if r['tau']>first]),
                       ('dense_all',[r['tau'] for r in time_rows])]:
        c=pool([r for r in coarse if r['tau'] in taus]);f=pool([r for r in fine if r['tau'] in taus])
        grouped[label]={'taus':taus,'coarse_difference':c,'fine_difference':f,
                        'orders':{k:math.log2(c[k]/f[k]) for k in METRICS}}
    closure=json.loads((D/'runs/main/M1000_m128/closure.json').read_text())
    rho_min=closure['rho0']-closure['chi0']*1e6;c0=1/math.sqrt(closure['chi0']);area=math.pi*0.5**2/4
    report={'status':'equal-amplitude globally positive control not achieved within finite tested scan',
        'grid_triple':[32,64,128],'pressure_amplitude_pa':1000000,'initial_M_kg_s':1000,
        'first_reversal_tau_by_grid':{str(r['m']):r['first_nonpositive_tau'] for r in checks},
        'earliest_first_reversal_tau':first,'norm':'spatial trapezoidal RMS over periodic pipe; max over saved nodes; pooled over listed exact snapshot times',
        'no_interpolation':True,'comparison':'successive-grid self-differences, not exact/reference solution errors',
        'not_all_step_error_norm':True,'all_step_flow_extrema_checked':True,
        'admissible_initial_uniform_M_upper_bound_kg_s_at_Mach_0_5':0.5*rho_min*area*c0,
        'bound_scope':'initial Mach guard only; does not prove future positivity or low-Mach physical validity',
        'closure':closure,'groups':grouped,'per_time':time_rows,'coarse_difference_detail':coarse,'fine_difference_detail':fine}
    (D/'orders.json').write_text(json.dumps(report,indent=2)+'\n')
    with (D/'orders_by_time.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(time_rows[0]));writer.writeheader();writer.writerows(time_rows)
    source_files=['harness/periodic_runner.cpp','inputs/ng_eos.csv','build.sh','run_control.py','analyze.py']
    outputs=['pilot_results.json','pilot_selection.json','limit_results.json','main_results.json','orders.json','orders_by_time.csv']
    manifest={'source_manifest':'source_manifest.json','run_count':8,'pilot_count':5,'nested_main_count':3,
        'source_hashes':{s:hashlib.sha256((D/s).read_bytes()).hexdigest() for s in source_files},
        'result_hashes':{s:hashlib.sha256((D/s).read_bytes()).hexdigest() for s in outputs},
        'raw_output_hashes':{p.relative_to(D).as_posix():hashlib.sha256(p.read_bytes()).hexdigest()
             for p in sorted((D/'runs').rglob('*')) if p.is_file()},
        'no_timing_claim':True,'production_solver_modified':False}
    (D/'MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps({'initial_Mach_guard_M_max':report['admissible_initial_uniform_M_upper_bound_kg_s_at_Mach_0_5'],
                      'first_reversals':report['first_reversal_tau_by_grid'],
                      'groups':{key:value['orders'] for key,value in grouped.items()}},indent=2))

if __name__=='__main__':main()
