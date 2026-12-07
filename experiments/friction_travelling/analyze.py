"""Nested grid-point solution differences, NOT local truncation errors."""
from pathlib import Path
import csv, json, math
import numpy as np

D=Path(__file__).resolve().parent
BASE=D.parent.parent/'results/friction_travelling'
PRIMARY=[.5,1,2.1,4.3,6.5,7.7]
DENSE=[i/10 for i in range(1,81)]
METRICS=['p_rms','p_max','M_rms','M_max']

def load(folder):
    fields=np.genfromtxt(folder/'fields.csv',delimiter=',',names=True,dtype=None,encoding='utf8')
    return {round(float(t),10): fields[np.abs(fields['tau']-t)<1e-10] for t in np.unique(fields['tau'])}

def differences(a,b,times):
    rows=[]
    for t in times:
        aa=a[round(t,10)];bb=b[round(t,10)]
        assert len(bb)==2*len(aa)-1
        assert np.max(abs(aa['x_m']-bb['x_m'][::2]))<1e-10
        row={'tau':t}
        for name,col in [('p','p_pa'),('M','m_kg_s')]:
            e=aa[col]-bb[col][::2]
            # Endpoint trapezoid avoids counting the periodic point twice.
            row[name+'_rms']=float(np.sqrt((np.sum(e*e)-.5*(e[0]**2+e[-1]**2))/(len(e)-1)))
            row[name+'_max']=float(np.max(abs(e)))
            row[name+'_max_x_m']=float(aa['x_m'][np.argmax(abs(e))])
        rows.append(row)
    pooled={k:float(np.sqrt(np.mean([r[k]**2 for r in rows]))) if k.endswith('rms')
            else max(r[k] for r in rows) for k in METRICS}
    return {'per_time':rows,'pooled':pooled}

def orders(a,b):
    return {k:math.log2(a[k]/b[k]) for k in METRICS}

def main():
    all_results=[];metadata=[]
    plan=json.loads((D/'plan.json').read_text())
    for eps in plan['epsilon_kg_s']:
        grids=plan['grids_m']
        cache={}
        for m in grids:
            folder=BASE/f'eps{eps}_m{m}'
            assert (folder/'done.json').exists(),str(folder)
            cache[m]=load(folder)
            meta=json.loads((folder/'run.json').read_text())
            extrema=np.genfromtxt(folder/'flow_extrema.csv',delimiter=',',names=True)
            metadata.append({'eps':eps,'m':m,'min_M':float(extrema['min_M'].min()),
                'max_M':float(extrema['max_M'].max()),'max_mach':meta['max_mach'],
                'steps':meta['steps'],'property_stages':meta['total_property_stages']})
        for name,times in [('primary',PRIMARY),('dense',DENSE)]:
            pairs=[differences(cache[m],cache[2*m],times) for m in grids[:-1]]
            for i,m in enumerate(grids[:-2]):
                coarse,fine=pairs[i:i+2]
                row={'epsilon_kg_s':eps,'timeset':name,'grids_m':[m,2*m,4*m],
                     'coarse':coarse,'fine':fine,'orders':orders(coarse['pooled'],fine['pooled']),
                     'per_time_orders':[{'tau':a['tau'],**orders(a,b)}
                                        for a,b in zip(coarse['per_time'],fine['per_time'])]}
                all_results.append(row)
                if name=='primary': print(eps,row['grids_m'],row['orders'],flush=True)
    result={'scope':'C++ joint refinement at shared grid points. Self-convergence, not exact error or LTE. Fixed epsilon changes the PDE.',
            'results':all_results,'metadata':metadata}
    (D/'results.json').write_text(json.dumps(result,indent=2)+'\n')
    with (D/'orders.csv').open('w') as f:
        writer=csv.DictWriter(f,fieldnames=['epsilon_kg_s','timeset','grids_m','tau',*METRICS])
        writer.writeheader()
        for r in all_results:
            common={k:r[k] for k in ['epsilon_kg_s','timeset','grids_m']}
            writer.writerow({**common,'tau':'pooled',**r['orders']})
            for t in r['per_time_orders']:writer.writerow({**common,**t})

if __name__=='__main__':main()
