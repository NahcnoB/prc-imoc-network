from pathlib import Path
import subprocess,json,time,hashlib,concurrent.futures,sys
w=Path(__file__).resolve().parent
runner=w/'harness/network_runner'
def run(item):
    fluid,topology,mode,m,cfl=item
    out=w/'runs'/f'{fluid}_{topology}_{mode}_m{m}_cfl{cfl:g}'
    out.mkdir(parents=True,exist_ok=True)
    cmd=[str(runner),'--fluid',fluid,'--topology',topology,'--mode',mode,'--m',str(m),'--cfl',str(cfl),'--out',str(out)]
    if (out/'run.json').exists() and (out/'command.json').exists():return {'id':out.name,'cached':True}
    t=time.perf_counter()
    with (out/'stdout.txt').open('w') as so,(out/'stderr.txt').open('w') as se:
        r=subprocess.run(cmd,stdout=so,stderr=se)
    result={'id':out.name,'command':cmd,'returncode':r.returncode,'elapsed_wall_s_not_performance_measurement':time.perf_counter()-t}
    (out/'command.json').write_text(json.dumps(result,indent=2)+'\n')
    if r.returncode:result['error']=(out/'stderr.txt').read_text()
    return result
if __name__=='__main__':
    group=sys.argv[1] if len(sys.argv)>1 else 'main'
    if group=='main':
        tasks=[(f,t,'pc',m,c) for f in ['ng','h2'] for t in ['star','loop'] for c in [.5,1,2,4] for m in [1,2,4,8,16]]
    elif group=='fine':
        tasks=[(f,t,'midpoint',m,.5) for f in ['ng','h2'] for t in ['star','loop'] for m in [32,64]]
    elif group=='original':
        tasks=[(f,t,'prc',m,1) for f in ['ng','h2'] for t in ['star','loop'] for m in [1,2,4,8,16]]
    elif group=='largest_cfl':
        tasks=[(f,t,'pc',256,4) for f in ['ng','h2'] for t in ['star','loop']]
    elif group=='extended':
        tasks=[(f,t,'pc',m,c) for f in ['ng','h2'] for t in ['star','loop'] for m,c in [(64,.5),(64,1),(128,2),(128,4)]]
    elif group=='asymptotic':
        tasks=[(f,t,'pc',m,c) for f in ['ng','h2'] for t in ['star','loop'] for m,c in [(32,.5),(32,1),(32,2),(32,4),(64,2),(64,4)]]
    else:raise ValueError(group)
    results=[]
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        for r in pool.map(run,tasks):
            results.append(r);print(json.dumps(r),flush=True)
            (w/f'campaign_{group}.json').write_text(json.dumps(results,indent=2)+'\n')
    assert all(x.get('returncode',0)==0 for x in results),'failed cases retained'
