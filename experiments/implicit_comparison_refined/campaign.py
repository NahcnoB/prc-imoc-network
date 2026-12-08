"""Post-hoc candidate-resolution sensitivity; never overwrites original evidence.

prepare -> screen -> prepare-timing -> timing -> analyze.
Hydraulic code and the timed driver are exact copies of the original comparison.
"""
from pathlib import Path
import argparse, csv, datetime, hashlib, json, math, os, random, shutil
import statistics, subprocess, tempfile, time

D = Path(__file__).resolve().parent
R = D.parents[1]
E = Path(os.environ.get('PRC_REFINED_EVIDENCE_ROOT', str(R / 'evidence/implicit_comparison_refined_reproduction'))).resolve()
B = R / 'experiments/public_gas_mass_audit'
OLD = R / 'evidence/implicit_comparison'
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
now = lambda: datetime.datetime.now(datetime.timezone.utc).isoformat()
threadenv = {k: '1' for k in ['OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS']}

def dump(path, data):
    path.write_text(json.dumps(data, indent=2) + '\n')

def context():
    result = {'captured_utc': now()}
    for name, cmd in [('load',['uptime']), ('processes',['ps','-axo','pid,pcpu,comm']), ('system',['sw_vers']), ('hardware',['sysctl','-n','hw.model','hw.memsize','hw.physicalcpu','hw.logicalcpu'])]:
        if shutil.which(cmd[0]) is None:
            result[name] = 'not available on this platform'
            continue
        p = subprocess.run(cmd, capture_output=True, text=True)
        result[name] = p.stdout
    return result

def prepare():
    E.mkdir(parents=True, exist_ok=True)
    assert not (E/'plan.json').exists(), 'Plan already exists; select a fresh PRC_REFINED_EVIDENCE_ROOT'
    old = json.loads((OLD/'plan.json').read_text())
    prior_timing = json.loads((OLD/'timing_plan.json').read_text())
    for fn in ['runner.cpp', 'box.hpp']:
        assert sha(D/fn) == sha(R/'experiments/implicit_comparison'/fn), fn
    for f, h in old['source_sha256'].items():
        assert sha(R/f) == h, f
    for f, h in old['input_sha256'].items():
        current = sha(B/'inputs'/f)
        if current != h:
            assert f == 'ng/conversion_manifest.json' and current == 'e96cdd458bc5fa2221d8134190d1c8c7fe44a66a8d6dd5b9a0e42840a77c18f7', f
            old['input_sha256'][f] = current  # Base-release provenance paths were sanitized; no physical input differs.
    brackets = [
        ('ng','global','prc',30.,60.), ('ng','pipewise','prc',18.,20.),
        ('h2','global','prc',9.75,10.), ('h2','pipewise','prc',6.,6.25),
        ('ng','global','box',80.,160.), ('ng','pipewise','box',20.,40.),
        ('h2','global','box',32.,64.), ('h2','pipewise','box',16.,32.)]
    plan = dict(created_utc=now(), status='predeclared before new screening',
        study_type='Post-hoc sensitivity to candidate spacing prompted by an independent review; original campaign preserved.',
        brackets=[dict(fluid=f, criterion=g, method=m, lower=l, upper=u) for f,g,m,l,u in brackets],
        policy=dict(selection='largest verified passing time step, never smallest screening runtime',
            bisection='arithmetic midpoint of one verified pass and one verified fail',
            relative_width='(dt_fail-dt_pass)/dt_pass <= 0.01 for every search',
            max_bisections=12, expansion_if_needed='double upper at most four times; halve lower at most four times',
            monotonicity='Check all evaluated points for failure below a passing step. Any such event is reported; bisection then describes its local bracket, not a global admissibility theorem.',
            guard='If a search has no valid bracket or does not meet the width target, do not silently label it converged.'),
        physics=old['mesh'], duration_s=old['duration_s'], pressure=old['pressure'], mass=old['mass'],
        nonlinear=old['nonlinear'], reference_sensitivity=old['reference_sensitivity'],
        source_sha256=old['source_sha256'], input_sha256=old['input_sha256'], reference_sha256=old['reference_sha256'],
        copied_driver_sha256={x:sha(D/x) for x in ['runner.cpp','box.hpp','build.sh']},
        binary_sha256=sha(D/'runner'), historical_binary_sha256=prior_timing['binary_sha256'], binary_policy='Portable reproduction rebuild: hydraulic driver and solver source are unchanged; the current compiler/platform binary is frozen before screening.',
        compiler=(D/'compiler.txt').read_text(), flags=old['flags'], thread_environment=threadenv,
        timing=dict(blocks=20, warmups=1, seed=2026120801,
            configurations='All distinct refined selections and all eight original PRC/FDM selections, timed together.',
            scope=old['timing']['scope'], statistics='Median and linearly interpolated IQR of within-block FDM/PRC time ratios; all blocks retained.',
            outputs='Use local scratch; copy output and metadata to evidence only after timed campaign ends.',
            selection_freeze='Write timing_plan.json after screening, before any warm-up/timing; quiet numerical-work window required.'))
    dump(E/'plan.json',plan)
    dump(E/'context_prepare.json',context())
    print('Prepared eight symmetric bracket searches; no solver run.',flush=True)

def loadplan():
    p=json.loads((E/'plan.json').read_text())
    assert sha(D/'runner')==p['binary_sha256']
    for f,h in p['source_sha256'].items(): assert sha(R/f)==h,f
    for f,h in p['input_sha256'].items(): assert sha(B/'inputs'/f)==h,f
    for f,h in p['reference_sha256'].items(): assert sha(B/'reference'/f/'nodes.csv')==h,f
    return p

def name(fluid,method,dt):
    return f'{fluid}_{method}_dt{dt:.12g}'.replace('.','p')

def nodes(path):
    return {(int(round(float(r['time_s']))),r['node_id']):float(r['pressure_pa']) for r in csv.DictReader(path.open()) if r['node_id'] in ['2','3','4','5']}

def callrun(binary,inputs,fluid,method,dt,dest,duration=86400):
    assert not dest.exists(),dest
    q=subprocess.run([str(binary),'--case',str(inputs/fluid),'--output',str(dest),'--method',method,'--dt',format(dt,'.17g'),'--duration',str(duration)],capture_output=True,text=True,env={**os.environ,**threadenv})
    if q.returncode:
        dest.mkdir(exist_ok=True);(dest/'FAILED.txt').write_text(q.stdout+q.stderr)
        raise RuntimeError(q.stdout+q.stderr)
    return next(csv.DictReader((dest/'timing.csv').open()))

def screen():
    p=loadplan();assert not (E/'screen_complete.json').exists()
    out=E/'screen';out.mkdir(exist_ok=True)
    refs={f:nodes(B/'reference'/f/'nodes.csv') for f in ['ng','h2']}
    den={f:math.sqrt(math.fsum((v-a[(0,k[1])])**2 for k,v in a.items())/len(a)) for f,a in refs.items()}
    rows={};events=[];searches=[]
    def evaluate(fluid,method,dt):
        n=name(fluid,method,dt)
        if n in rows:return rows[n]
        dest=out/n
        if not dest.exists():callrun(D/'runner',B/'inputs',fluid,method,dt,dest,p['duration_s'])
        t={k:(v if k=='method' else float(v)) for k,v in next(csv.DictReader((dest/'timing.csv').open())).items()}
        a=nodes(dest/'nodes.csv');b=refs[fluid];assert a.keys()==b.keys();err=[a[k]-b[k] for k in b]
        rms=math.sqrt(math.fsum(x*x for x in err)/len(err));mx=max(map(abs,err));s=p['reference_sensitivity'][fluid];d=den[fluid]
        r=dict(name=n,fluid=fluid,dt=dt,**t,pressure_rms_pa=rms,pressure_max_pa=mx,reference_excursion_pa=d,
               pressure_rms_pct=100*rms/d,pressure_max_pct=100*mx/d,
               inflated_rms_pct=100*(rms+s['rms_sensitivity_pa']+t['output_interp_rms_pa'])/d,
               inflated_max_pct=100*(mx+s['maximum_sensitivity_pa_rounded_up']+t['output_interp_max_pa'])/d)
        r['pass_sensitive_pressure']=r['inflated_rms_pct']<=.5 and r['inflated_max_pct']<=2
        r['pass_global_mass']=r['trap_global_pct']<=.1;r['pass_pipe_mass']=r['trap_pipe_pct']<=.1
        r['pass_global']=r['pass_sensitive_pressure'] and r['pass_global_mass'];r['pass_pipewise']=r['pass_global'] and r['pass_pipe_mass'];rows[n]=r
        dump(E/'screen_progress.json',dict(updated_utc=now(),rows=list(rows.values()),searches=searches,events=events))
        print(n,'pass G/P',r['pass_global'],r['pass_pipewise'],'p+sens',round(r['inflated_rms_pct'],5),round(r['inflated_max_pct'],5),'mass',round(r['trap_global_pct'],6),round(r['trap_pipe_pct'],6),flush=True)
        return r
    for b in p['brackets']:
        fluid,method,criterion=b['fluid'],b['method'],b['criterion'];lo,hi=b['lower'],b['upper'];gate='pass_'+criterion
        for _ in range(5):
            if evaluate(fluid,method,lo)[gate]:break
            lo*=.5
        assert evaluate(fluid,method,lo)[gate],('no lower pass',b)
        for _ in range(5):
            if not evaluate(fluid,method,hi)[gate]:break
            hi*=2
        assert not evaluate(fluid,method,hi)[gate],('no upper fail',b)
        it=0
        while (hi-lo)/lo>.01 and it<12:
            mid=(lo+hi)/2;r=evaluate(fluid,method,mid)
            events.append(dict(search=f'{fluid}_{criterion}_{method}',iteration=it,lower_before=lo,upper_before=hi,test=mid,passed=r[gate]))
            if r[gate]:lo=mid
            else:hi=mid
            it+=1
        assert (hi-lo)/lo<=.01,(b,lo,hi,it)
        searches.append(dict(**b,selected=name(fluid,method,lo),pass_dt=lo,fail_dt=hi,relative_width=(hi-lo)/lo,bisections=it))
    violations=[]
    for b in searches:
        a=sorted([r for r in rows.values() if r['fluid']==b['fluid'] and r['method']==b['method']],key=lambda r:r['dt']);gate='pass_'+b['criterion']
        for i,x in enumerate(a):
            if not x[gate]:
                for y in a[i+1:]:
                    if y[gate]:violations.append(dict(fluid=b['fluid'],method=b['method'],criterion=b['criterion'],failed_dt=x['dt'],passed_larger_dt=y['dt']))
        passing=[r for r in a if r[gate]];b['largest_observed_pass']=max(r['dt'] for r in passing)
    summary=dict(completed_utc=now(),denominators=den,rows=list(rows.values()),searches=searches,events=events,monotonicity_violations=violations)
    dump(E/'screen_summary.json',summary)
    with(E/'screen_summary.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=next(iter(rows.values())).keys());w.writeheader();w.writerows(rows.values())
    dump(E/'screen_complete.json',dict(completed_utc=now(),runs=len(rows),searches=8,monotonicity_violations=violations,source_hashes_unchanged=True))
    loadplan()

def prepare_timing():
    p=loadplan();assert not(E/'timing_plan.json').exists();s=json.loads((E/'screen_summary.json').read_text());rows={r['name']:r for r in s['rows']}
    assert not s['monotonicity_violations'],'Review nonmonotonicity before timing'
    configs={};selection={};oldselection={}
    for x in s['searches']:
        n=x['selected'];key=f"{x['fluid']}_{x['criterion']}_{x['method']}";selection[key]=n
        configs[n]={k:rows[n][k] for k in ['name','fluid','method','dt']}
    for x in p['brackets']:
        n=name(x['fluid'],x['method'],x['lower']);key=f"{x['fluid']}_{x['criterion']}_{x['method']}";oldselection[key]=n
        configs[n]={k:rows[n][k] for k in ['name','fluid','method','dt']}
    rng=random.Random(p['timing']['seed']);orders=[]
    for b in range(20):o=list(configs);rng.shuffle(o);orders.append(o)
    dump(E/'timing_plan.json',dict(created_utc=now(),configs=list(configs.values()),selection=selection,original_selection=oldselection,blocks=20,orders=orders,warmups=1,binary_sha256=p['binary_sha256'],screen_sha256=sha(E/'screen_summary.json'),scope=p['timing']['scope'],statistics=p['timing']['statistics']))
    print('Timing frozen:',len(configs),'configurations,',20*len(configs),'measurements plus warmups',flush=True)

def timing():
    loadplan();p=json.loads((E/'timing_plan.json').read_text());assert not(E/'timing_complete.json').exists();assert sha(E/'screen_summary.json')==p['screen_sha256']
    local=Path(tempfile.mkdtemp(prefix='prc_fdm_refined_20261208_'));shutil.copy2(D/'runner',local/'runner');shutil.copytree(B/'inputs',local/'inputs');out=local/'runs';out.mkdir()
    dump(E/'timing_scratch.json',dict(root=str(local),created_utc=now()))
    configs={c['name']:c for c in p['configs']};before=context();rows=[];start=time.monotonic()
    def run(n,tag):
        c=configs[n];dest=out/f'{tag}_{n}';t=callrun(local/'runner',local/'inputs',c['fluid'],c['method'],c['dt'],dest)
        for f in ['nodes.csv','pipes.csv']:assert sha(dest/f)==sha(E/'screen'/n/f),(n,f)
        return t
    for n in configs:run(n,'warmup')
    for block,order in enumerate(p['orders']):
        for slot,n in enumerate(order):rows.append(dict(block=block,order_index=slot,name=n,**run(n,f'b{block:02d}')))
        with(local/'timing_raw.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
        print('timing block',block+1,'/20; elapsed',round(time.monotonic()-start,1),'s',flush=True)
    after=context();elapsed=time.monotonic()-start
    shutil.copytree(out,E/'timing_runs');shutil.copy2(local/'timing_raw.csv',E/'timing_raw.csv');dump(E/'timing_context_before.json',before);dump(E/'timing_context_after.json',after)
    dump(E/'timing_complete.json',dict(completed_utc=now(),measured_runs=len(rows),blocks=20,warmups=len(configs),elapsed_session_s=elapsed,all_node_and_pipe_outputs_identical=True,binary_sha256=sha(D/'runner'),scratch_root=str(local)))
    loadplan()

def analyze():
    import numpy as np
    p=json.loads((E/'timing_plan.json').read_text());raw=list(csv.DictReader((E/'timing_raw.csv').open()));assert len(raw)==20*len(p['configs']);by={}
    for r in raw:by.setdefault(r['name'],{})[int(r['block'])]=r
    stat=lambda x:dict(median=float(np.median(x)),q1=float(np.quantile(x,.25)),q3=float(np.quantile(x,.75)),minimum=float(min(x)),maximum=float(max(x)))
    configs={n:{field:stat([float(v[field]) for v in a.values()]) for field in ['integration_s','cpu_s','init_s','assembly_s','factor_s','linear_s','audit_s']} for n,a in by.items()};pairs=[]
    for label,key in [('refined','selection'),('original_retained','original_selection')]:
        for f in ['ng','h2']:
            for g in ['global','pipewise']:
                bn=p[key][f'{f}_{g}_box'];pn=p[key][f'{f}_{g}_prc'];ratios=[float(by[bn][i]['integration_s'])/float(by[pn][i]['integration_s']) for i in range(20)]
                pairs.append(dict(campaign=label,fluid=f,criterion=g,box=bn,prc=pn,paired_ratios=ratios,ratio=stat(ratios)))
    result=dict(completed_utc=now(),configs=configs,pairs=pairs,blocks=20,measured_runs=len(raw));dump(E/'timing_summary.json',result)
    for q in pairs:print(q['campaign'],q['fluid'],q['criterion'],q['box'],q['prc'],q['ratio'],flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('stage',choices=['prepare','screen','prepare-timing','timing','analyze']);a=parser.parse_args();globals()[a.stage.replace('-','_')]()
