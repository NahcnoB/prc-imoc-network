from pathlib import Path
import subprocess,json,csv,math,hashlib
D=Path(__file__).resolve().parent;R=D.parents[1];E=R/'evidence/implicit_comparison';B=R/'experiments/public_gas_mass_audit'
p=json.loads((E/'plan.json').read_text());out=E/'screen';out.mkdir(exist_ok=True)
for c in p['configs']:
 d=out/c['name']
 if (d/'nodes.csv').exists():continue
 q=subprocess.run([str(D/'runner'),'--case',str(B/'inputs'/c['fluid']),'--method',c['method'],'--dt',format(c['dt'],'.17g'),'--output',str(d)],capture_output=True,text=True)
 (out/(c['name']+'.log')).write_text(q.stdout+q.stderr)
 print(c['name'],q.returncode,q.stdout.strip(),q.stderr.strip(),flush=True)
 if q.returncode:(d/'FAILED.txt').write_text(q.stderr)
def nodes(path):
 return {(int(round(float(r['time_s']))) ,r['node_id']):float(r['pressure_pa']) for r in csv.DictReader(path.open()) if r['node_id'] in ['2','3','4','5']}
refs={f:nodes(B/'reference'/f/'nodes.csv') for f in ['ng','h2']};den={f:math.sqrt(math.fsum((v-d[(0,k[1])])**2 for k,v in d.items())/len(d)) for f,d in refs.items()};rows=[]
for c in p['configs']:
 d=out/c['name']
 if not(d/'nodes.csv').exists():continue
 a=nodes(d/'nodes.csv');b=refs[c['fluid']];assert a.keys()==b.keys();err=[a[k]-b[k] for k in b];rms=math.sqrt(math.fsum(e*e for e in err)/len(err));mx=max(map(abs,err));t={k:(v if k=='method' else float(v)) for k,v in next(csv.DictReader((d/'timing.csv').open())).items()};sens=p['reference_sensitivity'][c['fluid']];Dref=den[c['fluid']];r=dict(**c,**{k:v for k,v in t.items() if k!='method'},pressure_rms_pa=rms,pressure_max_pa=mx,reference_excursion_pa=Dref,pressure_rms_pct=100*rms/Dref,pressure_max_pct=100*mx/Dref,inflated_rms_pct=100*(rms+sens['rms_sensitivity_pa']+t['output_interp_rms_pa'])/Dref,inflated_max_pct=100*(mx+sens['maximum_sensitivity_pa_rounded_up']+t['output_interp_max_pa'])/Dref);r['pass_pressure']=r['pressure_rms_pct']<=.5 and r['pressure_max_pct']<=2;r['pass_sensitive_pressure']=r['inflated_rms_pct']<=.5 and r['inflated_max_pct']<=2;r['pass_global_mass']=r['trap_global_pct']<=.1;r['pass_pipe_mass']=r['trap_pipe_pct']<=.1;r['pass_PM']=r['pass_sensitive_pressure'] and r['pass_global_mass'];r['pass_localPM']=r['pass_PM'] and r['pass_pipe_mass'];rows.append(r)
with (E/'screen_summary.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
(E/'screen_summary.json').write_text(json.dumps(dict(denominators=den,rows=rows),indent=2)+'\n')
for r in rows:print(r['name'],'p%',round(r['pressure_rms_pct'],6),round(r['pressure_max_pct'],6),'mass%',round(r['trap_global_pct'],6),round(r['trap_pipe_pct'],6),'PASS',r['pass_PM'],r['pass_localPM'],flush=True)
