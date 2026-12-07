from pathlib import Path
import subprocess,json,csv,os,hashlib
D=Path(__file__).resolve().parent;R=D.parents[1];E=R/'evidence/implicit_comparison';B=R/'experiments/public_gas_mass_audit';V=D/'tight_variant';V.mkdir(exist_ok=True)
# Separate diagnostic binary: preserve the timed executable and its exact sources.
h=(D/'box.hpp').read_text();assert h.count('/1e-5')==3
(V/'box.hpp').write_text(h.replace('/1e-5','/1e-7'))
s=(D/'runner.cpp').read_text();key='n.options.explicit_moc=method=="moc";';assert s.count(key)==1
(V/'runner.cpp').write_text(s.replace(key,key+'n.options.absolute_tolerance*=.01;n.options.relative_tolerance*=.01;'))
sdk=Path('/Library/Developer/CommandLineTools/SDKs/MacOSX.sdk/usr/include/c++/v1')
if sdk.exists():os.environ.setdefault('CPLUS_INCLUDE_PATH',str(sdk))
subprocess.run(['c++','-O3','-DNDEBUG','-std=c++17','-DEIGEN_DONT_PARALLELIZE','-I'+str(B/'source/include'),'-I/opt/homebrew/include/eigen3',str(V/'runner.cpp'),str(B/'source/src/gas.cpp'),str(B/'source/src/gas_io.cpp'),'-o',str(V/'runner')],check=True)
p=json.loads((E/'timing_plan.json').read_text());configs={r['name']:r for r in p['configs']};rows=[]
for fluid in ['ng','h2']:
 for method in ['box','prc','moc']:
  name=p['selection'][f'{fluid}_pass_PM_{method}'];c=configs[name];out=E/'tight'/name
  if not(out/'nodes.csv').exists():subprocess.run([str(V/'runner'),'--case',str(B/'inputs'/fluid),'--method',method,'--dt',str(c['dt']),'--output',str(out)],check=True)
  a=list(csv.DictReader((out/'nodes.csv').open()));b=list(csv.DictReader((E/'screen'/name/'nodes.csv').open()));assert len(a)==len(b)
  err=[float(x['pressure_pa'])-float(y['pressure_pa']) for x,y in zip(a,b)];rows.append(dict(name=name,max_pressure_difference_pa=max(map(abs,err)),rms_pressure_difference_pa=(sum(e*e for e in err)/len(err))**.5))
(E/'tolerance_sensitivity.json').write_text(json.dumps(dict(scope='Diagnostic rerun only; kg/s absolute and relative tolerances reduced100-fold for all methods; BE pressure/continuity tolerance also reduced100-fold to1e-7Pa. No timing claims or new candidate selection.',rows=rows),indent=2)+'\n');print(rows)
