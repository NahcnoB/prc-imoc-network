#!/usr/bin/env python3
"""Portable dependency-light C++17 build; numerical sources are compiled unchanged."""
from pathlib import Path
import argparse,concurrent.futures,hashlib,json,os,platform,shutil,subprocess,time
R=Path(__file__).resolve().parents[1]
a=argparse.ArgumentParser();a.add_argument('-j',type=int,default=3);a=a.parse_args()
B=R/'build';B.mkdir(exist_ok=True);(B/'logs').mkdir(exist_ok=True)
env=os.environ.copy();cxx=env.get('CXX','c++')
if platform.system()=='Darwin':
 sdk=subprocess.check_output(['xcrun','--show-sdk-path'],text=True).strip();inc=Path(sdk)/'usr/include/c++/v1'
 if inc.is_dir():env['CPLUS_INCLUDE_PATH']=str(inc)+(':'+env['CPLUS_INCLUDE_PATH'] if env.get('CPLUS_INCLUDE_PATH') else '')
eigen=next((Path(p) for p in [env.get('EIGEN3_INCLUDE_DIR',''),'/opt/homebrew/include/eigen3','/usr/local/include/eigen3','/usr/include/eigen3'] if p and (Path(p)/'Eigen/Core').is_file()),None)
if eigen is None:raise SystemExit('Install Eigen3 or set EIGEN3_INCLUDE_DIR to the directory containing Eigen/Core')
flags=['-std=c++17','-O2','-DNDEBUG','-DEIGEN_DONT_PARALLELIZE','-I'+str(eigen)]
# Old water/core and published-comparison gas kernels remain distinct from PC gas.
libs={'wave':(R/'experiments/periodic_wave_cost/solver',list((R/'experiments/periodic_wave_cost/solver/src').glob('*.cpp'))),
      'core':(R/'core',list((R/'core/src').glob('*.cpp'))),
      'pc':(R/'experiments/pc_network/solver',list((R/'experiments/pc_network/solver/src').glob('*.cpp'))),
      'composition':(R/'experiments/composition_diffusion/solver',list((R/'experiments/composition_diffusion/solver/src').glob('*.cpp'))),
      'publicgas':(R/'experiments/public_gas_mass_audit/source',list((R/'experiments/public_gas_mass_audit/source/src').glob('*.cpp')))}
for name,(base,sources) in libs.items():libs[name]=(base,[p for p in sources if p.name not in ('main.cpp','gas_main.cpp','hydro_main.cpp')])
log=[]
def run(cmd,label):
 t=time.perf_counter();res=subprocess.run(cmd,env=env,cwd=R,capture_output=True,text=True)
 (B/'logs'/(label+'.txt')).write_text(res.stdout+res.stderr)
 log.append({'label':label,'command':[str(x).replace(str(R),'.') for x in cmd],'returncode':res.returncode,'seconds':time.perf_counter()-t})
 if res.returncode:raise RuntimeError(label+' failed; see build/logs/'+label+'.txt')
 return True
jobs=[];objects={}
for name,(base,sources) in libs.items():
 objects[name]=[]
 for p in sources:
  target=B/(name+'_'+p.stem+'.o');objects[name].append(target)
  jobs.append(([cxx,*flags,'-I'+str(base/'include'),'-c',str(p),'-o',str(target)],name+'_'+p.stem))
with concurrent.futures.ThreadPoolExecutor(max_workers=a.j) as pool:
 for _ in pool.map(lambda job:run(*job),jobs):pass
# Full built-in tests are self-contained. EPANET tests require separately installed toolkit.
links=[]
for p in sorted((R/'core/tests').glob('*_tests.cpp')):
 if p.stem=='epanet_devices_tests':continue
 target=B/p.stem;links.append(('core',p,target))
for source,target in [('main.cpp','v50'),('gas_main.cpp','v50_gas'),('hydro_main.cpp','v50_hydro')]:links.append(('core',R/'core/src'/source,B/target))
for source,target in [('compare_network_integrators.cpp','water_integrators'),('tnet3_runner.cpp','tnet3_runner'),('compare_fluid_regimes.cpp','fluid_regimes')]:links.append(('core',R/'core/benchmarks'/source,B/target))
links += [('wave',R/'experiments/periodic_wave_cost/wave_runner.cpp',R/'experiments/periodic_wave_cost/wave_runner'),
          ('pc',R/'experiments/pc_network/harness/network_runner.cpp',R/'experiments/pc_network/harness/network_runner'),
          ('composition',R/'experiments/composition_diffusion/runner.cpp',R/'experiments/composition_diffusion/build/composition_runner'),
          ('composition',R/'experiments/composition_diffusion/tests.cpp',R/'experiments/composition_diffusion/build/composition_unit_tests'),
          ('publicgas',R/'experiments/implicit_comparison/runner.cpp',R/'experiments/implicit_comparison/runner'),
          ('publicgas',R/'experiments/public_gas_mass_audit/matched_runner_original.cpp',R/'experiments/public_gas_mass_audit/runner_original'),
          ('publicgas',R/'experiments/public_gas_mass_audit/matched_runner_diagnostic.cpp',R/'experiments/public_gas_mass_audit/runner_diagnostic')]
def link(job):
 name,p,target=job;target.parent.mkdir(parents=True,exist_ok=True);base,_=libs[name]
 cmd=[cxx,*flags,'-I'+str(base/'include'),str(p),*[str(x) for x in objects[name]],'-o',str(target)]
 if platform.system()=='Linux':cmd+=['-ldl']
 return run(cmd,'link_'+target.name)
with concurrent.futures.ThreadPoolExecutor(max_workers=a.j) as pool:
 for _ in pool.map(link,links):pass
(B/'build_record.json').write_text(json.dumps({'status':'passed','compiler':subprocess.check_output([cxx,'--version'],text=True),'platform':platform.platform(),'flags':flags[:4],'records':log},indent=2)+'\n')
print('Built',len(links),'executables from',len(jobs),'unmodified solver translation units')
