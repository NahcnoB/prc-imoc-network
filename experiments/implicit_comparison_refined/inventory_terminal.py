"""Separate terminal-inventory diagnostic; never used for timing or selection.

Adds output after integration to a copy of the unchanged timed driver.
Hydraulic solver and original runner remain unchanged.
"""
from pathlib import Path
import csv, hashlib, json, math, os, subprocess
import numpy as np
from campaign import D,R,E,B,sha,dump,now,callrun,loadplan

REFERENCE={f:[D/'reference_terminal'/f'{f}_{z}.json' for z in ['fine','coarse']] for f in ['ng','h2']}

def make_driver():
    original=(D/'runner.cpp').read_text()
    old='std::vector<double>pipe0,pipe_max,pipe_be;'
    new=old+'std::vector<double>final_mass,final_dx;std::vector<std::vector<double>>final_pressure;'
    assert original.count(old)==1
    src=original.replace(old,new)
    old='r.d=s.diagnostics();for(std::size_t k=0;k<old.size();++k)'
    new='r.d=s.diagnostics();for(const auto& p:old){long double v=0;for(std::size_t j=0;j<p.pressure.size();++j)v+=(j==0||j+1==p.pressure.size()?.5:1.)*p.pressure[j];r.final_mass.push_back(double(v*p.area*p.dx/b2));r.final_dx.push_back(p.dx);r.final_pressure.push_back(p.pressure);}for(std::size_t k=0;k<old.size();++k)'
    assert src.count(old)==1
    src=src.replace(old,new)
    old='std::cout<<method<<" dt="'
    new='std::ofstream ff(std::filesystem::path(output)/"terminal_fields.csv");ff<<std::setprecision(17)<<"time_s,pipe_id,x_m,pressure_pa\\n";std::ofstream fm(std::filesystem::path(output)/"terminal_inventory.csv");fm<<std::setprecision(17)<<"time_s,pipe_id,initial_mass_kg,final_mass_kg\\n";for(std::size_t k=0;k<n.pipes.size();++k){fm<<r.d.time<<\',\'<<n.pipes[k].id<<\',\'<<r.pipe0[k]<<\',\'<<r.final_mass[k]<<\'\\n\';for(std::size_t j=0;j<r.final_pressure[k].size();++j)ff<<r.d.time<<\',\'<<n.pipes[k].id<<\',\'<<j*r.final_dx[k]<<\',\'<<r.final_pressure[k][j]<<\'\\n\';}std::cout<<method<<" dt="'
    assert src.count(old)==1
    src=src.replace(old,new);(D/'runner_terminal.cpp').write_text(src)
    env=os.environ.copy();sdk=Path('/Library/Developer/CommandLineTools/SDKs/MacOSX.sdk/usr/include/c++/v1')
    if sdk.exists() and not env.get('CPLUS_INCLUDE_PATH'):env['CPLUS_INCLUDE_PATH']=str(sdk)
    source=B/'source';eigen=os.environ.get('EIGEN3_INCLUDE_DIR') or next((x for x in ['/usr/include/eigen3','/usr/local/include/eigen3','/opt/homebrew/include/eigen3'] if (Path(x)/'Eigen/Core').exists()), None)
    assert eigen, 'Set EIGEN3_INCLUDE_DIR'
    cmd=[os.environ.get('CXX','c++'),'-O3','-DNDEBUG','-std=c++17','-DEIGEN_DONT_PARALLELIZE','-I'+str(source/'include'),'-I'+eigen,str(D/'runner_terminal.cpp'),str(source/'src/gas.cpp'),str(source/'src/gas_io.cpp'),'-o',str(D/'runner_terminal')]
    subprocess.run(cmd,check=True,env=env)
    return dict(original_driver_sha256=sha(D/'runner.cpp'),diagnostic_driver_sha256=sha(D/'runner_terminal.cpp'),binary_sha256=sha(D/'runner_terminal'),build_command=cmd,changes='Output-only additions after both integration timers stop; terminal pressure fields and per-pipe mass. No hydraulic expression changed.')

def ref(path):
    data=json.loads(path.read_text());b2=data['b2_m2_s2'];out={}
    trap=getattr(np,'trapezoid',None) or np.trapz
    for k,p in data['pipes'].items():
        x=np.array(p['distance_m']);v=np.array(p['pressure_pa']);A=math.pi*p['diameter_m']**2/4
        indexes=list(range(0,len(x),2))
        if indexes[-1]!=len(x)-1:indexes.append(len(x)-1)
        mass=float(A/b2*trap(v,x));coarse=float(A/b2*trap(v[indexes],x[indexes]));m0=float(A*trap(p['initial_density_kg_m3'],p['initial_x_m']))
        out[k]=dict(final_mass_kg=mass,initial_mass_kg=m0,export_2km_minus_1km_kg=coarse-mass,export_dx_m=float(max(np.diff(x))))
    return dict(path=str(path.resolve().relative_to(R)),terminal_time_s=data['terminal_time_s'],b2_m2_s2=b2,pipes=out,commit=data['commit'],native_grid=data['native_grid'],source_sha256=data['source_sha256'],curated_reference_sha256=sha(path))

def main():
    loadplan();assert not(E/'terminal_inventory_summary.json').exists()
    manifest=make_driver();configs=json.loads((E/'timing_plan.json').read_text())['configs'];out=E/'terminal_runs';out.mkdir(exist_ok=True)
    for c in configs:
        dest=out/c['name'];callrun(D/'runner_terminal',B/'inputs',c['fluid'],c['method'],c['dt'],dest)
        for f in ['nodes.csv','pipes.csv']:assert sha(dest/f)==sha(E/'screen'/c['name']/f),(c['name'],f)
    references={f:[ref(p) for p in paths] for f,paths in REFERENCE.items()};rows=[];summary=[]
    for c in configs:
        f=c['fluid'];rf,rc=references[f];rr=list(csv.DictReader((out/c['name']/'terminal_inventory.csv').open()));cr=[]
        for r in rr:
            k=r['pipe_id'];a=rf['pipes'][k];co=rc['pipes'][k];mi=float(r['initial_mass_kg']);mf=float(r['final_mass_kg']);er=mf-a['final_mass_kg'];ei=mi-a['initial_mass_kg'];norm=a['initial_mass_kg']
            z=dict(name=c['name'],fluid=f,method=c['method'],dt=c['dt'],pipe_id=k,method_time_s=float(r['time_s']),reference_time_s=rf['terminal_time_s'],initial_method_kg=mi,initial_reference_kg=norm,initial_difference_kg=ei,initial_abs_error_pct=100*abs(ei)/norm,terminal_method_kg=mf,terminal_reference_kg=a['final_mass_kg'],terminal_signed_error_kg=er,terminal_abs_error_pct=100*abs(er)/norm,inventory_change_error_kg=er-ei,inventory_change_abs_error_pct=100*abs(er-ei)/norm,reference_refinement_signed_difference_kg=a['final_mass_kg']-co['final_mass_kg'],reference_refinement_abs_pct=100*abs(a['final_mass_kg']-co['final_mass_kg'])/norm,export_quadrature_signed_difference_kg=a['export_2km_minus_1km_kg'],export_quadrature_abs_pct=100*abs(a['export_2km_minus_1km_kg'])/norm)
            rows.append(z);cr.append(z)
        m0=sum(r['initial_reference_kg'] for r in cr);err=sum(r['terminal_signed_error_kg'] for r in cr);err0=sum(r['initial_difference_kg'] for r in cr)
        summary.append(dict(**c,reference_initial_total_kg=m0,terminal_signed_global_error_kg=err,terminal_global_abs_error_pct=100*abs(err)/m0,terminal_worst_pipe_abs_error_pct=max(r['terminal_abs_error_pct'] for r in cr),initial_global_abs_error_pct=100*abs(err0)/m0,initial_worst_pipe_abs_error_pct=max(r['initial_abs_error_pct'] for r in cr),change_global_abs_error_pct=100*abs(err-err0)/m0,change_worst_pipe_abs_error_pct=max(r['inventory_change_abs_error_pct'] for r in cr)))
    for fn,data in [('terminal_inventory_pipes.csv',rows),('terminal_inventory_selection.csv',summary)]:
        with(E/fn).open('w') as fp:w=csv.DictWriter(fp,fieldnames=data[0]);w.writeheader();w.writerows(data)
    dump(E/'terminal_inventory_summary.json',dict(completed_utc=now(),scope='Terminal-only EOS physical inventory error; independent from the inventory-flux consistency gate and not used in selection. References use archived 1-km spatial export, not native-grid inventory. Sensitivities are indicators, not bounds.',driver=manifest,references=references,rows=summary,source_hashes_unchanged=True,all_node_and_pipe_outputs_identical=True))
    loadplan()
    for r in summary:print(r['name'],'terminal global/pipe %',r['terminal_global_abs_error_pct'],r['terminal_worst_pipe_abs_error_pct'],'initial global/pipe %',r['initial_global_abs_error_pct'],r['initial_worst_pipe_abs_error_pct'],flush=True)

if __name__=='__main__':main()
