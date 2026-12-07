"""Generate diagnostic-only smooth Darcy source; frozen PRC stencil stays intact."""
from pathlib import Path
import hashlib,json,difflib
D=Path(__file__).resolve().parent
S=D.parent/'friction_diagnostics/solver'
p=S/'src/gas.cpp';original=p.read_text();s=original
old='''        const auto& p=net_.pipes[k];
        if(!net_.eos&&!net_.mixture_eos&&p.friction_model==FrictionModel::Fixed) {'''
new='''        const auto& p=net_.pipes[k];
        // DIAGNOSTIC: fixed-epsilon smooth Darcy law, not a production model change.
        require(p.friction_model==FrictionModel::Fixed,"smooth diagnostic needs fixed f");
        const auto e=material(k,j,pressure);
        constexpr double eps=SMOOTH_DARCY_EPS;
        static_assert(eps>=0,"epsilon must be nonnegative");
        const double radius=std::hypot(m,eps);
        const double coeff=p.friction/(2*p.diameter*state_[k].area*p.efficiency*e.density);
        const double value=coeff*m*radius;
        const double derivative=radius>0?coeff*(radius+m*m/radius):0;
        return {value,derivative,-value*e.drho_dp/e.density};
        if(!net_.eos&&!net_.mixture_eos&&p.friction_model==FrictionModel::Fixed) {'''
# Put the retained reference implementation in its own unreachable scope so
# diagnostic coefficient variable names cannot shadow declarations below.
new=new.replace('        // DIAGNOSTIC:', '        { // DIAGNOSTIC:').replace('        if(!net_.eos', '        }\n        if(!net_.eos')
assert s.count(old)==2;s=s.replace(old,new)
start='''        if(p.friction_model==FrictionModel::Fixed) {
            const double r=(net_.eos||net_.mixture_eos)?'''
end='''        } else {
            double lo=0,hi=std::abs(rhs),magnitude=hi;'''
for _ in range(2):
 a=s.index(start);z=s.index(end,a)+len(end)
 s=s[:a]+'''        { // Monotone safeguarded Newton inverse of the diagnostic source.
            double lo=0,hi=std::abs(rhs),magnitude=hi;'''+s[z:]
s=s.replace('Colebrook characteristic inverse did not converge','smooth Darcy characteristic inverse did not converge')
(D/'build').mkdir(exist_ok=True)
(D/'build/gas_smooth.cpp').write_text(s)
(D/'smooth_source.diff').write_text(''.join(difflib.unified_diff(original.splitlines(True),s.splitlines(True),fromfile='frozen/src/gas.cpp',tofile='diagnostic/gas_smooth.cpp')))
files=[p,*sorted((S/'include').rglob('*.hpp')),*[S/'src'/v for v in ['gas_properties.cpp','gas_mixture_properties.cpp','gas_composition.cpp']],D.parent/'friction_diagnostics/harness/periodic_runner.cpp',D.parent/'friction_diagnostics/harness/ng_eos.csv']
(D/'source_manifest.json').write_text(json.dumps({'source_sha256':hashlib.sha256(original.encode()).hexdigest(),'generated_sha256':hashlib.sha256(s.encode()).hexdigest(),'source_files':[{'path':str(v.relative_to(D.parent.parent)),'sha256':hashlib.sha256(v.read_bytes()).hexdigest()} for v in files]},indent=2)+'\n')

# Extend only diagnostic initialization, not the time-advancing equations.
import shutil
shutil.copytree(S/'include',D/'build/include',dirs_exist_ok=True)
h=D/'build/include/v50/gas.hpp';hs=h.read_text()
marker='    std::vector<double> initial_y; // Experimental mixture path requires reaches+1 values.'
assert hs.count(marker)==1
hs=hs.replace(marker,marker+'\n    std::vector<double> diagnostic_initial_mass_flows; // Periodic diagnostic only.')
h.write_text(hs)
marker='        s.pressure.resize(static_cast<std::size_t>(cells)+1);s.mass_flow.assign(s.pressure.size(),p.initial_mass_flow);'
assert s.count(marker)==1
s=s.replace(marker,marker+"""
        if(!p.diagnostic_initial_mass_flows.empty()) {
            require(p.start==p.end,"diagnostic nonuniform flow is periodic only");
            require(p.diagnostic_initial_mass_flows.size()==s.mass_flow.size(),"initial flow size mismatch");
            s.mass_flow=p.diagnostic_initial_mass_flows;
            require(s.mass_flow.front()==p.initial_mass_flow&&s.mass_flow.back()==p.initial_mass_flow,"initial flow endpoints mismatch");
            for(double value:s.mass_flow)require(std::isfinite(value),"initial flow must be finite");
        }""")
# Initial Mach guard must see the actual new initial field.
assert s.count('std::abs(p.initial_mass_flow)')==4
# The first occurrence is the unchanged junction flow-scale check; the three
# local Mach expressions are the only substitutions.
s=s.replace('mach=std::abs(p.initial_mass_flow)', 'mach=std::abs(s.mass_flow[j])')
(D/'build/gas_smooth.cpp').write_text(s)
hr=S.parent/'harness/periodic_runner.cpp';orig_harness=hr.read_text();harness=orig_harness
marker='  for(int j=0;j<=p.reaches;++j)p.initial_pressures[j]=p0+ia*std::sin(2*pi*j/p.reaches);'
assert harness.count(marker)==1
harness=harness.replace(marker,marker+"""
  const double factor=args.count("--flow-wave-factor")?std::stod(args.at("--flow-wave-factor")):1.;
  p.diagnostic_initial_mass_flows.resize(p.reaches+1);
  const double flow_amplitude=factor*(pi*p.diameter*p.diameter/4)*ia/c0;
  for(int j=0;j<=p.reaches;++j)p.diagnostic_initial_mass_flows[j]=p.initial_mass_flow+flow_amplitude*std::sin(2*pi*j/p.reaches);
  p.diagnostic_initial_mass_flows.front()=p.initial_mass_flow;
  p.diagnostic_initial_mass_flows.back()=p.initial_mass_flow;
""")
harness=harness.replace('Initial sine pressure and uniform mass flow are supplied by CLI.','Initial sine pressure and sine mass flow are supplied by CLI.')
(D/'build/wave_runner.cpp').write_text(harness)
(D/'initialization.diff').write_text(''.join(difflib.unified_diff((S/'include/v50/gas.hpp').read_text().splitlines(True),hs.splitlines(True),fromfile='frozen/include/v50/gas.hpp',tofile='diagnostic/include/v50/gas.hpp'))+''.join(difflib.unified_diff(orig_harness.splitlines(True),harness.splitlines(True),fromfile='original/periodic_runner.cpp',tofile='diagnostic/wave_runner.cpp')))
(D/'solver.diff').write_text(''.join(difflib.unified_diff(original.splitlines(True),s.splitlines(True),fromfile='frozen/src/gas.cpp',tofile='diagnostic/gas_smooth.cpp')))
manifest={'source_files':[{'path':str(v.relative_to(D.parent.parent)),'sha256':hashlib.sha256(v.read_bytes()).hexdigest()} for v in files], 'generated_files':[{'path':str(v.relative_to(D)),'sha256':hashlib.sha256(v.read_bytes()).hexdigest()} for v in [D/'build/gas_smooth.cpp',h,D/'build/wave_runner.cpp']], 'scope':'Diagnostic source regularization plus periodic nonuniform initial mass-flow vector; time-stepping stencil, pressure assembly, PC stages and condensation unchanged.'}
(D/'source_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
