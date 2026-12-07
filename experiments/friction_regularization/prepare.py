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
