"""Rebuild the independent EOS probe and compare it with density PCHIP."""
from pathlib import Path
import tempfile,subprocess,os,json,io
import numpy as np
from scipy.interpolate import PchipInterpolator
D=Path(__file__).resolve().parent;W=D.parent
rows=[]
with tempfile.TemporaryDirectory(prefix='pc_eos_probe_') as tmp:
 probe=Path(tmp)/'probe'
 subprocess.run([os.environ.get('CXX','c++'),'-O2','-std=c++17','-I'+str(W/'solver/include'),str(D/'eos_probe.cpp'),str(W/'solver/src/gas_properties.cpp'),'-o',str(probe)],check=True)
 for fluid in ['ng','h2']:
  table=W/'harness'/f'{fluid}_eos.csv';raw=np.loadtxt(table,delimiter=',',skiprows=1);rho=PchipInterpolator(raw[:,0],raw[:,1])
  s=subprocess.check_output([str(probe),str(table)],text=True);a=np.loadtxt(io.StringIO(s),delimiter=',')
  rows.append({'fluid':fluid,'points':len(a),'max_abs_density_difference_kg_m3':float(np.max(abs(a[:,1]-rho(a[:,0])))),'max_relative_chi_difference':float(np.max(abs(a[:,2]-rho.derivative()(a[:,0]))/abs(rho.derivative()(a[:,0]))))})
(D/'cpp_scipy_eos_recomputed.json').write_text(json.dumps(rows,indent=2)+'\n')
print(rows)
