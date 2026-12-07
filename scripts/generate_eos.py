#!/usr/bin/env python3
"""Generate new EOS tables; archived table bytes remain the paper's authority."""
from pathlib import Path
import argparse,json,hashlib
import numpy as np
import CoolProp, CoolProp.CoolProp as CP
p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
ng={'Methane':.9307,'Nitrogen':.002,'Ethane':.0449,'Propane':.0153,'IsoButane':.0033,'n-Butane':.0036,'Isopentane':.0002}
meta={}
for fluid,comp in [('ng',ng),('h2',{'Hydrogen':1.})]:
 state=CP.AbstractState('HEOS','&'.join(comp));state.set_mole_fractions(list(comp.values()));state.specify_phase(CP.iphase_gas)
 ps=np.linspace(.5e6,10e6,1901);rho=[]
 for pressure in ps:state.update(CP.PT_INPUTS,float(pressure),283.15);rho.append(state.rhomass())
 f=a.out/(fluid+'_eos.csv');np.savetxt(f,np.column_stack([ps,rho]),delimiter=',',header='pressure_pa,density_kg_m3',comments='')
 meta[fluid]={'temperature_k':283.15,'mole_fractions':comp,'pressure_range_pa':[.5e6,10e6],'knots':1901,'backend':'HEOS imposed gas','CoolProp_version':CoolProp.__version__,'CoolProp_revision':CP.get_global_param_string('gitrevision'),'sha256':hashlib.sha256(f.read_bytes()).hexdigest()}
(a.out/'metadata.json').write_text(json.dumps(meta,indent=2)+'\n')
print('Generated tables. Compare density values with archived tables; software versions can change rounding and EOS output.')
