#!/usr/bin/env python3
from pathlib import Path
import csv,json,hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
root=Path(__file__).resolve().parents[2];out=root/'evidence/composition_diffusion';runs=out/'runs'

def read(name,file='fields.csv'):
 a=np.genfromtxt(runs/name/file,delimiter=',',names=True)
 if file=='fields.csv':a=np.sort(a,order=['t','pipe','x'])
 return a

def metric(a,b,h,g):
 assert np.array_equal(a['t'],b['t']) and np.array_equal(a['pipe'],b['pipe']) and np.array_equal(a['x'],b['x'])
 assert np.array_equal(a['weight'],b['weight']) and np.array_equal(h['t'],g['t'])
 r={}
 for key in ('p','M','y'):
  d=a[key]-b[key];r[key+'_rms']=float(np.sqrt(np.average(d*d,weights=a['weight'])));r[key+'_max']=float(np.max(abs(d)));r[key+'_l1']=float(np.average(abs(d),weights=a['weight']))
 d=h['H2']-g['H2'];r['H2_rms']=float(np.sqrt(np.mean(d*d)));r['H2_max']=float(np.max(abs(d)));r['H2_final']=float(d[-1]);r['H2_max_pct_peak']=100*r['H2_max']/float(max(g['H2']));r['M_rms_pct_20']=100*r['M_rms']/20;r['p_rms_pct_6MPa']=100*r['p_rms']/6e6
 return r

def write(name,rows):
 with (out/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

records=[];paired=[];sensitivity=[];orders=[];diagnostics=[]
for forcing in ('smooth','sharp','rapid'):
 levels=list(range(6)) if forcing!='rapid' else [2,4,5]
 refname=f'{forcing}_muscl_rk2_L6';ref=read(refname);href=read(refname,'history.csv')
 for scheme in ('legacy','upwind_rk2','muscl_rk2'):
  for l in levels:
   name=f'{forcing}_{scheme}_L{l}';a=read(name);h=read(name,'history.csv')
   records.append(dict(forcing=forcing,scheme=scheme,level=l,dx=25/2**l,dt=1/2**l,**metric(a,ref,h,href)))
   dd=read(name,'summary.csv');diagnostics.append(dict(forcing=forcing,scheme=scheme,**{k:float(dd[k]) for k in dd.dtype.names}))
  for l in (range(4) if forcing!='rapid' else [4]):
   d0=metric(read(f'{forcing}_{scheme}_L{l}'),read(f'{forcing}_{scheme}_L{l+1}'),read(f'{forcing}_{scheme}_L{l}','history.csv'),read(f'{forcing}_{scheme}_L{l+1}','history.csv'))
   d1=metric(read(f'{forcing}_{scheme}_L{l+1}'),read(f'{forcing}_{scheme}_L{l+2}'),read(f'{forcing}_{scheme}_L{l+1}','history.csv'),read(f'{forcing}_{scheme}_L{l+2}','history.csv'))
   orders.append(dict(forcing=forcing,scheme=scheme,coarse_level=l,coarse_dx=25/2**l,**{k:float(np.log2(d0[k]/d1[k])) for k in ('p_rms','M_rms','y_rms','H2_rms')}))
 # Paired differences need no fine reference; include every available common level.
 paired_levels=levels if forcing!='rapid' else [2,4,5,6]
 for l in paired_levels:
  a=f'{forcing}_upwind_rk2_L{l}';b=f'{forcing}_muscl_rk2_L{l}'
  paired.append(dict(forcing=forcing,comparison='spatial_flux_only',level=l,dx=25/2**l,dt=1/2**l,**metric(read(a),read(b),read(a,'history.csv'),read(b,'history.csv'))))
  a=f'{forcing}_legacy_L{l}';b=f'{forcing}_upwind_rk2_L{l}'
  paired.append(dict(forcing=forcing,comparison='transport_temporal_quadrature',level=l,dx=25/2**l,dt=1/2**l,**metric(read(a),read(b),read(a,'history.csv'),read(b,'history.csv'))))
 for name in ([f'{forcing}_muscl_rk2_L5',f'{forcing}_legacy_L6']+([f'{forcing}_upwind_rk2_L6'] if forcing=='rapid' else [])):
  sensitivity.append(dict(forcing=forcing,comparison=name+' minus '+refname,**metric(read(name),ref,read(name,'history.csv'),href)))
write('errors_vs_refined_muscl.csv',records);write('same_hydraulics_sensitivity.csv',paired);write('self_convergence_orders.csv',orders);write('reference_sensitivity.csv',sensitivity);write('diagnostics.csv',diagnostics)
controls=[]
for scheme in ('legacy','upwind_rk2','muscl_rk2'):
 a=read(f'smooth_{scheme}_L2_reverse');b=read(f'smooth_{scheme}_L2')
 controls.append(dict(scheme=scheme,test='orientation',p=float(np.max(abs(a['p']-b['p']))),M=float(np.max(abs(a['M']-b['M']))),y=float(np.max(abs(a['y']-b['y'])))))
 a=read(f'constant_{scheme}_L2');b=a[a['t']==0]
 controls.append(dict(scheme=scheme,test='constant_hold',**{k:float(np.max(abs(a[k].reshape(-1,len(b))-b[k]))) for k in ('p','M','y')}))
write('control_tests.csv',controls)
# Full guard diagnostics include both reference levels and all orientation/hold controls.
all_diagnostics=[]
for folder in sorted(runs.iterdir()):
 if not (folder/'summary.csv').exists():continue
 dd=read(folder.name,'summary.csv');all_diagnostics.append(dict(run=folder.name,**{k:float(dd[k]) for k in dd.dtype.names}))
write('all_run_diagnostics.csv',all_diagnostics)
# Check that hydraulic implementation is byte-identical to frozen source.
manifest=json.loads((out/'source_hashes_before.json').read_text());copy=root/'experiments/composition_diffusion/solver';original=root/'experiments/pc_network/solver'
check={k:dict(frozen_unchanged=hashlib.sha256((original/k).read_bytes()).hexdigest()==v,experiment_identical=hashlib.sha256((copy/k).read_bytes()).hexdigest()==v) for k,v in manifest.items()}
assert all(v['frozen_unchanged'] for v in check.values());assert all(v['experiment_identical'] for k,v in check.items() if k!='src/gas_composition.cpp')
(out/'source_hash_audit.json').write_text(json.dumps(check,indent=2)+'\n')
# Publication figure: four separate physical quantities, same grids and comparator.
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.labelsize':8,'axes.titlesize':8,'legend.fontsize':7,'xtick.labelsize':7,'ytick.labelsize':7,'pdf.fonttype':42,'ps.fonttype':42,'axes.linewidth':.6,'savefig.dpi':400})
fig,axes=plt.subplots(2,2,figsize=(6.8,4.65),layout='constrained');colors={'legacy':'#0072B2','upwind_rk2':'#D55E00','muscl_rk2':'#009E73'};labels={'legacy':'Original upwind','upwind_rk2':'Upwind + RK2 control','muscl_rk2':'MUSCL + RK2 control'}
for ax,key,title in zip(axes.flat,['p_rms','M_rms','y_rms','H2_rms'],['(a) Pressure RMS difference (Pa)','(b) Mass-flow RMS difference (kg s$^{-1}$)','(c) Mole-fraction RMS difference','(d) H$_2$ inventory RMS difference (kg)']):
 for forcing,style in [('smooth','-'),('rapid','--')]:
  for scheme in colors:
   rr=[r for r in records if r['forcing']==forcing and r['scheme']==scheme]
   ax.loglog([r['dx'] for r in rr],[r[key] for r in rr],style,color=colors[scheme],marker='o' if forcing=='smooth' else 's',markersize=3,lw=1.1)
 ax.set_title(title,loc='left');ax.set_xlabel('Hydraulic grid spacing, $\Delta x$ (m)');ax.grid(which='major',alpha=.2);ax.invert_xaxis()
handles=[Line2D([0],[0],color=colors[s],lw=1.5,label=labels[s]) for s in colors]+[Line2D([0],[0],color='.3',marker='o',lw=1,label='Smooth supply'),Line2D([0],[0],color='.3',ls='--',marker='s',lw=1,label='2-s ramp')]
fig.legend(handles=handles,loc='outside lower center',ncol=3,frameon=False)
fig.savefig(out/'composition_diffusion_propagation.pdf',bbox_inches='tight');fig.savefig(out/'composition_diffusion_propagation.png',bbox_inches='tight');plt.close(fig)
# Profile supplement figure at 160 s, on the short path, showing nonuniform errors.
fig,axes=plt.subplots(2,2,figsize=(6.8,4.65),layout='constrained')
for col,forcing in enumerate(('smooth','rapid')):
 ref=read(f'{forcing}_muscl_rk2_L6','profiles.csv');ref=ref[(ref['t']==160)&(ref['pipe']==3)]
 for row,key in enumerate(('y','M')):
  ax=axes[row,col];ax.plot(ref['x'],ref[key],color='k',lw=1.4,label='Refined control')
  for scheme in colors:
   a=read(f'{forcing}_{scheme}_L2','profiles.csv');a=a[(a['t']==160)&(a['pipe']==3)]
   ax.plot(a['x'],a[key],color=colors[scheme],lw=1.0,label=labels[scheme])
  ax.set_xlabel('Distance along pipe B–D (m)');ax.set_ylabel('H$_2$ mole fraction' if key=='y' else 'Mass flow (kg s$^{-1}$)');ax.set_title(('Smooth' if forcing=='smooth' else '2-s ramp')+' supply, $t=160$ s',loc='left');ax.grid(alpha=.2)
fig.legend(*axes[0,0].get_legend_handles_labels(),loc='outside lower center',ncol=2,frameon=False);fig.savefig(out/'composition_profiles.pdf',bbox_inches='tight');fig.savefig(out/'composition_profiles.png',bbox_inches='tight');plt.close(fig)
# Small reproducible topology diagram.
fig,ax=plt.subplots(figsize=(6.8,1.7),layout='constrained');pos={'S':(0,0),'A':(1,0),'B':(2,.65),'C':(2,-.65),'D':(3,0),'T':(4,0)}
for a,b,L,q in [('S','A',100,20),('A','B',100,20*np.sqrt(1.5)/(1+np.sqrt(1.5))),('A','C',150,20/(1+np.sqrt(1.5))),('B','D',100,20*np.sqrt(1.5)/(1+np.sqrt(1.5))),('C','D',150,20/(1+np.sqrt(1.5))),('D','T',100,20)]:
 x,y=pos[a];xx,yy=pos[b];ax.annotate('',(xx,yy),(x,y),arrowprops={'arrowstyle':'->','color':'#0072B2','lw':1.4,'shrinkA':10,'shrinkB':10});ax.text((x+xx)/2,(y+yy)/2+(.16 if y+yy>=0 else -.2),f'{L} m',ha='center',va='center',fontsize=8)
for k,(x,y) in pos.items():ax.scatter([x],[y],s=150,c='white',edgecolors='k',zorder=3);ax.text(x,y,k,ha='center',va='center',fontsize=8)
ax.text(0,-.5,'6 MPa; $y_{in}(t)$',ha='center',fontsize=8);ax.text(4,-.5,'20 kg s$^{-1}$',ha='center',fontsize=8);ax.set_xlim(-.45,4.45);ax.set_ylim(-.92,.92);ax.axis('off');fig.savefig(out/'composition_loop_topology.pdf',bbox_inches='tight');fig.savefig(out/'composition_loop_topology.png',bbox_inches='tight');plt.close(fig)
print('coarse records',json.dumps([r for r in records if r['level'] in (0,2,4)],indent=2))
print('ref sensitivity',json.dumps(sensitivity,indent=2))
print('controls',json.dumps(controls,indent=2))
