from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
D=Path(__file__).resolve().parent
r=json.loads((D/'results.json').read_text())['results']
plt.rcParams.update({'font.size':10,'axes.labelsize':10,'axes.titlesize':11,'legend.fontsize':9,'pdf.fonttype':42,'ps.fonttype':42})
fig,ax=plt.subplots(1,2,figsize=(7.2,3.1),layout='constrained')
for eps,label,col,marker,linestyle in [(0,'Darcy', '#225ea8','o','-'),(25,r'Smooth control ($\epsilon=25$ kg/s)','#d95f0e','x','--')]:
 rows=[v for v in r if v['eps_kg_s']==eps and v['timeset']=='primary']
 x=[100/v['grids'][-1] for v in rows]
 for a,key in zip(ax,['p_max','M_max']):a.plot(x,[v['orders'][key] for v in rows],label=label,color=col,marker=marker,ls=linestyle,ms=6,lw=1.5)
for a,title in zip(ax,['(a) Pressure','(b) Mass flow']):
 a.axhline(2,color='.4',lw=.8,ls=':');a.set_xscale('log',base=2);a.set_xticks([1.5625,.78125,.390625],['1.56','0.78','0.39']);a.invert_xaxis();a.set_xlabel('Finest spacing in triplet (m)');a.set_ylabel('Observed maximum-norm order');a.set_title(title,loc='left');a.grid(axis='y',alpha=.2);a.set_ylim(1.7,2.07)
ax[0].legend(loc='lower right',frameon=False)
fig.savefig(D/'refinement_control.pdf');fig.savefig(D/'refinement_control.png',dpi=200)
