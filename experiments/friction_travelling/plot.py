from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

D=Path(__file__).resolve().parent
rows=json.loads((D/'results.json').read_text())['results']
plt.rcParams.update({'font.size':9.5,'axes.labelsize':10,'legend.fontsize':8.5,
                     'font.family':'DejaVu Sans','pdf.fonttype':42,'ps.fonttype':42})
fig,axes=plt.subplots(2,2,figsize=(8,5.8),layout='constrained')
styles={0:('#0072B2','o','Darcy'),25:('#D55E00','s',r'Smooth source, $\epsilon=25$ kg/s'),
        150:('#009E73','^',r'Smooth source, $\epsilon=150$ kg/s')}
for eps,(color,marker,label) in styles.items():
    rr=[r for r in rows if r['epsilon_kg_s']==eps and r['timeset']=='primary']
    points=[(r['grids_m'][0],r['coarse']) for r in rr]+[(rr[-1]['grids_m'][1],rr[-1]['fine'])]
    for ax,variable,unit in [(axes[0,0],'p','Pa'),(axes[0,1],'M','kg/s')]:
        xx=[10*m for m,d in points]
        yy=[next(q[variable+'_max'] for q in d['per_time'] if q['tau']==.5) for m,d in points]
        ax.loglog(xx,yy,color=color,marker=marker,ms=4,lw=1.4,label=label)
        if eps==150:
            ref=yy[-1]*(np.array(xx)/xx[-1])**-2
            ax.loglog(xx,ref,'k:',lw=1,label=r'$N^{-2}$ reference')
        ax.set_xlabel('Coarser-grid reaches, N')
        ax.set_ylabel(('Pressure' if variable=='p' else 'Mass-flow')+f' difference ({unit})')
        ax.grid(True,which='both',color='.88',lw=.55)
        ax.set_title(('(a)' if variable=='p' else '(b)')+r' Shared-node maximum difference at $\tau=0.5$',fontsize=9.5)
    for ax,variable in [(axes[1,0],'p'),(axes[1,1],'M')]:
        per=rr[-1]['per_time_orders']
        ax.plot([r['tau'] for r in per],[r[variable+'_max'] for r in per],
                color=color,marker=marker,lw=1.4,ms=4,label=label)
        ax.set_xlabel(r'Snapshot time, $\tau=ct/L$')
        ax.set_ylabel('Observed maximum-norm order')
        ax.grid(True,color='.88',lw=.55)
        ax.set_title(('(c) Pressure' if variable=='p' else '(d) Mass flow')+'; N = 1280/2560/5120',fontsize=9.5)
for ax in axes[1]:ax.axhline(2,color='k',ls=':',lw=1)
axes[0,0].legend(loc='lower left',frameon=False)
fig.savefig(D/'travelling_refinement.pdf')
fig.savefig(D/'travelling_refinement.png',dpi=220)
