#!/usr/bin/env python3
"""Fixed 5 km mesh: exploratory pipewise residual criterion, no new solver runs."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE=Path(__file__).resolve().parent
rows=list(csv.DictReader((HERE/'summary.csv').open()))
plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','axes.spines.top':False,
                     'axes.spines.right':False,'pdf.fonttype':42,'ps.fonttype':42})
fig,axes=plt.subplots(1,2,figsize=(8,3.5),sharey=True,layout='constrained')
for ax,fluid,selected in zip(axes,('ng','h2'),(18.,6.)):
    prc=sorted([r for r in rows if r['fluid']==fluid and r['method']=='prc'],key=lambda r:float(r['dt']))
    moc=next(r for r in rows if r['fluid']==fluid and r['method']=='moc')
    ax.plot([float(r['dt']) for r in prc],[float(r['worst_pipe_initial_pct']) for r in prc],
            'o-',ms=4,lw=1.3,color='#0072B2',label='PRC tested steps')
    ax.plot(float(moc['dt']),float(moc['worst_pipe_initial_pct']),'s',color='#D55E00',ms=6,label='MOC, nominal CFL 1')
    r=next(r for r in prc if float(r['dt'])==selected)
    ax.plot(selected,float(r['worst_pipe_initial_pct']),'*',color='#009E73',ms=11,label='Selected local-criterion PRC')
    ax.axhline(.1,ls='--',lw=1,color='0.35',label='Added pipewise criterion')
    ax.set_xlabel('Nominal time step (s)');ax.set_title('Natural gas' if fluid=='ng' else 'Hydrogen')
    ax.set_ylim(0,.30);ax.grid(alpha=.15)
axes[0].set_ylabel('Worst pipe cumulative mass residual\n(% of its own initial inventory)')
axes[1].legend(loc='upper left',fontsize=8,frameon=False)
fig.savefig(HERE/'pipe_sensitivity.pdf')
fig.savefig(HERE/'pipe_sensitivity.png',dpi=200)
