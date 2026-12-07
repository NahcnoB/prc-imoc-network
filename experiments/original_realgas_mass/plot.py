#!/usr/bin/env python3
"""Plot physical pipe-mass balance residual refinement (not solution error)."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter

ROOT=Path(__file__).resolve().parents[2]
EV=ROOT/'evidence/original_realgas_mass'
rows=list(csv.DictReader((EV/'summary.csv').open()))
plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','axes.spines.top':False,
                     'axes.spines.right':False,'pdf.fonttype':42,'ps.fonttype':42})
fig,axes=plt.subplots(1,2,figsize=(8.0,3.5),sharey=True,layout='constrained')
for ax,cfl in zip(axes,(1.,2.)):
    for fluid,color in [('ng','#0072B2'),('h2','#D55E00')]:
        for method,marker,style in [('PRC','o','--'),('PC-PRC','s','-')]:
            group=sorted([r for r in rows if r['fluid']==fluid and r['method']==method and float(r['cfl'])==cfl],key=lambda r:float(r['m']),reverse=True)
            x=[100/float(r['m']) for r in group]
            y=[float(r['worst_pipe_initial_percent']) for r in group]
            ax.loglog(x,y,color=color,ls=style,marker=marker,lw=1.5,ms=5,label=f'{fluid.upper()} {method}')
    ax.set_title(f'Nominal CFL {cfl:g}',fontsize=11)
    ax.set_xlabel('Grid spacing (m)')
    ax.xaxis.set_major_locator(FixedLocator([6.25,12.5,25]))
    ax.xaxis.set_major_formatter(FixedFormatter(['6.25','12.5','25']))
    ax.minorticks_off();ax.grid(True,which='major',alpha=.2)
axes[0].set_ylabel('Worst pipe cumulative mass residual\n(% of its own initial inventory)')
axes[1].legend(fontsize=9,loc='best',frameon=False)
fig.savefig(EV/'pipe_mass_refinement.pdf')
fig.savefig(EV/'pipe_mass_refinement.png',dpi=200)
