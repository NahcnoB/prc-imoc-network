"""Paired friction/source-free evidence, with no extrapolated reference values."""
from pathlib import Path
import csv, json, math, importlib.util
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from analyze import read_run, read_reference, error

W = Path(__file__).resolve().parent
KEYS = ['p_rms','p_max','M_rms','M_max']
sourcefree = json.loads((W/'sourcefree_summary/paired_summary.json').read_text())
plotrows, refrows = list(sourcefree['plotrows']), list(sourcefree['reference_rows'])
for friction, folder, refread in [(.01,W,read_reference)]:
    for fluid in ['ng','h2']:
        for top in ['star','loop']:
            refs = {m:refread(fluid,top,m) for m in [128,256]}
            for c in [.5,1,2,4]:
                # Limit CFL=1 friction reference comparisons before the reference floor.
                last = (32 if c<=1 else 128) if friction==0 else (16 if c==1 else 64 if c==.5 else 128)
                curve = []
                for m in [1,2,4,8,16,32,64,128]:
                    if m>last: continue
                    a,pipes = read_run(folder/'runs'/f'{fluid}_{top}_pc_m{m}_cfl{c:g}')
                    e = error(a,refs[256],pipes)['pooled']
                    row = dict(fluid=fluid,topology=top,cfl=c,m=m,friction=friction,**e)
                    plotrows.append(row); curve.append(row)
                sampled = {}
                for mref in [128,256]:
                    sampled[mref] = {t:[{k:b[k][::((len(b['x'])-1)//(len(aa['x'])-1))] for k in ['x','p','M']} for aa,b in zip(a[t],refs[mref][t])] for t in a}
                sens = error(sampled[128],sampled[256],pipes)['pooled']
                refrows.append(dict(fluid=fluid,topology=top,cfl=c,friction=friction,m_pair=[last//2,last],
                    errors=[{k:r[k] for k in KEYS} for r in curve[-2:]],
                    order={k:math.log2(curve[-2][k]/curve[-1][k]) for k in KEYS},
                    reference_difference=sens,
                    reference_change_fraction={k:sens[k]/curve[-1][k] for k in KEYS}))

plt.rcParams.update({'font.family':'Arial','font.size':8,'axes.labelsize':8,'axes.titlesize':9,
    'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'pdf.fonttype':42,
    'ps.fonttype':42,'axes.linewidth':.6,'lines.linewidth':1.0,'mathtext.fontset':'dejavusans'})
fig,axs=plt.subplots(4,2,figsize=(150/25.4,193/25.4))
fig.subplots_adjust(left=.115,right=.985,bottom=.065,top=.935,hspace=.49,wspace=.35)
colors={.5:'#2469A0',1:'#D55E00',2:'#008375',4:'#9C4092'}
markers={.5:'o',1:'s',2:'^',4:'v'}
for row,(fluid,friction) in enumerate([('ng',0.),('ng',.01),('h2',0.),('h2',.01)]):
    data = [v for v in plotrows if v['fluid']==fluid and v['friction']==friction]
    for top in ['star','loop']:
        for c in [.5,1,2,4]:
            rr=[v for v in data if v['topology']==top and v['cfl']==c]
            for col,key in enumerate(['p_max','M_max']):
                axs[row,col].loglog([v['m'] for v in rr],[v[key] for v in rr],color=colors[c],
                    linestyle='-' if top=='star' else '--',marker=markers[c],markersize=2.8,
                    markerfacecolor=colors[c] if top=='star' else 'white',markeredgewidth=.65)
    for col,key in enumerate(['p_max','M_max']):
        ax=axs[row,col]; ax.set_xlim(.85,155)
        ax.set_xticks([1,4,16,64,128],labels=['1','4','16','64','128']); ax.minorticks_off()
        ax.grid(True,which='major',color='#e1e4e7',linewidth=.4);ax.set_axisbelow(True)
        title=('NG' if fluid=='ng' else r'H$_2$')+f', $f={friction:g}$'
        ax.set_title(f'({"abcdefgh"[row*2+col]}) '+title,loc='left',pad=5)
        ax.set_ylabel('Pressure error (Pa)' if col==0 else 'Mass-flow error (kg/s)')
        if row==3: ax.set_xlabel('Refinement factor, $m$')
        g=next(v[key] for v in data if v['topology']=='loop' and v['cfl']==4 and v['m']==32)*3.0
        ax.loglog([32,128],[g,g/16],':',color='#555555',linewidth=1.)
        ax.annotate('2',xy=(58,g*(32/58)**2),xytext=(3,3),textcoords='offset points',color='#555555',fontsize=8)
        ax.set_xticks([1,4,16,64,128],labels=['1','4','16','64','128']); ax.minorticks_off()
handles=[Line2D([],[],color=colors[c],marker=markers[c],markersize=3,linewidth=1,label=f'CFL {c:g}') for c in [.5,1,2,4]]
handles += [Line2D([],[],color='#333333',linestyle=l,linewidth=1,label=n) for l,n in [('-','Star'),('--','Loop')]]
fig.legend(handles=handles,ncol=6,loc='upper center',bbox_to_anchor=(.52,.99),frameon=False,handlelength=1.5,columnspacing=.9)
for ext in ['pdf','png']: fig.savefig(W/f'artwork/pc-network-convergence.{ext}',dpi=240)
plt.close(fig)

selfrows=[]
for row in csv.DictReader((W/'audit/sourcefree_self_for_table.csv').open()):
    selfrows.append(dict(fluid=row['fluid'],topology=row['topology'],cfl=float(row['nominal_CFL']),friction=0.,
        m_triple=[int(row[k]) for k in ['m0','m1','m2']],order={k:float(row['r_self_'+k]) for k in KEYS}))
for row in csv.DictReader((W/'audit/network_self_last_pairs.csv').open()):
    m=int(row['m_coarse'])
    selfrows.append(dict(fluid=row['fluid'],topology=row['topology'],cfl=float(row['nominal_CFL']),friction=.01,
        m_triple=[m//2,m,int(row['m_fine'])],order={k:float(row['order_'+k]) for k in KEYS}))
assert len(selfrows)==32 and len(refrows)==32
lines=[]
for f in [0.,.01]:
    lines.append(r'\multicolumn{8}{l}{Darcy friction $f='+f'{f:g}'+r'$}\\')
    for r in selfrows:
        if r['friction']!=f: continue
        fluid='NG' if r['fluid']=='ng' else 'H$_2$';top=r['topology'].title()
        triple='/'.join(str(v) for v in r['m_triple'])
        lines.append(f'{fluid}&{top}&{r["cfl"]:g}&{triple}&'+'&'.join(f'{r["order"][k]:.2f}' for k in KEYS)+r'\\')
    if f==0:lines.append(r'\midrule')
(W/'orders_rows.tex').write_text('\n'.join(lines)+'\n')
(W/'artwork/plot_data.json').write_text(json.dumps(plotrows,indent=2)+'\n')
(W/'final_results.json').write_text(json.dumps({'rows':[r for r in selfrows if r['friction']==.01],
    'sourcefree_self_rows':[r for r in selfrows if r['friction']==0], 'reference_rows':refrows,
    'interpretation':'Observed joint space-time global solution convergence, not local truncation error. Raw independent reference; no extrapolation.'},indent=2)+'\n')
print('32 self-order rows; 32 independent-reference pairs; 8-panel figure saved')
