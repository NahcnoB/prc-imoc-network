from pathlib import Path
import csv,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
D=Path(__file__).resolve().parent;R=D.parents[1]/'results/public_gas_mass_audit'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig,axes=plt.subplots(2,2,figsize=(11,7.4),sharex=True,sharey=True)
for ax,(name,title) in zip(axes.ravel(),[('ng_prc','Natural gas: PRC, 30 s'),('ng_moc','Natural gas: MOC, 13.4528 s'),('h2_prc','Hydrogen: PRC, 9.75 s'),('h2_moc','Hydrogen: MOC, 4.58215 s')]):
 init={r['pipe']:float(r['initial_mass_kg']) for r in csv.DictReader((R/name/'pipe_summary.csv').open())};curves={p:([],[]) for p in init}
 for r in csv.DictReader((R/name/'pipe_history.csv').open()):
  x,y=curves[r['pipe']];x.append(float(r['time_s'])/3600);y.append(100*abs(float(r['cumulative_residual_kg']))/init[r['pipe']])
 for p,(x,y) in curves.items():ax.plot(x,y,lw=1.1,label='Pipe '+p)
 check=json.loads((R/name/'audit_check.json').read_text());g=list(csv.DictReader((R/name/'global_history.csv').open()))
 ax.plot([float(r['time_s'])/3600 for r in g],[100*abs(float(r['cumulative_global_kg']))/check['initial_mass_kg'] for r in g],color='black',ls='--',lw=1.6,label='Global')
 ax.axhline(.1,color='#b53333',lw=1,ls=':',label='0.1% threshold');ax.set_title(title,loc='left',fontsize=11);ax.grid(alpha=.15);ax.set_xlim(0,24);ax.set_ylim(0,.29)
fig.supylabel('Absolute cumulative balance residual / initial inventory (%)',fontsize=11)
for ax in axes[1,:]:ax.set_xlabel('Time (h)')
handles,labels=axes[0,0].get_legend_handles_labels();fig.legend(handles,labels,loc='lower center',ncol=7,frameon=False,bbox_to_anchor=(.5,.015))
fig.suptitle('Historical global-PM selections: pipewise and global balance diagnostics',fontsize=13,y=.995)
fig.text(.5,.067,'Each pipe uses its own initial inventory; global uses total initial inventory. No performance timings are shown.',ha='center',fontsize=9)
fig.tight_layout(rect=(0,.09,1,.97));fig.savefig(D/'selected_mass_traces.png',dpi=180);plt.close(fig)
