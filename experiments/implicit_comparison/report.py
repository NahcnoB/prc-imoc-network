from pathlib import Path
import csv,json,statistics,math
D=Path(__file__).resolve().parent;R=D.parents[1];E=R/'evidence/implicit_comparison'
sc={r['name']:r for r in json.loads((E/'screen_summary.json').read_text())['rows']};p=json.loads((E/'timing_plan.json').read_text());raw=list(csv.DictReader((E/'timing_raw.csv').open()))
def stats(x):
 q=statistics.quantiles(x,n=4,method='inclusive');return dict(median=statistics.median(x),q1=q[0],q3=q[2],min=min(x),max=max(x))
out={};rows=[]
for c in p['configs']:
 name=c['name'];r=[x for x in raw if x['name']==name];assert len(r)==20
 wall=stats([float(x['integration_s']) for x in r]);cpu=stats([float(x['cpu_s']) for x in r]);init=stats([float(x['init_s']) for x in r]);total=stats([float(x['integration_s'])+float(x['init_s']) for x in r])
 out[name]=dict(integration_s=wall,cpu_s=cpu,init_s=init,total_setup_integration_s=total)
 for k in ['assembly_s','factor_s','linear_s','audit_s']:out[name][k]=stats([float(x[k]) for x in r])
 row=dict(name=name,fluid=c['fluid'],method=c['method'],dt_s=c['dt'],cfl=sc[name]['max_cfl'],pressure_rms_pct=sc[name]['pressure_rms_pct'],pressure_max_pct=sc[name]['pressure_max_pct'],inflated_rms_pct=sc[name]['inflated_rms_pct'],inflated_max_pct=sc[name]['inflated_max_pct'],global_trap_pct=sc[name]['trap_global_pct'],pipe_trap_pct=sc[name]['trap_pipe_pct'],wall_median_s=wall['median'],wall_q1_s=wall['q1'],wall_q3_s=wall['q3'],cpu_median_s=cpu['median'],init_median_s=init['median'],total_median_s=total['median'],be_global_residual_kg=sc[name]['be_global_residual_kg'],continuity_pa=sc[name]['continuity_pa'],momentum_kg_s=sc[name]['momentum_kg_s'],junction_kg_s=sc[name]['junction_kg_s'],compressor_pa=sc[name]['compressor_pa'],unknowns=sc[name]['unknowns'],total_newton=sc[name]['total_newton'],max_newton=sc[name]['max_newton']);rows.append(row)
pairs={};by={(int(r['block']),r['name']):r for r in raw}
for f in ['ng','h2']:
 for gate in ['pass_PM','pass_localPM']:
  box=p['selection'][f'{f}_{gate}_box'];prc=p['selection'][f'{f}_{gate}_prc'];moc=p['selection'][f'{f}_{gate}_moc']
  z={}
  for num,den,key in [(box,prc,'box_over_prc'),(moc,prc,'moc_over_prc'),(moc,box,'moc_over_box')]:
   for time in ['integration_s','cpu_s']:
    z[key+'_'+time]=stats([float(by[(b,num)][time])/float(by[(b,den)][time]) for b in range(20)])
  pairs[f+'_'+gate]=z
with(E/'selected_summary.csv').open('w')as f:w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
(E/'timing_summary.json').write_text(json.dumps(dict(configs=out,pairs=pairs,selected_rows=rows,selection=p['selection']),indent=2)+'\n')
for k,v in pairs.items():print(k,{key:round(val['median'],4) for key,val in v.items() if key.endswith('integration_s')})
for r in rows:print(r['name'],f"{r['wall_median_s']:.6f}",f"[{r['wall_q1_s']:.6f},{r['wall_q3_s']:.6f}]")
# Journal-style editable/vector figure. Runtime bars are all accepted configurations.
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelsize':9,'axes.titlesize':10,'legend.fontsize':8,'pdf.fonttype':42,'ps.fonttype':42})
fig,axes=plt.subplots(2,2,figsize=(6.9,4.3),layout='constrained')
colors=['#0072B2','#D55E00','#009E73'];labels=['Original PRC','Implicit FDM','MOC']
for i,f in enumerate(['ng','h2']):
 for j,gate in enumerate(['pass_PM','pass_localPM']):
  ax=axes[i,j];names=[p['selection'][f'{f}_{gate}_{m}'] for m in ['prc','box','moc']];times=[out[n]['integration_s']['median'] for n in names];low=[times[k]-out[n]['integration_s']['q1'] for k,n in enumerate(names)];high=[out[n]['integration_s']['q3']-times[k] for k,n in enumerate(names)]
  ax.barh(labels,times,xerr=[low,high],color=colors,height=.57,error_kw={'capsize':2,'lw':.7});ax.invert_yaxis();ax.set_xlim(0,max(times)*1.46);ax.set_xlabel('Integration time (s)');ax.set_title(('Natural gas' if f=='ng' else 'Hydrogen')+' · '+('global inventory' if j==0 else 'pipewise inventory'))
  for k,n in enumerate(names):ax.text(out[n]['integration_s']['q3']+max(times)*.03,k,f"{times[k]:.3f} s\nΔt={sc[n]['dt']:.3g} s",va='center',fontsize=7.7)
  ax.spines[['top','right']].set_visible(False);ax.grid(axis='x',alpha=.16);ax.set_axisbelow(True);ax.text(-.15,1.06,'('+chr(97+i*2+j)+')',transform=ax.transAxes,fontweight='bold')
fig.savefig(E/'implicit_comparison_cost.pdf');fig.savefig(E/'implicit_comparison_cost.png',dpi=220);plt.close(fig)
