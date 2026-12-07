from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
r=Path(__file__).resolve().parents[2];out=r/'evidence/composition_diffusion'
read=lambda f:list(csv.DictReader((out/f).open()))
paired=read('same_hydraulics_sensitivity.csv');errors=read('errors_vs_refined_muscl.csv');refs=read('reference_sensitivity.csv');orders=read('self_convergence_orders.csv')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.labelsize':8,'axes.titlesize':8,'legend.fontsize':8,'xtick.labelsize':7,'ytick.labelsize':7,'pdf.fonttype':42,'ps.fonttype':42,'axes.linewidth':.6,'savefig.dpi':400})
fig,axs=plt.subplots(2,2,figsize=(6.8,4.35),layout='constrained')
for ax,key,title in zip(axs.flat,['p_rms','M_rms','y_rms','H2_rms'],['(a) Pressure (Pa)','(b) Mass flow (kg s$^{-1}$)','(c) H$_2$ mole fraction','(d) H$_2$ inventory (kg)']):
 for forcing,color,marker,label in [('smooth','#0072B2','o','60-s smooth ramp'),('rapid','#D55E00','s','2-s linear ramp')]:
  a=[a for a in paired if a['forcing']==forcing and a['comparison']=='spatial_flux_only']
  ax.loglog([float(z['dx']) for z in a],[float(z[key]) for z in a],color=color,marker=marker,lw=1.2,ms=3.8,label=label)
 ax.set_title(title,loc='left');ax.set_xlabel('$\Delta x$ (m)');ax.set_ylabel('RMS difference');ax.grid(alpha=.2);ax.invert_xaxis()
fig.legend(*axs[0,0].get_legend_handles_labels(),loc='outside lower center',ncol=2,frameon=False);fig.savefig(out/'composition_diffusion_paired.pdf',bbox_inches='tight');fig.savefig(out/'composition_diffusion_paired.png',bbox_inches='tight');plt.close(fig)

# Tables use three significant figures, full precision remains in CSVs.
def table_start(caption,label):return '\\begin{table}[htbp]\n\\centering\\small\n\\caption{'+caption+'}\\label{'+label+'}\n\\begin{tabular}{llrrrr}\n\\toprule\nForcing & Comparison & $p$ (Pa) & $M$ (kg s$^{-1}$) & $y$ & $I_{\\rm H2}$ (kg)\\\\\n\\midrule\n'
text=table_start('RMS differences between transport treatments on the identical hydraulic grid ($\\Delta x=6.25$ m, $\\Delta t=0.25$ s). Spatial: upwind--RK2 versus MUSCL--RK2; temporal: original upwind versus upwind--RK2. These are sensitivities, not exact-solution errors.','tab:r1-mixture-paired')
for a in paired:
 if a['level']=='2':text+=a['forcing']+' & '+('Spatial' if a['comparison']=='spatial_flux_only' else 'Temporal')+' & '+' & '.join(f"{float(a[k]):.3g}" for k in ['p_rms','M_rms','y_rms','H2_rms'])+'\\\\\n'
text+='\\bottomrule\n\\end{tabular}\n\\end{table}\n\n'
text+=table_start('RMS sensitivity of the refined comparator. Spatial refinement compares MUSCL--RK2 at $(0.78125\\,\\mathrm{m},0.03125\\,\\mathrm{s})$ and $(0.390625\\,\\mathrm{m},0.015625\\,\\mathrm{s})$. Treatment comparison uses the latter grid for both methods. Sharp-front pressure differences remain reference-sensitive.','tab:r1-mixture-reference')
for a in refs:
 label='MUSCL refinement' if 'L5' in a['comparison'] else ('Original / MUSCL' if 'legacy' in a['comparison'] else 'Upwind-RK2 / MUSCL')
 text+=a['forcing']+' & '+label+' & '+' & '.join(f"{float(a[k]):.3g}" for k in ['p_rms','M_rms','y_rms','H2_rms'])+'\\\\\n'
text+='\\bottomrule\n\\end{tabular}\n\\end{table}\n\n'
text+='\\begin{longtable}{llrrrrrr}\n\\caption{Coupled refinement: RMS differences from the refined MUSCL--RK2 comparator. $\\Delta t=\\Delta x/25$ in SI units. These sampled differences do not establish a common asymptotic order.}\\label{tab:r1-mixture-refinement}\\\\\n\\toprule\nForcing & Transport & $\\Delta x$ (m) & $p$ (Pa) & $M$ (kg s$^{-1}$) & $y$ & $I_{\\rm H2}$ (kg) & $E_{I,\\infty}$ (kg)\\\\\n\\midrule\\endfirsthead\n\\toprule\nForcing & Transport & $\\Delta x$ (m) & $p$ (Pa) & $M$ (kg s$^{-1}$) & $y$ & $I_{\\rm H2}$ (kg) & $E_{I,\\infty}$ (kg)\\\\\n\\midrule\\endhead\n'
labels={'legacy':'Original','upwind_rk2':'Upwind--RK2','muscl_rk2':'MUSCL--RK2'}
for a in errors:text+=a['forcing']+' & '+labels[a['scheme']]+' & '+' & '.join(f"{float(a[k]):.3g}" for k in ['dx','p_rms','M_rms','y_rms','H2_rms','H2_max'])+'\\\\\n'
text+='\\bottomrule\n\\end{longtable}\n'
(out/'supplement_tables.tex').write_text(text)
# Short output data inventory.
(out/'README.md').write_text('''# R6.3 composition-diffusion evidence\n\n- `composition_diffusion_paired.pdf`: recommended compact main figure. Differences of identical-SSPRK2 upwind and MUSCL transport on the same PRC hydraulic grid/time step. No fine-reference assumption.\n- `composition_diffusion_propagation.pdf`: refinement against MUSCL level6, smooth/2-s-ramp; reference sensitivity must accompany interpretation.\n- `composition_diffusion_propagation_smooth_ideal_step.pdf`: preserved ideal-step stress test; unresolved sharp pressure reference prevents precise absolute-error/ranking claims.\n- `composition_profiles.pdf`: concentration/flow profiles at160s on B-D.\n- `composition_loop_topology.pdf`: diagnostic six-node/six-pipe topology.\n- `supplement_tables.tex`: paired, reference-sensitivity and full refinement tables.\n- CSVs contain full precision; manuscript tables use three significant figures.\n- `runs/*/fields.csv`: common25m spatial samples and1s temporal samples. Maxima are sampled maxima.\n- `history.csv`: all-grid EOS H2 inventories at1s samples; `profiles.csv`: all native spatial points every40s.\n- `all_run_diagnostics.csv`:59 complete runs, including hold/orientation controls.\n- `source_hash_audit.json`: all21 frozen source files unchanged; copied gas_composition.cpp alone differs.\n- No production-solver or submitted-manuscript files modified. No public upload.\n''')
