"""Build standalone report, publication figures and proposed inserts only."""
from pathlib import Path
import csv,json,hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from campaign import R,D,E,dump,now,sha

s=json.loads((E/'screen_summary.json').read_text());t=json.loads((E/'timing_summary.json').read_text());p=json.loads((E/'timing_plan.json').read_text());iv=json.loads((E/'terminal_inventory_summary.json').read_text())
sr={r['name']:r for r in s['rows']};inventory={r['name']:r for r in iv['rows']};by={(r['campaign'],r['fluid'],r['criterion']):r for r in t['pairs']};br={(r['fluid'],r['criterion'],r['method']):r for r in s['searches']}
conditions=[('ng','global'),('ng','pipewise'),('h2','global'),('h2','pipewise')]
fl=lambda x:'NG' if x=='ng' else r'H$_2$'
gate=lambda x:r'PM$_G$' if x=='global' else r'PM$_P$'
mt=lambda x:'PRC' if x=='prc' else 'Implicit FDM'
F=E/'figures';F.mkdir(exist_ok=True)

plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelsize':9,'xtick.labelsize':8.5,'ytick.labelsize':9,'legend.fontsize':8,'pdf.fonttype':42,'ps.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(figsize=(6.8,3.2));yy=np.arange(4)
for label,campaign,offset,color,marker in [('Original candidates, retimed','original_retained',-.13,'#777777','s'),('Common 1% bracket refinement','refined',.13,'#0072B2','o')]:
    vals=[by[(campaign,f,g)]['ratio'] for f,g in conditions];med=np.array([v['median'] for v in vals]);lo=np.array([v['q1'] for v in vals]);hi=np.array([v['q3'] for v in vals])
    ax.errorbar(med,yy+offset,xerr=[med-lo,hi-med],fmt=marker,ms=5,capsize=3,elinewidth=1.3,color=color,label=label)
    if campaign=='refined':
        for y,v in zip(yy+offset,med):ax.annotate(f'{v:.3f}',(v,y),xytext=(0,10),textcoords='offset points',ha='center',fontsize=8,color=color)
ax.axvline(1,color='black',lw=.8,ls='--');ax.set_yticks(yy,['NG, global','NG, pipewise','H₂, global','H₂, pipewise']);ax.invert_yaxis();ax.set_xlim(.35,2.5);ax.set_xlabel('Implicit FDM / PRC integration time (paired median and IQR)');ax.grid(axis='x',alpha=.18);ax.legend(loc='lower right',frameon=False);fig.tight_layout();fig.savefig(F/'r1-implicit-comparison-cost-refined.pdf');fig.savefig(F/'r1-implicit-comparison-cost-refined.png',dpi=220);plt.close(fig)

maxbe=max(float(z['max_BE_residual_kg']) for r in s['rows'] if r['method']=='box' for z in csv.DictReader((E/'screen'/r['name']/'pipes.csv').open()))
reference_sensitivity={}
for f in ['ng','h2']:
    a,b=iv['references'][f]
    reference_sensitivity[f]=dict(max_refinement_pct=max(100*abs(v['final_mass_kg']-b['pipes'][k]['final_mass_kg'])/v['initial_mass_kg'] for k,v in a['pipes'].items()),max_export_quadrature_pct=max(100*abs(v['export_2km_minus_1km_kg'])/v['initial_mass_kg'] for v in a['pipes'].values()),terminal_time_s=a['terminal_time_s'])
dump(E/'report_metrics.json',dict(created_utc=now(),native_BE_max_pipe_residual_kg=maxbe,reference_sensitivity=reference_sensitivity,screen_runs=len(s['rows']),timing_runs=t['measured_runs'],maximum_bracket_relative_width=max(x['relative_width'] for x in s['searches'])))

mainrows=[];brows=[];costrows=[];invrows=[];mdrows=[]
for f,g in conditions:
    q=by[('refined',f,g)];a=sr[q['prc']];b=sr[q['box']];rat=q['ratio'];ia=inventory[q['prc']];ib=inventory[q['box']];ta=t['configs'][q['prc']]['integration_s']['median'];tb=t['configs'][q['box']]['integration_s']['median']
    mainrows.append(f"{fl(f)}&{gate(g)}&{a['dt']:.4g}&{b['dt']:.5g}&{rat['median']:.3g} [{rat['q1']:.3g}, {rat['q3']:.3g}]\\\\")
    costrows.append(f"{fl(f)}&{gate(g)}&{ta:.4f}&{tb:.4f}&{rat['median']:.3f} [{rat['q1']:.3f}, {rat['q3']:.3f}]\\\\")
    invrows.append(f"{fl(f)}&{gate(g)}&{ia['terminal_global_abs_error_pct']:.4f}/{ib['terminal_global_abs_error_pct']:.4f}&{ia['terminal_worst_pipe_abs_error_pct']:.4f}/{ib['terminal_worst_pipe_abs_error_pct']:.4f}\\\\")
    mdrows.append(f"| {f.upper()} | {g} | {a['dt']:.6g} / {b['dt']:.6g} | {rat['median']:.6f} [{rat['q1']:.6f}, {rat['q3']:.6f}] | {ia['terminal_worst_pipe_abs_error_pct']:.5f} / {ib['terminal_worst_pipe_abs_error_pct']:.5f} |")
    for m in ['prc','box']:
        z=br[(f,g,m)];r=sr[z['selected']]
        brows.append(f"{fl(f)}&{gate(g)}&{mt(m)}&{z['pass_dt']:.6g}/{z['fail_dt']:.6g}&{r['trap_global_pct']:.5f}&{r['trap_pipe_pct']:.5f}&{r['inflated_rms_pct']:.3f}/{r['inflated_max_pct']:.3f}\\\\")
(E/'main_table5c_rows.tex').write_text('\n'.join(mainrows)+'\n')
main=r'''% Proposed replacement for the external-implicit comparison result paragraph.
In a post-hoc candidate-spacing sensitivity study, both methods used the same bisection rule: the passing/failing time-step bracket was narrowed to a relative width of at most 1\%, and the largest verified passing step was selected before timing. In 20 paired blocks, Implicit FDM/PRC time ratios were 0.821 and 0.465 for natural gas and hydrogen under the global criterion, and 1.30 and 0.650 under the pipewise criterion. Thus PRC was faster only for natural gas with the pipewise criterion in this refined search. Retiming the original selections in the same blocks reproduced their earlier ranking, identifying candidate resolution as an important influence on the reported comparison. The common trapezoidal inventory--flux criterion includes a time-quadrature contribution for Implicit FDM, whose native backward-Euler balance remained at roundoff. Supplementary Section S8 retains both campaigns and separates this diagnostic from terminal inventory errors against the archived reference.
'''
(E/'main_insert.tex').write_text(main)

sm=r'''% Proposed addition to Supplement S8; preserve all initial-campaign material above.
\subsection{Post-hoc sensitivity to time-step candidate spacing}
The initial comparison used a coarse Implicit FDM ladder and previously refined PRC settings. To assess this asymmetry, an additional plan was frozen before new numerical screening on 8 December 2026. The same physical inputs, 5-km grid, fixed-composition ideal-isothermal equations, source treatment, pressure masks, reference histories and acceptance criteria were retained. This study changes time-step selection only; it does not modify either hydraulic solver.

For each fluid, method and global/pipewise criterion, one passing and one failing time step bracketed the transition. The initial PRC brackets were [30,60]/[18,20] s for NG and [9.75,10]/[6,6.25] s for hydrogen. The Implicit FDM brackets were [80,160]/[20,40] s for NG and [32,64]/[16,32] s for hydrogen. Arithmetic bisection stopped when $(\Delta t_{\rm fail}-\Delta t_{\rm pass})/\Delta t_{\rm pass}\le0.01$, with at most 12 bisections. The selection was the largest verified passing step, not the fastest screening run. All 56 evaluated configurations were retained. All eight brackets met the common stopping rule, with no observed failure below a larger passing candidate. This empirical ordering over the sampled points is not a monotonicity theorem or a global optimization over grids and time steps.

\begin{table}[htbp]\centering\small
\caption{Refined pass/fail time-step brackets. Errors and common inventory--flux diagnostics are percentages. Pressure columns include the unchanged reference and output-alignment sensitivity indicators; their limits are 0.5\% RMS and 2\% maximum.}
\label{tab:sm-implicit-refined-brackets}
\setlength{\tabcolsep}{3pt}
\begin{tabular}{lllrrrr}\toprule
Fluid&Gate&Method&Pass/fail step (s)&$\epsilon_G$&$\epsilon_P$&Pressure RMS/max\\\midrule
'''+ '\n'.join(brows)+r'''
\bottomrule\end{tabular}\end{table}

The 14 distinct refined and original selections were fixed before one untimed full-run warm-up per setting and 20 randomized complete blocks (seed 2026120801). All 280 measured runs are retained. The unchanged executable, compiler flags and single-thread settings were used throughout. The integration timer includes the same per-pipe observer, native pressure sampling, source evaluation, assembly, linear/nonlinear solves and residual checks as the initial external comparison. Parsing, initialization, output alignment and disk writes are excluded. Outputs were written to local scratch, then archived after timing. Every repeated pressure history and pipe diagnostic was byte-identical to its screening counterpart. Ratios are medians of within-block time ratios; brackets denote the interquartile range.

\begin{table}[htbp]\centering\small
\caption{Refined selections: paired computational cost and terminal EOS inventory accuracy. Terminal errors are measured against the archived fine-reference pressure field at 24 h, not against integrated endpoint flux. G/P in panel (b) denotes whole-network/worst-pipe terminal error, normalized by the corresponding reference initial inventory. PRC/FDM pairs retain method order.}
\label{tab:sm-implicit-refined-cost-inventory}
\begin{tabular}{llrrl}\toprule
\multicolumn{5}{l}{(a) Integration medians and paired time ratios}\\
Fluid&Gate&PRC (s)&FDM (s)&FDM/PRC [IQR]\\\midrule
'''+ '\n'.join(costrows)+r'''
\bottomrule\end{tabular}
\par\medskip
\begin{tabular}{llrr}\toprule
\multicolumn{4}{l}{(b) Terminal inventory errors (\%): PRC/FDM}\\
Fluid&Gate&Whole network&Worst pipe\\\midrule
'''+ '\n'.join(invrows)+r'''
\bottomrule\end{tabular}\end{table}

In the same timing session, the original selections gave FDM/PRC ratios 1.076/2.272 for the NG global/pipewise criteria and 0.837/0.997 for hydrogen. Their agreement with the initial campaign, contrasted with the refined ratios, supports attributing the principal ranking changes to candidate resolution rather than a different timing session. All refined selections satisfy the same criteria, but their attained pressure and inventory errors are not identical. The next tested step fails the applicable inventory criterion in all eight refined brackets; this observation does not identify an optimum outside those brackets.

\subsection{Independent terminal-inventory comparison}
The archived GasTranSim reference provides final pipe pressure profiles at 1-km export spacing, resampled from native grids of approximately 16/38 m for NG/hydrogen. It does not retain full-time interior inventory histories. The separate terminal measure is
\begin{equation}
 m_{e,\rm ref}(T)=\frac{A_e}{b^2}\sum_j\frac{p_j(T)+p_{j+1}(T)}{2}(x_{j+1}-x_j),\qquad
 E_{m,P}(T)=100\max_e\frac{|m_e(T)-m_{e,\rm ref}(T)|}{m_{e,\rm ref}(0)}.
\end{equation}
The whole-network measure uses the absolute signed sum of these inventory differences divided by total reference initial inventory. These quantities are terminal solution errors, whereas the previous $\epsilon_G,\epsilon_P$ are inventory--flux consistency diagnostics. They were not used to select or retune the methods. Initial reference inventory is integrated from the preserved native density field. The common 5-km initial quadrature differs by at most 0.00863\% per pipe (0.00378\% globally), which is retained in the terminal comparison rather than subtracted.

The finest and next-coarser references differ at the terminal time by at most 0.00408\% of initial pipe inventory for NG and 0.000329\% for hydrogen. Decimating the 1-km exported pressure profiles to 2 km gives separate quadrature-sensitivity indicators of REPLACE_NG_EXPORT\% and REPLACE_H2_EXPORT\%. These are sensitivity indicators, not rigorous error bounds; the archived export is not a native-grid inventory integral. The NG terminal timestamp differs from 86400 s by approximately 4 microseconds; the hydrogen timestamp is exact. The terminal results show lower NG errors for PRC, with much closer hydrogen errors. They do not establish an all-time inventory-error ranking.
'''
sm=sm.replace('REPLACE_NG_EXPORT',f"{reference_sensitivity['ng']['max_export_quadrature_pct']:.4g}").replace('REPLACE_H2_EXPORT',f"{reference_sensitivity['h2']['max_export_quadrature_pct']:.4g}")
(E/'sm_insert.tex').write_text(sm)
response=r'''% Proposed additional R4.5 response text; preserve original reviewer comment.
We also addressed the unequal resolution of the original candidate ladders. In a separately predeclared post-hoc sensitivity study, both methods used arithmetic bisection until the relative passing/failing time-step bracket was at most 1\%. The largest verified passing step was fixed before timing. The eight searches used 56 numerical configurations, retained the physical model and all pressure, reference/alignment and inventory criteria, and showed no pass/fail ordering reversal over the sampled points. Both refined and original selections were then measured in the same 20 randomized complete blocks (14 distinct configurations, 280 measurements).

The refined Implicit FDM/PRC paired time ratios were 0.821/0.465 for NG/hydrogen under the global criterion and 1.30/0.650 under the pipewise criterion. PRC therefore retains a cost advantage only for NG under the pipewise criterion in this refined search. The original selections retimed in the same blocks reproduced the earlier ratios, showing why the initial candidate-dependent comparison should not be interpreted as a comparison of globally optimal costs. The main text and cost figure use the refined results; the supplementary material preserves the initial campaign and reports both.

We additionally compared EOS-based terminal pipe inventories with the archived fine-reference pressure profiles. This is kept separate from the common trapezoidal inventory--flux diagnostic and from native backward-Euler conservation. The available reference supports a terminal-only comparison; initial and reference-export quadrature differences and reference-refinement sensitivity are reported explicitly. No hydraulic or original PRC spatial expression was changed.
'''
(E/'response_insert.tex').write_text(response)
md='''# Refined implicit comparison: post-hoc candidate-resolution sensitivity

Original campaign and all solver sources are preserved. Eight symmetric bracket searches were predeclared, with a relative width target of 1%, at most 12 bisections and selection by largest verified pass. Screening cost was never used for selection. There were 56 screened configurations and no observed pass/fail ordering reversal. Fourteen distinct refined/original selections were fixed before 20 randomized complete blocks, totaling 280 measurements plus 14 warm-ups. All pressure histories and pipe diagnostics match screening byte for byte.

| Fluid | Criterion | PRC / FDM selected dt (s) | FDM/PRC paired median [IQR] | Terminal worst-pipe inventory error %, PRC / FDM |
|---|---|---:|---:|---:|
'''+ '\n'.join(mdrows)+f'''

The original selections retimed in the same session give 1.07589/2.27214 (NG G/P) and 0.83740/0.99710 (H2 G/P), close to the original campaign. The refined search alters rankings. The original PRC spatial equations and both hydraulic solvers are unchanged; the smaller condensed PRC solve does not by itself determine the overall cost when the allowed step differs.

Native BE maximum cumulative per-pipe residual over all new Implicit FDM screenings: **{maxbe:.6g} kg**. It must not be confused with the common trapezoidal-flux residual used as an acceptance criterion.

Terminal EOS inventory is computed separately against the archived 1-km resampled fine-reference field at 24 h. It is not a full-time reference. Native initial quadrature mismatch is retained; reference refinement and export quadrature are recorded in `terminal_inventory_summary.json` and `report_metrics.json`. Neither terminal errors nor their apparent rankings were used to choose candidates.

## Files for integration

- `main_table5c_rows.tex`: replacement four rows only.
- `main_insert.tex`: proposed main-text comparison paragraph.
- `sm_insert.tex`: two proposed supplementary subsections and two tables, preserving the initial campaign.
- `response_insert.tex`: additional response to R4.5.
- `figures/r1-implicit-comparison-cost-refined.pdf` / `.png`: paired ratios with original selections retimed in the same session.
- `terminal_inventory_pipes.csv`: per-pipe terminal and initial errors, reference and export indicators.
- `terminal_inventory_selection.csv`: whole-network and worst-pipe terminal measures.

## Reproduction

Python 3 with NumPy and Matplotlib; the numerical comparison uses C++17/Eigen. From `experiments/implicit_comparison_refined`, stages are `campaign.py prepare`, `screen`, `prepare-timing`, `timing`, `analyze`, followed by `inventory_terminal.py` and `report.py`. The preserved dated evidence directory refuses completed-plan/run overwrites. A fresh reproduction should use a new evidence root. `build.sh` rebuilds the unmodified driver; the recorded campaign used the exact existing compiled binary to preserve compiler identity. Sources, inputs, references, script and executable hashes are in the plan and execution manifest. Timing must run after competing numerical work stops.

## Interpretation

The corrected comparison supports condition-dependent efficiency: PRC is faster for NG under the stricter pipewise consistency criterion, while Implicit FDM is faster in the other three refined selections. The result concerns the specified mesh, models, error criteria and implementations. It does not establish a universal optimum or general superiority of either method. The common criterion includes temporal quadrature error for Implicit FDM even when its native backward-Euler balance is satisfied.
'''
(E/'report.md').write_text(md)
print('Prepared figure, two supplementary tables, main/reply inserts and report.')
print('NativeBE max kg',maxbe,'reference indicators',reference_sensitivity)
