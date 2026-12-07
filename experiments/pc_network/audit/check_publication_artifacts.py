import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
"""Read-only audit of publication data/rows against raw nodal solutions."""
from pathlib import Path
import json,math,csv,hashlib,runpy
import numpy as np
D=Path(__file__).resolve().parent;W=D.parent;OLD=__import__('sourcefree_location').sourcefree_root()
s=runpy.run_path(str(D/'audit_network_results.py'));load=s['load'];norm=s['norm'];TAU=s['TAU'];K=['p_rms','p_max','M_rms','M_max']
art=json.loads((W/'final_results.json').read_text());plots=json.loads((W/'artwork/plot_data.json').read_text())
fr=json.loads((D/'final_evidence_table.json').read_text())['rows'];free=json.loads((D/'sourcefree_self_for_table.json').read_text())['rows']
expected={(f,t,c,ff) for f in ['ng','h2'] for t in ['star','loop'] for c in [.5,1.,2.,4.] for ff in [0.,.01]}
def key(r):return r['fluid'],r['topology'],float(r.get('cfl',r.get('nominal_CFL'))),float(r.get('friction',r.get('Darcy_friction',0.)))
self_expected={key(r):(r['triple'],r['self_order']) for r in free}
self_expected.update({key(r):(r['self_triple'],r['self_order']) for r in fr})
selfrows=art['sourcefree_self_rows']+art['rows'];assert len(selfrows)==32 and {key(r) for r in selfrows}==expected
relmax=0.;absmax=0.;counters={}
def cmp(a,b,name):
 global relmax,absmax
 diff=abs(float(a)-float(b));relative=diff/max(abs(float(b)),1e-300)
 relmax=max(relmax,relative);absmax=max(absmax,diff);counters[name]=counters.get(name,0)+1
 assert relative<2e-12 or diff<1e-12,(name,a,b,relative)
for r in selfrows:
 tr,o=self_expected[key(r)];assert r['m_triple']==tr
 for k in K:cmp(r['order'][k],o[k],'self_orders')
# Exact two-decimal LaTeX rows; keys are pressure RMS, pressure max, mass RMS, mass max.
tex=[]
for f in [0.,.01]:
 tex.append(r'\multicolumn{8}{l}{Darcy friction $f='+f'{f:g}'+r'$}\\')
 for r in selfrows:
  if r['friction']!=f:continue
  fluid='NG' if r['fluid']=='ng' else 'H$_2$';top=r['topology'].title()
  tex.append(f'{fluid}&{top}&{r["cfl"]:g}&'+('/'.join(map(str,r['m_triple'])))+'&'+'&'.join(f'{r["order"][k]:.2f}' for k in K)+r'\\')
 if f==0:tex.append(r'\midrule')
assert (W/'orders_rows.tex').read_text()=='\n'.join(tex)+'\n'
refcache={};geomcache={};rawchecks=[];refrows=[]
def reference(folder,f,t,m):
 kk=(folder,f,t,m)
 if kk in refcache:return refcache[kk]
 p=folder/'reference/runs'/f'{f}_{t}_m{m}_cfl0.4_tau8';meta=json.loads((p/'metadata.json').read_text());assert meta['m']==m
 out={}
 for tau in TAU:
  z=np.load(p/f'fields_tau{tau:g}.npz');out[tau]=[{'x':z[f'x_{i}'],'p':z[f'p_{i}'],'M':z[f'M_{i}']} for i in range(3 if t=='star' else 6)]
 refcache[kk]=out;rawchecks.append({'folder':str(p),'metadata_sha256':hashlib.sha256((p/'metadata.json').read_bytes()).hexdigest(),'method':meta['method'],'m':m,'reference_script_sha256':meta['reference_script_sha256']})
 return out
assert len({(*key(r),r['m']) for r in plots})==len(plots)
for f,t,c,ff in sorted(expected):
 folder=OLD if ff==0 else W;rr=sorted([r for r in plots if key(r)==(f,t,c,ff)],key=lambda r:r['m']);last=(32 if c<=1 else 128) if ff==0 else (16 if c==1 else 64 if c==.5 else 128)
 assert [r['m'] for r in rr]==[m for m in [1,2,4,8,16,32,64,128] if m<=last]
 refs={m:reference(folder,f,t,m) for m in [128,256]};er=[]
 for r in rr:
  path=folder/'runs'/f'{f}_{t}_pc_m{r["m"]}_cfl{c:g}';a,g=load(path);e=norm(a,refs[256],g)['pooled'];er.append(e)
  for k in e:cmp(r[k],e[k],'plot_raw_reference_errors')
 # Independent raw m128-to256 reference change sampled on final PC points.
 sampled={tau:[{k:z[k][::(128//last)] for k in ['x','p','M']} for z in refs[128][tau]] for tau in TAU}
 change=norm(sampled,refs[256],g)['pooled'];ar=[r for r in art['reference_rows'] if key(r)==(f,t,c,ff)];assert len(ar)==1;ar=ar[0]
 assert ar['m_pair']==[last//2,last]
 for k in K:
  cmp(ar['errors'][0][k],er[-2][k],'reference_pair_errors');cmp(ar['errors'][1][k],er[-1][k],'reference_pair_errors')
  cmp(ar['order'][k],math.log2(er[-2][k]/er[-1][k]),'reference_orders')
  cmp(ar['reference_change_fraction'][k],change[k]/er[-1][k],'reference_sensitivity_fraction')
 for k in change:cmp(ar['reference_difference'][k],change[k],'reference_difference')
 refrows.append({'fluid':f,'topology':t,'cfl':c,'friction':ff,'m_pair':ar['m_pair'],'reference_m':256,'max_sensitivity_percent_four_norms':100*max(ar['reference_change_fraction'][k] for k in K)})
script=(W/'make_artifacts.py').read_text()
assert "enumerate(['p_max','M_max'])" in script
assert "[('ng',0.),('ng',.01),('h2',0.),('h2',.01)]" in script
assert "'Pressure error (Pa)' if col==0 else 'Mass-flow error (kg/s)'" in script
assert "refs[256]" in script
# The power-of-two guide is an annotated guide, not numerical-reference data.
assert "ax.annotate('2'" in script
f1=[r for r in refrows if r['friction']==.01 and r['cfl']==1]
fnon=[r for r in refrows if r['friction']==.01 and r['cfl']!=1]
files=[W/'make_artifacts.py',W/'final_results.json',W/'artwork/plot_data.json',W/'orders_rows.tex',W/'artwork/pc-network-convergence.pdf',W/'artwork/pc-network-convergence.png']
result={'status':'PASS','checks':counters,'counts':{'self_rows':len(selfrows),'reference_rows':len(refrows),'plotted_nodal_error_rows':len(plots),'reference_run_metadata':len(rawchecks)},'largest_numeric_relative_difference':relmax,'largest_numeric_absolute_difference_mixed_units':absmax,'row_key':['fluid','topology','nominal_CFL','Darcy_friction'],'table_numeric_column_order':K,'table_matches_exact_two_decimal_rounding':True,'self_triples':{'CFL<=1':[16,32,64],'CFL>=2':[32,64,128]},'figure_column_mapping':{'left':'p_max, Pa','right':'M_max, kg/s'},'figure_row_mapping':['NG f=0','NG f=.01','H2 f=0','H2 f=.01'],'figure_data_are_direct_comparisons_to_same_m256_reference_within_each_physical_condition':True,'reference_extrapolation_used':False,'reference_subsampling':'Exact nested points; no spatial interpolation','visual_second_order_line':'Annotated slope guide only; never used as reference solution','friction_CFL1_plotted_last_m':16,'friction_CFL1_independent_error_pair':[8,16],'friction_CFL1_max_raw_reference_sensitivity_percent':max(r['max_sensitivity_percent_four_norms'] for r in f1),'friction_nonunit_max_raw_reference_sensitivity_percent':max(r['max_sensitivity_percent_four_norms'] for r in fnon),'friction_CFL1_fine_self_check_triple':[16,32,64],'qualification':'Reference sensitivity is raw m128-to256 change divided by PC-to-m256 error; it is not a certified bound. Self-order and independent-reference order remain distinct quantities. Four time snapshots, not all-time maxima. The enclosing manuscript caption/header is outside this artifact-only check.','reference_pairs':refrows,'reference_source_metadata':rawchecks,'publication_artifact_sha256':{str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in files}}
(D/'publication_artifact_check.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:result[k] for k in ['status','counts','largest_numeric_relative_difference','friction_CFL1_max_raw_reference_sensitivity_percent','friction_nonunit_max_raw_reference_sensitivity_percent']},indent=2))
