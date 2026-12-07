"""Recover published numerical reference curves, separately from measurements."""
from pathlib import Path
import csv,json
import numpy as np
import pymupdf as fitz
from PIL import Image,ImageDraw
OUT=Path(__file__).resolve().parent
meta=json.loads((OUT/'metadata.json').read_text())
DOC=fitz.open(meta['source'])
GROUPS={6:{'simple_fgmoc':(397,644),'vgmoc':(644,803),'interpolated_fgmoc':(803,932)},
7:{'simple_fgmoc':(1449,1666),'vgmoc':(1666,1809),'interpolated_fgmoc':(1196,1315)},
8:{'simple_fgmoc':(260,504),'vgmoc':(748,905),'interpolated_fgmoc':(628,748)}}

def segments(d):
 a=[]
 for it in d['items']:
  if it[0]=='l': a.append((it[1],it[2]))
  elif it[0]=='c':
   p=np.array(it[1:]);t=np.linspace(0,1,30)[:,None];q=(1-t)**3*p[0]+3*(1-t)**2*t*p[1]+3*(1-t)*t*t*p[2]+t**3*p[3];a.extend(zip(q[:-1],q[1:]))
  elif it[0]=='re':
   r=it[1];p=[r.tl,r.tr,r.br,r.bl,r.tl];a.extend(zip(p[:-1],p[1:]))
  else:raise ValueError(it[0])
 return np.array(a)

report={'source_sha256':meta['source_sha256'],'curves_are_published_numerical_results_not_measurements':True,
'method':'Thick printed dash/dot fragments are recovered by midpoint of their vertical outlines. Blank gaps in line styles are linearly connected only for tabulation and uniform-time graphical comparison; original fragments retained separately.',
'comparison':'RMSE/MAE/maximum absolute difference evaluated at 0.01 s uniform spacing on common printed domains, with linear interpolation and no time shift. These are graphical comparisons, not exact source-solver errors.','cases':[]}
for c in meta['cases']:
 dr=DOC[c['page']].get_drawings();rec={'figure':c['fig'],'methods':{}}
 clip=fitz.Rect(c['clip']);scale=4;pix=DOC[c['page']].get_pixmap(matrix=fitz.Matrix(scale,scale),clip=clip,alpha=False)
 im=Image.frombytes('RGB',[pix.width,pix.height],pix.samples);dd=ImageDraw.Draw(im)
 sx=c['tmax']/(c['xmax']-c['x0']);sp=40/(c['yp50']-c['yp90'])
 meas=np.genfromtxt(OUT/(c['stem']+'_pressure_measured.csv'),delimiter=',',names=True)
 colors={'simple_fgmoc':(30,170,30),'vgmoc':(180,0,200),'interpolated_fgmoc':(0,130,225)}
 for method,(lo,hi) in GROUPS[c['fig']].items():
  allseg=np.concatenate([segments(dr[i]) for i in range(lo,hi)])
  a=allseg[:,0];b=allseg[:,1];keep=np.abs(a[:,0]-b[:,0])>1e-9;a=a[keep];b=b[keep]
  xmin=np.minimum(a[:,0],b[:,0]);xmax=np.maximum(a[:,0],b[:,0]);dx=b[:,0]-a[:,0]
  # The fine table samples the PDF curve, not original instrument or solver samples.
  xgrid=np.arange(c['x0'],c['xmax']+.001,.10)
  pts=[]
  for x in xgrid:
   good=(xmin<=x)&(xmax>=x)
   if np.sum(good)<2:continue
   y=a[good,1]+(x-a[good,0])/dx[good]*(b[good,1]-a[good,1]);pts.append([x,(y.min()+y.max())/2,(y.max()-y.min())/2])
  pts=np.array(pts)
  t=(pts[:,0]-c['x0'])*sx;h=50+(c['yp50']-pts[:,1])*sp
  file=c['stem']+'_pressure_'+method+'.csv'
  with open(OUT/file,'w') as f:
   w=csv.writer(f);w.writerow(['time_s','pressure_head_m','head_halfstroke_m','pdf_x_pt','pdf_y_pt']);w.writerows(np.c_[t,h,pts[:,2]*sp,pts[:,:2]])
  # Visually mark only observed fragments; do not draw lines across dash gaps.
  for k in range(lo,hi):
   r=dr[k]['rect'];within=(pts[:,0]>=r.x0)&(pts[:,0]<=r.x1);q=pts[within,:2]
   if len(q)>=2:dd.line([((x-clip.x0)*scale,(y-clip.y0)*scale) for x,y in q],fill=colors[method],width=2)
  ts=np.arange(max(t[0],meas['time_s'][0]),min(t[-1],meas['time_s'][-1]),.01)
  hp=np.interp(ts,t,h);hm=np.interp(ts,meas['time_s'],meas['pressure_head_m']);e=hp-hm
  rec['methods'][method]={'source_drawings_zero_based_inclusive':[lo,hi-1],'csv':file,
    'domain_s':[float(t[0]),float(t[-1])],'comparison_domain_s':[float(ts[0]),float(ts[-1])],
    'graphical_rmse_m':float(np.sqrt(np.mean(e*e))),'graphical_mae_m':float(np.mean(abs(e))),'graphical_max_absolute_m':float(abs(e).max()),
    'peak_m':float(h.max()),'peak_time_s':float(t[np.argmax(h)]),'maximum_fragment_gap_s':float(np.diff(t).max()),'count':len(t)}
  print(c['fig'],method,rec['methods'][method])
 im.save(OUT/(c['stem']+'_reference_overlay.png'))
 report['cases'].append(rec)
(OUT/'published_reference_comparison.json').write_text(json.dumps(report,indent=2))
