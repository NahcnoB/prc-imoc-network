"""Literal vector recovery of Selek et al. 2004, Figs 6--8.
No time alignment, data fitting, smoothing, pressure calibration or closure truncation.
Drawing indices are zero-based PyMuPDF get_drawings indices for the SHA-pinned PDF.
"""
from pathlib import Path
import hashlib,json,csv
import numpy as np
import pymupdf as fitz
from PIL import Image,ImageDraw

OUT=Path(__file__).resolve().parent
import argparse
parser=argparse.ArgumentParser();parser.add_argument('--pdf',type=Path,required=True)
SRC=parser.parse_args().pdf
DOC=fitz.open(SRC)
CASES=[
 dict(fig=6,name='load_rejection',page=5,gate=[253],frequency=list(range(254,397)),pressure=[935],
      x0=164.9459991455078,xmax=480.8909912109375,tmax=25.,
      yin0=173.9580078125,yin100=89.25701904296875,
      yp50=(327.8970031738281+327.9750061035156)/2,yp90=204.72998046875,
      nominal_closure_s=19.,clip=[135,84,490,350]),
 dict(fig=7,name='emergency_shutdown',page=5,gate=[1315],frequency=list(range(1316,1449)),pressure=[1809,1810],
      x0=173.03399658203125,xmax=468.83099365234375,tmax=22.,
      yin0=479.90301513671875,yin100=(400.3630065917969+400.4360046386719)/2,
      yp50=624.39599609375,yp90=508.7869873046875,
      nominal_closure_s=15.5,clip=[135,396,490,646]),
 dict(fig=8,name='quick_stop',page=6,gate=[504],frequency=list(range(505,628)),pressure=[908],
      x0=171.69393920898438,xmax=469.39642333984375,tmax=22.,
      yin0=168.3304443359375,yin100=89.156005859375,
      yp50=(312.12542724609375+312.1982421875)/2,yp90=197.07513427734375,
      nominal_closure_s=14.5,clip=[135,84,490,334]),
]

def segments(d):
    ans=[]
    for it in d['items']:
        if it[0]=='l':ans.append((np.array(it[1]),np.array(it[2])))
        elif it[0]=='c':
            pts=np.array([it[1],it[2],it[3],it[4]]);t=np.linspace(0,1,40)
            q=(1-t[:,None])**3*pts[0]+3*(1-t[:,None])**2*t[:,None]*pts[1]+3*(1-t[:,None])*t[:,None]**2*pts[2]+t[:,None]**3*pts[3]
            ans.extend(zip(q[:-1],q[1:]))
        elif it[0]=='re':
            r=it[1];q=np.array([[r.x0,r.y0],[r.x1,r.y0],[r.x1,r.y1],[r.x0,r.y1],[r.x0,r.y0]])
            ans.extend(zip(q[:-1],q[1:]))
        else:raise ValueError(it[0])
    return ans

def vertices(drawings,ids):
    p=[]
    for i in ids:
        for a,b in segments(drawings[i]):
            if not p or not np.allclose(p[-1],a,atol=1e-6):p.append(a)
            p.append(b)
    return np.array(p)

def centerline(drawings,ids,x0,x1):
    seg=[z for i in ids for z in segments(drawings[i])]
    # Fine x grid + every original outline corner so peaks are not skipped.
    xs=np.unique(np.r_[np.arange(x0,x1,.12),x1,[p[0] for a,b in seg for p in [a,b] if x0<=p[0]<=x1]])
    points=[]
    for x in xs:
        yy=[]
        for a,b in seg:
            if abs(b[0]-a[0])<1e-10:continue
            if min(a[0],b[0])-1e-9<=x<=max(a[0],b[0])+1e-9:
                yy.append(a[1]+(x-a[0])/(b[0]-a[0])*(b[1]-a[1]))
        if len(yy)>=2:points.append((x,(min(yy)+max(yy))/2,(max(yy)-min(yy))/2))
    return np.array(points)

def savecsv(p,cols,data):
    with open(p,'w') as f:
        w=csv.writer(f);w.writerow(cols);w.writerows(data)

meta={'source':str(SRC),'source_sha256':hashlib.sha256(SRC.read_bytes()).hexdigest(),
      'extraction':'Vector geometry, no raster trace; original axes only. Pressure recovered from midpoint of filled thick-solid stroke outline at each x.',
      'not_raw_measurements':True,'no_time_shift_or_fitting':True,
      'frequency_note':'Dotted curve is a printed line style. Dot centers are not asserted to be original instrument sample times.',
      'input_note':'Native input curves stop at closure; no post-closure frequency invented. Gate endpoint zero read from original zero tick. Slight nonzero initial times are PDF axis/curve registration, not shifted.',
      'reading_bounds_note':'Conservative graphical reading bounds, not statistical confidence intervals or instrument uncertainties; time 0.06 s, input 0.8 percentage points/Hz, head base 0.30 m plus actual vertical halfstroke if greater. Original plot registration dominates PDF decimal precision.',
      'cases':[]}

for c in CASES:
    dr=DOC[c['page']].get_drawings();stem=f"fig{c['fig']}_{c['name']}"
    sx=c['tmax']/(c['xmax']-c['x0']);si=100/(c['yin0']-c['yin100']);sp=40/(c['yp50']-c['yp90'])
    gate=vertices(dr,c['gate'])
    freq=np.array([[(dr[i]['rect'].x0+dr[i]['rect'].x1)/2,(dr[i]['rect'].y0+dr[i]['rect'].y1)/2] for i in c['frequency']])
    # Keep observed pressure domain; never extend the measured line to axis endpoint.
    actual_lo=max(c['x0'],min(dr[i]['rect'].x0 for i in c['pressure']))
    actual_hi=min(c['xmax'],max(dr[i]['rect'].x1 for i in c['pressure']))
    pres=centerline(dr,c['pressure'],actual_lo,actual_hi)
    gdat=np.c_[(gate[:,0]-c['x0'])*sx,(c['yin0']-gate[:,1])*si,gate]
    fdat=np.c_[(freq[:,0]-c['x0'])*sx,(c['yin0']-freq[:,1])*si,freq]
    pdat=np.c_[(pres[:,0]-c['x0'])*sx,50+(c['yp50']-pres[:,1])*sp,np.full(len(pres),.06),np.maximum(.30,pres[:,2]*sp),pres[:,:2]]
    savecsv(OUT/(stem+'_gate.csv'),['time_s','gate_percent','pdf_x_pt','pdf_y_pt'],gdat)
    savecsv(OUT/(stem+'_frequency.csv'),['time_s','frequency_hz','pdf_x_pt','pdf_y_pt'],fdat)
    savecsv(OUT/(stem+'_pressure_measured.csv'),['time_s','pressure_head_m','time_reading_bound_s','head_reading_bound_m','pdf_x_pt','pdf_y_pt'],pdat)
    # Audit view: colored lines lie directly on the original PDF; no altered axes.
    clip=fitz.Rect(c['clip']);scale=4
    pix=DOC[c['page']].get_pixmap(matrix=fitz.Matrix(scale,scale),clip=clip,alpha=False)
    im=Image.frombytes('RGB',[pix.width,pix.height],pix.samples);dd=ImageDraw.Draw(im)
    def px(p):return [(float((x-clip.x0)*scale),float((y-clip.y0)*scale)) for x,y in p]
    for pts,color in [(gate,(0,140,235)),(freq,(220,0,200)),(pres[:,:2],(220,45,0))]:
        dd.line(px(pts),fill=color,width=2)
    im.save(OUT/(stem+'_overlay.png'))
    im0=Image.frombytes('RGB',[pix.width,pix.height],pix.samples);im0.save(OUT/(stem+'_original.png'))
    rec=dict(c)
    rec.update(dict(stem=stem,gate_domain_s=gdat[[0,-1],0].tolist(),gate_endpoint_percent=gdat[[0,-1],1].tolist(),
       frequency_domain_s=fdat[[0,-1],0].tolist(),frequency_endpoint_hz=fdat[[0,-1],1].tolist(),
       pressure_domain_s=pdat[[0,-1],0].tolist(),pressure_max_m=float(pdat[:,1].max()),
       pressure_max_time_s=float(pdat[np.argmax(pdat[:,1]),0]),pressure_min_m=float(pdat[:,1].min()),
       counts={'gate':len(gdat),'frequency':len(fdat),'pressure':len(pdat)},pressure_recovered_halfstroke_max_m=float((pres[:,2]*sp).max())))
    meta['cases'].append(rec)
    print(stem,rec['gate_domain_s'],rec['gate_endpoint_percent'],rec['frequency_domain_s'],rec['pressure_domain_s'],rec['pressure_max_m'],rec['pressure_max_time_s'])
    # Source geometry retained verbatim in JSON-compatible numeric points.
    raw={str(i):{'type':dr[i]['type'],'width':dr[i]['width'],'rect':list(dr[i]['rect']),'segments':[[a.tolist(),b.tolist()] for a,b in segments(dr[i])]} for i in c['gate']+c['frequency']+c['pressure']}
    (OUT/(stem+'_source_geometry.json')).write_text(json.dumps(raw,indent=2))
(OUT/'metadata.json').write_text(json.dumps(meta,indent=2))
