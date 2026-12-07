#!/usr/bin/env python3
"""Lossless PDF-vector extraction of Selek et al. (2004), printed p.82 Fig.5.

Run with the workspace gas_network_study virtualenv. No raster thresholding,
curve fitting, normalization to transient measurements, or source PDF changes.
"""
from pathlib import Path
import argparse, csv, hashlib, json
import numpy as np
import pymupdf as fitz
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

EXPECTED='da702cf3096b85d00d24287b4b15138c8b1b3d99770351ff5d8ccc271400bd50'
DEFAULT=Path('Selek_2004_source.pdf')
# Indices are PyMuPDF drawing indices, then contiguous subpath index.
ASSIGNMENTS={4.0:(430,0),7.7:(428,0),11.7:(429,0),15.6:(430,1),19.7:(431,0),23.6:(432,0),28.0:(433,0),33.0:(434,0)}

def chunks(items):
    result=[]; current=[]; end=None
    for index,item in enumerate(items):
        assert item[0]=='l', item[0]
        a,b=item[1:]
        if end is not None and abs(a-end)>1e-4:
            result.append(current); current=[]
        if not current: current.append([a.x,a.y,index])
        current.append([b.x,b.y,index]); end=b
    if current: result.append(current)
    return result

def write_csv(path, rows, fields):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--pdf',type=Path,default=DEFAULT);parser.add_argument('--out',type=Path,default=Path(__file__).resolve().parent)
    a=parser.parse_args();out=a.out;out.mkdir(parents=True,exist_ok=True)
    digest=hashlib.sha256(a.pdf.read_bytes()).hexdigest()
    if digest!=EXPECTED:raise ValueError('Source hash differs; inspect figure before changing index mapping.')
    doc=fitz.open(a.pdf);page=doc[4];drawings=page.get_drawings()
    r=drawings[421]['rect'];left,top,right,bottom=r.x0,r.y0,r.x1,r.y1
    sx=180/(right-left);sy=1.4/(bottom-top)
    rows=[];curves={};specs=[]
    for gate,(di,si) in ASSIGNMENTS.items():
        d=drawings[di];assert d['type']=='s' and d['color']==(0.,0.,0.)
        pts=np.asarray(chunks(d['items'])[si]);xy=pts[:,:2]
        nq=np.column_stack(((xy[:,0]-left)*sx,(bottom-xy[:,1])*sy))
        assert np.all(np.diff(nq[:,0])>0)
        curves[gate]=(xy,nq)
        for k,(coord,vals) in enumerate(zip(pts,nq)):
            rows.append(dict(gate_deg=gate,vertex=k,n11=float(vals[0]),Q11=float(vals[1]),pdf_x_pt=float(coord[0]),pdf_y_pt=float(coord[1]),drawing_index=di,subpath_index=si,item_index=int(coord[2]),origin='pdf_vector_stroke_centerline'))
        specs.append(dict(gate_deg=gate,drawing_index=di,subpath_index=si,vertices=len(nq),n11_min=float(nq[:,0].min()),n11_max=float(nq[:,0].max()),Q11_min=float(nq[:,1].min()),Q11_max=float(nq[:,1].max()),stroke_width_pt=d['width']))
    fields=list(rows[0]);write_csv(out/'figure5_map_curves.csv',rows,fields)
    nmax=min(v[1][-1,0] for v in curves.values())
    zero=[dict(gate_deg=0.,vertex=k,n11=n,Q11=0.,pdf_x_pt=left+n/sx,pdf_y_pt=bottom,drawing_index=421,subpath_index=-1,item_index=10,origin='closed_gate_constraint_axis_label_not_independent_curve') for k,n in enumerate([0.,float(nmax)])]
    write_csv(out/'figure5_map_with_closed_gate.csv',zero+rows,fields)
    solver_rows=[dict(gate_angle_deg=r['gate_deg'],n11=r['n11'],Q11=r['Q11'],origin=r['origin']) for r in zero+rows]
    write_csv(out/'figure5_map_for_solver.csv',solver_rows,list(solver_rows[0]))
    # Dense, regular numerical table is *interpolated* from original vertices.
    dense=[]
    for gate in [0.]+list(curves):
        for n in np.append(np.arange(0.,nmax,1.),nmax):
            q=0. if gate==0 else np.interp(n,curves[gate][1][:,0],curves[gate][1][:,1])
            dense.append(dict(gate_deg=gate,n11=float(n),Q11=float(q),origin='linear_interpolation_of_native_vertices' if gate else zero[0]['origin']))
    write_csv(out/'figure5_map_grid.csv',dense,list(dense[0]))
    # Initial values are paper inputs; do not force map through their implied Q11.
    Dr=3.87;Hn=53.6;n=166.7;Q=106.;gate0=22.5
    n0=n*Dr/np.sqrt(Hn);q0=Q/(Dr**2*np.sqrt(Hn));lo,hi=19.7,23.6
    qlo=np.interp(n0,curves[lo][1][:,0],curves[lo][1][:,1]);qhi=np.interp(n0,curves[hi][1][:,0],curves[hi][1][:,1])
    qmap=qlo+(gate0-lo)/(hi-lo)*(qhi-qlo)
    initial=dict(Dr_m=Dr,Hn_m=Hn,n_rpm=n,Q_m3_s=Q,gate_deg=gate0,n11=float(n0),Q11_table3=float(q0),Q11_map_linear_interpolation=float(qmap),Q_from_map_m3_s=float(qmap*Dr**2*np.sqrt(Hn)),relative_Q_difference_pct=float(100*(qmap/q0-1)),normalization_applied=False)
    # Axis tick coordinate residuals against uniform labelled spacing quantify artwork geometry.
    yitems=drawings[421]['items'][2:10];yactual=np.array([t[1].y for t in yitems]);yideal=bottom-np.arange(8)*(.2/sy)
    xitems=drawings[421]['items'][11:21];xactual=np.array([t[1].x for t in xitems]);xideal=left+np.arange(10)*(20/sx)
    tickerr=dict(max_x_pt=float(abs(xactual-xideal).max()),max_y_pt=float(abs(yactual-yideal).max()),max_x_n11=float(abs(xactual-xideal).max()*sx),max_y_Q11=float(abs(yactual-yideal).max()*sy))
    widths=[v['stroke_width_pt'] for v in specs]
    # QA: one-to-one overlay in actual PDF coordinates, no estimated hand clicks.
    clip=fitz.Rect(316,216,566,425);pix=page.get_pixmap(matrix=fitz.Matrix(4,4),clip=clip,alpha=False)
    arr=np.frombuffer(pix.samples,dtype=np.uint8).reshape(pix.height,pix.width,pix.n)
    plt.rcParams.update({'font.family':'Arial','font.size':9,'axes.labelsize':9,'xtick.labelsize':8,'ytick.labelsize':8})
    fig,axs=plt.subplots(1,2,figsize=(12,5.4),layout='constrained')
    axs[0].imshow(arr,extent=(clip.x0,clip.x1,clip.y1,clip.y0));axs[0].set_xlim(clip.x0,clip.x1);axs[0].set_ylim(clip.y1,clip.y0)
    colors=plt.get_cmap('tab10').colors
    for i,(gate,(xy,nq)) in enumerate(curves.items()):
        color=colors[i];axs[0].plot(xy[:,0],xy[:,1],color=color,lw=.75,alpha=.85)
        axs[0].scatter(xy[::20,0],xy[::20,1],s=8,color=color,marker='x',linewidths=.5)
        axs[1].plot(nq[:,0],nq[:,1],color=color,lw=1,label=f'{gate:g}°')
    axs[0].set_title('Original Fig. 5 + extracted vector stroke centres');axs[0].set_xlabel('PDF page x (pt)');axs[0].set_ylabel('PDF page y (pt)')
    axs[1].plot([0,nmax],[0,0],color='0.2',ls='--',lw=1,label='0°: closed-gate constraint')
    axs[1].scatter([n0],[q0],marker='x',s=45,lw=1.5,c='black',label='Table 3 initial condition')
    axs[1].set(xlabel=r'$n_{11}=nD_r/\sqrt{H_n}$',ylabel=r'$Q_{11}=Q/(D_r^2\sqrt{H_n})$',xlim=(0,180),ylim=(0,1.4),title='Native vertices, no smoothing or normalization')
    axs[1].legend(loc='upper left',fontsize=7.3,ncol=2);axs[1].grid(alpha=.12)
    fig.savefig(out/'figure5_map_coordinate_qa.png',dpi=220);plt.close(fig)
    crop=page.get_pixmap(matrix=fitz.Matrix(4,4),clip=clip,alpha=False);crop.save(out/'figure5_source_crop.png')
    manifest=dict(source_pdf=str(a.pdf.resolve()),source_sha256=digest,page_index_zero_based=4,printed_page=82,figure=5,citation='Selek, Kirkgöz and Selek (2004), Can. J. Civ. Eng. 31:78–85, doi:10.1139/l03-071',extractor='PyMuPDF get_drawings, black stroke centreline vertices; all selected segments are lines',pymupdf_version=fitz.VersionBind,axes_pdf_pt=dict(left=left,right=right,top=top,bottom=bottom),axis_limits=dict(n11=[0,180],Q11=[0,1.4]),curves=specs,closed_gate=dict(interpretation='Q11=0 closure constraint associated with phi=0 label on axis, no separate characteristic path',not_independent_digitization=True),axis_tick_geometry_residual=tickerr,nominal_half_stroke_reading_resolution=dict(n11=float(max(widths)/2*sx),Q11=float(max(widths)/2*sy),meaning='Artwork half-stroke width, not measurement/model uncertainty or statistical confidence interval'),interpolation=dict(along_n11='piecewise linear using native vertices',between_gate_curves='piecewise linear at requested n11',extrapolation='forbidden; caller must fail if n11 outside [0,nmax] or gate outside [0,33]',n11_shared_min=0.,n11_shared_max=float(nmax),positive_gate_range_deg=[4.,33.],closed_gate_range_deg=[0.,33.]),initial_condition_check=initial,gate_conversion=dict(phi0_deg=22.5,opening0_pct=82.,proportional_conversion='phi_deg = opening_pct * 22.5 / 82',caveat='Assumes plotted opening percentage proportional to angle, consistent with stated reference point; no independent actuator-stroke mapping supplied. Do not map 100% to 33 degrees.'),formula_units=dict(n='rpm',Dr='m',Hn='m',Q='m3/s',n11='rpm m^(1/2), conventional unit speed; not dimensionless',Q11='m^(1/2)/s, conventional unit discharge; not dimensionless'),outputs={})
    for f in ['extract_map.py','figure5_map_curves.csv','figure5_map_for_solver.csv','figure5_map_with_closed_gate.csv','figure5_map_grid.csv','figure5_map_coordinate_qa.png','figure5_source_crop.png']:
        path=out/f
        if path.exists():manifest['outputs'][f]={'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'bytes':path.stat().st_size}
    (out/'map_manifest.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps(dict(curves=specs,initial_condition_check=initial,resolution=manifest['nominal_half_stroke_reading_resolution'],tick_error=tickerr),indent=2))
if __name__=='__main__':main()
