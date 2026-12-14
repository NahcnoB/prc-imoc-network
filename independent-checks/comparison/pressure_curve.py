#!/usr/bin/env python3
"""Minimum measured median integration times under a common pressure and mass test."""
# SPDX-License-Identifier: MIT
import csv, gzip, math, sys
from pathlib import Path
from statistics import median
import compare_implicit as c

lo, hi = .2, .5
def eligible(r):
    return max(r['timing'][k] for k in ('trap_global_pct','trap_pipe_pct')) <= .1

def start(r, rule):
    p = r['pressure_guarded_percent' if rule == 'guarded' else 'pressure_percent']
    return max(p['rms'], p['maximum']/4)

def envelope(rows, rule):
    # Combine equal breakpoints only after comparing all eligible times.
    ans = []
    for x in sorted({max(lo, start(r,rule)) for r in rows if start(r,rule)<=hi}):
        a = min((r for r in rows if start(r,rule)<=x), key=lambda r:(r['ms'],r['cfl']))
        if not ans or a['ms'] < ans[-1][1]['ms']:
            ans.append((x,a))
    return ans

def choose(steps,x):
    return next((r for t,r in reversed(steps) if t<=x),None)

def save(path,rows):
    with path.open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['fluid','rule','method','rms_limit_pct','max_limit_pct','case','cfl','dt_s',
                    'median_ms','raw_rms_pct','raw_max_pct','global_mass_pct','pipe_mass_pct',
                    'paired_median_time_over_prc'])
        w.writerows(rows)

def line(k,x,r,p):
    g,b,m=k
    a=[g,b,c.METHODS[m],x,4*x]
    if r is None:
        return a+['']*9
    return a+[r['id'],r['cfl'],r['dt_s'],r['ms'],r['pressure_percent']['rms'],
              r['pressure_percent']['maximum'],r['timing']['trap_global_pct'],
              r['timing']['trap_pipe_pct'],median(v/u for v,u in zip(r['times'],p['times'])) if p else '']

def alignment(root,curves):
    gas='ng'
    with (root/'reference/ng/nodes.csv').open() as f:
        ref={(round(float(z['time_s']),6),z['node_id']):float(z['pressure_pa']) for z in csv.DictReader(f)}
    for interp in ['linear_pa','quadratic_pa']:
        maxima=[]
        for m in ('prc','yow'):
            r=choose(curves[gas,'guarded',m],hi)
            target=r['id'].replace('_yow_','_comp_')
            errors={}
            with gzip.open(root/'records/pressures_ng.csv.gz','rt') as f:
                for z in csv.DictReader(f):
                    if z['case']==target:
                        k=round(float(z['time_s']),6),z['node_id']
                        c.require(k not in errors, k)
                        errors[k]=abs(float(z[interp])-ref[k])
            c.require(set(errors)=={(t,str(i)) for i in range(2,6) for t in range(0,86401,60)},target)
            mx=max(errors.values())
            rms=math.sqrt(math.fsum(e*e for e in errors.values())/len(errors))
            if interp=='linear_pa':
                c.close(mx,r['pressure']['maximum'])
                c.close(rms,r['pressure']['rms'])
            maxima.append(mx)
            print(interp,target,'rms/max Pa',rms,mx,'max (s,node)',max(errors,key=errors.get))
        print('reduction (%)',100*(1-maxima[0]/maxima[1]))

def plot(curves):
    tex=r"""\newcommand{\CostCurveFigure}{%
\begin{tikzpicture}[x=1mm,y=1mm,font=\fontsize{9}{10}\selectfont,text=black,
prc/.style={draw=blue!75!cyan,line width=1.35pt},
comp/.style={draw=red!75!black,line width=.95pt,dash pattern=on 3pt off 1.5pt},
fdm/.style={draw=teal!80!black,line width=1pt,densely dotted}]
\foreach \x/\style/\name in {9/prc/PRC,50/comp/Compensated iMOC,109/fdm/Implicit FDM}{
\draw[\style] (\x,87) -- +(9,0) node[right]{\name};}
\node[rotate=90] at (-12,37) {Minimum median time (ms)};
\node at (72,-8.5) {RMS pressure tolerance $\tau$ (\%)};
\foreach \x/\y/\titletext in {0/44/(a) Natural gas,78/44/(b) Hydrogen,0/0/(c) Natural gas,78/0/(d) Hydrogen}{
\begin{scope}[shift={(\x,\y)}]
\node[anchor=west] at (-1,36) {\bfseries\titletext};
\node[anchor=east] at (67,36) {\ifnum\y=0 Raw errors\else With allowances\fi};
\foreach \a/\t in {0/0.20,11/0.25,22/0.30,33/0.35,44/0.40,55/0.45,66/0.50}{
\draw[draw=black!12] (\a,33)--(\a,0) node[below]{\t};}
\foreach \b/\t in {0/10,7.157/30,15/100,22.157/300,30/1000}{
\draw[draw=black!15] (66,\b)--(0,\b) node[left]{\t};}
\draw[black!60] (0,33)--(0,0)--(66,0);
\end{scope}}"""
    for b,y in [('guarded',44),('raw',0)]:
        for g,x in [('ng',0),('h2',78)]:
            tex+='\n'+r'\begin{scope}[shift={(%d,%d)}]'%(x,y)
            for m,style in [('box','fdm'),('prc','prc'),('yow','comp')]:
                q=curves[g,b,m]
                def point(t,r):
                    return '(%.3f,%.3f)'%(220*(t-lo),15*math.log10(r['ms']/10))
                tex+='\n'+r'\draw['+style+'] '+' -| '.join(point(t,r) for t,r in q)+' -- '+point(hi,q[-1][1])+';'
            tex+='\n'+r'\end{scope}'
    return tex+'\n'+r'\end{tikzpicture}}'+'\n'

def main(root,out):
    out.mkdir(exist_ok=True,parents=True)
    rows=c.read_records(root)
    curves={(g,b,m):envelope([r for r in rows if r['fluid']==g and r['method']==m and eligible(r)],b)
            for g in c.GASES for b in ('guarded','raw') for m in c.METHODS}
    steps,points=[],[]
    for k,seq in curves.items():
        g,b,m=k
        ref=curves[g,b,'prc']
        for x,r in seq:
            steps.append(line(k,x,r,choose(ref,x)))
        for i in range(200,501,5):
            x=i/1000
            r=choose(seq,x)
            pool=[z for z in rows if z['fluid']==g and z['method']==m and eligible(z) and start(z,b)<=x]
            c.require(r==min(pool,key=lambda z:(z['ms'],z['cfl']),default=None),k)
            points.append(line(k,x,r,choose(ref,x)))
        if m=='yow':
            for t in sorted({a for a,_ in seq+ref}):
                a,p=choose(seq,t),choose(ref,t)
                if a and p:
                    print(g,b,'limit',t,'CFL PRC,comp',p['cfl'],a['cfl'],'ms',p['ms'],a['ms'])
    save(out/'curve_steps.csv',steps)
    save(out/'curve_points.csv',points)
    (out/'figure_S1.tex').write_text(plot(curves))
    alignment(root,curves)
if __name__=='__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]))
