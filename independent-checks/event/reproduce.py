from pathlib import Path
import csv, gzip
from bisect import bisect_left
O=Path(__file__).resolve().parent
def read(f):
 with (gzip.open(f,'rt') if f.suffix=='.gz' else f.open()) as fi:return list(csv.DictReader(fi))
def getSeries(f):return [(float(z['time_s']),float(z['pressure_pa'])) for z in read(f) if z.get('node_index','1')=='1']
def ip(z,t,q=False):
 i=bisect_left(z,(t,-1.0))
 assert 0<i<len(z)-1
 x,a=z[i-1];y,b=z[i];r,c=z[i+1]
 if not q:return a+(b-a)*(t-x)/(y-x)
 return a*(t-y)*(t-r)/(x-y)/(x-r)+b*(t-x)*(t-r)/(y-x)/(y-r)+c*(t-x)*(t-y)/(r-x)/(r-y)
import sys
dense=getSeries(O/('dense.csv.gz' if len(sys.argv)==1 else sys.argv[1]))
P=[]
for method,cfl in [('prc','1.25'),('yow','12'),('box','2'),('prc','3'),('prc','2'),('box','10'),('box','8')]:
 key=f'ng_{method}_k2_C{cfl}'
 a=getSeries(O/(key+'.csv'))
 for qi in [False,True]:
  for e in [21600,25200,64800,68400]:
   i=bisect_left(a,(e,-1.0))
   s=[(t,ip(dense,t)) for t,_ in a[i-1:i+2]]
   x=ip(a,e,qi);r=ip(dense,e);m=ip(s,e,qi)
   P.append(dict(method=method,cfl=cfl,align='quadratic' if qi else 'linear',event_h=e/3600,prior_gap_s=e-s[0][0],next_gap_s=s[1][0]-e,total_kpa=(x-r)/1000,reference_interpolation_kpa=(m-r)/1000,weighted_method_error_kpa=(x-m)/1000))
   if e==68400 or (method=='yow' and not qi):print(key,qi,e/3600,round((x-r)/1000,4),round((m-r)/1000,4),round((x-m)/1000,4))
with (O/'check.csv').open('w')as f:
 w=csv.DictWriter(f,fieldnames=list(P[0]));w.writeheader();w.writerows(P)
