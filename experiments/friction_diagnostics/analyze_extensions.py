from pathlib import Path
import json,math,csv,numpy as np
from analyze_controls import errors
D=Path(__file__).resolve().parent
rows=[]
for label,dirs,taus in [
 ('linear_drag_16_32_64',[f'linear_drag_pipe_m{m}_cfl2' for m in [16,32,64]],[2,4,6,8]),
 ('linear_drag_32_64_128',[f'linear_drag_pipe_m{m}_cfl2' for m in [32,64,128]],[2,4,6,8]),
 ('Darcy_pipe_32_64_128',[f'linear_pipe_f0.01_m{m}_cfl2' for m in [32,64,128]],[2,4,6,8]),
 ('periodic_large_reversing',[f'periodic_shifted_a1e+06_M0_m{m}' for m in [16,32,64]],[2.1,4.3,6.5,7.7]),
 ('periodic_small_positive_samples',[f'periodic_shifted_a10000_M50_m{m}' for m in [16,32,64]],[2.1,4.3,6.5,7.7])]:
 folders=[D/'runs'/s for s in dirs];c=errors(folders[0],folders[1],taus);f=errors(folders[1],folders[2],taus)
 row=dict(label=label,directories=dirs,taus=taus,coarse_difference=c,fine_difference=f,orders={k:math.log2(c['pooled'][k]/f['pooled'][k]) for k in f['pooled']})
 rows.append(row);print(label,row['orders'],flush=True)
(D/'extension_results.json').write_text(json.dumps(rows,indent=2)+'\n')
