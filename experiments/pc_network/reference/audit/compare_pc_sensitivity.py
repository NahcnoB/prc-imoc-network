"""Reference-grid sensitivity evaluated only at coincident PC grid points.
Uses the exact same six norms as the PC error calculation, including junction maxima.
No extrapolated or interpolated reference is used.
"""
from pathlib import Path
import sys,json,hashlib
import numpy as np
D=Path(__file__).resolve().parent; W=D.parent.parent
sys.path.insert(0,str(W)); import analyze as ana

def restrict(ref, fields):
    out={}
    for t in ana.taus:
        out[t]=[]
        for a,b in zip(fields[t],ref[t]):
            ratio=(len(b["x"])-1)//(len(a["x"])-1)
            assert ratio>=1 and len(b["x"])-1==ratio*(len(a["x"])-1)
            assert np.max(abs(a["x"]-b["x"][::ratio]))<1e-7
            out[t].append({v:b[v][::ratio] for v in ["x","p","M"]})
    return out

def main():
 rows=[]
 for fluid in ["ng","h2"]:
  for top in ["star","loop"]:
   if not (D.parent/"runs"/f"{fluid}_{top}_m256_cfl0.4_tau8"/"metadata.json").exists():continue
   refs={m:ana.read_reference(fluid,top,m) for m in [128,256]}
   for mode in ["pc","prc"]:
    for cfl in ([.5,1,2,4] if mode=="pc" else [1]):
     for m in [4,8,16,32,64,128]:
      folder=W/"runs"/f"{fluid}_{top}_{mode}_m{m}_cfl{cfl:g}"
      if not (folder/"run.json").exists():continue
      a,pipes=ana.read_run(folder)
      b128=restrict(refs[128],a); b256=restrict(refs[256],a)
      e=ana.error(a,b256,pipes); r=ana.error(b128,b256,pipes)
      row={"fluid":fluid,"topology":top,"mode":mode,"cfl":cfl,"m":m,"PC_error_to_raw256":e,"reference128_to256_at_PC_nodes":r,
       "fraction":{k:r["pooled"][k]/e["pooled"][k] for k in e["pooled"]}}
      rows.append(row)
 out={"definition":"Reference128-to256 difference divided by PC error relative to raw256; both evaluated at coincident PC mesh nodes. Four snapshots tau=2,4,6,8; length-weighted trapezoidal spatial RMS, equal-time pooled RMS, max across all nodes/snapshots.","rows":rows}
 (D/"pc_reference_sensitivity.json").write_text(json.dumps(out,indent=2)+"\n")
 for r in rows:
  if r["mode"]=="pc" and r["m"] in [8,16,32,64,128]:
   print(r["fluid"],r["topology"],r["cfl"],r["m"],"maxfraction",max(r["fraction"].values()),"p_rms_fraction",r["fraction"]["p_rms"],flush=True)
if __name__=="__main__":main()
