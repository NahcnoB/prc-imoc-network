from pathlib import Path
import json,hashlib
from reference import run,D
for m in [16,32,64]:
 for fluid in ['ng','h2']:
  for topology in ['star','loop']:
   tag=f'{fluid}_{topology}_m{m}_cfl0.4_tau8'
   if (D/'runs'/tag/'metadata.json').exists():
    print('Already complete:',tag,flush=True);continue
   run(fluid,topology,m,.4)
