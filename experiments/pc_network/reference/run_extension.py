import sys
from reference import run,D
fluid=sys.argv[1]
for m,cfl in [(128,.4),(64,.2),(256,.4)]:
 for topology in ['star','loop']:
  tag=f'{fluid}_{topology}_m{m}_cfl{cfl:g}_tau8'
  if (D/'runs'/tag/'metadata.json').exists():print('Already complete:',tag,flush=True);continue
  run(fluid,topology,m,cfl)
