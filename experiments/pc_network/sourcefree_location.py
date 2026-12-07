from pathlib import Path
import json,os
D=Path(__file__).resolve().parent
def sourcefree_root():
 value=os.environ.get('SOURCEFREE_BUNDLE')
 if value:return Path(value).expanduser().resolve()
 sibling=D.parent/'pc_realgas_network_nodal_20261015'
 if (sibling/'MANIFEST.json').exists():return sibling
 return Path(json.loads((D/'sourcefree_provenance.json').read_text())['sourcefree_bundle_path'])
