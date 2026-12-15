"""Extend the four-field pilot to all Subaru nights in the 2012–26 snapshot."""
import gzip
import hashlib
import json
from pathlib import Path
import sys
sys.path.insert(0,'.')
from pilot import collect, link_four, shifted
from dynamics import sites

source=Path(sys.argv[1])
print(hashlib.file_digest(source.open('rb'),'sha256').hexdigest())
locations=sites(Path('perturbations/site.txt'))
with gzip.open(source,'rt',encoding='ascii',errors='replace') as stream:
    tracks,counts=collect((s.rstrip('\r\n') for s in stream if '2012'<=s[15:19]<='2026'),False,{'T09'},22/24)
print(counts,flush=True)
for name,rows in [('full',tracks),('shifted',shifted(tracks))]:
    case=link_four(rows,locations,save_training=True)
    print(name,case['counts'],flush=True)
    case['input_counts']=counts
    Path('pairs',name+'.json').write_text(json.dumps(case,indent=2,allow_nan=False)+'\n')
