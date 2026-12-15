"""Try same-pointing r and z detectors absent from the positional image index."""
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys

import requests

HERE=Path(__file__).resolve().parent
cache=Path(sys.argv[1])
data=json.loads((HERE/'march-paths.json').read_text())
numbers={524692,524693,524694,524700,524701,524702}
targets=[v['visit'] for v in data['tracks'] if v['visit']['EXPNUM'] in numbers]


def get(row):
    url=f"https://astroarchive.noirlab.edu/api/retrieve/{row['md5sum']}/?hdus=29"
    file=cache/f"{row['md5sum']}-29.fits.fz"
    try:
        if not file.exists():
            r=requests.get(url,timeout=38)
            r.raise_for_status()
            if not 10000<len(r.content)<30_000_000:
                raise ValueError(f'Unexpected response of {len(r.content)} bytes')
            file.write_bytes(r.content)
        result=dict(url=url,file=file.name)
    except (requests.RequestException, ValueError) as e:
        result=dict(url=url,error=str(e))
    print(row['EXPNUM'],result,flush=True)
    return dict(expnum=row['EXPNUM'],**result)


with ThreadPoolExecutor(max_workers=3) as pool:
    results=list(pool.map(get,targets))
(HERE/'march-extra-chips.json').write_text(json.dumps(results,indent=2)+'\n')
