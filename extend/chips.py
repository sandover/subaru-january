"""Freeze the March 2016 exposure-level paths and retrieve target CCDs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import json
from pathlib import Path
import sys

from astropy.time import Time
import numpy as np
import requests

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'perturbations'))
from check import geometry, integrator, sites

SIA = 'https://astroarchive.noirlab.edu/api/sia/vohdu'
p = argparse.ArgumentParser(description=__doc__)
p.add_argument('cache', type=Path)
p.add_argument('--index-only', action='store_true')
a = p.parse_args()
a.cache.mkdir(parents=True, exist_ok=True)

model = json.loads((HERE/'h443-frozen.json').read_text())
data = json.loads((HERE/'h443-archive.json').read_text())
matches = sorted([r for year in data['years'] for r in year['matches'] if r['caldat']=='2016-03-08'],
                 key=lambda r:r['DATE-OBS'])
times = [Time(r['DATE-OBS'].replace(' ', 'T')).mjd + r['exposure']/172800 for r in matches]
t, obs, *_ = geometry([dict(station='807', t=d, radec=[150, 0.28]) for d in times], sites(HERE/'site.txt'))
predict = integrator(model['epoch_tdb_mjd'], t-model['epoch_tdb_mjd'], obs, 1.)
def projected(state):
    x, y, z = predict(np.array(state)).T
    return np.column_stack((np.rad2deg(np.arctan2(y, x)) % 360, np.rad2deg(np.arcsin(z))))
narrow = np.stack([projected(r['state']) for r in model['family']], axis=1)
family = json.loads((HERE.parent/'pairs/five/families.json').read_text())['H443133']
compatible = [(s, grid) for s, grid in zip(family['states'], family['astrometric_grid'], strict=True) if grid[0] <= .30]
tracks = np.stack([projected(s) for s, _ in compatible], axis=1)
paths = np.concatenate([narrow, tracks], axis=1)
FROZEN = HERE/'march-paths.json'
FROZEN.write_text(json.dumps(dict(grid=[v for _,v in compatible], fitted_states=len(narrow[0]),
    tracks=[dict(visit=r, midpoint=Time(mjd, format='mjd').isot, radec=c.round(8).tolist())
            for r,mjd,c in zip(matches,times,paths,strict=True)]),separators=(',',':'))+'\n')
names = {r['md5sum'] for r in matches}

def query(coords):
    params = {'POS': ','.join(f'{p:.8f}' for p in coords), 'SIZE': '.012', 'VERB': '3', 'format': 'json'}
    try:
        r = requests.get(SIA, params=params, timeout=21)
        r.raise_for_status()
        data = r.content
        if data[:2] == b'\x1f\x8b':
            data = gzip.decompress(data)
        return dict(url=r.url, rows=[v for v in json.loads(data)[1:] if v['md5sum'] in names])
    except (requests.RequestException, ValueError) as error:
        return dict(params=params, error=str(error), rows=[])


with ThreadPoolExecutor(max_workers=3) as pool:
    hits = list(pool.map(query, narrow[len(matches)//2]))
(HERE/'march-index.json').write_text(json.dumps(hits,indent=2)+'\n')
found = {}
for result in hits:
    print(len(result['rows']), result.get('error',''), flush=True)
    for r in result['rows']:
        found[r['md5sum'], r['hdu_idx'] + 1] = r
ordered = sorted(found.items(),key=lambda x:('izrg'.find(x[1]['filter'][0]),x[1]['file_dateobs']))


def fetch(item):
    (md5,index), row = item
    url = row['url'].split('?')[0]+f'?hdus={index}'
    path = a.cache/f'{md5}-{index}.fits.fz'
    if not path.exists():
        try:
            r=requests.get(url,timeout=38)
            r.raise_for_status()
            if not 10000<len(r.content)<30_000_000:
                raise ValueError(f'Unexpected response of {len(r.content)} bytes')
            path.write_bytes(r.content)
        except (requests.RequestException, ValueError) as error:
            print(row['filter'][0], str(error), flush=True)
            return dict(url=url,error=str(error),source=row)
    print(row['filter'][0], path.name, flush=True)
    return dict(url=url,file=path.name,source=row)


if not a.index_only:
    with ThreadPoolExecutor(max_workers=4) as pool:
        images=list(pool.map(fetch,ordered))
    (HERE/'march-chips.json').write_text(json.dumps(images,indent=2)+'\n')
