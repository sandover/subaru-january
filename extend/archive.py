"""Find independent DECam seasons around the frozen H443133 forecasts."""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

from astropy.time import Time
import numpy as np
import requests

HERE = Path(__file__).resolve().parent
URL = 'https://astroarchive.noirlab.edu/api/adv_search/find/?limit=5000'
arg = argparse.ArgumentParser(description=__doc__)
arg.add_argument('cache', type=Path)
arg.add_argument('--track', type=Path, default=HERE/'h443-frozen.json')
arg.add_argument('--output', type=Path, default=HERE/'h443-archive.json')
arg.add_argument('--minimum', type=float, default=100)
a = arg.parse_args()
a.cache.mkdir(parents=True, exist_ok=True)
frozen = json.loads(a.track.read_text())
dates = frozen['dates']
tracks = np.asarray(frozen['daily_radec'])
selected = []


def fetch(year):
    day = [i for i, d in enumerate(dates) if d.startswith(str(year))]
    sky = tracks[day]
    low = sky.min(axis=(0,1)) - 1.35
    high = sky.max(axis=(0,1)) + 1.35
    query = dict(outfields='md5sum archive_filename caldat DATE-OBS ra_center dec_center exposure ifilter EXPNUM proposal release_date'.split(),
                search=[['caldat', dates[day[0]], dates[day[-1]]], ['ra_center', low[0], high[0]],
                        ['dec_center', low[1], high[1]], ['exposure', a.minimum, 5000], ['instrument', 'decam'],
                        ['proc_type', 'instcal'], ['prod_type', 'image']])
    prefix = 'h443' if a.track.name == 'h443-frozen.json' else a.track.stem
    if a.minimum != 100:
        prefix += f'-min{a.minimum:g}'
    file = a.cache / f'{prefix}-{year}.json'
    try:
        if file.exists():
            rows = json.loads(file.read_text())
        else:
            r = requests.post(URL, json=query, timeout=25)
            r.raise_for_status()
            rows = r.json()
            file.write_text(json.dumps(rows, separators=(',',':'))+'\n')
    except (requests.RequestException, ValueError) as error:
        return dict(year=year, query=query, error=str(error), matches=[])
    visits = {}
    for row in rows[1:]:
        visits[row['EXPNUM']] = row
    start_mjd = Time(dates[day[0]]).mjd
    matches = []
    for row in visits.values():
        offset = Time(row['DATE-OBS'].replace(' ', 'T')).mjd + row['exposure']/172800 - start_mjd
        i = int(offset)
        if not 0 <= i < len(sky)-1:
            continue
        f = offset - i
        center = [row['ra_center'], row['dec_center']]
        coord = sky[i]*(1-f)+sky[i+1]*f
        d = (coord - center) * np.cos(np.deg2rad([center[1], 0.]))
        separation = np.linalg.norm(d, axis=1)
        if separation.min() < 1.14:
            matches.append(dict(**row, radec=coord.round(7).tolist(), field_separations=separation.tolist()))
    print(year, len(visits), len(matches), flush=True)
    return dict(year=year, query=query, n=len(visits), matches=matches)


with ThreadPoolExecutor(max_workers=5) as pool:
    data = list(pool.map(fetch, range(int(dates[0][:4]), int(dates[-1][:4])+1)))
groups = defaultdict(list)
for batch in data:
    for row in batch['matches']:
        groups[row['caldat'],row['ifilter'].split()[0]].append(row)
ranked = sorted(groups.items(), key=lambda t:sum(r['exposure'] for r in t[1]), reverse=True)
for key, rows in ranked[:20]:
    print(key, len(rows), sum(r['exposure'] for r in rows), min(r['field_separations'][0] for r in rows), flush=True)
a.output.write_text(json.dumps(dict(url=URL,years=data),indent=2)+'\n')
