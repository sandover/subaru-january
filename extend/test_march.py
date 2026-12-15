"""Measure forced flux on the March 2016 paths and fixed-sky controls."""
import argparse
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import sys

from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
import numpy as np

HERE = Path(__file__).resolve().parent
from measure import cut, measurements, SCALE, stack
from register import references, solution

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('cache', type=Path)
p.add_argument('--gaia', action='store_true')
a = p.parse_args()
frozen = json.loads((HERE/'march-paths.json').read_text())
orbits = {r['visit']['EXPNUM']: r for r in frozen['tracks']}
centers = np.mean([r['radec'] for r in orbits.values()], axis=0)
by_band = defaultdict(dict)
quality = []
sources = sorted(a.cache.glob('*-*.fits.fz'))
for path in sources:
    with fits.open(path) as h:
        header = h[0].header
        num = header['EXPNUM']
        if num not in orbits:
            continue
        band = header['FILTER'][0]
        zero = header.get('MAGZERO')
        if zero is None:
            print(num, 'missing MAGZERO, testing relative r flux', flush=True)
            band += '_uncalibrated'
            zero = 30.
        wcs = WCS(h[1].header, naxis=2)
        try:
            image = h[1].data
        except (OSError, TypeError, ValueError) as error:
            print(num, 'incomplete detector', error, flush=True)
            continue
        width = float(np.clip((h[1].header.get('FWHM') or 4.5)/2.355, 1.1, 3.5))
        registration=None
        if a.gaia:
            coords=references(HERE/'march-gaia.csv',Time(header['DATE-OBS']).jyear)
            correction=solution(image,wcs,coords)
            if correction is None:
                print(num, 'insufficient Gaia registration stars', flush=True)
                continue
            wcs, registration=correction
            print(num, registration, flush=True)
        states = []
        for k, coord in enumerate(orbits[num]['radec']):
            im = cut(image,wcs,coord)
            if im is None:
                continue
            delta = (centers[k]-coord)*3600*np.cos(np.deg2rad([coord[1],0]))/SCALE
            measure = measurements(im,width,zero,delta)
            if measure:
                by_band[band].setdefault(k,{})[num] = dict(expnum=num, **measure)
                states.append(k)
        quality.append(dict(num=num, detector=h[1].name, filename=path.name, sha256=sha256(path.read_bytes()).hexdigest(),
                            magzero=zero, band=band, seeing_px=width*2.355, usable=states,
                            header_depth=header.get('PHOTDPTH'),registration=registration))
        print(num,band,len(states),flush=True)
result = {}
for band, states in by_band.items():
    answer = {}
    for k, table in states.items():
        rows=[table[n] for n in sorted(table)]
        answer[k]=dict(summary=stack(rows), images=rows,
                       alternating=[stack(rows[j::2]) for j in (0,1) if rows[j::2]])
    if band.endswith('_uncalibrated'):
        for item in answer.values():
            for group in [item['summary'], *item['alternating']]:
                group['mag5'] = None
                group['injected_5_sigma_counts'] = None
            for image in item['images']:
                image.pop('plants_flux')
    useful = [k for k in answer if answer[k]['summary']['n']>=2]
    ranked=sorted(useful,key=lambda k:answer[k]['summary']['score'],reverse=True)
    print('band',band,'useful',len(useful),'top',
          [(k,round(answer[k]['summary']['score'],2),round(answer[k]['summary']['fixed_score'],2),
            None if answer[k]['summary']['mag5'] is None else round(answer[k]['summary']['mag5'],2)) for k in ranked[:8]],flush=True)
    result[band]=answer
(HERE/('march-gaia-results.json' if a.gaia else 'march-results.json')).write_text(json.dumps(dict(frames=quality,bands=result),separators=(',',':'),
                                                       allow_nan=False)+'\n')
