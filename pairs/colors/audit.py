"""Compare the submitted magnitudes, static catalogues and same-exposure MPC rows."""
import argparse
from collections import defaultdict
import gzip
import json
from math import cos, hypot, radians
from pathlib import Path
import sys

import numpy as np
from astropy.table import Table

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from dynamics import read_row


def observations():
    tracks = json.loads((HERE.parent/'joined.json').read_text())['H443133']['tracks']
    result = []
    for track in tracks:
        for row, line in zip(track['observations'], track['obs80'], strict=True):
            result.append(dict(label=track['id'],date=line[15:25].replace(' ','-'),
                               time_key=line[15:33],mjd=row[0],ra=row[1],dec=row[2],
                               mag=float(line[65:70]),band=line[70],obs80=line))
    return result


def separation(table, obs):
    return 3600*np.hypot((table['ra']-obs['ra'])*cos(radians(obs['dec'])),table['dec']-obs['dec'])


def as_magnitude(flux):
    return float(22.5-2.5*np.log10(flux)) if flux > 0 else None


def match_catalogues(stamps, cache):
    classic = Table.read(cache/'cosmos2020c.csv')
    legacy = Table.read(cache/'legacy.fits.gz')
    legacy = legacy[legacy['brick_primary']]
    gaia = Table.read(cache/'gaia-dr3.csv')
    catalogues = [('classic',classic),('legacy',legacy),('gaia',gaia)]
    for obs in stamps:
        for name, table in catalogues:
            dist = separation(table,obs)
            idx = dist.argmin()
            row = table[idx]
            item = {'distance_arcsec':float(dist[idx]),'ra':float(row['ra']),'dec':float(row['dec']),
                    'count_1arcsec':int(np.count_nonzero(dist<=1))}
            if name=='classic':
                item.update(id=int(row['id']),flag_hsc=int(row['flag_hsc']),
                            mags={b:float(row[f'hsc_{b}_mag_aper2'])
                                  if np.isfinite(row[f'hsc_{b}_mag_aper2']) else None
                                  for b in 'giz'})
            if name=='legacy':
                item.update(id=f"{row['brickname']}/{row['objid']}",type=row['type'],
                            mags={b:as_magnitude(row[f'flux_{b}']) for b in 'giz'},
                            flux_snr={b:float(row[f'flux_{b}']*np.sqrt(row[f'flux_ivar_{b}'])) for b in 'giz'},
                            approximate_depth={b:as_magnitude(5/np.sqrt(row[f'psfdepth_{b}']))
                                               if row[f'psfdepth_{b}']>0 else None for b in 'giz'})
            if name=='gaia':
                item.update(id=str(row['source_id']),g=float(row['phot_g_mean_mag']))
            obs[name] = item
    counts = {name:len(table) for name,table in catalogues}
    for name in ('cosmos2015','cosmos2020f'):
        counts[name] = len(Table.read(cache/f'{name}.csv'))
    return counts


def same_exposure_controls(stamps, itf):
    wanted = {row['time_key']:row for row in stamps}
    selected = []
    dates = {}
    with gzip.open(itf,'rt',encoding='ascii',errors='replace') as stream:
        for line in stream:
            if len(line.rstrip('\r\n'))!=80 or line[77:80]!='T09' or line[14] not in 'CB':
                continue
            obs = wanted.get(line[15:33])
            if obs is None or line[70]!=obs['band'] or not line[65:70].strip():
                continue
            label = line[:12].strip()
            if label in {'H443133','H474186','H474185','H474183'}:
                continue
            try:
                _, ra, dec = read_row(line,dates)
                mag = float(line[65:70])
            except ValueError:
                continue
            distance = hypot((ra-obs['ra'])*cos(radians(obs['dec'])),dec-obs['dec'])
            if distance<=0.30:
                selected.append(dict(date=obs['date'],label=label,stamp=obs['time_key'],
                                     mag=mag,obs80=line.rstrip()))
    return selected


def compare(stamps,controls):
    sample = defaultdict(list)
    for row in controls:
        sample[row['date'],row['label']].append(row)
    comparisons=[]
    for date in sorted({obs['date'] for obs in stamps}):
        track=[row for row in stamps if row['date']==date]
        mags=np.array([row['mag'] for row in track])
        median=float(np.median(mags))
        ranges=[]
        for (night,label), rows in sample.items():
            if night!=date:
                continue
            per_stamp={row['stamp']:row['mag'] for row in rows}
            control=np.array(list(per_stamp.values()))
            if len(control)==len(mags) and abs(float(np.median(control))-median)<=1:
                ranges.append(dict(label=label,median=float(np.median(control)),span=float(np.ptp(control))))
        median_span=float(np.median([r['span'] for r in ranges])) if ranges else None
        out=dict(date=date,band=track[0]['band'],n=len(mags),median=median,span=float(np.ptp(mags)),
                 minutes=float((track[-1]['mjd']-track[0]['mjd'])*1440),
                 same_exposure_median_span=median_span,controls=ranges)
        comparisons.append(out)
        print(date,track[0]['band'],median,round(float(np.ptp(mags)),2),len(ranges),median_span)
    return comparisons


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('cache',type=Path)
    p.add_argument('itf',type=Path)
    args=p.parse_args()
    stamps=observations()
    counts=match_catalogues(stamps,args.cache)
    controls=same_exposure_controls(stamps,args.itf)
    results=compare(stamps,controls)
    known=[]
    for line in (HERE.parent/'five/bs646.mpc').read_text().splitlines():
        if line[15:33] in {obs['time_key'] for obs in stamps}:
            known.append(line)
    colors = {}
    for exclusion in (0,1,1.5,2):
        keep = [s for s in stamps if min(s['legacy']['distance_arcsec'],
                                      s['classic']['distance_arcsec'])>=exclusion]
        magnitudes = {band:[s['mag'] for s in keep if s['band']==band] for band in 'giz'}
        medians = {band:float(np.median(v)) if v else None for band,v in magnitudes.items()}
        counts_by_band = {band:sum(s['band']==band for s in keep) for band in 'giz'}
        colors[str(exclusion)] = dict(medians=medians,counts=counts_by_band,
                                      g_minus_i=None if medians['g'] is None else medians['g']-medians['i'],
                                      i_minus_z=medians['i']-medians['z'])
    record=dict(catalogue_counts=counts,stamps=stamps,comparison=results,
                color_sensitivity=colors,
                same_exposure_records=controls,known_2015_BS646_rows=known)
    (HERE/'audit.json').write_text(json.dumps(record,indent=2,allow_nan=False)+'\n')
    print(counts,len(controls),len(known))


if __name__=='__main__':
    main()
