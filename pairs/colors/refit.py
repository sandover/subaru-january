"""Refit the five January nights after excluding positions near fixed sources."""
import json
from pathlib import Path
import sys

from astropy.utils import iers

HERE = Path(__file__).resolve().parent
UNLINKED = HERE.parents[1]
sys.path.insert(0,str(UNLINKED))
from dynamics import fit_tracks, points, predict, rms, sites

RADII = (26,35,40,50,60,75,95,150,195)
iers.conf.auto_download = False
LOCATION = sites(UNLINKED/'perturbations/site.txt')


def evaluate(tracks, threshold, catalogue):
    keep, removed = [],[]
    for t in tracks:
        kept_positions, kept_lines = [],[]
        for obs, line in zip(t['observations'],t['obs80'],strict=True):
            comparison = catalogue[line]
            separation = min(comparison[n]['distance_arcsec'] for n in ('classic','legacy'))
            if separation >= threshold:
                kept_positions.append(obs)
                kept_lines.append(line)
            else:
                removed.append(dict(obs80=line,separation_arcsec=separation))
        if kept_positions:
            keep.append(dict(t,observations=kept_positions,obs80=kept_lines))
    record = dict(fit=fit_tracks(keep,LOCATION,RADII),removed=removed)
    filtered = {t['night']:t for t in keep}
    checks = []
    for t in tracks:
        held = t['night']
        eligible = [g for g in keep if g['night']!=held]
        fit = fit_tracks(eligible,LOCATION,RADII)
        row = dict(date=t['obs80'][0][15:25].replace(' ','-'),retained=len(filtered.get(held,{'observations':[]})['observations']),
                   all_held_rms=rms(predict(fit,points([t]),LOCATION)))
        if held in filtered:
            row['retained_held_rms'] = rms(predict(fit,points([filtered[held]]),LOCATION))
        checks.append(row)
    endpoint_fit = fit_tracks([keep[0],keep[-1]],LOCATION,RADII)
    end_check = [dict(date=t['obs80'][0][15:25].replace(' ','-'),
                      all_rms=rms(predict(endpoint_fit,points([t]),LOCATION)),
                      retained_rms=rms(predict(endpoint_fit,points([filtered[t['night']]]),LOCATION))
                      if t['night'] in filtered else None) for t in tracks]
    record.update(checks=checks,endpoint_fit=endpoint_fit,endpoint_forecasts=end_check)
    return record


def main():
    tracks = json.loads((HERE.parent/'joined.json').read_text())['H443133']['tracks']
    rows = json.loads((HERE/'audit.json').read_text())['stamps']
    catalogue = {row['obs80']:row for row in rows}
    tests = {}
    for threshold in (0,1,1.5,2):
        r = evaluate(tracks,threshold,catalogue)
        tests[str(threshold)] = r
        print(threshold, len(r['removed']),r['fit']['heliocentric_au'],r['fit']['rms_arcsec'],
              [(x['date'],x['retained'],round(x.get('retained_held_rms',x['all_held_rms']),3)) for x in r['checks']],
              [(x['date'],round(x['all_rms'],3)) for x in r['endpoint_forecasts'][1:-1]],flush=True)
    (HERE/'blend-refits.json').write_text(json.dumps(tests,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
