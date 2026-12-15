"""Reconstruct the five nights and compare the same-exposure known object."""
import json
import sys
from pathlib import Path
import numpy as np
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from astropy import units as u
sys.path[:0]=['.','perturbations']
from check import compare, parse, points, locations
from dynamics import fit_tracks,predict,rms

base=Path('pairs/five')
joined=json.loads((base.parent/'joined.json').read_text())['H443133']
fit=joined['fit']
rows=points(joined['tracks'])
status=json.loads((base.parent/'status.json').read_text())
assert status['control_returned']==3 and not status['failures']
records={o['obs80']:o for b in status['wamo'] for group in b['found'].values() for o in group}
link=[]
for group in joined['tracks']:
    for line in group['obs80']:
        assert records[line]['status']=='I'
        assert len(status['results'][line])==1 and status['results'][line][0]['obs80']==line
    link.append([group['id'],group['obs80'][0][15:25].replace(' ',''),'T09'])
assert len(rows)==17 and len(link)==5
known=[parse(s) for s in (base/'bs646.mpc').read_text().splitlines()]
same=[]
for row in rows:
    for alt in known:
        if row['station']==alt['station'] and row['t']==alt['t']:
            difference=(np.array(row['radec'])-alt['radec'])*[np.cos(np.radians(row['radec'][1])),1]
            same.append(dict(time=row['t'],arcsec=float(np.linalg.norm(difference)*3600)))
ends=fit_tracks([joined['tracks'][j] for j in (0,-1)],locations,(26,35,40,50,60,75,95,150,195))
inside={r['id']:rms(predict(ends,points([r]),locations)) for r in joined['tracks'][1:-1]}
# The repeated test array here checks the same 17 points, with no independent holdout.
force=compare(fit,rows,rows,True)
samples=[v for v in force['profile'] if v['escape_fraction']<1]
time=Time(fit['reference_tdb_mjd'],format='mjd',scale='tdb')
earth=(get_body_barycentric('earth',time)-get_body_barycentric('sun',time)).xyz.to_value('au')
mag=np.median([float(line[65:70]) for group in joined['tracks'] for line in group['obs80'] if line[70]=='i'])
distance=np.linalg.norm(fit['state'][:3]-earth)
absolute=mag-5*np.log10(distance*fit['heliocentric_au'])
diameter=2*u.au.to(u.km)*10**((-27.05-absolute)/5)
summary=dict(endpoints_only=ends, interior_errors=inside,trksubs=link,same_time= same,days=rows[-1]['t']-rows[0]['t'],
             planetary_fits=samples,median_i=mag,distance_au=distance,estimated_km=[diameter/np.sqrt(p) for p in (.2,.05)])
(base/'checks.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
print(link,len(same),min(v['arcsec'] for v in same),max(v['arcsec'] for v in same),summary['days'],mag,summary['estimated_km'])
print([(v['rms'],v['radius_au']) for v in samples])
