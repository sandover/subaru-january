"""Propagate the full short-arc grid under planetary gravity into earlier and later images."""
import json,csv
from datetime import datetime,timedelta
from astropy.time import Time
import numpy as np
from perturbations.check import integrator,geometry,sites
from pathlib import Path
states=json.load(open('pairs/nearby/results.json'))['states']
frames={r['visit']:r for r in csv.DictReader(open('seasons.csv')) if r['utcobs'][:4]!='2015'}
times=Time([datetime.fromisoformat(r['utcobs'])+timedelta(seconds=float(r['exptime'])/2) for r in frames.values()])
tt,obs,*_=geometry([dict(station='T09',t=t,radec=[0,0]) for t in times.mjd],sites(Path('site.txt')))
pred={}
with open('wider.csv','w') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['state','visit','utc','band','ra','dec'])
    for i,r in enumerate(states):
        epoch=r['reference_tdb_mjd']
        if epoch not in pred:pred[epoch]=integrator(epoch,tt-epoch,obs,1.)
        x,y,z=pred[epoch](np.array(r['state'])).T
        for k,t,a,b in zip(frames,times.isot,np.degrees(np.arctan2(y,x)),np.degrees(np.arcsin(z))):
            w.writerow([i,k,t,frames[k]['band'],a,b])
