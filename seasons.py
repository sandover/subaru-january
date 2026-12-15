"""Search all supplied HSC polygons with three planetary paths and a wider solar grid."""
import csv, gzip, json, sys, hashlib
from pathlib import Path
from datetime import datetime, timedelta
import numpy as np
from astropy.time import Time
from dynamics import geometry, sites, model
from perturbations.check import integrator

file=Path(sys.argv[1])
with file.open('rb') as f: print(hashlib.file_digest(f,'sha256').hexdigest())
with gzip.open(file,'rt') as f: table=list(csv.DictReader(f))
visits={r['# visit']:r for r in table}
print(len(visits),len(table))
times=[datetime.fromisoformat(r['utcobs'])+timedelta(seconds=float(r['exptime'])/2) for r in visits.values()]
tt,obs,*_=geometry([dict(station='T09',t=t,radec=[0,0]) for t in Time(times).mjd],sites(Path('site.txt')))
bounds=np.array([[float(r[k+'cra']),float(r[k+'cdec'])] for r in table for k in ('ll','ul','ur','lr')]).reshape(-1,4,2)
lookup={v:i for i,v in enumerate(visits)}
ids=np.array([lookup[r['# visit']] for r in table])
delta=np.roll(bounds,-1,axis=1)-bounds
states=json.load(open('pairs/nearby/results.json'))['states']
fixed=json.load(open('extend/h443-frozen.json'))
dt=tt-fixed['epoch_tdb_mjd']
predict=integrator(fixed['epoch_tdb_mjd'],dt,obs,1.)
with open('seasons.csv','w') as f:
    out=csv.writer(f)
    out.writerow(['model','state','visit','ccd','frame_id','utcobs','band','exptime','ra','dec'])
    for name,grid in [('planetary',fixed['family']),('solar',states)]:
        for j,state in enumerate(grid):
            y=np.array(state['state'])
            v=predict(y) if name=='planetary' else model(y,tt-state['reference_tdb_mjd'],obs)
            xy=np.rad2deg(np.array([np.arctan2(v[:,1],v[:,0]),np.arcsin(v[:,2])])).T
            offset=xy[ids,None,:]-bounds
            cross=delta[:,:,0]*offset[:,:,1]-delta[:,:,1]*offset[:,:,0]
            inside=(cross>=0).all(axis=1)|(cross<=0).all(axis=1)
            for i in np.flatnonzero(inside):
                r=table[i]
                out.writerow([name,j,*[r[k] for k in ['# visit','ccd','frame_id','utcobs','band','exptime']],*xy[ids[i]]])
