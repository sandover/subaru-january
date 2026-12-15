"""Map a fixed family of 277 trajectories to HSC exposure polygons."""
import csv,gzip,json,sys
from datetime import datetime,timedelta
from pathlib import Path
import numpy as np
from dynamics import geometry,sites,approximate
from astropy.time import Time

root=Path(__file__).resolve().parent
states=json.loads((root/'pairs/nearby/results.json').read_text())['states']
with gzip.open(sys.argv[1],'rt') as f:
    table=[r for r in csv.DictReader(f) if '2014-12-02'<=r['utcobs']<'2015-03-08']
visits={r['# visit']:r for r in table}
times=[datetime.fromisoformat(r['utcobs'])+timedelta(seconds=float(r['exptime'])/2) for r in visits.values()]
mjd=Time(times).mjd
tt,obs,*_=geometry([dict(station='T09',t=t,radec=[0,0]) for t in mjd],sites(root/'site.txt'))
vectors=np.array([approximate(np.array(s['state']),tt-s['reference_tdb_mjd'],obs) for s in states])
xy=np.rad2deg(np.stack((np.arctan2(vectors[:,:,1],vectors[:,:,0]),np.arcsin(vectors[:,:,2])),axis=-1))
index={key:i for i,key in enumerate(visits)}
records=[]
for row in table:
    i=index[row['# visit']]
    polygon=np.array([[float(row[k+'cra']),float(row[k+'cdec'])] for k in ('ll','ul','ur','lr')])
    a,b=(np.roll(polygon,-1,axis=0)-polygon).T
    x,y=(xy[:,i,None]-polygon).transpose(2,0,1)
    cross=a*y-b*x
    inside=(cross>=0).all(axis=1)|(cross<=0).all(axis=1)
    if inside.any():
        records.append(dict(**row,midpoint=times[i].isoformat(),nominal_ra=xy[0,i,0],nominal_dec=xy[0,i,1],nominal=int(inside[0]),covered=int(inside.sum()),indices=' '.join(map(str,np.flatnonzero(inside)))))
with (root/'coverage.csv').open('w') as f:
    writer=csv.DictWriter(f,fieldnames=records[0]);writer.writeheader();writer.writerows(records)
from collections import Counter
print(Counter((r['midpoint'][:10],r['band']) for r in records if r['nominal']))
