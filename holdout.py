"""Compare position-free peak lists to predictions trained on different nights."""
from pathlib import Path
import json,sys
import numpy as np
from astropy.time import Time
from scipy.ndimage import gaussian_filter,maximum_filter,map_coordinates
from scipy.spatial import cKDTree
from dynamics import fit_tracks,geometry,model,sites
import motion

def find(images,masks,widths):
    w=max(widths)*1.05
    mass=np.stack([gaussian_filter(g.astype(float),np.sqrt(2*w*w-b*b)) for g,b in zip(masks,widths)])
    smooth=np.stack([gaussian_filter(im,np.sqrt(2*w*w-b*b)) for im,b in zip(images,widths)])/mass.clip(.01)
    valid=mass.min(axis=0)>.98
    peaks=[]
    for field in smooth-smooth.mean(axis=0):
        med=np.median(field[valid])
        z=(field-med)/(1.4826*np.median(abs(field[valid]-med)))
        y,x=np.where(valid&(z>3)&(z==maximum_filter(np.where(valid,z,-np.inf),size=7)))
        peaks.append(np.stack([x,y,z[y,x]],axis=1))
    return valid,peaks

tracks=json.load(open('pairs/joined.json'))['H443133']['tracks']
loc=sites(Path('site.txt'))
out={}
for day,path in zip(('16','17','19','20','21'),map(Path,sys.argv[1:]),strict=True):
    train=[t for t in tracks if Time(t['observations'][0][0],format='mjd').isot[8:10]!=day]
    assert len(train)==4
    fit=fit_tracks(train,loc,(26,35,40,50,60,75,95,150,195))
    visits={k:r for k,r in motion.rows.items() if r['midpoint'][8:10]==day}
    times=Time([r['midpoint'] for r in visits.values()])
    t,obs,*_=geometry([dict(station='T09',t=v,radec=[0,0]) for v in times.mjd],loc)
    x,y,z=model(np.array(fit['state']),t-fit['reference_tdb_mjd'],obs).T
    forecast=dict(zip(visits,np.rad2deg(np.stack([np.arctan2(y,x),np.arcsin(z)],axis=1)).tolist()))
    headers={}
    wide=day in ('17','21')
    data=motion.read(path,wide,forecast,headers)
    groups={day:sorted(data)}
    if day=='21':groups['additional']=['19706','19720']
    radius=216 if wide else 72
    offsets=np.array([(0,0)]+[(x,y) for x in range(-radius,radius+1,8) for y in range(-radius,radius+1,8) if np.hypot(x,y)>=24])
    motion.offset=offsets
    for tag,keys in groups.items():
        ims,good,xy,b=map(np.array,zip(*(data[k] for k in keys)))
        valid,peaks=find(ims,good,b)
        distances=[];results={}
        for k,point,ps in zip(keys,xy,peaks):
            dist,idx=cKDTree(ps[:,:2]).query(point+offsets)
            distances.append(dist*.168)
            results[k]=dict(prediction=forecast[k],peaks=ps.tolist(),distance_arcsec=float(dist[0]*.168),
                nearest_radec=headers[k].all_pix2world([ps[idx[0],:2]],0)[0].tolist() if len(ps) else None)
        keep=np.all([map_coordinates(valid.astype(float),(point+offsets).T[::-1],order=1)>.99 for point in xy],axis=0)
        counts=(np.array(distances)<=.6).sum(axis=0)
        stat=motion.test(data,keys,1.05)
        controls=counts[1:][keep[1:]]
        print(tag,keys,'valid',keep[0],counts[0],sum(controls>=counts[0]),len(controls),stat.get('score'),stat.get('offset_ties_or_better'),stat.get('offsets'),stat.get('order_ties_or_better'))
        out[tag]=dict(orbit=fit,frames=results,center_valid=bool(keep[0]),hits=int(counts[0]),
                      offsets=len(controls),ties_or_better=int(sum(controls>=counts[0])),motion=stat)
Path('holdout.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
