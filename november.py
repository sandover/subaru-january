"""Evaluate the November 2014 two-band prediction and local translations."""
from pathlib import Path
import csv,json,sys,warnings
import numpy as np
from images import load,score,digest

def standardize(x):
    m=np.nanmedian(x[...,1:],axis=-1,keepdims=True)
    scale=1.4826*np.nanmedian(abs(x[...,1:]-m),axis=-1,keepdims=True)
    return (x-m)/scale

# Use a common local sky grid. All archives cover the same central coordinate.
shift=np.array([(0,0)]+[(x,y) for x in range(-108,109,9) for y in range(-108,109,9) if np.hypot(x,y)>50])
records=[r for r in csv.DictReader(open('seasons.csv')) if r['model']=='planetary' and r['utcobs'].startswith('2014-11-18')]
def test(path,band):
    data=[]
    for state in range(3):
        rows={r['visit']:dict(nominal_ra=r['ra'],nominal_dec=r['dec'],midpoint=midpoint(r)) for r in records if int(r['state'])==state and r['band']==band}
        frames,refs=load(path,rows)
        assert len(refs)>=3
        keys=sorted(frames)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning)
            template=np.nanmedian(np.array(refs),axis=0)
        positions=np.array([frames[k][1] for k in keys])
        data.append(positions)
    positions=np.asarray(data)
    tracks=np.array([positions,np.broadcast_to(positions.mean(axis=1,keepdims=True),positions.shape),positions[:,::-1]])
    allscores=[]
    response=[]
    for i,key in enumerate(keys):
        points=tracks[:,:,i,None,:]+shift[None,None,:,:]
        z=score(frames[key][0]-template,points.reshape(-1,2),.7/.168/2.355).reshape(points.shape[:-1])
        allscores.append(standardize(z))
        # Linear response of the filter to a centered Gaussian at each prediction.
        im=frames[key][0]-template
        yy,xx=np.indices(im.shape)
        values=[]
        for j,(x,y) in enumerate(positions[:,i]):
            psf=np.exp(-((xx-x)**2+(yy-y)**2)/(2*(.7/.168/2.355)**2))
            q=z[0,j,1:]
            noise=1.4826*np.nanmedian(abs(q-np.nanmedian(q)))
            values.append((score(im+psf/psf.sum(),np.array([[x,y]]),.7/.168/2.355)[0]-z[0,j,0])/noise)
        response.append(values)
    a=np.array(allscores)
    def combine(a):
        n=np.isfinite(a).sum(axis=0)
        return standardize(np.where(n>=max(2,len(a)*.6),np.nansum(a,axis=0)/np.sqrt(n.clip(1)),np.nan))
    z=combine(a)
    n=np.isfinite(a[:,0]).sum(axis=0)
    sums=np.nansum(a[:,0],axis=0)/np.sqrt(n.clip(1))
    sums[n<max(2,len(a)*.6)]=np.nan
    med=np.nanmedian(sums[:,1:],axis=1)
    scatter=1.4826*np.nanmedian(abs(sums[:,1:]-med[:,None]),axis=1)
    gain=np.nansum(response,axis=0)/np.sqrt(n[:,0].clip(1))/scatter
    gain[~np.isfinite(z[0,:,0])]=np.nan
    return z,dict(approx_mag5=(27.5-2.5*np.log10(5/gain)).tolist(),sha256=digest(path),visits=keys,refs=len(refs),valid_per_state=np.isfinite(a[:,0,:,0]).sum(axis=0).tolist(),
       scores=z[:,:,0].tolist(),odd=combine(a[::2])[0,:,0].tolist(),even=combine(a[1::2])[0,:,0].tolist(),per_frame=a[:,0,:,0].tolist())

def midpoint(r):
    from datetime import datetime,timedelta
    return (datetime.fromisoformat(r['utcobs'])+timedelta(seconds=float(r['exptime'])/2)).isoformat()

def clean(x):
    if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
    if isinstance(x,list):return [clean(t) for t in x]
    if isinstance(x,float) and not np.isfinite(x):return None
    return x

a,g=test(Path(sys.argv[1]),'HSC-G')
b,y=test(Path(sys.argv[2]),'HSC-Y')
z=(a+b)/np.sqrt(2)
valid=np.all(np.isfinite(z[0,:,1:]),axis=0)
controls=z[0,:,1:][:,valid].max(axis=0)
best=np.nanmax(z[0,:,0])
out=clean(dict(g=g,y=y,combined=z[:,:,0].tolist(),translations=shift[1:][valid].tolist(),max_scores=controls.tolist(),at_least_as_high=int((controls>=best).sum()),count=len(controls)))
Path('november.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
print(g['scores'],y['scores'],out['combined'],out['at_least_as_high'],len(controls))
