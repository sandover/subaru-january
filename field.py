"""Measure preselected paths in the available HSC patches, including detector edges."""
import json,csv,tarfile,sys,warnings
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
from images import score,digest

table=list(csv.DictReader(open('wider.csv')))
states=[s for s in range(277) if max(max(abs(float(r['ra'])-149.918886),abs(float(r['dec'])-1.607714))*3600 for r in table if int(r['state'])==s and r['band']!='NB0921')<=15]
def clean(x):
    if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
    if isinstance(x,list):return [clean(v) for v in x]
    if isinstance(x,float) and not np.isfinite(x):return None
    return x
def scale(x):
    b=np.nanmedian(x[...,1:],axis=-1,keepdims=True)
    noise=1.4826*np.nanmedian(abs(x[...,1:]-b),axis=-1,keepdims=True)
    return (x-b)/noise
def measure(file,band,ids,visits,shifts,width):
    frames={};refs=[];meta={}
    with tarfile.open(file) as tar:
        for m in tar:
            if not m.name.endswith('.fits'):continue
            k=m.name[-10:-5]
            with fits.open(tar.extractfile(m),memmap=False) as h:
                if not h[1].shape:continue
                bad=sum(1<<b for a,b in h[2].header.items() if a.startswith('MP_') and a not in ('MP_DETECTED','MP_DETECTED_NEGATIVE'))
                valid=((h[2].data.astype(int)&bad)==0)&np.isfinite(h[3].data)&(h[3].data>0)&np.isfinite(h[1].data)
                im=np.where(valid,h[1].data.astype(float)*1e11/h[0].header['FLUXMAG0'],np.nan)
                meta[k]=round(float(valid.mean()),6)
                if k not in visits:
                    if valid.mean()>.05 and h[0].header['EXPTIME']>=100:refs.append(im)
                    continue
                sky={int(r['state']):r for r in table if r['visit']==k and r['band']==band}
                assert abs((Time(h[0].header['DATE-AVG'],scale='tai').utc-Time(sky[ids[0]]['utc'])).sec)<3
                xy=WCS(h[1].header).all_world2pix([[float(sky[i]['ra']),float(sky[i]['dec'])] for i in ids],0)
                frames[k]=im,xy
    keys=sorted(frames)
    assert set(keys)==set(visits)
    pos=np.stack([frames[k][1] for k in keys])
    tracks=np.stack([pos,np.broadcast_to(pos.mean(axis=0),pos.shape),pos[::-1]])
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        template=np.nanmedian(refs,axis=0) if refs else 0.
        raw=[];diff=[]
        for i,k in enumerate(keys):
            coords=tracks[:,i,:,None,:]+shifts
            def sample(im):return score(im,coords.reshape(-1,2),width/.168/2.355).reshape(coords.shape[:-1])
            raw.append(scale(sample(frames[k][0])))
            diff.append(scale(sample(frames[k][0]-template)))
        a=np.array(diff)
        n=np.isfinite(a).sum(axis=0)
        z=scale(np.where(n>=(6 if len(keys)>1 else 1),np.nansum(a,axis=0)/np.sqrt(n.clip(1)),np.nan))
    return z,dict(sha256=digest(file),visits=keys,reference_count=len(refs),valid_fractions=meta,usable=n[0,:,0].tolist(),raw=np.array(raw)[:,0,:,0].tolist(),scores=z[:,:,0].tolist())
def compare(paths,bands,ids,groups,limit,width):
    shifts=np.array([(0,0)]+[(x,y) for x in range(-limit,limit+1,8) for y in range(-limit,limit+1,8) if np.hypot(x,y)>30])
    (a,g),(b,y)=[measure(p,band,ids,visits,shifts,width) for p,band,visits in zip(paths,bands,groups)]
    z=(a+b)/np.sqrt(2)
    valid=np.isfinite(z[0,:,0])
    result=dict(states=ids,first=g,second=y,combined=z[:,:,0].tolist(),tested=[s for s,v in zip(ids,valid) if v])
    if valid.any():
        trials=z[0,valid,1:]
        controls=trials[:,np.isfinite(trials).all(axis=0)].max(axis=0)
        result.update(count=len(controls),as_high=int((controls>=z[0,valid,0].max()).sum()),scores=controls.tolist())
    return result
files=list(map(Path,sys.argv[1:]))
assert len(files)==4
groups=[sorted(set(r['visit'] for r in table if r['band']==b)) for b in ('HSC-G','HSC-Y')]
out=dict(november=compare(files[:2],['HSC-G','HSC-Y'],states,groups,72,.7),
         april=compare(files[2:],['NB0921']*2,list(range(78,83)),[['67798'],['68312']],80,.8))
Path('field.json').write_text(json.dumps(clean(out),indent=2,allow_nan=False)+'\n')
