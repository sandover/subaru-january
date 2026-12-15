"""Match the seeing, project out the common sky, and permute time labels."""
import csv,json,itertools,sys,tarfile
from pathlib import Path
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
from scipy.ndimage import gaussian_filter,map_coordinates
from images import digest

rows={r['# visit']:r for r in csv.DictReader(open('coverage.csv'))}
masks=json.loads(Path('masks.json').read_text())
offset=np.array([(0,0)]+[(x,y) for x in range(-72,73,8) for y in range(-72,73,8) if np.hypot(x,y)>=24])
def read(p,wide=False,forecast=None,headers=None):
    data={}
    with tarfile.open(p) as archive:
        for m in archive:
            k=Path(m.name).stem.split('-')[-1]
            if k not in rows or not m.name.endswith('.fits'):continue
            with fits.open(archive.extractfile(m),memmap=False) as h:
                if not h[1].shape:continue
                r=rows[k]
                xy=WCS(h[1].header).world_to_pixel_values(float(r['nominal_ra']),float(r['nominal_dec']))
                if wide:
                    if np.linalg.norm(np.array(xy)-np.array(h[1].shape[::-1])/2)>50:continue
                elif np.linalg.norm(np.array(xy)-masks[k]['pixel'])>.05:continue
                if forecast is not None:
                    wcs=WCS(h[1].header)
                    xy=wcs.world_to_pixel_values(*forecast[k])
                    headers[k]=wcs
                allowed={'MP_DETECTED','MP_DETECTED_NEGATIVE'}
                if r['utcobs'][:10]=='2015-01-17':allowed.add('MP_NOT_DEBLENDED')
                bad=sum(1<<b for a,b in h[2].header.items() if a.startswith('MP_') and a not in allowed)
                ok=((h[2].data.astype(int)&bad)==0)&(h[3].data>0)&np.isfinite(h[3].data)&np.isfinite(h[1].data)
                x,y=np.rint(xy).astype(int)
                if not ok[y,x]:continue
                im=h[1].data.astype(float)*1e11/h[0].header['FLUXMAG0']
                data[k]=(np.where(ok,im-np.median(im[ok]),0.),ok,xy,float(r['seeing'])/.168/2.355)
    return data

def test(d,keys,factor):
    ims,good,xy,width=map(np.array,zip(*(d[k] for k in keys)))
    w=max(width)*factor
    # Project out a constant-in-time image after smoothing to a common PSF.
    # Convolve once more with the matched Gaussian when sampling the residuals.
    pos=offset[:,None,:]+xy
    def sample(im,s):
        return map_coordinates(gaussian_filter(im,s),pos.transpose(2,0,1)[::-1],order=1,mode='constant',cval=0)
    sigma=np.sqrt(2*w*w-width**2)
    fractions=np.stack([sample(g.astype(float),s) for g,s in zip(good,sigma)],axis=1)
    valid=(fractions.min(axis=(1,2))>.98)
    if not valid[0]:return dict(keys=keys,masked=True)
    A=np.stack([sample(im,s) for im,s in zip(ims,sigma)],axis=1)/fractions.clip(.01)
    A-=A.mean(axis=1,keepdims=True)
    def permute(a):
        return np.stack([a[:,np.arange(len(keys)),order].sum(axis=1) for order in itertools.permutations(range(len(keys)))],axis=1)
    S=permute(A[valid])
    field=S[1:,0]
    bias=np.median(field)
    scale=1.4826*np.median(abs(field-bias))
    z=(S-bias)/scale
    # Unit Gaussian injected before convolution and temporal subtraction.
    yy,xx=np.indices(ims[0].shape)
    signals=[]
    for (x,y),b,g,s in zip(xy,width,good,sigma):
        psf=np.exp(-((xx-x)**2+(yy-y)**2)/(2*b*b))
        signals.append(sample(psf*g/psf.sum(),s)[0])
    model=np.stack(signals)/fractions[0]
    model-=model.mean(axis=0,keepdims=True)
    gain=permute(model[None,:,:])[0]/scale
    recovery={}
    for mag in (23,24,24.6,25,26):
        sim=z[1:]+gain*10**(.4*(27.5-mag))
        recovery[mag]=int(((sim[:,0]>z[1:,0].max())&(sim[:,0]>sim[:,1:].max(axis=1))).sum())
    return dict(keys=keys,score=z[0,0],reverse=z[0,-1],other_orders=len(z[0])-1,
                order_ties_or_better=int((z[0,1:]>=z[0,0]).sum()),offsets=len(field),
                offset_ties_or_better=int((z[1:,0]>=z[0,0]).sum()),recovered=recovery,
                fwhm_arcsec=w*.168*2.355,orders=z[0].tolist(),translated=z[1:,0].tolist(),
                translations=offset[valid][1:].tolist())
if __name__=='__main__':
    out={}
    for i,(name,p) in enumerate(zip(('16','17','19','20','21'),map(Path,sys.argv[1:6]),strict=True)):
        assert digest(p)==json.loads(Path('images.json').read_text())[i]['sha256']
        data=read(p)
        keys=sorted(data)
        groups={name:keys}
        if name=='17':groups.update(early=keys[:3],late=keys[3:])
        if name=='21':groups.update(additional=['19706','19720'])
        for tag,subset in groups.items():
            out[tag]=[test(data,subset,f) for f in (1.05,1.3)]
            print(tag,[{k:v for k,v in r.items() if k not in ('translations','translated','orders','recovered')} for r in out[tag]])
    Path('motion.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')

    offset=np.array([(0,0)]+[(x,y) for x in range(-216,217,8) for y in range(-216,217,8) if max(abs(x),abs(y))>100])
    outer={}
    for name,p in zip(('17','21'),map(Path,sys.argv[6:]),strict=True):
        data=read(p,True)
        keys=sorted(data)
        assert keys==out[name][0]['keys']
        groups={name:keys}
        if name=='21':groups.update(additional=['19706','19720'])
        if name=='17':groups.update(early=keys[:3],late=keys[3:])
        for tag,subset in groups.items():
            outer[tag]=dict(sha256=digest(p),tests=[test(data,subset,f) for f in (1.05,1.3)])
    Path('outer.json').write_text(json.dumps(outer,indent=2,allow_nan=False)+'\n')
