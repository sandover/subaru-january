"""Photometry along the fixed path, stationary and translated controls."""
import csv, hashlib, json, sys, tarfile, warnings
from pathlib import Path
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from dynamics import read_row

def digest(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

sensitivity = '--sensitivity' in sys.argv
if sensitivity: sys.argv.remove('--sensitivity')

def load(path, rows):
    frames, refs = {}, []
    with tarfile.open(path) as archive:
        for member in archive:
            if not member.name.endswith('.fits'):continue
            key=Path(member.name).stem.split('-')[-1]
            with fits.open(archive.extractfile(member),memmap=False) as h:
                if not h[1].shape:continue
                hdr=h[0].header
                bad=sum(1<<b for k,b in h[2].header.items() if k.startswith('MP_') and k not in ('MP_DETECTED','MP_DETECTED_NEGATIVE'))
                if sensitivity:
                    bad=sum(1<<b for k,b in h[2].header.items() if k in ('MP_BAD','MP_SAT','MP_NO_DATA','MP_CR','MP_INTRP','MP_EDGE'))
                good=((h[2].data.astype(int)&bad)==0)&(h[3].data>0)&np.isfinite(h[3].data)
                im=np.where(good,h[1].data,np.nan)*1e11/hdr['FLUXMAG0']
                if key in rows:
                    r=rows[key]
                    w=WCS(h[1].header)
                    xy=np.array(w.world_to_pixel_values(float(r['nominal_ra']),float(r['nominal_dec'])))
                    if np.any(abs(xy-np.array(im.shape[::-1])/2)>50):continue
                if key not in rows:
                    if hdr['EXPTIME']>=100 and good.mean()>.05:refs.append(im)
                    continue
                r=rows[key]
                ut=Time(hdr['DATE-AVG'],scale=hdr['TIMESYS'].lower()).utc
                assert abs((ut-Time(r['midpoint'])).sec)<3
                w=WCS(h[1].header)
                xy=np.array(w.world_to_pixel_values(float(r['nominal_ra']),float(r['nominal_dec'])))
                frames[key]=(im,xy,ut.mjd)
    return frames,refs

def score(im,xy,width):
    valid=np.isfinite(im)
    a=np.where(valid,im,0.)
    # Zero-integral difference of Gaussians reduces sky offsets.
    def filt(z):return gaussian_filter(z,width)-gaussian_filter(z,4*width)
    z=filt(a)
    w=gaussian_filter(valid.astype(float),width)
    def sample(field):return map_coordinates(field,xy.T[::-1],order=1,mode='constant',cval=np.nan)
    values=np.where(sample(w)>.95,sample(z),np.nan)
    return values

def analyze(path):
    frames,refs=load(path,rows)
    print(path.name,len(frames),len(refs))
    assert len(refs)>=3
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        ref=np.nanmedian(np.array(refs),axis=0)
    mid=np.mean([x[1] for x in frames.values()],axis=0)
    results=[]
    for key,(im,xy,mjd) in sorted(frames.items()):
        width=float(rows[key]['seeing'])/.168/2.355
        diff=im-ref
        pos=np.vstack([xy,mid,xy+offset])
        vals=score(diff,pos,width)
        keep=np.isfinite(vals)
        if not keep[0] or keep[2:].sum()<(40 if sensitivity else 100):
            results.append(dict(visit=key,usable=False,center_valid=bool(keep[0]),control_count=int(keep[2:].sum())))
            continue
        center=np.nanmedian(vals[2:])
        noise=1.4826*np.nanmedian(abs(vals[2:]-center))
        # Inject a unit-flux Gaussian at the predicted subpixel phase.
        y,x=np.indices(diff.shape)
        psf=np.exp(-((x-xy[0])**2+(y-xy[1])**2)/(2*width**2))
        response=score(diff+psf/psf.sum(),pos[:1],width)[0]-vals[0]
        prior=bool(min(abs(times-mjd))*86400<3)
        z=(vals-center)/noise
        results.append(dict(visit=key,usable=True,reported=prior,mjd=mjd,
            score=float(z[0]),mag5=float(27.5-2.5*np.log10(5*noise/response)),
            response=float(response/noise),trial=z, xy=xy,diff=diff,width=width,noise=noise,center=center))
        crop=map_coordinates(diff,[dy+xy[1],dx+xy[0]],order=1)
        cutouts.append((key,prior,crop))
    groups={}
    for name in ('all','additional','reported'):
        use=[r for r in results if r['usable'] and (name=='all' or r['reported']==(name=='reported'))]
        if not use:continue
        w=np.array([r['response'] for r in use])
        z=w@np.stack([r['trial'] for r in use])/np.linalg.norm(w)
        # Use the same subset of times for the fixed and moving paths.
        midpoint=np.mean([r['xy'] for r in use],axis=0)
        z[1]=w@np.array([(score(r['diff'],midpoint[None,:],r['width'])[0]-r['center'])/r['noise'] for r in use])/np.linalg.norm(w)
        ctrl=z[2:][np.isfinite(z[2:])]
        if len(ctrl)<2:continue
        bias=np.median(ctrl)
        scatter=1.4826*np.median(abs(ctrl-bias))
        z=(z-bias)/scatter
        ctrl=z[2:][np.isfinite(z[2:])]
        reverse=w@np.array([(score(r['diff'],t['xy'][None,:],r['width'])[0]-r['center'])/r['noise'] for r,t in zip(use,reversed(use))])/np.linalg.norm(w)
        reverse=(reverse-bias)/scatter
        groups[name]=dict(reversed_score=float(reverse) if np.isfinite(reverse) else None,visits=[r['visit'] for r in use],count=len(ctrl),
            span_minutes=(use[-1]['mjd']-use[0]['mjd'])*1440,
            score=float(z[0]),stationary=float(z[1]) if np.isfinite(z[1]) else None,
            at_least_as_high=int(sum(ctrl>=z[0])),positive=int(sum(r['score']>0 for r in use)),
            mag5=float(27.5-2.5*np.log10(5*scatter/np.linalg.norm(w))),
            gaussian_recovery={str(m):int(sum(ctrl+10**(.4*(27.5-m))*np.linalg.norm(w)/scatter>=5)) for m in (23,24,24.6,25,26)})
    for r in results:
        for k in ('trial','xy','diff','width','noise','center'):r.pop(k,None)
    print({k:(round(v['score'],2),v['at_least_as_high'],v['count'],round(v['mag5'],2)) for k,v in groups.items()})
    return dict(sha256=digest(path),reference_count=len(refs),frames=results,groups=groups)

if __name__=="__main__":
    rows={r['# visit']:r for r in csv.DictReader(open('coverage.csv'))}
    times=np.array([read_row(line,{})[0] for line in Path('january.mpc').read_text().splitlines()])
    dy,dx=np.mgrid[-21:22,-21:22]
    offset=np.array([(x,y) for x in range(-60,61,8) for y in range(-60,61,8) if np.hypot(x,y)>16])
    cutouts=[]
    result=[analyze(Path(p)) for p in sys.argv[1:]]
    Path('sensitivity.json' if sensitivity else 'images.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    fig,axs=plt.subplots((len(cutouts)+4)//5,5,figsize=(12,2.5*((len(cutouts)+4)//5)),squeeze=False)
    for ax in axs.flat:ax.axis('off')
    for ax,(key,prior,im) in zip(axs.flat,cutouts):
        m=1.4826*np.nanmedian(abs(im-np.nanmedian(im)))
        ax.imshow(im,origin='lower',vmin=-2*m,vmax=4*m,cmap='gray')
        ax.add_patch(plt.Circle((21,21),5,color='#ffc838',fill=False))
        ax.set_title(f"Jan {rows[key]['midpoint'][8:10]} · {key}"+(' *' if prior else ''),fontsize=11)
    fig.suptitle('Subaru 2015   /   Fixed predictions after sky subtraction   /   * reported time')
    fig.tight_layout()
    fig.savefig('sensitivity.png' if sensitivity else 'images.png',dpi=135)
