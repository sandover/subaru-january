"""Inspect defects at the nominal center on each overlapping detector."""
from pathlib import Path
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
import tarfile, json, sys, csv
rows={r['# visit']:r for r in csv.DictReader(open('coverage.csv'))}
results={}
for filename in sys.argv[1:]:
    with tarfile.open(filename) as t:
        for m in t:
            key=Path(m.name).stem.split('-')[-1]
            if key not in rows:continue
            r=rows[key]
            with fits.open(t.extractfile(m)) as h:
                w=WCS(h[1].header)
                xy=np.array(w.world_to_pixel_values(float(r['nominal_ra']),float(r['nominal_dec'])))
                if np.any(abs(xy-np.array(h[1].shape[::-1])/2)>50):continue
                x,y=np.rint(xy).astype(int)
                flags=[k[3:] for k,b in h[2].header.items() if k.startswith('MP_') and int(h[2].data[y,x]) & (1<<b)]
                results[key]=dict(pixel=xy.tolist(),flags=flags,finite=bool(np.isfinite(h[1].data[y,x])))
                print(key,flags)
Path("masks.json").write_text(json.dumps(results,indent=2)+'\n')
