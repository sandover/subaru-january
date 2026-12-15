"""Freeze planetary forecasts for H443133 across new DECam seasons."""
import json
from pathlib import Path
import sys

from astropy.time import Time
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'perturbations'))
from check import geometry, integrator, sites

fitted = json.loads((HERE.parent / 'pairs/five/checks.json').read_text())
epochs = fitted['endpoints_only']['reference_tdb_mjd']
family = [x for x in fitted['planetary_fits'] if x['escape_fraction'] < 1 and x['rms'] < .25]
print('Planetary fits', len(family), flush=True)
intervals = [(year, Time(f'{year}-01-01').mjd, Time(f'{year}-05-01').mjd) for year in range(2016, 2027)]
dates = Time(np.concatenate([np.arange(a, b+1) for _, a, b in intervals]), format='mjd')
t, observer, *_ = geometry([dict(station='807', t=m, radec=[150, 1]) for m in dates.mjd], sites(HERE/'site.txt'))
predict = integrator(epochs, t-epochs, observer, 1.)
tracks = []
for fit in family:
    x, y, z = predict(np.array(fit['state'])).T
    tracks.append(np.column_stack((np.rad2deg(np.arctan2(y, x)) % 360, np.rad2deg(np.arcsin(z)))))
sky = np.stack(tracks, axis=1)
date_strings = [x[:10] for x in dates.isot]
for year, _, _ in intervals:
    group = sky[[d.startswith(str(year)) for d in date_strings]]
    print(year, group[39, 0].round(3), group.min(axis=(0,1)).round(3), group.max(axis=(0,1)).round(3), flush=True)
(HERE/'h443-frozen.json').write_text(json.dumps(dict(
    dates=date_strings, daily_radec=sky.round(7).tolist(), family=family, epoch_tdb_mjd=epochs),
     separators=(',',':'))+'\n')
