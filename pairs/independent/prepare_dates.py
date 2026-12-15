"""Freeze three tight H443133 paths for autumn and the preceding opposition."""
import csv
import json
from pathlib import Path
import sys

from astropy.coordinates import get_body_barycentric
from astropy.time import Time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "perturbations"))
from check import geometry, gm, inverse_square, LIGHT_SPEED, masses, MU, sites

input_data = json.loads((HERE.parent / "five/checks.json").read_text())
epoch = input_data["endpoints_only"]["reference_tdb_mjd"]
location = sites(HERE.parents[1] / "extend/site.txt")
intervals = [("2013-11-01", "2014-05-01"), ("2014-11-01", "2014-12-02")]
for year in range(2015, 2019):
    intervals.append((f"{year}-11-01", f"{year+1}-01-01"))
days = np.concatenate([np.arange(Time(x).mjd, Time(y).mjd) for x, y in intervals])
at = Time(days + 0.35, format="mjd")
t, obs, *_ = geometry([dict(station="568", t=m, radec=[150, 1]) for m in at.mjd], location)
dt = t - epoch
lo, hi = dt.min() - 2, dt.max() + 2
grid = np.arange(lo, hi + 1, 1)
time = Time(epoch + grid, format="mjd", scale="tdb")
sun = get_body_barycentric("sun", time)
planets = CubicSpline(grid, np.stack([
    (get_body_barycentric(p, time) - sun).xyz.to_value("au").T for p in gm
], axis=1))


def derivative(t, state):
    position = state[:3]
    p = planets(t)
    return np.r_[state[3:], masses @ (inverse_square(p - position) - inverse_square(p))
                 - MU * inverse_square(position)]


def predict(fit):
    back = solve_ivp(derivative, (0, lo), fit["state"], method="DOP853", rtol=1e-12, atol=1e-14)
    full = solve_ivp(derivative, (lo, hi), back.y[:, -1], method="DOP853", rtol=1e-12, atol=1e-14,
                     dense_output=True)
    assert back.success and full.success
    emitted = dt
    for _ in range(5):
        vectors = full.sol(emitted)[:3].T - obs
        distances = np.linalg.norm(vectors, axis=1)
        emitted = dt - distances / LIGHT_SPEED
    vectors /= distances[:, None]
    x, y, z = vectors.T
    return np.column_stack([np.rad2deg(np.arctan2(y, x)) % 360, np.rad2deg(np.arcsin(z))])


fits = [fit for fit in input_data["planetary_fits"] if fit["rms"] < .25 and fit["escape_fraction"] < 1]
with (HERE / "extra-calendar.csv").open("w") as f:
    writer = csv.writer(f)
    writer.writerow(["state_index", "utc", "ra_deg", "dec_deg"])
    for i, fit in enumerate(fits):
        writer.writerows((i, stamp, *position) for stamp, position in zip(at.isot, predict(fit)))
