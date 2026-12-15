"""Planetary propagation for the five-night fit and other dates."""
import json
from pathlib import Path
import sys

import numpy as np
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from astropy.utils import iers
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from dynamics import ARCSEC, MU, geometry, model, points, sites
from dynamics import LIGHT_SPEED
from dynamics import read_row

iers.conf.auto_download = False
base = Path(__file__).resolve().parent
locations = sites(base / 'site.txt')
# JPL DE440 GM ratios, https://ssd.jpl.nasa.gov/astro_par.html
gm = dict(mercury=22031.868551, venus=324858.592, earth=398600.435507,
          moon=4902.800118, mars=42828.375816, jupiter=126712764.10,
          saturn=37940584.8418, uranus=5794556.4, neptune=6836527.10058)
masses = MU * np.array(list(gm.values())) / 132712440041.279419


def inverse_square(r):
    return r / np.linalg.norm(r, axis=-1, keepdims=True)**3


def integrator(epoch, dt, observer, step):
    start_day = min(-1, int(np.floor(min(dt))) - 1)
    grid = np.arange(start_day - 1, max(0., max(dt)) + 2, step)
    times = Time(epoch + grid, format='mjd', scale='tdb')
    sun = get_body_barycentric('sun', times)
    planets = CubicSpline(grid, np.stack([
        (get_body_barycentric(p, times) - sun).xyz.to_value('au').T for p in gm
    ], axis=1))

    def derivative(t, state):
        r = state[:3]
        p = planets(t)
        # Heliocentric coordinates require subtracting the Sun's acceleration.
        force = masses @ (inverse_square(p - r) - inverse_square(p))
        return np.concatenate((state[3:], force - MU * inverse_square(r)))

    def predict(state):
        def solve(x, y, initial):
            s = solve_ivp(derivative, (x, y), initial, method='DOP853',
                          rtol=1e-12, atol=1e-14, dense_output=True)
            assert s.success
            return s

        start = solve(0, start_day, state).y[:, -1]
        path = solve(start_day, dt.max()+1, start).sol
        emission = dt
        for _ in range(4):
            ray = path(emission)[:3].T - observer
            length = np.linalg.norm(ray, axis=1, keepdims=True)
            emission = dt - length[:, 0]/LIGHT_SPEED
        return ray / length
    return predict


def compare(fit, train, test, refit=False):
    t, obs, _, direction, _ = geometry(train + test, locations)
    state = np.array(fit['state'])
    epoch = fit.get('reference_tdb_mjd', fit.get('epoch_tdb_mjd'))
    dt = t - epoch
    n = len(train)
    solar = model(state, dt, obs)
    predict = integrator(epoch, dt, obs, 1)
    fixed = predict(state)
    best = state
    profile = []
    free = None
    if refit:
        # Keep the initial x velocity fixed. The x axis nearly follows the sight line.
        def solve_at(vx):
            seed = state.copy()
            seed[3] = vx
            def unpack(x):
                return seed + np.r_[x[:3]*.01, 0., x[3:]*1e-5]
            def residual(x):
                return ((predict(unpack(x)) - direction)[:n]*ARCSEC).ravel()
            def jacobian(x):
                # Fixed increments keep the angular changes above round-off.
                h = 0.0001
                return np.column_stack([(residual(x+d)-residual(x-d))/(2*h)
                                        for d in h*np.eye(5)])
            result = least_squares(residual, np.zeros(5), jac=jacobian, method='lm', xtol=1e-9)
            assert result.success
            solution = unpack(result.x)
            ratio = np.linalg.norm(solution[3:])/np.sqrt(2*MU/np.linalg.norm(solution[:3]))
            profile.append(dict(vx=float(vx), escape_fraction=float(ratio),
                                rms=float(np.linalg.norm(result.fun)/np.sqrt(n)),
                                test_rms=float(ARCSEC*np.linalg.norm((predict(solution)-direction)[n:])/np.sqrt(len(test))),
                                radius_au=float(np.linalg.norm(solution[:3])),
                                state=solution.tolist()))
            return solution
        best = solve_at(state[3])
        for vx in [-.0015, -.001, 0, .001, .002, .0027, .0042]:
            solve_at(vx)
    if len(train) == 14:
        scale = np.array([.001]*3 + [1e-6]*3)
        def free_error(x):
            return ((predict(state + x*scale) - direction)[:n]*ARCSEC).ravel()
        solution = least_squares(free_error, np.zeros(6), diff_step=1e-4, method="lm")
        assert solution.success
        x = state + solution.x*scale
        free = dict(state=x.tolist(), rms=float(np.linalg.norm(solution.fun)/np.sqrt(n)),
                    escape_fraction=float(np.linalg.norm(x[3:])/np.sqrt(2*MU/np.linalg.norm(x[:3]))))
    assert np.dot(best[3:], best[3:]) < 2*MU/np.linalg.norm(best[:3])
    adjusted = predict(best)
    fine = integrator(epoch, dt, obs, .25)(best)

    def rms(v):
        return float(ARCSEC*np.sqrt(np.mean(np.sum(v*v, axis=1))))

    return dict(unrestricted=free, profile=profile, train_n=n, test_n=len(test), state=best.tolist(),
                radius_au=float(np.linalg.norm(best[:3])),
                solar_train=rms((solar-direction)[:n]), solar_test=rms((solar-direction)[n:]),
                fixed_shift=rms((fixed-solar)[n:]), planetary_train=rms((adjusted-direction)[:n]),
                planetary_test=rms((adjusted-direction)[n:]), shift=rms((adjusted-solar)[n:]),
                finer_grid_shift=rms(fine-adjusted))


def read(name):
    return json.loads(Path(name+'.json').read_text())


def parse(line):
    t, ra, dec = read_row(line, {})
    return dict(station=line[77:80], t=t, radec=[ra, dec])
