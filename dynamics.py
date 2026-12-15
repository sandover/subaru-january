"""Fit a short heliocentric arc and predict observations omitted from the fit."""
from datetime import date
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation, get_body_barycentric_posvel
from astropy.time import Time
from astropy.utils import iers
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

iers.conf.auto_download = False
MU = 0.0002959122082855911  # solar GM in AU^3/day^2
LIGHT_SPEED = 173.14463267  # AU/day
ARCSEC = 206264.806247
SYSTEM_EPOCH = date(1858, 11, 17).toordinal()
BASE = Path(__file__).resolve().parent


def read_row(line, dates):
    date_key = line[15:25]
    t = dates.get(date_key)
    if t is None:
        year, month, day = map(int, date_key.split())
        t = date(year, month, day).toordinal() - SYSTEM_EPOCH
        dates[date_key] = t
    fraction = float("0" + line[25:32].strip())
    h, m, s = map(float, line[32:44].split())
    d, dm, ds = map(float, line[45:56].split())
    ra = 15 * (h + m / 60 + s / 3600)
    dec = (d + dm / 60 + ds / 3600) * (-1 if line[44] == "-" else 1)
    return t + fraction, ra, dec


def sites(file):
    coords = {}
    for line in file.read_text().splitlines():
        try:
            lon, cos_phi, sin_phi = map(float, (line[4:13], line[13:21], line[21:30]))
        except ValueError:
            continue
        lon = np.deg2rad(lon)
        coords[line[:3]] = EarthLocation.from_geocentric(
            *(6378.137 * np.array([cos_phi*np.cos(lon), cos_phi*np.sin(lon), sin_phi])),
            unit=u.km,
        )
    return coords


def model(state, dt, observer):
    def derivative(_, x):
        p = x[:3]
        return np.r_[x[3:], -MU*p/np.linalg.norm(p)**3]

    backward = solve_ivp(derivative, (0, min(-.03, dt.min()-.5)), state, dense_output=True,
                         rtol=2e-10, atol=2e-12)
    forward = solve_ivp(derivative, (0, max(.03, dt.max())), state, dense_output=True,
                        rtol=2e-10, atol=2e-12)
    if not backward.success or not forward.success:
        raise ValueError("orbit integration failed")
    emitted = dt
    for _ in range(3):
        positions = np.empty_like(observer)
        mask = emitted < 0
        if np.any(mask):
            positions[mask] = backward.sol(emitted[mask])[:3].T
        if np.any(~mask):
            positions[~mask] = forward.sol(emitted[~mask])[:3].T
        vec = positions - observer
        distance = np.linalg.norm(vec, axis=1)
        emitted = dt - distance/LIGHT_SPEED
    return vec / distance[:, None]


def elements(state):
    r, v = state[:3], state[3:]
    energy = np.dot(v, v)/2 - MU/np.linalg.norm(r)
    e = np.linalg.norm(np.cross(v, np.cross(r, v))/MU-r/np.linalg.norm(r))
    return float(e), float(-2*energy/MU)


def geometry(tracks, locations):
    times = Time([tr["t"] for tr in tracks], format="mjd", scale="utc")
    earth, earth_v = get_body_barycentric_posvel("earth", times)
    sun, sun_v = get_body_barycentric_posvel("sun", times)
    observer = (earth - sun).xyz.to_value(u.au).T.copy()
    observer_v = (earth_v - sun_v).xyz.to_value(u.au / u.day).T.copy()
    stations = np.array([t["station"] for t in tracks])
    for station in np.unique(stations):
        select = stations == station
        offset, velocity = locations[station].get_gcrs_posvel(times[select])
        observer[select] += offset.xyz.to_value(u.au).T
        observer_v[select] += velocity.xyz.to_value(u.au / u.day).T
    ra, dec = np.deg2rad(np.asarray([t["radec"] for t in tracks]).T)
    direction = np.c_[np.cos(ra) * np.cos(dec), np.sin(ra) * np.cos(dec), np.sin(dec)]
    east = np.c_[-np.sin(ra), np.cos(ra), np.zeros(len(ra))]
    north = np.c_[-np.cos(ra) * np.sin(dec), -np.sin(ra) * np.sin(dec), np.cos(dec)]
    pole = np.stack([east, north], axis=1)
    return times.tdb.mjd, observer, observer_v, direction, pole


def distance(observer, direction, radius):
    line = np.sum(observer * direction, axis=-1)
    return np.sqrt(radius**2 - np.sum(observer**2, axis=-1) + line**2) - line


def points(tracks):
    return sorted([{"station": row["station"], "t": o[0], "radec": o[1:]}
                   for row in tracks for o in row["observations"]], key=lambda o: o["t"])


def approximate(state, dt, observer):
    r, v = state[:3], state[3:]
    a = -MU * r / np.linalg.norm(r)**3
    derivative = -MU * (v - 3 * r * np.dot(r, v) / np.dot(r, r)) / np.linalg.norm(r)**3
    tau = dt.copy()
    for _ in range(3):
        t = tau[:, None]
        vec = r + v * t + .5 * a * t**2 + derivative * t**3 / 6 - observer
        delta = np.linalg.norm(vec, axis=1)
        tau = dt - delta / LIGHT_SPEED
    return vec / delta[:, None]


def fit_tracks(training, locations, radii, minimum_au=24):
    time, observer, _, directions, basis = geometry(points(training), locations)
    dt = time - time[0]
    ref, tangent, site = directions[0], basis[0], observer[0]

    def state(x):
        ray = ref + x[:2] @ tangent / ARCSEC
        ray /= np.linalg.norm(ray)
        p = site + distance(site, ray, x[2]) * ray
        v = x[3:] * np.sqrt(2 * MU / x[2]) / np.sqrt(1 + np.dot(x[3:], x[3:]))
        return np.r_[p, v]

    def residual(x):
        return ((approximate(state(x), dt, observer) - directions) * ARCSEC).ravel()

    best = None
    for radius in radii:
        r0 = site + distance(site, ref, radius) * ref
        r1 = observer[-1] + distance(observer[-1], directions[-1], radius) * directions[-1]
        scaled = (r1 - r0) / dt[-1] / np.sqrt(2 * MU / radius)
        norm = np.linalg.norm(scaled)
        if norm > .97:
            scaled *= .97 / norm
        initial = np.r_[0., 0., radius, scaled / np.sqrt(1 - np.dot(scaled, scaled))]
        trial = least_squares(residual, initial, bounds=([-180, -180, minimum_au, -8, -8, -8], [180, 180, 200, 8, 8, 8]),
                              x_scale=[5, 5, 15, 1, 1, 1], max_nfev=55)
        score = float(np.linalg.norm(trial.fun) / np.sqrt(len(time)))
        if best is None or score < best[0]:
            best = score, state(trial.x)

    solution = best[1]
    exact = np.linalg.norm(model(solution, dt, observer) - directions, axis=1) * ARCSEC
    ecc, inverse_a = elements(solution)
    return {"reference_tdb_mjd": float(time[0]), "state": solution.tolist(), "rms_arcsec": rms(exact),
            "max_error_arcsec": float(exact.max()), "approximation_rms_arcsec": best[0],
            "heliocentric_au": float(np.linalg.norm(solution[:3])), "eccentricity": ecc,
            "semimajor_au": 1 / inverse_a, "perihelion_au": (1 - ecc) / inverse_a}


def rms(values):
    return float(np.sqrt(np.mean(np.asarray(values) ** 2)))


def predict(fit, rows, locations):
    t, observer, _, direction, _ = geometry(rows, locations)
    predicted = model(np.asarray(fit["state"]), t - fit["reference_tdb_mjd"], observer)
    return np.linalg.norm(predicted - direction, axis=1) * ARCSEC




def ensemble(rows, sites_by_code, nominal):
    """Profile fixed heliocentric radius and signed radial velocity near the arc."""
    times, observer, _, rays, axes = geometry(rows, sites_by_code)
    dt = times - times[0]
    nominal_radius = nominal["heliocentric_au"]
    result = [np.array(nominal["state"])]
    first_ray, tangent = rays[0], axes[0]
    tolerance = min(.7, max(.32, 1.7 * nominal["rms_arcsec"]))
    radii = sorted(set(np.r_[np.arange(30, 101, 2), np.arange(105, 181, 5),
                             np.arange(max(28, nominal_radius - 3), nominal_radius + 3.01, .25)]))
    for radius in radii:
        r0 = observer[0] + distance(observer[0], first_ray, radius) * first_ray
        r1 = observer[-1] + distance(observer[-1], rays[-1], radius) * rays[-1]
        radial = r0 / radius
        east = tangent[0] - radial * np.dot(radial, tangent[0])
        east /= np.linalg.norm(east)
        velocity_basis = np.array([east, np.cross(radial, east)])
        escape = np.sqrt(2 * MU / radius)
        initial_velocity = velocity_basis @ (r1 - r0) / dt[-1]
        for fraction in [-.85, -.45, 0, .45, .85]:
            v_radial = fraction * escape
            v_limit = escape * np.sqrt(1 - fraction**2)
            start = initial_velocity / v_limit
            if np.linalg.norm(start) > .95:
                start *= .95 / np.linalg.norm(start)
            start /= np.sqrt(1 - np.dot(start, start))

            def state(params):
                ray = first_ray + params[:2] @ tangent / ARCSEC
                ray /= np.linalg.norm(ray)
                position = observer[0] + distance(observer[0], ray, radius) * ray
                v_sky = params[2:] / np.sqrt(1 + np.dot(params[2:], params[2:]))
                velocity = v_radial * radial + v_limit * (v_sky @ velocity_basis)
                return np.r_[position, velocity]

            def residual(params):
                return ((approximate(state(params), dt, observer) - rays) * ARCSEC).ravel()

            fit = least_squares(residual, np.r_[0., 0., start], x_scale=[2, 2, .5, .5], max_nfev=14)
            if np.linalg.norm(fit.fun) / np.sqrt(len(dt)) <= tolerance:
                result.append(state(fit.x))
    return np.array(result), tolerance


def fit(rows, minimum=3):
    obs = np.array(sorted(set(r[:3] for r in rows)))
    if len(obs) < minimum or np.ptp(obs[:, 0]) < 15 / 1440:
        return None
    unique_time = np.unique(obs[:, 0])
    if len(unique_time) < minimum:
        return None
    time = float(np.mean(obs[:, 0]))
    origin = obs[0, 1:]
    scale = 3600 * np.array([np.cos(np.deg2rad(origin[1])), 1])
    relative = obs[:, 1:] - origin
    relative[:, 0] = (relative[:, 0] + 180) % 360 - 180
    design = np.c_[np.ones(len(obs)), (obs[:, 0] - time) * 24]
    offsets = relative * scale
    coeff = np.linalg.lstsq(design, offsets, rcond=None)[0]
    rms = float(np.sqrt(np.mean(np.sum((offsets - design @ coeff) ** 2, axis=1))))
    speed = np.linalg.norm(coeff[1])
    if rms > .8 or not .12 <= speed <= 12:
        return None
    center = origin + coeff[0] / scale
    uncertainty = max(.25, rms / np.sqrt(np.sum(design[:, 1] ** 2)))
    return {"t": time, "radec": center.tolist(), "rate": coeff[1].tolist(), "rms": rms,
            "rate_error": uncertainty, "observations": obs.tolist(), "obs80": [r[3] for r in rows]}
