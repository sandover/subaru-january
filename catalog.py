import argparse
from collections import Counter
from datetime import date
import hashlib
import json
from pathlib import Path
import sys

from astropy.time import Time
import numpy as np
from scipy.spatial.transform import Rotation


HERE = Path(__file__).resolve().parent

from dynamics import ARCSEC, MU, geometry, sites
from dynamics import LIGHT_SPEED, points
from dynamics import SYSTEM_EPOCH, read_row


# MPC orbital angles are ecliptic J2000 and geometry() uses equatorial ICRF.
TO_EQUATORIAL = Rotation.from_euler('x', 84381.448 / 3600, degrees=True)
CONTROLS = {'Sedna': '90377', 'Gonggong': 'M5088'}


def packed_epoch(value):
    year = 100 * (int(value[0], 36)) + int(value[1:3])
    return date(year, int(value[3], 36), int(value[4], 36)).toordinal() - SYSTEM_EPOCH


def inventory(paths):
    entries = {}
    sources = {}
    for path in paths:
        counts = Counter()
        lines = path.read_text().splitlines()
        for line in lines:
            if len(line) < 103:
                counts['short_lines'] += 1
                continue
            try:
                packed = line[:7].strip()
                a, e = float(line[92:103]), float(line[70:79])
                time = packed_epoch(line[20:25])
                angles = [float(line[48:57]), float(line[59:68]), float(line[37:46])]
                anomaly, motion = float(line[26:35]), float(line[80:91])
            except ValueError:
                counts['bad_rows'] += 1
                continue
            if not a > 0 or not 0 <= e < 1:
                counts['unbound'] += 1
                continue
            counts['valid'] += 1
            if packed in entries:
                counts['duplicate_designations'] += 1
                continue
            entries[packed] = dict(packed=packed, name=line[166:194].strip(), source=path.name,
                                   uncertainty=line[105:106].strip(), arc=line[127:136].strip(),
                                   n_observations=line[117:122].strip(), epoch_tt=time, a=a, e=e,
                                   angles=angles, anomaly=anomaly, motion=motion, obs_span=line[194:202].strip())
        sources[path.name] = dict(rows=len(lines), sha256=hashlib.sha256(path.read_bytes()).hexdigest(), counts=counts)
    return list(entries.values()), sources


def eccentric_anomaly(mean, eccentricity):
    m = (mean + np.pi) % (2 * np.pi) - np.pi
    anomaly = m + .85 * eccentricity * np.sign(m)
    for _ in range(14):
        correction = (anomaly - eccentricity * np.sin(anomaly) - m) / (1 - eccentricity * np.cos(anomaly))
        anomaly -= correction
        if np.max(np.abs(correction)) < 2e-14:
            break
    return anomaly


def orbit_arrays(elements):
    angles = np.array([r['angles'] for r in elements])
    orbit = TO_EQUATORIAL * Rotation.from_euler('ZXZ', angles, degrees=True)
    rotation = orbit.as_matrix()
    eccentricity = np.array([r['e'] for r in elements])
    sma = np.array([r['a'] for r in elements])
    epoch = Time([r['epoch_tt'] for r in elements], format='mjd', scale='tt').tdb.mjd
    mean0 = np.deg2rad([r['anomaly'] for r in elements])
    motion = np.deg2rad([r['motion'] for r in elements])
    return rotation, eccentricity, sma, epoch, mean0, motion


def position_velocity(anomaly, rotation, eccentricity, sma):
    b = np.sqrt(1 - eccentricity**2)
    cos_e, sin_e = np.cos(anomaly), np.sin(anomaly)
    factor = np.sqrt(MU / sma) / (1 - eccentricity * cos_e)
    radial, tangent = rotation[..., 0], rotation[..., 1]
    p = (sma * (cos_e - eccentricity))[..., None] * radial + (sma * b * sin_e)[..., None] * tangent
    v = (-factor * sin_e)[..., None] * radial + (factor * b * cos_e)[..., None] * tangent
    return p, v


def project(arrays, times, observer):
    rotation, e, a, epoch, mean0, motion = arrays
    observed = times[None, :]
    emission = observed - a[:, None] / LIGHT_SPEED
    for _ in range(4):
        mean = mean0[:, None] + motion[:, None] * (emission - epoch[:, None])
        anomaly = eccentric_anomaly(mean, e[:, None])
        position, _ = position_velocity(anomaly, rotation[:, None], e[:, None], a[:, None])
        xyz = position - observer
        distance = np.linalg.norm(xyz, axis=-1)
        emission = observed - distance / LIGHT_SPEED
    return xyz / distance[..., None], np.linalg.norm(position, axis=-1)


def prepared(rows, locations):
    all_rows = [o for group in rows.values() for o in group]
    times, obs, _, sky, _ = geometry(all_rows, locations)
    breaks = np.cumsum([0] + [len(group) for group in rows.values()])
    return times, obs, sky, breaks


def night_errors(positions, sky, breaks):
    offset = np.linalg.norm(positions - sky, axis=-1) * ARCSEC
    return np.stack([np.sqrt(np.mean(offset[:, start:stop] ** 2, axis=1))
                     for start, stop in zip(breaks[:-1], breaks[1:], strict=True)], axis=1)


def summarize(elements, errors, distances, rows, expected=None):
    # Ranking by the worst night gives the sparsest night equal weight.
    order = np.argsort(errors.max(axis=1))
    per_night = [int(np.argmin(errors[:, i])) for i in range(errors.shape[1])]
    winning = set(order[:12]) | set(per_night)
    for i in range(len(elements)):
        if elements[i]['packed'] == expected:
            winning.add(i)
    picks = []
    for i in order:
        if i in winning:
            picks.append(dict(**elements[i], night_rms_arcsec=errors[i].tolist(), worst_arcsec=float(errors[i].max()),
                              min_heliocentric_au=float(distances[i].min())))
    thresholds = (3, 30, 120, 600, 1800, 3600)
    return dict(nights=list(rows), epochs={key: group for key, group in rows.items()},
                tested=len(elements), matched_all_nights={str(v): int(np.sum(errors.max(axis=1) <= v)) for v in thresholds},
                matched_each_night={str(v): np.sum(errors <= v, axis=0).tolist() for v in thresholds},
                nearest_each_night=[elements[i]['packed'] for i in per_night], best=picks)

def orbital_check(candidates, paths, station_file):
    catalog = sys.modules[__name__]
    locations = sites(station_file)
    entries, sources = catalog.inventory(paths)
    arrays = catalog.orbit_arrays(entries)
    result = {}
    for name, group in candidates.items():
        tracklets = group["tracks"]
        target = {str(i+1): points([track]) for i, track in enumerate(tracklets)}
        times, observers, sky, breaks = catalog.prepared(target, locations)
        directions, distances = catalog.project(arrays, times, observers)
        errors = catalog.night_errors(directions, sky, breaks)
        summary = catalog.summarize(entries, errors, distances, target)
        result[name] = dict(closest=summary["best"][:3], worst_night_under_120=summary["matched_all_nights"]["120"],
                            nearest_per_night_arcsec=np.min(errors,axis=0).tolist())
        print(name,result[name]["closest"][0]["name"],round(result[name]["closest"][0]["worst_arcsec"],2),flush=True)
    return dict(orbit_count=len(entries), sources=sources, candidates=result)


if __name__ == '__main__':
    import sys
    answers=orbital_check(json.loads(Path(sys.argv[1]).read_text()),[Path(x) for x in sys.argv[3:]],Path(sys.argv[2]))
    print(json.dumps(answers,indent=2))
