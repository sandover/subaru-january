"""Screen pairs at trial distances and check for intermediate nights."""
from collections import Counter
import numpy as np
from scipy.spatial import cKDTree
from dynamics import geometry, MU, ARCSEC, distance, predict, points, rms

RADII = np.r_[np.arange(24, 61), np.arange(62, 101, 2), np.arange(105, 201, 5)]
RADIAL_FRACTIONS = np.array([-.75, 0, .75])
ANGULAR_LIMIT = 2 * np.sin(np.deg2rad(4.5) / 2)

def rate(velocity, observer_v, basis, delta):
    return np.einsum("...ij,...j->...i", basis, velocity - observer_v) / delta[..., None] * ARCSEC / 24


def edge_pair(i, j, time, obs, obs_v, sky, basis, measured, tolerance, radii, vr):
    dt = time[j] - time[i]
    delta0 = distance(obs[i], sky[i], radii)
    delta1 = distance(obs[j], sky[j], radii + vr * dt)
    p0 = obs[i] + delta0[:, None] * sky[i]
    p1 = obs[j] + delta1[:, None] * sky[j]
    acceleration = -MU * p0 / radii[:, None]**3
    speed = (p1 - p0) / dt - .5 * acceleration * dt
    good = np.linalg.norm(speed, axis=1) <= 1.10 * np.sqrt(2 * MU / radii)
    good &= np.linalg.norm(rate(speed, obs_v[i], basis[i], delta0) - measured[i], axis=1) <= tolerance[i]
    good &= np.linalg.norm(rate(speed + acceleration * dt, obs_v[j], basis[j], delta1) - measured[j], axis=1) <= tolerance[j]
    return p0, speed, acceleration, good


def screen(tracks, locations):
    valid = [tr for tr in tracks if tr["station"] in locations]
    time, obs, obs_v, sky, basis = geometry(valid, locations)
    observed = np.array([r["rate"] for r in valid])
    tolerance = np.clip(0.85 + 2 * np.array([r["rate_error"] for r in valid]), 1.35, 3.5)
    radii = np.repeat(RADII, len(RADIAL_FRACTIONS))
    vr = np.sqrt(2 * MU / radii) * np.tile(RADIAL_FRACTIONS, len(RADII))
    projected_v = np.einsum("nij,nj->ni", basis, obs_v)[:, None, :]
    distance_grid = distance(obs[:, None, :], sky[:, None, :], RADII[None, :])
    estimated_v = projected_v + observed[:, None, :] * distance_grid[:, :, None] * 24 / ARCSEC
    buffer = np.minimum(tolerance, 1.2)[:, None] * distance_grid * 24 / ARCSEC
    allowed = np.linalg.norm(estimated_v, axis=-1) < 1.12 * np.sqrt(2 * MU / RADII)[None, :] + buffer
    screenable = np.any(allowed, axis=1)
    tree = cKDTree(sky)
    counts = Counter(eligible_tracklets=len(valid), compatible_tracklets=int(screenable.sum()))
    fits = {}
    for i in np.flatnonzero(screenable):
        p = sky[i]
        window = np.array(tree.query_ball_point(p, ANGULAR_LIMIT), dtype=int)
        window = window[screenable[window]]
        candidate = window[(time[window] - time[i] >= 2) & (time[window] - time[i] <= 45)]
        counts["sky_time_pairs"] += len(candidate)
        middle = window[(time[window] - time[i] >= .85) & (time[window] - time[i] <= 44.15)]
        for j in candidate:
            shared = np.repeat(allowed[i] & allowed[j], len(RADIAL_FRACTIONS))
            if not shared.any():
                continue
            edge_radii, edge_vr = radii[shared], vr[shared]
            p0, velocity, accel, good = edge_pair(i, j, time, obs, obs_v, sky, basis, observed, tolerance,
                                                 edge_radii, edge_vr)
            counts["pair_distance_rate_templates"] += len(edge_radii)
            if not good.any():
                continue
            counts["physical_pairs"] += 1
            counts["physical_pair_templates"] += int(good.sum())
            ks = middle[time[middle] <= time[j] - .85]
            if not len(ks):
                continue
            dt = (time[ks] - time[i])[:, None, None]
            vec = p0[good] + velocity[good] * dt + .5 * accel[good] * dt**2 - obs[ks, None, :]
            d = np.linalg.norm(vec, axis=-1)
            err = np.linalg.norm(vec / d[..., None] - sky[ks, None, :], axis=2) * ARCSEC
            counts["third_tracklet_templates"] += err.size
            for ki, si in zip(*np.where(err < 42)):
                k = ks[ki]
                index = np.flatnonzero(good)[si]
                estimate = rate(velocity[index] + accel[index] * dt[ki, 0, 0], obs_v[k], basis[k], d[ki, si])
                if np.linalg.norm(estimate - observed[k]) > tolerance[k]:
                    continue
                ids = (i, k, j)
                current = float(err[ki, si])
                if ids not in fits or current < fits[ids]["middle_error_arcsec"]:
                    fits[ids] = {"indices": list(map(int, ids)), "radius_au": float(edge_radii[index]),
                                 "middle_error_arcsec": current, "state_au_day": np.r_[p0[index], velocity[index]].tolist(),
                                 "state_epoch_tdb": float(time[i])}

    counts["three_night_links"] = len(fits)
    return counts, sorted(fits.values(), key=lambda row: row["middle_error_arcsec"]), valid


def extra_tracks(solution, used, inventory, locations):
    dates = [row["t"] for row in used]
    center = used[1]["radec"]
    xy = np.asarray([r["radec"] for r in inventory]) - center
    xy[:, 0] = ((xy[:, 0] + 180) % 360 - 180) * np.cos(np.deg2rad(center[1]))
    times = np.asarray([r["t"] for r in inventory])
    nearby = np.flatnonzero((np.linalg.norm(xy, axis=1) < 5) & (times >= dates[0] - 45) & (times <= dates[-1] + 45))
    used_keys = {(r["station"], r["id"], r["night"]) for r in used}
    used_nights = {r["night"] for r in used}
    rows = [inventory[i] for i in nearby if (inventory[i]["station"], inventory[i]["id"], inventory[i]["night"]) not in used_keys
            and inventory[i]["station"] in locations]
    if not rows:
        return {"nearby_night_groups": 0, "extra_nights": [], "same_night": []}
    error = predict(solution, rows, locations)
    closest = None
    results = {"nearby_night_groups": len(rows), "extra_nights": [], "same_night": []}
    for index in np.argsort(error):
        row = rows[index]
        same = row["night"] in used_nights
        if not same and closest is None:
            closest = {"id": row["id"], "station": row["station"], "time_mjd": row["t"], "center_error_arcsec": float(error[index])}
        if error[index] > 2:
            continue
        exact = predict(solution, points([row]), locations)
        if float(np.max(exact)) > 3:
            continue
        timestamp_duplicates = sum(any(abs(ob[0] - other[0]) * 86400 <= 2 and r["station"] == row["station"]
                                       for r in used for other in r["observations"]) for ob in row["observations"])
        results["same_night" if same else "extra_nights"].append({**row, "rms_arcsec": rms(exact),
                                                               "duplicated_times": timestamp_duplicates})
    results["closest_other_night"] = closest
    return results
