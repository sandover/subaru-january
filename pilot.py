import argparse
from collections import Counter, defaultdict
import gzip
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

from screen import screen, extra_tracks
from dynamics import fit as original_fit,read_row,sites,fit_tracks,points,predict,rms
WINDOWS = (
    ('2015 07 12', '2015 08 22', 330, 356, -3, 3),
    ('2016 06 09', '2016 07 15', 329, 350, -3, 3),
    ('2019 10 25', '2019 11 04', 350, 355, -3, 3),
    ('2020 01 19', '2020 01 30', 30, 40, -7, -1),
)
RADII = (26, 40, 60, 95, 150, 195)
SHIFT_SEED = 2718


def fit_night(group):
    obs = np.asarray(sorted(set(r[:3] for r in group)))
    if len(np.unique(obs[:, 0])) < 2 or np.ptp(obs[:, 0]) < 8 / 1440:
        return None
    if original := original_fit(group):
        return dict(original, relaxed=False)
    t = obs[:, 0].mean()
    center = obs[:, 1:].mean(axis=0)
    offsets = (obs[:, 1:] - center) * [3600 * np.cos(np.deg2rad(center[1])), 3600]
    dt = (obs[:, 0] - t) * 24
    rate = dt @ offsets / (dt @ dt)
    errors = np.linalg.norm(offsets - dt[:, None] * rate, axis=1)
    if not .12 <= np.linalg.norm(rate) <= 12 or rms(errors) > .8:
        return None
    return dict(t=float(t), radec=center.tolist(), rate=rate.tolist(), rms=rms(errors),
                rate_error=max(.25, .20 / np.linalg.norm(dt), rms(errors) / np.linalg.norm(dt)),
                observations=obs.tolist(), obs80=[r[3] for r in group], relaxed=True)


def collect(lines, limit_windows, allowed_stations, night_anchor=.5):
    groups = defaultdict(list)
    counts = Counter()
    dates = {}
    for line in lines:
        if len(line) != 80 or line[14] not in 'CB' or line[77:80] not in allowed_stations:
            continue
        date = line[15:25]
        fields = [w[2:] for w in WINDOWS if w[0] <= date <= w[1]] if limit_windows else [None]
        if not fields:
            continue
        try:
            t, ra, dec = read_row(line, dates)
        except ValueError:
            counts['parse_error'] += 1
            continue
        if limit_windows and not any(r1 <= ra <= r2 and d1 <= dec <= d2 for r1, r2, d1, d2 in fields):
            continue
        ident = line[:12].strip()
        if ident:
            counts['raw_measurements'] += 1
            groups[(line[77:80], ident, int(t - night_anchor))].append((t, ra, dec, line))
    tracks = []
    for (site, ident, night), rows in groups.items():
        if track := fit_night(rows):
            tracks.append(dict(track, station=site, id=ident, night=night))
    counts.update(groups=len(groups), tracks=len(tracks), relaxed=sum(r['relaxed'] for r in tracks),
                  relaxed_two=sum(r['relaxed'] and len(r['observations']) == 2 for r in tracks))
    return sorted(tracks, key=lambda row: row['t']), counts


def shifted(tracks):
    rng = np.random.default_rng(SHIFT_SEED)
    nights = sorted({r['night'] for r in tracks})
    angles = rng.uniform(0, 2 * np.pi, len(nights))
    lengths = rng.uniform(20, 80, len(nights))
    offsets = dict(zip(nights, np.c_[np.cos(angles) * lengths, np.sin(angles) * lengths], strict=True))
    result = []
    for row in tracks:
        xy = np.asarray(row['radec'])
        offset = offsets[row['night']] / [3600 * np.cos(np.deg2rad(xy[1])), 3600]
        obs = np.asarray(row['observations']).copy()
        obs[:, 1:] += offset
        result.append(dict(row, radec=(xy + offset).tolist(), observations=obs.tolist()))
    return result


def link_four(inventory, locations, control=None, save_training=False):
    loose, seeds, valid = screen(inventory, locations)
    counts = Counter(loose)
    candidates = {}
    passing_training = []
    for seed in seeds:
        training = [valid[i] for i in seed['indices']]
        if not any(t['relaxed'] for t in training):
            continue
        if not control and len({t['id'] for t in training}) != 3:
            continue
        counts['new_seeds'] += 1
        fit = fit_tracks(training, locations, (seed['radius_au'], 35, 60, 125))
        if fit['rms_arcsec'] > 1:
            continue
        pair = fit_tracks([training[0], training[-1]], locations, RADII)
        blind_middle = rms(predict(pair, points(training[1:2]), locations))
        if blind_middle > .75:
            continue
        counts['passing_training_triples'] += 1
        held = extra_tracks(fit, training, inventory, locations)
        if save_training:
            passing_training.append(dict(tracklets=training, joint_fit=fit, endpoint_fit=pair,
                held_middle_rms_arcsec=blind_middle, fourth_night=held))
        for fourth in held['extra_nights']:
            if not control and fourth['id'] in {t['id'] for t in training}:
                continue
            score = fourth['rms_arcsec']
            if score > .75:
                continue
            observations = sorted(training + [fourth], key=lambda t: t['t'])
            key = tuple((t['station'], t['id'], t['night']) for t in observations)
            result = dict(training=training, training_fit=fit, middle_holdout_rms_arcsec=blind_middle,
                          held_fourth=fourth, chronology=key)
            if key not in candidates or score < candidates[key]['held_fourth']['rms_arcsec']:
                candidates[key] = result
        if control and candidates:
            # One successful recovery tests the added path for each labeled object.
            break
    counts['unique_four_night_links'] = len(candidates)
    return dict(counts=counts, candidates=list(candidates.values()), passing_training=passing_training)
