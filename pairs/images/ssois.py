from astropy.time import Time
import numpy as np
from dynamics import MU
URL = "https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/cadcbin/ssos/ssosclf.pl"


def elements(fit):
    r, v = np.array(fit["state"]).reshape(2, 3)
    tilt = np.deg2rad(23.4392911)
    equatorial_to_ecliptic = np.array([
        [1, 0, 0], [0, np.cos(tilt), np.sin(tilt)], [0, -np.sin(tilt), np.cos(tilt)]
    ])
    r = equatorial_to_ecliptic @ r
    v = equatorial_to_ecliptic @ v
    h = np.cross(r, v)
    node = np.cross([0, 0, 1], h)
    eccentricity = np.cross(v, h) / MU - r / np.linalg.norm(r)
    e = np.linalg.norm(eccentricity)
    a = fit["semimajor_au"]
    argument = np.arctan2(np.dot(np.cross(node, eccentricity), h) / np.linalg.norm(h),
                          np.dot(node, eccentricity))
    eccentric_anomaly = np.arctan2(np.dot(r, v) / (e * np.sqrt(MU * a)),
                                    (1 - np.linalg.norm(r) / a) / e)
    return {
        "epoch": f"{Time(fit['reference_tdb_mjd'], format='mjd', scale='tdb').jd:.8f}",
        "a": a, "e": e, "i": np.rad2deg(np.arctan2(np.linalg.norm(h[:2]), h[2])),
        "longi": np.rad2deg(np.arctan2(node[1], node[0])) % 360,
        "peri": np.rad2deg(argument) % 360,
        "anom": np.rad2deg(eccentric_anomaly - e * np.sin(eccentric_anomaly)) % 360,
    }
