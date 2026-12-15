# Search for a sixth night of H443133

**Our sampled paths found no sixth night in the isolated-observation file within 45 days of the five January 2015 nights.** The closest observation on a different night misses every sampled path by at least 1,001″, or 16.7 arcminutes. The closest separate Subaru observation misses by 1,231″. [Search results and exact observations](results.json)

The December 11 snapshot contains 119,443 CCD records from 65 observatories between December 2, 2014 and March 7, 2015. The sky search retained 2,117 rows, including single positions. Of those, 219 positions on ten dates fall outside the original observing nights. Cerro Tololo W84 supplied 155, Subaru T09 supplied 61, and Pan-STARRS F51 supplied three. None of the 219 positions falls within 3″ of a frozen path. No additional position falls within 3″ on the five original nights either.

| Nearest distinct group | UTC time of nearest measurement | Site | Smallest separation |
| --- | --- | --- | ---: |
| FtZS1JA | 2015-02-01 07:56:20 | Cerro Tololo W84 | 1,001″ |
| H437659 | 2015-01-18 11:27:46 | Subaru T09 | 1,231″ |
| P10hxO9 | 2015-01-15 11:11:23 | Pan-STARRS F51 | 1,683″ |

The test uses the five-night orbit, the orbit from the first and last nights alone, and 275 additional sampled bound orbits with five-night RMS of at most 0.35″. Each prediction uses the recorded time and station position. The endpoint-only orbit recovers the three interior nights at 0.224–0.305″ RMS as a positive control. A 0.9° search margin around the daily orbit envelope covers the tested random offsets as well as the possible topocentric shift. [Five-night measurements and fits](../README.md) · [MPC observation format](https://docs.minorplanetcenter.net/mpc-ops-docs/observations/mpc1992-format/)

I also shifted the real observations coherently within each site and night, keeping their times and local groupings. None of 128 shifts with radii of 12–120″ put a measurement within 3″ of a path. None of 128 shifts with radii of 600–1,800″ did either. The closest trial misses by 27.46″. These controls describe the sparse archive coverage around this trajectory. They do not estimate the chance that the original five-night match arose by accident.

Run `python -B scan.py ITF_GZIP ObsCodes.html results.json`. The input hash identifies the December 11 snapshot. The outputs include the daily geocentric paths for all 277 states and the exact-time topocentric predictions alongside the raw observations. [Daily paths](paths.csv) · [Observation comparisons](nearby-observations.csv)
