# Earlier public reports of the January 2015 Subaru trail

**The closest named object moves at almost the same rate in the same Subaru exposures, but its published positions miss the five-night trail by at least 735″.** I found no named match among 23 selected catalogued bodies or in the public COIAS and Asteroid Connect lists. One conference report lists 10 unnamed COSMOS candidates without the positions needed for comparison. The January trail therefore remains an unresolved association of existing submissions. [Exact sky comparison](matches.csv) · [Five-night measurements](../joined.json)

## Same nights and same camera

The candidate combines 17 observations of a moving point from January 16, 17, 19, 20 and 21, 2015 UTC. It moves about 5.5 arcminutes west across the five days and about 3″ per hour during the January 21 tracklet. I queried topocentric JPL Horizons positions for 19 selected published January 2015 designations and the four earlier Terai paper objects that share a night. The 391 comparisons use the exact times of the candidate measurements and Subaru's T09 site. [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) · [Terai et al., Table 1](https://arxiv.org/pdf/1704.05941)

| Earlier object or sample | Smallest separation | What settles the comparison |
|---|---:|---|
| 2015 BS646 | 735.20″ | Seven original T09 observations share the exact exposures on three nights. Their observed separations are 735.13–744.56″. The 2015 BS646 sky rate on January 21 is 3.06″ per hour west and 0.35″ north. |
| 2015 BR646 | 6,068.51″ | Published ephemeris on the same 17 dates and times. |
| 2015 BR643 | 9,379.48″ | Published ephemeris on the same 17 dates and times. |
| Terai's 2013 QO95, 2014 QS441, 2014 TU85 and 2014 WZ509 | 49,756.50″ | The smallest separation belongs to 2014 WZ509. The other three are more than 115° away. |

These comparisons use the nominal published orbits. For the closest object, the directly published positions provide the stronger test and leave no orbit extrapolation to explain the 12.3′ separation. [Original 2015 BS646 observations](bs646-published.json) · [Seven same-exposure comparisons](public-checks.json) · [All 23 ephemeris comparisons](matched.json)

## Unnamed candidates and credit

- Chen et al. list 231 candidates from search runs in November 2014 and March, May and October 2015. Their table has no January 2015 search run. [Chen et al., Tables 1 and 2](https://arxiv.org/pdf/1705.01722)
- Eduardo, Chen, Wang and Chen list ten COSMOS candidates in a 2020 conference abstract about the 2014–2019 HSC Deep data. The abstract supplies field totals and survey depth. I found no linked table of individual times, sky positions or identifiers, so its COSMOS candidates remain an unresolved prior lead. [2020 ASROC abstract S3.11](https://asroc.org.tw/asroc2020/docu/asroc2020_program_book.pdf#page=34)
- The 2024 New Horizons HSC search begins in 2020 in another sky region. Its orbit work used some older HSC images. The 2026 TESS paper reports its 11 confirmed objects at V = 20.8–22.1 and its printed ground-based table has no January 16–21 T09 entries. Those comparisons narrow the direct-coverage question. They leave possible same-object observations at other epochs to the complete orbit search. [New Horizons survey](https://arxiv.org/abs/2407.21142) · [Han et al., TESS preprint](https://arxiv.org/abs/2611.18452)
- I found none of H443133, H474186, H474185 or H474183 among 9,367 rows in the unofficial COIAS designation snapshot or ten IDs printed in the Asteroid Connect results. The COIAS snapshot dates to August 2026 and the Asteroid Connect page presents selected results. [COIAS index and date](https://aomap.nekoweb.org/) · [Asteroid Connect results](https://www.zooniverse.org/projects/06r2d206/asteroid-connect/about/results)

The original measurements already carry their COIAS identifiers. H474186 has an asterisk in column 13 of its first row. The MPC explains that the asterisk marks the initial designation observation and that formal discoverer credit follows the accepted measurements and submission chronology when an object receives a number. Preserve the submitters, dates, the Subaru and HSC observing program, and the later linkage as separate evidence. This analysis assigns no discoverer. [MPC 2010-U20 editorial notice](https://www.minorplanetcenter.net/mpec/K10/K10U20.html) · [MPC observation workflow](https://docs.minorplanetcenter.net/mpc-ops-docs/astrometry/mpc-processing/) · [COIAS submission procedure](https://web-coias.u-aizu.ac.jp/details/procedure)

## Reproduce

Run `python -B compare.py CACHE` with NumPy, Astropy and requests. It downloads the exact ephemerides at T09 and writes the detailed JSON and compact CSV. The public-list check archives the consulted source hashes and the observed position comparisons. [Source hashes and direct measurements](public-checks.json)
