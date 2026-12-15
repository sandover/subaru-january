# What selected the five nights?

The original grouping required three measurements in a night and missed January 21. Including pairs spanning at least 15 minutes added 1,137 groups. Of 37,069 groups, two passing triples shared January 19 and 21 and brought together four nights. The January 16 and 21 observations already shared a label. [Screen](results.json) · [Final group](joined.json)

An expanded screen of 876,523 Subaru rows admitted shorter intervals. Of 37,758 groups, 1,826 met the relaxed cuts alone. Three new three-label combinations passed the orbit and omitted-middle tests. Only this one predicted a further differently labeled night. Starting from January 17, 19 and 21 recovered January 20 within 0.293″ RMS. These searches share inputs. [Expanded screen](full.json) · [One shifted replay](shifted.json)

## Could unrelated observations do this?

* [Real comparison pairs and date permutations](false-links/README.md) test the endpoint prediction. The limited sampling prevents a survey-wide false-match estimate.
* [Source confusion and colors](colors/README.md) and [mask sensitivity](colors/blend-refits.md) test the effect of nearby light. Removing two measurements within 1″ of catalog sources leaves 15 positions with 0.235″ RMS. Removing every position within 1.5″ raises the January 21 prediction error to 0.499″.
* [Known objects](prior/README.md) and [nominal catalog orbits](orbits.json) address prior identity. The tests do not cover unnamed objects lacking coordinates. [Status and same-time queries](status.json)
* [Sampled orbit family](five/families.json) and [distance profile](five/profile.json) show short-arc ambiguity. Fits below 0.25″ favor about 35–38 au on this grid. A 0.5″ cutoff admits distances near 54 au. These ranges depend on the grid and cutoff.
* [Nearby dates](nearby/README.md) and a [December 15 refresh](../latest/results.json) tested 277 trajectories. The refreshed file has 8,927,878 rows. Among 219 measurements on other nights inside the search region, none falls within 3″. [Search in other seasons](five/local.json)
* [January camera coverage](images/README.md), [March 2016 DECam](../extend/README.md), [other telescopes](independent/README.md) and [Subaru](../IMAGES.md) document negative results and sensitivity.

## Replay

From the repository root, work in a copy. Use the [MPC isolated file](https://minorplanetcenter.net/iau/ITF/itf.txt.gz) and [station list](https://minorplanetcenter.net/iau/lists/ObsCodes.html). The root README identifies the original snapshot by hash. Live inputs change and cannot be assumed equivalent. Saved search results let readers test the association without the full original catalog.

```sh
python pairs/run.py ITF_GZIP site.txt
python pairs/expand.py ITF_GZIP
python pairs/join.py
python pairs/five/check.py
python pairs/colors/refit.py
python pairs/false-links/real_pairs.py ITF_GZIP ObsCodes.html comparison.json
python pairs/nearby/scan.py ITF_GZIP ObsCodes.html nearby-result.json
python catalog.py pairs/joined.json site.txt Distant.txt Unusual.txt
```

The [MPC orbit lists](https://minorplanetcenter.net/iau/Ephemerides/Soft00.html) change. Compare their digests to the saved screen. The family grid, older search summaries and web responses are saved inputs to follow-up tests. Live archive calls are optional. Check cached outputs and observatory access guidance before repeating downloads. Use each image study’s file manifests and instructions. Preserve credit for the Subaru and COIAS measurements.
