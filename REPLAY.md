# January 2015 · Reproduce the five-night comparison

[Return to the evidence](README.md)

## Check the saved evidence

From the repository root, use Python 3.13. Installing the [requirements](requirements.txt) needs network access. The verification runs offline.

```sh
python3.13 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python verify.py
```

The script reads [MPC-format measurements](https://docs.minorplanetcenter.net/mpc-ops-docs/observations/mpc1992-format/) and [Subaru’s T09 observatory constants](site.txt). It computes the observer’s position with Astropy’s built-in ephemeris and Earth rotation, then fits bound heliocentric motion with several starting distances and equal weights. It uses a short-time approximation during optimization and integrates solar gravity with light travel time for the reported errors. The comparison uses tangent-plane separations. The [full replay guide](pairs/README.md) covers the other searches. This script repeats the fits and the same-time comparison from saved positions. It does not repeat the catalog search, query live status or measure images.

## Original records

The 17 lines come from the MPC isolated tracklet file, December 2026 snapshot, SHA-256 `d45c020780f4dc6cd05d3f06a5ea70ddfb01b8bb82241ee79e7041a0772d4992`. Retrieve the comparison observations as OBS80 for packed designation `_FB00Al` via the [MPC observations service](https://docs.minorplanetcenter.net/mpc-ops-docs/apis/get-obs/). Check the four labels with station T09 using [WAMO](https://docs.minorplanetcenter.net/mpc-ops-docs/apis/wamo/). The [MPC observatory list](https://minorplanetcenter.net/iau/lists/ObsCodes.html) supplies the site constants.

## Image tests

The [test with each whole night omitted](HOLDOUT.md) found peaks within 0.6″ of all three January 16 and all four January 21 predictions. January 17, 19 and 20 each yielded only one such peak. The individual check uses residual images and leaves all of the original astrometry unchanged.

**The [stationary sky fit](MOTION.md) favors motion on January 17.** The true order beat all 119 alternatives and 296 outer offsets. The additional January 21 pair is more sensitive to the choice of controls. Two of 1,573 outer offsets matched or beat it in that test.

In the original template test, two more January 21 exposures support the path. I checked visits 19706 and 19720 at the positions predicted by the original 17 points. The moving path scores 5.71 local background scatters against 1.67 at the stationary midpoint. None of 120 nearby translated paths ranked as high. Both images extend the sequence on an existing night. I have left them out of the orbit. Five earlier images on January 17 carry blending flags. That night still needs an independent reduction.

Neither January 27 nor November 18, 2014 passed the tests recorded before opening those images. November puts pressure on two specific predictions. The [wider orbit search](OTHER-DATES.md) also found no return in those November fields or on two April 2016 dates. Most November predictions fall outside the measured patches.

[Subaru images and controls](IMAGES.md) · [How the search selected this trail](pairs/README.md) · [Earlier reports](pairs/prior/README.md) · [Chance matches](pairs/false-links/README.md)

## Selection and identity

I searched groups of observations from the Subaru archive, allowing nights with as few as two positions separated by at least 15 minutes. A trial orbit from January 17, 19 and 21 led to the four January 20 positions. January 16 shared the January 21 label. Searching many combinations can turn up coincidences. None of 14 comparison pairs predicted three intermediate nights. Only one pair had comparable sampling, so I have no reliable false-match probability.

* **Check the images.** Remeasure the T09 exposures at the times in [the original records](january.mpc). Check for stationary sources that could pull the measured centers off the path, particularly on January 17. Keep the predicted coordinates hidden during measurement if possible.
* **Check earlier reports.** The known object 2015 BS646 moves similarly, but [seven measurements](bs646.mpc) at identical Subaru times place it 735–745″ away. A [2020 conference abstract, S3.11](https://asroc.org.tw/asroc2020/docu/asroc2020_program_book.pdf#page=34) mentions ten COSMOS candidates without individual coordinates. Their identities remain a question.
* **Seek another night.** Record a range of predictions before inspecting deeper exposures outside January 16–21. Check that artificial sources of similar brightness can be recovered before interpreting a missing detection.

## Rebuild the figure

The [figure script](guide/plot.py) reads [the omitted-night results](holdout.json). It counts matching frames separately from the positions used in the orbit.

```sh
python -I guide/plot.py /tmp/review.png
```
