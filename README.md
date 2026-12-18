# Five nights in January · A proposed Subaru linkage

**Brandon Harvey · 15 December 2026 · Open for independent review**

**Four catalog labels could trace one object over five nights.** The observations already grouped under H443133 on January 16 and 21 predict each of the three intervening nights to within 0.31″ root mean square (RMS). All five nights helped select the candidate.

Subaru observers and COIAS contributors supplied all 17 positions. I propose linking the reports. The Minor Planet Center (MPC) listed them as isolated on December 15, 2026. Identity and priority remain open.

[17 reported positions](january.mpc) · [Test the link](#how-to-challenge-the-link) · [Repeat the fit](REPLAY.md)

![A westward trail over five nights and the error predicting each omitted night](trail.png)

## What the first and last nights tell us

The January 16 and 21 observations supply five measured positions. The last column tests each night in turn using only the other four.

| January 2015 UTC | COIAS label | Positions | Miss using just the ends | Miss using the other four nights |
|---|---|---:|---:|---:|
| 16 | H443133 | 3 | Fitted | 0.171″ |
| 17 | H474186 | 5 | 0.305″ | 0.309″ |
| 19 | H474185 | 3 | 0.224″ | 0.245″ |
| 20 | H474183 | 4 | 0.277″ | 0.290″ |
| 21 | H443133 | 2 | Fitted | 0.146″ |

Fitting all 17 gives 0.2394″ RMS and a nominal distance of 36.19 astronomical units from the Sun. Neptune orbits at about 30. Five days leave a wide range of possible orbits. The distance depends on the model and the data cannot determine a reliable period or size.

## What the images add

![Three of three exposures match on January 16 and four of four on January 21. Only one per night matches on January 17, 19 and 20.](guide/result.png)

[Figure data and code](REPLAY.md#rebuild-the-figure)

The [individual image test](HOLDOUT.md) looks for a peak near each prediction after omitting that whole night from the fit. The chart counts tested exposures. The table counts reported positions. Two extra January 21 exposures help test the motion but stay out of the orbit. The [January 17 sequence](MOTION.md) favors motion when analyzed as a group even though only one frame passes individually.

The [other dates](OTHER-DATES.md) supplied no secure sixth night. The November images cover only part of the possible path. [Image tests and limits](REPLAY.md#image-tests)

## How to challenge the link

A sixth night outside January 16–21 would test whether the path continues. Record the predictions before looking at the images, then check how often comparable artificial sources are recovered.

[Check the original selection](pairs/README.md) · [Check prior reports](pairs/prior/README.md) · [Compare chance matches](pairs/false-links/README.md)

## Reproduce the table offline

Run `python verify.py` after [installing the requirements](REPLAY.md#check-the-saved-evidence).

Expect 17 positions and a combined RMS error of 0.2394″. The check starts from the reported positions.
