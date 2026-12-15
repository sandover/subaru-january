# Brightness and blends on the January 2015 Subaru track

**The submitted brightness is plausible for a distant object. The measurements do not establish a surface color or light curve.** Two fixed sources lie close enough to individual detections to change their measured positions and brightness. The most exposed points are the last z detection on January 16 and the last g detection on January 20. Eduardo’s public thesis record supplies survey totals and brightness ranges, but we could not obtain its individual candidates or observation log. [Per-exposure evidence](audit.json) · [Source and access receipts](sources.md)

| UTC night | Filter | Reported median | Within-night span | Comparison tracks | Median comparison span |
|---|---|---:|---:|---:|---:|
| Jan 16 | z | 24.80 | 0.70 mag | 3 | 0.60 mag |
| Jan 17 | i | 24.60 | 0.80 mag | 2 | 0.85 mag |
| Jan 19 | z | 24.60 | 1.00 mag | 1 | 0.70 mag |
| Jan 20 | g | 25.95 | 0.50 mag | 5 | 0.60 mag |
| Jan 21 | i | 24.70 | 0.20 mag | 6 | 0.15 mag |

The comparison uses other isolated Subaru labels within 0.3° that share every exact MPC timestamp and filter on the night. Their median magnitudes lie within one magnitude of the candidate. Those tracks may vary intrinsically. They show how much scatter appears in similarly faint reported objects from the same observations. The published object 2015 BS646 supplies seven other same-exposure measurements, and its two January 21 i measurements differ by 0.8 mag. The candidate’s eight-tenths jump on January 17 happened within 6.6 minutes. The evidence leaves photometric noise, blends and real variability mixed together. [Submitted Subaru observations](../joined.json) · [Published object’s original astrometry](../five/bs646.mpc)

The pooled magnitudes give g−i = 1.35 and i−z = −0.10. For context, subtracting the published HSC magnitudes in Terai et al. gives g−i = 0.30–1.79 for 30 known TNOs and i−z = −0.25 to +0.56 for 29. Our offsets fall in that range, but our filters sample different nights. A 1.5″ exclusion around the two fixed-source catalogues leaves just one g point, giving g−i = 1.70. A 2″ exclusion removes all four g points. The median i magnitude of 24.6 and the approximate 36 au distance imply a phase-uncorrected absolute i magnitude near 9.1. There is no brightness conflict with the reported depths or the seven same-exposure measurements of the fainter 2015 BS646. [Terai et al., table 2](https://arxiv.org/abs/1704.05941) · [Five-night distance fit](../README.md)

## Likely blends

- **January 16, z.** Legacy DR10 source 1493p015/14543 sits 1.01″ and 0.45″ from the second and third positions. The catalogue gives i = 25.18 at signal-to-noise 6.3 and z = 24.57 at signal-to-noise 3.0. The original reports brighten from 25.0 to 24.3. A Gaussian fixed-position photometry model with 0.6–1.0″ seeing gives a blend brightening of 0.56–0.81 mag at 0.45″ for a z = 25 mover plus that catalogue flux. The example uses assumed seeing and a noisy DECam z flux. The first January 16 position also lies 2.25″ from a separate, brighter source at z = 22.59.
- **January 20, g.** COSMOS2020 Classic source 3251 has g = 26.40. The four detections approach it from 1.85″ to 0.91″ as the reported magnitude brightens from 26.3 to 25.8. The same model gives 0.04–0.27 mag of brightening at the final position if the mover has g = 26.3 and seeing spans 0.6–1.0″. The reports cannot isolate this effect without the original images.
- Each of the other three nights has no Legacy or Classic catalogue source within 2″ of any submitted position. The Gaia DR3 list provides no 1″ match on any night. COSMOS2015 and COSMOS2020 Farmer return no rows in this strip. This lies at the edge of the COSMOS catalogues. The 689 Classic entries and 621 Legacy entries show that some catalogues cover the area. Legacy estimates depths near g = 25.75, i = 25.29 and z = 23.85 at the queried neighboring sources, so it can miss stationary sources at the candidate brightness.

The two catalogued neighbors are more than 4′ apart. A stationary source at either position cannot account for the trajectory. The affected points should get a separate orbit sensitivity test. A quantitative light curve needs original exposure photometry that can fit the moving target and the fixed sources together. The initial unauthenticated HSC warp request at the January 16 position returned HTTP 401 and SMOKA refused the connection. The other public mirrors checked here supplied static lists or visit metadata. [Archive receipts](sources.md) · [December 15 Subaru image tests](../../IMAGES.md)

## Reproduce

Run from this directory with NumPy and Astropy. The saved catalogues accompany the script. Supply the Isolated Tracklet File whose SHA-256 appears in the parent search. The exact UTC timestamps and original reported brightnesses appear in the result.

```sh
python audit.py . /path/to/itf.txt.gz
```
