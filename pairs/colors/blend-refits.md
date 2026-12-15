# The January orbit with nearby sources masked

**The five-night path survives the source masks. Some one-night forecasts get less precise.** Excluding the two positions within 1″ of a catalogued source leaves 15 measurements over five nights. The fit changes from 0.239″ to 0.235″ RMS and from 36.19 to 35.99 au. A stricter 1.5″ mask leaves 12 measurements on all five nights and gives 0.246″ RMS. At 2″ the mask removes every January 20 measurement. The other four nights independently predict all four January 20 positions to 0.289″ RMS. [Every fit, mask and withheld prediction](blend-refits.json)

| Minimum source separation | Positions fit | Nights fit | Fit RMS | Distance | Jan 21 withheld RMS |
|---:|---:|---:|---:|---:|---:|
| 0″ | 17 | 5 | 0.239″ | 36.19 au | 0.146″ |
| 1″ | 15 | 5 | 0.235″ | 35.99 au | 0.387″ |
| 1.5″ | 12 | 5 | 0.246″ | 35.24 au | 0.499″ |
| 2″ | 11 | 4 | 0.233″ | 35.70 au | 0.311″ |

The first and last nights share the original H443133 label. We also fit just those two nights after each source mask. With the 1″ mask the endpoint orbit predicts the full January 17, 19 and 20 original groups to 0.302″, 0.233″ and 0.276″ RMS. At 1.5″ and 2″ the endpoint forecasts give 0.310″, 0.214″ and 0.277″. The orbit therefore predicts the middle dates without fitting their positions or using the two closest-source measurements. Some stricter masks reduce a night to one point, which weakens a standalone tracklet check. [Original five-night positions](../joined.json) · [Catalogue separations](audit.json)

The refit uses the same bound heliocentric model and starting distances as the original endpoint check. It removes each submitted position strictly inside the listed angular threshold around a COSMOS2020 Classic or Legacy DR10 source. The analysis tests whether the association depends on catalogued blends. It cannot recover unbiased centroids or measure field coverage. The geocentric time span and the selection of these dates still limit the orbit. The Minor Planet Center would compute its own fit.

Run from this directory with NumPy, SciPy and Astropy.

```sh
python refit.py
```
