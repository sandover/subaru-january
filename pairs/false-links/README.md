# Real endpoint controls for the five-night January link

**None of 14 comparable pairs of actual Subaru endpoint groups predicted three more nights.** Three pairs predicted one additional night. The proposed H443133 link predicts three. Only one comparison pair had evidence of all three intermediate nights being sampled near its path. The control sample is too small to estimate the false-link probability for the original search. [Pair-level results](real-pair-results.json)

## Unshifted observations

I masked every observation carrying one of the four labels in the January object. The comparison uses Subaru T09 observations within 12° of the same COSMOS sky position, from December 2 to March 7 in every season in the snapshot. It uses two real nightly measurement groups for each anchor, 3.5–6.5 days apart. Both have measured westward motion between 1.4 and 5.25″/h and north or south motion below 2″/h. Their displacement between nights must agree with the mean measured rate within 1.3″/h. Five pairs lie within 2.2° of the January position. Eight use the exact January 16 and 21 dates. [Original observing dates and rates](../README.md)

For each pair I fitted the two endpoint nights alone. The sampled bound orbits span 24–80 au and five radial velocities per distance. I kept every orbit with endpoint RMS at most 0.50″. A third night counts when all its observed positions fit the same orbit with RMS at most 0.35″. I also ran a 0.75″ threshold. Matches with either endpoint label do not count as newly recovered nights.

| Comparison sample | Endpoint pairs | At least one additional night | At least three additional nights |
| --- | ---: | ---: | ---: |
| All unshifted comparison pairs | 14 | 3 | 0 |
| Pairs from January 16 and 21 of 2015 | 8 | 3 | 0 |
| Pairs with observations near the path on three intermediate nights | 1 | 1 | 0 |

These counts are the same at both held-night thresholds. I used nearby ITF positions within 0.23° of the interpolated location as a proxy for exposure coverage. Some pairs share an endpoint, and the three recovered nights across the comparison sample may be real associations. The table measures what this replay finds among the available pairs.

## Controls with known dates

I changed the label on each night of the five-night candidate and let the fit see only the first and last nights. One endpoint orbit recovers the three interior nights at 0.302″, 0.210″ and 0.278″ RMS. Five nontrivial permutations of the three interior night collections yield at most one match apiece. The three swaps that leave one night on its original date recover that night. Both rotations that move all three nights recover zero. The masked comparison pairs offered too few usable interior tracklets for equivalent three-date permutations.

For the named object 2015 BS646, I also replaced each nightly label and fitted its published first and last nights. The expected January 17 measurements reappear at 0.098″ RMS. The position differences between that known object and H443133 preclude a match between the two. [Published astrometry](../five/bs646.mpc) · [Original candidate and identity comparison](../prior/README.md)

Run `python -B real_pairs.py ITF_GZIP ObsCodes.html real-pair-results.json`. The output records the snapshot hash, selection counts, orbit scores and night permutations.
