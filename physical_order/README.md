# Can drainage position explain which 1 km pixel stays wetter?

**The observed order persisted in 50 of 60 independent pairs. Lower height above the nearest drainage (HAND) identified the wetter pixel in 26 of 60.** Combining HAND and SoilGrids gave 24 correct, compared with 29 for SoilGrids alone. These data do not justify using either terrain rule for routine spatial allocation.

![Interannual persistence of ISMN order and accuracy of three fixed maps in two nested spatial samples](results/comparison.png)

## A fixed physical hypothesis

Where drainage limits water storage, a pixel lying closer in elevation to its receiving channel may remain wetter. We tested this direction without fitting to ground observations. For each 1 km pixel we used the negative of the area-weighted mean of [30 m HAND](https://glo-30-hand.s3.us-west-2.amazonaws.com/readme.html). The soil comparator uses the previous [SoilGrids retention at 33 kPa](../simple_offsets/README.md). The third score averages their two wetness percentile ranks with equal weights. The [analysis plan](PROTOCOL.md) preceded scoring.

We excluded 116 previously studied 36 km cells and their stations. The primary sample also excludes any pixel containing a station listed in three earlier comparison inventories. Of 61 qualifying within-tile pairs, one lacked SoilGrids. The other 60 cover 67 distinct pixels, 14 parent cells and eight networks. Each pair contributes one decision, based on 56 to 122 shared calendar days in its latest two eligible summers. The later summers range from 2016 to 2022. The comparison is retrospective.

## Results at new locations

| Quantity | Within a 9 km tile | Within a 36 km cell |
|---|---:|---:|
| Same observed order as the year before | 50/60 (83.3%) | 340/421 (80.8%) |
| Lower HAND predicts wetter | 26/60 (43.3%) | 178/421 (42.3%) |
| Higher soil water retention predicts wetter | 29/60 (48.3%) | 190/421 (45.1%) |
| Equal mean of the wetness ranks | 24/60 (40.0%) | 177/421 (42.0%) |

The first row measures persistence in ISMN. Ground observations do not enter any predictor. Both columns compare 1 km pixels. The wider sample includes the local pairs. The 95% parent-bootstrap interval for local HAND accuracy was 34.3% to 54.5%. The paired difference from SoilGrids was −5.0 percentage points (−29.2 to +9.3). Equal weighting of 36 km cells gave 45.5% for HAND and 49.3% for SoilGrids.

**Do larger HAND differences accompany more stable orders?** Among the 50 persistent local pairs, HAND predicted the correct direction in 20, SoilGrids in 24 and their combination in 19. Only three parents contained both persistent and changing local pairs in the same network. The probability that the persistent pair had the larger absolute HAND gap averaged 0.65 across these parents. At the broader scale it was 0.55 across 11 informative parents (95% interval 0.36 to 0.73). The evidence for a link between the size of the HAND gap and persistence is weak.

**Dependence on the sample.** CTP_SMTMN and HOBE supplied 50 of the 60 local pairs. After dropping CTP_SMTMN, HAND got 15/28 and SoilGrids 16/28. Dropping HOBE gave 17/42 and 19/42, respectively. Using every joint morning in the later summer left the three main hit counts unchanged. HAND alone scored 27/61 including the pair without SoilGrids. Relaxing the earlier inventory restriction while retaining the geographic exclusions gave 34/79 for HAND, 37/79 for SoilGrids and 33/79 for the combined score.

## Comparison with earlier Sentinel-1 methods

The 60-pair result and the radar test have different coverage. In the primary sample, 45 pairs had target summers before 2018. Of the remaining 15, only eight in five parents had enough wetting, drying and baseline passes for all methods. On the 15 pairs with a long-term VV estimate, HAND got 8, SoilGrids 9, the two-rank mean 9 and VV 7.

| Method | Strict sample, ERA5 | Geographic sample, ERA5 | Earlier US sample, AORC |
|---|---:|---:|---:|
| Lower HAND | 6/8 | 8/18 | 9/17 |
| SoilGrids | 5/8 | 10/18 | 8/17 |
| Mean of ranks | 5/8 | 9/18 | 10/17 |
| Three-summer VV | 4/8 | 11/18 | 9/17 |
| Retained response $M-D$ | 7/8 | 14/18 | 6/17 |
| Combined response $(W+M)/2-D$ | 8/8 | 13/18 | 7/17 |
| Signed change $M-W$ | 6/8 | 14/18 | 11/17 |

Each column uses identical pairs and dates across methods. The first eight pairs are included in the 18. The [earlier US panel](../s1_holdout/README.md) is a separate descriptive check. The new comparison uses hourly ERA5 where the US rainfall product is unavailable. On the same 17 US pairs, substituting ERA5 for AORC changed six $M-D$ predictions and moved its accuracy from 6/17 to 8/17. The combined score went from 7/17 to 6/17. The perfect result in five new parents has too little independent support to infer transferability.

## Interpretation

The observations support persistence at the sampled points. Of 67 pixels, 60 had only one station identifier and 61 had only one distinct coordinate. Two pairs had at least two distinct monitoring locations in each pixel. Only one had 30 common calendar days across all four locations and both summers. The direction agreed across all station choices within each summer for that one pair. [Replication check](results/replication.csv)

Persistent station offsets, soil properties and within-pixel terrain may all affect the observed order. This sample cannot separate those effects. A denser network with independent sets of sensors in the same pixels would help determine how well the point contrasts represent an area mean.

[Methods and reproduction](METHODS.md) · [Sample sizes](results/support.csv) · [Accuracy](results/scores.csv) · [Paired differences](results/gains.csv) · [Persistence](results/persistence.csv) · [Networks](results/networks.csv) · [Rainfall control](results/rain_check.csv) · [Raw-data audit](results/reference_checks.csv) · [Map and score audit](results/checks.csv)
