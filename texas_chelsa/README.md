# Does kilometre-scale CHELSA rainfall improve soil moisture maps in Texas?

**We found no detectable improvement within 9 km areas in the Texas test cell.** Using the original CHELSA grid in place of its 9 km means changed spatial mean squared error (MSE) by less than 1% for both daily precipitation and morning soil moisture. Both 95% intervals included zero.

The comparison holds the rainfall source and each daily 9 km accumulation fixed. P1 uses CHELSA at its original resolution remapped to the 1 km grid. P3 assigns each 1 km cell the mean of its 9 km area. Positive scores indicate lower MSE with P1.

| Direct comparison of P1 with P3 within 9 km areas | Days | MSE reduction | Paired 95% interval |
|---|---:|---:|---:|
| Daily precipitation against NOAA MRMS | 365 | −0.640% | −4.093% to +0.655% |
| Soil moisture against ISMN TxSON | 311 | −0.062% | −0.195% to +0.087% |
| Daily change in soil moisture | 310 | −0.319% | −1.074% to +0.127% |

![Spatial MSE reduction for precipitation and soil moisture at two scales, with 95 percent intervals](results/skills.png)

## 1. Can CHELSA recover daily rainfall patterns?

In 2022 the annual precipitation totals for this 36 km SMAP cell were similar for CHELSA and MRMS. Their daily area means correlated at 0.493. After removing each day's mean in each 9 km area, the correlation fell to **0.040**. The root mean square of these local departures was **0.168 mm/day** for CHELSA and **1.302 mm/day** for MRMS. CHELSA captured little of the amplitude or location of the local rainfall contrasts.

| Rainfall input | Annual total (mm) | Daily area mean r | Daily area mean RMSE (mm/day) | Across 36 km | Within 9 km |
|---|---:|---:|---:|---:|---:|
| P0 MSWEP v2.8 | 479.7 | 0.871 | 2.10 | +9.39% | −5.18% |
| P1 CHELSA-daily v2.1 `prec` | 431.1 | 0.493 | 3.88 | +0.53% | −0.64% |
| P2 MRMS Pass 2 | 421.4 | Reference | Reference | Reference | Reference |
| P3 CHELSA averaged to 9 km | 431.1 | 0.493 | 3.88 | +0.74% | 0.00% |

The last two columns give spatial MSE reduction against a zero-contrast prediction at the indicated scale. The 0.1° MSWEP grid crosses some 9 km boundaries. Its local gradients can reflect source cell boundaries. MRMS has its own measurement and estimation errors.

On the 311 preceding rainfall dates matched to morning soil measurements, changing the MRMS daily cutoff from 00 to 11 UTC raised area mean r from 0.430 to 0.604. Local skill remained near zero (−0.036% and +0.064%). Restricting rainfall comparisons to the sampled pixels gave r = 0.012 and skill of −0.82% at the primary cutoff.

[Amounts](results/rain_totals.csv) · [Rainfall contrasts and accumulation periods](results/rain_spatial.csv) · [Paired tests](results/rain_paired.csv) · [Date labels](results/rain_clock.csv) · [Years, timing and sampled pixels](results/rain_sensitivity.csv)

## 2. Does the additional detail improve soil moisture?

The test uses 9,599 observations at 36 TxSON stations in 32 sampled 1 km cells from 1 January to 7 November 2022. Only four of the sixteen 9 km areas had enough sampled cells for local evaluation, giving 1,232 area-days. Each rainfall substitution uses the same soil and elevation pattern, response coefficient and two-day rainfall decay time. The model retains the daily SMAP or PGMN parent mean.

| Soil moisture model | Across 36 km | Within 9 km | Median station ubRMSE (m³/m³) | Median station r |
|---|---:|---:|---:|---:|
| Uniform parent | 0.00% | 0.00% | 0.04412 | 0.708 |
| Original HLS inversion | −104.52% | −72.52% | 0.06442 | 0.604 |
| Previous static model with three MSWEP windows | +1.06% | +0.47% | 0.04377 | 0.709 |
| S9 soil and elevation only | +1.06% | 0.00% | 0.04412 | 0.708 |
| P0 MSWEP | +1.86% | +0.28% | 0.04342 | 0.710 |
| P1 CHELSA | +0.62% | −0.06% | 0.04415 | 0.712 |
| P2 MRMS | +4.93% | −0.54% | 0.04381 | 0.723 |
| P3 CHELSA averaged to 9 km | +0.65% | 0.00% | 0.04404 | 0.712 |
| MRMS averaged to 9 km | +4.39% | 0.00% | 0.04447 | 0.715 |

The two spatial scores use the uniform parent as the reference. The last two columns describe station time series. For P1 and P3 the local spatial RMSEs were 0.041189 and 0.041176 m³/m³. Excluding the ten most spatially variable rainfall days left a local P1 versus P3 score of −0.050%. Omitting one eligible area at a time gave −0.25% to +0.21%.

Across the 36 km cell, P2 improved on P0 by 3.13% (95% interval +1.68% to +4.59%). Averaging MRMS to 9 km retained most of its gain over the uniform parent. P1 scored −1.26% against P0 (−2.51% to +0.03%). The apparent +0.62% gain of P1 over the uniform parent includes the effect of soil and elevation.

[Spatial scores](results/soil_spatial.csv) · [Paired tests](results/soil_paired.csv) · [Station summaries](results/soil_temporal.csv) · [Area omissions](results/soil_omissions.csv) · [Storm exclusions](results/storm_sensitivity.csv) · [Block lengths](results/interval_sensitivity.csv) · [Parent conservation](results/conservation.csv)

## An example storm

The 3 September storm had the largest within-area MRMS variance among the 311 matched rainfall dates. The upper maps use a common precipitation scale. The bottom row shows modelled departures from the same SMAP or PGMN mean on the following morning. The selection used rainfall alone.

![Precipitation on 3 September and modelled soil moisture departures on 4 September 2022](results/storm.png)

## Interpretation

Keep MSWEP as the global benchmark and MRMS as a regional comparison. This test provides little support for replacing MSWEP with CHELSA to resolve local storm patterns in this cell. Additional sites with dense observations are needed to evaluate regional transfer. Results apply to the CHELSA `prec` archive and this fixed response model. They do not establish the performance of the GPCC-corrected `pr` archive or the effective resolution of a global product.

[Methods, data provenance and reproduction](METHODS.md) · [Previous fine-scale experiment](../fine_recovery/README.md)
