# Why the 1 km pilot lost skill

The [original pilot](README.md) tested the vegetation-based disaggregation of PGMN gap-filled SMAP against 53 ISMN stations. Two effects emerge from the replays. **The NDVI relationship fitted over time at 36 km provided little information about differences between locations. The daily inversion then gave those differences a large weight.** The first finding concerns information content. The second identifies a mechanism that raised error in these runs.

![Temporal versus spatial transfer and sensitivity to the daily NDVI change](results/diagnosis.png)

## 1. Test the relationship before inverting it

Let $A_t$ be the trailing weighted mean of soil moisture over $k$ days. The fitted relationship is $A_t = I + L V_t + e_t$, where $V$ is NDVI. Parameters were fixed at their pilot values. We tested the following three relationships in the evaluation year.

| Parent cell | Temporal r for levels | Temporal r for daily changes | Median spatial r for levels | Median spatial r for daily changes |
|---|---:|---:|---:|---:|
| TxSON | −0.609 | 0.143 | 0.072 | 0.040 |
| REMEDHUS north | 0.971 | 0.395 | 0.070 | 0.011 |
| REMEDHUS south | 0.939 | 0.628 | −0.295 | 0.346 |

**Temporal test.** We compared the fitted and observed weighted SM series within each parent cell, then compared their first differences. The parent input includes both SMAP retrievals and PGMN fills. In Texas the positive training relationship reversed in the test year. In northern Spain the level correlation was high, yet much of the association disappeared on differencing. The first day was sensitive to the interpolation boundary. Excluding January increased the northern change correlation to 0.647. Reconnecting the first optical segment in a full replay did not improve the network median error.

**Spatial test.** We applied the same window and weights to the station records, including the pre-test history. On each day, we compared weighted ISMN moisture across sampled pixels with the values implied by local NDVI. The last two columns give medians of daily correlations before the inversion. They measure a different quantity from the spatial correlation of the final daily maps. We required both 90% of days and 90% of the weight in each of two adjacent windows, valid entering and leaving observations and at least three distinct pixels. We renormalised the available weights, averaged stations sharing a pixel and used the same support for levels and differences. The median numbers of pixels were 26, 12 and 4. The eligible days numbered 311, 366 and 360.

Relaxing coverage to 80% gave similar results. Complete windows left very few pixels in Texas, only 63 eligible days in northern Spain and none in southern Spain. In the south, the median daily correlation and the pooled correlation for levels even differed in sign. The small sample there warrants particular caution. Point measurements also imperfectly represent pixel means.

**Longer intervals.** We compared changes over 1, 7, 16 and 30 days using common station support across intervals and starting after the first 30 days. In northern Spain, the parent temporal r rose from 0.648 to 0.876, while median spatial r rose only from 0.002 to 0.041. All three cells had greater spatial mean squared error than a zero-contrast prediction at every interval. This test concerns differences in weighted moisture. It does not evaluate a separately fitted monthly product.

[Parent tests](results/forward_parent.csv) · [Spatial tests and coverage](results/forward_spatial.csv) · [Change intervals](results/forward_horizons.csv)

## 2. Identify where the excess error enters

For complete windows, let $W=\sum_{j=0}^{k-1}\alpha^j$. Before redistribution and clipping, inversion of the differenced fitted relation gives

$$
\widehat S_{i,t} = \alpha^{k-1} S_{i,t-k}
  + (1-\alpha)\sum_{j=1}^{k-1}\alpha^{j-1} S_{i,t-j}
  + WL\,\Delta V_{i,t}.
$$

The exact relation would also contain $W\,\Delta e_{i,t}$. An additive mean correction removes a common shift. The spatially varying part of the NDVI increment remains. For an unconstrained update with history fixed, a 0.001 local departure in the NDVI increment contributes 0.045 to 0.060 m³/m³ to the estimated departure. This is a sensitivity calculation. Clipping, redistribution and feedback change the realised response.

| Parent | k (days) | Decay | Coefficient WL | Raw pixel-days outside bounds | At 10% of the NDVI term |
|---|---:|---:|---:|---:|---:|
| TxSON | 260 | 1.0000 | 44.95 | 67 | 0 |
| REMEDHUS north | 186 | 0.9890 | 50.90 | 2,578 | 162 |
| REMEDHUS south | 214 | 0.9936 | 60.40 | 8,877 | 15 |

The Texas case is especially transparent. With $\alpha=1$, the estimate before mean correction is $S_{i,t-260}+44.95\,\Delta V_{i,t}$. High temporal fit at one scale does not constrain the error of this daily spatial update.

### Controlled replays

We first reproduced the archived raw fields exactly. We then changed one component at a time and scored identical station-days. The table gives median station ubRMSE in m³/m³. No station data were used to estimate the original coefficients. These follow-up experiments reuse the pilot test set, so they diagnose mechanisms and cannot serve as independent validation of a new model.

| Experiment | TxSON | REMEDHUS |
|---|---:|---:|
| Uniform 36 km parent | **0.0441** | **0.0458** |
| Original daily term | 0.0644 | 0.0721 |
| 50% of daily term | 0.0545 | 0.0565 |
| 10% of daily term | 0.0460 | 0.0469 |
| Daily term off, warm-up contrasts retained | 0.0448 | 0.0466 |
| 21-day centred NDVI smoothing, coefficients fixed | 0.0597 | 0.0702 |
| Reconnect NDVI at the test-year boundary | 0.0648 | 0.0744 |
| Uniform warm-up except the final day | 0.0660 | 0.0768 |
| Average the original 1 km map to 9 km blocks | 0.0527 | 0.0527 |

Turning off the NDVI change term removed **97.0% and 99.1% of the excess mean squared error after bias removal**, respectively. For this calculation we averaged the paired station differences in squared ubRMSE relative to the parent and compared that excess with the replay. The denominator is the excess error over the parent. The intervention also changes subsequent states and clipping. It cannot separate optical noise, interpolation, vegetation response and equation error.

Neither the 10% run nor the zero run beat the uniform parent in spatial RMSE in any cell. Even selecting a single multiplier on the final spatial departures in hindsight gave 0.0057 in Texas and 0 in Spain for minimum station-mean squared ubRMSE, constrained to [0, 1]. This descriptive bound applies only to a uniform rescaling of the original departures. Choosing a multiplier on these stations for deployment would leak validation information.

[Matched temporal tests](results/driver_temporal.csv) · [Spatial tests and range violations](results/driver_spatial.csv)

## 3. Recommended decision

1. **Keep the 36 km product as the reference.** Retain these 1 km maps for research. A smaller coefficient suppresses error while moving the estimates towards the parent. It supplies little evidence of new spatial information.
2. **Test the spatial relationship directly before solving a daily inverse problem.** In independent regions, aggregate neighbouring SMAP cells to artificial larger parents and hold out their constituent cells. Evaluate spatial departures from the parent mean, using original retrievals where possible. This tests transfer at accessible scales. Independent dense networks remain necessary for a 1 km claim.
3. **Separate slowly varying and event-driven contrasts.** Compare a uniform parent, a static spatial pattern, a slowly varying NDVI pattern and the same model with an independent event-sensitive predictor. Estimate coefficients from spatial contrasts with held-out cells and years. Preserve the parent mean and physical bounds at each update. Retain a component only when its held-out contribution is positive. An NDVI-only study can stop at the third comparison.
4. **Use two acceptance criteria.** Require spatial MSE below the uniform benchmark and temporal ubRMSE no worse than the parent on unseen data. Report original and gap-filled dates separately. Assess uncertainty by independent parent and temporal blocks. Three parents cannot establish regional generality.

## Reproduce

Run after the [pilot](README.md) on the data host with the same environment and archive. The MATLAB function writes its own replay files and leaves the original kernel and product untouched.

```powershell
matlab -batch "addpath('pilot'); diagnose_driver(getenv('PILOT_BASE'))"
python pilot/diagnose_transfer.py "$env:PILOT_BASE" "$env:ISMN_ROOT"
python pilot/diagnose_effects.py "$env:PILOT_BASE"
python pilot/diagnose_plot.py
```

The transfer test rebuilds the necessary station history and checks the original 15,604 pairs. With the verified private cache in place, omit the second argument to rerun that test. Output tables include additional controls. `unit_weight` replaces $WL$ by $L$ for complete windows. `avg3` and `avg9` average nested blocks of the completed map for station comparison. Neither is a new fit at the coarser resolution. The spatial tables give equal weight to days after centring over the same sampled pixels. Spatial skill equals one minus the ratio of model spatial MSE to the zero-contrast MSE. Undefined correlations are blank.

The [original method](https://doi.org/10.1109/LGRS.2017.2725945) links vegetation and time-aggregated moisture. For related validation issues see [spatial sampling uncertainty](https://doi.org/10.1175/JHM-D-19-0049.1) and [separate evaluation of temporal dynamics and spatial patterns](https://hess.copernicus.org/articles/26/3337/2022/).
