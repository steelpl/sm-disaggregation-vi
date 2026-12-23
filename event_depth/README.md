# Can isolated storms reveal a persistent 1 km response depth?

**Rain-normalised soil moisture changes showed moderate year-to-year persistence. The evidence for a stable apparent depth was weaker and depended on event selection.** The existing M2 soil map did not reliably recover the observed spatial ranking. With 1 km MRMS rain, M2 improved station-level daily changes over M1, but the improvement did not extend to differences between pixels in the same 9 km tile.

[Design recorded before response scoring](PROTOCOL.md) · [Methods and reproduction](METHODS.md) · [Previous M2 transfer test](../m2_transfer/README.md)

![Rank persistence of signed responses and apparent depths, and error reductions for matched M1 and M2 windows](results/comparison.png)

## Rainfall and observations

We used the 23 non-Texas 36 km cells from the transfer test. Summer records cover June through September of 2021 to 2024. MRMS Pass 2 rainfall alone defined the event windows, with 5 to 30 mm over 6 to 24 h and at most 1 mm in each adjacent 24 h period. We required quality-controlled 5 cm ISMN readings from the same sensors at both endpoints.

- [Station records](results/stations.csv) reproduced 53,499 previous morning values from 136 sensor files at 98 stations.
- Of [1,543 station windows](results/screen.csv), [801 matched](results/counts.csv) at 92 stations and 73 pixels across SNOTEL, SCAN, SOILSCAPE and USCRN. These represent 703 distinct pixel windows. The samples are isolated in time at each site. Several sites may share a weather system.
- Median rainfall was 8.70 mm over a median duration of 12 h. Of 801 changes, 234 were negative and 63 were zero. The remaining 504 had median apparent depth 310 mm (interquartile range 143 to 1,059 mm). Near-zero increases give extreme depths.

We used signed gain $q=\Delta\theta/P$ for every matched response. Apparent depth $Z_{\mathrm{app}}=P/\Delta\theta$ exists only for positive changes. It combines storage, losses, timing and measurement effects. An observation at 5 cm does not measure the full profile water balance.

## Persistence at the same station

Take the annual median gain over at least three events per summer. Of 129 qualifying station-summers, 90 had positive median gain, with a median reciprocal of 350 mm. Compare consecutive years at identical stations. Intervals throughout are pointwise 95% intervals from 5,000 resamples of whole 36 km cells.

| Annual quantity | Pairs | Stations | Cells | Spearman ρ [95% interval] |
|---|---:|---:|---:|---:|
| Median signed gain | 47 | 31 | 15 | 0.544 [0.247, 0.754] |
| Reciprocal of positive median gain in both years | 29 | 21 | 14 | 0.233 [−0.192, 0.565] |
| Median event depth, at least three positive rises per year | 20 | 14 | 10 | 0.008 [−0.438, 0.401] |

The difference between the first two rows arises from which annual pairs remain. Taking reciprocals reverses both rankings, preserving their Spearman correlation on identical positive pairs. In the second row, depths differed by a median factor of 1.82. Just 55% were within a factor of two. On these 29 pairs the median error factor was 2.57 for M1 and 2.67 for M2. The same-station benchmark requires a prior measurement record.

[Annual persistence](results/persistence.csv) · [Median event depths](results/event_depths.csv) · [Depth errors](results/depth_errors.csv) · [Paired predictions](results/annual_predictions.csv)

Signed rank correlations were 0.459, 0.489 and 0.632 in successive transitions (12, 17 and 18 pairs). The pooled estimate ranged from 0.475 to 0.650 when [omitting one cell](results/omissions.csv). The depth correlation rose to 0.334 with broader rainfall limits and fell to 0.032 after shifting the final reading three hours later. The within-cell rank correlation for signed gain was 0.565 [−0.111, 1.000] across only nine cells. The pooled association alone cannot establish local spatial persistence.

## Does SoilGrids explain the depth?

We computed one summary per 1 km pixel. The pooled sample included 44 positive depth estimates across 19 cells. The within-cell comparison used 38 pixels across 13 cells with at least two pixels. The second column is a pooled Spearman correlation. The third correlates ranks centred within each 36 km cell.

| Predictor | Pooled ρ [95% interval] | Within-cell rank correlation [95% interval] |
|---|---:|---:|
| Water retention at 33 kPa | −0.140 [−0.396, 0.146] | −0.186 [−0.633, 0.181] |
| Clay | −0.113 [−0.336, 0.136] | 0.176 [−0.224, 0.560] |
| Sand | 0.025 [−0.261, 0.253] | −0.345 [−0.754, 0.011] |
| Bulk density | 0.093 [−0.204, 0.388] | −0.127 [−0.392, 0.220] |
| M2 depth | 0.089 [−0.191, 0.325] | −0.186 [−0.633, 0.181] |

[Full soil associations](results/associations.csv) include all 60 eligible signed-gain pixels. The correlation with inverse M2 depth was 0.002 [−0.245, 0.257]. M2 depth is monotone in retention within a cell. Under broader storm limits its within-cell depth correlation rose to 0.334 [0.042, 0.680]. This sensitivity limits the case for a fixed map.

## M1 and M2 after the PGMN fitting and validation periods

The following estimates use 2023 and 2024. M1 keeps the parent depth. M2 adjusts that depth with local water retention. Both use the same 1 km rain in the table. The pulse estimate is $P/Z$. The archived daily WBM includes loss, state bounds and the 36 km mean constraint. The two clocks use different observation windows. Compare methods within each row. RMSE is in m³/m³. Positive MSE reductions favour M2.

| Target | Windows | Cells | M1 RMSE | M2 RMSE | MSE reduction [95% interval] |
|---|---:|---:|---:|---:|---:|
| Event change by station | 443 | 23 | 0.07985 | 0.07693 | +7.2% [−7.2, +20.7] |
| Daily WBM change by station | 401 | 23 | 0.07687 | 0.07350 | +8.6% [+1.1, +16.4] |
| Event spatial differences | 71 | 18 | 0.04051 | 0.04129 | −3.9% [−23.3, +10.6] |
| Daily WBM spatial differences | 67 | 16 | 0.03275 | 0.03434 | −9.9% [−27.1, +2.2] |

Spatial errors remove each tile's mean change across reporting pixels on a shared clock. On the 67 daily windows, changing rainfall from 9 km to 1 km reduced spatial MSE by 11.3% [−0.8, +23.9] for M1 and 8.8% [+4.1, +17.0] for M2. Under 1 km rain, adding M2 improved the daily spatial score in only 6 of 16 cells. M2's weighted agreement with observed event gain order was 49.4% [33.1, 64.9] across 82 untied pairs. The spatial tests require at least two reporting pixels in a tile. Sparse coverage limits inference.

[Station errors](results/prediction.csv) · [Event spatial errors](results/spatial.csv) · [Daily spatial errors](results/daily_spatial.csv) · [Pair ordering](results/order.csv)

## Does a station's own history add information?

For 222 events at 42 stations in 16 cells, the preceding summer had at least three qualifying events. On this common sample, RMSE was 0.08035 for the M1 pulse, 0.07712 for M2 and 0.05751 for local rain multiplied by the previous station gain. The last reduced MSE by 44.4% [14.5, 66.5] relative to the M2 pulse.

An [additional control](results/controls.csv) used the previous summer's median gain across other 36 km cells, excluding the target cell. Its RMSE was 0.05641. The station's own history gave a −4.0% MSE reduction [−52.7, +23.8] relative to this control. A shared response magnitude could explain much of the apparent advantage over M2. These estimates cannot be compared directly with the full daily WBM.

## Quality checks and decision

Of [2,040 rainfall intervals](results/coverage.csv) per cell, 2,035 were direct, three used hourly sums and two used daily residuals. The [domain-wide daily comparison](results/daily_check.csv) found differences above 1 mm in 9,278 of 14,546,304 pixel-days, concentrated in 2021 and 2022. The [selected event check](results/event_check.csv) found four windows with discrepancies above 1 mm and two without full daily reference coverage. Excluding these six changed persistence from 0.544 to 0.542 for gain and from 0.233 to 0.229 for depth. Excluding the 14 windows touching reconstructed intervals gave 0.580 and 0.342, respectively. [Rainfall sensitivities](results/rain_persistence.csv) · [Independent numerical checks](results/audit.csv)

**Retain M1 with 1 km rainfall as the simpler reference for spatial recovery.** The station-level M2 improvement merits reporting. The evidence does not justify assigning a fixed soil-derived response depth to unsampled pixels. A useful next test would estimate one common rainfall response from earlier data, hold it fixed and evaluate spatial changes in new 36 km cells against both M1 and M2. Keep the station-history estimate as a diagnostic where local observations exist.
