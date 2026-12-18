# Can local vegetation refine the WBM drydown at 1 km?

**The model reduced spatial mean squared error (MSE) by 2.55% in Texas and increased it by 2.37% when transferred to Spain.** Its Texas gain fell to 0.53% within 9 km areas, with an interval spanning zero. The model reproduced the daily 36 km mean in all three parents. Evidence that it identifies the faster-drying 1 km pixels remains weak.

We used the daily water balance model (WBM) underlying [PGMN](https://github.com/steelpl/PGMN) to represent the common drying signal. The previous year's HLS NDVI, its trailing mean and the most recent clear observation determine a local decay rate and moisture offset. Each day the model predicts 1,296 values, adjusts them to the AM SMAP L3 mean with PGMN fills and feeds the corrected local deviations into the next day. The [equations and reproduction steps](METHODS.md) detail the separate tests of each component.

![Spatial skill of WBM with local NDVI correction at two scales](results/validation.png)

## Validation on 53 ISMN stations

We used 15,604 station-days in 49 sampled 1 km cells. In Texas, each prediction excludes its 9 km area from the 2021 calibration and uses observations from 2022 for evaluation. For both Spanish cells, the coefficients came entirely from Texas in 2021. The evaluation year in Spain was 2024. These locations have appeared in earlier experiments, so this study is exploratory.

The baseline assigns the same parent value to every pixel. Positive values denote a reduction in spatial MSE. Intervals use 5,000 paired resamples of 30-day blocks at the observed locations. The three-parent summary averages MSEs before computing the ratio.

| Evaluation | Sampled pixels | Parent RMSE → model RMSE (m³/m³) | Across 36 km, 95% interval | Within 9 km, 95% interval |
|---|---:|---:|---:|---:|
| Texas | 32 | 0.04772 → 0.04711 | +2.55% (+1.30 to +3.56) | +0.53% (−0.79 to +1.70) |
| Spain, north | 13 | 0.07847 → 0.07870 | −0.58% (−1.28 to −0.02) | +1.45% (+0.004 to +2.96) |
| Spain, south | 4 | 0.07252 → 0.07412 | −4.46% (−7.65 to −1.18) | −10.56% (−16.42 to −5.67) |
| Three parents | 49 | 0.06756 → 0.06808 | **−1.55%** (−3.06 to −0.11) | **−5.46%** (−9.08 to −2.46) |

The combined model reduced spatial MSE by 34.87% compared with the [original HLS inversion](../pilot/README.md). The original inversion itself lost 55.92% relative to uniform allocation. For the spatial pattern of daily changes, the combined model gained only 0.014% (−0.046 to +0.091%) relative to uniform changes. Temporal ubRMSE fell at 27 of 53 stations. In Texas its median rose from 0.04412 to 0.04435 m³/m³.

[Scores](results/skill.csv) · [Paired comparisons](results/paired.csv) · [Station statistics](results/temporal.csv) · [Support](results/support.csv) · [Observation and fill dates](results/by_source.csv)

## What does the loop add?

| Method | Texas | Spain, two parents | All three parents |
|---|---:|---:|---:|
| Previous-year NDVI only | +3.14% | −1.20% | −0.48% |
| Previous-year and latest NDVI | +2.78% | −2.54% | −1.65% |
| Previous-year and smoothed NDVI | +2.51% | −2.23% | −1.45% |
| Offset only, refitted | +1.51% | −1.00% | −0.58% |
| Rate only, refitted | +2.36% | −2.19% | −1.44% |
| Joint model, reset each morning | +0.71% | −0.28% | −0.11% |
| Joint model, carry uncorrected deviations | +2.55% | −2.43% | −1.60% |
| Joint model, carry corrected deviations | +2.55% | −2.37% | −1.55% |

**Memory and feedback had different effects.** Relative to resetting each morning, retaining the corrected state reduced MSE by 1.85% in Texas and increased it by 2.08% in Spain. Relative to carrying the uncorrected state, feedback reduced MSE by only 0.054% across parents. A common additive shift disappears when spatial differences are taken. It can affect the next day's pattern through differences in decay rates or through moisture bounds. Those effects were small here.

![Texas model fields at a representative rate of drying](results/fields.png)

The illustration uses a single fit to all Texas training sites. Each held-out map used for validation also obeys the mean constraint. Predictions sampled from separate folds are kept separate from the complete maps. [Map checks](results/conservation.csv)

## Can the model locate faster drying?

For 10 [Texas storm windows](../texas_drydown/README.md) in 2022 we matched both endpoints at 188 pixel-events. The observed effective rate was the logarithm of the ratio of starting moisture to day-four moisture divided by four. The model's mean local rate correlated at **0.030** with its observed spatial departures. Its root mean squared spatial variation reached only **3.5%** of the observed value. Four-day decline skill was +0.03% (−0.72 to +0.61%). The fitted offset alone correlated at −0.022 with the initial moisture departures. Unresolved rainfall, point sampling and sensor offsets can all affect these comparisons. [Storm diagnostics](results/storms.csv)

## Does regional fitting help?

A follow-up used 4,339 pixel-days from 13 northern Spanish pixels in 2023. Holding out each northern target area gave −0.71% (−2.59 to +1.33%) in 2024. Transfer to the southern parent gave +3.42% (−2.00 to +8.94%). The southern within-area estimate of +12.60% comes from a single pair of pixels. This sensitivity test cannot establish a regional advantage. [Regional results](results/regional.csv)

**Decision.** Retain the mean constraint and WBM as controls. Keep uniform allocation and the [previous rainfall and soil model](../fine_recovery/README.md) as benchmarks. Test a persistent offset model separately from a dynamic rate model on new, densely sampled parent cells. Evaluate the latter on within-area storm contrasts and first differences before adopting finer gridded estimates. The [36 km drydown experiment](../brf36/README.md) provides the complementary test of the common signal.
