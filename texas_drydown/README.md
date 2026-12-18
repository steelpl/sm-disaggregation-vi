# Can PGMN and drydown filtering support 1 km soil moisture maps?

**Drying characteristics recurred at the same sites. The tested predictors did not recover those differences reliably at new sites.** Within one Texas SMAP cell, the correlation of pixel-level recession rates between 2021 and 2022 was 0.66. A model trained outside each test area increased the spatial mean squared error (MSE) of the recession rate by 15.0% compared with predicting zero contrast.

This pilot tests the conditions needed to extend [PGMN](https://github.com/steelpl/PGMN) and the bivariate recursive filter (BRF) of [Sinha et al. (2024)](https://doi.org/10.1029/2022WR034019) to subgrid predictions. It evaluates drydown signatures and their spatial predictability. A complete BRF transformation or a new 1 km product would require further work.

![Repeatability and prediction at unseen sites for three drydown quantities](results/spatial.png)

## Which differences recur?

We identified 24 common storm windows in 2021 and 2022 using MRMS precipitation. For each eligible station, we measured the initial moisture, the four-day decline and the exponential recession rate at 5 cm. The 38 contributing TxSON stations occupy 34 nominal 1 km cells. Of 576 station events, 443 passed the three-hourly recession fit criteria. Stations in the same cell share one vote.

| Quantity | Median spatial SD across storms | Pixels in both years | Between-year r (95% interval) | Within 9 km, between-year r |
|---|---:|---:|---:|---:|
| Initial moisture θ₀ (m³/m³) | 0.0701 | 28 | 0.804 (0.549 to 0.854) | 0.804 |
| Recession rate k (day⁻¹) | 0.1126 | 22 | 0.662 (0.158 to 0.790) | 0.531 |
| Four-day decline (m³/m³) | 0.0270 | 28 | 0.552 (0.153 to 0.688) | 0.450 |

The correlation compares the mean spatial departures in each year after removing each storm's mean. The local column uses 25, 19 and 25 pixels respectively. Intervals resample whole storms and condition on these sites. Two observations qualify the interpretation.

1. **Typical moisture matters.** Subtracting each station's 2020 median reduced the initial-moisture correlation from 0.814 to 0.428 on matched support. Persistent soil properties and instrument offsets can both contribute.
2. **Individual rates are uncertain.** The fitted asymptote reached a bound in 149 of 443 accepted curves. Daily and three-hourly log rates correlated at 0.948 across 442 jointly accepted fits using overlapping observations. Annual repeatability for k fell to 0.449 with daily sampling. The within-storm spatial correlations of θ₀ with k were −0.216 in 2021 and −0.185 in 2022. The second interval included zero.

[Sample counts](results/support.csv) · [Repeatability](results/repeatability.csv) · [Additional checks](results/repeat_checks.csv) · [Joint structure](results/joint.csv)

## Can a location without local observations be predicted?

Each 2022 prediction excludes its entire 9 km area from the 2021 fit. Soil texture, bulk density, elevation, relief and HLS NDVI form the land model. The combined model adds MRMS rainfall. Positive scores indicate a reduction in spatial MSE relative to assigning no spatial differences.

| Target | Land only | Land and rain (95% interval) | Land and rain within 9 km |
|---|---:|---:|---:|
| Initial moisture | +1.3% | +2.8% (−13.5% to +15.2%) | −6.0% |
| Recession rate | −10.6% | −15.0% (−22.2% to −8.1%) | −19.8% |
| Four-day decline | −1.9% | +0.6% (−15.1% to +13.5%) | −1.6% |

The combined rate model improved only one of eight eligible test storms. Within 9 km areas, reusing each pixel's own 2021 rate departure yielded +24.6% (−7.9% to +38.6%). That historical benchmark requires local observations. Four 9 km areas supported the local test. These results concern this predictor set, model and spatial sample.

[Transfer scores](results/transfer.csv) · [Alternate cutoffs, fit criteria and spatial splits](results/transfer_sensitivity.csv)

## Does the gap-filled parent preserve the drying signal?

Across 24 windows, 71 of 182 daily values were original SMAP retrievals and 111 were PGMN fills. We compared the merged series to a network mean based on the same set of observed cells throughout each event. This network mean samples part of the footprint. The following comparisons are retrospective.

| Measure | TxSON mean | SMAP with PGMN fills | Correlation | Windows |
|---|---:|---:|---:|---:|
| Initial moisture (m³/m³) | 0.2437 | 0.2707 | 0.764 | 24 |
| Four-day decline (m³/m³) | 0.0392 | 0.0650 | 0.656 | 24 |
| Recession rate (day⁻¹) | 0.1953 | 0.3023 | 0.436 | 15 |

Only nine 2021 and six 2022 windows passed both daily curve fits. The rate correlation changed to −0.498 when starting one day later. That estimate is sensitive to event timing and sample selection.

![Average drying and absolute daily change errors by data source transition](results/parent.png)

**Source transitions warrant attention.** In 21 storms with both types of daily pairs, mean absolute error in daily change increased from 0.0108 to 0.0293 m³/m³ when the source switched between retrieval and fill. The within-storm increase was 0.0185 (95% interval 0.0104 to 0.0278). The difference persisted at fixed observation times, with the first change excluded and under a second rainfall cutoff. The continuous water balance model (WBM) on the same dates showed a difference of −0.0005. These associations do not isolate a causal effect of gap filling.

[Parent scores](results/parent_scores.csv) · [Day pairs](results/steps.csv) · [Paired changes](results/step_pairs.csv) · [Clock comparisons](results/clock_model.csv) · [Source sensitivity](results/clock_switch.csv) · [Mean profiles](results/profiles.csv)

## A simple combination

As an additional check, start at the merged value and add the change in WBM since the start of the storm window. This retains the initial error and exactly inherits the WBM increments.

| RMSE (m³/m³), 24 windows | Merged | WBM | Merged start + WBM change |
|---|---:|---:|---:|
| Four-day decline | 0.0507 | 0.0266 | 0.0266 |
| Moisture on days 1 to 4 | 0.0424 | 0.0492 | 0.0459 |

This combination reduced MSE of four-day decline by 72.5% (49.5% to 85.3%). MSE of absolute moisture increased by 17.4% with a wide interval spanning zero. The improvement in decline comes entirely from WBM. Correcting the initial value remains important. This diagnostic changes the parent series and does not preserve its daily mean by design. [All endpoints](results/anchor.csv)

**Research decision.** Test the correction of initial moisture and recession dynamics at 36 km across independent networks first. For disaggregation, require an independent test of where the anomalies occur, in addition to any improvement in their joint distribution. Keep the current 1 km benchmark until that test succeeds.

[Protocol and reproduction](METHODS.md) · [Earlier Texas rainfall experiment](../texas_chelsa/README.md)
