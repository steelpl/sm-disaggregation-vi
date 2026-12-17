# What transfers from 36 km recovery to 1 km station validation?

**17 December 2026.** Soil, terrain, land cover and antecedent rain recovered part of the spatial pattern of morning SMAP retrievals. They reduced spatial MSE by **11.37%** in the broad sample. At the three sites with dense station coverage, soil, elevation and rain reduced spatial MSE by **2.12%**. The latter gain was almost entirely between 9 km areas. The evidence supports further work on spatial contrasts at intermediate scales. It does not establish spatial skill at 1 km.

![Matched spatial skill for the three tests](results/transfer.png)

This follow-up to the [first 108 km experiment](../pilot_108to36/README.md) uses three distinct samples. Each comparator receives the observed parent mean. Positive skill means lower spatial mean squared error than copying that mean into every child. All RMSE values are in m³/m³. No station observations entered training.

## 1. Broad 108 km to 36 km test

We screened a non-overlapping lattice for complete native morning retrievals and environmental coverage. The 2,949 eligible parent cells supplied **714,156 fully observed block-days**, or 6,427,404 child observations, in 2023 and 2024. We trained on 2020 to 2022, excluding the evaluation region and any training block within 500 km of a held-out centre. All estimates below weight regions equally, then blocks equally within region. The MSE ratios use the aggregated errors.

| Predictor | Spatial RMSE | MSE reduction | 95% spatial resampling interval | Improved blocks |
|---|---:|---:|---:|---:|
| Uniform allocation | 0.02269 | Reference | | |
| Soil properties | 0.02251 | 1.60% | 0.68 to 2.51% | 1,478 |
| Elevation and relief | 0.02264 | 0.44% | −0.11 to 0.94% | 1,620 |
| Land cover | 0.02233 | 3.19% | 1.90 to 4.45% | 1,159 |
| All static predictors | 0.02213 | 4.84% | 3.27 to 6.36% | 1,764 |
| Antecedent rain | 0.02194 | 6.50% | 5.90 to 7.03% | 2,650 |
| **Static predictors + rain** | **0.02136** | **11.37%** | **9.84 to 12.80%** | **2,353** |
| Rain from 30 days earlier | 0.02306 | −3.28% | −3.74 to −2.78% | 328 |

- **Repeatability.** For each parent, we compared the nine mean moisture contrasts in 2020 to 2022 with those in 2023 and 2024. Median spatial correlation was 0.980, with an interquartile range of 0.931 to 0.994. Prior local SMAP contrasts reduced MSE by 37.0% when made available as a diagnostic. This requires earlier observations at the target resolution. Persistent retrieval bias or shared ancillary data can also create repeatability.
- **Rain timing.** Adding rain reduced MSE by 6.86% relative to the static model. Among 1,659 blocks with at least ten days in each weather class, this gain was 15.82% when any child received at least 5 mm on the preceding UTC day and 5.33% otherwise. Moving the rain inputs back 30 days eliminated most of the added skill.
- **Stability.** The combined reduction relative to uniform was 12.14% in 2023 and 10.61% in 2024. Across the six geographic groups it ranged from 6.21% to 17.05%. The reconstructed contrasts still had just 31% of the observed RMS amplitude. The improvement in RMSE was 5.86%.
- **Coverage.** The sample favours locations with frequent successful retrievals. One geographic group accounts for 1,776 of the 2,949 blocks. Weighting every block equally yielded an MSE reduction of 11.66%. These observations do not represent all land surfaces.

![Distribution of eligible 108 km parents and their held-out spatial skill](results/coverage.png)

## 2. Did the single NDVI slope transfer to new blocks?

We added one block each in North America, central Europe, South America, southern Africa and Australia. All five were excluded from the broad lattice. The HLS slopes were fitted on the earlier Texas and Spain pilot blocks in 2022, excluding the relevant region. We used **1,597 fully observed block-days** from 2023 and 2024. The land and rain components were trained on far more locations than the optical slope. This comparison tests these fitted models and their combinations.

| Method | 2023 and 2024 RMSE | 2023 and 2024 MSE reduction | 2024 RMSE |
|---|---:|---:|---:|
| Uniform | 0.03237 | Reference | 0.03315 |
| Original temporal inversion | | | 0.05917 |
| Single NDVI slope | 0.03345 | −6.79% | 0.03380 |
| Static predictors | 0.03029 | 12.46% | 0.03117 |
| Rain | 0.03167 | 4.25% | 0.03251 |
| **Static predictors + rain** | **0.02955** | **16.66%** | **0.03052** |
| Static predictors + rain + NDVI | 0.03080 | 9.45% | 0.03133 |
| NDVI fitted to remaining errors | 0.03054 | 10.98% | 0.03115 |

The previous four-block pilot gave 8.6% skill for the single slope. That result did not carry over to the new blocks. The static and rainfall model improved four of the five blocks, with a 2.48% MSE increase in the Australian block. Removing one site at a time left 12.95% to 18.24% aggregate skill. Adding NDVI worsened aggregate spatial MSE on each of those five omissions. A secondary test that fitted NDVI to the residuals also fell short of the static and rainfall model. We have not ruled out other optical predictors or regionally varying relationships.

On the matched 791 block-days in 2024, the static and rainfall model reduced RMSE by **48.42%** relative to the original MATLAB inversion and MSE by **15.23%** relative to uniform. The original used the preceding year for fitting and warm-up. Its training R² ranged from 0.886 to 0.989.

## 3. Does the gain survive independent station validation?

The [original 1 km pilot](../pilot/README.md) provided the same 15,604 station-day pairs at 53 ISMN stations. We predicted fields without station data. We then averaged stations sharing a 1 km cell and evaluated spatial departures on the sampled pixels each day. The three parent cells receive equal weight. The fine-scale static component uses soil properties and elevation at 9 km. Daily rain retains its native 0.1° support. The NDVI coefficient for this test comes from a geographically separate South American block in 2021.

| Method | Spatial RMSE | All dates, spatial skill | Native parent dates, spatial skill |
|---|---:|---:|---:|
| Uniform | 0.06756 | Reference | Reference |
| Original inversion | 0.08436 | −55.92% | −54.42% |
| Single NDVI slope | 0.06865 | −3.24% | −3.23% |
| Soil + elevation | 0.06684 | 2.12% | 2.10% |
| Rain | 0.06755 | 0.03% | −0.08% |
| **Soil + elevation + rain** | **0.06684** | **2.12%** | **1.99%** |
| Soil + elevation + rain + NDVI | 0.06798 | −1.25% | −1.39% |

The 95% calendar resampling interval for soil, elevation and rain was 1.82% to 2.50%, conditional on the three observed parents. Median temporal ubRMSE changed from 0.04412 to 0.04377 in Texas and from 0.04584 to 0.04577 in Spain. On native parent dates alone it rose slightly in Texas, from 0.03075 to 0.03079. Spatial improvement and temporal improvement therefore need separate checks.

**Resolution check.** We removed the sampled mean within each 9 km area containing at least two distinct 1 km pixels. Soil and elevation then had zero skill by construction. Adding rain produced −0.29% to +0.47% skill across the three parent cells. The full model including NDVI lost skill in all three. A secondary Spanish replay using a positive slope learned in Texas changed the two NDVI-only spatial scores to +1.05% and −0.20%. The direction of the optical effect is sensitive to the donor region.

## Research decision

Retain the static and rainfall model as the 36 km benchmark. Its temporal and spatial components both contribute. Keep the single NDVI slope as a comparator. Before producing a 1 km data product, test genuinely sub-9 km soil, terrain and event-sensitive inputs against multiple stations inside the same 9 km area. Evaluate changes in spatial skill and temporal ubRMSE separately. The present 1 km maps are research outputs.

[Methods and reproduction](METHODS.md) · [Broad scores](results/regional_scores.csv) · [Spatial intervals](results/regional_intervals.csv) · [Matched weather](results/matched_weather.csv) · [Persistence](results/persistence.csv) · [HLS scores](results/hls_scores.csv) · [Site omissions](results/leave_one_site.csv) · [Station summary](results/ismn_summary.csv) · [Within 9 km](results/within_9km.csv) · [Station temporal scores](results/ismn_temporal.csv) · [Donor sensitivity](results/spain_donor.csv)
