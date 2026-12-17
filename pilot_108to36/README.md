# Can HLS NDVI recover the moisture pattern within a 108 km cell?

**Pilot result, 17 December 2026.** Fitting spatial contrasts directly reduced spatial RMSE by **39.7% relative to the original inversion** and **3.9% relative to assigning every cell the 108 km mean**. Three of four blocks improved over uniform allocation. Most of the aggregate gain came from Spain. A single spatial slope performed about as well as separate slopes for persistent and changing vegetation contrasts.

This test follows [recommendation 2 from the 1 km analysis](../pilot/DIAGNOSIS.md). We averaged each set of nine 36 km SMAP AM cells into a 108 km parent. We then reconstructed the nine values from the mean and HLS NDVI. The test measures recovery of SMAP spatial structure. The withheld cells also contribute to the input mean, so independent evidence at 1 km still requires ground validation.

![Spatial and temporal errors for all nine methods](results/comparison.png)

## Main comparison

We used four non-overlapping parents in Texas and Spain. The original MATLAB code fitted each parent's temporal relationship in 2022 and 2023. The proposed model fitted two slopes to **within-parent differences** in the other region during those years. One slope relates persistent NDVI differences to moisture. The other relates departures from that pattern to moisture. For prediction in Spain we trained on 487 fully observed Texas block-days. For Texas we trained on 502 Spanish block-days. No fine-resolution moisture from the target region entered this fit.

The primary test used 551 block-days in 2024 with all nine AM retrievals present, giving 4,959 matched cell-days. We averaged spatial MSE within each parent and weighted the four parents equally before taking the square root. Temporal ubRMSE is the median over 36 cell time series. Error units are m³/m³. Positive skill means a reduction in spatial MSE relative to uniform allocation.

| Prediction | Spatial RMSE | Spatial skill | Temporal ubRMSE | Cells with lower ubRMSE than uniform |
|---|---:|---:|---:|---:|
| Uniform parent | 0.024715 | 0.0% | 0.017784 | Reference |
| Original temporal inversion | 0.039389 | −154.0% | 0.026689 | 2/36 |
| **Spatial transfer, two slopes** | **0.023745** | **7.7%** | **0.016938** | **25/36** |
| Spatial transfer, one slope | 0.023632 | 8.6% | 0.017183 | 24/36 |
| Proportional to NDVI | 0.023703 | 8.0% | 0.017382 | 20/36 |
| Persistent NDVI alone | 0.024279 | 3.5% | 0.017784 | 0/36 |
| Prior local SM pattern, diagnostic only | 0.019091 | 40.3% | 0.017784 | 0/36 |

The two-slope model passed the two point-estimate criteria of lower spatial MSE and no increase in median temporal ubRMSE. With 5,000 paired 30-day calendar resamples, the 95% interval for spatial RMSE reduction was **30.9% to 48.7%** versus the original and **2.5% to 5.8%** versus uniform. The change in median temporal ubRMSE from uniform was −0.000846 with an interval of **−0.001103 to +0.000468**. Temporal improvement remains uncertain. These intervals describe date sensitivity conditional on four blocks and fixed models.

The single-slope model had the smallest aggregate spatial RMSE among the blind methods. Its difference from the two-slope model was −0.000113 m³/m³ (95% interval −0.000260 to +0.000040). The evidence does not resolve a benefit from adding a second slope. Proportional allocation also appeared competitive in the aggregate, but its spatial MSE increased by about 44% in each eastern block.

## Where did the gain occur?

| Parent | Observed days | Uniform RMSE | Original RMSE | Two-slope RMSE | Two-slope spatial skill |
|---|---:|---:|---:|---:|---:|
| Texas, west | 110 | 0.019991 | 0.026761 | 0.019117 | +8.5% |
| Texas, east | 156 | 0.019720 | 0.027968 | 0.020471 | −7.8% |
| Spain, west | 142 | 0.035873 | 0.056371 | 0.033781 | +11.3% |
| Spain, east | 143 | 0.019184 | 0.039115 | 0.018154 | +10.4% |

Spatial skill was 11.1% in Spain (95% interval 6.9% to 17.4%) and 0.5% in Texas (−3.2% to 4.1%). Omitting one parent from scoring at a time gave aggregate skill from 3.7% to 10.6%. The fitted parameters stayed fixed in this sensitivity test.

![Mean observed and estimated spatial departures in each parent](results/patterns.png)

### Why did the methods differ?

1. **The original inversion exaggerated local departures.** Its fitted temporal R² ranged from 0.63 to 0.85. Its spatial departures had 1.62 times the observed RMS amplitude. All four blocks lost skill. The original kernel produced no out-of-range values in these runs. Clipping cannot explain the difference.
2. **The spatial model damped the departures strongly.** Their RMS amplitude was only 0.20 times the observed amplitude. The median daily spatial correlation changed little from 0.383 to 0.386. A large part of the RMSE advantage over the inversion came from reducing the magnitude of misplaced contrasts. The skill gain over uniform was 7.7% overall and 3.5% after removing the time-mean contrast of each child.
3. **Persistent moisture differences were repeatable, but their relationship with NDVI varied.** Correlations between the 2022 and 2023 pooled moisture pattern and the 2024 pattern ranged from 0.918 to 0.989 across the four blocks. In eastern Texas the correlation between the earlier NDVI pattern and 2024 mean moisture contrasts was −0.241. The positive slope learned in Spain was poorly matched to that block. These correlations use just nine cells each. Recurrent SMAP retrieval biases could also contribute to the apparent persistence.
4. **The calibration scale matters.** Estimating slopes solely from the two regional 108 km means was unstable. The persistent slope in Spain reached 3.92 per unit NDVI and the overall RMSE reached 0.0948. A single pair of coarse locations gives little information about spatial variability. The historical SM diagnostic requires prior fine observations and is unavailable at an unobserved target resolution.

## Coverage and sensitivity

| 2024 subset | Block-days | Uniform RMSE | Original RMSE | Two-slope RMSE | Spatial skill |
|---|---:|---:|---:|---:|---:|
| Nine retrievals | 551 | 0.024715 | 0.039389 | 0.023745 | 7.7% |
| Nine retrievals with recent HLS | 461 | 0.024299 | 0.040001 | 0.023322 | 7.9% |
| Mixed retrievals and fills | 211 | 0.032263 | 0.048126 | 0.031351 | 5.6% |
| Nine PGMN fills | 702 | 0.029553 | 0.044578 | 0.028824 | 4.9% |
| All days | 1,464 | 0.028186 | 0.043156 | 0.027323 | 6.0% |

The recent-HLS row is a subset of the first row. It requires a median distance to an accepted HLS scene of at most 16 days in every 36 km cell. The mixed and filled comparisons measure agreement with the PGMN product. On mixed days the two-slope temporal ubRMSE slightly exceeded uniform (0.02437 versus 0.02421). The analysis used 792 HLS scenes across 11 tiles, with retrospective temporal interpolation. Nine retained 1 km pixels in western Spain lacked a valid 2024 observation and used the last accepted value.

## Research decision

Use the **single spatial slope** as the simpler reference for a larger spatial holdout test. Keep the two-slope and uniform comparators. Evaluate more independent parents and years before selecting a regional rule. Prioritise independent predictors of persistent differences, then test whether event-sensitive predictors improve the changing component. Reassess against dense station networks before drawing conclusions at 1 km. The current experiment does not establish transfer from 36 km to 1 km.

## Reproducibility and checks

[Experiment design](DESIGN.md) · [Run instructions and data sources](REPRODUCE.md) · [Complete scores](results/scores.csv) · [Paired intervals](results/uncertainty.csv) · [Signal diagnostics](results/diagnostics.csv)

[Original parameters](results/inversion.csv) · [Spatial slopes](results/slopes.csv) · [Closure and bounds](results/checks.csv) · [SMAP coverage](results/support.csv) · [HLS support](results/hls_support.csv) · [Scene list](results/acquisitions.csv)

All native values matched the original AM archive. Removing target-block training labels and masking 2024 donor NDVI left blind estimates unchanged. The maximum parent mean discrepancy in the double-precision predictions was below 2 × 10⁻¹⁶ m³/m³. All 48 GeoTIFF files passed date, projection and value checks at storage precision. Daily arrays, imagery and rasters remain outside this repository.
