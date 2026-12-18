# Do three years of HLS vegetation data predict local soil moisture bias?

**The joint correction increased spatial mean squared error by 19.27% at the three held-out networks.** Adding historical NDVI to the soil and terrain model alone increased error by 3.66%. The fitted corrections often placed additional moisture in the wrong pixels. A calibration based exclusively on other networks assigned a multiplier of zero to the joint correction in all three tests.

The [preceding experiment](../independent_recovery/README.md) found that past ground measurements could help at the same locations. Here the target is the persistent moisture difference across nominal 1 km pixels of a 36 km parent. We estimated that difference using gridded features without station records from the target network. [Methods, equations and reproduction](METHODS.md)

![Spatial skill of the single-source and combined models and the incremental contribution of NDVI](results/transfer.png)

## Evaluation at new locations

We evaluated the frozen June to September 2024 sample at 52 shallow ISMN stations, covering 44 nominal 1 km pixels in nine 36 km parents. These comprise six SNOTEL, two SOILSCAPE and one XMS-CAT parent. The test includes 5,145 pixel-days on 1,078 parent-days. We excluded the target network from all training years. REMEDHUS was evaluated separately at previously studied sites. The earlier findings on these sites informed the design, so this is an exploratory network holdout.

The reference uses a common WBM drying rate, a fixed 9 km soil and elevation pattern, a daily MSWEP pulse and the morning SMAP L3 mean with PGMN fills. We evaluated each added offset against that **same reference**. Positive values indicate lower spatial MSE. Each parent has equal weight. The last column uses only pairs within the same 9 km tile, with 16 distinct pairs in seven parents.

| Additional predictors | Spatial RMSE (m³/m³) | MSE reduction | 95% time-block interval | Within 9 km |
|---|---:|---:|---:|---:|
| None | 0.06135 | 0.00% | | 0.00% |
| Previous 9 km land variables | 0.06104 | +1.01% | −2.50% to +4.41% | 0.00% |
| SoilGrids alone | 0.06108 | +0.87% | +0.20% to +1.51% | +1.76% |
| Terrain alone | 0.06408 | −9.10% | −10.68% to −7.42% | −18.54% |
| Three years of NDVI alone | 0.06209 | −2.45% | −3.78% to −1.01% | +0.65% |
| Soil and terrain | 0.06580 | −15.06% | −18.30% to −12.68% | −25.25% |
| Soil, terrain and one year of NDVI | 0.06652 | −17.59% | −20.63% to −15.52% | −29.67% |
| Soil, terrain and three years of NDVI | 0.06700 | **−19.27%** | −24.26% to −15.08% | **−30.40%** |

- Compared with soil and terrain alone, the three-year model increased MSE by 3.66% (1.74% to 5.30%). Compared with the one-year model it increased MSE by 1.43% (−0.63% to +3.74%). All 44 test pixels met the support thresholds for both time windows.
- Soil alone helped in six of nine parents. SNOTEL improved by 4.20%, whereas SOILSCAPE and XMS-CAT deteriorated by 31.14% and 3.48%. Giving each network equal weight reversed the overall soil-only result to −3.44%. The time-block intervals capture variation across dates at these sites. They omit geographical uncertainty.
- For July through September, on the earlier 3,884 pixel-days, the new joint correction increased spatial MSE by 20.25%. The [previous 35.91% reduction](../independent_recovery/results/history.csv) required observations at the target pixels. Such a result can include persistent station and representativeness effects.

[Daily comparisons](results/scores.csv) · [Networks and exclusions](results/networks.csv) · [Parent scores](results/sites.csv) · [Time series](results/temporal.csv) · [Block lengths](results/blocks.csv)

## Why did error increase?

The joint model reduced error in only two parents and in none of the seven parents with within-tile comparisons. Its corrections correlated at **−0.216** with the spatial residuals that needed correction, falling to **−0.592** inside 9 km. The joint model's 19.27% loss decomposes into 11.815 percentage points from adverse alignment and 7.456 from the squared correction magnitude. Stronger regularization reduced the loss to 6.47%. Pooling three summers of donor labels still produced an 11.81% loss.

The squared time-mean component of pairwise error rose by 29.44%. Error in the time-varying component barely changed. The static correction also left daily-change skill essentially unchanged. Passing it through the WBM feedback loop gave the same overall score. A map can reduce the median absolute temporal bias at individual pixels while degrading simultaneous differences between pixels.

The combined model also deteriorated on native SMAP mornings (20.30%), PGMN-filled mornings (18.34%) and the earlier REMEDHUS sites (14.84%). Removing the wetness index reduced the loss to 14.10%. Varying its drainage buffer between 4 and 10 km made little difference.

[Direction and magnitude](results/alignment.csv) · [Persistent and changing errors](results/components.csv) · [Training splits](results/folds.csv) · [Fitted coefficients](results/coefficients.csv)

## Additional tests

After seeing the primary results, we fitted soil and vegetation separately and added only the within-tile NDVI component to the soil prediction. Within 9 km, MSE fell 2.43% overall, with a 3.78% reduction at SNOTEL and an 8.35% increase at SOILSCAPE. Parent-scale MSE increased by 0.87%. This test used the same sites and is hypothesis-generating.

Five SOILSCAPE station pairs shared nominal pixels and reported during both June and July to September 2024. In a separate paired diagnostic, applying a station's own June contrast reduced relative MSE by 9.35%. Applying its partner's June contrast increased MSE by 41.75%. Only one pair qualified for a comparison with the previous summer. Site effects may limit transfer even within one pixel. The sample is too small to distinguish sensor bias from genuine subpixel differences. [Replicate stations](results/replicates.csv)

**Decision.** Retain the common-rate reference for ungauged applications. Test the soil-only pattern and vegetation detail separately in more independent pixels with replicated sensors. Use entire withheld networks and assess both seasonal mean differences and their temporal departures. The present evidence does not support a general soil, terrain and NDVI correction.

## Data and checks

- We aggregated 540 monthly HLS NDVI scenes and 92 supplementary acquisitions with their matching masks. Additional swaths increased the number of supported grid pixels across the nine parents from 10,827 to 11,591 of 11,664. Every sampled pixel had at least 13 of 18 possible May to October observations. [HLS scenes](results/hls_manifest.csv) · [Partial-swath additions](results/supplement.csv) · [Feature coverage](results/feature_support.csv)
- SoilGrids 0 to 5 cm clay, sand and bulk density were paired with Copernicus GLO-30 elevation, relief, slope and topographic wetness. Sampling and hydrological conditioning are given in the [methods](METHODS.md). [Terrain checks](results/terrain_checks.csv)
- All feasible maps preserve the parent mean to within 4 × 10⁻¹⁵ m³/m³. One XMS-CAT parent-day exceeded the porosity bound and was excluded for all methods. Replacing target-network training labels did not change the fitted coefficients of the models checked. A cached rerun reproduced all 16 CSV files and the figure byte for byte. [Verification](results/checks.csv) · [Map constraints](results/conservation.csv)
