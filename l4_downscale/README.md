# Can past SMAP L4 patterns improve 1 km soil moisture estimates?

**The three-summer L4 model with HLS drying rates reduced spatial MSE by 35.59% relative to the original vegetation inversion. It increased MSE by 0.15% relative to the common WBM.** The clearest test of fine detail is the difference between 1 km pixels inside the same 9 km cell. Here the new model increased MSE by 1.30% relative to a uniform field. These observations do not establish a transferable improvement at 1 km.

![ISMN spatial error reduction for alternative 9 km backgrounds and 1 km drying rates, with network summaries](results/validation.png)

## What was tested?

The [preceding 36 to 9 km experiment](../l4_recovery/README.md) showed strong persistence of the spatial pattern in SMAP L4 itself. Here **ISMN is the reference**. We used morning SMAP L3 with PGMN fills, the underlying water balance model (WBM), MSWEP rainfall, and the mean of the preceding three summers of L4 departures from the corresponding 36 km mean. The proposed model distributes that background to 1 km through local rainfall and HLS-derived deviations from the common drying rate. Each day's corrected residual enters the next prediction. All 16 tile means are preserved within each 36 km parent. [Equations, inputs and reproduction](METHODS.md)

Our main test covers June to September 2024 at 52 ISMN stations in 44 nominal 1 km pixels. The nine 36 km parents comprise six SNOTEL, two SOILSCAPE and one XMS-CAT parent. Each supplied at least three reporting pixels on eligible days. There were 1,078 parent-days and 5,145 pixel-days. The within-tile test has 16 distinct pairs in seven parents, covering 1,023 tile-days. Earlier experiments informed the design at these sites. Two REMEDHUS parents and one Texas parent are reported separately. [Sample support](results/support.csv)

## Results at the nine main parents

All RMSEs are in m³/m³. Positive skill means lower MSE than copying the 36 km value into every pixel. We averaged daily losses within each parent and gave each parent equal weight. Spatial RMSE removes the daily mean error over the sampled pixels. Absolute RMSE includes it.

| Method | Spatial RMSE | Spatial skill | Within 9 km skill | Absolute RMSE |
|---|---:|---:|---:|---:|
| Uniform parent | 0.061970 | 0.00% | 0.00% | 0.090519 |
| Original MATLAB VI inversion | 0.076498 | −52.38% | −29.16% | 0.103139 |
| Common WBM | 0.061346 | +2.00% | −0.01% | 0.090831 |
| Regional rainfall memory | 0.061237 | +2.35% | +0.91% | 0.090930 |
| Previous scale separation | 0.061551 | +1.35% | +0.65% | 0.091529 |
| 2023 L4 + rain | 0.060380 | +5.07% | −0.01% | 0.093567 |
| 2021 to 2023 L4 + rain | 0.060587 | +4.41% | −0.01% | 0.093578 |
| 2023 L4 + rain + VI rate | 0.061134 | +2.68% | −1.30% | 0.094582 |
| **2021 to 2023 L4 + rain + VI rate** | **0.061392** | **+1.86%** | **−1.30%** | **0.094588** |

**How robust is the result?** The full model improved on uniform allocation in four of nine parents and inside tiles in one of seven. Its spatial skill was +1.86% (95% paired 30-day interval −2.63% to +5.63%). The interval from resampling whole parents was −16.01% to +15.56%. Giving each network equal weight changed the estimate to −3.93%. The absolute MSE increased 9.19%. The mean per-pixel temporal correlation changed from 0.394 to 0.397 and unbiased RMSE from 0.06066 to 0.06047. [Scores](results/scores.csv) · [Paired comparisons](results/comparisons.csv) · [Time series](results/temporal.csv)

### Which step changed skill?

1. **L4 history.** The three-summer background alone gave +4.43% and the rain term brought this to +4.41%. Extending one summer to three increased spatial MSE by 0.69% for the rain model and 0.84% with the VI rate. The previous summer and three-year patterns were highly similar. At the nine main parents their spatial correlations ranged from 0.938 to 0.999, partly because one summer is shared. [Pattern statistics](results/pattern.csv)
2. **Local drying.** Relative to the identical three-summer model with rain, adding the VI rate raised spatial MSE by 2.67% (30-day interval 1.64% to 3.86%). Removing residual memory yielded +4.37% skill versus uniform. Weakening the rate coefficients to one quarter yielded +3.95%. Time-varying redistribution remains difficult. Within-tile daily-change MSE increased by 0.45% in the full model.
3. **True fine detail.** Within 9 km, the full model gave −1.30% skill (30-day interval −3.16% to −0.16%, parent interval −5.22% to +0.31%). Its contrasts had only 4.77% of the observed amplitude and a normalized cross moment of −0.112. Restricting observations to pixels with a clear HLS acquisition in the preceding 15 days still gave −1.02%. At most sites the historical L4 offset cancels from these within-tile differences. Its only influence here is through active physical bounds. [Error decomposition](results/diagnostics.csv) · [Subsets](results/subsets.csv)

## Why report the locations separately?

The full model's spatial skill ranged from +5.52% at SNOTEL to −26.45% at SOILSCAPE and −9.95% at XMS-CAT. XMS-CAT lacked repeated pixels inside a single 9 km cell. The repeat test in REMEDHUS gave +15.15% across 36 km but −9.18% within tiles. [All parents and networks](results/geography.csv)

**Texas in 2022** used L4 from 2019 through 2021. The 29 active 1 km pixels supplied 3,234 pixel-days and 111 distinct within-tile pairs. The full model achieved +1.55% within 9 km and −67.36% across the parent. Earlier Texas measurements informed the transferred rate and wetting fits. This is a temporal check at one known parent.

The Texas historical pattern alone reproduced 86% of the observed spatial amplitude but had alignment of only 0.045. This explains most of the loss. Replacing it with the older soil and elevation field while keeping the rate gave +1.16% across the parent. After inspecting the Texas result, we tested whether clustered observations explained it. Giving each of seven occupied tiles equal weight yielded −110.95% for the full model. Removing one occupied tile at a time gave −230.90% to −26.18% with equal pixel weights. Point representativeness and persistent local station effects remain possible explanations. [Weighting](results/weighting.csv) · [Deletion check](results/tile_sensitivity.csv)

## Decision

Retain the common WBM and the regional rainfall model as benchmarks. The evidence does not support applying the full L4 offset or the Texas VI drying relationship everywhere. The next test should estimate how strongly to weight the L4 background from separate regions and assess local drying with repeated sensors in more 9 km cells. Track absolute error, simultaneous spatial contrasts and changes on successive days separately.

**Reproducibility.** We checked 1,463 feasible parent-days per common method, with maximum absolute mean errors below 7 × 10⁻¹⁵ before raster export. An independent pairwise calculation reproduced every group RMSE checked within 5 × 10⁻¹³. We repeated the MATLAB inversion, vegetation feature construction, simulations, scoring, verification, raster export and sampling checks from cached inputs. All 18 CSV files in the results directory had identical hashes after the repeat. The 36 verified GeoTIFFs and intermediate arrays remain on the data host. [Checks](results/checks.csv) · [Conservation](results/conservation.csv) · [Raster checks](results/rasters.csv)
