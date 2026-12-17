# Design of the 108 km to 36 km recovery test

This is the scale experiment proposed in [recommendation 2](../pilot/DIAGNOSIS.md).
We pool nine equal-area SMAP cells to a known mean and withhold the fine map.
The question is whether HLS NDVI can recover **which cells are wetter, and by how much**.
This is a test against withheld SMAP structure, not a comparison with independent ground truth.

## Split and input data

Four non-overlapping 3 by 3 blocks were chosen for complete morning moisture coverage, HLS tile coverage and proximity to the first pilot. Indices are one-based upper-left row and column on the 406 by 964 EASE2 grid (EPSG:6933). Native spacing is 36,032.22 m. A pooled cell spans 108,096.66 m.

| Block | Row | Column | Donors for primary prediction | Nearby donor for sensitivity |
|---|---:|---:|---|---|
| TX_W | 99 | 213 | ES_W, ES_E | TX_E |
| TX_E | 99 | 216 | ES_W, ES_E | TX_W |
| ES_W | 67 | 466 | TX_W, TX_E | ES_E |
| ES_E | 69 | 469 | TX_W, TX_E | ES_W |

- Fit on 2022 and 2023. Evaluate only on 2024. No test-year SM contrasts enter model fitting or selection.
- Verify each native pixel against the original SMAP AM archive. Pool the nine PGMN-series values to supply a daily parent, including warm-up. The reference mask distinguishes nine retrievals, a mixture and nine fills. The primary fit and score for the spatial model use only days with nine retrievals. The other subsets quantify consistency with a gap-filled product.
- For each tile and month, select the least-cloudy available scene in days 1 to 15 and again in the rest of the month from NASA HLS-VI v2, L30 and S30 combined. Resolve overlaps by maximum tile margin at each nested 1 km centre. Assign 30 m pixel centres in the equal-area grid. Exclude fill, low-six-bit Fmask flags, high aerosol and out-of-range NDVI. Require at least 50% clear samples in a 1 km pixel and a positive mean.
- Fix the land mask using at least four accepted acquisitions over the fit period only. Interpolate each retained pixel at actual acquisition dates, extend endpoints and average the daily values within each 36 km cell. Training and warm-up exclude all 2024 imagery. Within 2024 interpolation is retrospective. This is a reconstruction, not an operational forecast.

## Comparators and proposed predictor

Let $S_{bt}$ be the known parent mean and $Y_{bit}$ the withheld moisture at child $i$. Each map has nine estimates. The target contrast is $y_{bit}=Y_{bit}-S_{bt}$. The uniform comparator predicts zero contrast. The original comparator fits the repository's weighted temporal relationship **at 108 km** to the previous two years of each parent. We use the same profile optimiser, regional presets and corrected VI difference indexing as in the first pilot. The solver sees no 36 km moisture values. The proportional comparator uses the repository's NDVI-proportional allocation.

**Primary spatial model.** Calculate $x_{bit}=V_{bit}-\bar V_{bt}$ from the nine HLS means. Average this contrast over all 730 calibration days to get $z_{bi}$. Predict

$$
\widehat Y_{bit}=S_{bt}+\beta_s z_{bi}+\beta_d (x_{bit}-z_{bi}).
$$

The first term after the parent represents persistent vegetation differences. The second allows the pattern to change with time. Estimate both slopes jointly from **the other region only**, on spatial deviations from observed donor parent means. Give the two donor parents equal weight and all their complete retrieval days equal weight within each. Use no intercept. For feature columns $X_j$ minimise

$$
E[(y-X\beta)^2]+0.25 \sum_j E[X_j^2]\beta_j^2.
$$

The fixed penalty shrinks an isolated slope to 80% of its ordinary least-squares value. It is a stabilising choice for a small pilot. No target-year optimisation is performed. The model avoids differencing daily NDVI and inverting a long temporal average.

Additional comparisons diagnose the source of skill.

| Output name | Information used |
|---|---|
| uniform | Known daily parent mean, replicated |
| original | Original iterative temporal inversion |
| proportional | Parent moisture times relative NDVI |
| spatial | Primary two-component cross-region model |
| static_vi | Cross-region fit to the persistent NDVI contrast alone |
| one_slope | Cross-region fit to current NDVI contrast alone |
| nearby | Same two-component model fitted on the other block in the target region |
| coarse_only | Same two-component model fitted on the contrast between the two regional 108 km means, using all calibration days. No 36 km moisture labels |
| local_history | Add the mean native 2022 and 2023 moisture contrast of each target cell. Diagnostic requiring local fine observations. Ineligible for a blind transfer claim |

All maps receive the same final projection onto the interval from zero to the parent-average grid porosity while preserving the input mean. Projection adds a common offset and clips, solving the offset by bisection. The original solver's internal updates are unchanged.

## Scoring

The primary unit is one fully observed 3 by 3 block on a single day in 2024. Compute MSE over the nine contrasts, average days within block, average blocks equally, then take a square root. Spatial skill is one minus the MSE ratio to uniform. A spatially uniform prediction has undefined spatial correlation. Report spatial correlations as medians across eligible block-days. A high temporal correlation with parent-driven levels alone is insufficient.

Compute temporal ubRMSE as the population standard deviation of the errors in each 36 km series on the same matched dates. Report its median over cells, the paired change, and the number improved. Also decompose spatial MSE exactly into the squared mean error per child and the time-varying remainder, using the same equal-block weighting.

**Decision rule.** Require spatial MSE below uniform and median temporal ubRMSE no higher than uniform on native days. Report transfer separately for each region and block, and distinguish a reduction relative to the original from a gain over uniform. Draw 5,000 paired replicates of the 366-day calendar using circular 30-day blocks, synchronised across locations (seed 20261217). Retain the native dates and reweight within each parent after sampling. Report percentile intervals and sensitivity to removing one block at a time. Intervals quantify date sensitivity for these blocks only. Four parents from two regions cannot establish generality or validate 1 km predictions.

### Secondary checks

- The `native_fresh` sensitivity keeps native days on which every child has a median distance to an accepted HLS acquisition of at most 16 days. Distances are measured over its retained 1 km support in either time direction. The primary comparison keeps all native days.
- The diagnostic spatial correlation of two average maps uses nine cells per block. Correlation of changing contrasts first subtracts each cell's mean contrast over the matched 2024 dates and then pools its residuals within block.
- With predicted departures $p$ and observed departures $y$, the skill score is $(2E[py]-E[p^2])/E[y^2]$. The ratio of RMS departures describes amplitude. The uncentred cosine $E[py]/\sqrt{E[p^2]E[y^2]}$ describes alignment. An estimate can align weakly with observations yet lose skill if it assigns too much contrast.
