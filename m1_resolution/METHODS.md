# Estimating the scale of spatial information in M1

[Protocol](PROTOCOL.md) · [Transfer data](../m2_transfer/METHODS.md) · [Original Texas experiment](../texas_m1/METHODS.md) · [Earlier coefficient test](../common_alpha/METHODS.md)

## One field at four resolutions

[maps.py](maps.py) reads the unmodified `m1` state from the external transfer archive. The daily water balance used 1 km MRMS MultiSensor Pass 2 precipitation ending at 11 UTC, the parent PGMN loss parameters and depth, and a bounded shift to the morning PGMN-filled SMAP mean. The nominal 1 km equal-area pixels are approximately 1,001 m across in EPSG 6933. On this grid, an aligned $s$ km output cell receives the arithmetic mean of all $s^2$ M1 pixels for $s=1,3,9,36$. There is no new model integration, precipitation aggregation, soil correction or amplitude fit. All 1,296 pixels contribute to the 36 km mean.

The [coverage table](results/coverage.csv) shows the number of valid maps. Exclude previously flagged infeasible parent days and their 30-day recovery periods. Use June to September 2023 and 2024, after the PGMN calibration and validation periods. Candidate parents were previously selected for archived physics and proximity of stations within a 9 km tile. This selection favours dense or clustered locations. The observations have been used in previous research and no station data are used to calibrate the present outputs.

For each non-Texas parent `maps_{cell}_private.npz` stores 244 dates, a validity mask and `km1`, `km3`, `km9` and `km36` in m³/m³ with 1,296, 144, 16 and one value per date, respectively. Arrays are in row-major order with missing rows marked NaN. The Texas file contains the 122 dates of summer 2022. Its source is the Texas `fields11` archive, on the same 11 UTC rainfall clock.

## ISMN and nested contrasts

Use previously quality-controlled 5 cm ISMN observations at the morning overpass time, with flag G, values in [0,1] and original sensor averaging. [scores.py](scores.py) averages stations at a common 1 km pixel before averaging the sampled 1 km pixels in a child. The model represents a full area. A station or a small group of stations approximates the observation for that area. [Sampling counts](results/sampling.csv) quantify this limitation.

For one parent block of width $B$ and child width $s$, keep days with two or more reporting children. Require at least 60 such days in a block-summer. For child $j$ on each retained day form $X_j$ from the model by removing the mean over reporting children, and likewise $Y_j$ from the observations. The coarse estimate has a zero centred contrast. All compared estimates use exactly the same observed children for that step.

$$
r=\frac{E[XY]}{\sqrt{E[X^2]E[Y^2]}},\qquad
S=1-\frac{E[(X-Y)^2]}{E[Y^2]}=\frac{2E[XY]-E[X^2]}{E[Y^2]}.
$$

Here $E$ averages over reporting children, days, blocks in each 36 km parent-summer, summers per parent and lastly parents, with equal weights at each step. The correlation pools centred products with those weights. It is distinct from the average of daily Pearson correlations, which would reduce to signs on two-child days. A positive association can coexist with a negative skill if the model power exceeds twice the cross product. The reported skill is a fraction. RMSE is calculated after pooling squared errors.

For `change`, difference consecutive valid mornings at the same station before averaging. Include the preceding 31 May when valid. For `anomaly`, require at least 60 matches in the previous summer. Subtract the station's mean departure from the simultaneous parent plus the complete reference parent mean. For each model use its reference on the same full feasible calendar for all pixels. This follows the earlier transfer study. The separate Texas check uses levels only.

## Tests and uncertainty

[inference.py](inference.py) calculates a cross product and MSE reduction in absolute units for each 36 km parent. The two one-sided tests use respectively $E[XY]$ and $E[Y^2]-E[(X-Y)^2]$ as statistics. For each, enumerate all $2^n$ sign assignments to the $n$ parent contributions. Count assignments at least as positive as the observed sum. These tests are exact under a joint null invariant to independent sign flips, which requires symmetry and independence across test clusters. They are not distribution-free tests of every zero-mean null.

Use Holm correction separately across the three information tests and across the three error-reduction tests. Report both raw and adjusted p-values for the primary levels. A direct-use claim requires both to pass at 0.05. The steps have different locations and targets. Each conclusion applies only to its own spatial band.

The default 95% intervals use 5,000 paired resamples of entire 36 km parents with replacement and percentile endpoints. The [block sensitivity](results/blocks.csv) also samples circular 30-day blocks on the 122-day calendar independently by summer, with common draws across locations in each summer. Keep original eligibility and average selected days within block. Also check 7 and 60 days for levels. Omit intervals for fewer than six parents or fewer than 80% valid draws. The Texas intervals resample time only. Intervals are pointwise and separate from the multiplicity-adjusted tests.

## Alternative samples

- [Matched maps](results/matched.csv) use identical 1 km reporting pixels and dates across estimates, centred within the entire 36 km parent. `common` requires at least two reporting 9 km blocks, `broad` at least two reporting 1 km pixels, and `parent3` at least three reporting 1 km pixels. Keep the same 60-day criterion. The coarse estimate is repeated over the relevant 1 km pixels.
- [Contrasts](results/contrasts.csv) include `three` for at least three reporting children and `within9` for the earlier 9 to 1 km comparison. Missing rows indicate no eligible observations. The [area check](results/area.csv) instead averages ISMN observations within each nominal output cell and compares children directly across a 36 km parent. Its sample varies by scale.
- [robustness.py](robustness.py) adds exploratory checks after scoring. The [regional check](results/regional.csv) gives connected parents the same random sign. Adjacency uses maximum row or column distance of one or two cells, including diagonals, with transitive links. Parent weights and point estimates remain unchanged. [Overlap](results/overlap.csv) restricts steps to common parent-days with at least 60 shared days in a summer, allowing different blocks inside a parent. [Other checks](results/sensitivity.csv) exclude SNOTEL, omit cell 89184, or require the same block in both summers. These checks do not determine the primary claim.

## Numerical checks and reproduction

[audit.py](audit.py) recomputes full-field averages by indexed sums. It independently forms the primary moments from pairwise differences among matched children, dividing their sums of products by the square of the child count. Subset-sum enumeration verifies raw p-values. It reproduces six overlapping spatial errors and scores from the earlier M1 comparison.

## Follow-up checks

The original [decision rule](PROTOCOL.md) is unchanged. The follow-up uses the same sites and is exploratory. The first two comparisons were specified in Git commit `756e97b` after seeing the original M1 results. The previous-summer, sign, density, loss partition, bound and leave-network-out checks followed inspection of those comparisons. No new confirmatory p-values were computed.

### Does the day matter?

[detail.py](detail.py) groups 9 to 3 km contrasts by parent, block, summer and exact set of reporting station IDs. For each group, let $\bar X,\bar Y$ denote the temporal means for each child, after daily centring. Every day in a group has the same children and weight. The identity

$$
E[XY]=E[\bar X\bar Y]+E[(X-\bar X)(Y-\bar Y)]
$$

splits the cross product exactly. The first term is also the expected product if model dates are permuted within the group. Shuffling preserves model power. Replacing each $X$ with $\bar X$ removes its time-varying power. These describe the same summer with hindsight. The [timing table](results/timing.csv) reports the first term divided by the total cross product as `fixed_share`. The `timing_gain` column compares daily and fixed-pattern squared errors as a fraction of uniform error. The `stable` subset requires 60 days with an identical station set.

For a usable fixed pattern, average all valid M1 fields of the previous June to September before sampling. Require 60 or more prior days. Every eligible parent-summer passed. This uses no station fit and never uses the current summer in the fixed field. Compare daily against prior MSE in `daily_vs_prior`, and compare the signs of child departures from the reporting mean, with half credit for ties. The `multi_pixel` row requires at least two different occupied 1 km pixels per reporting child and 60 eligible days. The [original sampling study](../scale_support/README.md) evaluated changing observation locations on a different sample.

### Does the 9 km background matter?

Use the [archived SPL4SMGP.008](../l4_recovery/METHODS.md) US surface field at 13:30 UTC, a fixed three-hour midpoint, with all 16 child cells valid. Match both summers to the existing M1 dates. Use the same 36 km PGMN-filled mean $P$, the same 9 km L4 tile $L$, and the same 3 km model detail $D=M_3-M_9$. The L4 background is $B=P+L-\overline L_{36}$.

[Matched estimates](results/backgrounds.csv) compare $P$, $M_9$ and $B$ with and without $D$. Sample all maps at the same occupied 1 km pixels, applying the original `common` rules. No L4 values were missing on valid M1 days. The `rmse` columns remove each parent-day mean error, the `abs` columns retain it. A positive skill is a fractional reduction in spatial MSE from the named reference. Use the original paired whole-parent bootstrap. The omission range drops one parent at a time. Network exclusions kept the other network fixed.

For the partition, group centred errors by the 9 km tile at the reporting pixels. The average squared error equals the mean squared deviation from each tile's sampled mean plus the weighted mean square of these means. Weight tiles by their reporting pixel count. The `within` and `between` columns are reductions in these two terms, both divided by the same reference total MSE. Their sum is the total fractional reduction. The sampled mean of $D$ in a tile may be nonzero even when its full-area mean is exactly zero.

The [bounds check](results/bounds.csv) gives counts on the full 3 km grids, with each background repeated on its nine children. Check the [M1 limits](../texas_m1/balance.py) of 0.02 and [parent porosity](../m2_transfer/results/physics.csv), plus the physical range [0,1]. No clipping, feedback or refit. The `in_bounds` sensitivity removes the whole parent-day if either $B$ or $B+D$ leaves the M1 limits at any child and re-applies the 60-day rule. It conditions on both predictions.

For related work see [Crow et al. (2022)](https://doi.org/10.1016/j.rse.2022.113300) on benchmarking with point observations and [Mittelbach and Seneviratne (2012)](https://doi.org/10.5194/hess-16-2169-2012) on persistent and changing contributions to soil moisture variability.

## Reproduction

From the repository root, use the research environment with NumPy, pandas and Matplotlib. The original inputs `m2_transfer` and `texas_m1` must be siblings of the output directory. The command writes private maps to the first path and public aggregates to [results](results). Use an empty output directory for a clean rerun.

```powershell
$root = 'Z:\Data_mat\SM_Disaggregation_VI'
$py = 'C:\Users\WBD1\Documents\WD\sm-disaggregation-vi\.venv\Scripts\python.exe'
$env:OPENBLAS_NUM_THREADS = '1'
& $py -B m1_resolution "$root\m1_clean_20261223" "$root\l4_recovery"
```

Omit the second path for just the original M1 study. This leaves existing follow-up tables untouched. Run [figure.py](figure.py) on its own to redraw the original figure without private data. The [entry point](__main__.py) passes the station, day and summer tables in memory. It replaces the six-script shell loop. Do not run the old loop with this version.
