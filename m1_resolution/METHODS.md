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

Run at the repository root with the existing research environment and sibling data directories `m2_transfer` and `texas_m1`. Only NumPy, pandas and Matplotlib are needed for these new calculations. To regenerate just the figure use [figure.py](figure.py) with the aggregate CSV.

```powershell
$base = 'Z:\Data_mat\SM_Disaggregation_VI\m1_resolution'
$py = 'C:\Users\WBD1\Documents\WD\sm-disaggregation-vi\.venv\Scripts\python.exe'
$env:OPENBLAS_NUM_THREADS = '1'
foreach ($step in 'maps','scores','inference','robustness','audit','figure') {
    & $py -B "m1_resolution\$step.py" $base
    if ($LASTEXITCODE -ne 0) { throw $step }
}
```

## Follow-up design after the original scale test

The [original protocol](PROTOCOL.md) and its two families of tests stay fixed. The following checks were chosen after seeing the M1 results. They are exploratory. Sites overlap earlier studies. We use no fitted coefficient, station calibration, clipping or parameter feedback.

**Does matching the day matter?** Retain the 9 to 3 km primary sample. Within each 9 km block and summer, group days with exactly the same reporting stations. Centre model and observation over reporting children on each day. Split each centred vector into its mean for this group and departures from that mean. Under the original weights their cross products add exactly. The mean component is the expected cross product if we permute the model dates within each group. A one-day group contributes only to this component. Repeat on sets with at least 60 identical-coverage days as a sensitivity check. Report both the association and the MSE change. This uses the same summer to describe timing, so it cannot serve as a forecast.

**Does changing the 9 km background help?** Use the fixed US 13:30 UTC SPL4SMGP.008 archive, June to September 2023 and 2024, and the grid convention in [L4 recovery](../l4_recovery/METHODS.md). Require 16 valid children. Restrict all maps to the same remaining days and station pixels. Apply the original common-sample rules again. Report lost coverage. For the uniform parent, M1 at 9 km and daily L4 recentered on the parent, compare each background with and without the same M1 increment (3 km minus enclosing 9 km). The M1 pair recovers the published 9 and 3 km fields. Check conservation over all 144 children, physical range, invariance of within-tile contrasts, and agreement with overlapping L4 extractions.

The primary practical comparison is the combined map versus the recentered L4 background alone. Also compare both against the uniform parent and the combination against M1 at 3 km. Score spatial MSE over reporting 1 km pixels after removing the parent-day mean on that support. Show uncentred RMSE separately. Keep equal parent and summer weights and paired 95% intervals from the same 5,000 parent draws. Report both summers, a sample excluding SNOTEL and leave-one-parent-out sensitivity. Do not select the best scale or issue new confirmatory p-values.
