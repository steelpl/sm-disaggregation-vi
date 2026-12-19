# Estimating reproducibility of the ground reference

## Observations and geometry

[observations.py](observations.py) uses the original [ISMN](https://hess.copernicus.org/articles/25/5749/2021/) archive through March 2026 and the private [header inventory](../physical_order/census.py). All 2,709 nominal 5 cm files match the inventory. Sensor bottom depths are 0.049 to 0.051 m. Use soil moisture in [0,1] m³/m³ and quality flag G. Average duplicate readings per timestamp, sensors per station and stations per distinct coordinate in that order. Within a network, one coordinate belongs to only one group in each comparison. No station identifier spans multiple coordinates in this catalogue.

Use the existing EPSG:6933 EASE grid. Each 36,032.22 m parent has 36 by 36 nominal 1 km cells. Group these into aligned 3 by 3 and 9 by 9 blocks. Consider pairs of distinct cells of the same size in one network and parent. Require at least two locations per cell. Previously studied regions are eligible because this experiment evaluates sampling. It fits no model. The disjoint groups can share local weather, network procedures and spatially correlated errors.

Use the nearest UTC hour to 06:00 local mean solar time at the parent centre. Northern summers run from June through September. The southern candidate uses December through March, omitting 29 February. All eligible windows were in the Northern Hemisphere. The daily estimates are spatial means at that morning hour. Each pair uses an identical calendar for both cells and both summers. A location needs 60 valid mornings in each summer and 30 month-days observed in both. Keep all qualifying locations and require at least 30 month-days common to all of them in both summers. No gap filling or smoothing is applied. Availability alone determines the cohort.

## Split calculation

For cell $i$, group $g$ and summer $t$, let $\mu_{igt}$ denote the equal-weight mean over its locations and shared mornings. For a pair of cells $i,j$, define

$$
q_{gt}=\operatorname{sign}(\mu_{igt}-\mu_{jgt}),\qquad C(x,y)=\frac{1+xy}{2}.
$$

An absolute difference at most $10^{-12}$ m³/m³ gives sign zero and half credit. Label the two summers 0 and 1. For each balanced partition the main quantities are

| Output column | Calculation |
|---|---|
| `repeat` | Mean of $C(q_{A0},q_{A1})$ and $C(q_{B0},q_{B1})$ |
| `within_year` | Mean of $C(q_{A0},q_{B0})$ and $C(q_{A1},q_{B1})$ |
| `replace` | Mean of $C(q_{A0},q_{B1})$ and $C(q_{B0},q_{A1})$ |
| `loss` | `repeat` minus `replace` in fractions. Multiply by 100 for percentage points |
| `pooled_repeat` | Cross-year agreement after pooling all locations per cell |
| `unanimous` | All four signs equal and nonzero |
| `abs_group_gap` | Mean absolute difference between A and B within a cell over both cells and years |
| `abs_contrast` | Mean absolute difference between pooled cell means over both years |

[partitions.py](partitions.py) enumerates every split with group sizes differing by at most one. Fixing one location in A in the first cell removes the global A/B label symmetry. Both orientations in the other cell remain. Membership is fixed between years and conditional on the eligible locations for that window. The groups partition a finite set, so their deviations from the pooled mean are dependent. Agreement below 50% can occur when different locations straddle the other cell's mean. It does not imply that reversing a model's predictions will be useful.

[analysis.py](analysis.py) also archives the daily means for one reproducible example split per pair and window, with seed components 5647, parent, scale, cell and target year. The private arrays have axes for cell, group, summer and date. The reported result integrates over every split. The 611,660 primary partitions reduce to 104 distinct scale-specific pairs.

## Weighting and checks

[summarize.py](summarize.py) uses one latest qualifying two-summer window per pair. For the all-window sensitivity average over windows inside each pair first. Each pair then has equal weight. For 95% percentile intervals, draw the original number of 36 km parents with replacement 20,000 times (seed 361309). Keep pairs and all methods together in each parent. Recalculate the ratio of total agreement to total pair count and the paired difference in every draw. Empty intervals indicate a single parent or constant resampling statistic. Few regions, repeated locations and network clustering limit inference. The equal-parent alternative averages within parents first. No partition, morning or overlapping season is counted as an independent experimental unit.

- `same_tile9` restricts 1 or 3 km pairs to a common 9 km cell. `four_or_more` requires at least four locations in each cell, which leaves only one 1 km pair. `fuller_calendar` retains primary windows with at least 60 common month-days.
- `two_only` chooses every possible two-location subset per cell and puts one location into each group. `matched` starts with 1 km pairs in different 9 km cells. It follows the enclosing cells at 3 and 9 km on exactly the coarsest common dates and uses the latest qualifying window at all scales. [Matched differences](results/matched_changes.csv) resample the same 36 km parents jointly. The two networks were SOILSCAPE and TxSON.
- [controls.py](controls.py) adds exploratory checks after the main comparison. It omits TxSON, repeats the two-location limit on matched pairs, and collapses repeated coarse cell-pair and summer combinations. The sample of locations can change as a cell expands. These comparisons describe the effect of changing the spatial support of available observations.

[raw_check.py](raw_check.py) independently reads the original records using UTC timestamp strings, reconstructs 183,341 valid location mornings and verifies all 316,592 archived group means. [verify.py](verify.py) checks the catalogue, eligible windows and nested dates. It enumerates unordered halves using a different label convention, explicitly compares both group assignments, and verifies the agreement calculations for all 274,534,058 partitions across 411 main windows.

## Reproduction on the research computer

Use Python 3.12.13, NumPy 2.5.5, pandas 3.1.2, pyproj 3.8.0 and Matplotlib 3.11.2 from the existing project environment. Set `ISMN_ROOT` to the unpacked archive and keep the sibling `physical_order/catalog_private.csv` in the private data tree. A changed source archive needs a fresh cache directory.

```powershell
$base = 'Z:\Data_mat\SM_Disaggregation_VI\scale_support'
$work = 'C:\Users\WBD1\Documents\WD\sm-disaggregation-vi'
$env:OPENBLAS_NUM_THREADS = '1'
if (-not $env:ISMN_ROOT) { throw 'Set ISMN_ROOT to the unpacked ISMN archive' }
foreach ($stage in 'observations','analysis','summarize','controls','raw_check','verify','figure') {
    & "$work\.venv\Scripts\python.exe" -B "scale_support\$stage.py" $base
    if ($LASTEXITCODE -ne 0) { throw $stage }
}
```

The research drive holds the station inventory, morning records, location assignments, daily group means and individual pair statistics. This directory distributes only code, documentation, anonymized summaries and the comparison plot.
