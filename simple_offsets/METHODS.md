# One-map test of soil moisture differences

## Fixed input and prediction

For each day let $C_t$ be the 36 km AM SMAP L3 value, with PGMN filling gaps. The additional predictor is the ISRIC [SoilGrids water layer](https://maps.isric.org/generated/soilgrids/wv0033.html), the [1 km aggregation of the predicted mean at 33 kPa suction and 0 to 5 cm depth](https://files.isric.org/soilgrids/latest/data_aggregated/1000m/wv0033/). The layer estimates retention at a specified suction. Its usefulness as a proxy for daily wetness is the hypothesis under test. The [catalogue](https://developers.google.com/earth-engine/datasets/catalog/ISRIC_SoilGrids250m_v2_0) and source GeoTIFF metadata give a factor of 0.001 for conversion to volumetric fraction. The source hash is pinned in [retention.py](retention.py).

Use area averaging in GDAL to remap the source in ESRI:54052 to the equal-area EPSG:6933 grid. Each parent is 36,032.22 m wide and contains 36 by 36 children. Fill unsupported output pixels with the mean of the supported ones. Call this field $F_i$ and its parent mean $\bar F$. We tested two specified hypotheses without fitting a parameter.

| Method | Candidate $x_{i,t}$ | Hypothesis |
|---|---|---|
| Uniform | $C_t$ | All children have the parent value |
| Offset | $C_t + F_i - \bar F$ | The retention contrast persists in volumetric units |
| Ratio | $C_t F_i / \bar F$ | The retention contrast scales with the parent wetness |

If bounds are active, use the same scalar shift for all pixels followed by clipping to zero and the archived parent porosity. Choose this shift by bisection to recover the parent mean. Omit infeasible or missing days for every method. The upper bound comes from the parent archive. There is no separate 1 km porosity map. The [predictor](predict.py) only reads parent data, the static map and the list of target cells and years. No local model, vegetation inversion, weather forcing or fine-scale L4 field enters the new predictions.

## Observation support

[panel.py](panel.py) defines four separate groups. All tests cover June through September. The nine primary parents, two REMEDHUS parents and one TxSON parent retain the exact sites, years, observation masks and AM sampling from the [historical L4 comparison](../l4_downscale/METHODS.md). All except Texas use 2024. Texas uses 2022. Earlier experiments informed the hypotheses at these sites.

For a geographic check, screen the existing [brf36 inventory](../brf36/stations.py) after excluding the 12 earlier parents. Retain shallow records with bottom depth within 1 mm of 5 cm and latitude magnitude below 60 degrees. Use two or more distinct 1 km pixels in a single network and parent. Quality flag G hourly data must bracket the AM overpass, with exact hourly matches allowed. Use the median of the parent's earlier native AM times on filled days. Average replicate records within stations, then stations within pixels. Do not mix networks in a parent. No soil moisture residual enters the eligibility rules.

The [screen](results/screen.csv) lists the 126 candidate network and parent combinations. Require 60 or more days with at least two reporting pixels for the supplementary two-pixel score (41 parents), three for the original spatial criterion (11 parents), or two inside the same 9 km tile for the local criterion (14 parents). These sets overlap. The original groups retain their archived criteria, including every eligible within-tile day. Earlier work used some of the wider station archive for unrelated comparisons. This extension checks transfer beyond the 12 parents. Geographic coverage is limited.

## Losses

[validate.py](validate.py) evaluates all methods on identical days and pixels within each comparison. In each parent on each eligible day, spatial MSE is the mean squared error after removing the mean error across sampled pixels. Absolute MSE retains it. Within-9 km MSE centers separately in each 9 km tile with at least two reporting 1 km pixels, then averages over the qualifying tiles. Daily change uses first differences observed on consecutive days. We average over days within a parent and then give each parent equal weight. Report the square root of this MSE in m³/m³ and skill $1-\mathrm{MSE}_{method}/\mathrm{MSE}_{uniform}$. A score of zero is the result of copying the parent into all children.

The main columns use all eligible days. Native and filled rows use only qualifying days in each subset. Their support can differ. When at least five parents are present, resample entire parents jointly across methods 10,000 times, using the 2.5 and 97.5 percentiles of skill as a sensitivity interval. Nearby parents and stations from the same network can be correlated. These intervals do not establish geographic independence. We also average parent losses within networks and give networks equal weight, and remove each network in turn.

[verify.py](verify.py) independently recalculates centered loss as the sum of squared pairwise error differences divided by the squared pixel count. For centered observations $o$ and predictions $d$, the reported alignment is $\langle od\rangle / \sqrt{\langle o^2\rangle \langle d^2\rangle}$ and the spread ratio is $r=\sqrt{\langle d^2\rangle/\langle o^2\rangle}$. The same weights give skill $2r\,\mathrm{alignment}-r^2$. A nonpositive cross product means any positive rescaling of the existing centered predictions still fails to improve MSE on that sample.

## Interannual check

[ordering.py](ordering.py) is a separate, validation-only diagnostic. Compare the sign of a pair's mean ISMN difference with its sign in the preceding summer and with the static map order. Retain identical month-days available at both pixels in both years, requiring at least 30 matched days. Exclude missing map pixels and ties. All-pair summaries include the wider two-pixel extension. Within-tile summaries restrict that extension to the 14 qualifying parents. Counts weight pairs equally. Parent-averaged fractions are given separately because heavily instrumented sites contribute many overlapping pairs. Stable station offsets, microsite differences and observation error can contribute to persistent order. This diagnostic cannot validate an entire 1 km area or calibrate the method.

## Sensitivity to sites and summers

After finding opposite signs in the two samples, we combined the disjoint primary and additional parents in 2024 with equal weight per parent (combined2024). The combined result reuses both samples. It excludes Texas and REMEDHUS. For the interannual order check, the combined within-tile sample uses the same eligibility rules, including the requirement for matched dates in both years.

[summers.py](summers.py) repeats the two predictions with unchanged equations and map on the 2020 to 2024 archive. Start with the qualifying combined 2024 parents for each scope. The available panel requires at least 60 eligible days in the target year, and the fixed panel requires 60 days in every year. The set of active sensors may change. This is a retrospective analysis. The map was distributed in 2022, and archived AM matching for gap fills uses the median of native times before 2024 even when evaluating earlier summers. The low_omit and high_omit columns show extremes after omitting one parent at a time.

## Reproduction

Use the private AM and ISMN archives from brf36 and independent_recovery and the matched grids and masks from l4_downscale under a common data directory. The run used Python 3.12.13, NumPy 2.5.5, pandas 3.1.2, rasterio 1.5.2, SciPy 1.18.1 and Matplotlib 3.11.2, with the sibling projects' Python dependencies. Run from the repository root.

```powershell
$base = 'Z:\Data_mat\SM_Disaggregation_VI\simple_offsets'
foreach ($stage in 'retention','panel','predict','validate','ordering','verify','summers','figure') {
    python -B "simple_offsets\$stage.py" $base
    if ($LASTEXITCODE -ne 0) { throw $stage }
}
```

The first stage downloads or verifies the source on the research drive. GeoTIFFs have 122 dated bands at single precision, with -9999 as nodata. Scoring uses double precision. The repository contains scripts, aggregate tables and the figure. Station paths, coordinates, series, pixel pairs, rasters and model arrays stay in the private archive.
