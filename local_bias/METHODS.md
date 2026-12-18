# Estimating persistent 1 km soil moisture offsets at unobserved sites

## Question and design

How much of a spatially persistent error can be predicted by vegetation seasonality, surface soil and terrain when the target network has supplied no calibration labels? We used the [frozen parent selection, historical data and morning collocations](../independent_recovery/METHODS.md) from the previous study. This is a follow-up on a previously examined sample. No new 2024 observations enter any fit. The earlier findings informed the question, so performance at these sites is exploratory.

- Test SNOTEL, SOILSCAPE and XMS-CAT in turn. Exclude every parent and every year of the target ISMN network from calibration, standardization and selection of the correction multiplier. Treat the two REMEDHUS parents as a separate test at familiar locations. TxSON in Texas is a donor only. `old_only` limits training to TxSON and REMEDHUS where available.
- Evaluate June through September 2024. Also evaluate July through September to reproduce the earlier same-pixel history comparison. Use only quality-flag G shallow observations at the matched AM times. Average sensor records within station and stations within each pixel. The archived common-rate WBM maps use a 9 km soil and elevation pattern, a lagged MSWEP pulse and the daily 36 km SMAP L3 mean with PGMN fills.
- The grid spacing is 36,032.22084 m divided by 36 in EPSG:6933. The archive has 1,296 pixels per parent. The validation is limited to the spatial contrasts of the instrumented pixels. The target can contain persistent instrument and point-to-grid differences. It does not uniquely identify the physical moisture offset of a pixel.

## HLS vegetation record

Use NASA LP DAAC [HLSL30-VI](https://doi.org/10.5067/HLS/HLSL30_VI.002) and [HLSS30-VI](https://doi.org/10.5067/HLS/HLSS30_VI.002) version 2.0, NDVI and co-registered Fmask. Use January 2021 to December 2023 for the evaluation networks and January 2020 to December 2022 for the Texas donor.

1. Identify enough HLS tiles to cover each grid. Within each tile and calendar month, rank by cloud fraction, proximity to day 15, then scene ID. Retain one acquisition in each of 36 months on each of 15 tiles. Actual dates are in the [primary manifest](results/hls_manifest.csv). A pair of NDVI and Fmask files counts as one scene.
2. Resolve overlapping tiles by the largest margin between each target pixel centre and the four tile edges. Verify corner coverage. Assign native 30 m pixel centres to the nominal 1 km grid. Check that the centre-count area error is within the perimeter strip of half a source pixel diagonal, and that total grid area agrees to 0.3%.
3. Keep NDVI in the product range, with Fmask bits 0 through 5 clear and the upper two bits below 3. Require valid returns at half or more of the assigned centres and a positive mean. This follows the [original pilot](../pilot/prepare_vi.py). Apply the NDVI scale factor of 0.0001.
4. Tile cloud cover can be low when the swath is partial. During May through October, if NASA CMR reports spatial coverage below 90%, find the highest-ranked alternative with at least 90% spatial coverage and at most 30% cloud. Use it only at missing pixel-months. There are 92 [supplementary acquisitions](results/supplement.csv). The `no_extra` model repeats training and evaluation with the primary data alone.
5. Use May through October across the three years because snow limits winter coverage in the mountain parents. Fit six monthly levels $m_j$ and three year effects $a_y$ using only valid months $O$.

$$
\min_{m,a}\ \sum_{(y,j)\in O}(NDVI_{yj}-m_j-a_y)^2
+ \sum_{j=2}^{5}(m_{j-1}-2m_j+m_{j+1})^2+\sum_y a_y^2.
$$

Use the mean, maximum minus minimum, September-October minus May-June mean of the fitted monthly levels clipped to [0,1], and standard deviation of the year effects. Require eight valid pixel-months, four distinct months and at least two years with two or more valid months each. The year variability feature requires all three years to meet the two-month rule. For a single year fit only the six monthly levels, using at least four months. Missing features take the supported parent mean, yielding zero departure for that feature. Retain the pixels in the test and repeat on identical optical support for both windows (`matched_vi`). `land_season` removes year variability so the one- and three-year windows use the same predictor definitions.

## Soil and terrain

- Use [ISRIC SoilGrids](https://docs.isric.org/globaldata/soilgrids/SoilGrids_faqs_01.html) 250 m mean layers at 0 to 5 cm. Clay and sand are mass fractions, bulk density is in kg/dm³. Aggregate by area and use the nearest valid nominal pixel when a soil layer has zero coverage. Record the coverage at instrumented pixels.
- Use the [Copernicus DEM GLO-30](https://dataspace.copernicus.eu/explore-data/data-collections/copernicus-contributing-missions/collections-description/COP-DEM) digital surface model. Compute mean elevation and within-pixel elevation standard deviation from the original mosaic. The surface model can include vegetation and structures.
- Reproject to a 90 m square UTM grid. Use a 10 km buffer around the containing rectangle. Flood inward from boundary outlets with a priority queue, then route to the steepest downhill neighbour on the filled surface, using the flood tree for flats. Check acyclicity and conservation of contributing area. For $n$ upstream cells including the current one, approximate specific contributing area by $90n$ m. Let $s$ be the gradient magnitude of the original 90 m surface. Use slope in degrees and the [topographic wetness index](https://doi.org/10.5194/hess-26-4837-2022), $\ln[90n/\max(s,0.001)]$. Area-average both indices. This is a local drainage approximation. Compare the aligned 4 km buffer and a fit that excludes wetness entirely.

## Estimating the offset

For each donor, form daily contrasts of observed moisture after removing the fixed regional 9 km land pattern, using at least three pixels on each day. Average within each pixel over days with valid observations. Retain at least 60 days and at least three eligible pixels per donor parent. Centre those temporal means and the predictors over the eligible donor pixels. The primary label year is 2023, or 2021 in Texas, matching the preceding [radar transfer experiment](../independent_recovery/transfer_bias.py). The Texas descriptive window spans the full 2020 to 2022 donor archive. The analysis is retrospective. The `pooled` sensitivity uses all available summer records in the three-year window, subject to the same 60-day minimum in total.

Estimate ridge coefficients from the weighted predictor moment matrix $G$ and predictor-response moments $h$.

$$
\widehat{\boldsymbol\beta}
=(\mathbf G+0.25\,\operatorname{diag}(\mathbf G))^{-1}\mathbf h .
$$

Give equal weight to training networks, then parents within each network and eligible pixels within each parent. Remove zero-variance predictors. The diagonal penalty is equivalent to ridge on standardized training variables. `strong` raises the multiplier to 1. For `nested`, leave each training network out in turn, predict its spatial offsets and estimate one through-origin gain, constrained to [0,1], using the same network and parent weights. Apply the gain to the outer fit. An estimated zero gain returns the common-rate control. No 2024 scores determine this multiplier.

For each target grid, centre predictors using the full grid, predict the signed additive correction and cap it at ±0.05 m³/m³ before enforcing the parent mean. The earlier common-rate map is the starting point. Each day solve for a spatially uniform shift that conserves the PGMN parent observation after clipping to [0, parent porosity]. One infeasible parent-day is absent for every model. `within` fits only supported 9 km tile contrasts, predicts departures within each tile and constrains the added offset to have zero tile mean before the final physical projection. `feedback` instead inserts the correction in the earlier WBM recurrence before the daily update, including its May spin-up.

### Additional checks after the main analysis

The initial average results for soil and vegetation differed between spatial scales. We therefore added three exploratory controls. `soil_vi` jointly fits soil and vegetation without terrain. `soil_scaled` applies the inner calibration to soil only. `separate` sums the soil-only correction and the within-tile part of the independently fitted NDVI-only correction, applying the same absolute cap to the sum. The `separate` coefficients in the table describe its vegetation component. All three retain the outer network exclusion. These are post hoc tests on the same sample.

## Assessment

Spatial error on each day is the population variance of prediction minus observation across at least three sampled pixels per parent, or two per tile. Average qualifying tiles equally, then days within each parent, then parents. Daily changes use the same pixels on adjacent dates. Report $1-\mathrm{MSE}_{model}/\mathrm{MSE}_{reference}$ as a fraction in CSV and as a percentage in the report. Positive values mean lower MSE. Compare `combined` with `land` to isolate the added value of historical NDVI. `common` has no added local offset. Time-series metrics use medians over pixels with at least 30 observations.

Use 5,000 paired 30-day circular calendar-block resamples, synchronized across parents, with seed 20261218. Report percentile intervals and 14-day and 45-day sensitivity checks. These intervals condition on fitted models and sites. They cannot describe uncertainty across unseen networks. Use all pairs within each qualifying group to separate the squared temporal mean of pairwise errors from their temporal variance, carrying through the original daily weights. Check that the sum recovers the spatial MSE exactly.

To diagnose a transfer failure let $r$ be observed minus reference moisture and $d$ the change in prediction. Centre both on each day's paired support. With the same weights as the primary metric, MSE reduction equals

$
\frac{2E(rd)}{E(r^2)}-\frac{E(d^2)}{E(r^2)}.
$

The first term measures alignment with the needed correction. The second is the cost of the correction's magnitude. The reported contrast correlation is $E(rd)/\sqrt{E(r^2)E(d^2)}$. Neither term is used to fit or select predictions.

For the separate station test, compare two distinct stations reporting in the same nominal pixel. Subtract the daily mean residual of at least two other pixels in the same parent after removing the 9 km land offset. Estimate each station's mean contrast using at least 15 common June 2024 days or 60 common summer 2023 days. Predict both directions using the same station or its paired station. Score July through September 2024 using at least 30 common days. Weight directions and then pairs equally within pixel, then pixels equally. This diagnostic uses other local observations to define relative errors. It is distinct from the ungauged predictions. It cannot separate instrument effects from actual within-pixel variability.

## Reproduction

Run Python 3.12 on the analysis computer with [the pinned packages](../pilot/requirements.txt). Choose a dedicated archive outside Git alongside the completed `independent_recovery`, `spatial_transfer` and `wbm_update` archives. Their original private inputs and the screened ISMN records are required. A new run reuses previously cached HLS and land assets when available. New HLS downloads require authorized Earthdata access. Source files are not redistributed here.

```powershell
python -B local_bias/run.py "$env:ARCHIVE"
python -B local_bias/run.py "$env:ARCHIVE" --cached
```

The cached run starts from the 1 km land fields and the original and supplemented monthly arrays. It recomputes the vegetation summaries, transfer models, maps, sensitivity tests, station-pair comparisons, verification and figure. Use a new archive to refresh the catalogue. Check the selected IDs against both manifests because live catalogues can change. All raw observations, training labels, intermediate arrays and daily maps stay in the remote archive.
