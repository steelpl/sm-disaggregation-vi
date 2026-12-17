# Methods and reproducibility

## Spatial and temporal splits

The retrieval reference is the morning [SMAP L3 36 km archive](https://doi.org/10.5067/4XXOGX0OOW1S). We use the analysis-ready retrievals before gap filling. The 108 km input is the mean of nine equal-area cells on a complete retrieval day. This test measures recovery of the SMAP field. A child contributes to its input mean. SMAP retrieval bias and shared ancillary data may contribute to spatial repeatability. The station test uses the [original paired ISMN protocol](../pilot/README.md) separately.

The ordinary sample uses a non-overlapping 3 by 3 lattice from row 1, column 1 of the 406 by 964 EASE2 grid. Centres lie within 55° of the equator. Each block needs all predictors and at least 60 days with all nine native retrievals in each year from 2020 to 2024. Coverage selection includes test-year availability. Cells intersecting any of the nine special sites are removed. No error, wetness or skill threshold was used for selection.

We used six broad windows for spatial cross-validation. These are coordinate labels. They do not follow national or continental boundaries. When reading the CSVs in pandas, use `keep_default_na=False` to retain the literal code `NA`.

| Longitude | Northern or eastern group | Other group |
|---|---|---|
| West of 30°W | NA if latitude ≥ 14°N | SA |
| 30°W to below 60°E | EU if latitude ≥ 36°N | AF |
| 60°E to below 115°E | AS | AS |
| 115°E and farther east | AS if latitude ≥ 0° | AU |

Each fold excludes all locations in the evaluation window, all nine special sites, and all training centres within 500 km great-circle distance of any evaluation centre. Equal weights apply to training regions, then training parents, then valid days. Training ends in December 2022 for the regional and 2024 Spanish tests. The 2022 Texas test uses parameters trained through December 2021. Only the soil and elevation subset enters the station test, avoiding use of the 2022 land-cover classification there. The calibration script replaces test-year and special-site moisture with missing values before fitting.

## Spatial contrasts

For daily child moisture $Y_{it}$ and parent mean $S_t$, the response is $y_{it}=Y_{it}-S_t$. Each spatial input is centred over the same support. We use linear fits without intercepts. With design matrix $X$ the penalty is $0.25\sum_j E[X_j^2]\beta_j^2$ added to the weighted mean squared error, matching the earlier spatial pilot. No tuning on the new sites was performed.

- **Persistent component.** Regress the prior mean native contrast of each child on clay, sand, porosity, wilting point, elevation, elevation standard deviation and nine fractions of MODIS majority land-cover classes. Use nested 4 by 4 cells of the [SMAP L4 model constants v8](https://nsidc.org/data/spl4smlm/versions/8) with at least 12 valid cells. Match the archive's double-precision porosity screen from 0.30 to 0.93. Calculate fractions by exact projected area overlap with the 2022 [MCD12C1 v6.1](https://doi.org/10.5067/MODIS/MCD12C1.061) majority IGBP map. These fractions describe 0.05° majority labels.
- **Changing component.** Use a locally archived daily [MSWEP v2.8](https://doi.org/10.1175/BAMS-D-17-0138.1) product. The existing forcing cache contains daily area means on the 36 km grid. Sum precipitation in days 1, 2 to 3, and 4 to 7 before the target UTC date. Transform each sum $P$ in mm as $\log(1+P)$, then centre spatially. Fit the time-varying within-child residuals of moisture and rain on common native training dates. At application, subtract the mean rain contrast over all eligible prior calendar dates. The first seven training days are omitted. Complete UTC days precede the archive date, with varying lags to the actual satellite overpass. The 30-day control uses the same trained slopes with older rainfall.
- **Combination.** Add the two predicted contrasts to the observed parent. Add the independently fitted HLS contrast only in the optical comparisons. Clip with a common offset found by bisection to preserve the observed mean. A parent above the mean porosity proxy cannot satisfy both constraints. In 1,091 of 714,156 regional test block-days we returned its measured mean to all children. Reported comparisons include those days.
- **Score.** Spatial skill is $1-\mathrm{MSE}_{model}/\mathrm{MSE}_{uniform}$. All methods are paired. The regional score weights days within block, blocks within region and regions equally. Spatial MSE partitions into the squared mean error per child and its temporal variance. The regional and HLS columns named `rms_ub` are square roots of the mean variance. Station temporal scores use medians across stations. Estimates of their changes below 1e-8 are treated as ties in counts.
- **Intervals.** For the broad test we resampled 299 occupied 5° groups within the six windows, retaining all paired dates in each group. For stations we sampled 30-day circular calendar blocks independently for each year and synchronously for parents in that year. Both analyses use 5,000 draws and percentile limits at 2.5 and 97.5, with seed 20261217. Intervals condition on the trained models. The station intervals also condition on three locations.

## Added HLS and station experiments

[sites.py](sites.py) fixes block indices and tile IDs. Each new site has two complete HLS tiles, good SMAP coverage in all five years and no overlap with the previous blocks. We used 480 new 2023 and 2024 HLS-VI scenes and 48 scenes from 2021 for the independent station transfer. The previous [HLS procedure](../pilot_108to36/DESIGN.md) resolves tile overlaps and removes cloud, shadow, water, snow and high aerosol. Raster CRS metadata determine the UTM zone and hemisphere convention. The shared reader accepts negative northings in a north-equivalent UTM projection. The first year's mask requires at least four valid acquisitions. Daily interpolation is retrospective within each year and never uses subsequent years. We reconstructed the earlier 2022 donor pixel series from their dated accepted observations to exclude 2023 imagery.

The single NDVI slope uses Texas and Spain in 2022, with Texas excluded for NA and Spain excluded for EU. A secondary fit predicts the residual after the static and rain components in the same donors. The inversion uses the repository's profile fit on the preceding 365 days of the daily PGMN parent, the corrected VI indexing, the simple preset outside EU and the REMEDHUS preset in EU. We used PGMN to provide continuous calibration and warm-up for this comparator. None of its estimates are verification targets.

For the 1 km test we froze the optical slope from the South American block in 2021. We also tested the earlier Texas slope in 2024 Spain as an explicitly secondary check. The satellite grids retain their native information content. Four soil fields and mean elevation are repeated on each 9 km footprint. The 0.1° rain fields are sampled at each 1 km centre. The optical index is aggregated from HLS. The 36 km PGMN parent series is shared with the initial pilot. MSWEP also informed PGMN, so native and filled dates are reported separately. We opened station records only after creating the new fields. The within-9 km test compares at least two distinct occupied pixels per area, averages errors by area and date, and then weights dates equally.

## Run on the data host

Use the environment in [requirements.txt](../pilot/requirements.txt) and MATLAB R2025b. Run from the repository root. Set `ST_BASE` to a new remote output folder next to the completed `pilot_1km` and `pilot_108to36` archives. Set `ST_SCRATCH` to a dedicated scratch directory on the same host. Set `SM_DATA_MAT` to the parent of the two SMAP archives, `RESOURCES` to the folder with the 2022 MODIS HDF and SMAP model constants, and `MSWEP` to the daily NetCDF directory. The PGMN product directory must include the pre-existing monthly UTC forcing files. NASA Earthdata authorisation is required for uncached HLS. All data and scratch directories must be outside Git.

```powershell
$env:OPENBLAS_NUM_THREADS='1'
New-Item -ItemType Directory -Force -Path $env:ST_BASE
matlab -batch "addpath('spatial_transfer'); cover(getenv('RESOURCES'),getenv('ST_BASE'))"
python spatial_transfer/prepare.py "$env:ST_BASE" "$env:SM_DATA_MAT" "$env:RESOURCES" "$env:ST_SCRATCH"
python spatial_transfer/download.py "$env:ST_BASE"
python spatial_transfer/download.py "$env:ST_BASE" --early
python spatial_transfer/optical.py "$env:ST_BASE"
python spatial_transfer/fine_inputs.py "$env:ST_BASE" "$env:RESOURCES" "$env:MSWEP"
python spatial_transfer/calibrate.py "$env:ST_BASE"
python spatial_transfer/regional.py "$env:ST_BASE"
python spatial_transfer/parents.py "$env:ST_BASE" "$env:SM_DATA_MAT"
python spatial_transfer/paired.py "$env:ST_BASE" --mat
matlab -batch "addpath('spatial_transfer'); inversion(getenv('ST_BASE'))"
foreach ($step in 'paired','paired_checks','persistence','fine','fine_stats','sensitivity','plots','audit') {
    python "spatial_transfer/$step.py" "$env:ST_BASE"
    if ($LASTEXITCODE) { throw "Failed at $step" }
}
```

The [results directory](results) contains scene identifiers, coefficients, figures and aggregate tables. The remote archive contains block inventories, daily contrasts, gridded fields, HLS and the 18 station-area GeoTIFFs. Detailed ISMN matches remain private. The raw reference, test subsets and original station scores are checked by the processing and audit scripts.
