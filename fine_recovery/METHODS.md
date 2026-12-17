# Protocol and reproduction

## What the tests measure

The [previous experiment](../spatial_transfer/METHODS.md) defines the SMAP grid, native retrieval masks, PGMN gap filling, rainfall cache and independent station matching. All comparisons here keep those dates and masks. The two tests have different targets.

1. **108 to 36 km.** A complete three by three set of native morning SMAP retrievals supplies the reference map and its spatial mean. Each child contributes to that mean. This is a test of SMAP reconstruction. Stable retrieval biases may contribute to skill.
2. **36 to 1 km.** Morning SMAP and PGMN estimates supply the 36 km mean on the [original grid and ISMN matches](../pilot/README.md). The 36 by 36 nominal 1 km cells are equal in area in EPSG:6933. The internal 9 km areas are nested sets of nine by nine cells. Stations provide independent point measurements. Their differences include measurement noise and point-to-area mismatch. No ISMN moisture values entered training, input construction or prediction. We reused previously studied networks, so the exercise is exploratory.

## Persistent and changing components

Write the estimate as $\hat\theta_{it}=\bar\theta_t+S_i+D_{it}$ before enforcing bounds. Every spatial contrast is centred over valid cells. We project to the parent porosity bound with the earlier common-offset bisection and preserve the area mean. If the parent exceeds the proxy porosity, every prediction equals that parent. See [conservation](results/conservation.csv).

**Drying proxy.** For dated daily precipitation totals $P$, define

$$
A_{it}=\log\left(1+\sum_{k=0}^{29}\exp(-k/\tau)P_{i,t-1-k}\right),\qquad
D_{it}=\beta\left[(A_{it}-\bar A_t)-\mu_i\right].
$$

A bar denotes the spatial mean and $\mu_i$ is the prior calendar mean of the same contrast. The exponential decay parameter describes rainfall memory, without explicitly estimating evaporation, interception, drainage or local soil hydraulic properties. The regression coefficient uses the same 0.25 relative ridge penalty as the previous study.

**Training and temporal selection.** We inherited the six regional folds, 500 km buffer, exclusion of nine special sites, and equal weighting by training region, then block, then complete days. The background archive requires at least 60 complete days per year including the test years. This is a coverage restriction. A separate regression per candidate uses 2020 native within-child residuals and MSWEP. The first 30 days are dropped. For each held-out region, compare 1, 2, 4, 8 and 16 days on 2021 data from donor regions using 2020 reference means. The three lag windows are a control. Refit the selected coefficient through 2021 for Texas and 2022 for the regional and Spanish tests. Only the regional fits for 2023 onward use all three training years. At 36 km, subtract the full available training-calendar mean of each precipitation contrast. At 1 km, the new rain products use the preceding calendar year. The MSWEP control retains its earlier training window. See [selection](results/decay_selection.csv). Read CSVs with `keep_default_na=False` to preserve the literal region code `NA`.

**Spatial transfer.** For the 36 km recovery test, keep the previously fitted 15-variable static component. For station tests, keep the earlier 9 km prediction from clay, sand, porosity, wilting point and elevation. Add only deviations from the corresponding 9 km area for finer predictors, using coefficients from the previous 15-variable fit. Use topsoil clay and sand in fractions, a porosity proxy $1-\rho_b/2.65$ with densities in g/cm³, terrain mean and standard deviation in metres, and cover fractions. The old wilting point is constant within each area. Local deviations in this term are zero. Elevation offsets cancel through centring. A separate control uses only the five soil and elevation coefficients. The 2022 MODIS classes used in the old coefficient archive and 2021 WorldCover release timing make the cover experiment retrospective.

## Inputs and temporal alignment

| Input | Source and operation |
|---|---|
| Soil | [ISRIC SoilGrids 2.0](https://docs.isric.org/globaldata/soilgrids/) mean, 0 to 5 cm, 250 m. Read Goode Homolosine tiles selected from each VRT. Convert clay and sand from g/kg and bulk density from cg/cm³. Average valid data. All sampled 1 km cells have full soil coverage. |
| Terrain | [Copernicus DEM GLO-30](https://dataspace.copernicus.eu/explore-data/data-collections/copernicus-contributing-missions/collections-description/COP-DEM), a surface elevation model. Aggregate first and second moments within each target cell. |
| Cover | [ESA WorldCover 2021 v200](https://doi.org/10.5281/zenodo.7254221), 10 m. Area fractions of trees and mangroves, shrubs, grass, wetlands, crops, built-up land, bare/snow/moss and water. No direct savanna class. Transferring coefficients from majority MODIS IGBP classes to these fractions is a testable approximation. © ESA WorldCover project 2021 / Contains modified Copernicus Sentinel data (2021) processed by ESA WorldCover consortium. |
| Texas | [NOAA MRMS](https://registry.opendata.aws/noaa-mrms-pds/) MultiSensor QPE 24H Pass 2, 0.01° nominal grid, downloaded 17 December 2026. All 761 daily records ending at 00 UTC from December 2020 through December 2022 were available. Verify GRIB time, variable and units before aggregation. The 24-hour window ends on the target date. |
| Spain | [CSIC PTI-Clima, PTI-grid Iberia v1.0](https://pti.climate.ifca.es/almacen-datos/PTI-grid), downloaded 17 December 2026. Daily AEMET station interpolation on a 0.025° grid, about 2.5 km. Use exact projected overlap with the target grid. A 1 km map retains this coarser rainfall support. |
| HLS | [Prior HLS processing](../pilot/README.md) and the pre-existing South American 2021 NDVI slope. The separate original inversion is unchanged. |

For Spain, the primary retrospective calculation uses the previous labelled day. The NetCDF timestamp alone does not establish the exact gauge cutoff. Some reference times are 06 UTC. We repeat the comparison using one additional full day of lag in Spain. This guards against potential overlap. In Texas, ISMN target times are 12 or 13:30 UTC. The exploratory clock test substitutes 11 UTC for 00 UTC on the same 310 consecutive-day evaluation dates. Two missing 11 UTC totals (29 June and 8 July 2022) were reconstructed using contiguous 12, 6, 3, 1, 1 and 1 hour Pass 2 accumulations. We compare within-area first differences only, for which the fixed prior mean cancels. The 11 UTC product may be published after the target time. All experiments evaluate retrospective maps.

## Estimators and uncertainty

The score is $1-\mathrm{MSE}_{model}/\mathrm{MSE}_{reference}$. Positive values mean lower error. CSV fields use fractions. The [spatial table](results/spatial.csv) compares with uniform allocation. The [paired table](results/paired.csv) uses the comparator named on each row. Their denominators differ.

- **Regional.** Weight days within block, blocks within region and regions equally. Also report equal weighting across all blocks. Paired bootstrap draws resample occupied 5° groups inside each region, keeping all their days. Event subsets require at least ten qualifying dates per block.
- **Parent contrasts.** Average stations sharing an observed pixel. Centre predictions and measurements separately across the same observed pixels on each date. Require three or more unique pixels within the 36 km parent.
- **Local contrasts.** Require two or more distinct sampled pixels in the same 9 km area. Centre within each such area on each date, average squared errors equally across pixels, areas, dates and then parents. Thus the southern Spanish parent, with a single qualifying area, has a full parent vote. Report each parent separately and [omit one parent or eligible area](results/omissions.csv). The independent pair-difference check uses $\sum_{i<j}(e_i-e_j)^2/n^2$ for each area-day.
- **Daily changes.** Difference consecutive observations and predictions at identical stations before combining duplicate pixels. Repeat local centring. This removes constant station offsets. Different morning overpass times can change the duration between consecutive observations.
- **Timing and subsets.** Wet means at least one child with at least 5 mm on the preceding input day. All methods share the primary wet-day mask. SMAP and PGMN subsets refer to the source on the target date. The station bootstrap uses 30-day circular blocks, independently per calendar year and synchronously within a year, with 5,000 draws and seed 20261217. Percentile limits condition on the sampled sites and fitted models. These intervals do not address transfer to new locations or multiple comparisons. Station temporal scores use medians over stations with at least 30 matches.
- **Error attribution.** Let $x$ be the difference between the full and reduced prediction after centring and $y$ the observed contrast less the reduced prediction. The relative MSE reduction is $(2E[xy]-E[x^2])/E[y^2]$. The two terms give alignment and the cost of adding spatial variation. The diagnostic ceiling allows a *single* multiplier in [0,1] on this archived increment. We compute the best multiplier on the evaluation sample as an upper bound for that restricted change. No such multiplier enters any predictions.

## Model key

| Code | Interpretation |
|---|---|
| `coarse`, `fine`, `single` | Uniform, original NDVI inversion, previous single NDVI slope |
| `soil_elev`, `fixed_rain` | Previous 9 km soil and elevation, without and with three MSWEP lag windows |
| `S`, `S_no_cover` | Anchored fine static term, with and without local cover fractions |
| `D`, `D9` | Exponential rainfall term using the finer products or the same rain averaged within each 9 km area before transformation |
| `SD`, `SD_no_cover`, `SD_soil` | Fine static and rain, ablation of cover without refitting, and alternative soil/elevation coefficients |
| `SD_9`, `S9_D`, `S_D9` | Both inputs at 9 km, only rain refined, only static refined |
| `SD_ndvi` | Add the independent optical slope to the full model |
| `SD_lags`, `SD_lag30`, `SD_extra_day` | Three lag windows with new rain, 30-day offset, or one additional day of lag everywhere |
| `MSWEP_decay`, `SD_MSWEP` | MSWEP with exponential memory and either 9 km or finer static inputs |
| `SD_safe`, `S9_safe`, `SD_9_safe` | Additional one-day buffer for Spanish rainfall only |

## Reproduction

Use a separate data directory alongside `pilot_1km` and `spatial_transfer`. Prepare these two archives with the [pilot](../pilot/README.md) and [regional](../spatial_transfer/METHODS.md) workflows first. Raw satellite, ISMN and forcing files are external. The public scripts do not distribute licensed observations. Use the tested Python dependencies in [requirements.txt](requirements.txt) and GDAL with GRIB support. Run from the repository root.

```powershell
$base = Join-Path $env:SM_EXPERIMENT_ROOT 'fine_recovery'
New-Item -ItemType Directory -Path $base -Force
$env:OPENBLAS_NUM_THREADS = '1'
python fine_recovery/land_inputs.py $base
python fine_recovery/mrms.py $base
python fine_recovery/mrms.py $base --late
python fine_recovery/pti.py $base
python fine_recovery/decay.py $base
python fine_recovery/transfer.py $base
python fine_recovery/maps.py $base
python fine_recovery/score.py $base
python fine_recovery/diagnose.py $base --timing
python fine_recovery/figure.py
python fine_recovery/verify.py $base
```

The reference run used Python 3.12.13. The remote data archive contains raw input tiles, precipitation caches, daily georeferenced maps, all model arrays, and private station matches. Downloaded archives may change. Preserve the retrieved inputs to reproduce the exact experiment. The repository holds only code, documentation and aggregate results.
