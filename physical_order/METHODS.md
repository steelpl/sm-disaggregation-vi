# Data, estimands and reproduction

## Independent observations

The [plan](PROTOCOL.md) defines the variables and direction before scoring. [census.py](census.py) augments the existing ISMN header catalogue with shallow records from the full April 2015 to March 2026 archive. It removes all 53 parents from the [earlier panel](../simple_offsets/README.md) and the 63 additional parents from the [recent ranking test](../s1_holdout/README.md), together with shared network and station identifiers and coordinates. Earlier header metadata can still refer to the new stations. No measured order in the new sample determined a predictor.

- `geographic` covers the 49 new 36 km parents with an eligible pair in the Northern Hemisphere.
- `strict` additionally excludes both pixels of a pair if either contains any nominal 5 cm station listed in the `brf36`, `independent_recovery/subset` or `s1_holdout` comparison inventories. This nested subset supplies the main result.
- `prior_US` reproduces the earlier US 2025 sample as a separate control. It uses its original target-only mornings, raster scores and AORC precipitation. It contributes no observations to either new panel.

[ISMN](https://doi.org/10.5194/hess-25-5749-2021) observations must have flag G, volumetric water content between 0 and 1, and sensor bottom depth 0.049 to 0.051 m. [support.py](support.py) averages replicate records within a station before averaging stations within a 1 km pixel. The hour is the nearest UTC hour to 06:00 local mean solar time at the parent centre. Dates use the local day, including eastern longitudes where the observation falls on the preceding UTC evening.

A pair consists of distinct pixels in the same network and parent. For 2015 through 2025, require 60 or more joint mornings in June through September in each of two consecutive years. Retain the latest qualifying two summers per pair with at least 30 shared month-days. Compute the sign of the mean moisture difference on identical dates in both summers. The later summer is the target. Prior observations define persistence and enter no map. Use same-tile pairs for the main comparison. The 36 km comparison includes these pairs and allows different 9 km tiles. Pairwise date matching need not define a single common calendar across all pairs.

## Two static variables

[hand.py](hand.py) retrieves native blocks of [ASF Global 30 m HAND](https://registry.opendata.aws/glo-30-hand/) v1 from the 2021 Copernicus DEM release on 19 December 2026. HAND measures vertical separation from the drainage reached along a flow path. [Nobre et al. (2011)](https://doi.org/10.1016/j.jhydrol.2011.03.051) motivate testing it as a proxy for local drainage position. The hypothesis that smaller HAND predicts wetter shallow soil remains empirical. A water-table measurement would have a different interpretation.

[physical.py](physical.py) intersects source cell edges and target cell edges in EPSG:6933. The 36,032.22 m parent has 36 by 36 equal-area pixels. Require at least 95% area coverage. With $A_{ik}$ denoting overlapping area, calculate the following scores for pixel $i$.

$$
H_i=-\frac{\sum_k A_{ik}\,\mathrm{HAND}_k}{\sum_k A_{ik}},\qquad
S_i=\theta_{33,i},\qquad
J_i=\frac{R(H_i)+R(S_i)}{2}.
$$

Here $\theta_{33}$ is [ISRIC SoilGrids 0 to 5 cm water content at 33 kPa](https://files.isric.org/soilgrids/latest/data_aggregated/1000m/wv0033/). Reuse the [previous layer and checksum](../simple_offsets/retention.py), area averaging and mask. $R$ is the average rank minus one half, divided by the number of jointly valid pixels in the 36 km parent. Higher scores predict wetter conditions. No station data determine the scaling. The four GeoTIFF bands contain positive mean HAND in metres, retention in volumetric units, $J$ on the unit interval and the percentile of $J$ within its 9 km tile. Nodata is −9999. The evaluation compares $H$, $S$ and $J$ directly. Neither static layer is a historical forecast product.

## Radar comparison and precipitation control

[sat_history.py](sat_history.py) reuses the [Sentinel-1 RTC VV workflow](../s1_order/METHODS.md). Use one orbit and direction per parent and target over the previous three complete summers. For partial scenes, fill missing pixels with adjacent frames from the same pass. Contains modified Copernicus Sentinel data from 2015 to 2024 distributed by [Microsoft Planetary Computer](https://planetarycomputer.microsoft.com/dataset/sentinel-1-rtc). The earliest target with three prior summers is 2018.

[weather.py](weather.py) assigns each sampled 9 km tile the nearest 0.25° [ERA5](https://doi.org/10.24381/cds.adbb2d47) grid point to its centre. Retrieve hourly total precipitation in mm via [Open-Meteo](https://open-meteo.com/en/docs/historical-weather-api) in UTC without elevation adjustment. The API supplies preceding-hour totals at 0.1 mm precision. The planned ERA5-Land endpoint did not supply precipitation. ERA5 is coarser than the [US AORC input](../s1_response/METHODS.md). The [rainfall control](rain_check.py) reuses the US 2025 ground labels, radar pixels and timestamps and changes only the rainfall series. This check was added after viewing the new comparison.

[radar_fields.py](radar_fields.py) averages the three seasonal VV medians in dB, requiring three passes per year. For the contrasts use only complete hours ending by the observation. Let $P$ be the last 48 hours of precipitation and $Q$ the preceding 96 hours. Compute median VV for $W$ when $P\geq5$, $M$ when $P\leq1$ and $Q\geq5$, and $D$ when $P+Q\leq1$ (mm). Require two passes per required state. Compare $M-D$, $(W+M)/2-D$ and $M-W$ with the previous positive directions. These are multistorm statistics. Radar-derived fields only need rainfall for sampled tiles.

## Statistics and limitations

[match.py](match.py) joins frozen scores to observations. [score.py](score.py) gives a pair one point for the right sign and half a point for a tied prediction. Absolute differences up to $10^{-12}$ count as ties. Observed ties are omitted. Main scores include both persistent and reversing pairs. [scores.csv](results/scores.csv) lists available and scored counts. [gains.csv](results/gains.csv) gives the first method minus its comparator, in fractions. Resample 36 km parents jointly with replacement 20,000 times with seed 191226. Percentile limits are 2.5% and 97.5%. Empty interval entries indicate fewer than two parents or a constant bootstrap statistic. Intervals do not account for residual dependence across parents in the same network.

[Persistence](results/persistence.csv) is the fraction of pairs whose observed signs agree in both years. To assess how predictor separation relates to persistence, compare every persistent pair with every reversing pair in each informative parent and network. Give one point if the persistent pair has the larger absolute predictor difference and half for ties. Average within network and parent, then equally across informative parents. The resulting AUC has a no-discrimination reference of 0.5. AUC measures separation, conditional accuracy measures direction. The local AUC has just three informative parents.

[replication.py](replication.py) groups stations at identical coordinates in an exploratory audit. For each pair with two or more locations per pixel, choose two per pixel by the greatest number of jointly observed month-days across both summers. Require 30 such dates. Check if all four choices of one station per pixel agree within each summer. This diagnostic cannot validate unmonitored parts of a pixel.

## Remote reproduction

Run from the repository root with the existing private sibling archives. Set `ISMN_ROOT` to the unpacked ISMN network folders. Keep the original network directory layout and use a fresh output directory for a different archive. The [previous Python environment](../s1_holdout/METHODS.md) supplies the dependencies.

```powershell
$base = 'Z:\Data_mat\SM_Disaggregation_VI\physical_order'
$work = 'C:\Users\WBD1\Documents\WD\sm-disaggregation-vi'
$env:PYTHONPATH = "$work\s1r_lib"
$env:OPENBLAS_NUM_THREADS = '1'
if (-not $env:ISMN_ROOT) { throw 'Set ISMN_ROOT to the unpacked ISMN archive' }
foreach ($stage in 'census','support','hand','physical','sat_history','weather','radar_fields',
                   'match','score','rain_check','replication','raw_audit','verify','figure') {
    & "$work\.venv\Scripts\python.exe" -B "physical_order\$stage.py" $base
    if ($LASTEXITCODE -ne 0) { throw $stage }
}
```

[raw_audit.py](raw_audit.py) independently reconstructs all eligible pairs and both seasonal differences from the original ISMN text. [verify.py](verify.py) checks HAND area integrals at all sampled pixels, every map band, the radar timing and precipitation masks, and all score totals. Private arrays, time series and maps stay on the research drive. The repository contains code, documentation and summaries with anonymized parent codes.
