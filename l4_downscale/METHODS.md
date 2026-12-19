# Nested 1 km experiment

## What is held out?

Each morning the observed 36 km constraint is the native AM SMAP L3 value or its PGMN gap fill. The daily 1 km state uses earlier L4 fields, vegetation, antecedent rain and the WBM trajectory. The scoring step reads the withheld ISMN values. We retained the [existing quality screen, pixel assignment and AM matching](../independent_recovery/METHODS.md). The models are tested in three groups.

| Group | Test summer | L4 summers | Role of ISMN |
|---|---|---|---|
| External, six SNOTEL, two SOILSCAPE and one XMS-CAT parent | 2024 | 2021 to 2023 | No labels from these networks in the proposed fits |
| Repeat, two REMEDHUS parents | 2024 | 2021 to 2023 | Earlier experiments examined these sites |
| Texas, one TxSON parent | 2022 | 2019 to 2021 | Earlier Texas data informed the coefficients, a temporal check at a known location |

All groups use 1 May for initialization and 1 June to 30 September for scoring. No score combines Texas with the other groups. The selection of these sites and earlier comparisons informed this exploratory experiment. The primary 2024 sites were previously studied. They do not represent a fresh geographical sample.

## Inputs

- **Parent and forcing.** Use the daily morning series, parent porosity, WBM and MSWEP V2.80 fields from the [frozen independent recovery archive](../independent_recovery/reconstruct.py). The existing time matching applies to all methods. Rain ends at the start of the current UTC day. A day with an impossible or missing constraint is excluded for all methods and the dynamic residual is reset. The underlying MSWEP grid is about 0.1°. Sampling at 1 km does not create independent rainfall information in each pixel.
- **L4 history.** From NASA SPL4SMGP.008, use the three-hourly `Geophysical_Data/sm_surface` field at 07:30 UTC in Spain and 13:30 UTC in the US. Read June through September of each preceding year. Each 36 km EASE-Grid 2.0 parent has 16 equal-area children. We require complete data in every 4 × 4 window and check the 2023 slices against the [previous extraction](../l4_recovery/METHODS.md). The [manifest](results/l4.csv) covers 732 newly retrieved granules and 244 previously cached granules. The earlier Texas summers need only the US time. No L4 field from the evaluation year enters a site's estimate. A point's earlier L4 series is available in this scenario, so this tests historical transfer at the same grid locations.
- **HLS.** For the 2024 dynamic branch, start with the [previous year's monthly quality-screened NDVI](../local_bias/METHODS.md). Use the middle of each historical month as the nominal date. From April through September choose the first HLS-VI S30 or L30 observation per tile in each of days 1 to 10, 11 to 20 and 21 through month end with at least 75% spatial coverage and at most 35% cloud. A qualifying acquisition need not exist. Use original acquisition dates and the matched Fmask. Assign each nominal pixel to its most interior tile, exclude invalid, cloud, adjacent cloud, shadow, snow, water and high aerosol flags, then require a positive pixel mean and at least 50% valid native data. [Current selections](results/hls.csv)
- **Texas optics.** Use the archived [TxSON pilot](../pilot/README.md) HLS acquisitions in 2021 and 2022, retaining their dates. The Texas sample has a different optical sampling frequency.
- **Station reference.** The earlier archive matches quality flag G shallow ISMN observations around 5 cm depth to the actual or estimated AM time, with one value per nominal 1 km pixel. A ground sensor samples a much smaller volume than a pixel. Point errors, site effects and genuine spatial variation all contribute to the score.

## Nested reconstruction

Let $C_t$ be morning parent moisture, $W_t$ the daily WBM reference, $\phi$ the archived parent porosity and $P_m$ the least-squares projection to mean $m$ with every value in $[0,\phi]$. For each 9 km tile $j$, let $A$ average its 81 equal-area 1 km pixels, and $U$ repeat each tile value at its pixels. The local contrast operator is $D=I-UA$. Pixel spacing is approximately 1,000.895 m in EPSG 6933.

### 1. Estimate the persistent 9 km component

For every historical morning, remove the spatial mean from the L4 field $L$. Give each of the 366 days equal weight.

$$
H_j=\frac{1}{366}\sum_{d\in\mathcal H}\left(L_{jd}-\frac1{16}\sum_{\ell=1}^{16}L_{\ell d}\right).
$$

The previous-year control uses only the last 122 days in this seasonal archive. The monthly variant uses each calendar month's mean of three years, with the June pattern for May spin-up. No coefficient is fitted to the evaluation years. [Historical spread](results/pattern.csv)

For daily MSWEP rainfall $R_{it}$, form the filtered pulse $q_{it}$ from the earlier study. Subtract the parent mean of $\log(1+R)$ and use the frozen 2021 Texas rainfall coefficient $\gamma$.

$$
q_{it}=e^{-1/3}q_{i,t-1}+0.012\gamma\left(\log(1+R_{it})-\overline{\log(1+R_t)}\right),
\qquad Q_t=P_{C_t}(W_t+H+Aq_t).
$$

The spatially common WBM level is absorbed by the shift in the projection. The WBM contributes spatial information through differential drying below 9 km.

### 2. Propagate drying deviations within a tile

Use the earlier [WBM and HLS rate fit](../wbm_vi/METHODS.md) from Texas in 2021. Keep the coefficients frozen for all groups. Let $P$ be the previous year's mean NDVI, $V_t$ the latest valid NDVI strictly before day $t$, and $S_t$ the average of earlier observations weighted by $2^{-\mathrm{age}/30}$. Missing history falls back to the previous-year pixel or parent mean. The code recomputes a shortened time series to verify that deleting future optical data leaves past predictors unchanged.

$$
x_t=D(P,S_t-P,V_t-S_t)/0.10,\qquad k_{0t}=\max(0,\log W_{t-1}-\log W_t),
$$

$$
k_{it}=k_{0t}\exp\left[\log(3)\tanh\left(\frac{0.5x_{it}^{T}v}{\log(3)}\right)\right],
\qquad a_{it}=\exp(-k_{it}).
$$

The transferred rate-only vector $v$ is approximately $(-0.11834,0.12333,0.04451)$. The multiplier on drying ranges from one third to three. Wetting gives zero effective drying. Start with zero residual and zero drying on the first day. For the main `multi_rate` reconstruction,

$$
r^-_{it}=a_{it}r_{i,t-1}+(a_{it}-e^{-k_{0t}})W_{t-1},
$$

$$
\theta_{j,t}=P_{Q_{jt}}\left[(W_t+UH+Dq_t+r^-_t)_j\right],\qquad
r_t=\theta_t-UQ_t-Dq_t.
$$

This feeds only the corrected dynamic departure into the next forecast. The static pattern is added once per day. The 9 km estimates and the 36 km parent mean are preserved even when a pixel reaches a bound. The `joint_vi` variant includes the transferred VI offset inside each tile and removes it again from the feedback residual.

### 3. Compare matched controls

| Key | Definition |
|---|---|
| `uniform` | Copy the parent into every 1 km cell |
| `original` | Native 36 × 36 MATLAB VI inversion with corrected time index, bounded final projection |
| `common`, `transfer` | Previous common-rate reference and alternative regional rainfall memory |
| `joint`, `separated` | Archived joint soil, terrain and VI bias model, and nested soil background plus VI detail from the preceding studies |
| `previous_year`, `past_only` | Single or three-summer L4 field with no local dynamics |
| `one_rain`, `multi_rain` | One or three summers with identical rain, no vegetation innovation |
| `one_rate`, `multi_rate` | One or three summers with the same rain, vegetation rate and feedback |
| `monthly` | Three years of calendar-month patterns instead of a single seasonal mean |
| `no_rain`, `no_memory` | Remove rainfall, or discard the previous residual each day |
| `no_history`, `half_history` | Use the earlier static soil and elevation field or its equal mixture with the L4 contrast |
| `joint_vi`, `quarter_rate` | Transfer the earlier joint bias and rate fit, or multiply the rate coefficients by 0.25 |
| `past_vi` | Add the earlier network-excluded within-tile VI offset to `multi_rain` |

The earlier `joint`, `separated` and `past_vi` are available only for the 11 parents tested in 2024. The original MATLAB branch follows the [previous inversion](../l4_recovery/run_original_l4.m), with parameters re-estimated at the new pixel resolution. Fit the parent relation in 2021 to 2023, or 2020 to 2021 in Texas, and run from 1 January of the evaluation year. Linearly interpolate the existing monthly HLS series separately for fitting and retrospective evaluation, using endpoint extension and the parent curve for pixels with no historical values. The inversion may use later optical observations, while `multi_rate` uses only earlier observations. The matched ablations isolate the new terms more closely than this broad algorithm comparison. [Fit periods](results/baseline_inputs.csv) and [fitted parameters](results/inversion.csv)

## Paired evaluation

We report volumetric water content in m³/m³. For each group of observed cells, define $e_i$ as prediction minus observation. The daily spatial loss equals $\sum_i(e_i-\bar e)^2/n$. Relative skill is $1-\mathrm{MSE}_{candidate}/\mathrm{MSE}_{reference}$. Average losses before computing the ratio. The independent verification sums squared differences of errors over all distinct pairs and divides by $n^2$.

- `spatial` requires at least three observed pixels per parent-day. Average equally over days within a parent and then equally over parents. `absolute` retains mean errors on the same support. `between` and `within_weighted` split the spatial loss into variance between observed tile means and residual variance within those tiles, weighting each by its number of measured pixels. The two terms add to the full spatial loss each day.
- `within9` requires two or more observed pixels in one tile. Take the average loss across eligible tiles of a parent on a day, then days, then parents. The sampling and weights differ from `within_weighted`. This directly tests the 1 km contrasts an unmodified 9 km field cannot produce.
- `change` and `within9_change` require valid measurements of the same pixels on consecutive days. Apply the same respective spatial losses to first differences. A uniform spatial change gives the null model. The strengths of the average pattern and daily response can differ.
- `temporal.csv` uses each pixel with at least 30 matches. Average its time-series RMSE, unbiased RMSE, Pearson correlation and bias over pixels, then over parents. Temporal RMSE uses these different weights from the pooled absolute RMSE. `subsets.csv` includes native and PGMN-filled mornings, positive WBM drying versus zero drying, and a sensitivity test with valid HLS observations within the preceding 15 days.
- `networks_equal` gives the represented networks equal weight, then divides each network's weight equally among its eligible parents. `omit_*` removes a network. The assessment of within-tile skill excludes parents with no eligible pairs. Some nominal pixels share several station records, and many pairs share the same stations.
- Report 5,000 paired resamples of circular 30-day blocks, synchronized across parents within each group. The external sample also has 14- and 45-day sensitivity tests and whole-parent resampling. Seeds are 20261219 plus block length for dates and 20261219 for parents. The 2.5th and 97.5th percentiles describe variability conditional on the fitted models. Shared environmental conditions and the small number of networks limit geographical inference.

## Reproduction

Run on the analysis host in the repository root with the existing Python 3.12 project environment and MATLAB R2025b. The new private directory `$b` must be a sibling of `independent_recovery`, `local_bias`, `l4_recovery`, `wbm_vi`, `wbm_update`, `spatial_transfer` and `pilot_1km`. These linked experiments describe the associated inputs. The host needs authorized NASA Earthdata access for uncached granules. Use the existing numerical and geospatial dependencies, including h5py, pyproj and rasterio.

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
python -B l4_downscale/history.py $b 10
python -B l4_downscale/optical.py $b
python -B l4_downscale/baseline.py $b
matlab -batch "addpath('l4_downscale'); run_vi_1km('$b')"
python -B l4_downscale/pattern.py $b
python -B l4_downscale/veg.py $b
python -B l4_downscale/solve.py $b
python -B l4_downscale/score.py $b
python -B l4_downscale/verify.py $b
python -B l4_downscale/export_grids.py $b
python -B l4_downscale/figure.py
```

The private `geotiff` directory contains the common, three-summer rain and three-summer rate maps. One GeoTIFF covers a 36 × 36 parent, with 122 date-labelled bands, a source flag (1 native, 2 filled) and −9999 for unavailable days. Float64 arrays are retained separately. The repository contains public scene identifiers and aggregate outputs. Coordinates, station observations and rasters stay on the data host.

## Data sources

- Reichle, R., De Lannoy, G., Koster, R. D., Crow, W. T., Kimball, J. S., Liu, Q. & Bechtold, M. (2025). *SMAP L4 Global 3-hourly 9 km EASE-Grid Surface and Root Zone Soil Moisture Geophysical Data*, Version 8. NASA National Snow and Ice Data Center DAAC. [doi:10.5067/T5RUATAQREF8](https://doi.org/10.5067/T5RUATAQREF8). Accessed 19 December 2026. Subset and times above. [NASA product details](https://nsidc.org/data/spl4smgp/versions/8)
- Kim, S., Balakrishnan, K., Liu, Y., Johnson, F. & Sharma, A. (2017). Spatial disaggregation of coarse soil moisture data by using high-resolution remotely sensed vegetation products. *IEEE Geoscience and Remote Sensing Letters*, 14, 1604 to 1608. [doi:10.1109/LGRS.2017.2725945](https://doi.org/10.1109/LGRS.2017.2725945).
- The [PGMN repository](https://github.com/steelpl/PGMN) describes the underlying gap filling. See [ISMN](https://ismn.earth/en/), [HLS](https://hls.gsfc.nasa.gov/) and the linked prior experiments for ground observations, HLS-VI v2.0 and MSWEP V2.80.
