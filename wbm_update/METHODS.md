# Daily state propagation and blockwise coefficient updates

## Data and splits

Use the archives of [the original station pilot](../pilot/README.md), [spatial transfer](../spatial_transfer/README.md), [fine recovery](../fine_recovery/METHODS.md), [Texas drydowns](../texas_drydown/METHODS.md), [36 km processing](../brf36/METHODS.md) and [the preceding WBM test](../wbm_vi/METHODS.md). The station clock, sensor quality control, production water balance model (WBM) and PGMN parent series are unchanged. The Texas production WBM clock uses the following midnight and Spain the preceding midnight. The Texas validation overlaps PGMN development in 2022. This is a retrospective reconstruction.

- Texas starts on 1 January 2021. Calibrate on 365 days of TxSON pixel contrasts and propagate continuously to 7 November 2022. Score only the 311 days of 2022. Each target 9 km area is excluded from both calibration and later station updates. A separate complete map using all 2021 training locations is retained for inspection.
- Both Spanish parents start on 1 January 2024. Initial coefficients use all Texas 2021 training locations. No Spanish station measurement enters the fixed or parent-only fits. For the station updates, repeatedly hold out the entire target 9 km area, including all dates. The additional Spanish evaluation starts separately in January 2023 with its own state. Data for 2024 never initialize 2023.
- Projection is applied to every 36 by 36 map. The earlier fine recovery benchmark used a land mask of 1,294 cells in southern Spain. All 1,296 cells enter the new projection, consistent with the previous WBM test. Validation uses identical sampled locations and dates across methods. A sample assembled across excluded-area fits is not a single conservative map.

## Inputs

**Vegetation.** The [lagged HLS implementation](../wbm_vi/inputs.py) averages same-day clear NDVI scenes. It uses only images preceding the target date. The persistent mean $P$ is fixed to the calendar year before simulation, 2020 in Texas or 2023 in Spain. $S_t$ is the trailing exponentially weighted mean with a 30-day half-life. $V_t$ is the most recent valid value. Recompute and compare all features with the previous archive.

**Atmospheric demand.** Retrieve the previous UTC day's [FAO-56 grass reference evapotranspiration](https://open-meteo.com/en/docs/historical-weather-api) from Open-Meteo at the centre of each parent. Request ERA5 explicitly, 0.25° nominal resolution, elevation downscaling disabled. Use $E_{t-1}$ in mm/day as a temporal proxy for potential evaporative demand. It supplies no independent 1 km spatial information. This is reference ET, distinct from actual evaporation and the ECMWF potential evaporation variable. Weather data from [Open-Meteo](https://open-meteo.com/) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), based on ERA5. Contains modified Copernicus Climate Change Service information. Cache the responses externally. The input table includes SHA-256 hashes of the little-endian double precision ET series.

**Rain and land.** Use [SoilGrids](https://soilgrids.org/) surface clay and sand fractions and bulk density, plus Copernicus DEM mean elevation and within-pixel relief. Use the existing NOAA MRMS 24 h maps ending at 11 UTC in Texas and PTI-grid Iberia v1.0 precipitation dated the previous day in Spain. The latter is approximately 2.5 km and retains that support after remapping. The alternate rain run uses Texas totals ending at 00 UTC and one additional day of lag in Spain. The 9 km rain control averages raw rain before nonlinear transformation. See [data provenance and original source links](../fine_recovery/METHODS.md).

## Model

Let $\mathcal C$ subtract the full map mean. Let $W_t$ be WBM storage as volumetric moisture, $C_t$ the AM SMAP L3 value with PGMN fills, and $\phi$ the parent porosity. Use daily steps. Define the six static features by centring $P$, clay, sand, density, elevation and relief, dividing respectively by 0.10, 0.05, 0.08, 0.05, 60 and 10, clipping each to ±3 and centring again. Multiply the resulting vector by 0.025 to obtain $z_i$. The four dynamic features are

$$
x_{it}=\frac{0.5}{0.10}\mathcal C\left(S_t,\; V_t-S_t,\;S_t-S_{t-30},\; S_t(E_{t-1}-4)/3\right)_i.
$$

Set the tendency to zero for the first 30 days. Daily rain $R$ in mm produces a centred pulse with a three-day e-folding time. The wetting coefficient is nonnegative.

$$
q_{it}=\exp(-1/3)q_{i,t-1}+0.012\gamma\,\mathcal C[\ln(1+R_t)]_i,\qquad b_i=B_i+z_i^\mathsf{T}\beta.
$$

The background $B$ is zero in the main experiment. The exploratory comparison imports the existing 9 km soil and elevation prediction. The common drying rate is the nonnegative log decline of WBM, with the first rate set to zero. Rate variation is constrained to a factor of three.

$$
k_{0t}=\max(0,\ln W_{t-1}-\ln W_t),\qquad
k_{it}=k_{0t}\exp\left[\ln(3)\tanh\left(x_{it}^\mathsf{T}\alpha/\ln(3)\right)\right].
$$

Write $a_{it}=\exp(-k_{it})$, including the common retention $a_{0t}$. Given current coefficients, the forecast is

$$
\theta^-_{it}=W_t+b_i+q_{it}
+a_{it}\left(\hat\theta_{i,t-1}-C_{t-1}-b_i-q_{i,t-1}\right)
+(a_{it}-a_{0t})W_{t-1}.
$$

Initialize with $W_0+b_i+q_{i0}$. Apply a common shift and clip to $[0,\phi]$, solving by bisection if necessary, to give $\overline{\hat\theta}_t=C_t$. Updating the offset changes the local equilibrium in the next forecast. No later observation revises a saved map.

The initial fit minimizes mean squared error in sampled spatial departures for unprojected trajectories, as in the preceding experiment. Use days with at least four observed training pixels, equal day weights, equal pixel weights within days, moisture scale 0.05 m³/m³ and an L2 penalty of 0.25 on dimensionless parameters. Bound coefficients to ±2 and rain to [0,2]. All fixed-model ablations are refitted on the same splits. The wetting coefficient remains fixed during the update experiment. The scales, bounds, penalty and update intervals are pilot choices.

## Feedback

After every 30 days, use only the just-completed block to adjust $\beta$, $\alpha$ or both. Carry the corrected state into the next block and condition on its initial value when differentiating. Use one of the following innovations.

1. **Parent.** Use $C_t-\overline{\theta^-}_t$ on native retrieval dates only. The merged variant also uses PGMN fill dates. Differentiating the projected mean would give zero. Even before projection the centred terms nearly cancel. For spatially uniform rates and no active bounds, the sensitivity of the forecast mean to a centred offset vanishes.
2. **Station.** Use the measured minus projected contrasts over non-target pixels, removing each day's sampled mean. Average colocated sensors before scoring. Require two or more non-target pixels, weight each day equally and never use the target area for updating its own forecasts.

Propagate derivatives through the recurrence. On a bounded projection set the derivative to zero for clipped pixels and subtract the mean derivative over free pixels from each free pixel. Let $J$ be the weighted derivative of predictions and $e$ the corresponding innovations, both normalized by 0.05 and the square root of the usable day count. For stations, also divide each day's rows by the square root of its sampled pixel count. Use the selected columns for parameter vector $p$, training prior $p_0$ and penalty $\lambda=0.25$.

$$
p_{\mathrm{next}}=\operatorname{clip}_{[-2,2]}\left[p+
0.5(J^\mathsf{T}J+\lambda I)^{-1}
\{J^\mathsf{T}e-\lambda(p-p_0)\}\right].
$$

Solve the linear system directly. Sensitivities in `updates.csv` are block averages of $0.05$ times the Frobenius norm of the respective columns of $J$. The effective degrees of freedom are the trace of the regularized influence matrix over all ten candidate columns. These diagnostics depend on parameter scaling and the prior. They are not a general identifiability theorem.

## Additional experiments and evaluation

In `reference.py` use the archived regional soil and elevation coefficients for the 9 km background. Set the new offset coefficients initially to zero. Keep the primary wetting coefficient in all rain variants. For the common-rate runs set $\alpha=0$, retaining the WBM rate. In `additional.py` allow no station correction, a single correction after the first 30 days, or repeated 30-day corrections to offsets alone. For 2023 the persistent vegetation mean uses 2022. There is no need for a new ET series because the rate multiplier is fixed to one. Verify the Spanish observation extraction against all 6,005 original 2024 matches. This additional year has different dates at the same sites and has appeared in earlier regional calibration work.

Spatial MSE is the population variance of model minus observation over paired pixels each day. Require three pixels per parent or two per local area. Average equally over qualifying local areas within a day, days within a parent, then parents. For changes use only adjacent dates at the same pixels. Skill is one minus the ratio of MSEs. CSV values are fractions. Temporal RMSE, ubRMSE and correlation are medians over stations with 30 or more pairs. Intervals use 5,000 paired circular 30-day resamples, with shared indices in the Spanish parents and seed 20261218 plus year. They condition on the fitted trajectories and sampled sites. They omit parameter uncertainty, selection effects and multiple testing. For the ten Texas storms use [the earlier log-rate definition](../wbm_vi/METHODS.md) and 5,000 whole-storm draws.

## Reproduction

Run with Python 3.12, the existing private sibling archives and the same PGMN product directory. The first run requests three ERA5 time series. Use an external output directory and keep the archived inputs unchanged.

```powershell
$base = Join-Path $env:SM_EXPERIMENT_ROOT 'wbm_update'
python -m pip install -r fine_recovery/requirements.txt
python -B wbm_update/drivers.py $base $env:PGMN_PRODUCT
if ($LASTEXITCODE -ne 0) { throw 'drivers' }
foreach ($step in 'experiment','assessment','storms','reference','additional','verify','figures') {
    python -B "wbm_update/$step.py" $base
    if ($LASTEXITCODE -ne 0) { throw $step }
}
```

`*_maps.npz` contains complete daily maps for selected simulations. Reshape a row to 36 × 36 in C order. Fields ending in `__decay` or `__offset` contain physical parameter maps. Single suffixes `_k` and `_b` in method names identify moisture predictions with just one coefficient group updated. Individual observations, training coefficients, fold samples, maps and update histories remain external.

The verification script checks gradients against finite differences, excluded regions, forecast timing after perturbing later observations, uniform-rate cancellation, full-map bounds, mean conservation, a reconstruction of map samples and parameter fields, and the pairwise identity for spatial MSE. The main run also reproduces the preceding WBM and earlier soil and rain benchmark scores on their original support. A complete replay from the cached source series reproduced all twelve aggregate CSV files byte for byte. The largest discrepancy between the analytic and numerical derivatives was below 2 × 10⁻¹¹.
