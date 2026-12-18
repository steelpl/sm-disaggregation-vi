# TxSON drydown protocol and reproduction

## Question and scope

We tested the prerequisites for extending a bivariate recursive filter (BRF) to spatial disaggregation. [Sinha et al. (2024)](https://doi.org/10.1029/2022WR034019) jointly adjust initial moisture and the rate of recession in SMAP L4 drydowns. [Sinha et al. (2026)](https://doi.org/10.1016/j.jhydrol.2026.135538) extend this idea to reconstruct time series. Our tests use daily SMAP L3 with [PGMN](https://github.com/steelpl/PGMN) fills and three-hourly station samples. This pilot estimates the signatures, tests their predictability and evaluates the merged parent. It does not train the original BRF or perform quantile mapping.

One 36 km EASE-Grid 2.0 parent (`r101c218`) contains 1,296 nominal 1 km cells nested in sixteen 9 km areas. The [original pilot](../pilot/README.md) defines the coordinates, ISMN matching, HLS inputs and parent archive. The [fine-scale study](../fine_recovery/METHODS.md) describes the soil, terrain and rainfall inputs. This study reuses the same network. All tests are exploratory.

## Event selection

1. Use 1 January 2021 to 7 November 2022. Use 2020 for historical descriptors. Read 5 cm TxSON observations with ISMN flag G and values between 0 and 1. Reproduce the original 9,599 matches in 2022. The corresponding 2021 count is 12,539.
2. Use [NOAA MRMS](https://registry.opendata.aws/noaa-mrms-pds/) MultiSensor QPE Pass 2 24 h totals ending at 11 UTC. Extend the earlier 342 records with 334 earlier dates using the same grid and GRIB checks. Two previously reconstructed dates use contiguous shorter accumulations. There are no gaps. Define a common start day by parent mean precipitation above 5 mm. End before the next day above 2 mm, before a data or calendar-year boundary, or after seven elapsed days. Require at least four elapsed days. The station time series never determine the start.
3. For local comparisons, require the same rain thresholds at each sampled pixel throughout the window. Require observations at 12 UTC on days 0 through 4. Use the first post-rain sample as θ₀. Measure four-day decline as θ₀ minus the sample on day 4, including negative values. These two metrics include all eligible windows regardless of the recession fit. The parent comparison uses all continuously reporting stations in the footprint.
4. Estimate the exponential recession from 12 UTC on the first day at three-hour increments through 12 UTC on the last day. Require both endpoints, at least 80% coverage, nonconstant values and net drying. The minimum four elapsed days supply at least 27 observations under this rule. Use the observed start value and fit

$$
\theta(t)=\theta_f+(\theta_0-\theta_f)\exp(-kt).
$$

At each trial rate, obtain θf by least squares constrained to [0, minimum observed water content]. Minimize squared error for k between 0.0001 and 4 day⁻¹. Retain R² above 0.70 and 1/90 < k < 3.999 day⁻¹. The broad upper bound is a numerical safeguard. Flag asymptotes at either bound. This adaptation synchronizes windows for all sites. A delayed start checks sensitivity to peak timing. The daily comparison uses complete 12 UTC subsamples, including the endpoints. These observations overlap the three-hourly fits.

## Spatial tests

**Recurrence.** Average station values within each 1 km pixel. Centre each storm separately over sampled pixels in the parent (at least six) or in each 9 km area (at least two). The median of the sample SDs measures spatial spread. Correlate annual mean departures across pixels with at least three storms in each year. Repeat at stations and with log rates. For joint correlations, require both parameters at the same stations. Average centred second moments over pixels, then areas for the local test, then storms. Compare initial moisture departures after subtracting the 2020 station median at 12 UTC, using the same sample with at least 180 good days.

**Transfer.** For each target and test area, fit ridge regression to 2021 storms excluding that 9 km area. Require at least six remaining training pixels per storm. Centre training responses and predictors separately within each training storm. Scale predictors by weighted RMS with equal storm weights, equal pixel weights within storms and a penalty of 0.25. Predict 2022 contrasts using only covariates with the sampled storm as the feature origin. Combine held-out predictions, then centre predictions and observations separately. The local score additionally requires at least two pixels per area. Predictions are evaluated conditional on sampled pixels and eligible storms. The historical benchmark uses a pixel's own mean 2021 departure and requires previous local measurements.

- Soil predictors are SoilGrids surface sand, clay and bulk density. Terrain uses mean elevation and relief from Copernicus DEM.
- Vegetation uses mean clear HLS NDVI during 2020 and the last valid scene strictly preceding each storm. No future image enters the features.
- Rain predictors use log(1 + mm) on the start day and over the previous seven days where available. For the first storm no earlier 11 UTC total is in the archive. The prior term is constant for this storm and drops out on centring.
- Sensitivities include a 00 UTC rainfall cutoff, a one-day delay, four-day windows, a lower limit from 2020 station minima where available, daily fits, March to October, R² above 0.85 and storms with an SD of log(1 + rain) at most 0.35 across eligible stations. Transfer checks include single-pixel exclusion, penalties of 0.05 and 1.0, and fits away from asymptote bounds.

**Scoring.** Average squared errors over pixels, then eligible areas if applicable, then storms. CSV scores are fractions equal to one minus MSE divided by reference MSE. Positive values indicate improvement. Estimate percentile intervals using 5,000 whole-storm resamples with seed 20261218. For recurrence, resample each year separately and retain draws with at least four paired sites and at least 75% of the original matched support. For transfer, resample the held-out storms at fixed fitted coefficients. The intervals condition on this geography and do not cover regional transfer, parameter selection or multiple comparisons.

## Parent and source transition checks

Compare the merged archive with a TxSON reference from stations valid on every day of each window. Average stations within pixels, then weight sampled pixels equally. A separate calculation gives equal weight to sampled 9 km areas. Use original SMAP scan times (12 or 13:30 UTC) and 13:30 UTC on filled days with both bracketing hours valid. Fit the same daily exponential model to both series. Report the joint quality subset for k and the unfiltered estimates as a sensitivity.

The production PGMN code assigns observations at or after 12 UTC to the following midnight. Confirm the one-day offset in the two overlapping patches and verify that their daily water balance outputs agree. Compare both at the production offset and at the previous midnight. The WBM and PGMN training period extends through May 2022, with model validation through December 2022. The external station comparison uses an overlapping model period. Five storms occur after fitting. The separate spatial regression uses 2021 for fitting only.

Group consecutive days by the SMAP or PGMN flag. The paired comparison takes the mean absolute error of daily changes separately on transitions and on consecutive same-source days in each storm, then averages the differences. The WBM control uses the same flags to mark dates. Also compare fixed 12 UTC and next-midnight ground observations, exclude the first daily step, and require both the 11 UTC and following 00 UTC rain totals to stay at or below 2 mm after onset. These are diagnostic comparisons, with no experimental assignment of source.

The anchored estimate equals the merged value at onset plus the change in WBM since onset. Compare the same first four elapsed days in all windows. This is a retrospective check with no fitting. It cannot improve on WBM for changes because the differences are identical by construction.

## Reproduction

Use Python 3.12 and the earlier [pinned packages](../fine_recovery/requirements.txt). Start from the repository root with the following external directories.

- `SM_EXPERIMENT_ROOT` contains the completed `pilot_1km` and `fine_recovery` archives. They include the TxSON inventory, `coarse.mat`, `vi.mat`, original matches, land fields and both earlier MRMS caches.
- `ISMN_ROOT` contains the TxSON separate-file export. `PGMN_PRODUCT` contains `SM_SMAP_am_PGMN.mat` and the `SMAP_am` patch directories with `patch.mat` and `physics.mat`.

```powershell
$base = Join-Path $env:SM_EXPERIMENT_ROOT 'texas_drydown'
python -m pip install -r fine_recovery/requirements.txt
foreach ($step in 'rain','prepare','events','repeat','transfer_tx','parent_tx','clock_tx','diagnostics','figures','verify_tx') {
    $extra = @()
    if ($step -eq 'prepare') { $extra = @($env:ISMN_ROOT) }
    if ($step -in 'clock_tx','diagnostics') { $extra = @($env:PGMN_PRODUCT) }
    python -B "texas_drydown/$step.py" $base @extra
    if ($LASTEXITCODE -ne 0) { throw $step }
}
```

The verification script checks every accepted primary recession fit against 3,001 candidate rates, perturbs held-out labels to test prediction independence, and recomputes spatial losses from pairwise differences. Repeating the pipeline with cached rain inputs reproduced all thirteen aggregate CSV files and both figures byte for byte. Keep the station series, fitted event records and daily precipitation outside Git.
