# Daily BRF protocol

## Product and stations

Use the 2020 to 2024 production archive of [PGMN](https://github.com/steelpl/PGMN) on the nominal 36 km EASE-Grid 2.0 grid. The gap-filling system was trained through May 2022 with validation through December 2022. The new calibration uses the first three calendar years. Hold out 2023 and 2024 for evaluation. The filter is a daily adaptation of the T2 procedure in [Sinha et al. (2024), section 2.5](https://doi.org/10.1029/2022WR034019). The original study concerns three-hourly SMAP L4. This evaluation uses morning SMAP L3 with model fills.

The file search covers 18 candidate ISMN networks and returns 1,676 files in 681 grid cells. Restrict the separate-file search to shallow sensors with a nominal lower depth near 5 cm and the filename pattern in `stations.py`. Accept quality flag G, hourly UTC times and values in [0,1]. Project to EPSG 6933 and verify the row and column mapping against the production grid. Sample on the recorded SMAP scan second, using the training-period median scan time on fill dates. Interpolate between valid bracketing hours, average sensors at one station and retain the same stations throughout each event. Point measurements can undersample a footprint.

Require 60 native days and 900 merged days in the calibration years. Use MSWEP from the production forcing archive. Primary rainfall totals end at 00 UTC on the labelled morning date. The production-clock variant advances rainfall by one day in cells with most training scans at or after noon. The WBM series uses that production convention in all comparisons. Check agreement where physics patches overlap. Production timing can include forcing after the observation.

## Drydowns and transfer

Start at over 5 mm of daily rain followed by at least four days with at most 2 mm per day. Stop at the next wetter day, the end of the year or seven elapsed days. Start in April through October north of the equator or October through April south of it. This seasonal proxy has no explicit frozen-soil screen. Require complete product and reference matches. On the five to eight daily observations fit

$$
\theta(t)=f+(\theta_0-f)\exp(-kt).
$$

Fix the start to the first value. At each rate minimize squared error over $0\le f\le\min_t\theta(t)$. Search over 0.0001 to 4 day⁻¹, then require net decline, $R^2>0.70$ and $1/90<k<3.999$. The primary correction is activated by product quality alone. A failed fit retains the merged observations. Reference fits are used to form the calibration library and secondary comparisons of paired parameters.

The calibration pool contains 1,311 jointly acceptable network-cell windows with at least 90 valid calibration day pairs at the location. For each target network, remove that entire network and its test cells from calibration. If multiple networks remain in a donor cell, prefer the one with greater training coverage. Remove donors closer than 108 km to the target. Standardize mean product moisture and rainfall using the available donors. Take the nearest 125 in that space and augment with available cells sharing the sign of the inverse-rank-weighted mean donor bias. The realized minimum separation was 108.085 km, with 616 to 1,028 training events per active target in the main analysis. [Support](results/support.csv) · [Donor audit](results/filter_audit.csv)

## Joint correction and reconstruction

Empirically map each product marginal to its training reference. Use midranks for ties, linear interpolation and constant tails. Apply a covariance transformation to the two columns $(k,\theta_0)$ using upper Cholesky factors of the sample covariances. For centred row vectors the right multiplier is $R_s^{-1}R_g$. Centre each query individually with the augmented training mean. Restore the reference mean, remap the marginals and reapply bounds. Stop if the decrease in mean standardized Euclidean distance is below 0.0005, with a 50-iteration safeguard. The median was two iterations. Retain the original rate for mapped rates outside [0,1.2]. Cap original starting moisture at 0.60 for mapping and constrain the adjusted value to [0.01,0.60] and a change of at most 0.10 m³/m³.

Shift the fitted asymptote by the starting-moisture correction to preserve amplitude. Clip negative predictions at zero, affecting 14 BRF windows in the primary analysis. Controls include marginal mapping alone, reversed variable order, all eligible donors, individual parameter corrections, retention of the residuals of the original fit and the WBM controls. The rate-first triangular mapping can leave rate predictions close to marginal mapping.

For the additional five-day tests, shift a proposed profile to the observed **merged product** mean and enforce nonnegativity while preserving the sum. The gap-only variant adjusts free entries only. The historical reference curve averages all warm-season calibration windows within each donor network-cell, then cells within networks, then networks. It excludes the target network, the target network's primary evaluation cells and donors within 108 km. No target ground observation enters the predictions.

## Scoring

Use at least three test events per network-cell and five such cells per network for the main sample. This gives 238 network-cell memberships, 226 physical cells, 39 blocks and 1,777 windows. The broader test includes 1,900 windows in 283 cells across ten networks. Day 0 is the initial moisture. Score daily levels on days 1 to 4, all four consecutive changes, and total decline between day 0 and day 4. Average squared errors over days, windows, cells and then networks with equal weights at each step. Skill is one minus the ratio of paired MSEs. Tables store fractions.

For 5,000 paired spatial Bayesian bootstrap draws use one exponential weight per 5° geographic block shared across networks, and renormalize within each network. The seed is 20261218. Intervals are the 2.5th and 97.5th percentiles. They condition on the retained networks and fitted library. Common storms and large-scale correlations may remain. The station-level comparisons do not establish unbiased footprint truth or 1 km spatial skill.

## Reproduction

Use Python 3.12 with an external experiment root, a separate-file `ISMN_ROOT` and `PGMN_PRODUCT` pointing to `PGMN_Gapfill_EASE36/product_training_v1`. Supply `grid.mat`, `SM_SMAP_am_PGMN.mat`, `forcing` and the `SMAP_am` physics patches. The companion `AnalysisReady_SM_EASE36/scantime_SMAP_am.mat` sits beside the `PGMN_Gapfill_EASE36` directory. Start a new external directory after an input revision.

```powershell
$base = Join-Path $env:SM_EXPERIMENT_ROOT 'brf36'
python -m pip install -r fine_recovery/requirements.txt
python -B brf36/stations.py $base $env:ISMN_ROOT
if ($LASTEXITCODE -ne 0) { throw 'stations' }
python -B brf36/grids.py $base $env:PGMN_PRODUCT
if ($LASTEXITCODE -ne 0) { throw 'grids' }
foreach ($step in 'windows','predict','score','shapes','diagnose','verify','figures') {
    python -B "brf36/$step.py" $base
    if ($LASTEXITCODE -ne 0) { throw $step }
}
```

The checks compare accepted primary fits against 2,001 trial rates, perturb the test reference columns, replay forecasts, verify donor and rainfall restrictions, reconstruct nested MSEs, check the covariance transform and ensure exact retention of native measurements for the gap-only models. A repeat from cached inputs reproduced all 15 aggregate CSV files byte for byte. Keep individual records, time series and donor assignments outside Git.
