# External validation methods

## Inputs and selection

Use the archived [ISMN](https://doi.org/10.5194/hess-25-5749-2021) separate files and [existing project inventory](../independent_recovery/README.md). [screen.py](screen.py) reprojects the stored coordinates to EPSG 6933 and checks the 36 km cell, 9 km tile and 1 km pixel. Select records within 24 to 49 N and 125 to 66 W, lower depth 0.049 to 0.051 m and upper depth at most 0.051 m. Exclude TxSON and Texas cell 101218. No cross-network pairs. The [screen](results/screen.csv) found 39 network and parent combinations with two pixels in a tile, 23 with archived WBM fits. This search covers the project's inventory. Previous studies may have examined these locations for other purposes. They did not enter Texas M2 development or parameter selection.

[extract.py](extract.py) uses the [BRF parent archive](../brf36/METHODS.md) and the existing subset under `independent_recovery`. It compares overlapping records, checks PGMN code against the production source archive and reads the archived WBM parameters. [replay.m](replay.m) follows the [Texas calibration reconstruction](../texas_m1/METHODS.md) at the archived quantile in each cell. All native observations map to the following midnight on the original training clock. No ISMN data enter the loss equation. The maximum difference from any [archived WBM trajectory](results/physics.csv) is below $5\times10^{-8}$ m³/m³.

Use daily 24 h [MRMS MultiSensor QPE Pass 2](https://registry.opendata.aws/noaa-mrms-pds/) ending at 11 UTC. [archive.py](archive.py) reuses national GRIBs from the [Texas studies](../texas_drydown/METHODS.md), caching new ones on the data drive. For 29 June and 8 July 2022, sum consecutive 12, 6, 3, 1, 1 and 1 h totals. [radar.py](radar.py) checks accumulation time and units, treats negative codes as missing and area-averages the 0.01 degree grid to 36 by 36 nominal 1 km pixels (1,000.9 m spacing). The [rain table](results/rain.csv) shows complete remapped fields. Reprocessing Texas for the 676 overlapping days reproduced the prior fields within $2\times10^{-10}$ mm.

Use the recorded SMAP morning time for native dates and the parent median native time through May 2022 for filled dates. Require flag G and volumetric soil moisture in [0,1]. Use exact hourly measurements or interpolate between two valid bracketing hours. Average valid sensors within a station. [Station checks](results/stations_check.csv) independently parsed 136 raw files for 98 stations. These are screening counts. The number used for each score depends on the target and summer.

## Fixed model

[soil.py](soil.py) verifies the [original ISRIC source checksum](../simple_offsets/retention.py), averages the 0 to 5 cm water retention at 33 kPa onto the same grid and converts to volumetric fractions. [depth.csv](results/depth.csv) gives coverage and the range of effective depths. In the supplemental run only, use each parent's mean mapped retention for up to 1% missing pixels where all sampled positions have valid soil data. This affects one to three pixels per supplemental parent.

For parent porosity $\phi$, effective depth $Z_0$ and local retention $F_i$, put $D_i=\phi-F_i$. M1 uses $Z_i=Z_0$, M2 uses $Z_i=Z_0\overline D/D_i$. This is the [Texas M2 hypothesis](../texas_m2/METHODS.md). No coefficients are fitted in transfer. The harmonic mean is $Z_0$. The map supplies a proxy for sensitivity to rain. It does not measure soil thickness.

[model.py](model.py) calls the [original M1 solver](../texas_m1/balance.py) for all 92 runs. Start at uniform AM moisture on 1 January 2021 and carry the corrected state through 30 September 2024. Apply $P_i/Z_i$ and the archived local-parent loss curve before enforcing the prescribed PGMN-filled SMAP mean with a bounded shift. Aggregate the same daily MRMS map to aligned 9 km blocks for the coarser forcing. Bounds are 0.02 and $\phi$. There were 26 infeasible parent-days across 23 parents. For continuity the nearest feasible boundary sets the state on these days. Exclude each such day and the next 30 days from reference and score calculations. Mean errors in [conservation.csv](results/conservation.csv) refer to these feasible targets. A volumetric mean constraint alone does not close the depth-weighted water budget.

## Targets and weights

[matches.py](matches.py) applies the [prespecified sample](PROTOCOL.md). Average stations in each pixel after constructing the target. `level` is the morning value. `change` uses consecutive matched mornings at the same station, including the preceding 31 May where available. `anomaly` removes the station's previous June-to-September mean departure from the simultaneous parent plus the common reference parent mean. Require 60 valid prior observations. Each model subtracts its own mean on the full common feasible reference calendar.

[Supplementary tests](SUPPORT.md) pool earlier summers beginning in 2022. `earlier` uses station-matched dates to compute both observed and model departures from the parent. Different station gaps can then produce artificial spatial contrasts even for M1 with 9 km rain. This was identified during a zero-contrast check. The additional `earlier_common` diagnostic uses the common model calendar to prevent this effect. Neither substitutes for missing primary results.

Within each day subtract the mean of the reporting pixels from observations and model estimates separately. The daily spatial MSE is the pixel mean of squared differences between these contrasts. Require three pixels in a 9 km tile (`local3`), two in a tile (`local2`), or three across a 36 km parent (`parent`). Each unit needs 60 eligible days per summer. [Eligibility](results/support.csv) is target-specific. A missing combination in [summary.csv](results/summary.csv) means no eligible units. The number of unit-days counts days separately for each qualifying tile or parent.

[compare.py](compare.py) averages daily MSE over time within each unit, then equally over eligible tiles within a parent-summer, then over summers within a parent, then over parents. Take the square root for spatial RMSE. This weighting accommodates unbalanced coverage. Texas historical scores gave tiles equal weight within each day. The [decomposition](results/decomposition.csv) uses the original weights to project centred pixel errors onto their time means. Mean and varying contributions sum to total skill, following [Texas M2](../texas_m2/persistence.py).

`m9` and `m1` denote M1 at 9 and 1 km rainfall resolution, `z9` and `z1` denote M2, and `uniform` assigns the parent to all pixels. Skills are fractions $1-\mathrm{MSE}_{model}/\mathrm{MSE}_{reference}$. `complete` uses full soil maps, `supplement` uses only the four partly covered candidates and `expanded` combines them. For example, to reproduce the main comparison select `level`, `local3`, `complete` and the pairs `z9/m9` and `z1/m1`.

## Uncertainty and checks

Resample 5,000 paired series using circular 30-day blocks within each 122-day summer (seed 20261223 plus year). All locations share each summer's resampled dates. Keep the original support and weights. Omit draws with missing units or zero reference MSE. Report the 2.5th and 97.5th percentiles. Recalculate with 7- and 60-day blocks. July and August scores use available midsummer days of qualifying units. [influence.py](influence.py) also draws parents with replacement within each time replicate. This exploratory analysis assumes exchangeable parents, a strong assumption for clustered networks. It also measures each parent's MSE contribution and recomputes the time interval after omission. All intervals are pointwise.

[audit.py](audit.py) recomputes rainfall block means by indexed sums and losses by interpolation. It checks all corrected maps and separately computes daily errors as the population variance of pixel residuals. [Audit results](results/audit.csv) include overlapping diagnostic samples. [stations_check.py](stations_check.py) reads raw observation times and quality flags independently.

## Reproduction on the research computer

Use the project Python environment, MATLAB R2025b, the checked-out sibling PGMN project and the private source archives described above. Set `ISMN_ROOT` to the unzipped directory containing network folders. Run at the repository root. For a fresh input version use a clean data directory to avoid reusing earlier crops.

```powershell
$env:TR_BASE = 'Z:\Data_mat\SM_Disaggregation_VI\m2_transfer'
$env:TR_PGMN = (Resolve-Path ..\PGMN).Path
$env:OPENBLAS_NUM_THREADS = '1'
$py = 'C:\Users\WBD1\Documents\WD\sm-disaggregation-vi\.venv\Scripts\python.exe'
foreach ($step in 'archive','screen','radar','extract','soil') {
    & $py -B "m2_transfer\$step.py" $env:TR_BASE
    if ($LASTEXITCODE -ne 0) { throw $step }
}
& matlab -batch "addpath('m2_transfer');replay(getenv('TR_BASE'),getenv('TR_PGMN'))"
if ($LASTEXITCODE -ne 0) { throw 'replay' }
foreach ($step in 'model','matches','compare','influence','audit','stations_check','figure') {
    & $py -B "m2_transfer\$step.py" $env:TR_BASE
    if ($LASTEXITCODE -ne 0) { throw $step }
}
```

The source grids, parameters extracted for replay, daily states, station records and intermediate arrays remain on the remote data drive. The chart is reproducible from the aggregate CSVs alone.
