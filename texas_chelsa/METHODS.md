# Texas experiment protocol

## Scope and data

The experiment uses one morning SMAP L3 cell (`r101c218`) over TxSON. The [original pilot](../pilot/README.md) supplies SMAP retrievals, PGMN fills and HLS estimates. The [regional analysis](../spatial_transfer/METHODS.md) supplies the fixed predictors and MSWEP. The [previous fine-scale study](../fine_recovery/METHODS.md) supplies the rainfall-response parameters, matched ISMN observations and MRMS archive. The station network has been studied previously. This is an exploratory retrospective comparison.

All 1,296 land cells have equal area on the EASE-Grid 2.0 projection (EPSG 6933). Nominal 1 km, 9 km and 36 km refer to nested grids. We remap the source rasters by projected overlap area. The sixteen 9 km areas contain 81 cells each. The analysis covers 762 rainfall dates from 30 November 2020 through 31 December 2022, including the warm-up and the year used to centre the rain response.

| Treatment | Source and processing |
|---|---|
| P0 | MSWEP v2.8 daily at 0.1°. Recover the native 4 by 5 window from the previous centre-sampled cache, verify the round trip and apply overlap weights. `MSWEP_center` retains the earlier centre sampling with the common 2021 reference year. |
| P1 | [CHELSA-daily v2.1](https://www.chelsa-climate.org/datasets/chelsa_daily), [Karger 2025](https://doi.org/10.16904/envidat.687). Read the 48 by 54 pixel crop of each 30 arcsecond `CHELSA_prec_*_V.2.1.tif` from the `chelsadailyprec` bucket on 18 December 2026. The TIFF scale of 0.1 gives mm/day of water equivalent. |
| P2 | [NOAA MRMS](https://registry.opendata.aws/noaa-mrms-pds/) CONUS [MultiSensor QPE](https://vlab.noaa.gov/web/wdtd/-/multi-sensor-qpe), 24 h Pass 2 at 0.01°. Use the 761 previous accumulations and the one ending 1 January 2023, retrieved on 17 and 18 December 2026. This is a regional reference with measurement errors. |
| P3 | Average P1 over each 9 km area and repeat its value in all 81 cells. `MRMS9` applies the same operation to P2. The code checks conservation for both pairs on every date. |

**Product identity.** CHELSA documents `prec` as downscaled ERA5 precipitation before GPCC correction and `pr` as the GPCC-adjusted product. All 762 requested paths and filenames specify `prec`. Their internal variable tags say `pr`. We used one consistent archive, retained the tags and identified it by its path. We cannot establish the correction status independently from those tags. The external inventory records URLs, dates, ETags and SHA-256 hashes of the downloaded byte ranges.

**Timing.** Rainfall date d uses the labelled CHELSA and MSWEP files and the MRMS 24 h period ending at 00 UTC on d + 1. Morning soil moisture on t uses rainfall labelled through t − 1. The CHELSA day boundary remains uncertain. We evaluated offsets of one day each way, an extra day of soil-model lag and a comparison with MRMS ending at 11 UTC. The latter uses the same 311 target dates and the earlier reconstruction of two missing totals from contiguous shorter durations. All primary scores retain the original date convention.

## Stage 1. Rainfall

Compute annual totals, daily parent means, pixel errors and correlations on the 365 days of 2022. For one-, three- and seven-day sums ending on each date, centre each product separately at three scales.

- `parent36` subtracts the daily mean over all 1,296 cells.
- `between9` subtracts the daily parent mean from the 16 area means.
- `within9` subtracts each area's own daily mean from its 81 cells.

Spatial r pools the centred values over dates and cells. Constant fields have undefined correlation. On the full grid the mean square of the parent contrasts equals the sum of the between-area and within-area mean squares. A second check uses the identity skill = 2rq − q², where q is predicted RMS divided by reference RMS. The wet subset uses days with at least one MRMS cell at or above 5 mm on the last day of the accumulation. The separate critical success index uses a 1 mm threshold on the parent mean.

## Stage 2. Soil moisture

Use the [fixed North America holdout](../fine_recovery/results/decay_selection.csv) with 2,776 donor blocks and a last fit year of 2021. No Texas station outcomes enter the model. The static term S is the centred 9 km estimate from clay, sand, porosity, wilting point and elevation. For pixel i and target day t define

$$
A_{it}=\log\left(1+\sum_{j=0}^{29}e^{-j/2}P_{i,t-1-j}\right),\qquad
C_{it}=A_{it}-\overline{A}_t .
$$

The bar denotes a spatial average over the 36 km parent. Use each product's own mean contrast over 2021 target dates. Apply the same coefficient to every product.

$$
\hat{\theta}_{it}=\overline{\theta}_t + S_i +
0.0269056697141\left(C_{it}-\langle C_i\rangle_{2021}\right).
$$

The bounded, mean-preserving projection was inactive on all 365 dates. The maximum error in the stored parent means was below 6.6 × 10⁻⁹ m³/m³. The static-only control S9 sets the rain term to zero. The P1 and P3 lag sensitivities shift the last rainfall date to t − 2 for reference and test years. Archived controls retain their original specifications.

**Evaluation.** We used ISMN TxSON quality G measurements at 5 cm. The original protocol interpolates between two valid hourly observations when needed. There are 117 native SMAP and 194 PGMN dates, including 50 dates preceded by a wet day. PGMN uses MSWEP upstream and its training period overlaps part of 2022. The source split helps interpret this dependency. The parent term cancels from the spatial contrasts.

Average stations in the same 1 km pixel. Require at least three observed pixels on a parent-day and at least two in an area-day for the local analysis. Centre each estimate and the observations on exactly those pixels. Average squared errors over pixels, then eligible areas for the local score, then days with equal weights. For `change9`, first difference consecutive days at each station before combining stations. Temporal statistics use the median of station-specific scores with at least 30 valid pairs per station. Point-to-pixel mismatch and observation error enter the evaluation.

## Comparisons and uncertainty

Tables report $100(1-\mathrm{MSE}_{model}/\mathrm{MSE}_{reference})$. CSV columns `skill`, `lo` and `hi` store fractions. Spatial files use zero contrast as reference. Paired files name the comparison model in `reference`. P1 versus P3 isolates additional rainfall detail. P1 versus P0 also changes the source. The fixed model tests direct substitution, so a different rainfall response might yield different results.

Use 5,000 paired circular 30-day block resamples of the 365-day calendar with seed 20261217. Draw the same calendar for both methods and all locations, retaining observed dates only. Percentile intervals condition on these locations and coefficients. They do not account for new sites or multiple testing. Sensitivities use 7- and 14-day blocks, area omissions, 2021 rainfall, sampled station pixels and exclusion of dates ranked by MRMS variance within 9 km areas.

## Reproduction

Run from the repository root using Python 3.12 and the [pinned packages](../fine_recovery/requirements.txt). The data parent directory must contain the prior `pilot_1km`, `spatial_transfer` and `fine_recovery` archives described above. This includes `r101c218_aux.npz`, the fitted regional model, `mrms.npz`, `mrms11.npz`, previous map stacks and the restricted `ismn_private.csv.gz` table. Supply that parent as `SM_EXPERIMENT_ROOT`. For the optional direct MSWEP check, `MSWEP_DAILY` points to its daily NetCDF directory.

```powershell
$base = Join-Path $env:SM_EXPERIMENT_ROOT 'texas_chelsa'
python -m pip install -r fine_recovery/requirements.txt
foreach ($step in 'fetch','tx_inputs','stage1','predict_tx','stage2','sensitivity','figures_tx','verify_tx') {
    python -B "texas_chelsa/$step.py" $base
    if ($LASTEXITCODE -ne 0) { throw $step }
}
python -B texas_chelsa/verify_tx.py $base --raw $env:MSWEP_DAILY
```

The verification script checks all nine daily GeoTIFF stacks, explicit lag sums and an independent pairwise calculation over 1,232 area-days. The raw check compares CHELSA crops against direct GDAL reads and MSWEP against its native files on 30 November 2020, 1 July 2021 and 3 September 2022. Both archived MRMS model variants reproduce the earlier maps exactly. A second full run from the cache reproduced all twelve CSVs and both figures byte for byte.

The repository contains code, aggregate statistics and figures. Daily grids, source inventory, private station matches and intermediate files remain under the external data directory.
