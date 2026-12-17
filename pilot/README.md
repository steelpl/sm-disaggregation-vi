# Can HLS NDVI recover 1 km soil moisture within a SMAP cell?

**Pilot result, 17 December 2026.** The 1 km estimates had larger temporal ubRMSE than the parent SMAP series at all 53 stations. The spatial RMSE of daily moisture contrasts also increased in each of the three parent cells. The maps retained the parent daily mean to within 0.00000078 m³/m³. Mean conservation alone therefore provides little evidence of local accuracy.

![Paired validation of temporal and spatial errors](results/validation.png)

[**Why did the 1 km estimates lose skill?**](DIAGNOSIS.md) Controlled replays and direct tests of spatial transfer isolate the main error mechanism.

## Paired ISMN validation

The baseline assigns the PGMN gap-filled SMAP L3 morning value to each station in its parent cell. Both estimates use exactly the same station dates. Values below are medians of station statistics. All errors are in m³/m³.

| Network | Station dates | Stations | Pairs | 36 km r | 1 km r | 36 km ubRMSE | 1 km ubRMSE | 36 km RMSE | 1 km RMSE |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| TxSON | 1 Jan to 7 Nov 2022 | 36 | 9,599 | 0.708 | 0.604 | 0.0441 | 0.0644 | 0.0646 | 0.0838 |
| REMEDHUS | 1 Jan to 31 Dec 2024 | 17 | 6,005 | 0.797 | 0.642 | 0.0458 | 0.0721 | 0.0831 | 0.1015 |

Pearson r increased at 8 stations and RMSE decreased at 6. No station showed a decrease in ubRMSE over the full matched record. We computed ubRMSE as the population standard deviation of model minus observation. Stations need at least 30 pairs for each reported temporal subset. A median paired change can differ from the difference between two medians.

| Subset or sensitivity | TxSON median ubRMSE | REMEDHUS median ubRMSE |
|---|---:|---:|
| Original SMAP days, 36 km / 1 km | 0.0307 / 0.0487 | 0.0385 / 0.0663 |
| PGMN-filled days, 36 km / 1 km | 0.0486 / 0.0717 | 0.0535 / 0.0782 |
| Nearest accepted HLS within 16 days, 36 km / 1 km | 0.0430 / 0.0645 | 0.0429 / 0.0736 |
| Repository kernel before the additional range check | 0.0644 | 0.0726 |
| Half-month composites with the repository smoother | 0.0616 | 0.0861 |
| Simple NDVI-proportional redistribution | 0.0460 | 0.0463 |

### Can the model distinguish wet and dry parts of a cell?

We averaged co-located stations within each 1 km pixel. For each date with at least three sampled pixels, we removed the daily mean over those pixels separately from estimates and observations. A spatially uniform parent therefore predicts zero contrast. Spatial RMSE is the square root of the equally weighted mean of daily mean squared contrast errors. The spatial r column gives the median daily Pearson correlation over days with nonzero spatial variation.

| Parent (one-based row, column) | Distinct sampled pixels | Days | 36 km spatial RMSE | 1 km spatial RMSE | 1 km spatial r | Days with lower error |
|---|---:|---:|---:|---:|---:|---:|
| TxSON (101, 218) | 32 | 311 | 0.0477 | 0.0682 | −0.003 | 17 |
| REMEDHUS north (69, 468) | 13 | 366 | 0.0785 | 0.0995 | 0.048 | 41 |
| REMEDHUS south (70, 468) | 4 | 363 | 0.0725 | 0.0824 | 0.405 | 173 |

The southern cell had a positive median spatial correlation, based on only four sampled pixels and 362 defined daily correlations. The magnitudes of the predicted contrasts still yielded higher RMSE.

### Why did the temporal errors increase?

Let $D$ denote the 1 km adjustment relative to the parent and $R$ the station observation minus the parent. At each station the change in squared ubRMSE is

$$
\Delta\mathrm{ubMSE} = \mathrm{Var}(D) - 2\mathrm{Cov}(D,R).
$$

In TxSON, the station-mean adjustment variance was 0.002393 and twice the covariance was 0.000027. In REMEDHUS, the corresponding terms were 0.003920 and −0.000191. All four terms are in (m³/m³)². The adjustments added appreciable variability with little alignment to the local residual. The net error increase persisted on original SMAP days and on filled days separately.

A possible mechanism is sensitivity to daily NDVI changes. In a complete window, before clipping and mean correction, the coefficient on the current NDVI difference is $L\sum_{j=0}^{k-1}\alpha^j$. It ranged from 44.95 to 60.40 across the three fits. The coefficient describes the equation's local sensitivity. Its contribution to the observed errors remains uncertain. The next test should assess whether the spatial pattern in the NDVI increments predicts local moisture residuals in additional parent cells before extending the domain.

![Annual NDVI and mean soil moisture departures](results/patterns.png)

## Experimental design

1. **Sampling.** We selected dense ISMN networks with multiple stations inside a parent cell. TxSON used 2020 and 2021 for fitting and produced daily maps for 2022. REMEDHUS used 2022 and 2023 for fitting and produced daily maps for 2024. ISMN data were used exclusively for validation. The existing upstream PGMN model used training data through May 2022 and validation through December 2022. The time split applies to the disaggregation fit. For TxSON the June to November subset still shows higher median ubRMSE (0.0469 to 0.0747, 33 stations).
2. **SMAP and grid.** We checked each original observation against the encoded SMAP series and retained the PGMN source flag. The input is in m³/m³ after division by 1,000. Each 36,032.22 m EASE-Grid 2.0 Global cell (EPSG 6933) was divided into 36 × 36 equal-area pixels spaced 1,000.895 m apart. This is a nominal 1 km grid nested exactly inside the input. We verified parent centres against the input coordinates.
3. **HLS-VI v2.0.** The pilot uses 360 NDVI scenes with their corresponding Fmask layers. For each tile and half-month we chose the lowest reported tile cloud fraction, breaking ties by proximity to day 8 or 23, then by scene name. In overlaps, each 1 km pixel uses the tile with the largest margin to its edge. We assigned 30 m pixel centres to the nested grid. We rejected fill values, out-of-range NDVI, any flag in Fmask bits 0 through 5 and high aerosol. We required at least 50% valid area by pixel count and a positive mean NDVI. Independent scene dates across tile boundaries can introduce artificial contrasts.
4. **Daily NDVI.** The main run interpolates linearly between actual acquisition dates and holds the nearest endpoint outside the sampled interval. The fit and warm-up use only earlier years. Test-year interpolation is retrospective and may use a later optical scene. Two southern pixels had fewer than four accepted calibration observations. They remain masked throughout, with all station pixels retained. A single additional, unmonitored southern pixel reached 251 days from the nearest valid scene. Inspect the per-pixel time-distance layer before using the maps. The maximum at an ISMN match was 55 days. The smoothed sensitivity run uses the same scenes on half-month slots, the bundled robust smoother, guided filtering and daily interpolation. It fits the two-year calibration cube separately.
5. **Disaggregation.** The existing MATLAB functions `smd.fit_params_profile` and `smd.disaggregate_cell` run unchanged. The presets are `simple` for TxSON and `remedhus` for Spain. We selected the documented same-day `corrected` NDVI index, the `cellmax` bound and one grid porosity per parent from the PGMN inputs. The final $k$ calibration days initialise the fine series. Fitted window lengths were 260, 186 and 214 days for Texas, northern Spain and southern Spain, respectively. No test day triggered the whole-cell gap or confidence-interval fallback.
6. **Physical bounds.** The kernel returned some negative or above-porosity values after redistribution. We preserved these outputs as `rawFine`. Only affected maps (5, 96 and 151 days) were projected onto the interval from zero to parent porosity while conserving the mean over supported pixels. Bisection finds the common additive shift before clipping. This final adjustment does not feed back into the recurrence. The estimates labelled `fine` include it.
7. **Time matching.** We used ISMN flag G at 5 cm (TxSON) or 0 to 5 cm (REMEDHUS). Original days use the archived scan time in seconds since UTC midnight. Filled days use the median observed scan time in the calibration period, 13:30 UTC in Texas and 07:30 UTC in Spain. Between hours both bracketing observations must pass quality control. Their linear interpolation provides the target. The source split and time matching are recorded with the private station pairs.

These descriptive results cover three parent cells. Spatially clustered point measurements and repeated days limit generalisation. Different evaluation years, land cover, grid support and optical sampling preclude attributing the network differences to a single cause.

## Reproduce the run

Run from the repository root on the machine that holds the inputs. The pilot used Python 3.12, MATLAB R2025b and the Image Processing Toolbox. Core routines came from [897e42b](https://github.com/steelpl/sm-disaggregation-vi/tree/897e42b24285bb0c66af78fafdbbdd79bfb72520). The repository equivalence tests passed 14 of 14. Configure NASA Earthdata Login for Python Requests on the compute host before downloading.

Set three environment variables pointing to directories outside the checkout. `PILOT_BASE` holds outputs and the HLS cache. `ISMN_ROOT` contains the TxSON and REMEDHUS network directories from the ISMN separate-file export, with hourly UTC records. `SM_DATA_MAT` contains the following inputs.

| Subdirectory | Files |
|---|---|
| `PGMN_Gapfill_EASE36/product_training_v1` | `SM_SMAP_am_PGMN.mat` and `grid.mat` with lat, lon and phi |
| `AnalysisReady_SM_EASE36` | `SM_SMAP_am.mat` and `scantime_SMAP_am.mat` |

The data adapters expect the existing PGMN and SMAP archives with a MATLAB time axis from January 2020 through December 2024. The input grid is 406 rows by 964 columns. In the HDF5 reader the axis order is time, column, row. Prepare a Python environment and run the following commands in PowerShell.

```powershell
python -m pip install -r pilot/requirements.txt
python pilot/inputs.py "$env:PILOT_BASE" "$env:SM_DATA_MAT" "$env:ISMN_ROOT"
foreach ($region in 'TxSON','REMEDHUS') {
    python pilot/fetch_hls.py "$env:PILOT_BASE" $region
    if ($LASTEXITCODE) { throw "HLS download failed for $region" }
    python pilot/prepare_vi.py "$env:PILOT_BASE" $region
    if ($LASTEXITCODE) { throw "HLS preparation failed for $region" }
}
matlab -batch "addpath('pilot'); run_pilot(getenv('PILOT_BASE'),'TxSON'); run_pilot(getenv('PILOT_BASE'),'REMEDHUS')"
python pilot/validate.py "$env:PILOT_BASE"
python pilot/audit.py "$env:PILOT_BASE"
python pilot/figures.py "$env:PILOT_BASE"
```

The downloader verifies scene IDs against the [archived list](results/hls_scenes.csv). The validation and audit steps check timestamps, grid registration, common pairs, mean conservation, bounds, interpolation, error identities and GeoTIFF round trips. They write only network or parent summaries to the checkout.

- [Temporal performance](results/temporal.csv) covers the parent, primary 1 km output, pre-projection kernel, proportional baseline and smoothed sensitivity run.
- [Spatial performance](results/spatial.csv) reports errors and the skill score relative to a uniform parent. Undefined correlations are blank.
- [Fitted parameters and quality checks](results/cells.csv), [data coverage](results/support.csv) and [error decomposition](results/decomposition.csv) document the numerical checks and subset sizes.

Each output folder under `PILOT_BASE/<network>/r###c###/` contains the daily `daily_1km.tif` and `nearest_HLS_days.tif` with one date per band, plus MAT arrays and private station matches. The soil moisture GeoTIFF stores source flags 1 (original) and 2 (PGMN) in band metadata. The time-distance file measures the distance in days to the nearest accepted HLS observation in either direction, with −1 for excluded pixels. The HLS rasters, full time series, station identifiers, coordinates and individual scores stay outside Git.

## Data and method credits

- [Kim et al. (2017)](https://doi.org/10.1109/LGRS.2017.2725945). Vegetation-based spatial disaggregation. See the [implementation notes](../docs/KNOWN_ISSUES.md) for the time index and saturation bound.
- [O'Neill et al. (2023), SPL3SMP v9](https://doi.org/10.5067/4XXOGX0OOW1S). NASA NSIDC DAAC. We used three morning cells from a locally prepared PGMN gap-filled derivative. PGMN estimates are identified separately from original retrievals.
- NASA LP DAAC [HLSL30_VI v2.0](https://doi.org/10.5067/HLS/HLSL30_VI.002) and [HLSS30_VI v2.0](https://doi.org/10.5067/HLS/HLSS30_VI.002), with the accompanying [Fmask layers](https://hls.gsfc.nasa.gov/data-products/).
- [International Soil Moisture Network](https://doi.org/10.5194/hess-25-5749-2021). We acknowledge TxSON and REMEDHUS for the station observations. The original station data remain with the authorised data holder.
