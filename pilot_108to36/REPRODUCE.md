# Reproduce the scale experiment

Run from the repository root on the data host. The run used Python 3.12.13 with the [1 km environment](../pilot/requirements.txt) and MATLAB R2025b. Set `SM_DATA_MAT` to the parent directory of the two SMAP archives. Set `RECOVERY_BASE` to a writable product directory **outside** the checkout. The downloader can reuse an existing sibling `pilot_1km` archive. NASA Earthdata access is required for uncached files.

Input layout under `SM_DATA_MAT`

- `PGMN_Gapfill_EASE36/product_training_v1/SM_SMAP_am_PGMN.mat` and `grid.mat`
- `AnalysisReady_SM_EASE36/SM_SMAP_am.mat`

Both local MAT files use a daily HDF5 time axis with YYYYMMDD dates. Moisture is in thousandths of m³/m³ and indexed by time, column, row in h5py. Flags 1 and 2 identify retrievals and fills. The code rejects incomplete blocks, registration errors and disagreement with the retrieval archive.

```powershell
python -m pip install -r pilot/requirements.txt
python pilot_108to36/targets.py "$env:RECOVERY_BASE" "$env:SM_DATA_MAT"
python pilot_108to36/acquire.py "$env:RECOVERY_BASE"
python pilot_108to36/vegetation.py "$env:RECOVERY_BASE"
matlab -batch "addpath('pilot_108to36'); run_original(getenv('RECOVERY_BASE'))"
foreach ($step in 'recover','score','diagnostics','audit','figures') {
    python "pilot_108to36/$step.py" "$env:RECOVERY_BASE"
    if ($LASTEXITCODE) { throw "Failure in $step" }
}
```

Use the same git revision and a fresh output directory for an independent rerun. The downloader checks the selected granules against [acquisitions.csv](results/acquisitions.csv). It skips existing files. The vegetation step can run concurrently with acquisition using `--wait`. Use `--resume` only for interrupted processing of identical inputs.

## Outputs

The four directories under `RECOVERY_BASE` are named TX_W, TX_E, ES_W and ES_E. Each holds the archived fine targets and flags, the observed 108 km parent series, 1 km NDVI and observation ages, daily 36 km NDVI, original kernel output and the final maps. The `maps` subdirectory contains one GeoTIFF for each prediction, the parent, the reference and the provenance flag. Each file has 366 daily bands in chronological order with ISO dates in band descriptions. Projection is EPSG:6933 and soil moisture units are m³/m³.

The [audit](audit.py) checks registration, time alignment, field bounds, parent closure, maps and scores. It replays the spatial estimates after removing all target-block training labels and replacing donor test-year NDVI with missing values. It also compares a common 36 km vegetation series with the first pilot where that archive is available.

Only summaries, acquisition identifiers and plots go to [results](results). Daily fields, HLS rasters, credentials, local source paths and URLs for protected files stay on the data host.

## Source credits

- Kim et al. (2017), [Spatial disaggregation of coarse soil moisture data by using high-resolution remotely sensed vegetation products](https://doi.org/10.1109/LGRS.2017.2725945). See also the [kernel notes](../docs/KNOWN_ISSUES.md).
- O'Neill et al. (2023), [SMAP L3 radiometer global daily 36 km EASE-Grid soil moisture, version 9](https://doi.org/10.5067/4XXOGX0OOW1S), NASA NSIDC DAAC. The local PGMN derivative supplies the complete parent time series.
- NASA LP DAAC [HLSL30_VI v2.0](https://doi.org/10.5067/HLS/HLSL30_VI.002), [HLSS30_VI v2.0](https://doi.org/10.5067/HLS/HLSS30_VI.002) and their accompanying [HLS masks](https://hls.gsfc.nasa.gov/data-products/).
