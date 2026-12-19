# Rain-conditioned Sentinel-1 ranking

## Scope and inputs

The prediction target is the order of two 1 km pixels by summer mean soil moisture on common ISMN dates. We compare the same 23 pairs within 9 km tiles as in the [long-term VV experiment](../s1_order/README.md). All 23 lie in the contiguous United States. The wider US experiment uses the 49 original and additional US parents and a separate 2022 Texas check. AORC does not cover the three Spanish parents from the previous archive. They contribute no within-tile pairs to the primary comparison. Summer means June through September in every year.

- **Radar.** Use the archived [Sentinel-1 IW RTC VV](https://planetarycomputer.microsoft.com/dataset/sentinel-1-rtc) fields and [orbit selection and projection](../s1_order/METHODS.md). The source contains modified Copernicus Sentinel data from 2019 through 2023. For each target, the three preceding summers use one relative orbit and direction within each parent. The projected 36 by 36 pixels are equal-area, about 1,001 m wide. At each acquisition, convert the area-averaged linear backscatter to dB. No target-year radar enters a score.
- **Weather.** [NOAA AORC v1.1](https://registry.opendata.aws/noaa-nws-aorc/) provides hourly accumulated total precipitation in mm at approximately 1 km over the US. [NOAA documentation, section 5.1](https://hydrology.nws.noaa.gov/pub/AORC/V1.1/Documents/AORC-Version1.1-SourcesMethodsandVerifications.pdf) describes the timestamp as the end of the accumulation hour. [hourly.py](hourly.py) reads the public annual Zarr arrays, checks coordinates and time, applies the metadata scale to APCP_surface, and intersects source cells with EPSG:6933 tiles by area. At least 95% of an area must be valid. The product is liquid-water equivalent. Summer precipitation can include snow at high elevations.
- **Reference and comparators.** Retain the [previous ISMN AM reference](../s1_order/pairs.py), long-term VV score (equal-weight mean of summer medians) and [SoilGrids 0 to 5 cm retention at 33 kPa](../simple_offsets/METHODS.md). PGMN-filled SMAP L3 defines eligible AM dates. ISMN contributes to verification and sample selection only. There are no fitted coefficients or station-dependent parameters.

## Definition of a response

Each radar contrast is computed separately per 1 km pixel. Assign precipitation by the enclosing 9 km tile so that two neighboring pixels are compared under the same weather classification. Use only complete UTC hours ending at or before the radar timestamp. Let $P_1$ denote the last 48 hours and $P_2$ the preceding 96 hours. Compute the following medians over the three historical summers.

| Symbol | State | Precipitation rule |
|---|---|---|
| $W$ | Recent precipitation | $P_1 \ge 5$ mm |
| $M$ | Drying stage | $P_1 \le 1$ mm and $P_2 \ge 5$ mm |
| $D$ | Dry baseline | $P_1 + P_2 \le 1$ mm |

Leave other passes unclassified. Each stage requires at least two valid passes. These thresholds define the pilot. They were checked for coverage before scoring. They are not universal definitions of field wetness. Observations can come from different storms and different years. The assigned stage describes antecedent precipitation. It does not establish the time since the end of a particular storm.

| Output | Score in dB | Interpretation of a higher score |
|---|---|---|
| lift | $W-D$ | Stronger initial contrast with dry conditions |
| loss_signed | $M-W$ | Smaller decline or larger delayed rise |
| retained | $M-D$ | Greater residual contrast in the drying stage |
| response | $(W+M)/2-D$ | Larger average of initial and retained contrasts |

The last row is the primary score. It is also $W-D+(M-W)/2$. It removes a constant pixel-specific dB offset. Differences in roughness, vegetation, rainfall history and seasonal conditions can still affect sensitivity to moisture. All four comparisons use the intersection of eligible pixels. The reported accuracy is the fraction of pairs where the higher score selects the wetter pixel. Tied scores receive half credit. The method estimates order only.

## Directly observed transitions

Use consecutive same-orbit passes 5 to 13 days apart in the same summer. A dry-to-wet step is the later dB return minus the earlier return when the pre-pass is in $D$ and the post-pass is in $W$. The isolated subset allows at most 1 mm between the earlier pass hour and the beginning of the final 48-hour window. For dry-down, the first pass must be in $W$ and the entire interval through the second completed pass hour must contain at most 1 mm. Divide the signed dB change by elapsed days. Larger values correspond to a smaller loss or a rise. Take each pixel's median over available intervals, permitting a single interval for this diagnostic. Pair-event counts can reuse a storm and should not be read as independent storms.

## Validation and checks

[Matched pairs](evaluate.py) preserve the previous inventory, 1 km assignments, quality flag G and local AM matching. The primary seasonal difference uses at least 30 matching month-days available at both pixels in the target summer and its predecessor. The target-only check removes the preceding-summer requirement and recomputes the reference. The broader 36 km comparison includes the local pairs. Restrict every comparator to the same pair set as the tested method. Resample complete 36 km parents with replacement 20,000 times, keeping methods together. Intervals give the 2.5th and 97.5th percentiles. The additional network and parent means give each network or parent equal weight. The weighted rate uses absolute observed differences only for evaluation.

[Ground diagnostics](ground.py) interpolate archived hourly ISMN between the two bracketing times, averaging replicates by station and then stations by pixel. For 2021 to 2023, recompute VV and ISMN contrasts using exactly the same passes with usable measurements at both pixels. For a separate 2024 check, compute the ground contrasts over the matched pixel observations at available AM times using that year's weather. AORC was missing on 18 June 2024 in the study area. Exclude every AM sample whose six-day window crosses the gap. The gap does not affect any radar predictor or the main seasonal reference. Remove ties in ground contrast order. Direct pair-event checks also require both sensors at both endpoints. Comparisons with 2024 AM contrasts partially reuse the seasonal observations and are diagnostic.

[Sensitivity tests](stability.py) include fixed pairs in 2022, 2023 and 2024 and five prior summers on the 2024 orbit with at least three joint passes in each summer. Additional checks use 3 or 10 mm, a 24-hour recent window with a six-day total horizon, a minimum of three observations per state, and [1 km precipitation](localrain.py). The 1 km run assigns weather independently to each pixel. The maximum discrepancy on reaggregating the 1 km accumulations to 9 km was below 0.000003 mm. The pilot uses multiple overlapping samples and is exploratory.

## Reproduction and files

Run on the research computer with the existing private s1_order, simple_offsets, independent_recovery and brf36 archives under the same parent directory. The project interpreter used Python 3.12.13, NumPy 2.5.5, pandas 3.1.2, SciPy 1.18.1, pyproj 3.8.0, rasterio 1.5.2, requests 2.34.2, zstandard 0.25.0 and Matplotlib 3.11.2. On this machine zstandard is in the separate s1r_lib dependency directory.

```powershell
$base = 'Z:\Data_mat\SM_Disaggregation_VI\s1_response'
$work = 'C:\Users\WBD1\Documents\WD\sm-disaggregation-vi'
$env:PYTHONPATH = "$work\s1r_lib"
foreach ($stage in 'hourly','localrain','response','evaluate','stability','ground','verify','figure') {
    & "$work\.venv\Scripts\python.exe" -B "s1_response\$stage.py" $base
    if ($LASTEXITCODE -ne 0) { throw $stage }
}
```

The four GeoTIFF bands follow the output table above, with nodata −9999. The private files retain rainfall, class masks, pass counts, spatial arrays and per-pair results. [Verification](verify.py) reconstructs the rain windows and direct intervals from time masks, checks all matched archive rows, recomputes hit counts and reads every exported raster. The repository stores only code, documentation, aggregate figures and tables.
