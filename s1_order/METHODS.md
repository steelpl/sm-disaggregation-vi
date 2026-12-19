# Ranking wetter 1 km pixels with prior Sentinel-1 summers

## Hypothesis

A location with higher long-term VV backscatter is predicted to be wetter than a second location within the same parent. For each 1 km pixel $i$ and summer $k$, form the median of the daily pass values after conversion to dB. Average the three summer medians with equal weight.

$$
S_i(Y)=\frac{1}{3}\sum_{k=Y-3}^{Y-1}\operatorname{median}_{t\in k}\left[10\log_{10}P_{it}\right].
$$

Here $P$ is the area-averaged VV return in linear units. Each summer covers June through September. The higher $S$ wins the pair. The direction, three-summer window, equal weights and minimum of three usable passes per pixel per summer are fixed before evaluation. We fit no coefficients, reverse no signs and do not calibrate to ISMN. The scores are in dB. Their within-tile ranks have no volumetric units. This experiment ends at the ordering step, before allocation of a parent moisture value.

## Inputs and sampling

1. [Sentinel-1 IW RTC VV](https://planetarycomputer.microsoft.com/dataset/sentinel-1-rtc) from the [Planetary Computer catalogue](https://planetarycomputer.microsoft.com/api/stac/v1/collections/sentinel-1-rtc). Contains modified Copernicus Sentinel data 2019 to 2023 processed by ESA and distributed as terrain-corrected imagery by Microsoft Planetary Computer. [scenes.py](scenes.py) selects passes by acquisition date and footprint only. It samples the footprint at 13 by 13 points in each parent. Within each relative orbit and pass direction, keep the largest footprint per UTC date. Require three passes in each of the three earlier summers. Prefer the strongest supported footprint tier (95%, 80% or 50%), then the largest minimum summer count, total count, descending passes and lower orbit number, in that order.
2. [collect.py](collect.py) reuses the previous [VV reader](../independent_recovery/radar.py). It reads the approximately 320 m overview of the cloud-optimized GeoTIFFs, excludes nodata and nonpositive returns, and area-averages valid power onto the EPSG:6933 grid. A 36,032.22 m parent contains 36 by 36 nominal 1 km pixels. All pixels share the same projection and grid origin as the ISMN comparison. [edges.py](edges.py) queries adjacent frames for partial footprints under 99% coverage. It fills empty cells only, using the same platform, UTC date, orbit, direction and start times 5 to 65 seconds apart. A pass contributes at most once. The [spot check](results/resolution.csv) compares 320 m and 160 m source overviews for one central frame per parent nearest 15 July in the last historical summer. It assesses resampling sensitivity for these frames only.
3. [maps.py](maps.py) writes two GeoTIFF bands, the multi-summer VV statistic and its percentile within each 9 km tile among valid pixels. Percentiles use midranks. Across tiles, compare the original dB statistic to avoid artificial shifts from local normalization. The archive also retains annual medians, dates and pass-level arrays. If any required summer has fewer than three valid passes, the pixel is unavailable. Missing VV never implies a dry pixel.
4. The static comparator is [ISRIC SoilGrids water retention at 33 kPa suction](https://files.isric.org/soilgrids/latest/data_aggregated/1000m/wv0033/), the mean prediction for 0 to 5 cm depth from the [previous experiment](../simple_offsets/METHODS.md). Higher retention predicts wetter soil. Use exactly the previous regridded values and mask. The comparator and radar estimates are independent of local ISMN fitting. Earlier summers are retrospective tests of the same map, which was distributed in 2022.

## Reference and matched samples

[pairs.py](pairs.py) reuses the archived shallow ISMN records with quality flag G and the [previous AM matchup](../simple_offsets/panel.py). The PGMN-filled SMAP L3 series defines eligible dates, the overpass time and feasible 36 km values. It does not determine which pixel is predicted to be wetter. Replicate sensors and stations are aggregated to one value per nominal 1 km pixel. On each valid day, subtract the two pixel observations before averaging across the matched days. Positive mean difference means the first pixel is wetter.

- **Primary**. Compare the two pixels inside the same 9 km tile in summer 2024. Require at least 30 common month-days observed in both pixels in 2023 and 2024. Preserve the earlier exclusions of ties in either observed summer or in SoilGrids and of unavailable SoilGrids data. The 2023 ISMN order measures interannual persistence only. It never enters radar prediction. The primary sample combines the previous nine parents and the expansion of 41 distinct parents, subject to pair availability. The earlier REMEDHUS sites and Texas are separate.
- **Wider spatial test**. Retain all eligible pairs within the same 36 km parent, including the local pairs. This larger sample is sensitive to contrasts between different 9 km tiles.
- **Support checks**. The target-only reference requires 30 shared days in the target summer without the preceding-year observation requirement. In the expansion sample, each target year requires at least 60 days with two reporting pixels in a parent, and for the local check 60 days with a qualifying tile. The earlier sites keep their original rules. Compare methods only where both have data. A radar tie receives half credit.
- **Temporal checks**. For targets 2022, 2023 and 2024 independently select the orbit using only the three previous summers. Hold the 2024 parent inventory fixed and re-evaluate the reference rules each year. Sites and years overlap. For the 2024 duration comparison use the primary orbit and compare one, three and five summers on identical pairs. A separate check uses only passes where both pixels have data, still requiring three passes per summer. No missing year is filled. A jointly stable pair has the same observed order in the two matched summers and the same VV order in each of the three preceding summers. The two orders can disagree.

## Inference and interpretation

[compare.py](compare.py) reports the fraction of correctly ordered pairs. The paired advantage equals radar accuracy minus SoilGrids accuracy and is reported in percentage points. Resample whole 36 km parents with replacement 20,000 times when at least five parents contribute, carrying all their pairs and both predictions together. Report the 2.5th and 97.5th percentiles. Additional columns give equal weight to parents or to networks after averaging parents. The weighted accuracy uses absolute observed contrast as a weight for diagnosis only. Omission checks remove one parent or one network at a time.

A station is a point within a pixel. Persistent local effects or sensor biases can affect order. Terrain correction addresses geometry, while [roughness, vegetation and soil moisture can each affect radar backscatter](https://www.jpl.nasa.gov/go/opera/products/rtc-product/). A stable VV order can therefore disagree with the moisture order. The number of matched days measures support for a pair. Inference resamples parents to account for overlapping pairs.

## Reproduce on the research computer

Use the project Python environment and the existing private archive for [simple_offsets](../simple_offsets/README.md) and its dependencies. The catalogues and cached arrays make subsequent runs resumable. Use the following commands from the repository root.

```powershell
$base = 'Z:\Data_mat\SM_Disaggregation_VI\s1_order'
foreach ($stage in 'scenes','collect','edges','resolution','maps','pairs','compare','verify','figure') {
    python -B "s1_order\$stage.py" $base
    if ($LASTEXITCODE -ne 0) { throw $stage }
}
```

[verify.py](verify.py) reconstructs medians using sorted values, checks dates, direction and orbit of adjacent frames, tests exported raster masks and rank order, and recomputes matched counts and hits. Only aggregate summaries, documentation, a figure and source code are in Git. All observation series, scene links, per-pair differences and spatial data remain on the research computer.
