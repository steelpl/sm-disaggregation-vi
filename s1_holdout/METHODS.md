# Reproducing the spatial and temporal holdout

## Sample selection

[holdout.py](holdout.py) uses the earlier shallow inventory plus additional near-5 cm records from the same 11 networks with stations in the contiguous US search box (24 to 49.5° N, 126 to 66° W). The private ISMN archive covers records through March 2026. The code screens record availability before any pairing with predicted scores. It excludes the [53 previous parents](../simple_offsets/README.md) and station identities in those parents. The audit also checks for shared coordinates. Station identities consist of network and station name. A separate indicator identifies network and parent groups absent from both the `brf36` and `independent_recovery/subset` inventories. These inventories were used in other analyses through 2024.

Use the [ISMN](https://doi.org/10.5194/hess-25-5749-2021) soil moisture records with flag G, bottom depths of 0.049 to 0.051 m, top depth no greater than 0.051 m and volumetric water content between 0 and 1. The selected files have sensing depths of 0.0500 or 0.0508 m. Average replicates within station first, then average reporting stations within the same nominal 1 km pixel. Use only pairs of distinct pixels in the same network and 36 km parent. An overlap of two networks in a parent does not create cross-network pairs.

The primary label for target year $Y$ is the sign of the mean of the hourly soil moisture differences on dates when both pixels reported. Use June through September, with 60 or more paired dates per season. Compute the nearest UTC hour to 06:00 mean solar time as the nearest integer to $6-\lambda/15$, using parent-centre longitude $\lambda$ in degrees east. This fixed local hour replaces PGMN scan-time matching, which is unavailable for the 2025 target. Require both pixels in the same 9 km tile for the primary test. The broader analysis relaxes only the tile requirement. A sensor samples a point within the pixel, so some measured variability may be subpixel variability.

The 2025 and 2024 panels contain 55 and 54 eligible parents respectively. The pipeline prepares both maps for their union of 63 parents. Map coverage in [support.csv](results/support.csv) restricts each summary to the eligible parents in that year and spatial comparison. The larger [coverage.csv](results/coverage.csv) lists all 126 mapped parent-years with anonymous parent codes.

## Predictors

The [prior radar reader](../s1_order/METHODS.md) and [rainfall equations](../s1_response/METHODS.md) are reused without tuning. All data for a score predate its target summer. The 2025 predictions use June to September in 2022, 2023 and 2024, and the retrospective 2024 predictions use 2021 to 2023. Antecedent rainfall includes late May.

1. [satellite.py](satellite.py) queries [Sentinel-1 IW RTC VV](https://planetarycomputer.microsoft.com/dataset/sentinel-1-rtc). Contains modified Copernicus Sentinel data from 2021 through 2024. Select one relative orbit and direction per parent and target by footprint and pass counts. For a partial footprint, adjacent frames from the same pass fill only missing pixels. Average linear power from the approximately 320 m overview by area before conversion to dB. The common equal-area grid uses EPSG:6933 with 36 by 36 pixels per 36,032.22 m parent.
2. [weather.py](weather.py) reads [NOAA AORC v1.1](https://registry.opendata.aws/noaa-nws-aorc/) with the existing hourly reader. Intersect the source grid by area with each nominal 9 km tile and require 95% spatial support in each hour. Use complete [hour-ending accumulations](https://hydrology.nws.noaa.gov/pub/AORC/V1.1/Documents/AORC-Version1.1-SourcesMethodsandVerifications.pdf) ending by the radar timestamp. Discard any six-day window missing even one hourly tile value, including gaps on 18 June 2024. AORC precipitation can include solid precipitation.
3. [forecast.py](forecast.py) reads the pass, precipitation and soil arrays. It never reads ISMN moisture values. Let $P_1$ be the most recent 48 hours and $P_2$ the preceding 96 hours of accumulated precipitation in mm. Compute separate pixel medians of VV in dB in each state below. Each required state needs two valid observations or more, pooled across the three summers. Other passes do not contribute to the contrasts. The legacy comparison tolerance is $10^{-5}$ mm.

| State | Rule | Role |
|---|---|---|
| $W$ | $P_1\geq5$ | Recent wetting |
| $M$ | $P_1\leq1$ and $P_2\geq5$ | Drying after precipitation |
| $D$ | $P_1+P_2\leq1$ | Dry reference |

The fixed predictor is $M-D$. Higher values predict higher seasonal mean soil moisture. The medians may represent different storms. The contrast does not measure the rate of a single recession. Compare it with $(W+M)/2-D$, the equal-weight mean of three summer median VV values (at least three valid passes in each summer) and the [SoilGrids 0 to 5 cm water content at 33 kPa](https://files.isric.org/soilgrids/latest/data_aggregated/1000m/wv0033/) regridded by area without filling holes. The additional contrasts $W-D$ and $M-W$ share the combined method's data requirements when evaluated together.

Each private GeoTIFF contains $M-D$ in dB and its percentile among valid pixels in the same 9 km tile, with average ranks for ties and nodata −9999. Compare the raw score for all tests to avoid comparing separately normalized ranks across tiles.

## Evaluation

[assessment.py](assessment.py) excludes observed differences of absolute magnitude at most $10^{-12}$ and gives half credit for a tied prediction. Each pair receives equal weight. For [scores.csv](results/scores.csv), `eligible` counts pairs passing the test's reference and subset rules and `pairs` counts those with every required prediction. `correct` is the sum of credits. `md_gain` is the accuracy of $M-D$ minus the indicated comparator on the same pairs. Multiply by 100 for percentage points. `md_wins` and `md_losses` count pairs with a positive and negative credit difference.

For `common` and `md_only` draw complete 36 km parents with replacement 20,000 times using seed 19425. Keep all pairs and methods in the same parent together. Divide total credit by the number of pairs in each draw. The 2.5th and 97.5th percentiles give `lo` and `hi` for accuracy and `gain_lo` and `gain_hi` for paired differences. The omission range removes each parent once. Equal-parent and equal-network means average pair accuracy within each group and then give each group the same weight. Small numbers of parents and network imbalance limit the interpretation of the intervals.

| Test | Included observations |
|---|---|
| `common` | All methods available, including the two auxiliary contrasts |
| `md_only` | Two valid $M$ and $D$ passes in both pixels, regardless of $W$ |
| `without_w`, `w_unavailable` | $M-D$, long-term VV and soil, first on their common sample and then where $W$ fails |
| `paired_dates` | Recompute target order on at least 30 common month-days in two successive summers after the 60-day target filter |
| `daily` | Replace the morning label with the mean of daily differences on at least 60 UTC days with at least 18 common hours each, retaining the original eligible pairs |
| `buffer` | Exclude previous parents and their eight neighbours |
| `non_snotel`, `unlisted` | Exclude SNOTEL, or restrict to groups absent from both earlier comparison inventories |
| `min_three` | At least three valid passes per state and pixel |
| `same_pairs` | Identical common pairs for 2024 and 2025, using each year's own observation dates and predictions |
| `persistence` | Compare the two ISMN orders on matching month-days as a diagnostic only |
| `stable_ground` | Exploratory check after scoring, restricted to pairs with the same observed sign on matched dates in both summers |

[verify.py](verify.py) independently reads original ISMN text records, reconstructs 444 eligible pair-seasons in the two wider samples, checks all 24 common method totals across years and scopes, rebuilds the six-day windows by timestamp masks and verifies the two exported bands of all 126 maps. The [audit counts](results/checks.csv) include both map years across the full union of parents. No observation records, coordinates or station names are distributed.

## Remote execution

Use the same private archive tree as the previous experiments. The input folders `independent_recovery`, `independent_recovery/subset`, `brf36` and `simple_offsets` contain the prior inventories, exclusion panel and original SoilGrids layer. The existing `s1_response` AORC blocks can be reused. Point `ISMN_ROOT` to the unpacked archive with network folders. Use a fresh output directory for a changed archive. Cached files are tied to this inventory.

The run used Python 3.12.13 with NumPy 2.5.5, pandas 3.1.2, SciPy 1.18.1, pyproj 3.8.0, rasterio 1.5.2, requests 2.34.2, zstandard 0.25.0 and Matplotlib 3.11.2. From the repository root on the research computer, run the following with the project interpreter.

```powershell
$base = 'Z:\Data_mat\SM_Disaggregation_VI\s1_holdout'
$work = 'C:\Users\WBD1\Documents\WD\sm-disaggregation-vi'
$env:PYTHONPATH = "$work\s1r_lib"
$env:OPENBLAS_NUM_THREADS = '1'
if (-not $env:ISMN_ROOT) { throw 'Set ISMN_ROOT to the unpacked ISMN archive' }
foreach ($stage in 'holdout','weather','satellite','forecast','assessment','verify','figure') {
    & "$work\.venv\Scripts\python.exe" -B "s1_holdout\$stage.py" $base
    if ($LASTEXITCODE -ne 0) { throw $stage }
}
```

The private output directory contains the inventories, hourly observations, precipitation blocks, pass metadata and arrays, per-pair comparisons and two-band maps. The repository contains code, aggregate tables, the figure and documentation.
