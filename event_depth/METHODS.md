# Storm definition, checks and reproduction

[Protocol](PROTOCOL.md) · [Regional M2 experiment](../m2_transfer/METHODS.md) · [Original Texas equations](../texas_m2/METHODS.md)

## Time and space

The starting sample consists of the 23 non-Texas parents with archived production physics from the transfer experiment. Only stations with valid matched records contribute to each analysis. These sites were used in earlier project evaluations. The M2 depth rule was fixed in Texas. No station data were used to adjust it here. Summer 2021 and 2022 overlap portions of the PGMN fitting or validation periods. Summers 2023 and 2024 provide the later test.

[six_hour.py](six_hour.py) reads the [NOAA MRMS archive](https://registry.opendata.aws/noaa-mrms-pds/) for 29 May to 3 October of each year to allow dry windows on both sides. It uses MultiSensor QPE Pass 2 six-hour accumulations ending at 05, 11, 17 and 23 UTC. The transfer remapper checks the GRIB period and units, then area averages to nominal 1 km equal-area pixels. A 9 km total averages the 81 corresponding pixels. When a six-hour record is unavailable try two three-hour totals and then [six hourly totals](recover.py). If exactly one interval in the 11 UTC day is still absent, use the previously verified [daily total less the other three intervals](closure.py). Accept a residual only when all pixels are finite and none is below −0.0001 mm. Clip rounding negatives to zero. [Coverage](results/coverage.csv) is the final accounting. [Daily checks](results/daily_check.csv) compare four six-hour fields with the original 24 h product. The check is algebraic on residual-filled dates.

[hourly.py](hourly.py) uses raw [ISMN](https://doi.org/10.5194/hess-25-5749-2021) separate files for nominal 5 cm depth, flag G and volumetric values in [0,1]. Reproduce the prior morning records before defining storms. [events.py](events.py) identifies runs of intervals with at least 0.5 mm, joining runs with fewer than four intervening dry bins. Require at most 1 mm total in each of the four-bin windows immediately before and after the run. Sum all rainfall from the start of the first wet bin to the end of the last, including intermittent light rain. The primary sample requires 5 to 30 mm inclusive over 6 to 24 h within June through September. An isolated event can contain multiple showers, and storms at nearby stations can be related.

Use the same sensor at both exact UTC endpoints with at least 75% valid hours over the closed interval. Average qualifying sensors at the station. A lag check keeps the start and moves the final reading three hours later. The broad check uses 3 to 50 mm over at most 48 h. The drier subset requires initial moisture below 70% of the parent porosity. These are analysis choices. No direct runoff, evaporation, irrigation, snowmelt or freeze screen is available in the event calculation.

## Quantities and persistence

Let $P$ be local rainfall in mm and $\Delta\theta$ the observed end minus start volumetric moisture. Use $q=\Delta\theta/P$ in mm⁻¹. A nonpositive response stays in the signed analysis and the prediction errors. Report $Z_{\mathrm{app}}=1/q$ in mm only when $q>0$. This is a net event response expressed as a length. It can reflect interception, runoff, redistribution, observation timing, rainfall error and point representativeness. It cannot identify soil thickness or an infiltration parameter on its own.

For each station-summer with at least three matched events, take the median signed gain. Invert that median only when positive. The resulting depth differs from the median of event depths after removing nonpositive changes. Report both. Pair adjacent years at the same station. Report rank persistence for all qualifying signed pairs, then depth persistence and absolute ratios for pairs with two positive annual estimates. `positive` and `rise005` recalculate medians after filtering by positive response or at least 0.005 m³/m³, respectively. They illustrate selection effects. Other variants use minimum counts of two and four, short storms, drier starts, complete soil maps or omission of the previously influential SNOTEL parent 89184.

For the local order check, average qualifying station gains in each pixel and summer, match the same pixels in adjacent years and compare percentile ranks centred within each parent and year transition. Only groups of at least two matched pixels contribute. Stations contributing to a pixel can change. The same-station analysis is the primary persistence test.

## Soil maps

[properties.py](properties.py) averages the 0 to 5 cm [ISRIC SoilGrids](https://docs.isric.org/globaldata/soilgrids/SoilGrids_faqs_01.html) clay and sand mass fractions (divide mapped values by 1,000) and bulk density (divide by 100 for g/cm³). Use the stored 33 kPa water retention fraction $F_i$, porosity $\phi$ and fitted depth $Z_0$ from the previous experiment. Every station pixel has valid retention. Four parents use the previous convention of assigning the mean retention to 1 to 3 unsampled missing pixels.

$$
D_i=\phi-F_i,\qquad g_i=D_i/\overline D,\qquad Z_{M2,i}=Z_0/g_i .
$$

Average annual station gains at collocated pixels, then take the median of these pixel values across eligible summers. A positive median gives one apparent depth for that pixel. Report pooled Spearman correlations and correlations of percentile ranks centred within each 36 km parent. The latter remove between-parent shifts. Compare $q$ with $1/Z_{M2}$, positive apparent depth with $Z_{M2}$, and $qZ_0$ with $g_i$. Within a parent the M2 gain and retention are deterministically linked. They cannot provide independent evidence. Associations are exploratory and intervals are pointwise.

## Prediction and uncertainty

[predict.py](predict.py) compares $P/Z_0$ and $P/Z_{M2}$ on the same six-hour event windows using either 1 km or 9 km rain. These pulse calculations omit losses, bounds and mean correction. The historical comparator multiplies 1 km rain by the signed median gain of the immediately preceding summer at the same station, with at least three prior events. This benchmark requires in situ history. It is only compared with M1 and M2 on identical support.

The daily benchmark uses the actual archived corrected states. Enclose the event with the preceding and following 11 UTC rainfall boundaries, using that boundary itself when aligned. Keep windows with feasible states, a difference of at most 1 mm between enclosing daily and event rain, and valid original morning ISMN observations at both dates. Deduplicate identical station and date windows. The original observations can follow 11 UTC by several hours, so the daily target and event target differ. Use these comparisons within each clock. Compare the two models at the same forcing scale. Average squared errors over events within station-summer, then over years, stations within parent and parents with equal weights.

For spatial contrasts, delineate common events on the 9 km rainfall series. Require local totals in the same range and dry windows on the tile clock. Average stations per reporting 1 km pixel, retain at least two pixels, and compute the population variance of pixel errors within each tile-event. Average tile-events inside a parent and weight parents equally. For pairwise order, compare predicted and observed gain ranks and, separately, moisture rises where the larger rainfall is at most 1.2 times the smaller. Ties within $10^{-12}$ are excluded. Average comparisons over pairs, then tile-events, then parents.

[statistics_ed.py](statistics_ed.py) resamples whole parents with replacement, preserving all years, storms and colocated stations within each draw. Use 5,000 replicates and percentile limits of 2.5% and 97.5%. Recompute pooled ranks with tie and sampling multiplicity weights. Omit intervals with fewer than four parents or fewer than 80% valid draws. Neighbouring parents can share storms. These intervals describe a limited regional sample. All MSE reduction columns are fractions $1-\mathrm{MSE}_{model}/\mathrm{MSE}_{reference}$. Positive values favour the named model. In `prediction.csv` and `spatial.csv`, `m1_1`, `m2_1` and their 9 km counterparts are pulse estimates. `m1` and `z1` denote archived daily M1 and M2 with 1 km rain. `m9` and `z9` are their 9 km equivalents.

## Additional diagnostics

We added these checks after examining the primary summaries. [checks.py](checks.py) repeats the depth analysis with the median of positive event depths $P/\Delta\theta$ for years with at least three positive rises. Take the median across colocated stations within a year, then across years per pixel. Inverting a median gain can differ from taking a median depth even for an all-positive sample with an even count. [Omissions](results/omissions.csv) drop one parent at a time from each primary comparison.

For the rainfall check, compare the local four-bin sum against the separate daily product on every 11 UTC day overlapping a selected storm or its dry buffers. The `consistent` subset requires complete daily coverage and a maximum discrepancy of 1 mm. The `original` subset excludes any reconstruction in the same six-hour windows. These two filters address different sources of uncertainty.

For the regional control, compute the previous summer's median signed gain across qualifying stations in each other parent, then take the median across these parents. Multiply by local rain. Compare this with the same-station predictor, a nonnegative version of the same-station predictor and zero change. We resample evaluation parents conditional on the historical predictions. The intervals do not include new sampling of the donor network.

[Daily spatial contrasts](results/daily_spatial.csv) use the shared tile clock, the enclosing daily observation and model windows, and the same daily inclusion rule as the point scores. Require at least two different pixels per tile and window after filtering. Average colocated stations before centring and apply the same spatial loss and parent weighting as for the pulse estimates. These daily changes differ from the original transfer study's comparison of daily moisture levels.

## Reproduction

Run at the repository root with the earlier transfer archives, the project's Python environment and the raw ISMN directory in the environment variable `ISMN_ROOT`. The archive extraction caches large GRIBs and remapped arrays on the research drive. Use a fresh output folder if replacing an input version. [audit.py](audit.py) checks endpoints, totals, rank persistence and weighted prediction errors independently of the tabulation code.

```powershell
$base = 'Z:\Data_mat\SM_Disaggregation_VI\event_depth'
$env:OPENBLAS_NUM_THREADS = '1'
$py = 'C:\Users\WBD1\Documents\WD\sm-disaggregation-vi\.venv\Scripts\python.exe'
foreach ($step in 'six_hour','recover','closure','hourly','properties','events','annual','predict','depth_test','checks','audit','figure') {
    & $py -B "event_depth\$step.py" $base
    if ($LASTEXITCODE -ne 0) { throw $step }
}
```

`coverage.csv` supersedes the initial six-hour download counts. All event, sensor and pixel records remain on the research drive. Only aggregate results are included here.
