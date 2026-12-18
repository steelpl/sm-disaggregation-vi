# Independent radar and station tests

## Data and screening

Use the existing [PGMN and ISMN inputs](../brf36/README.md) for 2020 through 2024. The calendar of the external test is June through September 2024. The [Texas donor](../texas_drydown/README.md) supplies radar calibration in May through September 2022. Years refer to the observation dates.

1. Inventory ISMN soil moisture files with an upper depth at or above 5.1 cm from the surface and a lower depth of 4.9 to 5.1 cm. Retain latitudes within 60° of the equator and files spanning the beginning of 2024. For the Texas donor require overlap with 2022. Map coordinates in EPSG:6933 using the same EASE origin as the previous trials. Each parent is 36,032.22084 m wide with 36 by 36 equal-area pixels.
2. Require at least four nominal pixels per network and parent in the inventory, 100 available parent days in the test year, archived WBM coverage and at least 60 summer days with three or more observed pixels. The screen found 24 candidate network-parent combinations. One Texas donor, two previously used REMEDHUS parents and nine additional parents remained. The purpose of summer selection is to reduce snow interference. Residual snow and freezing are possible.
3. Use only ISMN G records in [0, 1] m³/m³. Interpolate between valid hourly values to the archived AM scan time for native SMAP, or the median native scan time from previous years for PGMN fills. Average within station, then within pixel. ISMN values serve as point measurements. Sampling and sensor effects remain. Station-level matches and all grid identifiers stay in the private archive.
4. Use the 9 km SMAP L4 Vv8011 model constants for clay, sand, porosity, wilting point and elevation. Sample MSWEP V2.80 daily rain on its 0.1° grid at pixel centres. A field on day $t$ uses rainfall ending at the start of that UTC day. Nominal pixel spacing is finer than the forcing. The [prior study](../wbm_update/README.md) used different regional precipitation inputs. Absolute scores across studies are not directly comparable.

## Satellite data

The [Sentinel-1 RTC collection](https://planetarycomputer.microsoft.com/api/stac/v1/collections/sentinel-1-rtc) is processed by Catalyst and hosted by Microsoft Planetary Computer. Contains modified Copernicus Sentinel data (2021 to 2024), processed by Catalyst and accessed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We used the VV channel and one relative orbit and direction per parent.

Query the centre and require the scene footprint to cover at least 95% of an 11 by 11 grid of parent test points. Rank tracks by number of available prior-year scenes capped at 20, then summer count, descending preference, total prior-year count and track number. Require at least ten prior-year and five summer acquisitions. This retrospective availability screen uses acquisition geometry and dates. It has no access to station values. Keep the full preceding year and May to October in the evaluation year. All 388 unique selected scenes were retrieved by range requests. Adjacent parents can share scenes.

We read the embedded 32-fold overview (about 320 m spacing) and used area averaging of valid positive returns when warping to the equal-area grid. We required 95% coverage per scene. The numerical results depend on these overviews. We did not reconstruct the full-resolution source. A second read at about 160 m for the first July scene of each parent gave spatial correlations of 0.991 to 1.000 after aggregation and natural log transformation. This is a resampling check, independent of ground validation.

For pixel $i$ subtract its preceding-year median log return for this track. Clip the departure to $[-1,1]$ in natural log units and remove its contemporaneous 9 km tile mean. Missing returns or fewer than ten historical values give zero innovation before centring. The most recent pass strictly before the target AM time supplies the innovation. Multiply by $\exp(-d/3)$ for age $d$ in days through day six, then set it to zero. The archive is retrospective and the test does not model product delivery latency.

On Texas data, take the first AM field following each pass within 1.1 days, then pair successive fields separated by at most 16 days. Difference both the radar term and observed minus reference moisture between fields. Centre each difference over the paired pixels within a 9 km area with at least two such pixels. Estimate a single through-origin least squares slope with equal weights per interval, per tile within interval and per pixel within tile. The coefficient was 0.04715 m³/m³ per natural log unit across 12 intervals. Omitting individual intervals gave 0.01324 to 0.08234. Freeze this coefficient for all tests.

## Reconstruction

Let $C_t$ denote the parent observation, $W_t$ the common water balance trajectory and $D_{it}$ the prescribed spatial departure. Take $a_t=\min(1,W_t/W_{t-1})$. Set $R_{i0}=0$ before the May spin-up. The model uses the common-rate special case of the [previous feedback equation](../wbm_update/METHODS.md).

$$
u_{it}=W_t+D_{it}+a_t R_{i,t-1},\qquad
\theta_{it}=\operatorname{clip}(u_{it}+\lambda_t,0,\phi),\qquad
R_{it}=\theta_{it}-C_t-D_{it}.
$$

Select the scalar shift $\lambda_t$ so the mean over 1,296 pixels equals $C_t$. When the bounds are inactive and no residual remains, the common trajectory cancels in the projection. Spatial contrasts then come entirely from the prescribed departures. For a missing or infeasible parent reset the state and skip the date in every method. One XMS-CAT morning exceeded the archived porosity. Each primary method produced 1,341 feasible maps in the 11 evaluation parents, including the two repeat parents.

- `uniform` sets the departures to zero. `soil` uses a static offset from [regional transfer models](../spatial_transfer/README.md) fitted outside the target region, applied to centred land constants. The Texas model uses the 2022 archive and other sites use 2023.
- `common` adds the [Texas 2021 wetting coefficient](../wbm_update/METHODS.md) multiplied by 0.012 and an exponentially filtered spatially centred $\ln(1+P)$ with three-day e-folding time.
- `transfer` adds an alternative [regional rainfall term](../fine_recovery/README.md) to `soil`. Apply selected regional coefficients to the log of one plus the 30-day exponentially weighted rain sum, spatially centred and reduced by its previous-year mean. This is a common MSWEP benchmark across sites.
- `vv` adds the fixed radar correction to `common`. `all_vv` retains variation between tiles. `shift` rolls both axes by four pixels inside each tile. `lag` substitutes the preceding same-track return using the current age multiplier and requires an interpass gap at most 24.1 days. `transfer_vv` adds the correction to `transfer`.

## Scoring and inference

Compute the daily population variance of prediction error across a parent's sampled pixels (minimum three) or within a tile (minimum two). Average equally across qualifying tiles in a parent-day, then dates, then parents. Repeat after differencing over adjacent days at common pixels. The reported skill is $1-\mathrm{MSE}_{model}/\mathrm{MSE}_{reference}$. CSVs report fractions. The tabulated spatial RMSE is the square root of the final MSE. Temporal scores use medians of per-pixel statistics with at least 30 paired days. They include dates with fewer than three operating pixels.

Use 5,000 circular moving-block draws of 30 calendar days, sharing dates across sites and methods, with seed 20261218. Use the 2.5th and 97.5th percentiles of draws with support in every included parent. Additional files report 14-day and 45-day blocks, equal network weights, availability subsets, repeat sites and leave-one-network-out summaries. These intervals describe temporal sampling at fixed sites. They omit parameter estimation, multiplicity and geographical uncertainty. Results are exploratory.

For the error decomposition write daily spatial variance as $\sum_{i<j}(e_i-e_j)^2/n^2$. Retain the original daily weights, including changing pixel counts and tile participation. Split each pair's contribution into its squared weighted temporal mean and its weighted temporal variance. Their sum reproduces the full metric. A persistent difference may include sampling and instrument bias.

## Post hoc tests

- Hold July through September 2024 fixed for the offset tests. At the target pixels estimate the temporal average of daily spatially centred observed moisture minus the 9 km offset in June through September 2023 (at least 60 contributing days) or minus the reference prediction in June 2024 (at least 15 days). Require three pixels on each calibration day. Apply a one-time additive adjustment at eligible pixels, with zero adjustment elsewhere before bounded projection. These runs require local station history.
- For a geographically independent comparison, exclude the entire target network from offset training. Use prior-summer departures at donor pixels with 60 days or more, at least three pixels per parent. Use 2021 in Texas and 2023 elsewhere. Fit a ridge model using centred land properties, three historical radar summaries (median, interquartile range and summer minus non-summer median), or both. Centre predictors and response over eligible donor pixels within each parent. Weight donor networks equally, then parents and pixels within them. Add 0.25 times the diagonal of the predictor moment matrix as the penalty. Bound the added offset to ±0.05 m³/m³, then project. The `old_networks` check restricts donors to the earlier networks, always excluding the target.
- For effective rates, require parent rain above 5 mm followed by four days at or below 2 mm. The local screen imposes those cutoffs at each sampled pixel too. Require the same stations across all five AM fields, three pixels and positive endpoints. Compare $\ln(\theta_0/\theta_4)/4$ without excluding rewetting. Average centred moments over pixels then events. Resample whole parent-events 5,000 times. `prior` and `prior2` require one or two eligible 2023 events per pixel. Their samples differ. These rates describe endpoint ratios, with no claim of independently identifying a physical decay parameter.

## Reproduction

Run Python 3.12 with [pinned dependencies](../pilot/requirements.txt) from the repository root on the analysis machine. Supply a new private archive next to completed `spatial_transfer` and `wbm_update` archives, matching ISMN separate files, the PGMN training product folder, the directory of SMAP L4 constants and the daily MSWEP directory. The product folder must retain its sibling scan-time archive structure. Access to the Planetary Computer STAC and storage endpoints is needed for uncached scenes.

```powershell
python -B independent_recovery/run.py "$env:ARCHIVE" --ismn "$env:ISMN" --product "$env:PGMN" --resources "$env:RESOURCES" --mswep "$env:MSWEP"
python -B independent_recovery/run.py "$env:ARCHIVE" --cached
```

The cached command rebuilds radar signals, maps, scores and the figure. Verification checks acquisition timing, future-input perturbations, map conservation, bounds, network exclusion, identical offset evaluation support and the pairwise error identity. The full cached replay reproduced all 13 aggregate CSVs byte for byte. The maximum mean discrepancy across the checked primary and transferred maps was below $4\times10^{-15}$ m³/m³. Raw and station-level data, grid series, inputs, identifiers, daily fields and complete inventories are kept outside Git.
