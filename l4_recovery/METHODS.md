# Data, estimation and reproduction

## Spatial and temporal support

We used SMAP L4 SPL4SMGP.008, the 3-hour time average of surface volumetric water content (`Geophysical_Data/sm_surface`, m³/m³). The [NSIDC product description](https://nsidc.org/data/spl4smgp/versions/8) documents the land model and assimilation of SMAP brightness temperatures. This controlled experiment tests the ability to reproduce the spatial structure of that analysis. It cannot establish the true distribution of water inside a SMAP footprint.

1. Request 07:30 UTC for Spain and 13:30 UTC for the US from 1 May to 30 September in 2023 and 2024. These fixed midpoint times differ from archived AM scan times by up to 1.5 hours. NASA CMR returned [612 selected files](results/granules.csv), including scientific builds Vv8010 and Vv8012 of the same collection. Use authenticated byte ranges to retrieve the relevant HDF5 metadata and surface chunk. Save only the rectangle of interest on the analysis host. Discard fill values and require complete 4 × 4 support. The NASA files use zero-based array indices.
2. Use the frozen 36 km parents from [independent recovery](../independent_recovery/METHODS.md), with one-based row and column. The first child row is four times the parent row minus four, and the same rule applies to the column. All children have equal area on EASE-Grid 2.0, EPSG 6933. Compare the centres computed from the archived 36 km origin and spacing with the L4 constants file. All differences are below 0.00001° [in both coordinates](results/geometry.csv).
3. Form the daily L4 parent by arithmetic averaging. Archive its 16 children separately. May provides WBM spin-up. Only June to September enters the score. In `L4mean` use that aggregate from 1 May 2024. In `PGMN` use the actual AM SMAP L3 series with PGMN gap filling. Match both on the dates when both parent means are finite and within bounds. The L3 mean on 3 September 2024 in XMS-CAT exceeded the archived parent porosity. A total of 491 native and 606 filled parent-days remained at the nine primary parents. [Support and scan offsets](results/support.csv)
4. Use the same practical predictions for `ISMN` and `matchedL4`. Average the previous quality-controlled shallow ISMN records within each nominal 1 km pixel, then average those pixels within their 9 km cell. Use any day with at least two occupied cells. For `matchedL4` substitute L4 only on these same cells and dates. This isolates reference differences from changes in support. The additional `L4` row in `ISMN` scores the unmodified NASA analysis on the point network.

## Models and information available

**Original VI.** We used the [repository MATLAB kernel](../src/+smd/disaggregate_cell.m) of Kim et al. (2017) with the corrected day index and cell maximum option from the [108 km pilot](../pilot_108to36/run_original.m). Fit the original decay, window, slope and intercept to 2021 through 2023 AM L3 with PGMN fills. Profile the `simple` bounds for the US and `remedhus` for Spain. Both streams use identical fits and history until May 2024. Run from 1 January 2024 with up to 365 prior days for initialization. For recursion only, interpolate missing historical parents and limit inputs to feasible values. Exclude infeasible test dates in scoring. Apply the same final bounded mean projection as in the other branches. Twelve raw child predictions across both runs and all parents were outside the parent bounds. [Fitted parameters and diagnostics](results/inversion.csv)

Use the [2021 to 2023 HLS archive](../local_bias/METHODS.md) and [140 additional 2024 scenes](results/hls.csv) with paired Fmask layers. Select one observation per tile-month from January through October 2024 by coverage times clear fraction, then proximity to mid-month, then granule ID. Keep positive quality-controlled monthly 1 km means with at least 50% valid HLS coverage. Require at least half the 81 equal-area pixels for each 9 km mean. Of 720 possible May to September child-months in the nine parents, 652 met this rule. Assign to the 15th and interpolate linearly in time, extending endpoints. Fit-period interpolation stops at the end of 2023. The evaluation period can use later optical scenes, including October. This is a retrospective reconstruction. `proportional` uses the original VI-proportional fallback every day.

**Common WBM.** Reuse [the frozen reference](../independent_recovery/reconstruct.py). It combines the parent WBM trajectory, a 9 km pattern predicted using regional coefficients and SMAP L4 land constants, an exponentially filtered, spatially centred log rainfall term and the remaining error from the preceding bounded update. MSWEP V2.80 rain ends at the beginning of each UTC day. Limit drying persistence to the smaller of one and the ratio of consecutive WBM values. A spatially uniform shift followed by clipping to zero and parent porosity gives the required mean. For an interior solution with zero carried residual, the spatially common WBM trajectory cancels. `static` and `rain` isolate the two spatial inputs.

**Frozen corrections.** Use the previous [network-excluded 1 km predictions](../local_bias/model.py) without re-estimating them against L4. The model `joint` adds the soil, terrain and three-year HLS bias field to the common 1 km map, enforces the parent mean and averages blocks of 9 × 9 pixels. `soil`, `land` and `soil_vi` restrict the predictors. `replay` aggregates the previous clipped combination of soil and within-tile VI. Reproducing the preceding practical maps to within 10⁻¹² is a runtime check.

Let $A$ average 1 km values into 9 km cells and $U$ broadcast back to 1 km. Write $C_t$ for the common solution, $S$ and $V$ for the separately fitted soil and vegetation offsets, and $P_m$ for the bounded projection to mean $m$.

$$
Q_t = P_{m_t}(A C_t + A S), \qquad
F_{t,j}=P_{Q_{t,j}}\left((U Q_t + V - U A V)_j\right).
$$

In `split`, the second projection acts separately on each group $j$ of 81 pixels. This guarantees $A F_t=Q_t$ even near physical bounds. For `split18` let $B$ replace each 2 × 2 group of 9 km cells by its 18 km mean. The added correction is $B A S + (I-B) A V$. This variant gives VI a measurable 9 km role. `no_shared` removes the shared 9 km background while retaining rain, the soil offset and the same porosity constraint.

**Secondary L4 fits.** For each held-out network, use only June through September 2023 L4 labels in the other networks. Give equal weight to networks and then parents. The response is the 2023 mean of the within-parent moisture contrasts. Apply ridge regression with penalty 0.1 times the diagonal of the weighted predictor moment matrix. Cap offsets at ±0.05 m³/m³ and add the original rainfall pulse before projection. `cross_joint` uses SoilGrids, terrain and vegetation, `cross_split18` averages soil and terrain to 18 km and keeps within-18 km vegetation, and `cross_soil` and `cross_land` use smaller predictor sets. Masking every target-network label must leave the [coefficients](results/coefficients.csv) unchanged. `history` uses the target's own 2023 mean contrast and `history_rain` adds the pulse. These last two are known-location controls.

**Post hoc amplitude check.** We observed weak amplitude in the common solution before designing this diagnostic. Using the same 2023 network exclusions, fit a nonnegative through-origin multiplier on the static pattern using mean L4 contrasts and a second multiplier on the rain term using time-centred daily contrasts. `gain_static` changes only the background. `gain_both` applies both gains and subtracts the training summer's local mean rain pulse before scaling. [Donor fits](results/gains.csv)

## Scoring

For each parent-day, let $e_j$ be prediction minus reference over the $n$ available cells. Spatial MSE is $\sum_j(e_j-\bar e)^2/n$. Raw MSE equals spatial MSE plus $\bar e^2$. For full fields this last term is exactly the squared parent error. On sparse ground support it measures the sampled mean difference. Time-average each parent's MSE, average across parents, then take the square root. Calculate relative reduction as $1-\mathrm{MSE}_{model}/\mathrm{MSE}_{comparator}$. In `equal_network` weight each network equally before computing the ratio.

- Alignment is the normalized cross moment of spatial contrasts. Amplitude is the ratio of their root mean squares. Both use the same day and parent weights. For full grids, decompose spatial error into the squared summer mean contrast error and the variance of its temporal departures. For change skill use first differences on adjacent days with at least two common cells.
- Temporal correlation and unbiased RMSE are calculated within cells with at least 30 observations, then averaged within each parent and across parents. `coincident` restricts the sample to native scans matching the midpoint exactly. [Subset estimates](results/subsets.csv)
- Resample 5,000 times, with replacement, either using whole parents or circular calendar blocks of 14, 30 and 45 days shared across parents. Keep fits fixed. Report 2.5th and 97.5th percentiles. Seeds are 20261219 for parents and 20261219 plus block length for dates. The [time intervals](results/comparisons.csv) condition on locations. Parent resampling is sensitive to the nine available units and does not remove dependence within networks.
- Independently recompute full-grid MSE using all 120 unordered differences per parent-day, dividing the sum of squared pair errors by 256. Independently reconstruct ground support using row and column indices. Check [physical constraints](results/conservation.csv), child means and both sets of [score identities](results/checks.csv).

## Reproduction on the analysis host

Use Python 3.12, NumPy, pandas, SciPy, h5py, requests, rasterio, pyproj, Matplotlib and MATLAB R2025b. The remote archive must be next to completed `independent_recovery`, `local_bias`, `wbm_update` and `spatial_transfer` archives. The corresponding linked studies describe their data and preparation. The geometry check uses the constants file under the drive's `Resources` directory. Uncached downloads require authorized NASA Earthdata access on the host. No credentials or station observations are published.

Run from the repository root with the project Python environment active. Set `$b` to the private archive directory. The two acquisition commands can run concurrently.

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
python -B l4_recovery/get_l4.py $b 9
python -B l4_recovery/get_vi.py $b
python -B l4_recovery/prepare.py $b
matlab -batch "addpath('l4_recovery'); run_original_l4('$b')"
python -B l4_recovery/models.py $b
python -B l4_recovery/evaluate_l4.py $b
python -B l4_recovery/verify.py $b
python -B l4_recovery/figure.py
```

The `results` folder contains aggregate tables, public acquisition identifiers and the figure. The downloaded data, private station matches, model inputs, coefficients by grid, maps and daily arrays remain on the remote data drive.

## Source attribution

- Reichle, R., De Lannoy, G., Koster, R. D., Crow, W. T., Kimball, J. S., Liu, Q. & Bechtold, M. (2025). *SMAP L4 Global 3-hourly 9 km EASE-Grid Surface and Root Zone Soil Moisture Geophysical Data*, Version 8. NASA National Snow and Ice Data Center DAAC. [doi:10.5067/T5RUATAQREF8](https://doi.org/10.5067/T5RUATAQREF8). Subset and times above, accessed 19 December 2026. [Land model constants](https://doi.org/10.5067/PXQIBL2ALDZD).
- Kim, S., Balakrishnan, K., Liu, Y., Johnson, F. & Sharma, A. (2017). *Spatial disaggregation of coarse soil moisture data by using high-resolution remotely sensed vegetation products*. IEEE Geoscience and Remote Sensing Letters 14, 1604 to 1608. [doi:10.1109/LGRS.2017.2725945](https://doi.org/10.1109/LGRS.2017.2725945).
- HLS-VI S30 and L30 v2.0, SoilGrids 0 to 5 cm and Copernicus GLO-30 are documented in [local bias](../local_bias/METHODS.md). See [independent recovery](../independent_recovery/METHODS.md) for ISMN, the PGMN-filled L3 series and MSWEP.
