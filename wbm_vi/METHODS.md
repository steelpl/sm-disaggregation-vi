# Daily WBM and vegetation experiment

## Model

Let $W_t$ be the archived 36 km WBM value. Let $C_t$ be the morning SMAP L3 retrieval or its PGMN fill. The parent contains $N=1,296$ equal-area pixels of nominal 1 km size. The basic assumption is that pixels differ in their response to a common fractional drydown. All moisture values are volumetric (m³/m³), and time is in days.

**Vegetation.** Collapse clear HLS NDVI observations from the [pilot archive](../pilot/README.md) on the same date to a daily pixel mean. At date $t$, use scenes strictly earlier than $t$. Denote the last clear value by $V$, the trailing mean weighted by $2^{-\mathrm{age}/30}$ by $S$ and the annual mean before the simulation starts by $P$. The latter is fixed at 2020 in Texas and 2023 in the main Spanish prediction. The Spanish regional fit uses the 2022 mean for its 2023 training inputs. For missing histories use the available previous-year mean or its spatial mean. One southern Spanish pixel lacked a history for all 366 days. Form $x_{it}$ from $(P,S-P,V-S)$, subtract each component's full-grid mean and divide by 0.10.

**Rate and offset.** Fit two coefficient vectors $u,v$ from historical spatial contrasts. Use a bounded multiplier for each pixel's fractional decay rate.

$$
k_{0t}=\max(0,\ln W_{t-1}-\ln W_t),\qquad
k_{it}=k_{0t}\exp\left[\ln(3)\tanh\left(\frac{0.5x_{it}^{\mathsf T}v}{\ln(3)}\right)\right],
\qquad b_{it}=0.04x_{it}^{\mathsf T}u.
$$

The rate multiplier lies between one third and three. Wetting days have zero effective drying, so the model does not simulate spatial variation in rainfall. The offset $b$ is a relative local departure. These effective parameters can compensate for each other. They have no unique interpretation as intrinsic soil properties.

**Daily update.** Set $a_{it}=\exp(-k_{it})$ and $a_{0t}=\exp(-k_{0t})$. Start with zero memory and zero rate. Propagate the deviation $r$ remaining after the vegetation offset.

$$
r^-_{it}=a_{it}r_{i,t-1}+(a_{it}-a_{0t})W_{t-1},
\qquad \theta^-_{it}=W_t+b_{it}+r^-_{it}.
$$

Choose one shift $\lambda_t$ for the full grid, with upper bound $\phi$ from the archived parent porosity. Use the mean difference directly when no bound is active and bisection otherwise.

$$
\hat\theta_{it}=\operatorname{clip}(\theta^-_{it}+\lambda_t,0,\phi),
\qquad \frac{1}{N}\sum_i\hat\theta_{it}=C_t,
\qquad r_{it}=\hat\theta_{it}-C_t-b_{it}.
$$

This is the least-squares projection onto the bounded set with the specified mean. The corrected deviation enters the next forecast. Applying the projection repeatedly on the same day leaves the answer unchanged. A spatially uniform WBM increment is absorbed by the mean constraint. WBM affects the spatial pattern through the rate and previous storage in the innovation term. The code carries deviations rather than adding the full offset to yesterday's corrected moisture on every step.

## Calibration and controls

Fit the free trajectories by nonlinear least squares before evaluating the feedback loop. Free trajectories carry $r^-$ directly. Subtract the daily sampled-pixel mean separately from predictions and observations, average squared differences within each day and across days with at least four training pixels, and divide by $0.05^2$. Add $0.25$ times the sum of squared coefficients. Start from zero. Days with few observations still propagate the state. Scaling, half-life, limits and regularization are pilot choices. The 0.05 and 1.0 penalty runs quantify sensitivity.

- `joint` feeds the corrected deviations forward. `open` retains the same coefficients but feeds the free deviations forward. `reset` clears memory before every step. All three enforce the daily parent mean at output.
- `persistent`, `smooth` and `last` use $P$, $(P,S-P)$ and $(P,V-P)$ respectively. Each has its own fit. `bias` and `rate` also refit. `joint_no_k` and `joint_no_b` remove one contribution from the joint fit without refitting. `constant` replaces WBM by a constant, forcing the common rate to zero.
- `fine` and `proportional` are the archived original HLS inversion and proportional allocation. Their input processing and calibration differ from the new models. `coarse` is uniform allocation. Ratios against it measure spatial value added beyond the supplied parent.

## Dates and validation

Texas runs from 1 January 2021 to 7 November 2022. Use 12,539 5 cm ISMN matches from 2021, averaged within each pixel to 11,234 pixel-days before exclusion. Fit on all 2021 Texas pixels outside the target 9 km area, simulate the whole 36 km grid and sample only the excluded area in 2022. Thus the Texas parent score joins predictions from distinct fits. The within-area scores use a single fit per area. The `Texas_repeat` comparison uses all training locations. The full-grid Texas file and map illustration come from that latter fit. For both 2024 Spanish parents, use all 2021 Texas training pixels and start the state on 1 January 2024. The separate regional check calibrates on northern Spanish observations in 2023. Northern validation excludes each target area. The entire southern parent is withheld.

Use the [original pilot matches](../pilot/README.md) at the retrieval time or assigned fill time. Follow the archived production WBM clock, with the following midnight in Texas and the preceding midnight in Spain. The `earlier` run uses the preceding midnight throughout and refits. The Texas dates overlap PGMN model development through 2022. This retrospective evaluation with withheld station data does not establish real-time performance.

Average replicate stations within pixel. Remove the sampled mean separately from each field on each date. Require three sampled pixels per parent or two per local area. Compute spatial MSE over pixels, then local areas when relevant, then days, then parents equally. For changes require the same pixel on adjacent days. Temporal statistics use each station with 30 or more pairs. Report the population standard deviation of daily residuals as ubRMSE. Draw 5,000 circular 30-day block samples with seed 20261218 plus year, synchronizing Spanish dates. Intervals condition on the sites, inputs and fitted models. They omit uncertainty in site selection and do not account for multiple tests.

For [Texas storms](../texas_drydown/METHODS.md), retain the common and local rain screens and use the same stations at the two AM endpoints. For each window with six or more pixels, compare observed and simulated spatial departures. Estimate the observed effective log rate as $\ln(\theta_0/\theta_4)/4$, allowing rewetting. Compare this with the mean local model rate over days 1 to 4 and with the effective rate of the final map. This ratio includes changes in the moisture floor and any wetting. It differs from a fitted three-parameter recession rate. Average second moments over pixels and then storms, and resample whole storms 5,000 times.

## Reproduction

Use Python 3.12, [pinned dependencies](../fine_recovery/requirements.txt) and an external experiment root. Required sibling archives include `pilot_1km`, `texas_drydown` and [brf36](../brf36/METHODS.md) through its grid and hourly caches. Use a fresh output directory when inputs change.

```powershell
$base = Join-Path $env:SM_EXPERIMENT_ROOT 'wbm_vi'
python -m pip install -r fine_recovery/requirements.txt
foreach ($step in 'inputs','simulate','evaluate','regional','storms','checks','plots') {
    python -B "wbm_vi/$step.py" $base
    if ($LASTEXITCODE -ne 0) { throw $step }
}
```

Each external `*_maps.npz` holds daily model fields, the merged parent, date, local rate and bias. Reshape a row in C order to 36 × 36 in the existing EASE grid. The `heldout_private.npz` file stores predictions sampled by fold for evaluation only. Keep all arrays, station records and coefficients outside Git.

Checks cover the uniform limit, future-scene perturbation, bounds, mean constraints, projection idempotence, fold-specific predictions, an independent free-trajectory computation and the identity relating spatial variance to pairwise differences. Rerunning the workflow reproduced all eight aggregate CSV files byte for byte.
