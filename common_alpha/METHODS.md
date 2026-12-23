# Methods and reproduction

[Design](PROTOCOL.md) · [Texas WBM](../texas_m1/METHODS.md) · [External validation](../m2_transfer/METHODS.md) · [Isolated storms](../event_depth/METHODS.md)

## Inputs and calibration

The [Texas matches](../texas_m1/scoring.py) contain quality-controlled 5 cm TxSON observations paired to AM SMAP observation times. The [transfer archive](../m2_transfer/model.py) contains daily M1 and M2 moisture and feasible parent targets in 23 other 36 km cells. Each has 36 by 36 nominal 1 km equal-area pixels. Both WBM variants use MRMS MultiSensor Pass 2 rainfall ending at 11 UTC and the archived parent loss curve. M1 uses a common depth within each parent. M2 varies the depth using SoilGrids retention at 33 kPa. Both already include the bounded mean correction. No new WBM fit, precipitation product or soil map enters this test.

[fit.py](fit.py) reads only the June to September 2022 level matches in Texas. Average observations by 1 km pixel. For each day and each 9 km tile, subtract the mean over the same reporting pixels separately from M1 and from observations. Let $X$ and $Y$ denote these respective contrasts. The training loss for an amplitude $a$ is

$$
L(a) = E[Y^2]-2aE[XY]+a^2 E[X^2].
$$

Average first over reporting pixels in a tile-day, then over days in a tile, then over tiles. A tile-day needs two pixels. Each tile needs 60 days. [amplitude.py](amplitude.py) computes these moments. Clip $E[XY]/E[X^2]$ to $[0,1]$ and freeze. The coefficient multiplies an output contrast and is separate from the original PGMN loss parameters. The training and testing locations, networks and dates are disjoint. Previous evaluations on these test sites informed the hypothesis, so this is a retrospective transfer test.

## Daily maps and supports

[prepare.py](prepare.py) applies the frozen rule to each complete M1 map. For target $C_t$ and M1 state $x_{it}$, store $C_t+\alpha(x_{it}-\bar x_t)$ with $\bar x_t$ over all 1,296 pixels. Do not feed these estimates into the recursion. On valid dates $\bar x_t=C_t$ to numerical precision. The convex combination preserves the bounds and target. It imposes no additional water balance equation.

Each private `scaled_{cell}_private.npz` contains `date` (YYYYMMDD), `keep`, `water` (date by 1,296 pixels in row-major order), `target`, `phi` and `alpha`. Reshape one row to 36 by 36. Invalid maps are NaN. The original filter excludes infeasible days and the next 30 days. The [map checks](results/maps.csv) report coverage in both test summers. Original station matches require ISMN flag G and valid moisture in [0,1]. See the underlying archives for sensor averaging, overpass interpolation and spin-up.

For all daily spatial comparisons average colocated stations after constructing each target, then centre over the same reporting pixels. Use two or more pixels per tile-day (`local2`), three per tile-day (`local3`), or three across the parent (`parent`). Retain units with at least 60 days in each included summer. Average pixel errors squared within each day, days within tile-summer, tiles within parent-summer, summers within parent, then parents. At `point` scale retain the common parent signal and give stations with 60 or more days equal weight within a parent-summer. A `unit_day` therefore counts one tile-day, parent-day, station-day or shared storm window as appropriate. The network and omission tables refer to the primary spatial target.

- `level` uses morning moisture. `change` requires consecutive valid mornings at the same station. For `anomaly`, subtract the previous summer's mean observed departure from the parent on paired dates plus the common parent reference mean. Require 60 matched prior observations. Model reference values use the common feasible calendar. These operations are linear in the fixed multiplier.
- `storm` uses the [archived daily spatial storm sample](../event_depth/results/daily_spatial.csv). Require 5 to 30 mm over 6 to 24 hours on a common tile clock, local rain in the same range, adjacent dry windows and matched enclosing daily observations with no more than 1 mm difference between local daily and event rain. Use actual daily WBM changes. Average pixel contrast errors squared within a tile-window, windows within parent, then parents. No 60-day screen applies.
- `expanded` includes all eligible maps. `complete` excludes the four candidates that used mean retention on one to three unobserved pixels. `omit89184` removes the previously influential SNOTEL cell. The half-amplitude check fixes $a=0.5$. For `other_networks`, fit one coefficient per held-out network using only the other non-Texas networks in the summers of 2021 and 2022. This checks dependence on the Texas donor and does not yield a single national coefficient.

## Inference and checks

[compare.py](compare.py) gives the MSE reduction $1-L_{method}/L_{reference}$ as a fraction. Positive values favour the named method. Calculate RMSE after pooling MSE. For 95% intervals draw 5,000 paired samples of whole 36 km test cells with replacement. Hold predictions fixed. Omit intervals for fewer than four cells. Intervals are pointwise and assume exchangeable cells. The number of cells and the dominance of SNOTEL limit geographic inference.

For [joint intervals](results/joint_bootstrap.csv), also draw circular blocks on each 122-day summer calendar independently by year, sharing each year's selected dates across locations. Refit the Texas coefficient in each replicate. Keep the original eligible tiles and recompute the test moments within each draw. Combine the test parents with resampled multiplicities. The main block length is 30 days with 7 and 60 days as checks. This estimates temporal and test-region uncertainty conditional on the single Texas training parent.

[audit.py](audit.py) verifies the training slope by summing products of all pairwise differences divided by the squared pixel count. It checks the stored maps against a convex combination and recomputes the primary spatial MSE as the variance of pixel errors using those maps. It also verifies the original transfer and storm baselines. [diagnose.py](diagnose.py) separates each pixel's weighted mean centred error in a tile-summer from deviations around that mean. Squared components sum to MSE. Their contributions to skill divide component MSE reductions by total M1 MSE. This descriptive split uses test errors and never changes the maps.

For a common multiplier, completing the square gives the lowest possible loss $E[Y^2]-E[XY]^2/E[X^2]$ even if the coefficient could use the evaluation sample. Thus $\rho^2$ bounds the possible gain over uniform, where $\rho=E[XY]/\sqrt{E[X^2]E[Y^2]}$. The [bound](results/limits.csv) applies to the sampled contrasts and the stated weights. It is not a prediction score.

## Reproduction

Run at the repository root in the research environment with the previous `texas_m1`, `m2_transfer` and `event_depth` archives together under the data root. The WBM and MRMS processing is already complete in those archives. The new steps require Python, NumPy, pandas, SciPy, pyproj and Matplotlib. [figure.py](figure.py) uses only the aggregated tables.

```powershell
$base = 'Z:\Data_mat\SM_Disaggregation_VI\common_alpha'
$env:OPENBLAS_NUM_THREADS = '1'
$py = 'C:\Users\WBD1\Documents\WD\sm-disaggregation-vi\.venv\Scripts\python.exe'
New-Item -ItemType Directory -Path $base -Force | Out-Null
foreach ($step in 'fit','prepare','compare','audit','diagnose','figure') {
    & $py -B "common_alpha\$step.py" $base
    if ($LASTEXITCODE -ne 0) { throw $step }
}
```
