# Texas M1 methods and reproduction

## Reference water balance

The experiment uses SMAP AM cell `r101c218` and the production PGMN archive `product_training_v1`. [extract.py](extract.py) reads the two overlapping physics files from patches starting at rows 49 and 97 and column 193. It checks that the archived WBM trajectories and the three fitted parameters agree. It also checks the local configuration, input reader and WBM training code against the production source ZIP. The local [PGMN](https://github.com/steelpl/PGMN) checkout for this run was on branch `nc-product-gapfill` at `85dc54e520f9da257a34834573da8f93a7d6719a`.

The production files contain $Z$, $\alpha$, $\beta$ and WBM moisture. We reconstructed the unsaved drydown line from the [archived native AM observations and MSWEP forcing](../brf36/grids.py) with the original `wbm_quantreg` function. Only native SMAP observations enter the line fit. The training record begins on 1 January 2020 and ends on 31 May 2022. All native Texas overpasses fall at or after 12 UTC, hence the following UTC midnight on the original training clock. The production validation period lasts through December 2022.

[recover_loss.m](recover_loss.m) follows production selection. Remove the second endpoint of changes no larger than 1% of the observed training range. Find runs of at least two declining intervals with each gap at most four days, rainfall at most 0.5 mm per interval and both endpoints within porosity. Quantile regression of daily decline on initial moisture at the archived $\beta=0.30$ used 100 intervals from 40 runs. Replaying the original single-precision open-loop series with these parameters reproduced every available archived value. No parameters were optimised on TxSON.

Use $l=0.02$, porosity $\phi=0.49636251$, drydown endpoints $p_1=0.113$ and $p_2=0.356$, and $F(x)=0.0521724261x-0.0021879424$. The loss per day uses the full precision values in [physics.csv](results/physics.csv).

$$
L(x)=
\begin{cases}
(x-l)F(p_1)/(p_1-l) & x<p_1 \\
F(x) & p_1\le x < p_2 \\
F(p_2)+1.5(x-p_2) & x\ge p_2 .
\end{cases}
$$

## Experiment clock, rainfall and state correction

The experiment uses a morning-to-morning step. The [MRMS archive](../texas_drydown/METHODS.md) contains NOAA [MultiSensor QPE Pass 2](https://registry.opendata.aws/noaa-mrms-pds/) 24 h totals ending at 11 UTC each day, prior to the TxSON sampling time. The original 0.01° cells were remapped by area averaging to nominal 1 km EASE cells (EPSG 6933). Two totals, 29 June and 8 July 2022, combine contiguous 12, 6, 3, 1, 1 and 1 h intervals. The 00 UTC sensitivity uses the [previous Texas comparison](../texas_chelsa/METHODS.md) and the accumulation ending at the start of the observation date. Product delivery time is not modelled. This is a retrospective reconstruction.

For the four treatments, average raw rainfall depths within aligned squares of 1, 3, 9 and 36 cells per side and repeat each block mean throughout its block. Thus mean precipitation across the parent is identical at each resolution. The cell side is about 1,001 m. The coarser treatments change the forcing alone. All use 1,296 equal-area cells with the same initial moisture on 1 January 2021 and start updating the next morning. The first year provides spin-up.

[balance.py](balance.py) uses daily rain $P_{it}$ in mm, the effective depth $Z=200$ mm and a common loss function evaluated at each cell's own previous **corrected** state. $Z$ is an effective fitted parameter. The ground observations are at 5 cm. Let $B$ clip a value to $[l,\phi]$ and $C_t$ be the daily AM SMAP L3 value with PGMN fills. The update in m³/m³ is

$$
x^-_{it}= B\left(x_{i,t-1}+P_{it}/Z-L(x_{i,t-1})\right),
\qquad x_{it}= B(x^-_{it}+\lambda_t),
\qquad \frac{1}{1296}\sum_i x_{it}= C_t.
$$

The first clip follows the production water balance. The second implements a constrained least-squares adjustment. Use the mean difference where feasible and otherwise solve for a common shift by bisection. The adjustment is an external moisture increment. Report its size separately from the conservation of precipitation and the prescribed spatial mean. Imposing that mean does not guarantee a closed local water budget. With uniform rain all cells coincide with $C_t$.

## Ground validation and uncertainty

[scoring.py](scoring.py) uses TxSON through the [ISMN archive](https://doi.org/10.5194/hess-25-5749-2021). Retain flag G and volumetric values between 0 and 1. Sample 12 UTC directly or average the 13 and 14 UTC readings for a 13:30 UTC target. The [earlier pilot](../pilot/README.md) supplies the cell assignment and morning clock. Require identical observations across all treatments. All 311 evaluation days have feasible parent means. Morning levels have 9,599 station-days and changes have 9,462. Differences use consecutive matched mornings at the same station before averaging stations in each pixel.

For the one-year anomaly check, use 1 January to 7 November 2021. A station requires 60 observations. Subtract its mean departure from the simultaneous parent over paired dates plus the complete reference-period parent mean. This removes differences in regional conditions caused by missing reference days. Simulations subtract their own complete 311-day means. The uniform baseline therefore has zero spatial contrast. This sensitivity retains 9,481 station-days at 35 stations. It uses a shorter reference period than the [multiyear anomaly study](../anomaly_support/README.md).

[evaluate.py](evaluate.py) subtracts the daily mean of each variable over reporting pixels separately within the parent (at least three pixels) or each 9 km tile (at least two). Average squared errors of the resulting contrasts over pixels, then eligible tiles and days with equal weights. Station statistics retain the common signal. Their ubRMSE is the population standard deviation of the station errors. Report station medians among sites with at least ten pairs. Positive skill is $1-\mathrm{MSE}_{model}/\mathrm{MSE}_{reference}$. CSV skills are fractions. The contrast correlation is the weighted mean cross product divided by the two RMS contrasts. Uniform contrasts have undefined correlation.

For paired intervals draw 5,000 series of circular 30-day blocks on the evaluation calendar, keeping all models and locations together. Use the shorter 160-day calendar for the post-fit period. Apply the subset masks inside each draw. Skip draws without positive reference MSE. Use the 2.5th and 97.5th percentiles. Additional 7- and 60-day intervals appear in [paired.csv](results/paired.csv). These describe time sampling in one cell. The 19 wet days are calendar days, potentially from the same storms. Timing variants classify rain on their own clock.

## Checks and interpretation

- [source_check.py](source_check.py) independently reads 40 station files and checks hourly sampling, including 2021. It reruns the original GRIB checks and remapping for month starts, both endpoints, reconstructed dates and ten days of greatest spatial rainfall variance per clock. The 70 date and cutoff combinations use 80 files.
- [audit.py](audit.py) recalculates rainfall aggregation with cell indices, applies independent piecewise interpolation and checks the bounded projection through its interior and endpoint conditions. It also reconstructs all daily spatial errors as variances of pixel errors. [evaluate.py](evaluate.py) reproduces the 00 UTC scores of the earlier empirical P2 and MRMS9 simulations on the same samples.
- [diagnose.py](diagnose.py) adds exploratory diagnostics after seeing the main results. For simulated and observed contrasts $X,Y$, any constant multiplier $a$ yields $\mathrm{MSE}(a)=E[Y^2]+a^2E[X^2]-2aE[XY]$. The same-sample optimum for nonnegative scaling is $\max(0,E[XY]/E[X^2])$. The gain is bounded by the squared contrast correlation. This diagnostic changes no saved predictions. The rainfall pulse comparison uses $P/Z$ alone for daily changes. Storm omissions remove dates from scoring, leaving the trajectories intact.

## Reproduction

Use the remote research checkout, with PGMN in the sibling project directory, and the existing [BRF](../brf36/METHODS.md), [Texas rainfall](../texas_chelsa/METHODS.md), [TxSON](../texas_drydown/METHODS.md) and [WBM](../wbm_update/METHODS.md) private archives. The production source ZIP, raw ISMN files and cached MRMS GRIBs are required for verification. The project Python environment includes NumPy, pandas, SciPy, h5py, rasterio, pyproj, requests and Matplotlib. MATLAB R2025b runs the production quantile fit.

```powershell
$env:M1_BASE = 'Z:\Data_mat\SM_Disaggregation_VI\texas_m1'
$env:M1_PGMN = (Resolve-Path ..\PGMN).Path
$env:OPENBLAS_NUM_THREADS = '1'
$py = 'C:\Users\WBD1\Documents\WD\sm-disaggregation-vi\.venv\Scripts\python.exe'
if (-not $env:ISMN_ROOT) { throw 'Set ISMN_ROOT to the unpacked archive' }
& $py -B texas_m1\extract.py $env:M1_BASE
if ($LASTEXITCODE -ne 0) { throw 'extract' }
& matlab -batch "addpath('texas_m1');recover_loss(getenv('M1_BASE'),getenv('M1_PGMN'))"
if ($LASTEXITCODE -ne 0) { throw 'recover_loss' }
foreach ($step in 'balance','evaluate','diagnose','audit','source_check','figures') {
    & $py -B "texas_m1\$step.py" $env:M1_BASE
    if ($LASTEXITCODE -ne 0) { throw $step }
}
```

The private directory contains the reference fit, both model archives, pre-adjustment and corrected maps, station matches, site scores and daily losses. Only code, documentation, aggregate CSVs and two small figures are versioned here.
