# Texas M2 methods and reproduction

## Model

[The M1 archive](../texas_m1/METHODS.md) supplies the 36 km cell `r101c218`, its PGMN WBM fit, the MRMS Pass 2 daily totals and the morning SMAP L3 series with PGMN gap filling. [simulate.py](simulate.py) checks both rainfall clocks against the M1 inputs and replays each matched constant-depth run, including the states before and after adjustment and the daily shifts. No model parameters are re-estimated.

The only added field is the [ISRIC SoilGrids mean volumetric retention at 33 kPa](https://files.isric.org/soilgrids/latest/data_aggregated/1000m/wv0033/) for 0 to 5 cm. Verify the [source hash](../simple_offsets/retention.py), check the raster units and [area-average](../simple_offsets/predict.py) onto the same 36 by 36 EASE grid (EPSG 6933, 1,000.9 m spacing). Multiply the mapped values by 0.001 to obtain $F_i$ in m³/m³. All 1,296 values are supported. The remapped field agrees with the earlier private Texas extract. Its mean is 0.28533.

Use the archived porosity $\phi=0.49636251$ and $D_i=\phi-F_i$. A fixed infiltrated depth divided by an initial moisture deficit gives a sharp wetting front depth in the [Green-Ampt idealisation](https://www.hec.usace.army.mil/software/hec-ras/documentation/HEC-RAS%20Hydraulic%20Reference%20Manual-v6.4.1.pdf#page=172). M2 borrows that inverse scaling with a fixed reference suction. The replacement of actual antecedent moisture by a retention map and the link between wetting front depth and effective WBM depth are hypotheses. The model does not solve infiltration or estimate the physical depth to bedrock.

$$
g_i = D_i/\overline D,\quad Z_i=200\,\mathrm{mm}/g_i,\quad
x^-_{it}=B\left(x_{i,t-1}+g_iP_{it}/200-L(x_{i,t-1})\right).
$$

$P_{it}$ is rainfall in mm, $L$ is the [M1 piecewise loss function](../texas_m1/balance.py) and $B$ clips to $[0.02,\phi]$. Each corrected state is $B(x^-_{it}+\lambda_t)$ with a single shift chosen to recover the daily parent volumetric mean. Use that state at the next step. The initial state on 1 January 2021 is uniform. Normalising the reciprocal depth fixes the mean response to uniform rain before clipping. Spatial covariance between rain and gain can change the mean increment under uneven rain. The prescribed arithmetic mean of moisture does not constrain total water stored under varying depths. [Conservation checks](results/conservation.csv) include the mean correction and the change in the parent rain term before clipping.

Model names end with the MRMS averaging scale in km. `m36`, `m9` and `m1` are M1. `z9` and `z1` apply the same M2 depth field. Sensitivity runs replace $g_i$ with $(1+g_i)/2$ (`half`), $2-g_i$ (`reverse`) or its 9 km tile mean (`tile`). The latter averages reciprocal depth. All alternatives retain positive gains with mean one.

## Validation

[validate.py](validate.py) reuses the [M1 matching and scoring functions](../texas_m1/scoring.py) and verifies the reference results. [M1 source checks](../texas_m1/results/sources.csv) covered the 40 station files and 70 date and rainfall cutoff combinations. The 5 cm TxSON measurements pass ISMN flag G and physical range checks. The target is the matched morning at 12 or 13:30 UTC. Use MRMS totals ending at 11 UTC as the main forcing and 00 UTC for sensitivity. Two 11 UTC daily totals were rebuilt from shorter intervals. `no_rebuilt` excludes those dates from scoring only. Wet days exceed 5 mm across the parent and dry days have at most 0.5 mm. Native and filled subsets use the parent flag.

Use the [M1 calendar](../texas_m1/METHODS.md) for levels, differences on consecutive mornings at the same station (9,462 pairs) and departures from the January to 7 November 2021 reference (9,481 pairs). Observed anomalies require 60 reference dates. Remove the station's paired mean departure from the parent plus the full reference parent mean. Simulations remove their complete reference means. This reference covers one year.

Average stations in a pixel first. Centre observations and estimates separately across reporting pixels each day. `parent36` uses at least three pixels in the parent. `within9` centres within each eligible tile with at least two pixels. Average squared contrast errors over pixels, then eligible tiles, then days. Station statistics keep the regional signal and require at least ten matches. Station ubRMSE is the population standard deviation of errors.

All CSV skills are fractions. `spatial.csv` uses the uniform reference. `paired.csv` uses the named reference with skill $1-\mathrm{MSE}_{model}/\mathrm{MSE}_{reference}$. For uncertainty, use paired circular 30-day blocks with 5,000 draws (seed 20261217) and percentile limits of 2.5 and 97.5%. Resample all locations together on the full or post-fit calendar and retain eligible dates in each draw. Omit draws with zero reference error. The tables also give 7- and 60-day blocks. Intervals describe temporal sampling conditional on one cell and its stations, with no multiplicity adjustment.

For the planned increment check, let $e$ be the observed contrast minus the M1 contrast and $\delta$ the M2 contrast minus the M1 contrast. The MSE reduction is $2E[e\delta]-E[\delta^2]$. [increment.csv](results/increment.csv) gives both terms divided by M1 MSE.

## Exploratory diagnostics

These analyses followed inspection of the main results. They do not change predictions.

- [partition.py](partition.py) expresses the daily centred residual as the tile mean residual minus the regional mean, plus the pixel residual minus the tile mean. The squared components add after weighting. `parent_pixels` preserves parent scoring, including singleton tiles with zero internal variance. `equal_multi` gives equal weight to tiles with two or more pixels. Its within component exactly reproduces the local score. The two schemes have different support. The by-tile table uses the same anonymous order as the omitted-tile check. Two tiles each have 11 sampled pixels (10 and 11 for anomalies) and two have two each.
- [persistence.py](persistence.py) splits each pixel's daily centred level errors into their weighted time mean over the scored days and deviations from that mean. Preserve each day's original weights. The components are orthogonal in this sample. This diagnostic uses evaluation-period errors and gives no operational bias adjustment. In both decompositions `contribution` divides the component MSE decrease by total matched M1 MSE. Multiply by 100 for percentage points.
- [audit.py](audit.py) reconstructs the depth fields from the prior extract and checks all simulated maps with indexed sums for rainfall, interpolation for the loss curve and the common correction inferred from interior pixels. A separate time-by-station array calculates daily spatial MSE using the population variance of pixel errors. The checks cover both rainfall cutoffs and the sensitivity runs.

## Reproduction

Start at the repository root on the research computer. Use the private [M1 archives](../texas_m1/METHODS.md) and [SoilGrids inputs](../simple_offsets/METHODS.md) in sibling folders under the project data directory. The depth check uses `simple_offsets/grids_101218.npz` as well as the source TIFF. The run used Python 3.12.13, NumPy 2.5.5, pandas 3.1.2, SciPy 1.18.1, rasterio 1.5.2 and Matplotlib 3.11.2.

```powershell
$base = 'Z:\Data_mat\SM_Disaggregation_VI\texas_m2'
$env:OPENBLAS_NUM_THREADS = '1'
$py = 'C:\Users\WBD1\Documents\WD\sm-disaggregation-vi\.venv\Scripts\python.exe'
foreach ($step in 'simulate','validate','partition','persistence','audit','figure') {
    & $py -B "texas_m2\$step.py" $base
    if ($LASTEXITCODE -ne 0) { throw $step }
}
```

The private directory holds depth and state maps, the M2 priors and shifts, matched records, station scores and daily losses. The repository contains only scripts, documentation, aggregate tables and the figure. The figure can be regenerated from the public tables with `python texas_m2/figure.py`.
