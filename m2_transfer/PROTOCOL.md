# Geographic transfer of the Texas M2 depth rule

Protocol fixed before computing transfer scores. The Texas results and the availability of station coordinates, parent means and archived WBM parameters are known.

## Sample

Exclude TxSON and its parent. Screen the existing ISMN inventory in the contiguous US bounding box (24 to 49 N, 125 to 66 W) for nominal 5 cm measurements, at least two distinct 1 km pixels in one aligned 9 km tile of the same network, and a fitted production WBM in the 36 km parent. Do not combine networks inside a tile. Use June through September of 2023 and 2024, after the original fitting and validation records. These common months limit winter exposure. Also check July and August. Start the hindcast on 1 January 2021.

The primary comparison requires at least **three reporting pixels** within a 9 km tile on at least 60 dates of a summer. For comparison with Texas also evaluate tiles with at least two pixels, and parent patterns with at least three pixels, on the same 60-day rule. A pixel can contain multiple stations. Do not increase the weight of a pixel by counting colocated sensors. Assess eligibility separately for each target. Report missing support rather than relaxing the primary threshold after scoring.

## Models

Use the version of [M2](../texas_m2/PROTOCOL.md) at `b14089f`. Transfer its equation without fitting to ISMN. Use each cell's original PGMN loss function, bounds, porosity and effective depth in M1. M2 multiplies the reciprocal depth by the local reference deficit divided by the parent mean deficit. No fitted spatial coefficient. Compare 9 and 1 km rainfall drawn from identical MRMS Pass 2 accumulations ending at 11 UTC. Enforce the same daily volumetric mean in all runs. Drop parents without usable retention or WBM inputs. Where a parent value lies outside the feasible bounds, advance both models at the nearest feasible boundary and exclude that date and the next 30 days from evaluation. Do not silently substitute zero rainfall for missing values.

## Assessment

Use morning ISMN flag G and values in [0,1]. Average valid sensors at each station, then stations inside each reporting pixel. Compare moisture levels and anomalies against a previous summer reference, using the Texas paired departure formula and at least 60 valid reference days. Evaluate daily changes on consecutive observations as a diagnostic. Use the same pixels, dates and correction targets for all models.

Score daily spatial MSE after centring both predictions and observations over the reporting pixels of the unit. Within each parent and summer, give each eligible tile equal weight then average summers within a parent and parents equally. Show individual results, network results, and both matched M1 and uniform references. Positive skill means lower MSE. Use paired 30-day circular time blocks within each summer, preserving dates across sites, with 5,000 replicates. Show leave-one-parent-out sensitivity. Intervals conditional on the available locations cannot demonstrate global transferability. A consistent local result should beat matched M1 and the uniform reference across independent parents, including for anomalies.
