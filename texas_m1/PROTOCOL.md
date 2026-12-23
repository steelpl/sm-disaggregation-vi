# Texas M1 rainfall experiment

We checked source availability and the earlier results before writing this plan. No M1 comparison had been inspected. This is an internal retrospective experiment.

1. Freeze the archived WBM depth, high-moisture slope, quantile and porosity of the TxSON morning parent. Reconstruct the original loss curve from its original training inputs and reproduce the archived parent trajectory before running the fine model. No TxSON measurements enter the model.
2. Run 1,296 daily balances. Use the preceding MRMS 24-hour total ending at 11 UTC. Change only its aggregation to 1, 3, 9 or 36 km. Keep the same initial condition and apply the same bounded parent mean constraint every morning. Carry the resulting state forward. Verify rainfall volume and moisture means on every date. Repeat with 00 UTC totals as a timing check.
3. Initialise in January 2021 and use 2021 for spin-up and prior means. Compare on the existing 9,599 TxSON matches from 1 January to 7 November 2022. Show the period from 1 June separately because WBM fitting ended on 31 May 2022. The later period overlaps PGMN validation. Neither period demonstrates geographic transfer.
4. The main question is whether 1 km precipitation reduces spatial MSE against the same model with 9 km precipitation inside common 9 km tiles. Also evaluate spatial error across the parent against 36 km precipitation, point time series, historical-mean anomalies, daily increments and increments on days with more than 5 mm of parent rainfall. Report 30-day paired block intervals and sensitivity to tile omission and timing.
5. Check the earlier empirical MRMS method on the same dates at 00 UTC. Retain the original input and ground data off Git. Report failures and null results alongside gains.
