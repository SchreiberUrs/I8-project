# Classical calculation forecast

**Checked.** The five pilot rows 0, 57, 131, 201 and 261 took 6.843788 process CPU-seconds in the exact sewing batch at niceness 19 and single-CPU affinity. Calls to the two seven-leg blocks numbered 1372 and 2322. Both signed orientation identities and their separate terms agreed exactly on all five.

**Forecast.** Linear extrapolation gives 358.6 CPU-seconds for 262 rows. I allow 20 CPU-minutes for setup, variation, exact-integer fallbacks and final verification. The forecast is below the eight-CPU-hour production threshold in FOLLOWUP-001. The pilot rows will be retained and the remaining 257 computed in bounded groups. No S3 production run is part of this calculation.
