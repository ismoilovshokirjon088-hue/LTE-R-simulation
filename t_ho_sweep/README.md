# Handover execution time sweep (manuscript Table A2)

Per-point results of the sensitivity of the baseline (C0) and the proposed (C3) configuration to the
handover execution time T_HO.

- `tho_sweep_results.csv` / `tho_sweep_results.json`: the same 128 rows in two formats.
- Grid: T_HO = 30, 50, 100, 200 ms; train speed = 160, 200, 250, 300 km/h; network utilization
  rho = 0.1, 0.3, 0.5, 0.7; configurations C0 and C3.
- Columns: outage probability `P_out`, late-delivery probability `P_late`, mean end-to-end delay,
  deadline-based reliability and the mean number of handovers per run, each with the mean and the
  lower and upper limits of its 95% confidence interval.
- Table A2 of the manuscript reports the 200 km/h rows of this file.
