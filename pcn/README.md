# Piecewise contractive networks (PCN)

- `simulation/CMCTJulia.ipynb` is the recovered Julia sweep notebook. It records an example with `N=8`, `p=0.2`, `Ni=5120`, and `T=150`, and exports summaries with the archived CSV schema. Its kernelspec is Julia 1.12. It imports Random, DelimitedFiles and Plots.
- `data/sweeps/` contains the 32 archived summary CSVs from `Complejidad/CMT/`, grouped by threshold (0.3 or 0.5), network size (8–11) and p (0.2, 0.4, 0.6 or 0.8). Every CSV covers ten a values and eleven q values.
- `verify_sweep_data.py` checks all 3,520 rows and recomputes the 80 thesis averages and sample standard deviations for terminal counts and relaxation factors. This verifies the aggregation from the archival summaries.
- [reproducibility](reproducibility/README.md) contains the archived mean-field comparison, Octave references (including `Bin.m` and `regresion.m`), and historical checks for the diagnostic table and one- and two-vertex examples. Use the [audited Part II workflow](../piecewise_contractive_networks/) to regenerate the current thesis figures and tables.

## Rerunning the simulations

Use the recovered notebook as the entry point and save each parameter combination to a fresh output directory so archived summaries are not overwritten. For an exact historical rerun, restore the original parameters, graph and initial conditions or their original random-number-generator state and consumption order, and compare the new sweep outputs against the archived CSVs. The notebook and archive were inspected and the aggregation was verified; an exact from-scratch rerun of all historical realizations has not yet been executed here. A new arbitrary seed would produce a new experiment.
