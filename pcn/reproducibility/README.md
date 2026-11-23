# Piecewise contractive networks: computation accompanying the thesis

## Provenance

- The latest compiled comparison of the three cutting laws is archived as
  Entrega_campos_medios_pizarron.zip, dated 11 October 2026. The files
  datos_experimentales_80.csv, comparaciones_480.csv, rho_por_t.csv,
  metricas.csv and source/calcular_original.py are unaltered copies.
- The marginal table by inhibitory probability comes from
  analisis_cmax_alpha_umbral_05_03_modelo_cinetico_campo_medio_fuente.zip.
  Its c_inf_norm column reports normalized terminal counts, not a certified
  infinite-time limit.
- The files comparacion_CM_80.csv, metricas_CM.csv, parametros_CM_mejorado.csv
  and parametros_LOAO_CM.csv come from the separate earlier calibrated
  Octave comparison in Informe_y_codigo_campo_medio_mejorado.zip.
  They are retained for traceability but not used to calibrate Chapter 8.
- CampoMedioMarsellaDos_018.m is a copy of CampoMedioMarsellaDos(2).m.
  CampoMedioMarsellaDos_T25.m is the separate original T=25 version.
  ComplejidadMapeosContractivos.jl is the archived Julia reference example,
  supplied previously as a text file; its code has not been changed.

## Reproduction

From the `pcn/` directory run:

    python3 reproducibility/scripts/build_results.py
    python3 reproducibility/scripts/exact_cylinders.py
    python3 reproducibility/scripts/clock_diagnostic.py

The first script needs NumPy and Matplotlib. It checks original and comparison
rows by key, reconstructs all 480 products and the available finite-window
factors from the saved time fields, checks the reported errors, and writes
three LaTeX tables plus eight vector figures. No results are generated during
LaTeX compilation; the generated files are already included.

The second script uses only the standard library. It enumerates exact
rational cylinders, preserving strict versus weak threshold boundaries.
It checks the one-vertex examples, the possible branching numbers on
two-vertex graphs, and the separated gap for the unrestricted endpoint cover.
The third script regenerates the table with the same first factor for the
two temporal fields. It reads only the 480 archived comparisons and fits no
parameters. None of these operations reruns the original network sweeps.

To recompute the cut fields themselves, copy source/calcular_original.py
and data/datos_experimentales_80.csv to a separate directory and run
the copied Python file with NumPy, SciPy and Matplotlib installed. It
creates CSV, PDF and PNG outputs in that directory. The code expects its
copy of datos_experimentales_80.csv next to it. Do not confuse such a
reconstruction of the comparison with rerunning the simulations.

The Julia reference file is an example of the simulation and counting logic,
not a run manifest for every archived mean. Network seeds, trajectory-level
samples and the exact commands for all reported sweeps were not present
in the recovered numerical bundle. The Octave reference scripts call
the original auxiliary Bin and regresion routines, recovered from Dropbox
and included in `source/` alongside the Octave scripts. The Python comparison implements
the binary history calculation independently.

## Reading the records

- U: state threshold, denoted theta in the thesis.
- a: contraction factor for each branch.
- N: number of vertices. Each observation averages 44 p,q settings.
- Cmax_exp: finite sampled terminal count; c_exp = Cmax_exp / 2^N.
- alpha_exp: relaxation factor rho = exp(m). Values exp(-32) are
  archived sentinels, not measured rates.
- campo = a^t: the geometric input starts at t=0, with a^0=1.
- campo = rho: the archived history field starts with r_0=0. Its
  later values use the code's backward interval and fixed prefactor 0.18.
- c_teor: normalized product approximation. For the history field in the
  overlapping regime this is a numerical approximation on a finite grid.
- alpha_ventana_1_24: theoretical regression factor when all the original
  model-window gaps were resolvable. Blank values are not zeros.

No public GitHub URL is asserted. Cite the version of the source bundle used.
