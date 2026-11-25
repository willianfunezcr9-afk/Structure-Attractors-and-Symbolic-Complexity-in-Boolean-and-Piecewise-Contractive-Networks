# Chapters 7–8 — Numerical experiments and mean-field closures

## Quick start

```sh
pip install -r ../../requirements.txt     # NumPy, SciPy, Matplotlib
make                                      # check, rebuild, rerun, verify (~30 s)
```

or step by step (from `src/`):

```sh
python3 build_results.py         # validates the archive; tables observed/power/errors; ten figures
python3 clock_diagnostic.py      # Table 8.2 (common first factor)
python3 recompute_mean_field.py  # reruns source/calcular_original.py and compares with the archive
python3 ../tests/verify_outputs.py
```

`build_results.py` recomputes each of the 480 archived predictions from its
input sequence, each window fit, and each archived error before it plots or
tabulates anything; it stops on any disagreement. It also checks the bound
$r_j(a;\theta)\le0.18\cdot2^{-j}$ of Lemma 8.5.2 on the whole archived grid.

## Correspondence with the thesis

| Output (`results/`) | Thesis | Script |
|---|---|---|
| `tables/observed.tex` | Table 7.1 | `build_results.py` |
| `tables/power.tex` | Table 7.2 | `build_results.py` |
| `tables/errors.tex` | Table 8.1 | `build_results.py` |
| `tables/clock_diagnostic.tex` | Table 8.2 | `clock_diagnostic.py` |
| `figures/cantor_gap.pdf` | Figure 6.1 | `build_results.py` |
| `figures/observed_sizes.pdf` | Figure 7.1 | `build_results.py` |
| `figures/inhibition.pdf` | Figure 7.2 | `build_results.py` |
| `figures/powerlaw.pdf` | Figure 7.3 | `build_results.py` |
| `figures/history_field.pdf` | Figure 8.1 | `build_results.py` |
| `figures/binomial.pdf` | Figure 8.2 | `build_results.py` |
| `figures/poisson.pdf` | Figure 8.3 | `build_results.py` |
| `figures/exponential.pdf` | Figure 8.4 | `build_results.py` |
| `figures/joint.pdf` | Figure 8.5 | `build_results.py` |
| `figures/relaxation.pdf` | Figure 8.6 | `build_results.py` |

## Directory layout

```
chapters_07_08_numerics_and_mean_field/
├── Makefile  checksums.sha256
├── data/archived/   records, byte-identical to the thesis source bundle
├── source/          original programs (see provenance below)
├── src/             paths.py  build_results.py  clock_diagnostic.py  recompute_mean_field.py
├── results/         tables/  figures/
└── tests/           verify_outputs.py
```

## Data dictionary (`data/archived/`)

- `datos_experimentales_80.csv` — 80 rows indexed by `U` (= θ ∈ {0.3, 0.5}),
  `a` ∈ {0, 0.1, …, 0.9} and `N` ∈ {8, 9, 10, 11}. Each row averages the 44
  combinations p ∈ {0.2, 0.4, 0.6, 0.8}, q ∈ {0, 0.1, …, 1} of the ensemble
  of Definition 7.1.1. `Cmax_exp` is the terminal count $C^{\rm obs}_{\max}$
  (Definition 7.1.2), `alpha_exp` the factor ρ = e^m of (7.2); `DE_*` are
  standard deviations **across the 44 combinations**, not confidence
  intervals. The value e^{-32} of `alpha_exp` is a sentinel, not a rate.
- `comparaciones_480.csv` — for each row, field (`campo`: `a^t` = memory input
  $a^j$, `rho` = history input $r_j$) and law (`modelo`), the plateau `c_teor`
  $=E_\infty$ and the window fit `alpha_ventana_1_24` (blank when
  unidentifiable; blanks are not zeros).
- `rho_por_t.csv` — the history input $r_j(a;\theta)$, $0\le j\le320$
  (eq. 8.4), with the prefactor 0.18 and the backward interval of the
  original script.
- `metricas.csv` — the archived errors of Table 8.1.
- `modelo_cinetico_modulacion_q_resumen.csv` — active-window marginal means
  in q (Figure 7.2); `c_inf_norm` is a normalized terminal count, not a
  certified infinite-time limit.

## Provenance of `source/`

- `calcular_original.py` — the program that produced `comparaciones_480.csv`,
  `rho_por_t.csv` and `metricas.csv` (final comparison of 11 October 2026),
  byte-identical to the thesis bundle. Rerunning it reproduces
  `rho_por_t.csv` byte for byte and the other two files to a relative
  difference below 10⁻¹⁰ (least-squares columns only).
- `CampoMedioMarsellaDos_018.m` (copy of `CampoMedioMarsellaDos(2).m`, with the
  prefactor 0.18) and `CampoMedioMarsellaDos_T25.m` (original T = 25 version),
  byte-identical to the thesis bundle. They call the auxiliary Octave routines
  `Bin` and `regresion`, which were not recovered.
- `ComplejidadMapeosContractivos.jl` — the Julia reference example
  (N = 6, M = 100·2^N, T = 300), transcribed from the thesis bundle with
  normalized line endings; its code is unchanged.

The earlier calibrated Octave comparison (files `comparacion_CM_80.csv`,
`metricas_CM.csv`, `parametros_CM_mejorado.csv`, `parametros_LOAO_CM.csv` of
the thesis bundle) is not used by any display of the thesis and is not
included here.

## Reproducibility

Tables and archived records are deterministic and identical on every
platform. The figures are byte-identical in the reference environment
(Python 3.13, NumPy 2.5.3, SciPy 1.18.1, Matplotlib 3.11.2); with other
Matplotlib versions `tests/verify_outputs.py` reports them separately as
differing only in encoding.
