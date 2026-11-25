# Structure, Attractors and Symbolic Complexity in Boolean and Piecewise Contractive Networks

Computational material accompanying the doctoral thesis of
**William Alberto Funez Izaguirre** (Instituto de Física, Universidad Autónoma
de San Luis Potosí; advisor Dr. Edgardo Ugalde Saldaña).

The repository is organized like the thesis: one top-level folder per part
and, inside it, one self-contained folder per chapter or section that
contains computations, in chapter order. Every section folder holds its source code, its input
and generated data, the exact tables and figures included in the thesis, a
README with the correspondence to numbered tables, figures and statements, and
a checksum manifest that certifies the regenerated outputs.

## Contents

The folders follow the order of the chapters of the thesis.

| Part | Chapter(s) | Folder | Content |
|---|---|---|---|
| I. Boolean networks | 4 (§4.7) | [`boolean_networks/chapter_04_clover_networks/section_4_7_effect_of_induction/`](boolean_networks/chapter_04_clover_networks/section_4_7_effect_of_induction/) | exact law over 13 122 gauge representatives, seeded sample of 4 500 clover networks, comparison with the published article |
| II. Piecewise contractive networks | 5–6 | [`piecewise_contractive_networks/chapters_05_06_exact_symbolic_dynamics/`](piecewise_contractive_networks/chapters_05_06_exact_symbolic_dynamics/) | exact rational verification of every worked example |
| II. Piecewise contractive networks | 7–8 | [`piecewise_contractive_networks/chapters_07_08_numerics_and_mean_field/`](piecewise_contractive_networks/chapters_07_08_numerics_and_mean_field/) | archived simulation summaries, mean-field predictions, tables and figures |

Chapters 1–3 (introduction, preliminaries, induced system) are established
by proof and have no computational material.

```
.
├── README.md  Makefile  requirements.txt  CITATION.cff
├── boolean_networks/                                   Part I
│   └── chapter_04_clover_networks/
│       └── section_4_7_effect_of_induction/
│           ├── src/  data/  results/  tests/  Makefile  checksums.sha256
└── piecewise_contractive_networks/                     Part II
    ├── chapters_05_06_exact_symbolic_dynamics/
    │   └── src/  Makefile
    └── chapters_07_08_numerics_and_mean_field/
        ├── data/archived/  source/  src/  results/  tests/  Makefile  checksums.sha256
```

## Quick start

```sh
git clone https://github.com/willianfunezcr9-afk/Structure-Attractors-and-Symbolic-Complexity-in-Boolean-and-Piecewise-Contractive-Networks.git
cd Structure-Attractors-and-Symbolic-Complexity-in-Boolean-and-Piecewise-Contractive-Networks
python3 -m venv .venv && . .venv/bin/activate      # optional
pip install -r requirements.txt
make                                               # every part, in chapter order (~1 min)
```

`make` regenerates every data file, table and figure that can be
regenerated, reruns the internal checks and compares all outputs with the
archived SHA-256 checksums. Individual parts can be run with
`make part1`, `make part2-theory` or `make part2-numerics`.
Requirements: Python ≥ 3.10, NumPy, SciPy and Matplotlib; no LaTeX
installation is needed.

## Reproducibility principles

* **Exact where possible.** Laws over finite ensembles are computed in
  integer or rational arithmetic; floating point is used only for display.
* **Fixed seeds.** Every random realization generated here comes from a
  recorded seed, written next to the realization in the output files.
* **Archived data are marked as such.** The simulation summaries of Part II
  predate the repository; they are distributed unchanged in
  `data/archived/`, and everything derived from them is regenerated.
* **Built-in checks.** The scripts assert the theorems they rely on (for
  example the semiconjugacy $\mathrm h\circ F=\mathcal F\circ\mathrm h$) on
  every case they enumerate, and stop if any check fails.
* **Certified outputs.** `tests/verify_outputs.py` in each section compares
  the regenerated files with the checksums of the files used in the thesis.

## Citation

See [`CITATION.cff`](CITATION.cff). The published article underlying Part I
is A. España, W. Funez and E. Ugalde, *Dominant vertices and attractors'
landscape for Boolean networks*, Discrete Contin. Dyn. Syst. Ser. B (2026),
[doi:10.3934/dcdsb.2026051](https://doi.org/10.3934/dcdsb.2026051).
