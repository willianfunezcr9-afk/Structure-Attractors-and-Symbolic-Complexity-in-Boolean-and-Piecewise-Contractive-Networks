# Section 4.7 — Numerical exploration of the effect of induction

Code and data for Section 4.7 of the doctoral thesis *Structure, Attractors and
Symbolic Complexity in Boolean and Piecewise Contractive Networks*
(W. A. Funez Izaguirre, Instituto de Física, UASLP).

The section compares, on the random ensemble of signed clover networks with
$N=10$ vertices, the full Boolean dynamics $F$ on $\mathrm{B}^V$ with the
induced system $\mathcal{F}$ on $\mathrm{B}_\ell$ obtained from the dominant
root (Chapter 3 and Proposition 4.3.3). It measures
which features of the attractor landscape the induction preserves exactly
(cycles and least periods) and which it redistributes (basin masses and
transient times), for the nine parameter pairs
$(p,q)\in\{0.3,0.6,0.9\}^2$ (fold probability $p$, inhibition probability $q$).

## Three sources of evidence

| | Evidence | Script | Thesis reference |
|---|---|---|---|
| **E1** | **Exact law.** By the gauge reduction (Lemma 4.7.5) every observable depends only on the fold pattern and the cycle-sign vector, so the $2\cdot3^{8}=13\,122$ gauge representatives are enumerated exhaustively and weighted by exact rational probabilities (integers over $10^{26}$). | `src/exact_observables.py` | Prop. 4.7.6, Prop. 4.7.7, Prop. 4.7.8 |
| **E2** | **Independent sample.** 500 networks per pair $(p,q)$, unrestricted edge signs, recorded seeds; every one of the 4 500 networks reproduces the observables of its gauge representative. | `src/paired_clover.py` | §4.7.3, χ² tests |
| **E3** | **Published summaries.** Tables 1–4 of España, Funez and Ugalde (2026), transcribed without modification. | `data/published/` | §4.7.5 |

`src/make_section47.py` combines the three and writes every table, figure and
number quoted in the section.

## Quick start

```sh
pip install -r ../../../requirements.txt     # NumPy, SciPy, Matplotlib
make                                         # regenerate everything and verify
```

or, equivalently, without `make` (from this directory or any other):

```sh
python3 src/paired_clover.py        # E2: data/generated/replication_runs.csv, paired_basins.csv   (~5 s)
python3 src/exact_observables.py    # E1: data/generated/exact_networks.csv, exact_basins.csv      (~10 s)
python3 src/make_section47.py       # results/tables, results/figures, results/numbers47.json     (~15 s)
python3 tests/verify_outputs.py     # SHA-256 comparison with checksums.sha256
```

Running times were measured on a single core. No LaTeX installation is
needed: figures use Matplotlib mathtext with Computer Modern fonts.

Every script also runs a set of internal checks and stops with an
`AssertionError` if any fails: the hand-computed five-vertex benchmark of
Example 4.4.1; for every network, the semiconjugacy
$\mathrm{h}\circ F=\mathcal{F}\circ\mathrm{h}$, the bijection between cycles
with equal least periods, and the bounds of Lemma 4.7.3; and, for every
parameter pair, that the exact weights sum to one.

## Correspondence with the thesis

| Output | Thesis | Content |
|---|---|---|
| `results/tables/tab47_recurrence.tex` | Table 4.1 | exact law of the recurrence length $\ell$ |
| `results/tables/tab47_attractors.tex` | Table 4.2 | number of attractors $N_{\mathcal A}$, mean period $\langle P\rangle$, dominant regime $\mathsf D$ |
| `results/tables/tab47_basins.tex` | Table 4.3 | basin ratios $\varrho$, $\bar R$ and total variation $d_{\mathrm{TV}}$ |
| `results/tables/tab47_transients.tex` | Table 4.4 | transient reduction $\overline{\Delta\tau}_{\max}$, $\bar\delta$, sharpness of $\delta^{*}\le\ell-1$, event $\mathsf U$ |
| `results/figures/fig47_exact_laws.pdf` | Figure 4.2 | law of $\ell$ and survival function of $N_{\mathcal A}$ |
| `results/figures/fig47_periods.pdf` | Figure 4.3 | maximal periods versus $\ell$; dominant regime |
| `results/figures/fig47_published_comparison.pdf` | Figure 4.4 | published (E3) versus exact (E1) versus sample (E2) |
| `results/figures/fig47_basins_transients.pdf` | Figure 4.5 | basin masses and sharpness of the transient bound |
| `results/numbers47.json` | text of §4.7 | every number quoted in the section, per $(p,q)$ and global |

Numbers of tables, figures and statements refer to the current version of the
thesis; the LaTeX labels (`tab:clover47-*`, `fig:clover47-*`,
`prop:clover47-*`, `lem:clover-gauge`) are also cited in the code.

## Directory layout

```
section_4_7_effect_of_induction/
├── Makefile
├── checksums.sha256          SHA-256 of every data file and result
├── src/
│   ├── paths.py              directory layout (single source of truth)
│   ├── paired_clover.py      E2 + shared enumeration routines
│   ├── exact_observables.py  E1 (imports the routines of paired_clover.py)
│   └── make_section47.py     tables, figures, numbers47.json
├── data/
│   ├── published/            E3, transcribed from the article
│   └── generated/            written by the two enumeration scripts
├── results/
│   ├── tables/               LaTeX tables \input by the thesis
│   ├── figures/              vector PDF figures included by the thesis
│   └── numbers47.json
└── tests/
    └── verify_outputs.py
```

## Data dictionary

**`data/generated/exact_networks.csv`** — one row per gauge representative.
`cuts`: fold pattern $c\in\{0,1\}^{8}$ (its $k$th entry is 1 when the path
returns to the root right after the $k$th non-root vertex); `eps`: cycle signs of the petals ($+$/$-$); `ell`: recurrence
length; `n_cycles`, `period_max`, `period_mean`: number of attractors, maximal
and mean least period; `dtv`: total variation distance between the basin
distributions of $F$ and $\mathcal F$; `state_mean`, `delta_sup`: mean and
maximum of the statewise transient reduction $\delta(x)$; `max_uniform`: 1 if
$\Delta\tau_{\max}$ is constant over basins; `onto`, `image_frac`: whether
$\mathrm h$ is onto and the fraction of $\mathrm B_\ell$ it covers;
`dominant`: event $\mathsf D$ (one entry of $|\mathcal S|$ outweighs the
rest); `sigma`: grouped sign vector $\mathcal S$; `w_pq`: exact probability of
the class for $(p,q)=(0.p,0.q)$, as an integer over $10^{26}$. Fractions are
written as `a/b`.

**`data/generated/exact_basins.csv`** — one row per matched pair of basins
$(\Lambda,\Lambda^{\mathcal F})$: `period`, basin sizes `size_full`,
`size_induced`, size of $\mathrm h(\mathcal C_F(\Lambda))$ `size_image`,
maximal depths `dmax_full`, `dmax_ind`, and sums of depths `sum_full`,
`sum_ind`.

**`data/generated/replication_runs.csv`** — one row per sampled network:
`p`, `q`, `realization`, `seed`, the signed edge list `edges`
(`u>v:±1`, root = vertex 1) and the network observables.

**`data/generated/paired_basins.csv`** — one row per matched pair of basins of
the sample, with the same quantities as `exact_basins.csv`.

**`data/published/`** — `published_summary.csv` (central value and empirical
5th/95th percentiles of $N_{\mathcal A}$, $\langle P\rangle$, $\bar R$ and
$\overline{\Delta\tau}_{\max}$; column names follow the article, although
Section 4.7.5 shows that the reported central values are interval midpoints)
and `published_references.csv` (mean and standard deviation of $\ell$ and of
the reference row).

## Conventions

* States are encoded as integers by binary expansion with $-1\mapsto0$, the
  root being the most significant bit; vertices are 0-based in code and
  1-based in the edge lists and in the thesis.
* Ties in the signed majority rule keep the current state.
* Exact quantiles: $Q_u(X)=\min\{x:\mathbb P(X\le x)\ge u\}$.
  Sample quantiles: linear interpolation at rank $1+(m-1)u$.
* Basin-level observables use the pooled law that gives each pair
  $(\omega,\Lambda)$ weight proportional to $\mathbb P_{p,q}(\omega)$.
* Seeds: realization $j$ of $(p,q)$ uses
  `20261124*10**5 + 10**4*(10p) + 10**3*(10q) + j`.

## Reproducibility

The CSV files, tables and `numbers47.json` are computed in integer or
rational arithmetic from fixed seeds and are identical on every platform.
The PDF figures are byte-identical with the reference environment below; with
other library versions `tests/verify_outputs.py` reports them separately as
differing only in encoding.

Reference environment: Python 3.13, NumPy 2.5.3, SciPy 1.18.1,
Matplotlib 3.11.2 (any Python ≥ 3.10 with recent versions of these libraries
produces the same data and tables).

## Reference

A. España, W. Funez and E. Ugalde, *Dominant vertices and attractors'
landscape for Boolean networks*, Discrete and Continuous Dynamical
Systems – Series B (2026), DOI
[10.3934/dcdsb.2026051](https://doi.org/10.3934/dcdsb.2026051).
