# Part I — Boolean networks

Computational material for Part I of the thesis, which studies Boolean
networks on $\mathrm{B}=\{-1,1\}$ through their dominant vertices: the
recurrence length $\ell$ of a dominant set determines an induced system on
$\mathrm{B}_\ell$ that is eventually conjugate to the original dynamics and
therefore retains its periodic attractors and their least periods.

| Chapter | Topic | Computational material |
|---|---|---|
| 2 | Preliminaries: Boolean networks, interaction graphs, transition diagrams | — (theory and worked examples) |
| 3 | The induced system and the eventual conjugacy | — (theorems; examples checked in the text) |
| 4 | Clover networks with signed majority rule | [`chapter_04_clover_networks/`](chapter_04_clover_networks/) |

The results of Chapters 2 and 3 are established by proof, and their examples
are small enough to be verified by hand. The first numerical study of Part I
is Section 4.7, which quantifies on a random ensemble of clover networks what
the induction preserves and what it redistributes:

* [`chapter_04_clover_networks/section_4_7_effect_of_induction/`](chapter_04_clover_networks/section_4_7_effect_of_induction/)
  — exact law over the 13 122 gauge representatives, an independent seeded
  sample of 4 500 networks, and the comparison with the published experiment
  of España, Funez and Ugalde (2026).

## Running everything in Part I

```sh
pip install -r ../requirements.txt
make -C chapter_04_clover_networks/section_4_7_effect_of_induction
```

The whole of Part I regenerates in about thirty seconds on one core and ends
with a SHA-256 verification of every data file, table and figure.
