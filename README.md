# Structure, Attractors, and Symbolic Complexity in Boolean and Piecewise Contractive Networks

Code and data for a doctoral thesis on dominant vertices and attractors in Boolean networks, and symbolic complexity and mean-field models in piecewise contractive networks.

Computational companion for the doctoral thesis of William Alberto Funez Izaguirre (UASLP).

| Directory | Thesis component |
| --- | --- |
| [clover-dominant-vertices](clover-dominant-vertices/) | Boolean networks: dominant vertices, induced dynamics and the attractor landscape of signed clover networks (Part I). |
| [pcn](pcn/) | Piecewise contractive networks: symbolic complexity, experiment summaries and mean-field comparisons (Part II). |

## Quick checks

Use Python 3, preferably in a virtual environment.

```sh
python -m pip install -r requirements.txt
python clover-dominant-vertices/example_specific_clover.py
python pcn/verify_sweep_data.py
(cd pcn && python reproducibility/scripts/exact_cylinders.py)
(cd pcn && python reproducibility/scripts/build_results.py)
(cd pcn && python reproducibility/scripts/clock_diagnostic.py)
```

The fixed Boolean example checks both the full and induced dynamics. The PCN checks reconstruct the observation table and regenerate the figures and LaTeX tables from archived experiments. See the [PCN reproducibility guide](pcn/README.md) for the distinction between checking archived experiments and rerunning the simulations.

The clover implementation is derived from [the original repository](https://github.com/arletteespana/clover_dynamics) by A. España, W. Fúnez and E. Ugalde; the original Git history and the prepared thesis commit are preserved in [the Git bundle](provenance/tesis-computacional.bundle). To inspect that history, download the bundle and run `git clone -b main tesis-computacional.bundle tesis-computacional`. Cite [Dominant vertices and attractors' landscape for Boolean networks](https://doi.org/10.3934/dcdsb.2026051) when using that implementation. The upstream MIT notice applies to the clover component; it is not asserted for the PCN materials.
