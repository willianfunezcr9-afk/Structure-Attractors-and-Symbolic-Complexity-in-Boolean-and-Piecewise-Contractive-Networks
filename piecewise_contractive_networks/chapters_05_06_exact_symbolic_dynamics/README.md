# Chapters 5–6 — Exact verification of the symbolic dynamics

Every worked example of Chapters 5 and 6 (and the two cut distributions of
Example 8.6.4) is checked in exact rational arithmetic, using the
admissibility inequalities of Proposition 5.3.3 with the tie rules of
Definition 5.1.1: a coordinate equal to the threshold has symbol 0, and a
vanishing signed sum has output 0.

```sh
make            # or: python3 src/exact_cylinders.py && python3 src/verify_examples.py
```

Only the Python standard library is needed.

| Script | What it certifies |
|---|---|
| `src/exact_cylinders.py` | the archived exact enumerator (unaltered): branching numbers in {1, 2, 4} on two-vertex graphs, the Boolean regime, the boundary saturation of Example 6.3.7 and the separated gap of Proposition 6.3.6 |
| `src/verify_examples.py` | Example 5.4.4 (basin masses 3/10 and 7/10); Theorem 5.4.2 (i),(iii) for all 81 signed matrices with N = 2; Example 5.4.6 (cylinders, two-step images, separation at t₀ = 2, cycle 3/8 ↔ 5/8); Example 6.3.7 (C∞ = 3, no periodic orbit); Proposition 6.3.6 for a = 1/3, θ = 1/6 (covers miss θ from t = 2, dist(θ, K_a) = 1/18); Example 8.6.4 (E[2^K] = 9/4 and 5/2) |

Numbers of statements refer to the current version of the thesis; the
docstrings also give the LaTeX labels.
