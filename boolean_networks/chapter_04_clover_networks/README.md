# Chapter 4 — Clover networks with signed majority rule

A *clover network* consists of a root $v_0$ and petals, cycles through $v_0$
that share only the root. With the signed majority rule the root is the
unique dominant vertex, and the induced system of Chapter 3 can be computed
explicitly: it depends only on the recurrence length $\ell$ (the length of
the longest petal) and on the grouped sign vector $\mathcal S$
(Proposition 4.3.3).

| Section | Content | Computational material |
|---|---|---|
| 4.1–4.2 | definition, topology, signed majority rule | — (theory) |
| 4.3 | explicit induced system | — (theory) |
| 4.4 | illustrative five-vertex example | reused as the benchmark of §4.7 |
| 4.5 | bounds on the attractor landscape | verified exhaustively for $N=10$ in §4.7 (Prop. 4.7.8) |
| 4.6 | random ensemble; expected recurrence length | compared with the exact law in §4.7 (Table 4.1) |
| **4.7** | **numerical exploration of the effect of induction** | [`section_4_7_effect_of_induction/`](section_4_7_effect_of_induction/) |

See the [Section 4.7 README](section_4_7_effect_of_induction/README.md) for
instructions.
