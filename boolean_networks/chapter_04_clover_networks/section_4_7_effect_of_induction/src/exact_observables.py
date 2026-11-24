#!/usr/bin/env python3
"""Section 4.7: exact law of every observable of the signed clover ensemble.

By the gauge reduction of Lemma lem:clover-gauge, every observable depends on a
realization only through its fold pattern c and its cycle-sign vector eps.
For each of the 2*3^(N-2) pairs (c, eps) we enumerate both transition maps
exhaustively and record network- and basin-level observables. Exact rational
weights for p, q in {0.3, 0.6, 0.9} are stored as integers over 10^(3N-4).
This is evidence (E1) of Section subsec:clover47-protocol and the
implementation of Proposition prop:clover47-exact-law.

Every case is checked for the semiconjugacy, the bijection of cycles with
equal least periods and the statewise transient bound of
Lemma lem:clover47-apriori; the weights of each parameter pair are checked to
sum exactly to one.

Outputs (data/generated/):
    exact_networks.csv  one row per gauge representative (13 122 rows):
                        network observables and the nine integer weights w_pq
    exact_basins.csv    one row per matched pair of basins (33 298 rows)

Requirements: Python >= 3.10, NumPy. Reuses the enumeration routines of
paired_clover.py, so the two sources of evidence share the tested code.
"""
import csv
from fractions import Fraction
from itertools import product

import numpy as np

from paired_clover import N, PARAMETERS, maps, decompose, basin_stats
from paths import GENERATED


def case_branches(cuts, eps):
    """Gauge representative omega_{c,eps}: all signs +1 except the return
    edge of each petal, which carries the cycle sign of that petal."""
    starts = [1] + [j for j, cut in enumerate(cuts, 2) if cut] + [N]
    branches = []
    for (lo, hi), e in zip(zip(starts, starts[1:]), eps):
        L = hi - lo + 1
        branches.append((tuple(range(lo, hi)), (1,) * (L - 1) + (e,)))
    return branches


def observe(branches):
    """Network- and basin-level observables of one gauge representative."""
    full, induced, h, ell, _ = maps(branches)
    c, lab, depth = decompose(full)
    cr, labr, depthr = decompose(induced)
    assert np.array_equal(h[full], induced[h])            # semiconjugacy
    aligned = np.array([labr[h[cyc[0]]] for cyc in c])
    assert sorted(aligned.tolist()) == list(range(len(cr)))  # bijection of cycles
    for cyc, k in zip(c, aligned):
        assert len(cyc) == len(cr[k])                         # equal least periods
    delta = depth - depthr[h]
    assert delta.min() >= 0 and delta.max() <= ell - 1       # Cor. clover_bounds(d)
    a, sa, ta = basin_stats(lab, depth, len(c))
    b, sb, tb = (v[aligned] for v in basin_stats(labr, depthr, len(cr)))
    img = np.bincount(labr[np.unique(h)], minlength=len(cr))[aligned]  # |h(C_F)|
    nF, nI = 2**N, 2**ell
    sigma = np.zeros(ell, dtype=np.int64)
    for nodes, signs in branches:
        sigma[len(signs) - 1] += int(np.prod(signs))
    S = np.abs(sigma)
    dominant = int(any(S[t] > S.sum() - S[t] for t in range(ell)))
    periods = [len(cyc) for cyc in c]
    dmax = ta - tb
    net = dict(ell=ell, n_cycles=len(c), period_max=max(periods),
               period_mean=Fraction(sum(periods), len(c)),
               dtv=Fraction(int(np.abs(b * nF - a * nI).sum()), 2 * nF * nI),
               state_mean=Fraction(int(delta.sum()), nF),
               delta_sup=int(delta.max()),
               max_uniform=int(dmax.min() == dmax.max()),
               onto=int(len(np.unique(h)) == nI),
               image_frac=Fraction(len(np.unique(h)), nI),
               dominant=dominant,
               sigma=' '.join(map(str, sigma)))
    basins = [dict(period=periods[i], size_full=int(a[i]), size_induced=int(b[i]),
                   size_image=int(img[i]), dmax_full=int(ta[i]), dmax_ind=int(tb[i]),
                   sum_full=int(sa[i]), sum_ind=int(sb[i]))
              for i in range(len(c))]
    return net, basins


def main():
    # Weight of (c, eps): p^b (1-p)^(N-2-b) times, for each petal of length L,
    # the probability eta_L(q) or 1 - eta_L(q) that its cycle sign equals eps,
    # with eta_L(q) = (1 + (1-2q)^L) / 2 (Lemma lem:etaLq); all factors are
    # scaled to integers over the common denominator 10^(3N-4).
    exp = 3 * N - 4
    den = 10**exp
    nets, bas = [], []
    for cuts in product((0, 1), repeat=N - 2):
        b = sum(cuts)
        starts = [1] + [j for j, cut in enumerate(cuts, 2) if cut] + [N]
        lengths = [r - l + 1 for l, r in zip(starts, starts[1:])]
        for eps in product((-1, 1), repeat=len(lengths)):
            net, basins = observe(case_branches(cuts, eps))
            weights = {}
            for p in PARAMETERS:
                for q in PARAMETERS:
                    w = p**b * (10 - p)**(N - 2 - b) * 10**(exp - (N - 2) - sum(lengths))
                    for L, e in zip(lengths, eps):
                        w *= (10**L + e * (10 - 2 * q)**L) // 2
                    weights[f'w_{p}{q}'] = w
            key = dict(cuts=''.join(map(str, cuts)), eps=''.join('+' if e > 0 else '-' for e in eps))
            nets.append(dict(**key, **net, **weights))
            bas.extend(dict(**key, **bb) for bb in basins)
    for p in PARAMETERS:
        for q in PARAMETERS:
            assert sum(r[f'w_{p}{q}'] for r in nets) == den
    GENERATED.mkdir(parents=True, exist_ok=True)
    for name, rows in (('exact_networks.csv', nets), ('exact_basins.csv', bas)):
        with (GENERATED / name).open('w', newline='', encoding='utf-8') as f:
            w = csv.DictWriter(f, rows[0].keys(), lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
    print(f'{len(nets)} weighted cases, {len(bas)} matched basins; all checks passed; denominator 10^{exp}')


if __name__ == '__main__':
    main()
