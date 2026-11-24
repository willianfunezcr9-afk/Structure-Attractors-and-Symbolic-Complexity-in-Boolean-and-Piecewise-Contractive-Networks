#!/usr/bin/env python3
"""Section 4.7, evidence (E2): independent seeded sample of signed clover networks.

For each pair (p, q) in {0.3, 0.6, 0.9}^2 the script draws REPEATS = 500
clover networks on N = 10 vertices from the ensemble of
Definition def:clover47-ensemble (fold probability p, inhibition probability
q, unrestricted edge signs). For every realization it

  * tabulates the full transition map F on B^V (2^N states) and the induced
    map on B_ell (2^ell histories, Proposition prop:InducedClover);
  * computes the history map h of the eventual conjugacy;
  * decomposes both transition diagrams into cycles, basins and transient
    times (Section subsec:clover47-protocol);
  * checks the semiconjugacy h o F = (induced map) o h, the bijection between
    cycles with equal least periods, and the bounds of
    Lemma lem:clover47-apriori(b),(d).

The j-th realization of (p, q) uses the recorded seed
    20261124 * 10^5 + 10^4 * (10 p) + 10^3 * (10 q) + j,
so the sample is reproducible bit for bit. This is a new sample; it does not
reproduce the random stream of the published experiment.

Outputs (data/generated/):
    replication_runs.csv  one row per network (4 500 rows)
    paired_basins.csv     one row per matched pair of basins

Conventions: states are encoded as integers by binary expansion with
-1 -> 0 and the first vertex as most significant bit; vertices are indexed
from zero in code (vertex 0 is the root v_0); ties in the signed majority
rule keep the current state.

Requirements: Python >= 3.10, NumPy.
"""
import argparse
import csv
from collections import deque
from fractions import Fraction
from pathlib import Path
import random

import numpy as np

from paths import GENERATED

MASTER_SEED = 20261124
PARAMETERS = (3, 6, 9)   # 10 p and 10 q; probabilities are handled as tenths
N = 10                   # number of vertices
REPEATS = 500            # realizations per parameter pair


def draw_clover(n, p10, q10, rng):
    """Draw one clover network.

    Vertices 1, ..., n-1 lie on a single path; after each interior vertex the
    path is folded back to the root with probability p (a new petal starts).
    Each edge is inhibitory (-1) with probability q. Returns a list of petals
    (nodes, signs): the non-root vertices of the petal and the signs of its
    edges in traversal order, the last sign being that of the return edge.
    """
    starts = [1] + [i for i in range(2, n) if rng.randrange(10) < p10] + [n]
    return [
        (tuple(range(lo, hi)), tuple(-1 if rng.randrange(10) < q10 else 1
                                     for _ in range(hi - lo + 1)))
        for lo, hi in zip(starts, starts[1:])
    ]


def majority(vote, present):
    """Signed majority rule (eq:Majority); a tie keeps the present state."""
    return np.where(vote > 0, 1, np.where(vote < 0, -1, present))


def alphabet(n):
    """Binary weights and the matrix of all 2^n configurations in {-1, 1}^n."""
    weights = 1 << np.arange(n - 1, -1, -1, dtype=np.int64)
    return weights, 2 * ((np.arange(2**n)[:, None] // weights) % 2) - 1


def maps(branches):
    """Tabulate F, the induced map and the history map h.

    Returns (full, induced, history, ell, edges): full[x] = F(x) on 2^N codes,
    induced[y] on 2^ell codes, history[x] = h(x) (the root states
    x_0(t), t = 0, ..., ell-1, packed as bits), the recurrence length ell and
    the signed edge list (1-based vertex labels, root = 1).
    """
    assert all(nodes for nodes, signs in branches)
    n = 1 + sum(len(nodes) for nodes, signs in branches)
    ell = max(len(signs) for nodes, signs in branches)
    nw, x = alphabet(n)
    lw, y = alphabet(ell)
    vote = np.zeros(len(x), dtype=np.int64)
    sigma = np.zeros(ell, dtype=np.int64)
    xx = np.empty_like(x)
    edges = []
    for nodes, signs in branches:
        walk = (0, *nodes, 0)
        for u, v, sign in zip(walk, walk[1:], signs):
            edges.append((u + 1, v + 1, sign))
            if v == 0:
                vote += sign * x[:, u]
            else:
                xx[:, v] = sign * x[:, u]
        sigma[len(signs) - 1] += int(np.prod(signs))   # grouped sign vector S
    xx[:, 0] = majority(vote, x[:, 0])
    full = (((xx + 1) // 2) @ nw)
    yy = np.column_stack((majority(y @ sigma, y[:, 0]), y[:, :-1]))
    induced = (((yy + 1) // 2) @ lw)
    root_bit = (x[:, 0] + 1) // 2
    loc = np.arange(len(x))
    history = np.zeros(len(x), dtype=np.int64)
    for time in range(ell):
        history |= root_bit[loc] << time
        loc = full[loc]
    return full, induced, history, ell, edges


def decompose(successors):
    """Decompose a functional graph into cycles, basin labels and depths.

    Vertices of in-degree zero are removed repeatedly; the survivors are the
    periodic vertices (Lemma lem:functional_graph_structure). Each surviving
    cycle is traversed once, and transient vertices inherit, in reverse
    removal order, the label of their image and depth tau(x) = tau(F(x)) + 1.
    Cost: O(number of vertices).
    """
    step = [int(s) for s in successors]
    indegree = [0] * len(step)
    for v in step:
        indegree[v] += 1
    queue = deque(i for i, d in enumerate(indegree) if d == 0)
    removed = []
    while queue:
        u = queue.popleft()
        removed.append(u)
        v = step[u]
        indegree[v] -= 1
        if not indegree[v]:
            queue.append(v)
    label = [-1] * len(step)
    depth = [0] * len(step)
    cycles = []
    for i, d in enumerate(indegree):
        if d and label[i] < 0:
            cyc = [i]
            label[i] = len(cycles)
            v = step[i]
            while v != i:
                label[v] = len(cycles)
                cyc.append(v)
                v = step[v]
            cycles.append(cyc)
    for u in reversed(removed):
        v = step[u]
        depth[u] = depth[v] + 1
        label[u] = label[v]
    assert -1 not in label
    return cycles, np.array(label), np.array(depth)


def basin_stats(labels, depths, m):
    """Per basin: number of states, sum of depths and maximal depth."""
    sizes = np.bincount(labels, minlength=m)
    sums = np.zeros(m, dtype=np.int64)
    np.add.at(sums, labels, depths)
    maxima = np.zeros(m, dtype=np.int64)
    np.maximum.at(maxima, labels, depths)
    return sizes, sums, maxima


def analyse(branches):
    """Compute and check all observables of one realization."""
    full, induced, h, ell, edges = maps(branches)
    c, lab, depth = decompose(full)
    cr, labr, depthr = decompose(induced)
    assert np.array_equal(h[full], induced[h])
    aligned = np.array([labr[h[cycle[0]]] for cycle in c])
    assert sorted(aligned.tolist()) == list(range(len(cr)))
    assert np.array_equal(aligned[lab], labr[h])
    for cycle, k in zip(c, aligned):
        assert set(h[cycle].tolist()) == set(cr[k]) and len(cycle) == len(cr[k])
    dif = depth - depthr[h]
    assert dif.min() >= 0 and dif.max() <= ell - 1
    a, sa, ta = basin_stats(lab, depth, len(c))
    b, sb, tb = (v[aligned] for v in basin_stats(labr, depthr, len(cr)))
    gap = int(sum(abs(b * len(full) - a * len(induced))))
    tv = Fraction(gap, 2 * len(full) * len(induced))
    max_gap = ta - tb
    assert max_gap.min() >= 0 and max_gap.max() <= ell - 1
    rows = [dict(cycle=cycle[0], induced_cycle=cr[k][0], period=len(cycle),
                 size_full=int(a[i]), size_induced=int(b[i]), sum_depth_full=int(sa[i]),
                 sum_depth_induced=int(sb[i]), max_depth_full=int(ta[i]),
                 max_depth_induced=int(tb[i]))
            for i, (cycle, k) in enumerate(zip(c, aligned))]
    return dict(ell=ell, n_cycles=len(c), period_mean=sum(map(len, c))/len(c),
                period_max=max(map(len, c)), total_variation=float(tv),
                mean_basin_depth_reduction=float(np.mean(sa/a-sb/b)),
                paired_state_mean_reduction=float(np.mean(dif)),
                mean_basin_max_reduction=float(np.mean(max_gap)),
                max_reduction_uniform=int(max_gap.min() == max_gap.max())), rows, edges


def benchmark():
    """Five-vertex network of Example ex:trebol_basic (known by hand)."""
    star = [((i,), (-1 if i in (1, 2, 4) else 1, 1)) for i in range(1, 5)]
    m, cycles, _ = analyse(star)
    assert (m['ell'], m['n_cycles'], m['period_max']) == (2, 1, 4)
    b = cycles[0]
    assert (b['size_full'], b['size_induced']) == (32, 4)
    assert (b['sum_depth_full'], b['sum_depth_induced']) == (28, 0)
    assert (b['max_depth_full'], b['max_depth_induced']) == (1, 0)
    assert m['total_variation'] == 0


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--outdir', type=Path, default=GENERATED,
                        help='output directory (default: data/generated)')
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    benchmark()
    runs, basins = [], []
    for p10 in PARAMETERS:
        for q10 in PARAMETERS:
            for rep in range(1, REPEATS + 1):
                seed = MASTER_SEED*100000 + p10*10000 + q10*1000 + rep
                metrics, rows, edges = analyse(draw_clover(N, p10, q10, random.Random(seed)))
                key = dict(p=p10/10, q=q10/10, realization=rep)
                runs.append(dict(**key, seed=seed,
                                 edges=';'.join(f'{u}>{v}:{s:+d}' for u, v, s in edges),
                                 **metrics))
                basins.extend(dict(**key, **b) for b in rows)
    for name, rows in [('replication_runs.csv', runs), ('paired_basins.csv', basins)]:
        with (args.outdir / name).open('w', newline='', encoding='utf-8') as f:
            w = csv.DictWriter(f, rows[0].keys(), lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
    print(f'Five-vertex benchmark passed; {len(runs)} networks, {len(basins)} paired basins.')


if __name__ == '__main__':
    main()
