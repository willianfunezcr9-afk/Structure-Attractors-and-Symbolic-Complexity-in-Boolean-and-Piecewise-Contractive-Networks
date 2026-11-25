"""Exact verification of the worked examples of Chapters 5, 6 and 8.

Every quantity is computed in rational arithmetic (fractions.Fraction) from
the exact admissibility inequalities of Proposition
prop:pcn-exact-admissibility, with the tie rules of eq:pcn-quantizer
(a coordinate equal to the threshold has symbol 0; a vanishing signed sum
has output 0). The script stops with an AssertionError if any statement of
the thesis listed below fails.

  Example ex:pcn-lift-basin            C(t) = 2, basin masses 3/10 and 7/10
  Theorem thm:pcn-boolean-lift         C(t) = 2^N and cell volumes, all
                                       signed matrices with N = 2, a < a_0
  Example ex:pcn-contraction-switch    C(t), cylinders, two-step images,
                                       separation at t_0 = 2, cycle 3/8, 5/8
  Example ex:pcn-boundary-periodicity  C_inf = 3 and no periodic orbit
  Proposition prop:pcn-cantor-gap      a = 1/3, theta = 1/6: covers miss
                                       theta from t = 2, dist = 1/18
  Example ex:pcn-correlated-cuts       E[2^K] = 9/4 and 5/2

Requirements: Python >= 3.10 (standard library only).
"""
from fractions import Fraction as Q
from itertools import product


def decision(W, z):
    """Signed decision rule B_W of eq:pcn-quantizer (ties give output 0)."""
    return tuple(int(sum(w * (2 * b - 1) for w, b in zip(row, z)) > 0) for row in W)


def cylinders(W, a, theta, t_max):
    """Yield, for t = 0..t_max, the dict word -> (box, shift) of P_t.

    box is a tuple of intervals (lo, hi, lo_closed, hi_closed) in the initial
    coordinates; shift is the vector d_t of eq:pcn-shift, so that the image
    of the cylinder is a^t * box + d_t.
    """
    n = len(W)
    cur = {(): (((Q(0), Q(1), True, True),) * n, (Q(0),) * n)}
    scale = Q(1)
    for depth in range(t_max + 1):
        yield cur
        if depth == t_max:
            return
        nxt = {}
        for word, (box, shift) in cur.items():
            for z in product((0, 1), repeat=n):
                new = []
                for i, (lo, hi, lc, hc) in enumerate(box):
                    if scale == 0:
                        if z[i] != int(shift[i] > theta):
                            break
                    else:
                        u = (theta - shift[i]) / scale
                        if z[i] == 1 and u >= lo:
                            lo, lc = u, False
                        if z[i] == 0 and u < hi:
                            hi, hc = u, True
                    if lo > hi or (lo == hi and not (lc and hc)):
                        break
                    new.append((lo, hi, lc, hc))
                if len(new) == n:
                    b = decision(W, z)
                    nxt[word + (z,)] = (tuple(new),
                                        tuple(a * d + (1 - a) * bi for d, bi in zip(shift, b)))
        cur = nxt
        scale *= a


def counts(W, a, theta, t_max):
    return [len(c) for c in cylinders(W, a, theta, t_max)]


def volume(box):
    v = Q(1)
    for lo, hi, _, _ in box:
        v *= hi - lo
    return v


def F1(x, a, theta, w):
    """One-vertex map with self-weight w."""
    return a * x + (1 - a) * decision([[w]], (int(x > theta),))[0]


def main():
    # Example ex:pcn-lift-basin: B(z) = z, a = 1/5, theta = 3/10.
    a, th = Q(1, 5), Q(3, 10)
    assert counts([[1]], a, th, 6) == [1] + [2] * 6
    P1 = list(cylinders([[1]], a, th, 1))[1]
    masses = sorted(volume(box) for box, _ in P1.values())
    assert masses == [Q(3, 10), Q(7, 10)]

    # Theorem thm:pcn-boolean-lift(i),(iii): every signed matrix with N = 2.
    a, th = Q(1, 5), Q(3, 10)
    for entries in product((-1, 0, 1), repeat=4):
        W = [list(entries[:2]), list(entries[2:])]
        assert counts(W, a, th, 4) == [1] + [4] * 4
        for (z,), (box, _) in list(cylinders(W, a, th, 1))[1].items():
            k = sum(z)
            assert volume(box) == th ** (2 - k) * (1 - th) ** k

    # Example ex:pcn-contraction-switch: w11 = -1, a = 3/5, theta = 1/2.
    a, th, W = Q(3, 5), Q(1, 2), [[-1]]
    hist = list(cylinders(W, a, th, 6))
    assert [len(c) for c in hist] == [1, 2, 4, 4, 4, 4, 4]
    assert {''.join(str(z[0]) for z in w) for w in hist[3]} == {'001', '010', '101', '110'}
    P2 = {''.join(str(z[0]) for z in w): v for w, v in hist[2].items()}
    expected = {'00': (Q(0), Q(1, 6)), '01': (Q(1, 6), Q(1, 2)),
                '10': (Q(1, 2), Q(5, 6)), '11': (Q(5, 6), Q(1))}
    images = {'00': (Q(16, 25), Q(7, 10)), '01': (Q(3, 10), Q(21, 50)),
              '10': (Q(29, 50), Q(7, 10)), '11': (Q(3, 10), Q(9, 25))}
    for w, (box, shift) in P2.items():
        (lo, hi, _, _), = box
        assert (lo, hi) == expected[w]
        # image after two steps: a^2 * box + d_2 (Lemma lem:pcn-rectangular)
        img = (a**2 * lo + shift[0], a**2 * hi + shift[0])
        assert img == images[w]
        assert img[1] < th or img[0] > th          # strict separation at t_0 = 2
    # the return map along the cycle and its fixed point
    g = lambda x: F1(F1(x, a, th, -1), a, th, -1)
    assert g(Q(3, 8)) == Q(3, 8) and F1(Q(3, 8), a, th, -1) == Q(5, 8)
    assert Q(9, 25) * Q(3, 8) + Q(6, 25) == Q(3, 8)

    # Example ex:pcn-boundary-periodicity: a = 1/2, theta = 2/3.
    a, th = Q(1, 2), Q(2, 3)
    assert counts([[-1]], a, th, 8) == [1, 2] + [3] * 7
    low = Q(1, 3)                                   # fixed point of x/4 + 1/4
    assert low / 4 + Q(1, 4) == low and a * low + (1 - a) == th
    assert F1(th, a, th, -1) == Q(5, 6) != low       # the upper phase has symbol 0

    # Proposition prop:pcn-cantor-gap: a = 1/3, theta = 1/6.
    a, th = Q(1, 3), Q(1, 6)
    assert a > min(th, 1 - th)

    def covers(t):
        return {(1 - a) * sum(a**j * e for j, e in enumerate(eps))
                for eps in product((0, 1), repeat=t)}

    assert any(e <= th <= e + a for e in covers(1))
    for t in (2, 3, 4, 8):
        assert not any(e <= th <= e + a**t for e in covers(t))
    dist = min(min(abs(th - e), abs(th - e - a**12)) for e in covers(12))
    assert abs(dist - Q(1, 18)) < a**12 and a**3 < Q(1, 18) < a**2
    for w in (-1, 0, 1):
        c = counts([[w]], a, th, 8)
        assert c[3] == c[-1]                         # constant from t = 2 or 3

    # Example ex:pcn-correlated-cuts.
    indep = sum(p * 2**k for k, p in enumerate((Q(1, 4), Q(1, 2), Q(1, 4))))
    ident = sum(p * 2**k for k, p in enumerate((Q(1, 2), Q(0), Q(1, 2))))
    assert (indep, ident) == (Q(9, 4), Q(5, 2))

    print('Exact checks passed: all worked examples of Chapters 5, 6 and 8 and Theorem thm:pcn-boolean-lift (N = 2).')


if __name__ == '__main__':
    main()
