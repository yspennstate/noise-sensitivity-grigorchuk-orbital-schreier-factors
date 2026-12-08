#!/usr/bin/env python3
"""Certificate for Section 2 (the lift to Z) and the identities of Section 4.

The ray (orbit of 1^infty) is read off the level-L Schreier graph computed
from the wreath recursion (positions < 2^(L-1) are far from the far end).
For each of the three choices of the letter pair placed on the new bond
(-1,0) it checks, on the window |z| <= M:
  * every letter is an involution of Z moving points by at most one;
  * fold(z s) = fold(z) s, fold(j)=j (j>=0), fold(j)=-j-1 (j<0);
  * c_j = 1/4 for even j, 1/2 for odd j; holding probability 1/4 everywhere;
  * the pair kernel K satisfies K(z,z) >= rho/16 and K(z,z+e) >= rho/16 for
    the four unit vectors e (rho = 0.5, 0.1), and is symmetric;
  * h(j) = 3j + {0 or 1}, Ph = h, increments <= 4, conditional second moment 6;
  * d_s(j) = J_s(j) - J_s(j-1);
  * the conditional cross covariance computed directly from K equals
    B(x,y) = (1-rho)/4 sum_s d_s(x) d_s(y), and B(x,y) = F(x,y) - F(x-1,y).
Exact rational arithmetic (fractions) is used throughout.
"""
import sys
from fractions import Fraction as Fr

L = 11
M = 60
LET = "abcd"


def act(s, w):
    if not w:
        return w
    h, rest = w[0], w[1:]
    if s == "a":
        return (1 - h,) + rest
    if s == "e":
        return w
    sec = {("b", 0): "a", ("b", 1): "c", ("c", 0): "a", ("c", 1): "d",
           ("d", 0): "e", ("d", 1): "b"}[(s, h)]
    return (h,) + act(sec, rest)


def ray(L, length):
    """Positions 0..length of the ray and the action of each letter on them."""
    start = (1,) * L
    order, prev, cur = [start], None, start
    while len(order) <= length + 1:
        nxt = {act(s, cur) for s in LET} - {cur} - ({prev} if prev else set())
        prev, cur = cur, nxt.pop()
        order.append(cur)
    idx = {w: j for j, w in enumerate(order)}
    return {s: [idx[act(s, order[j])] for j in range(length + 1)] for s in LET}


def main():
    R = ray(L, M + 2)
    assert all(R[s][0] == 0 for s in "bcd") and R["a"][0] == 1
    fold = lambda z: z if z >= 0 else -z - 1
    report = []
    for pair in (("b", "c"), ("b", "d"), ("c", "d")):
        def mv(s, z):
            j = fold(z)
            if j == 0 and s in pair:
                return -1 - z  # cross the new bond (-1,0)
            k = R[s][j]
            return k if z >= 0 else -k - 1
        Z = range(-M, M + 1)
        for s in LET:
            for z in Z:
                w = mv(s, z)
                assert abs(w - z) <= 1 and mv(s, w) == z
                assert fold(w) == R[s][fold(z)]
        c = {j: Fr(sum(1 for s in LET if mv(s, j) == j + 1), 4) for j in range(-M, M)}
        for j in range(-M, M):
            assert c[j] == (Fr(1, 4) if j % 2 == 0 else Fr(1, 2))
        for z in Z:
            assert sum(1 for s in LET if mv(s, z) == z) == 1
        # harmonic coordinate
        h = {0: Fr(0)}
        for j in range(0, M):
            h[j + 1] = h[j] + 1 / c[j]
        for j in range(-1, -M - 1, -1):
            h[j] = h[j + 1] - 1 / c[j]
        for j in range(-M + 1, M):
            assert h[j] - 3 * j in (0, 1)
            inc = [h[mv(s, j)] - h[j] for s in LET]
            assert sum(inc) == 0 and max(abs(x) for x in inc) <= 4
            assert sum(x * x for x in inc) / 4 == 6
        d = lambda s, j: h[mv(s, j)] - h[j]
        J = lambda s, j: (h[j + 1] - h[j]) if mv(s, j) == j + 1 else Fr(0)
        for s in LET:
            for j in range(-M + 2, M - 1):
                assert d(s, j) == J(s, j) - J(s, j - 1)
        for rho in (Fr(1, 2), Fr(1, 10)):
            W = range(-12, 13)
            def K(x, y):
                out = {}
                for s in LET:
                    k = (mv(s, x), mv(s, y))
                    out[k] = out.get(k, 0) + (1 - rho) / 4
                for s in LET:
                    for t in LET:
                        k = (mv(s, x), mv(t, y))
                        out[k] = out.get(k, 0) + rho / 16
                return out
            for x in W:
                for y in W:
                    Kxy = K(x, y)
                    for e in ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)):
                        assert Kxy.get((x + e[0], y + e[1]), 0) >= rho / 16
                    for (u, v), p in Kxy.items():
                        assert K(u, v).get((x, y), 0) == p  # symmetry
                    cross = sum(p * (h[u] - h[x]) * (h[v] - h[y]) for (u, v), p in Kxy.items())
                    B = (1 - rho) / 4 * sum(d(s, x) * d(s, y) for s in LET)
                    F = lambda xx: (1 - rho) / 4 * sum(J(s, xx) * d(s, y) for s in LET)
                    assert cross == B == F(x) - F(x - 1)
                    var = sum(p * (h[u] - h[x]) ** 2 for (u, v), p in Kxy.items())
                    assert var == 6
        report.append(f"new bond carries {pair}: involutions, nearest neighbour, fold commutes, "
                      f"c_j alternate 1/4,1/2, holding 1/4, K>=rho/16 on unit steps, K symmetric, "
                      f"h-3j in {{0,1}}, Ph=h, |dh|<=4, bracket 6, d=J-J(.-1), B=F-F(.-1): OK")
    print("\n".join(report))


if __name__ == "__main__":
    main()
