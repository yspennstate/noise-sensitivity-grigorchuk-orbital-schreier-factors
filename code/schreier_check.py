#!/usr/bin/env python3
"""Certificate for Lemma 2.1 and Lemma 2.3 (structure of the Schreier graphs).

Uses only the wreath recursion a=(0 1), b=(a,c), c=(a,d), d=(1,b) on binary
words (first letter = root level).  For each level n <= NMAX it checks:
  * the simple graph underlying the level-n Schreier graph is a path whose
    end vertices are 1^n and 1^(n-1)0;
  * walking from 1^n, bonds alternate: a-bond, then a bond on which exactly two
    of b,c,d swap the endpoints and the third fixes both;
  * b,c,d fix both end vertices;
  * the recursive description used in the proof of Lemma 2.1 (position of xw);
  * position stabilisation: pos_n(u 1^(n-m)) does not depend on n >= m and
    {pos(u 1^(n-m)) : |u|=m} = {0,...,2^m-1};
  * projection consistency used in Lemma 2.3: if u is interior in Gamma_n and
    ux is interior in Gamma_{n+1}, the loop letter at ux equals the loop
    letter at u.
Writes a report to stdout (redirect to data/schreier_check.txt).
"""
import sys

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 12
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


def words(n):
    for k in range(2 ** n):
        yield tuple((k >> i) & 1 for i in range(n))


def path_order(n):
    """Return the list of vertices along the path starting at 1^n, and loop letters."""
    nb = {}
    for w in words(n):
        nb[w] = {s: act(s, w) for s in LET}
        for s in LET:
            assert act(s, nb[w][s]) == w, "not an involution"
    start = (1,) * n
    order, prev, cur = [start], None, start
    while True:
        nxt = {nb[cur][s] for s in LET} - {cur} - ({prev} if prev is not None else set())
        assert len(nxt) <= 1, "vertex of degree > 2"
        if not nxt:
            break
        prev, cur = cur, nxt.pop()
        order.append(cur)
    assert len(order) == 2 ** n, "not a single path through all vertices"
    return order, nb


def main():
    out = []
    pos = {}
    for n in range(1, NMAX + 1):
        order, nb = path_order(n)
        N = len(order)
        assert order[0] == (1,) * n
        assert order[-1] == (1,) * (n - 1) + (0,)
        loops = []
        for j in range(N - 1):
            u, v = order[j], order[j + 1]
            movers = {s for s in LET if nb[u][s] == v}
            if j % 2 == 0:
                assert movers == {"a"}, (n, j, movers)
            else:
                assert len(movers) == 2 and "a" not in movers, (n, j, movers)
                third = ({"b", "c", "d"} - movers).pop()
                assert nb[u][third] == u and nb[v][third] == v
                loops.append(third)
        for end in (order[0], order[-1]):
            for s in "bcd":
                assert nb[end][s] == end
        pos[n] = {w: j for j, w in enumerate(order)}
        # recursive description: pos(xw) in {2 pos(w), 2 pos(w)+1}, x=1 first iff pos(w) even
        if n >= 2:
            for w, i in pos[n - 1].items():
                p1, p0 = pos[n][(1,) + w], pos[n][(0,) + w]
                if i % 2 == 0:
                    assert (p1, p0) == (2 * i, 2 * i + 1)
                else:
                    assert (p0, p1) == (2 * i, 2 * i + 1)
        # projection consistency of loop letters (Lemma 2.3)
        if n >= 2:
            prevloop = {}
            for w, j in pos[n - 1].items():
                if 0 < j < 2 ** (n - 1) - 1:
                    prevloop[w] = [s for s in "bcd" if act(s, w) == w]
            for w, j in pos[n].items():
                if 0 < j < N - 1 and w[:-1] in prevloop:
                    here = [s for s in "bcd" if nb[w][s] == w]
                    assert here == prevloop[w[:-1]], (n, w)
        out.append(f"level {n:2d}: path of {N} vertices, ends 1^n and 1^(n-1)0, "
                   f"bonds alternate a / two-of-bcd, ends fixed by b,c,d: OK")
    # stabilisation of positions of u 1^(n-m)
    for m in range(0, 9):
        vals = []
        for u in words(m):
            ps = {pos[n][u + (1,) * (n - m)] for n in range(max(m, 1), NMAX + 1)}
            assert len(ps) == 1, (u, ps)
            vals.append(ps.pop())
        assert sorted(vals) == list(range(2 ** m))
    out.append("positions of u1^(n-m) independent of n (m<=8, n<=%d) and fill [0,2^m): OK" % NMAX)
    order, nb = path_order(NMAX)
    loops = []
    for j in range(1, 2 * 60, 2):
        u, v = order[j], order[j + 1]
        loops.append(({"b", "c", "d"} - {s for s in LET if nb[u][s] == v}).pop())
    out.append("loop letters on the pair bonds (1,2),(3,4),... of the ray: " + "".join(loops))
    print("\n".join(out))


if __name__ == "__main__":
    main()
