#!/usr/bin/env python3
"""Independent recomputation of d_TV(law(oX_t, oY_t), law(oX_t) x law(oX_t)).

The labelled ray is generated from the recursion of Lemma 2.1 (not from the
tree action used in ray_tv.cpp): bond (2i,2i+1) carries a; on the pair bond
(2i+1,2i+2) the loop letter L(i) is d for even i and sigma^{-1}(L((i-1)/2))
for odd i, where sigma = (b->c, c->d, d->b); the two other letters of b,c,d
swap the endpoints; b,c,d fix 0.

Usage: tv_ray.py HORIZON RHO [RHO ...]   (prints a TSV table)
Exact evolution of the pair law with numpy float64 on {0..HORIZON+1}^2.
"""
import sys
import numpy as np

SIGMA_INV = {"c": "b", "d": "c", "b": "d"}


def loop_letters(n):
    L = []
    for i in range(n):
        L.append("d" if i % 2 == 0 else SIGMA_INV[L[(i - 1) // 2]])
    return L


def ray_perms(W):
    """Permutations of {0..W-1} giving the action of a,b,c,d (truncated at W)."""
    L = loop_letters(W)
    perm = {s: np.arange(W) for s in "abcd"}
    for j in range(W - 1):
        if j % 2 == 0:
            movers = ["a"]
        else:
            movers = [s for s in "bcd" if s != L[(j - 1) // 2]]
        for s in movers:
            p = perm[s]
            p[j], p[j + 1] = j + 1, j
    for s in "abcd":
        assert np.all(perm[s][perm[s]] == np.arange(W))
    return [perm[s] for s in "abcd"]


def run(horizon, rho, report):
    W = horizon + 2
    P = ray_perms(W)
    pair = np.zeros((W, W)); pair[0, 0] = 1.0
    single = np.zeros(W); single[0] = 1.0
    rows = []
    for t in range(horizon + 1):
        if t in report:
            m = t + 1
            tv = 0.5 * np.abs(pair[:m, :m] - np.outer(single[:m], single[:m])).sum()
            rows.append((t, rho, tv))
        if t == horizon:
            break
        m = t + 2  # support after the step is inside {0..t+1}
        A = pair[:m + 1, :m + 1]  # p maps {0..m-1} into {0..m}; row/col m is zero
        shared = sum(A[np.ix_(p[:m], p[:m])] for p in P) / 4
        R = sum(A[p[:m], :] for p in P) / 4
        indep = sum(R[:, p[:m]] for p in P) / 4
        new = np.zeros((W, W)); new[:m, :m] = (1 - rho) * shared + rho * indep
        pair = new
        s1 = np.zeros(W); s1[:m] = sum(single[:m + 1][p[:m]] for p in P) / 4
        single = s1
    return rows


def main():
    horizon = int(sys.argv[1])
    rhos = [float(x) for x in sys.argv[2:]]
    report = {1, 2, 4, 8, 16, 32, 64, 128, 256, 384, 512, 768, 1024, 1536, horizon}
    print("t\trho\ttv\tt*tv")
    for rho in rhos:
        for t, r, tv in run(horizon, rho, report):
            print(f"{t}\t{r}\t{tv:.12g}\t{t * tv:.6f}", flush=True)


if __name__ == "__main__":
    main()
