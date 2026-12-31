#!/usr/bin/env python3
"""Checks for the note "A sharper lower bound for Spearman's rho in ratio-type
separable copulas". Offline; numpy, mpmath and sympy. Any failure exits non-zero.

Part 1  algebra of Lemma 1 and of the integrals in Lemma 2 (sympy, mpmath)
Part 2  sanity tests of Lemma 2 and of the pair minimum on known copulas
Part 3  the certified lower sum for rho (integers with directed rounding only)
"""
import sys, time
from math import isqrt
import numpy as np, sympy as sp
from mpmath import mp, mpf, iv, quad, sqrt, log, exp

def require(ok, msg):
    if not ok:
        print("FAILED:", msg); sys.exit(1)

mp.dps = 40; iv.dps = 40

# ---------------------------------------------------------------- Part 1
def part1():
    p, q, z, h, y, t = sp.symbols("p q z h y t", positive=True)
    # density numerator P of the source with a - u a' = a(1+1/p), u a' = -a/p
    P = (1 + z) * (1 + z * (1 + 1 / p) * (1 + 1 / q)) - 2 * z / (p * q)
    require(sp.expand(sp.simplify(P * p * q - ((1 + z) * p + z) * ((1 + z) * q + z) + z)) == 0, "Lemma 1")
    c = 2 + h; Q = (h + c * y) ** 2 - 4 * y; D = 1 - 2 * h - h ** 2
    require(sp.expand((c * (1 + y) - 4) + (2 - h - c * y)) == 0, "partial fraction")
    T = sp.expand(sp.together(Q.subs(y, 1 / t - 1) * t ** 2))
    require(sp.expand(sp.simplify(T - (8 * t ** 2 - 4 * (c + 1) * t + c ** 2))) == 0, "substitution")
    require(sp.expand(((c + 1) / 4) ** 2 - c ** 2 / 8 - D / 16) == 0, "discriminant")
    require(sp.expand((1 - h) ** 2 - D - 2 * h ** 2) == 0, "arcosh")
    for hh in ("0.01", "0.1", "0.25", "0.366", "0.41"):
        hh = mpf(hh); cc = 2 + hh; DD = 1 - 2 * hh - hh ** 2
        ym = ((1 - sqrt(DD)) / cc) ** 2; y2 = ((1 + sqrt(DD)) / cc) ** 2
        # y = ym (1-v^2) removes the square-root singularity
        rq = lambda v: cc * sqrt(ym) * v * sqrt(y2 - ym * (1 - v * v))
        lam = 2 * quad(lambda v: (2 - hh - cc * ym * (1 - v * v)) / (1 + ym * (1 - v * v)) / rq(v) * 2 * v * ym if v else mpf(0), [0, .5, 1])
        # split off the pole at y=0, i.e. v=1
        lz = log(ym) + quad(lambda v: ((hh + cc * ym * (1 - v * v)) / rq(v) - 1) * 2 * v / (1 - v * v) if 0 < v < 1 else mpf(0), [0, .5, .9, 1])
        require(abs(lam + log(G(hh))) < mpf(10) ** -12, "lambda(h) closed form")
        require(abs(lz - log(hh ** 2 / DD)) < mpf(10) ** -12, "z(h) closed form")
    print("Part 1 passed")

def G(h):
    r = sqrt(mpf(2)); d = 1 - 2 * h - h * h
    return d ** (r - 1) / (1 + (r - 1) * h) ** (2 * r)

# ---------------------------------------------------------------- Part 2
def pair_min(M, R):
    """min of 1/(1+z)+1/(1+z') for 0<=z,z'<=R and z z'<=M (floating point)"""
    if M >= R * R: return 2 / (1 + R)
    if M >= 1: return 2 / (1 + M ** .5)
    return 1 + (1 - M) / (1 + M + R + M / R)

def part2():
    # copula H_1 of the source, a=b=(1-u)/u, and its asymmetric rescalings: a b >= z(h) must force uv <= G(h)
    hs = [(2 ** .5 - 1) * k / 400 for k in range(1, 400)]
    tight = 0
    for h in hs:
        z = h * h / (1 - 2 * h - h * h); g = float(G(mpf(h)))
        for r in (1, 2, 5, 50):
            a = (z * r) ** .5; b = z / a
            uv = 1 / (1 + a) / (1 + b); require(uv <= g + 1e-14, "Lemma 2 on H_1"); tight = max(tight, uv / g)
    print("Part 2: largest uv/G on H_1:", round(tight, 5))
    rng = np.random.default_rng(1)
    for _ in range(300):
        R = float(np.exp(rng.normal() * 1.5)); M = float(np.exp(rng.normal() * 2)); z = np.linspace(1e-6, R, 4001)
        w = np.minimum(R, M / z); m = (1 / (1 + z) + 1 / (1 + w)).min()
        require(-1e-9 <= m - pair_min(M, R) < 1e-2, "pair minimum")
    require(not (1 / 1.2 + 1 / 1.2 < pair_min(.04, .5)), "control")
    print("Part 2 passed")

# ---------------------------------------------------------------- Part 3
S = 1 << 18                      # fixed-point unit; every z-bound is rounded up
CAP = 1 << 31                    # z >= 2^13 is replaced by the trivial bound C >= 0

def table(N, K):
    """thr[k] >= N^2 G(h_k), zup[k] >= S z(h_k): i j > thr[k] implies a(i/N) b(j/N) < zup[k]/S."""
    r = iv.sqrt(iv.mpf(2)); thr = []; zup = []
    for k in range(1, K):
        # h_k = (sqrt2-1)(1-(1-k/K)^3) rounded to a rational, finer near the right end
        h = (41421356 * (K ** 3 - (K - k) ** 3)) // K ** 3
        if h == 0 or (thr and h == last): continue
        last = h; H = iv.mpf(h) / 10 ** 8; d = 1 - 2 * H - H * H
        require(d.a > 0, "D>0")
        g = iv.exp((r - 1) * iv.log(d) - 2 * r * iv.log(1 + (r - 1) * H)) * N * N
        thr.append(int(mp.floor(mpf(g.b))) + 1); zup.append(int(mp.floor(mpf((H * H / d * S).b))) + 1)
    require(all(x >= y for x, y in zip(thr, thr[1:])) and all(x <= y for x, y in zip(zup, zup[1:])), "monotone table")
    return np.array(thr[::-1], dtype=np.int64), np.array(zup[::-1], dtype=np.int64)

def rho_lower(N, K, rows=None):
    thr, zup = table(N, K)       # thr ascending, zup descending
    def zbound(prod):            # smallest table entry with thr < prod
        k = np.searchsorted(thr, prod, side="left") - 1
        return np.where(k >= 0, zup[np.maximum(k, 0)], CAP)
    i = np.arange(N, dtype=np.int64)
    w = 2 * i - N                # C>=u+v-1 on the diagonal: z <= (1-u)^2/(2u-1)
    diag = np.minimum(zbound(i * i), np.where(w > 0, (N - i) ** 2 * S // np.maximum(w * N, 1) + 1, CAP)); diag = np.minimum(diag, CAP)
    root = np.array([isqrt(int(d) * S) + 1 for d in diag], dtype=np.int64)   # >= S sqrt(d/S)
    total = 0
    for a in range(1, N):
        j = i[1:a + 1]; w = a + j - N
        R = np.minimum(zbound(a * j), np.where(w > 0, (N - a) * (N - j) * S // np.maximum(w * N, 1) + 1, CAP))
        ok = R < CAP
        prod = diag[a] * diag[j]                 # S^2 M  (<= 2^62)
        Mup = np.minimum(prod // S + 1, 1 << 40) # S M rounded up
        sq = root[a] * root[j] // S + 1          # S sqrt(M) rounded up
        caseA = 2 * S * S // (S + R)
        caseB = 2 * S * S // (S + sq)
        # M<1: 1+(1-M)/(1+M+R+M/R)
        caseC = S + np.maximum(S - Mup, 0) * S // (S + Mup + R + prod // R + 1)
        val = np.where(prod >= R * R, caseA, np.where(Mup >= S, np.minimum(caseB, S), caseC))
        # the true minimum is never below the one for the box alone
        val = np.maximum(val, caseA)
        # a capped diagonal entry carries no information: use the box alone
        val = np.where((diag[a] >= CAP) | (diag[j] >= CAP), caseA, val) * ok
        if rows is not None: rows.append(val)
        s = int((j * val).sum()) * a             # i j * val; the factor N^2 S is divided out at the end
        total += 2 * s - a * int(a * val[-1])    # (a,j) and (j,a), diagonal once
    # each ordered pair carries half of the pair sum
    from fractions import Fraction as F
    return F(12 * total, 2 * S * N ** 4) - 3

def part2b(N=120):
    """compare each table value with a direct high-precision evaluation, which must not be smaller"""
    rows = []; rho_lower(N, 3000, rows)
    def zst(p):                  # inverse of G by bisection
        lo, hi = mpf(0), sqrt(mpf(2)) - 1
        for _ in range(45):
            m = (lo + hi) / 2
            if G(m) > p: lo = m
            else: hi = m
        return float(hi * hi / (1 - 2 * hi - hi * hi))
    mp.dps = 20
    fr = lambda i, j: (N - i) * (N - j) / (N * (i + j - N)) if i + j > N else float("inf")
    d = {i: min(zst(mpf(i * i) / N ** 2), fr(i, i)) for i in range(1, N)}
    worst = 1.
    for a in range(1, N, 3):
        for j in range(1, a + 1, 2):
            R = min(zst(mpf(a * j) / N ** 2), fr(a, j)); v = rows[a - 1][j - 1] / S; e = pair_min(d[a] * d[j], R)
            require(v <= e + 1e-9, "table value above direct value at %d %d" % (a, j)); worst = min(worst, v - e)
    mp.dps = 40; print("Part 2b passed, largest loss by rounding and table: %.1e" % -worst)

if __name__ == "__main__":
    T = time.time(); part1(); part2(); part2b()
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 16000
    r = rho_lower(N, 6000)
    print("Part 3: N=%d, certified rho_* >= %.7f  (%.0fs)" % (N, float(r), time.time() - T))
    if N >= 16000:
        from fractions import Fraction as F
        require(r > F(-8533, 10000), "final bound"); print("ALL CHECKS PASSED: rho_* > -0.8533")
