#!/usr/bin/env python3
"""Checks for the note "Randomized distribution-oblivious stopping with two i.i.d. costs".
Offline; needs mpmath. Any failure exits non-zero.
Part 1: the lower-bound certificate (exact integers).  Part 2: the constant kappa and the
identities behind the upper bound.  Part 3: sanity tests of the finite-b formulas.
"""
import sys, random
from fractions import Fraction as F
from mpmath import mp, mpf, iv, quad, sin, cos, sqrt, pi, inf

def require(ok, msg):
    if not ok:
        print("FAILED:", msg); sys.exit(1)

# breakpoints x_i, parameters a_k and steps gamma_{k,i} in units of 1/1000; integer weights nu_k
X = [202, 232, 267, 306, 352, 405, 465, 535, 614, 706, 812, 933, 1072, 1232, 1416, 1627, 1870, 2149, 2470, 2839, 3263, 3750, 4310, 4953]
A = [407, 549, 741, 1000, 1350, 1822, 2460, 3320]
NU = [189, 2917, 2491, 2109, 1389, 877, 28, 1]
G = [ [1380, 1380, 1380, 1377, 1372, 1366, 1354, 1281, 1010, 773, 522, 253, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
      [1383, 1383, 1383, 1383, 1381, 1378, 1373, 1362, 1218, 974, 714, 435, 152, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
      [1414, 1414, 1414, 1414, 1414, 1414, 1414, 1414, 1414, 1246, 972, 680, 379, 130, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
      [1505, 1505, 1505, 1505, 1505, 1505, 1505, 1505, 1505, 1505, 1321, 1011, 686, 381, 127, 0, 0, 0, 0, 0, 0, 0, 0, 0],
      [1676, 1676, 1676, 1676, 1676, 1676, 1676, 1676, 1676, 1676, 1676, 1458, 1099, 720, 400, 141, 0, 0, 0, 0, 0, 0, 0, 0],
      [1954, 1954, 1954, 1954, 1954, 1954, 1954, 1954, 1954, 1954, 1954, 1954, 1657, 1178, 767, 425, 158, 16, 5, 2, 0, 0, 0, 0],
      [2374, 2374, 2374, 2374, 2374, 2374, 2374, 2374, 2374, 2374, 2374, 2374, 2374, 1795, 1263, 809, 466, 109, 22, 10, 4, 0, 0, 0],
      [2993, 2993, 2993, 2993, 2993, 2993, 2993, 2993, 2993, 2993, 2993, 2993, 2993, 2629, 1933, 1326, 882, 235, 45, 20, 10, 5, 0, 0] ]

def certificate(X, A, NU, G):
    """V/W as in Proposition 3"""
    X = [F(x, 1000) for x in X]; A = [F(a, 1000) for a in A]; G = [[F(g, 1000) for g in r] for r in G]
    require(all(x > 0 for x in A + X[:1]) and all(p < q for p, q in zip(X, X[1:])) and min(NU) > 0, "ranges")
    require(all(len(r) == len(X) and r[-1] >= 0 and all(p >= q for p, q in zip(r, r[1:])) for r in G), "monotone steps")
    V = F(0)
    for i, x in enumerate(X):
        d = [r[i] - (r[i + 1] if i + 1 < len(X) else 0) for r in G]
        V += min(sum(n * e for n, e in zip(NU, d)) * x, sum(n * e * a for n, e, a in zip(NU, d, A)))
    W = F(0)
    for n, a, r in zip(NU, A, G):
        W += n * (1 + a * a + sum(g * g * (x - y) for g, x, y in zip(r, X, [F(0)] + X[:-1])))
    return V / W

def part1():
    require(len(A) == len(NU) == len(G), "shape")
    v = certificate(X, A, NU, G)
    print("Part 1: V/W = %.8f" % float(v)); require(v > F(3629, 10000), "lower bound 0.3629")
    # negative control: no certificate may beat the proved upper bound
    require(v < F(36454, 100000), "consistency with the upper bound")
    one = certificate([1000], [1000], [1], [[1000]])
    require(one == F(1, 3), "control on a hand-computed case")

def part2():
    mp.dps = 30; iv.dps = 30
    g = lambda p: iv.cos(p) * p - (1 - p * p) * iv.sin(p)       # zero of 1 - psi cot psi = psi^2
    lo, hi = mpf("2.74370726"), mpf("2.74370730")
    require(g(iv.mpf(lo)).b < 0 < g(iv.mpf(hi)).a or g(iv.mpf(hi)).b < 0 < g(iv.mpf(lo)).a, "bracket for psi")
    P = iv.mpf([lo, hi]); kap = (iv.sin(P) / P - iv.cos(P)) / 2; R = iv.sqrt(kap) / 2
    require(mpf("0.36453800") < mpf(R.a) and mpf(R.b) < mpf("0.36453802"), "enclosure of the upper constant")
    print("Part 2: sqrt(kappa)/2 in", R)
    psi = mp.findroot(lambda p: cos(p) * p - (1 - p * p) * sin(p), mpf("2.7437")); kap = (sin(psi) / psi - cos(psi)) / 2
    c = -cos(psi); k = sin(psi) / psi
    m = lambda x: k / (x * x - 2 * c * x + 1)
    # tail of m in closed form
    M = lambda x: (mp.pi / 2 - mp.atan((x - c) / sin(psi))) / psi
    pts = [0, .5, 1, 2, 5, 50, inf]
    require(abs(quad(m, pts) - 1) < 1e-15 and abs(quad(m, [2, 5, 50, inf]) - M(2)) < 1e-15, "density")
    for tau in (0, mpf("0.3"), 1, mpf("2.5"), 7):
        q = quad(lambda x: (M(x) + (tau - x) * m(x)) ** 2, pts)
        require(abs(q - kap * (1 + tau * tau)) < 1e-12, "norm identity at tau=%s" % tau)
    print("Part 2 passed")

def part3():
    # finite b: cost formula for a threshold rule and formula for OPT, exact
    rng = random.Random(4)
    for _ in range(300):
        n = rng.randint(1, 5); b = rng.randint(5, 60)
        v = sorted(rng.sample(range(1, b + 1), n)); p = [rng.randint(1, 9) for _ in v]; t = sum(p); p = [F(q, t) for q in p]
        E = sum(q * x for q, x in zip(p, v)); surv = lambda y: sum(q for q, x in zip(p, v) if x > y)
        opt = sum(q * r * min(x, y) for q, x in zip(p, v) for r, y in zip(p, v))
        require(opt == 1 + sum(surv(y) ** 2 for y in range(1, b)), "OPT")
        th = rng.randint(1, b); alg = sum(q * (x if x <= th else E) for q, x in zip(p, v))
        I = sum(surv(y) for y in range(1, th))
        require(alg == 1 + I + surv(th) * (E - th), "ALG")
    # Theorem 1 at finite b in floating point: density rule against random step distributions
    import math
    psi = 2.7437072800794; c = -math.cos(psi); s = math.sin(psi); kap = (s / psi + c) / 2
    M = lambda x: (math.pi / 2 - math.atan((x - c) / s)) / psi
    worst = 0
    for _ in range(4000):
        B = 10 ** rng.uniform(2.5, 40); h = math.sqrt(B); n = rng.randint(1, 6)
        cut = sorted(min(B, h * math.exp(rng.gauss(0, 1.5))) for _ in range(n)) + [B]
        g = sorted((min(1, math.exp(rng.gauss(0, 1)) * B ** -.25) for _ in range(n)), reverse=True) + [min(1, math.exp(rng.gauss(0, 1)) / h)]
        g = sorted(g, reverse=True); w = [q - p for p, q in zip([0] + cut, cut)]
        T = sum(x * y for x, y in zip(g, w)); opt = 1 + sum(x * x * y for x, y in zip(g, w)); alg = 1; lo = 0
        # integral of M_B + (T-v) m_B over [u,v]: antiderivative v M_B(v) + ... = E min(y,.) form
        for x, u in zip(g, cut):
            # int_lo^u (M_B - v m_B) dv = u M_B(u) - lo M_B(lo);  int m_B = M_B(lo)-M_B(u)
            alg += x * (u * M(u / h) - lo * M(lo / h) + T * (M(lo / h) - M(u / h))); lo = u
        bound = .5 * math.sqrt(kap) * B ** .25 + 2 * B ** .125 + 3
        require(alg / opt <= bound, "Theorem 1 bound"); worst = max(worst, alg / opt / (.5 * math.sqrt(kap) * B ** .25)) if B > 1e30 else worst
    print("Part 3 passed; largest ratio/(R b^(1/4)) for b>1e30: %.4f" % worst)

if __name__ == "__main__":
    part1(); part2(); part3(); print("ALL CHECKS PASSED: lower constant > 0.3629, upper constant < 0.36454")
