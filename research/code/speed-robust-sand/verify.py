#!/usr/bin/env python3
"""Verification for the note on speed-robust scheduling of sand (total completion time, speeds 0/1).

1. lower bound 1.03425: exact rational check of the certificate with 80 bags
2. upper bound: enclosure in exact fractions of rho_bar = (int_0^1 min(y, y(a)))^(-2)
3. tests: brute force over all assignments for few bags, the bag volumes of Theorem 1
   for many M, and negative tests
Needs mpmath. Exits with an error if anything fails.
"""
import itertools, random, sys
from fractions import Fraction as Fr
from mpmath import mp, mpf

M0 = 80


def require(ok, msg):
    """like assert, but also active under python -O"""
    if not ok: sys.exit('FAIL  ' + msg)


C = [723651, 732929, 742509, 752405, 762636, 773217, 784167, 795507, 807258, 819443, 832087, 845217,
    858861, 873052, 887823, 903211, 919257, 936005, 953502, 971802, 990963, 1011049, 1032130,
    1054286, 1077604, 1102182, 1128129, 1155570, 1184647, 1215519, 1237338, 1237338, 1237338,
    1237338, 1237338, 1237338, 1237338, 1237338, 1237338, 1237338]   # c_(2i-1) = c_(2i) = C[i]/(80*10^6)
WEIGHTS = {50: 4659516, 51: 6134973, 52: 5313051, 53: 4636636, 54: 4074518, 55: 3602946, 56: 3203745, 57:
    2863347, 58: 2570994, 59: 2318527, 60: 2099007, 61: 1907188, 62: 1738743, 63: 1590261, 64:
    1458617, 65: 1341530, 66: 1237060, 67: 1143472, 68: 1059279, 69: 983498, 70: 914912, 71: 852746,
    72: 796252, 73: 744773, 74: 697732, 75: 654740, 76: 615332, 77: 578979, 78: 545661, 79: 514863,
    80: 39147102}   # probabilities, divided by 10^8


def coefficients(M, m, c):
    """a, const with  R(m) >= sum_j a_j b_j - const  for every assignment (Lemma 2), b increasing"""
    k = M - m
    l = sum(c[:2 * k]) / k if k else Fr(0)
    require(k == 0 or all(l >= x for x in c[2 * k:]), 'assumption of Lemma 2')
    return [m * 2 * l] * (2 * k) + [m * 2 * x for x in c[2 * k:]], m * (k * l * l + sum(x * x for x in c[2 * k:]))


def certificate(M, c, p):
    """lower bound for sum_m p_m R(m) over all bag volumes with sum 1 and all assignments"""
    require(sum(p.values()) == 1 and min(p.values()) >= 0 and all(M <= 2 * m <= 2 * M for m in p) and min(c) >= 0, 'weights')
    B = [Fr(0)] * M; const = Fr(0)
    for m, q in p.items():
        a, d = coefficients(M, m, c); const += q * d
        B = [x + q * y for x, y in zip(B, a)]
    return min(B) - const


def e_numbers(n):
    """(sum e_n z^n)^2 = sum (n+1)! z^n"""
    e, f = [Fr(1)], 1
    for i in range(1, n):
        f *= i + 1
        e.append((Fr(f) - sum(e[j] * e[i - j] for j in range(1, i))) / 2)
    return e


N = 80
E = e_numbers(N)
FACT = [1]
for _i in range(1, 2 * N + 5): FACT.append(FACT[-1] * _i)
Q = [E[i] / FACT[i] / 2 ** i for i in range(N)]                    # sqrt(2) y(t) = sum Q_n t^n
SQ = [sum(Q[i] * Q[n - i] for i in range(max(0, n - N + 1), min(n, N - 1) + 1)) for n in range(2 * N - 1)]


def enclose(a):
    """rational bounds for sqrt2*y(a), int_0^a 2 y^2, int_0^a sqrt2*y; tail sum_{n>=N}(n+1)(a/2)^n <= d"""
    x = a / 2; d = x ** N * (N + 1 + x) / (1 - x) ** 2
    v = sum(q * a ** n for n, q in enumerate(Q)); i1 = sum(q * a ** (n + 1) / (n + 1) for n, q in enumerate(Q))
    i2 = sum(q * a ** (n + 1) / (n + 1) for n, q in enumerate(SQ))
    return (v, v + d), (i2, i2 + a * (2 * v * d + d * d)), (i1, i1 + a * d)


def rho_bar():
    """a solves int_0^a 2y^2 + (1-a) 2y(a)^2 = 2; the left side increases with a"""
    f = lambda a: (lambda v, s, _: (s[0] + (1 - a) * v[0] ** 2 - 2, s[1] + (1 - a) * v[1] ** 2 - 2))(*enclose(a))
    lo, hi = Fr(1, 2), Fr(9, 10)
    require(f(lo)[1] < 0 < f(hi)[0], 'bracket for a')
    for _ in range(70):
        mid = Fr(int((lo + hi) / 2 * 2 ** 80), 2 ** 80); w = f(mid)
        if w[1] < 0: lo = mid
        elif w[0] > 0: hi = mid
        else: break
    (v0, _), _, (i0, _) = enclose(lo); (_, v1), _, (_, i1) = enclose(hi)
    # sqrt2*int_0^1 min(y, y(a)) lies between its values at lo and hi, rho_bar = 2/(...)^2
    return lo, hi, 2 / (i1 + (1 - hi) * v1) ** 2, 2 / (i0 + (1 - lo) * v0) ** 2


def best_ratio(b, m):
    """min over all assignments of m * sum of squared loads (exhaustive)"""
    best = None
    def rec(i, loads):
        nonlocal best
        if i == len(b):
            v = sum(x * x for x in loads); best = v if best is None or v < best else best; return
        seen = set()
        for j in range(m):
            if loads[j] in seen: continue
            seen.add(loads[j]); loads[j] += b[i]; rec(i + 1, loads); loads[j] -= b[i]
    rec(0, [Fr(0)] * m)
    return m * best


def bags(M, a, rho, y, Y):
    """b_i = integral over [(i-1)/M, i/M] of sqrt(rho) min(y, y(a)), floating point"""
    P = lambda t: Y(t) if t <= a else Y(a) + (t - a) * y(a)
    return [mp.sqrt(rho) * (P(mpf(i + 1) / M) - P(mpf(i) / M)) for i in range(M)]


def theorem1_ratio(b, m):
    M = len(b); h = 1
    while 2 * h * m <= M: h *= 2
    k = M - h * m; z = [b[i] + b[2 * k - 1 - i] for i in range(k)] + b[2 * k:]
    return m * sum(sum(z[h * i:h * i + h]) ** 2 for i in range(m))


def main():
    def need(ok, msg):
        print(('ok    ' if ok else 'FAIL  ') + msg)
        if not ok: sys.exit(1)
    c = [Fr(x, M0 * 10 ** 6) for x in C for _ in (0, 1)]; p = {m: Fr(w, 10 ** 8) for m, w in WEIGHTS.items()}
    need(len(c) == M0 and c == sorted(c), 'certificate has 80 increasing volumes')
    L = certificate(M0, c, p)
    need(L > Fr(103425, 100000), f'lower bound {float(L):.8f} > 1.03425')
    lo, hi, r0, r1 = rho_bar()
    print(f'      a in [{float(lo):.15f}, {float(hi):.15f}], rho_bar in [{float(r0):.15f}, {float(r1):.15f}]')
    need(Fr(10343650924, 10 ** 10) < r0 <= r1 < Fr(10343650925, 10 ** 10), 'rho_bar = 1.0343650924...')
    need(all(type(x) is Fr for x in E + Q + SQ + [L, lo, hi, r0, r1]), 'all quantities of parts 1 and 2 are exact fractions')
    need(all(x > 0 for x in E), f'e_0,...,e_{N-1} are positive')
    conv = [sum(E[i] * E[n - i] for i in range(n + 1)) for n in range(N)]
    need(conv == [FACT[n + 1] for n in range(N)], 'defining recursion of e_n')
    # tests
    rnd = random.Random(1)
    for M in (4, 5, 6, 7):
        for _ in range(12):
            x = sorted(Fr(rnd.randint(0, 40) ** rnd.choice((1, 2))) for _ in range(M)); s = sum(x) or 1
            b = [v / s for v in x]
            w = sorted(Fr(rnd.randint(70, 125)) for _ in range(M)); cc = [v / sum(w) for v in w]
            for m in range((M + 1) // 2, M + 1):
                a, d = coefficients(M, m, cc)
                if best_ratio(b, m) < sum(u * v for u, v in zip(a, b)) - d: need(False, f'Lemma 2 fails for {b}, m={m}')
    for M in range(2, 8):
        for m in range((M + 1) // 2, M + 1):
            for f in itertools.product(range(m), repeat=M):
                n = [f.count(i) for i in range(m)]
                if min(n) > 0 and n.count(1) < 2 * m - M: need(False, f'Lemma 1(b) fails for {n}')
    need(True, 'Lemma 1(b) holds for all assignments with 2 to 7 bags')
    need(True, 'Lemma 2 agrees with exhaustive search over assignments (4 to 7 bags)')
    mp.dps = 30; a, rho = mpf(lo.numerator) / lo.denominator, mpf(r1.numerator) / r1.denominator
    cf = [mpf(q.numerator) / q.denominator / mp.sqrt(2) for q in Q]
    y = lambda t: mp.polyval(cf[::-1], t); Y = lambda t: t * mp.polyval([v / (n + 1) for n, v in enumerate(cf)][::-1], t)
    worst = 0
    for M in list(range(1, 41)) + [100, 201]:
        b = bags(M, a, rho, y, Y)
        require(abs(sum(b) - 1) < mpf(10) ** -15, 'volumes sum to one')
        worst = max([worst] + [theorem1_ratio(b, m) for m in range(1, M + 1)])
    need(worst <= rho + mpf(10) ** -15, f'bags of Theorem 1 for M <= 40, 100, 201: largest ratio {mp.nstr(worst, 10)}')
    need(not L > Fr(10343, 10000), 'negative test: threshold 1.0343 is rejected')
    bad = dict(p); bad[80] -= Fr(1, 50); bad[60] += Fr(1, 50)
    need(certificate(M0, c, bad) < Fr(103425, 100000), 'negative test: changed weights are rejected')
    print('all checks passed')


if __name__ == '__main__':
    main()
