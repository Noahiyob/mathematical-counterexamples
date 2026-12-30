"""Certificate for C_3 = sup per(A)/F(A) over row-stochastic 3x3 matrices (see the note).

Part 1  enclosure of x*, C_3                       (mpmath interval arithmetic)
Part 2  local concavity near A*                    (exact rational intervals)
Part 3  branch and bound away from A*              (numpy, bounds rounded outward)
Part 4  self-tests, including a deliberately false threshold that must not be certified
Part 5  lower bound for odd n                      (exact permanents, interval arithmetic)
"""
import sys, itertools
from fractions import Fraction as Q
import numpy as np
from mpmath import iv, mp
iv.dps = 40; mp.dps = 40

def check(ok, msg):
    if not ok: print("FAIL:", msg); sys.exit(1)
    print("ok  ", msg)

THR = 0.991684597179562              # threshold of the branch and bound
RW = Q(1, 100000)                     # radius of the neighbourhood W of the first two rows
RHO = Q(1, 4000)                      # radius of the neighbourhood U of all three rows
XL, XH = Q(6699983088, 10**10), Q(6699983089, 10**10)

# ---------------------------------------------------------------- Part 1
def I(q): return iv.mpf(q.numerator)/q.denominator if isinstance(q, Q) else iv.mpf(q)
def per_x(x): y = (1-x)/2; return x**3+2*y**3+3*x*y**2
def f(x): y = (1-x)/2; return iv.log(per_x(x))-3*(1-x)*iv.log(1-x)-6*(1-y)*iv.log(1-y)
def df(x):
    y = (1-x)/2
    return 3*((x*x-x*y)/per_x(x)+iv.log(1-x)-iv.log(1-y))
check(df(I(XL)).a > 0 and df(I(XH)).b < 0, "f' changes sign between %.10f and %.10f" % (XL, XH))
check(f(I(XL)).a > iv.mpf(THR).b, "f(x) > threshold at the left end")
hull = iv.mpf([I(XL).a, I(XH).b])
mid = f(I(XL)); slope = df(hull)
Lup = mid + slope*iv.mpf([0, (I(XH)-I(XL)).b])
C = iv.exp(iv.mpf([f(I(XL)).a, Lup.b]))
print("     C_3 in", C); check(C.a > 2.695771 and C.b < 2.695773, "2.695771 < C_3 < 2.695773")

# ---------------------------------------------------------------- Part 2: rational intervals
class R:
    def __init__(s, a, b=None): s.a = Q(a); s.b = Q(a if b is None else b)
    def __add__(s, o): o = o if isinstance(o, R) else R(o); return R(s.a+o.a, s.b+o.b)
    __radd__ = __add__
    def __neg__(s): return R(-s.b, -s.a)
    def __sub__(s, o): return s+(-(o if isinstance(o, R) else R(o)))
    def __mul__(s, o):
        o = o if isinstance(o, R) else R(o)
        p = [s.a*o.a, s.a*o.b, s.b*o.a, s.b*o.b]; return R(min(p), max(p))
    __rmul__ = __mul__
    def inv(s): assert s.a > 0; return R(1/s.b, 1/s.a)
    def mag(s): return max(abs(s.a), abs(s.b))
X = R(XL, XH); Y = R((1-XH)/2, (1-XL)/2)
def star(i, j): return X if i == j else Y
def ball(v, r): return R(v.a-r, v.b+r)
def cof(a, b): return [a[1]*b[2]+a[2]*b[1], a[0]*b[2]+a[2]*b[0], a[0]*b[1]+a[1]*b[0]]
def dot(k, c): return k[0]*c[0]+k[1]*c[1]+k[2]*c[2]

rows = [[star(i, j) for j in range(3)] for i in range(3)]
W = [[ball(v, RW) for v in r] for r in rows[:2]]
k, k0 = cof(*W), cof(*rows[:2]); p, p0 = dot(k, rows[2]).inv(), dot(k0, rows[2]).inv()
h2 = sum((k[j]*p-k0[j]*p0).mag()**2 for j in range(3))
check(4*h2 < RHO**2 and RW <= RHO, "optimal third row stays in U (2|h-h*| = %.4f)" % (2*float(h2)**.5))

U = [[ball(v, RHO) for v in r] for r in rows]
perms = list(itertools.permutations(range(3)))
def prod(l):
    r = R(1)
    for v in l: r = r*v
    return r
P = sum((prod(U[i][s[i]] for i in range(3)) for s in perms), R(0)); Pi = P.inv()
G = [[sum((prod(U[a][s[a]] for a in range(3) if a != i) for s in perms if s[i] == j), R(0))*Pi for j in range(3)] for i in range(3)]
def H9(i, j, a, b):               # second derivative of L
    v = -(G[i][j]*G[a][b])
    if i != a and j != b: v = v+U[3-i-a][3-j-b]*Pi
    if (i, j) == (a, b): v = v-(R(1)-U[i][j]).inv()
    return v
B = [(i, w) for i in range(3) for w in ((1, -1, 0), (1, 1, -2))]     # basis of the row-sum-zero matrices
H = [[sum((H9(i, j, a, b)*(v[j]*w[b]) for j in range(3) for b in range(3) if v[j]*w[b]), R(0)) for a, w in B] for i, v in B]
M = [[-(H[i][j].a+H[i][j].b)/2 for j in range(6)] for i in range(6)]
M = [[(M[i][j]+M[j][i])/2 for j in range(6)] for i in range(6)]
err = max(sum(max(H[i][j].b+M[i][j], -M[i][j]-H[i][j].a) for j in range(6)) for i in range(6))
err = max(err, max(sum(max(H[i][j].b+M[i][j], -M[i][j]-H[i][j].a) for i in range(6)) for j in range(6)))
def posdef(M):
    M = [r[:] for r in M]
    for i in range(6):
        if M[i][i] <= 0: return False
        for j in range(i+1, 6):
            t = M[j][i]/M[i][i]
            for l in range(6): M[j][l] -= t*M[i][l]
    return True
check(posdef([[M[i][j]-(err if i == j else 0) for j in range(6)] for i in range(6)]), "Hessian of L negative definite on U (radius norm %.4f)" % float(err))

# ---------------------------------------------------------------- Part 3
up = lambda v: np.nextafter(v, np.inf)
wide = lambda v: v+np.abs(v)*1e-14+1e-300        # numpy log/exp are accurate to a few ulp
def cof_np(a, b, r=lambda v: v):
    g = lambda i, j: r(r(a[..., i]*b[..., j])+r(a[..., j]*b[..., i]))
    return np.stack([g(1, 2), g(0, 2), g(0, 1)], -1)
def newton(c, tau, lam, it):                      # heuristic, any tau > 0 and lam give a valid bound
    for _ in range(it):
        s = c*tau[:, None]-lam[:, None]; e = np.exp(-1-np.maximum(s, -1)); on = s > -1
        u = np.where(on, 1-e, 0); w = np.where(on, e, 0)
        g1 = -1/tau+(u*c).sum(1); g2 = 1-u.sum(1)
        h11 = 1/tau**2+(w*c*c).sum(1); h12 = -(w*c).sum(1); h22 = w.sum(1)+1e-9
        d = h11*h22-h12*h12; d1 = -(h22*g1-h12*g2)/d; d2 = -(h11*g2-h12*g1)/d
        q = np.minimum(1, np.minimum(.5*tau/np.maximum(np.abs(d1), 1e-300), 1/np.maximum(np.abs(d2), 1e-300)))
        tau = tau+q*d1; lam = lam+q*d2
    return tau, lam
def tangents(V):                                  # upper bound of sum phi at the vertices (tangent at the centre)
    w0 = (1-V).mean(1)[:, None]; z = 1-V          # z is exact (dyadic)
    lo = np.nextafter(1+(np.log(w0)-np.abs(np.log(w0))*1e-14), -np.inf)
    t = up(w0+up(-z*lo)); return up(up(t[..., 0]+t[..., 1])+t[..., 2])
def bound(a, b, tau, lam):                        # rounded-up bound at the 9 vertex pairs
    c = cof_np(a[:, :, None], b[:, None, :], up)
    s = up(up(c*tau[:, None, None, None])-lam[:, None, None, None])
    ps = np.where(s > -1, up(s+wide(np.exp(up(-1-np.maximum(s, -1))))), 0.)
    ps = up(up(ps[..., 0]+ps[..., 1])+ps[..., 2])
    c0 = up(up(wide(-np.log(tau))-1)+lam)
    return up(up(up(tangents(a)[:, :, None]+tangents(b)[:, None, :])+c0[:, None, None])+ps)
def split(V):
    p, q, r = V[:, 0], V[:, 1], V[:, 2]; pq, pr, qr = (p+q)/2, (p+r)/2, (q+r)/2
    return np.stack([np.stack(t, 1) for t in ((p, pq, pr), (pq, q, qr), (pr, qr, r), (pq, qr, pr))], 1).reshape(-1, 3, 3)
rw = float(RW)-2e-10                              # x* and y* are known up to 1e-10
xs = float(XL); ys = (1-xs)/2
A0 = np.array([xs, ys, ys]); B0 = np.array([ys, xs, ys]); B1 = B0[[0, 2, 1]]

def branch(thr, local=True, maxcells=3*10**6):
    a = np.eye(3)[None]; b = a.copy(); tau = np.array([3.]); lam = np.array([0.]); n = 0; nl = 0; depth = 0
    while len(a):
        keep = ((a[:, :, 0]-a[:, :, 1]).max(1) >= 0) & ((a[:, :, 1]-a[:, :, 2]).max(1) >= 0)
        keep &= (a[:, :, 0].max(1)[:, None] >= b.min(1)).all(1)
        if local:
            l = (np.abs(a-A0) <= rw).all((1, 2)) & ((np.abs(b-B0) <= rw).all((1, 2)) | (np.abs(b-B1) <= rw).all((1, 2)))
            nl += int((l & keep).sum()); keep &= ~l
        a, b, tau, lam = a[keep], b[keep], tau[keep], lam[keep]; n += len(a)
        if n > maxcells: return False, n, nl
        if not len(a): break
        tau, lam = newton(cof_np(a.mean(1), b.mean(1)), tau, lam, 40 if depth < 4 else 5)
        ub = bound(a, b, tau, lam).max((1, 2)); live = ~((ub < thr) & (tau > 0))      # NaN stays alive
        a, b, tau, lam = a[live], b[live], tau[live], lam[live]
        if not len(a): break
        first = np.ptp(a, 1).max(1) >= np.ptp(b, 1).max(1)
        a, b = (np.concatenate([split(a[first]), np.repeat(a[~first], 4, 0)]), np.concatenate([np.repeat(b[first], 4, 0), split(b[~first])]))
        tau, lam = (np.concatenate([np.repeat(v[first], 4), np.repeat(v[~first], 4)]) for v in (tau, lam))
        depth += 1
        if depth > 80: return False, n, nl
    return True, n, nl
done, n, nl = branch(THR)
check(done, f"L < {THR} outside W ({n} cells, {nl} cells inside W)")

# ---------------------------------------------------------------- Part 4
check(not branch(THR, local=False, maxcells=2*10**5)[0], "self-test: without W the search does not finish")
check(not branch(0.98, maxcells=2*10**5)[0], "self-test: the false claim L < 0.98 outside W is not certified")
rng = np.random.default_rng(1)
def Lnp(A):
    p = sum(A[:, 0, s[0]]*A[:, 1, s[1]]*A[:, 2, s[2]] for s in perms)
    return np.log(p)-(np.where(A < 1, (1-A)*np.log(np.maximum(1-A, 1e-300)), 0)).sum((1, 2))
check(Lnp(rng.dirichlet([.7]*3, (400000, 3))).max() < float(Lup.b), "self-test: 400000 random matrices stay below log C_3")
m = 20000; Ta = rng.dirichlet([1]*3, (m, 3)); Tb = rng.dirichlet([1]*3, (m, 3))
Ta = np.round(Ta*1024)/1024; Tb = np.round(Tb*1024)/1024
Ta[..., 2] = 1-Ta[..., 0]-Ta[..., 1]; Tb[..., 2] = 1-Tb[..., 0]-Tb[..., 1]
ok = (Ta.min((1, 2)) >= 0) & (Tb.min((1, 2)) >= 0); Ta, Tb = Ta[ok], Tb[ok]; m = len(Ta)
t, l = newton(cof_np(Ta.mean(1), Tb.mean(1)), np.full(m, 3.), np.zeros(m), 40)
ub = bound(Ta, Tb, t, l).max((1, 2)); wa, wb = rng.dirichlet([1]*3, (2, m))
A = np.stack([(wa[..., None]*Ta).sum(1), (wb[..., None]*Tb).sum(1), rng.dirichlet([1]*3, m)], 1)
check((Lnp(A) <= ub+1e-12).all(), "self-test: bound holds at random points of random cells")

# ---------------------------------------------------------------- Part 5
def kap(n, u): return (1-u)*iv.exp(-u*iv.log(u)-(n-1-u)*iv.log(1-u/(n-1)))
def permanent(A):
    n = len(A); t = {0: Q(1)}
    for r in A:
        s = {}
        for m_, v in t.items():
            for j in range(n):
                if r[j] and not m_ >> j & 1: s[m_ | 1 << j] = s.get(m_ | 1 << j, 0)+v*r[j]
        t = s
    return t.get((1 << n)-1, Q(0))
for n in (3, 5, 7, 9):
    u = Q(1, 4)
    A = [[Q(1, 2) if j//2 == i//2 and j < n-1 else Q(0) for j in range(n)] for i in range(n-1)]+[[u/(n-1)]*(n-1)+[1-u]]
    lf = sum((-(1-I(v))*iv.log(1-I(v)) for r in A for v in r), iv.mpf(0))
    r = I(permanent(A))*iv.exp(lf); q = iv.mpf(2)**((n-1)//2)*kap(n, I(u))
    check(abs(r-q).b < 1e-30, f"block construction n={n}, u=1/4: ratio {float(q.mid):.5f}")
u5 = I(Q(2481, 10000))
check((4*kap(5, u5)).a > 5.404416 and (2*C).b < 5.391544, "C_5 > 5.404416 > 5.391544 > 2*C_3")
print("ALL CHECKS PASSED")
