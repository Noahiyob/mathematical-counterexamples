# Independent verification of a counterexample to Conjecture 5 of Aldous, Cruz and Feng (2024)

**PEAK Conjecture Lab — Noah Iyob (project owner)**  
Research checkpoint: 28 December 2026. Not peer-reviewed. This is a rediscovery of an earlier counterexample, not a first solution.

## Claim
The source [arXiv:2403.18153v1, §5.1, Conjecture 5](https://arxiv.org/html/2403.18153v1) predicts that on finite metric spaces with distinct distances, for almost every initial probability law, iteration of the stationary-distribution mapping converges to a point mass or uniform two-point law. We disprove this for the farthest-of-two map: an open set of initial laws converges to fully supported four-point laws.

## Proof
Take S = {0,1,2,3} with distance matrix

```
D = ( 0 11 13 15
     11  0 16 14
     13 16  0 12
     15 14 12  0 ) / 10.
```

All six unordered nonzero distances are distinct. The triangle inequality holds because the largest is less than twice the smallest. For each state i, the increasing distance order is i XOR r, r=0,1,2,3. Given a strictly positive probability column p, draw two independent samples from p and move from i to the more distant one. The kernel K has positive entries, hence a unique stationary probability q = π(p). If c_ir is the total probability strictly nearer than i XOR r, then K[i,i XOR r]=(c_ir+p[i XOR r])²-c_ir².

Write u=(1,1,1,1)/4, v₁=(1,-1,1,-1), v₂=(1,1,-1,-1), v₃=(1,-1,-1,1). Express p=u+xv₁+yv₂+zv₃ and q=u+Xv₁+Yv₂+Zv₃. Expanding Kᵀq=q in these coordinates gives exactly:

```
(5/4 - 4x² + 4y² - 4z²) X = x + (8xy - 2z) Y
(3/2 - 8y²) Y = y
Z - z = (8xz - 2y) X + (8yz - 2x) Y
```

The identities are checked by explicit pair enumeration in the verifier below. In particular x=y=0 and |z|<1/4 yield X=Y=0 and Z=z, a line of fully supported fixed laws.

Set r=max(|x|,|y|). In the tube r≤1/100, |z|≤1/20, p is strictly positive. The second identity gives |Y|≤(7/10)r; the first gives

|X| ≤ r [1+(7/10)(8/10000+2/20)] / [5/4-4/10000-4/400] < (9/10)r.

Consequently r'≤(9/10)r, and the third identity gives |Z-z|≤(8/20+2)(|X|+|Y|)r≤5r².

Start with |x₀|,|y₀|,|z₀|<1/100. By induction the iterates remain in the tube: the total longitudinal drift is at most 5(1/100)² Σ_{n≥0}(9/10)^{2n}=1/380, so |z_n|≤1/100+1/380<1/20. The transverse coordinates converge to zero; absolute summability of the longitudinal increments gives z_n→z∞. The limit (1/4+z∞,1/4-z∞,1/4-z∞,1/4+z∞) has all four masses greater than 1/5.

The initial open cube has positive three-dimensional simplex measure. This contradicts the almost-everywhere conclusion of Conjecture 5. ∎

## Reproducible exact verification
Run with Python 3 and SymPy. All identities and bounds use exact arithmetic.

```python
"""Independent exact certificate: enumerate the two independent draws explicitly.
Requires SymPy. All polynomial identities and numerical bounds are rational."""
import itertools
from fractions import Fraction as Q
import sympy as s
D=[[0,11,13,15],[11,0,16,14],[13,16,0,12],[15,14,12,0]]
assert len(set(D[i][j] for i in range(4) for j in range(i)))==6
for i,j,k in itertools.product(range(4),repeat=3):
    assert D[i][j]<=D[i][k]+D[k][j]
    assert D[i][j]==D[j][i] and (D[i][j]==0)==(i==j)
x,y,z,X,Y,Z=s.symbols('x y z X Y Z')
u=s.ones(4,1)/4
V=s.Matrix([[1,1,1],[-1,1,-1],[1,-1,-1],[-1,-1,1]])
p=u+V*s.Matrix([x,y,z])
q=u+V*s.Matrix([X,Y,Z])
K=s.zeros(4)
for i,a,b in itertools.product(range(4),repeat=3):
    winner=max((a,b),key=lambda j:D[i][j])
    K[i,winner]+=p[a]*p[b]
F=(V.T*(K.T*q-q)/4).applyfunc(s.expand)
expected=s.Matrix([
    x+(4*x*x-4*y*y+4*z*z-s.Rational(5,4))*X+(8*x*y-2*z)*Y,
    y+(8*y*y-s.Rational(3,2))*Y,
    z-Z+(8*x*z-2*y)*X+(8*y*z-2*x)*Y
])
assert (F-expected).applyfunc(s.expand)==s.zeros(3,1)
assert (s.ones(1,4)*V)==s.zeros(1,3)
assert V.T*V==4*s.eye(3)
assert (K.T*p-p).subs({x:0,y:0}).applyfunc(s.expand)==s.zeros(4,1)
r=Q(1,100); zmax=Q(1,20); c=Q(9,10)
assert 1/(Q(3,2)-8*r*r)<=c
# Slightly stronger bound Y <= 7r/10.
assert 1/(Q(3,2)-8*r*r)<=Q(7,10)
assert (1+Q(7,10)*(8*r*r+2*zmax))/(Q(5,4)-4*r*r-4*zmax*zmax)<=c
assert 2*c*(8*zmax+2)<=5
assert r+5*r*r/(1-c*c)<zmax
assert Q(1,4)-2*r-zmax>0
print("PASS: metric axioms, six distinct distances, exact pair-enumeration stationary equations, fixed line, rational contraction and invariant tube bounds.")
print("Stationarity residual:", F)
print("Maximum longitudinal drift:",5*r*r/(1-c*c))
```

## Source and priority
- D. J. Aldous, M. Cruz, S. Feng, *Markov chains and mappings of distributions on compact spaces II: Numerics and Conjectures*, arXiv:2403.18153v1 (2024), Conjecture 5. The source is a public preprint, not claimed to be a refereed article.
- D. J. Aldous, S. Feng, companion paper, ALEA 21 (2024), 1407–1416, [DOI](https://doi.org/10.30757/alea.v21-53).

Priority correction, 30 December 2026: [DannyExperiments, four-point-markov-counterexample](https://github.com/DannyExperiments/four-point-markov-counterexample/commit/7f9b0b07c7b8f20536637d6340ddc3cf8d907d41), dated 29 November 2026, DOI [10.5281/zenodo.24639738](https://doi.org/10.5281/zenodo.24639738), already gives the same XOR rank-based stationary-law map, fixed line and open basin. The numerical distances differ but the rank matrices and map are identical. An even earlier counterexample is *An open basin of four-point limits for a Markov distribution mapping*, Principia Math in Progress, [dated 12 September 2026](https://github.com/PrincipiaMathOrg/math-solutions/blob/47371706c400c79d06e3fb62190fcf6f7a725c85/site-backup/mathdb-362490/mathdb-362490-solution.tex). It uses the same metric as this note up to relabelling the points, and essentially the same proof. The explicit contraction bounds above are provided for reproducibility. The principal counterexample is not novel to PEAK.

