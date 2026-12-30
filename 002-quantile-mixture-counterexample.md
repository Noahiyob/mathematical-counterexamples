# Research Note 002 — A counterexample to the decreasing-density quantile-mixture conjecture

**PEAK Conjecture Lab | Noah Iyob (project owner)**

First documented privately: 2026-12-27. Public version and priority recheck: 2026-12-28. This is an independently checkable, unrefereed research note, not a claim of established worldwide priority.

## Problem and result

Yuyu Chen, Peng Liu, Yang Liu and Ruodu Wang, "Ordering and Inequalities for Mixtures on Risk Aggregation", *Mathematical Finance* 32(1), 421–451 (2022), [DOI 10.1111/mafi.12323](https://doi.org/10.1111/mafi.12323), [arXiv:2007.12338](https://arxiv.org/abs/2007.12338), [author manuscript](https://sas.uwaterloo.ca/~wang/papers/2021Chen-Liu-Liu-Wang-MF.pdf), Conjecture 9.1 (Section 9).

For distributions F1,...,Fn, let D_n(F1,...,Fn) be the set of laws of sums of random variables with these marginals and arbitrary dependence. Let F^a denote the law of aX for X~F and a>0. The conjecture asserts that for marginals with decreasing densities, applying a doubly stochastic matrix to the vector of their quantile functions enlarges the aggregation set. It also proposes three weaker versions: majorization of scales, equalization by the mean quantile function, and equalization of scaled copies with scale sum n.

**Proposition.** Even for n=2 and absolutely continuous, compactly supported distributions with nonincreasing densities on their positive support, this inclusion fails. The same example disproves all three weaker versions.

## Exact construction and proof

Let F have density f(x)=1/2 for 0<=x<1, f(x)=1/4 for 1<=x<=3, and zero otherwise. The density integrates to 1 and is nonincreasing on [0,3]. Take initial marginals F and F^2, which also has a decreasing density on its support. Their quantile functions are Q and 2Q. The all-1/2 two-by-two doubly stochastic matrix makes both quantile functions (3/2)Q, so both new marginals are G=F^(3/2).

Let U be uniform on [0,1] and independent of a branch variable. Define (X,Y) as:

| Probability | X | Y |
|---:|---|---|
| 1/8 | U | 3-U |
| 1/2 | 1+2U | 2-2U |
| 3/8 | U | 3+3U |

The first and third branches make X uniform on [0,1] with combined weight 1/2; the second makes it uniform on [1,3] with weight 1/2. Thus X~F. For Y, the second branch gives density 1/4 on [0,2]; the first and third branches give density 1/8 on [2,3] and [3,6] respectively. Thus Y~F^2. Endpoints of the intervals are immaterial.

The first two branches have X+Y=3 identically. The third has sum 3+4U, which has no atom at 3. Therefore

    P(X+Y=3) = 1/8 + 1/2 = 5/8.

For any coupling (A,B) with A~G and B~G, both are nonnegative. On {A+B=3}, at least one lies in [3/2,3]. The density of G on [3/2,9/2] is 1/6. Hence by the union bound,

    P(A+B=3) <= P(3/2<=A<=3) + P(3/2<=B<=3)
              = 2 * (3/2)*(1/6) = 1/2.

The law of X+Y therefore cannot belong to D_2(G,G). The exact separation in atom masses is at least 1/8. This proves

    D_2(F,F^2) is not a subset of D_2(F^(3/2), F^(3/2)).

For the scale-majorization version (i), (3/2,3/2) is majorized by (1,2). For (ii), G is exactly the mean-quantile marginal of F and F^2. For (iii), take the base law H=F^(3/2), weights (1/3,2/3), and n=2. Then H^(2/3)=F and H^(4/3)=F^2. This verifies all hypotheses and refutes the main inclusion and (i)–(iii).

The argument addresses inclusion of aggregation sets, not the paper's separate results or conjectures about worst-case VaR.

## Reproduction (Python 3, standard library only)

Save the following as verify.py and run python verify.py. The independent recheck on 2026-12-28 passed using exact fractions, not numerical simulation.

```python
from fractions import Fraction as Q
# Each branch: (weight, x0, x1, y0, y1), affine in uniform U.
branches = [
    (Q(1,8), Q(0), Q(1), Q(3), Q(2)),
    (Q(1,2), Q(1), Q(3), Q(2), Q(0)),
    (Q(3,8), Q(0), Q(1), Q(3), Q(6)),
]
assert sum(b[0] for b in branches) == 1

def density(parts, x):
    return sum(w / abs(a-b) for w,a,b in parts
               if min(a,b) < x < max(a,b))

def check_density(parts, expected):
    endpoints = sorted({t for _,a,b in parts+expected for t in (a,b)})
    for a,b in zip(endpoints, endpoints[1:]):
        x = (a+b)/2
        assert density(parts,x) == density(expected,x), (x, parts)

F = [(Q(1,2),Q(0),Q(1)), (Q(1,2),Q(1),Q(3))]
F2 = [(w,2*a,2*b) for w,a,b in F]
check_density([(w,x0,x1) for w,x0,x1,_,_ in branches], F)
check_density([(w,y0,y1) for w,_,_,y0,y1 in branches], F2)
mass = sum(w for w,x0,x1,y0,y1 in branches if x0+y0 == x1+y1 == 3)
G = [(w,Q(3,2)*a,Q(3,2)*b) for w,a,b in F]

def interval_probability(parts, a, b):
    return sum(w*max(Q(0),min(b,max(l,r))-max(a,min(l,r)))/abs(r-l)
               for w,l,r in parts)

bound = 2*interval_probability(G,Q(3,2),Q(3))
assert mass == Q(5,8) and bound == Q(1,2) and mass-bound == Q(1,8)
print("Exact check passed:", mass, ">", bound, "; gap =", mass-bound)
```

## Priority check (2026-12-28)

The original source and the versions of the conjecture were checked against the author manuscript and arXiv record. Searches for the paper title, DOI/arXiv identifier, "Conjecture 9.1", "decreasing-density conjecture", "quantile mixtures", and counterexample/disproof, including searches restricted to public research repositories and problem registries (GitHub, Zenodo, Left to Solve, AI Proof Watch, Palomar), did not locate an earlier public counterexample. The [MathDB entry](https://mathdb.com/p/347334/decreasing-density-conjecture-for-quantile-mixtures) also recorded no posted solution at the time checked. Search indexing and source coverage are incomplete; this is provisional evidence, not proof of first discovery. Independent human peer review and a comprehensive priority check remain outstanding. If earlier work is identified, this note will be corrected and credited.
