# Eventual counts of maximal connected zero forcing polynomials through fifteen leaves

**PEAK Conjecture Lab · Noah Iyob (project owner) · Research checkpoint: 29 December 2026**
Research note, posted 30 December 2026 after internal mathematical review. Not peer-reviewed; priority remains provisional.

## Statement

For trees of order $n$ and $p$ leaves let $M(n,p)$ count distinct coefficientwise maximal connected zero forcing polynomials. A connected zero forcing set starts connected and colors the whole tree by repeatedly allowing a colored vertex to color its sole uncolored neighbor. The polynomial counts these sets by size. Equal polynomials contribute only once. The result gives Conjecture 6.4 of Mukherjee and Ray [1] for a bounded range of leaf counts, with infinitely many orders in each class. He [2] gives an algorithm for individual orders using sparse numerators. Schubr [3] proves growth and reversals. These earlier conclusions are not novelty claims here.

**Theorem.** For $5\le p\le15$, $0\le v<p$ and every integer $q\ge3p+1$, the value $M(pq+v,p)$ is the entry at zero-based index $v$ in the following row. The five-leaf case was known [1].

| Leaves | Counts in order of residue |
|---|---|
| 5 | 3 2 2 2 2 |
| 6 | 3 3 2 2 2 3 |
| 7 | 4 3 2 2 2 3 4 |
| 8 | 6 6 3 3 3 4 4 6 |
| 9 | 7 7 4 3 3 4 5 7 9 |
| 10 | 9 8 4 3 3 4 5 8 8 11 |
| 11 | 14 12 6 4 4 5 7 8 12 13 14 |
| 12 | 14 15 8 5 4 5 5 9 10 14 18 19 |
| 13 | 21 15 8 5 4 5 7 10 15 17 21 22 24 |
| 14 | 28 23 10 7 5 6 7 10 12 20 21 29 29 28 |
| 15 | 29 28 14 8 6 6 7 10 15 16 24 29 35 37 33 |

## Reduction

The stem joining all branching vertices is forced by connectedness and the impossibility of forcing into two initially empty branches. Each attached path or leg contributes a colored prefix. At each stem vertex at most one prefix may be empty, and these conditions suffice by completing the nonempty legs first. For a group of lengths $a_i$, after extracting one power of $x$ per leaf, the group factor is
$$
x\prod_i[a_i]+\sum_i\prod_{j\ne i}[a_j],\qquad [a]=1+\cdots+x^{a-1}.
$$
A zero-leg vertex supplies $x$. Eliminate it by lengthening a leg in another group. Writing that group as $[a](xR+U)+R$, where $R$ is the product for the other legs and $U$ is the sum of their one-omission products, this gains $R+U$. A one-leg group supplies $[a+1]$ and can be absorbed as a leg of length $a+1$ into another group, gaining its positive product of represented-leg factors. Rebuild the stem as a path with the original endpoint groups at its ends. Consequently only groups with at least two legs are needed.

By [1, Theorem 5.7] it suffices to take leg lengths differing by at most one. For $k$ groups the short length is $L=\lfloor(n-k)/p\rfloor$. Each group is represented by $(r,t)$, its total and long leg counts. Enumerate unordered lists of $k$ pairs with $2\le r$, $0\le t\le r$, $\sum r=p$, $\sum t=n-k-pL$. Every list is realized on a path stem.

## Certifying comparisons for all orders

For each reduced polynomial $P=Z/x^p$, the terms in $(1-x)^pP$ have exponents $jq+b$, $0\le j\le p$. Indeed each length is $q$ or differs by one, and each group supplies at most one extra exponent from $x$ or $1-x$. Put $c=p$ for $v=0$ and $c=2p$ otherwise. Then $c-3p\le b<c$, since $k\le p/2$ and when $v=0$ the lengths are $q-1,q$. Thus at $q\ge Q=3p+1$ the strips of exponents for successive $j$ are disjoint.

Each numerator monomial with exponent $a$ contributes its scalar times $\binom{p-1+i-a}{p-1}$ at index $i\ge a$ and zero otherwise. At each fixed strip offset $i=jq+b$, the active monomials are independent of $q$, giving a polynomial of degree at most $p-1$ in $q-Q$. Between adjacent strips write
$$
q=Q+u+w,\qquad i=jq+c+u,\qquad u,w\ge0.
$$
This parametrizes every intervening position exactly once per gap and gives a polynomial of total degree at most $p-1$ in $u,w$. Outside the strips and gaps the reduced coefficients vanish.

Expand each such polynomial in the Newton basis $\binom{u}{a}\binom{w}{b}$, or the one-variable counterpart. Its coefficients are the corresponding forward differences at zero, obtainable exactly on the triangular grid $u+w\le p-1$. The basis is nonnegative on nonnegative integers. Hence componentwise domination of these entire lists suffices for polynomial domination at every $q\ge Q$. Distinct lists cannot yield identical polynomials even at a single such $q$, since the numerator exponents are in disjoint strips and their scalar coefficients independent of $q$.

The [enumerator](../code/mr64.cjs) keeps the maximal lists, discarding ties. To establish that the remaining profiles are genuinely incomparable, it looks for two strip lines or boundary lines of the gaps with opposite strict signs at $Q$, each having higher differences of the corresponding weak sign. This works for all but 44 comparisons, tested separately below. The field named `failures` records these second-stage inputs.

For each of those pairs the stem sizes agree. At index $j<3p$ of the reduced polynomial the leg caps are inactive, so the exact count is
$$
[x^j]\frac{\prod_i(r_i-(r_i-1)x)}{(1-x)^p}.
$$
At the other end omit $2q+b$ vertices, $-2\le b\le3p-3$. Unrestricted suffix counts with individual caps agree because the leg multisets agree. Subtract the counts for two entirely omitted legs of the same group. Three full omissions are impossible since $2q+b<3(q-1)$. For a forbidden pair of lengths $L+e,L+f$ the remaining loss $m=2q+b-2L-e-f$ is below $q-1$, giving $\binom{p-3+m}{p-3}$ if nonnegative and zero otherwise. These differences are independent of $q$. The [second test](../code/mr64-pairs.cjs) finds both strict signs in every outstanding comparison. This proves the theorem by finite exact arithmetic.

## Reproduction

From the repository root with Node.js 24 and no packages, use the saved [110 rows](../checkpoints/mr64.jsonl) or regenerate in a fresh copy. The first command appends rows, so use an empty output file for a fresh run.

```text
node research/code/mr64.cjs 5 15
node research/code/mr64-pairs.cjs
node research/code/poly-MR64-direct.cjs
node research/code/poly-MR64-lines.cjs
```

The second command reports 16,868 profiles, 110 residue classes and 44 additional tests. The last two use an independent radix encoding of the omission polynomials. They check the fronts at $q=4p+1$ for $6\le p\le15$ and the strict line signs across the interpolation grid. These are supplementary checks. The universal statement rests on the finite differences and the explicit second-stage comparisons. No assertion for $p>15$ is made.

## References

1. S. Mukherjee and P. Ray, [On the connected zero forcing polynomial of finite trees](https://arxiv.org/html/2611.10985v4), Theorem 5.7 and Conjecture 6.4.
2. Z. He, [Greatest and maximal connected forcing polynomials of trees](https://worldresearchstate.com/research/papers/WRS-P011929/v/1/), WRS-P011929-v1 (2026), §3.
3. S. Schubr, [Growth and reversals in the number of maximal connected zero forcing polynomials of trees](https://research.luminaryoddities.org/LO-2026-0810/v/1/files/E-08r.pdf), 28 December 2026, DOI 10.5281/zenodo.25722444.


## Scope and priority

The p=5 case and some individual residues are known. This is a finite-range partial theorem, not the full conjecture. The independent re-run reproduced the entire 110-class certificate and all 44 supplemental checks. A bounded literature screen did not identify an earlier equivalent result for the specified new scope; this is not a worldwide priority claim.
