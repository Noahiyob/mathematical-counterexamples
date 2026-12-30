# Averages over linear extensions need not be real-rooted

**PEAK Conjecture Lab · Noah Iyob (project owner) · 30 December 2026**
Research note, not peer-reviewed. Proofs, code and text were produced with Claude (Anthropic) under Noah Iyob's direction. Priority is provisional.

Full text: [linear-extension-averages.tex](../papers/linear-extension-averages.tex).

## Result

For a graph $G$ on $V$ and a bijective labelling $\lambda$ let $B_\lambda$ be the skew-adjacency matrix with $(B_\lambda)_{uv}=1$ if $uv\in E(G)$ and $\lambda(u)<\lambda(v)$. For a partial order $P$ on $V$ let $A(G,P;x)$ be the average of $\det(xI+iB_\lambda)$ over all labellings that are linear extensions of $P$. Schubr [1, last section] conjectured that $A(G,P;x)$ always has only real roots. He proved it for antichains and tested 400 random pairs with at most 7 vertices.

**Theorem.** The conjecture is false for every order $n\ge7$ and true for every $n\le6$. For $n=7$ it fails for exactly 80 of the 2,045 posets up to isomorphism.

**Counterexample.** Let $V=\{0,\dots,6\}$. Let $P$ be the chain $0<1<2$ placed below two disjoint chains $3<5$ and $4<6$. Let $G$ be $K_7$ without the edges $02,\,06,\,23,\,45$. There are six linear extensions. With $y=x^2$ the determinants are $x$ times these cubics:

| Order | $\det(xI+iB)/x$ |
|---|---|
| 0123456 | $y^3-17y^2+21y-2$ |
| 0123465 | $y^3-17y^2+45y-26$ |
| 0123546 | $y^3-17y^2+21y-2$ |
| 0124356 | $y^3-17y^2+45y-26$ |
| 0124365 | $y^3-17y^2+61y-58$ |
| 0124635 | $y^3-17y^2+69y-74$ |

Hence $A(G,P;x)=\frac x3\,(3y^3-51y^2+131y-94)$. The discriminant of this cubic in $y$ is
$$44635761-26977092-49876776+33912756-2147148=-452499<0.$$
So it has a nonreal zero $y$, and $A(G,P;x)$ has nonreal zeros. $\square$

**All $n\ge7$.** Add vertices that are isolated in $G$, in any position of $P$ above all others. Each multiplies the average by $x$.

**$n\le6$ and the count for $n=7$ [computer-assisted].** Exhaustive exact enumeration of all posets up to isomorphism (2, 5, 16, 63, 318, 2045 for $n=2,\dots,7$) with all labelled graphs. For $n=6$ these are 10,420,224 pairs with no failure. For $n=7$ they are 4,288,675,840 pairs with 223 failures. The decisive program [`code/poset/exact/Program.cs`](../code/poset/exact/Program.cs) uses integers only (Int128 discriminants, run-time bounds on the coefficients, 30 s). It agrees with the earlier JavaScript run in all counts and in the profile of failing posets.

## A positive class

**Proposition.** If $P$ is a weak order (an ordinal sum of antichains), then $A(G,P;x)$ is real-rooted for every $G$, also with real edge weights.

*Proof.* Let the antichains be $V_1<\dots<V_k$. Give the vertices of $V_j$ independent uniform variables on $[j,j+1]$. Their order is a uniform linear extension of $P$ with probability 1. The variables are independent, and each matrix entry depends only on the two variables at its ends. Theorem 3 of [1] (vertex-variable matrices) applies. The full text contains a self-contained proof. $\square$

All 80 failing posets on 7 elements are connected, have width 2 or 3, and are not weak orders. They include interval orders (21) and series-parallel orders (4). So neither class is safe.

## Verification

* [`verify.cjs`](../code/poset/verify.cjs): Leibniz determinants over all filtered labellings, and exhaustion for $n\le6$ through Pfaffian pair correlations (about 2 s).
* [`exhaust7.cjs`](../code/poset/exhaust7.cjs): exhaustion for $n=7$ (44 s, 12 threads). One graph for each failing poset is in [`failing7.json`](../code/poset/failing7.json).
* [`analyse7.cjs`](../code/poset/analyse7.cjs): all 80 stored examples confirmed with the Leibniz code, and the table above.
* [`search.cjs`](../code/poset/search.cjs): the hill climbing that found the first example, 245,382 pairs with $6\le n\le9$, 5 failures. Its first version omitted the leading coefficient and reported false failures. The self-test now covers this.

## Scope and priority

The conjecture was stated on 25 December 2026 in the last section of [1]. Searches of Zenodo, GitHub, arXiv, DataCite and OpenAlex on 30 December 2026 found no earlier refutation. This is not a claim of worldwide priority. The conjecture for unrestricted labellings, proved in [1] and announced earlier by the TrureTuring project, is not affected.

## Reference

1. S. Schubr, [Real roots of the labelling average of matching matrices](https://doi.org/10.5281/zenodo.25635226), Zenodo, 25 December 2026.
