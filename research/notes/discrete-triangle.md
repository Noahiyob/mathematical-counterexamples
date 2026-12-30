# A unique critical exponent for the variable Szeged and Wiener indices of triangle-free graphs

**PEAK Conjecture Lab · Noah Iyob (project owner) · Research checkpoint: 29 December 2026**
Research note, posted 30 December 2026 after internal mathematical review. Not peer-reviewed; priority remains provisional.

## Statement

Knor, Škrekovski and Tepeh [1, Question 8.9] ask whether their Conjecture 8.5 holds for triangle-free graphs. We answer affirmatively and give an order bound for graphs of bounded clique number.

Let $G$ be a finite, simple, connected, noncomplete graph with $n$ vertices, $m$ edges, diameter $D$, clique number $\omega$, and average degree $d=2m/n$. For an edge $uv$, let $b_{uv}$ be the product of the number of vertices strictly nearer $u$ than $v$ and the number strictly nearer $v$ than $u$. Put

$$
S(x)=\sum_{uv\in E(G)} b_{uv}^x,\qquad
W(x)=\sum_{\{u,v\}\subset V(G)}\operatorname{dist}(u,v)^x,
$$

using unordered pairs of distinct vertices. These are the variable Szeged and Wiener indices.

**Theorem.** Suppose $G$ is triangle-free, or $n-1\ge 27(\omega-1)^4$. Then there is a unique $x_*\in(0,1]$ with $S(x_*)=W(x_*)$. We have $S(x)<W(x)$ for $x<x_*$ and $S(x)>W(x)$ for $x>x_*$. The crossing is simple.

## A criterion for uniqueness

We use the principle of Cambie and Haslegrave [2, Corollary 3.5], giving the derivative argument here. Since $S(0)=m<\binom n2=W(0)$ and $S(1)\ge W(1)$ [1, Theorem 8.1], a root exists in $(0,1]$. For $x>1$ strict positivity of $S-W$ follows from [2, Theorem 2.6]. For $x<0$ the $m$ adjacent pairs alone contribute at least $S(x)$ to $W(x)$, and there is a nonadjacent pair.

At any root $x\in(0,1]$, it suffices to show

$$
S(x)=W(x)\ge mD^x. \tag{1}
$$

Indeed Jensen's inequality for $z\log z$ on the $m$ values $b_{uv}^x$ gives

$$
x S'(x)\ge S(x)\log(S(x)/m)\ge x S(x)\log D .
$$

On the other hand $W'(x)< W(x)\log D$, since at least one pair has distance $1<D$. Thus the difference has strictly positive derivative at every root satisfying (1). If all roots satisfy (1), they are simple and all cross upwards, so there is just one.

## Two complementary estimates

Write $k=\omega-1$. We first show

$$
\left(\prod_{uv\in E(G)} b_{uv}\right)^{1/m}\ge (d/k)^2. \tag{2}
$$

For $v$ in the open neighborhood $N(u)$ put $a_{uv}=|N(u)\setminus N(v)|$. This counts $v$ and all neighbors of $u$ other than $v$ that are nonadjacent to $v$. Replacing $v$ by $u$ gives $a_{uv}$ vertices strictly nearer $u$ than $v$. Hence $b_{uv}\ge a_{uv}a_{vu}$.

Order $N(u)$ uniformly at random. Select $v$ if it comes first among the vertices of $N(u)\setminus N(v)$. The selection is a clique, since for two nonadjacent vertices the later one fails its test. Adding $u$ gives a clique in $G$, so by taking expectations,

$$
\sum_{v\in N(u)}1/a_{uv}\le k.
$$

This is the Caro–Wei argument on the complement of the neighborhood graph. By the geometric–harmonic mean inequality the geometric mean of these $a_{uv}$ for fixed $u$ is at least $\deg(u)/k$. Multiplying over $u$, then using convexity of $z\log z$, gives

$$
\sum_{uv\in E(G)}\log b_{uv}
\ge\sum_u \deg(u)\log(\deg(u)/k)
\ge 2m\log(d/k),
$$

which is (2). In particular $d\ge k\sqrt D$ implies (1) by the arithmetic–geometric mean inequality.

For the second estimate, take a shortest path $p_0,\dots,p_D$ between vertices at distance $D$. Distances within this path contribute $D(D+1)(D+2)/6$ to $W(1)$. For any outside vertex $v$, pairing $p_i$ with $p_{D-i}$ and using the triangle inequality gives

$$
\sum_{i=0}^D \operatorname{dist}(v,p_i)
\ge \sum_{0\le i<D/2}(D-2i)
=\left\lfloor (D+1)^2/4\right\rfloor
\ge D(D+2)/6.
$$

Consequently $W(1)\ge nD(D+2)/6$. For $0<x\le1$ every distance divided by $D$ weakly increases when raised to $x$, so

$$
\frac{W(x)}{D^x}\ge \frac{W(1)}D
\ge \frac n2\max\left\{\frac{D+2}{3},\frac{n-1}{D}\right\}. \tag{3}
$$

The second term uses the lower bound 1 on each distance. Thus (1) follows whenever $d$ is at most the maximum in (3).

## Conclusion

If $G$ is triangle-free then $k=1$. For $D\ge4$ we have $(D+2)/3\ge\sqrt D$, so (2) and (3) cover all possible $d$. For $D=2,3$ either $m\ge n$ and $d\ge2>\sqrt D$, or $G$ is a tree. In the latter case each edge cuts the tree into two parts, giving $b_{uv}\ge n-1\ge D$, which again proves (1).

For general $k$, when $D\ge9k^2$ we have $(D+2)/3\ge k\sqrt D$. If $D<9k^2$ and $n-1\ge27k^4$, then $n-1\ge kD^{3/2}$. In either case the maximum in (3) is at least $k\sqrt D$, so the two estimates again cover all $d$. This proves the theorem.

## Reproducible check

Run `node research/code/discrete-triangle.cjs` from the repository root. Exact integer arithmetic checks (2) and the diametral path bound on all connected noncomplete labeled graphs of orders 3 through 6. The counts at these orders were 3, 37, 727 and 26,703. The script also checks that the two criteria cover all 3,800 triangle-free instances. The proof does not depend on these checks.

## References

1. M. Knor, R. Škrekovski and A. Tepeh, [Selected topics on Wiener index](https://doi.org/10.26493/1855-3974.3077.63a), *Ars Mathematica Contemporanea* **24** (2024), #P4.07, Question 8.9, p. 22. [Journal PDF](https://dirros.openscience.si/Dokument.php?id=29457&lang=slv#page=22).
2. S. Cambie and J. Haslegrave, [On the relationship between variable Wiener index and variable Szeged index](https://doi.org/10.1016/j.amc.2022.127320), *Applied Mathematics and Computation* **431** (2022), 127320. [Preprint](https://arxiv.org/abs/2108.04157).


## Scope and priority

This addresses the triangle-free question and sufficient bounded-clique/order condition; the general conjecture already had counterexamples. A bounded literature screen did not identify an earlier equivalent result for the specified new scope; this is not a worldwide priority claim.
