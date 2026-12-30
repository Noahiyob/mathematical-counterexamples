# Prescribing simple crossings of the variable Szeged and Wiener indices

**PEAK Conjecture Lab · Noah Iyob (project owner) · Research checkpoint: 29 December 2026**
Research note, posted 30 December 2026 after internal mathematical review. Not peer-reviewed; priority remains provisional.

## Abstract

Knor, Škrekovski and Tepeh ask whether a common bound exists on the number of exponents for which the variable Szeged and Wiener indices agree on graphs with a noncomplete block [1, Problem 8.7]. We give a negative answer. For any odd number of pairwise disjoint open subintervals of $(0,1)$, a finite graph can have exactly one simple crossing in each and no other equality. We can impose any fixed lower bound on vertex connectivity.

## 1. Definitions and statement

All graphs are finite, simple and connected. For an edge $uv$, let $n_u(uv)$ be the number of vertices strictly nearer to $u$ than to $v$, and analogously for $n_v(uv)$. For real $x$ put

$$
D_G(x)=Sz^x(G)-W^x(G)
=\sum_{uv\in E(G)}(n_u(uv)n_v(uv))^x
-\sum_{\{u,v\}\subset V(G)}d(u,v)^x,
$$

where the second sum is over unordered pairs of distinct vertices. Cambie and Haslegrave [2, §4] exhibited graphs with at least three zeros by modifying a clique and adjoining a path. We use multiple sizes of independent sets and paths. A separate clique makes their respective contributions nearly additive.

**Theorem.** Fix an integer $r\ge1$ and an odd integer $m\ge1$. Given open intervals $I_1,\dots,I_m\subset(0,1)$ in disjoint increasing order, there is an $r$-vertex-connected graph with a noncomplete block for which $D_G$ has exactly $m$ real zeros. Each interval contains one, and all are simple.

This also permits arbitrary prescribed strict signs at any finite list of distinct points of $(0,1)$. Insert a small interval in every gap requiring a sign change, including the endpoints $0$ and $1$ with signs $-$ and $+$ respectively. The number of intervals is odd. The theorem and the endpoint signs give the assertion.

## 2. Construction and limiting function

Choose $u_i\in I_i$ for $1\le i\le m$. Define

$$
b_i=\frac{i+1}{m+2}\quad(0\le i\le m),\qquad
a_0=4,\qquad a_i=a_{i-1}-(b_i-b_{i-1})u_i .
$$

Thus $a_i>3$ and $0<b_i<1$. For a large integer $t$, put

$$
L_i=\lfloor t^{b_i}\rfloor,\qquad M_i=\lfloor t^{a_i-b_i}\rfloor .
$$

We take $t$ large enough that all $L_i\ge2$ and $L_m>1+L_{m-1}$.

1. Start with a clique $C$ of size $N$ and a disjoint clique $H$ of size $r$. For each odd $i$ add $M_i$ independent sets of size $L_i$. In this core put every possible edge except within an independent set.
2. For each even $i$ add $M_i$ arms. Each arm consists of $L_i$ successive layers of size $r$. Make each layer a clique, join consecutive layers completely, and join the first layer completely to $H$. Add no further edges.

Deleting fewer than $r$ vertices leaves a vertex in each layer and in $H$, so the remaining graph is connected. For $N\ge2$ the core is 2-connected because at least one vertex of $C$ survives any one deletion. Its nonadjacent pairs from the independent sets thus belong to a noncomplete block.

Write $P=r\sum_{i\text{ even}}M_iL_i$ for the number of arm vertices. With $t$ fixed, set

$$
f_t(x)=r((1+P)^x-1)
+\sum_{i\text{ odd}}M_iL_i(L_i^x-1)
-r\sum_{i\text{ even}}M_i\sum_{d=1}^{L_i}(d+1)^x.
$$

In fact $N f_t(x)$ is exactly the part of $D_G(x)$ from edges and unordered pairs meeting $C$.

* Pairs inside $C$ cancel since the two strict sides of the edge are singletons.
* On an edge from $C$ to $H$, all arm vertices favor its endpoint in $H$. Apart from the endpoints, all other vertices tie. The product is $1+P$. There are $Nr$ such edges.
* On an edge from $C$ to a member of an independent set, the other members of that set favor the endpoint in $C$. All arm vertices tie. The product is the size of the set.
* The distance from $C$ to layer $d$ is $d+1$.

For any $0<c<1$ we have, as $N\to\infty$ with $t$ fixed,

$$
D_G/N\longrightarrow f_t\quad\text{in }C^1([0,c]).
$$

Indeed the number of pairs avoiding $C$ is independent of $N$, and their distances are bounded independently of $N$. For an edge avoiding $C$, all $N$ clique vertices have the same distance comparison by symmetry. Thus at least one of its two strict sides has size bounded independently of $N$. Its product is $O_t(N)$, so after division by $N$ its contribution and derivative are $O_t(N^{c-1}\log N)$ on this interval. In addition, on the full interval $[0,1]$ we have

$$
D_G/N\ge f_t-O_t(1/N),
$$

since the omitted Szeged terms are nonnegative. Constants may depend on all fixed parameters.

## 3. Location and number of zeros

For any fixed $0<x\le1$, the magnitude of the $i$th group in $f_t$ is

$$
\Theta(t^{a_i+b_i x}).
$$

For odd $i$ this follows from $L_i^x-1\sim L_i^x$. For even $i$, the last half of the summands in the arm sum already have order $L_i^x$. The hub term is $O(t^{4x})$, smaller than $t^{a_0+b_0x}$ for every such $x$.

The consecutive affine functions $\ell_i(x)=a_i+b_i x$ satisfy

$$
\ell_i(x)-\ell_{i-1}(x)=(b_i-b_{i-1})(x-u_i).
$$

Hence at any fixed $x\in(0,1]$ distinct from all $u_i$, the unique maximum occurs at the index counting the $u_i$ below $x$. For sufficiently large $t$, the sign is therefore negative for an even maximizing index and positive for an odd one. Choose a pair of fixed test points in each $I_i$ enclosing $u_i$. We may take one $t$ giving the required opposite signs across all pairs and a positive value at $1$. Thus $f_t$ has at least $m$ zeros in the requested intervals.

For completeness, a nonzero exponential sum $\sum_{j=1}^s c_j e^{\lambda_j x}$ with strictly increasing frequencies and nonzero real coefficients has at most as many real zeros, counted with multiplicity, as sign changes of the ordered coefficients. To see this, divide by the first exponential and differentiate. By induction the derivative is bounded in zero count by the variations after dropping $c_1$. Rolle's theorem loses at most one zero, counting multiplicities. When the first two coefficients have the same sign, there is no loss if any zero exists. Indeed far to the left the normalized sum tends to $c_1$ and its derivative has the same sign, so the derivative must vanish before the first zero. The one-term case starts the induction.

Apply this bound to $f_t$, grouping equal bases and discarding zero coefficients. The coefficient at base 1 is negative. All positive coefficients are confined to the $(m+1)/2$ odd bases $L_i$ and the hub base $1+P$. Both $L_m$ and $1+P$ exceed every negative base, since $L_m>1+L_{m-1}$ and $P>L_{m-1}$ for large $t$. These two positive contributions therefore occupy one terminal run. There are at most $(m+1)/2$ positive runs in total, so there are at most $m$ sign changes. All $m$ zeros found above are simple and exhaust the zeros of $f_t$.

Now fix this $t$. Take $c<1$ above the rightmost test point. On $[c,1]$ the continuous function $f_t$ has strictly positive minimum, so $D_G/N$ is positive there for large $N$. On $[0,c]$, choose small disjoint closed neighborhoods of the zeros inside their intervals on which the derivative is bounded away from zero. By the $C^1$ convergence, $D_G/N$ is strictly monotone with nonzero derivative on each and has opposite signs at its ends for large $N$. On the compact remainder, uniform convergence excludes any further zeros.

Finally $D_G(x)<0$ for $x\le0$, since each Szeged summand is at most 1, every adjacent pair contributes 1 to the Wiener sum and the graph is noncomplete. For $x>1$ strict positivity follows from [2, Theorem 2.6]. This proves the theorem.

## Reproducible check

Run `node research/code/discrete-szeged.cjs` from the repository root. The script constructs 81 small instances, computes distances by breadth-first search, and compares the coefficient of every base in the sum over pairs meeting the neutral clique with the formula in Section 2. This checks the combinatorial identity on examples. The general theorem relies on the proof.

## References

1. M. Knor, R. Škrekovski and A. Tepeh, [Selected topics on Wiener index](https://doi.org/10.26493/1855-3974.3077.63a), *Ars Mathematica Contemporanea* **24** (2024), #P4.07, Problem 8.7, p. 21. [Preprint](https://arxiv.org/abs/2303.11405), Problem 63.
2. S. Cambie and J. Haslegrave, [On the relationship between variable Wiener index and variable Szeged index](https://doi.org/10.1016/j.amc.2022.127320), *Applied Mathematics and Computation* **431** (2022), 127320. [Preprint](https://arxiv.org/abs/2108.04157).


## Scope and priority

Earlier examples of at least three crossings are due to Cambie and Haslegrave. The contribution asserted here is unbounded, prescribed simple crossings with connectivity control. A bounded literature screen did not identify an earlier equivalent result for the specified new scope; this is not a worldwide priority claim.
