# How many times can the variable Szeged and Wiener indices agree at fixed diameter?

**PEAK Conjecture Lab · Noah Iyob (project owner) · Research checkpoint: 29 December 2026**
Research note, posted 30 December 2026 after internal mathematical review. Not peer-reviewed; priority remains provisional.

## Main result

Knor, Škrekovski and Tepeh [1, Problem 8.7] ask for a universal bound on the number of equality exponents on graphs with a noncomplete block. We show that the maximum at diameter $D$ grows as $\Theta(\log D)$. The first diameter allowing multiple crossings is five. The companion [interval construction](discrete-szeged.md) gives control over the positions of the crossings.

For a finite simple connected noncomplete graph $G$, put $b_e=n_u(e)n_v(e)$ on edge $e=uv$, where $n_u(e)$ counts vertices strictly closer to $u$ than to $v$, and similarly for $v$. Let
$$
H(x)=Sz^x(G)-W^x(G)
=\sum_{e\in E}(b_e^x-1)-\sum_{\{u,v\}\notin E}d(u,v)^x,
$$
using unordered pairs of distinct vertices. The function is negative for $x\le0$. For $x>1$ it is positive by Cambie and Haslegrave [2, Theorem 2.6]. At $x=1$ it is nonnegative since a pair contributes to $b_e$ along every edge of a shortest path. It follows that at least one zero exists and all zeros lie in $(0,1]$.

**Theorem 1.** If $m$ is a positive odd integer with $m\ge \log D$ (natural logarithm), then $H$ has at most $m$ real zeros, counted with multiplicity. For $D\le4$ the bound is one.

**Proof.** Differentiate $H(x)/D^x$ $m$ times. Each nonedge contributes a nonnegative quantity on $(0,1]$. Each edge contributes
$$
D^{-x}\big((\log D)^m + b_e^x(\log(b_e/D))^m\big).
$$
This vanishes for $b_e=1$ and is positive for $b_e\ge D$. For $1<b_e<D$, use
$$
b_e^x\left(1-\frac{\log b_e}{\log D}\right)^m
< b_e\exp(-m\log b_e/\log D)\le1 .
$$
Some edge has $b_e>1$, for example the first edge of a shortest path of length two. Rolle's theorem with multiplicities gives the bound.

For $m=1$ and $2\le D\le4$, the only additional check for $0<x<1$ is $b^x(1-\log b/\log D)<1$ for integers $2\le b<D$. Indeed $b(1-\log b/\log4)$ is decreasing for $b\ge2$ and equals one at two. Thus the normalized function increases strictly through the interval. If its unique zero is at $1$, then equality in the derivative bound would require $D=4$ and every $b_e\in\{1,2\}$. An edge on a diameter path then has $b_e\ge4$, a contradiction. $\square$

## A sharp transition

**Theorem 2.** There is a graph of diameter five with exactly three simple zeros, all in $(0,1)$.

Take $t=10^{80}$ and $N=t^{100}$. Form a clique $C$ of size $N$, one hub $h$ and $1000t$ more vertices in disjoint pairs. Include every edge on their union except the edges within the designated pairs. Append a three-edge path starting at $h$ and join its far endpoint to $203t$ new leaves. The diameter is five. The core is 2-connected and has missing edges.

**Proof.** Pairs within $C$ cancel. Each edge from $C$ to a paired vertex has product two, since only its partner and the endpoints distinguish the edge. For each edge from $C$ to $h$ the product is $4+203t$. Each leaf lies at distance five from $C$. Thus, for $x=4/5,19/20$,
$$
\frac{H(x)}{Nt}=1000(2^x-1)-203\cdot5^x+E(x).
$$
The three path vertices have distances $2,3,4$ from $C$, giving a normalized cost at most $9/t$. The hub contributes at most $204/t^{1/20}$. Fewer than $2000t$ vertices lie outside $C$. For any edge avoiding $C$, every vertex of $C$ makes the same distance comparison, so one strict side has size at most $2000t$ and the other at most $2N$. Each outside pair costs at most $4000tN^{19/20}$ in absolute value, including any Wiener contribution, by bounding the absolute difference by the larger term. Hence
$$
|E(x)|\le 9/t+204/t^{1/20}+2\cdot2000^3/t^3<1/10.
$$
The main term lies between 5.449 and 5.451 at $4/5$ and between $-4.650$ and $-4.648$ at $19/20$, by integer powering as in [the certificate](../code/verify-diameter.cjs). At $1$ the inequality is strict since a missing pair in the core has multiple edge-disjoint shortest paths. The endpoint signs and Theorem 1 with $m=3$ prove the claim. $\square$

## A logarithmic lower bound

**Theorem 3.** For every integer $m\ge1$ and every integer $D\ge4^{5m}$, there exists a graph of diameter exactly $D$ with a noncomplete block and at least $m$ distinct sign-changing zeros.

**Proof.** Write $T_m(\cos s)=\cos(ms)$ for the Chebyshev polynomial. Set
$$
P(X)=X^{4m}T_m(2X-5)=\sum_{i=4m}^{5m}c_i X^i.
$$
The coefficients are integers by the Chebyshev recurrence. All nonzero roots are in $(2,3)$, so the nonzero coefficients alternate. Consequently
$$
\sum_i |c_i|=|T_m(-7)|=\frac{(7+\sqrt{48})^m+(7-\sqrt{48})^m}{2}<14^m.
$$
At the $m+1$ points $X_j=(5+\cos(j\pi/m))/2$, the values alternate with absolute size at least $16^m$. They retain their signs after subtracting $\sum_{c_i>0} c_i$.

Let $B=t4^{5m}$ for a positive integer $t$. Start with a clique $C$ of size $N$ and a hub vertex. For each $c_i>0$ add $Bc_i/4^i$ independent sets of size $4^i$. Include all edges of this core except those internal to one independent set. Add layers indexed by $d=2,\ldots,D$, each a clique, joined completely to consecutive layers only, with the hub as layer 1. Start with one vertex per layer and put $B|c_i|$ additional vertices into layer $4^i$ for each $c_i<0$. These layers are distance $d$ from $C$, and the diameter is exactly $D$. The core is 2-connected for $N\ge2$ and noncomplete.

Write $L_d$ for the layer sizes and $A=\sum_{d=2}^D L_d$. At fixed $t$ and $0<x<1$, pairs avoiding $C$ contribute $O_t(N^x+1)$ altogether, since the outside size is fixed and one side of each outside edge avoids $C$. An edge from $C$ into an independent set of size $s$ has product $s$ by the same strict-side count as in Theorem 2. The hub edges have product $1+A$. Thus
$$
\lim_{N\to\infty}\frac{H(x)}{NB}=
\sum_{c_i>0}c_i(4^{ix}-1)+
\frac{(1+A)^x-1-\sum_{d=2}^{D}L_d d^x}{B}.
$$
Sending $t\to\infty$ gives $P(4^x)-\sum_{c_i>0} c_i$ since $A=O(B)$ for fixed $m,D$. At the finitely many $x_j=\log_4 X_j\in(0,1)$, first choose one sufficiently large $t$, then one sufficiently large $N$ for all signs. Consecutive signs differ, proving the assertion. $\square$

Theorems 1 and 3 give the stated order of growth by taking $m=\lfloor\log D/(5\log 4)\rfloor$ in the lower bound. No claim is made that either constant is optimal. The proof is constructive by successive limits. The finite certificate checks Theorem 2 with Node.js by running `node research/code/verify-diameter.cjs` at the repository root.

## References

1. M. Knor, R. Škrekovski and A. Tepeh, [Selected topics on Wiener index](https://doi.org/10.26493/1855-3974.3077.63a), *Ars Mathematica Contemporanea* 24 (2024), #P4.07, Problem 8.7. [Preprint Problem 63](https://arxiv.org/pdf/2303.11405#page=24).
2. S. Cambie and J. Haslegrave, [On the relationship between variable Wiener index and variable Szeged index](https://doi.org/10.1016/j.amc.2022.127320), *Applied Mathematics and Computation* 431 (2022), 127320. [Preprint](https://arxiv.org/pdf/2108.04157).


## Scope and priority

This concerns asymptotic extremal growth and the first diameter allowing multiple crossings, not an exact formula at every diameter. A bounded literature screen did not identify an earlier equivalent result for the specified new scope; this is not a worldwide priority claim.
