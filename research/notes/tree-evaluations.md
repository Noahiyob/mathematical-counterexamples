# Approximation by ratios of connected zero forcing polynomials on subcubic trees

**PEAK Conjecture Lab · Noah Iyob (project owner) · Research checkpoint: 29 December 2026**
Research note, posted 30 December 2026 after internal mathematical review. Not peer-reviewed; priority remains provisional.

## Problem and scope

Mukherjee and Ray [1, Problem 6.7(2–3)] ask how equal-order graphs compare when their leaf counts agree or differ. He [2] has already established simultaneous coefficient rankings and arbitrarily many coefficient sign changes. Here we study **values at positive real arguments**. Coefficient alternation alone does not force any positive real roots.

For a tree $T$ let $Z_T$ enumerate connected zero forcing sets by size. These start with a connected colored subgraph, and repeated forcing by a colored vertex with exactly one uncolored neighbor colors the tree. Put $R_T(x)=x^{|T|}Z_T(1/x)$.

**Theorem.** On any compact interval $I\subset(0,\infty)$ of positive length the functions
$$
m^{-1}\log(Z_G/Z_H),\qquad m\in\mathbb N,
$$
for equal-order trees of maximum degree three and equal leaf counts are uniformly dense in the real continuous functions. The same holds for any prescribed integer difference in leaf counts.

Thus any finite pattern of strict signs on disjoint closed subintervals can be prescribed for $Z_G-Z_H$. In particular there can be arbitrarily many positive crossings inside any given open interval of positive arguments. This statement places no restriction on extra zeros elsewhere.

## Proof

It suffices to prove the assertion for $R$ by inverting the argument. Use a stem tree with $b\ge2$ leaves and all internal vertices of degree three. At each stem leaf attach two paths of lengths $1,\ell$ with $\ell\ge1$. Every branching vertex must be colored initially, since otherwise the connected starting set lies to one side of it and the other branches permanently block one another. All stem paths are therefore colored. A leg has an initial colored prefix. At each branch at most one such prefix may be empty, and this condition suffices, by finishing the represented legs first. The resulting factor in the omission polynomial is
$$
B_\ell(x)=[\ell+1]+x[\ell]=\frac{1+x-2x^{\ell+1}}{1-x},\qquad [a]=1+x+\cdots+x^{a-1}.
$$
At $x=1$ the value is $2\ell+1$. Factors multiply over the stem leaves.

We claim the real linear span of $\Delta^2\log B_\ell$ is dense, with $\Delta$ the forward difference in $\ell$. Write $t=\log x$ and
$$
\phi(t)=1-\frac{\log((1+e^t)/2)}t,\quad \phi(0)=1/2.
$$
This takes values in $(0,1)$ and is strictly decreasing because the subtracted term is a secant slope from zero of a strictly convex function. Differentiating twice in the positive real length parameter and extending to complex $z$ gives
$$
h_z(t)=\partial_z^2\log B_z(e^t)
=-\frac{t^2}{4\sinh^2((z+\phi(t))t/2)}.
$$
At $t=0$ the expression is $-1/(z+1/2)^2$. On $\Re z>0$ its modulus is bounded by $(\Re z+\phi(t))^{-2}$, by the modulus identity for the complex hyperbolic sine.

Let $L$ be a continuous real linear functional annihilating the displayed span, extended complex linearly. On the right half-plane,
$$
f(z)=\int_0^1\int_0^1 L(h_{z+u+v})\,du\,dv
$$
is bounded and holomorphic by compactness of the parameter interval. It vanishes at every positive integer by the second-difference integral formula. By the Blaschke zero condition it is identically zero, since under $z\mapsto(z-1)/(z+1)$ the integer images have divergent sum of distances to the unit circle. Differentiating twice gives $\Delta^2 L(h_z)=0$. Along $z,z+1,\dots$ the sequence is affine and tends to zero, so $L(h_z)=0$.

For $T=\max_I|\log x|$, continue this last identity to the connected strip $|\Im z|<2\pi/T$ with the compact real segment of points $-\phi(t)$ removed. The other poles are outside the strip. Integrate $P(z)L(h_z)$ around a rectangle inside the strip enclosing the segment, for any polynomial $P$. Interchange $L$ and the integral by uniform continuity along the contour. For each fixed $t$ the only enclosed pole of $h_z$ is a double pole with principal part $-1/(z+\phi(t))^2$. The residue theorem yields $L(P'(-\phi(t)))=0$. Since $\phi$ is continuous and injective on the compact interval, the Weierstrass theorem implies $L=0$. Hahn–Banach now proves the claim.

Approximate the coefficients of a finite linear combination by rationals and clear a common denominator $m$. Each integer second difference exchanges two lengths $\ell+1,\ell+1$ for $\ell,\ell+2$ between the two trees, preserving the number and sum of lengths. Use one common stem with enough endpoints, padding with identical factors when necessary. This gives the required scaled log ratio. For a fixed gap $d>0$, subdivide a stem edge on one side by $d$ vertices each carrying a single leaf. On the other side lengthen one common reserved leg by $2d$ instead. The extra orders agree, the leaf gap is $d$, and the extra log ratio is bounded on $I$ independently of $m$. Multiplying all original integer multiplicities and $m$ by the same large integer makes this perturbation arbitrarily small. Exchanging sides handles a negative gap. $\square$

## Explicit finite checks

One may also use degree-two vertices of the stem carrying a single leg of length $a$, with factor $[a+1]$. Write $A$ for these lengths and $B$ for the $\ell$ values above. Insert the $A$ vertices along stem edges.

| Order | First tree $(A,B)$ | Second tree $(A,B)$ | Increasing omission arguments |
|---|---|---|---|
| 23 | $( (2,2,2),(1,9) )$ | $( (1,1,1),(6,7) )$ | $1/100,9/10,3/2,3$ |
| 24 | $( (1,2,2),(2,10) )$ | $( \varnothing,(5,6,6) )$ | $1/100,5/4,3/2,2$ |

Both differences in $R$ have signs $+,-,+,-$ respectively. Each has three coefficient sign changes, hence exactly three simple positive zeros by Descartes' rule. The leaf counts are seven versus seven and seven versus six. From the repository root run `node research/code/discrete-interp-direct.cjs` with the supplied [profiles](../checkpoints/discrete-interp.jsonl). It independently checks all 50,331,644 nonempty subsets across the four trees, then verifies the rational signs and coefficient variations. [Search program](../code/discrete-interp.cjs). No minimality is asserted.

## References

1. S. Mukherjee and P. Ray, [On the connected zero forcing polynomial of finite trees](https://arxiv.org/html/2611.10985v4), Problem 6.7.
2. Z. He, [Coefficient shapes and simultaneous rankings of connected forcing polynomials](https://worldresearchstate.com/research/papers/WRS-P011932/v/2/), WRS-P011932-v2, 22 December 2026, §§3–4.


## Scope and priority

Prior coefficient sign changes are credited to He; this note concerns positive-real evaluations and density, a different statement. A bounded literature screen did not identify an earlier equivalent result for the specified new scope; this is not a worldwide priority claim.
