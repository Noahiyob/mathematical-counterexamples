# Star order of exponential maxima under majorization

**PEAK Conjecture Lab · Noah Iyob (project owner) · Research checkpoint: 29 December 2026**
Research note, posted 30 December 2026 after internal mathematical review. Not peer-reviewed; priority remains provisional.

## Abstract

Majorization of the hazard rates of independent exponentials does not imply star ordering of their maxima. This answers the question suggested in Remark 13 of Arab, Hadjikyriakou and Oliveira [1]. We give a necessary and sufficient condition for three components under majorization. For each even $n\ge4$, strict majorization permits at least $n-1$ crossings of a single level by the quantile ratio, even when the ratio of the two minimum rates is strictly larger than all the other corresponding rate ratios.

## The question and its scope

Let $X$ and $Y$ be the maxima of two samples of $n$ independent exponential lifetimes with respective positive hazard rates $\lambda_1\le\cdots\le\lambda_n$ and $\theta_1\le\cdots\le\theta_n$. Write $\lambda\prec\theta$ when
$$
\sum_{i=1}^k\lambda_i\ge\sum_{i=1}^k\theta_i\quad (1\le k<n),
\qquad \sum_{i=1}^n\lambda_i=\sum_{i=1}^n\theta_i.
$$
We call this strict if all proper prefix inequalities are strict. Put
$$
F_\lambda(x)=\prod_i(1-e^{-\lambda_i x}),\qquad
R(x)=F_\theta^{-1}(F_\lambda(x))/x,\qquad x>0.
$$
Here $F_\lambda$ is the distribution function of $X$, and similarly for $Y$. Both functions increase continuously and strictly from zero to one. The star order $X\le_*Y$ means that $R$ is nondecreasing. The reverse order means $R$ is nonincreasing, since the reciprocal of $R(x)$ is the reverse ratio evaluated at $xR(x)$, a strictly increasing bijection of $(0,\infty)$.

In the preprint [1], Definitions 2 and 9 and Remark 13 specify the proposed implication $\lambda\prec\theta\Rightarrow X\le_*Y$ for $n>2$. The journal article [2], Definitions 2.2 and 3.1 and Remark 3.3, raises the broader question for more than three component types without explicitly restating the majorization hypothesis there. We address the precise majorization formulation in [1]. The older question concerning convex transform order was already answered negatively in [1,2].

## A counterexample and the three-component criterion

**Theorem 1.** Suppose $\lambda\prec\theta$, with $n\ge2$, and write $r_i=\lambda_i/\theta_i$. Then $r_1\ge r_2$ is necessary for $X\le_*Y$. It is sufficient when $n=3$. For distinct vectors, $Y\le_*X$ is impossible.

**Proof.** Write $c=r_1$. Since
$1-F_\lambda(x)\sim m_\lambda e^{-\lambda_1 x}$ at infinity, with $m_\lambda$ the multiplicity of the minimum rate, taking logarithms of the two equal tails at $x$ and $xR(x)$ gives $R(x)\to c$. If $r_2>c$, cancel the first, equal factors in $F_\lambda(x)$ and $F_\theta(cx)$. The remaining product for $\lambda$ tends to one with deficit of order $e^{-\lambda_2 x}$, while that for $c\theta$ has deficit of order $e^{-c\theta_2 x}$. Since $\lambda_2>c\theta_2$, we have $F_\lambda(x)>F_\theta(cx)$ eventually. Thus $R$ exceeds its limit, ruling out the proposed order.

For the converse at $n=3$, suppose $r_1\ge r_2$. The function $s\mapsto\log(1-e^{-sx})$ is concave for each $x>0$. By the majorization inequality, $F_\lambda(x)\ge F_\theta(x)$ and hence $R(x)\ge1$. For any $b>1$, compare $R(x)$ with $b$ using
$$
D_b(x)=\log\frac{F_\lambda(x)}{F_\theta(bx)}
=\sum_i\int_{b\theta_i}^{\lambda_i} K_x(s)\,ds,
\qquad K_x(s)=\frac{x}{e^{sx}-1}.
$$
Its sign is that of $R(x)-b$. Since $r_3\le1$, positive integrals precede negative ones, ignoring zeros. Each positive interval lies entirely to the left of each reversed negative interval, because $\lambda_i\le\lambda_j$ for $i<j$. If both signs occur, choose $s_0$ separating the two collections. For $y>x$ the ratio $K_y(s)/K_x(s)$ decreases in $s$, as its log derivative is
$$
\frac{x}{1-e^{-sx}}-\frac{y}{1-e^{-sy}}<0
$$
by $e^u>1+u$ for $u>0$. Thus $D_b(y)\ge[K_y(s_0)/K_x(s_0)]D_b(x)$. In particular $D_b(x)\ge0$ implies $D_b(y)\ge0$, also immediate for a single sign. This proves monotonicity of $R$ by considering all levels $b>1$.

Finally let $S$ be the common rate sum and $g=(\prod_i r_i)^{1/n}$. For distinct sorted vectors, strict concavity of $\log$ gives $g>1$. The expansion
$$
F_\lambda(x)=x^n\bigg(\prod_i\lambda_i\bigg)(1-Sx/2+O(x^2))
$$
and its counterpart for $\theta$ first give $R(x)\to g$ at zero, then
$$
R(x)=g\left(1+\frac{S(g-1)}{2n}x+O(x^2)\right).
$$
Indeed, dividing the equal distribution functions after replacing the second argument by $xR(x)$ yields $R(x)^n=g^n(1+(R(x)-1)Sx/2+O(x^2))$, first giving $R(x)=g+O(x)$. This excludes a nonincreasing ratio. $\square$

The same sufficiency proof works in any dimension if $\max(1,r_i)$ is nonincreasing in $i$. In particular two components always satisfy the conclusion under majorization.

**Examples.** Take $(\lambda,\theta)=((2,5,6),(1,2,10))$ or $((2,5,6,7),(1,2,8,9))$. The proper prefix gaps are $(1,4)$ and $(1,4,2)$ respectively, and the totals agree. Both pairs have $r_1=2<5/2=r_2$, so both are incomparable. The first is minimal in component count, and the second uses four distinct component types in each system.

## Many crossings with the largest ratio first

**Theorem 2.** For every even $n\ge4$ there are strictly increasing positive integer rate vectors with strict $\lambda\prec\theta$, $r_1>\max_{i>1}r_i$, and at least $n-1$ sign changes of $R(x)-2$.

**Proof.** Let $M$ be a large positive integer divisible by three. Set $\theta_1=5,\lambda_1=16$ and $\theta_i=M^{i-1}$ for $2\le i\le n$. Set $r_2=1$, then $r_i=3$ for odd $3\le i<n$ and $r_i=4/3$ for even $4\le i<n$. Use $\lambda_i=r_i\theta_i$ at these indices, and set
$$
\lambda_n=\theta_n-\sum_{i<n}(\lambda_i-\theta_i).
$$
All proper prefix gaps are positive and $r_n\to1$ from below. The two vectors are strictly increasing for sufficiently large $M$, and $r_1=16/5$ is strictly largest.

For $1\le k\le n$ take $x_k=M^{1/2-k}$. In $F_\lambda(x_k)/F_\theta(2x_k)$ each factor ratio with $i\le k$ is asymptotic to $r_i/2$, and each later one tends to one, by the separation of scales. Thus the limits as $M\to\infty$ are $8/5$ for $k=1$, $4/5$ for even $k<n$, $6/5$ for odd $k\ge3$, and $3/5$ for $k=n$. They alternate strictly about one. Reversing the finite list to increasing $x$ preserves the number of alternations. $\square$

A concrete instance at $n=4$ uses $\lambda=(16,20,1200,7189)$ and $\theta=(5,20,400,8000)$. At $x=\log(1+1/a)$ with $a=8000,2000,200,10$ in that order, the signs of $R(x)-2$ are $-,+,-,+$. The [companion program](../code/ineq-star.cjs) verifies this and the two earlier pairs. Run `node research/code/ineq-star.cjs` from the repository root. It compares rational products exactly, replacing $e^{-kx}$ by $a^k/(a+1)^k$ and clearing denominators. Neither theorem depends on numerical approximation.

## References

1. I. Arab, M. Hadjikyriakou and P. E. Oliveira, [On a conjecture about the comparability of parallel systems with respect to convex transform order](https://arxiv.org/pdf/1901.03238#page=7), arXiv:1901.03238 (2019), Remark 13.
2. The same authors, [On a conjecture about the comparability of parallel systems with respect to the convex transform order](https://doi.org/10.37190/0208-4147.41.2.8), *Probability and Mathematical Statistics* **41** (2021), 347–358, [Remark 3.3](https://www.math.uni.wroc.pl/~pms/files_doi/f1787/f1787.pdf#page=7).



## Scope and priority

The explicit majorization conjecture appears in the preprint Remark 13; the published discussion has broader wording. A bounded literature screen did not identify an earlier equivalent result for the specified new scope; this is not a worldwide priority claim.
