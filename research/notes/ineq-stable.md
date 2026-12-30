# Stable laws and the convex transform order

**PEAK Conjecture Lab · Noah Iyob (project owner) · Research checkpoint: 29 December 2026**
Research note, posted 30 December 2026 after internal mathematical review. Not peer-reviewed; priority remains provisional.

## Statement

Alfred Müller [1, final section] asks whether all stable laws in $\mathcal D^-$ are super Cauchy and conjectures monotonicity in the skewness parameter under the convex transform order. We answer both questions negatively at stability index one.

Use the parametrization in [1] preceding Theorem 2.5. For $0\le\beta\le1$, let $F_\beta$ denote the law $S(1,\beta)$ with characteristic function
$$
\phi_\beta(t)=\exp(-|t|-i d_\beta t\log |t|),\qquad d_\beta=2\beta/\pi
$$
and $\phi_\beta(0)=1$. In particular $F_0$ is standard Cauchy. By Definitions 2.7 and 2.9 of [1], $F\le_{\rm skew}G$ means $G^{-1}\circ F$ is convex, and $G$ is super Cauchy if $F_0\le_{\rm skew}G$.

**Theorem.** For $0\le b<h\le1$, neither $F_b\le_{\rm skew}F_h$ nor $F_h\le_{\rm skew}F_b$ holds. Every $F_h$ with $0<h\le1$ belongs to $\mathcal D^-$ and fails to be super Cauchy.

We also answer the question in [1] concerning positive stable laws. The super-Cauchy property fails for all $\alpha<1$ sufficiently close to one and, by a separate finite certificate, at $\alpha=99/100$. The general distinction between $\mathcal D^-$ and the super-Cauchy class is already known [2, §4.3].

## Right-tail calculation

Set $d=d_\beta$, $k=1+\beta$ and $A_\beta=k/\pi$. We give the tail calculation to fix signs and normalization. Fourier inversion gives an analytic density, since $|\phi_\beta(t)|=e^{-|t|}$ allows a complex strip of width one on each side of the real axis. The density cannot vanish identically on any interval, so the CDF increases strictly.

For $x>0$ the density is the real part of
$$
\frac1\pi\int_0^\infty \exp(-t-i d t\log t-ixt)\,dt .
$$
Rotate the ray clockwise to $t=-iu$ with the principal logarithm. At $t=r e^{-i\theta}$, $0\le\theta\le\pi/2$, the real part of the exponent is
$$
-r(\cos\theta+x\sin\theta)-d r(\sin\theta\log r+\theta\cos\theta).
$$
For $r\ge1$ it is at most $-r\min(1,x)$, and the integrand stays bounded on small arcs about zero. Thus both circular integrals vanish in the respective limits. The rotated real integrand is $e^{-xu-du\log u}\sin(ku)$. Integrating in $x$ gives
$$
1-F_\beta(x)=\frac1\pi\int_0^\infty e^{-xu-du\log u}\frac{\sin(ku)}{u}\,du.
$$
Absolute convergence after integration follows from $|\sin(ku)|/u\le k$ and $e^{-du\log u}\le e^{d/e}<2$.

Near zero the integrand after removing $e^{-xu}$ equals
$k(1-du\log u)+O(u^2(1+\log^2 u))$. Away from zero the integral decays exponentially. Substitution $v=xu$ bounds the integrated remainder by $O(x^{-3}(1+\log^2 x))$ and gives
$$
1-F_\beta(x)=\frac{A_\beta}{x}+
\frac{A_\beta d_\beta\log x}{x^2}+O(x^{-2}).
$$
Indeed $\int_0^\infty v e^{-v}dv=1$ and $\int_0^\infty v e^{-v}|\log v|dv<\infty$.

## Proof of the theorem

Let $g=F_h^{-1}\circ F_b$ and $c=A_h/A_b$. Matching the leading tails gives $g(x)/x\to c$. Taking reciprocals of the expansion gives $A_\beta/(1-F_\beta(x))=x-d_\beta\log x+O(1)$. Applying this at $x$ and $g(x)$ yields
$$
g(x)=cx+(d_h-cd_b)\log x+O(1),\qquad
d_h-cd_b=\frac{2(h-b)}{\pi(1+b)}>0.
$$
A convex function with this limiting slope has all secant slopes at most $c$, by comparing to secants with right endpoints tending to infinity. Thus $g(x)-cx$ would be nonincreasing, contradicting its divergence to positive infinity.

For independent copies $X_i$ with law $F_\beta$ and nonnegative weights summing to one, multiplying characteristic functions gives
$$
\sum_i w_i X_i\ \overset{d}{=}\ X_1-d_\beta\sum_i w_i\log w_i
$$
with $0\log0=0$. The shift is nonnegative, giving the stochastic dominance in Definition 2.1 of [1] that characterizes $\mathcal D^-$. This also recovers the relevant case of Theorem 2.5 there.

If the reverse order held, the increasing bijection $g$ would be concave because its inverse would be convex. Apply Jensen's inequality to the arithmetic average of $n$ copies with law $F_b$. Since $g(X_i)$ have law $F_h$, stability gives
$$
g(X_1+d_b\log n)\ \ge_{\rm st}\ g(X_1)+d_h\log n .
$$
Taking the quantile of index $F_b(0)$ yields $g(d_b\log n)\ge g(0)+d_h\log n$. Divide by $\log n$ and let $n$ grow to obtain $cd_b\ge d_h$, including when $b=0$, a contradiction. $\square$

## An explicit violation for the Cauchy comparison

For $b=0$, $h=1$, write $d=A=2/\pi$. The integral above and $|\sin(2u)|\le 2u$ give $1-F_1(y)\le2A/y$ for $y>0$. Hence $g(0)<4$. Using $\sin z\ge z-z^3/6$ for $z\ge0$, together with $1-du\log u\le e^{-du\log u}<2$, gives
$$
1-F_1(y)\ge\frac{A}{y}\left(1+\frac{d(\log y-2)}{y}-\frac{8}{3y^2}\right).
$$
Indeed the linear sine term uses the lower exponential bound, the negative cubic term uses the upper bound, and $\int_0^\infty v e^{-v}\log v\,dv\le\int_0^\infty v^2 e^{-v}dv=2$.

Take $x=2^{30}$ and $y=2x+4$. Since $\log2>1/2$ and $\pi<4$,
$$
d(\log y-2)-8/(3y)>6>4y/(2x).
$$
Substitution gives $1-F_1(y)>1/(\pi x)>1-F_0(x)$, the last inequality following from $\arctan(1/x)<1/x$. Thus $g(x)>2x+4$, contradicting the convex secant bound $g(x)\le 2x+g(0)$. The [companion checks](../code/ineq-stable.cjs) verify the rational bounds and polynomial identities using integer arithmetic. Run `node research/code/ineq-stable.cjs` from the repository root.

## The positive stable question

**Corollary.** For all $\alpha<1$ sufficiently close to one, $S(\alpha,1)$ is in $\mathcal D^-$ and fails to be super Cauchy.

**Proof.** Write $Y_\alpha\sim S(\alpha,1)$ for $0<\alpha<1$, using [1]. Its characteristic function is
$$
\exp\!\left(-|t|^\alpha+i\operatorname{sgn}(t)|t|^\alpha\tan(\pi\alpha/2)\right).
$$
This is the law of $(\cos(\pi\alpha/2))^{-1/\alpha}Z_\alpha$ for $Z_\alpha$ positive stable with Laplace transform $\exp(-s^\alpha)$, as seen by taking $s$ to the imaginary axis from the right. Weighted averages of independent copies are distributed as $(\sum_i w_i^\alpha)^{1/\alpha}Y_\alpha$, giving the required stochastic dominance since the multiplier is at least one.

Center by subtracting $\tan(\pi\alpha/2)$. For fixed $t\ne0$, the imaginary part of the resulting characteristic exponent is
$$
t\left(|t|^{\alpha-1}-1\right)\tan(\pi\alpha/2)
\longrightarrow -(2/\pi)t\log|t|.
$$
The real part tends to $-|t|$. By Lévy's continuity theorem the centered laws converge weakly to $F_1$. Since $F_1$ is continuous and strictly increasing, their quantiles converge at every level in $(0,1)$, by bracketing any limit quantile between nearby arguments of its CDF. If super-Cauchy examples existed along some $\alpha_j\uparrow1$, their centered quantiles composed with $F_0$ would be convex, since the centering only subtracts constants. Their pointwise limit $F_1^{-1}\circ F_0$ would be convex as well, contradicting the theorem. $\square$

## An independent finite certificate at $\alpha=99/100$

This calculation supplies a specific index without estimating the neighborhood in the corollary. Let $F$ be the CDF of $Z_{99/100}$. Kanter's factorization [3, (2.2)] gives, by conditioning on the uniform angle and using the exponential tail,
$$
F(y)=\frac1\pi\int_0^\pi \exp(-B(t)/y^{99})\,dt,\quad
B(t)=\left(\frac{\sin(99t/100)}{\sin t}\right)^{99}
\frac{\sin(t/100)}{\sin t}\quad(y>0).
$$
In particular $F$ increases continuously and strictly from zero to one. Each sine ratio $\sin(at)/\sin t$ with $0<a<1$ is increasing there, since $t\cot t$ decreases on $(0,\pi)$. Thus the integrand decreases.

If $F$ were super Cauchy, then $H(y)=F_0^{-1}(F(y))=\cot(\pi(1-F(y)))$ would be concave as the inverse of an increasing convex function. The following inclusive rational bounds contradict midpoint concavity.

| $100y$ | $10^6 F(y)$ | $10^6 H(y)$ |
|---:|---:|---:|
| 101 | [798065, 798096] | [1358885, 1359261] |
| 106 | [891594, 891626] | [2821838, 2822796] |
| 111 | [927457, 927489] | [4311641, 4313617] |

Indeed $1358885+4311641>2\cdot2822796$. Positive scaling leaves convexity of the quantile transformation unchanged, so the example applies to the parametrization in [1].

Run `node research/code/ineq-positive.cjs` to reproduce the [integer certificate](../code/ineq-positive.cjs). For $N=32768$, sum the integrand at $j\pi/N$ for $1\le j<N$. Add zero for a lower bound or one for an upper bound before dividing by $N$, by monotonicity. All evaluations use integer interval arithmetic with outward rounding in units of $10^{-24}$. The code verifies the enclosure of $\pi$ using Machin's formula and alternating arctangent sums at $1/5$ and $1/239$. Sine and cosine use Taylor sums through indices 17 and 18, starting at index zero. Their alternating remainders decrease in magnitude at these orders for arguments up to $\pi$. The exponential bounds for $u\ge0$ use
$$
\max(0,1-u/m)^m\le e^{-u}\le (1+u/m)^{-m},\qquad m=2^{40}.
$$
The proof by weak convergence is independent of this computation.

The independent [second verifier](../code/verify-positive.cjs) uses 16,384 rectangles, exponential series with repeated squaring, and direct arctangent comparisons. It gives the weaker bounds $H(1.01)>1.357$, $H(1.06)<2.826$, $H(1.11)>4.307$, which still contradict concavity. See also the [positive range](positive-stable.md).

## References

1. A. Müller, [Some remarks on the effect of risk sharing and diversification for infinite mean risks](https://doi.org/10.1017/asb.2025.10054), *ASTIN Bulletin*, published online 2025, especially §2 and the closing open questions.
2. I. Arab, T. Lando and P. E. Oliveira, [Convex combinations of random variables stochastically dominate the parent for a new class of heavy-tailed distributions](https://arxiv.org/abs/2411.14926), §4.3.
3. W. Jedidi and T. Simon, [Further examples of GGC and HCM densities](https://arxiv.org/pdf/1312.2809#page=4), §2.1, equation (2.2).



## Scope and priority

The stable-specific question is the target; general separation of related distribution classes was previously established. A bounded literature screen did not identify an earlier equivalent result for the specified new scope; this is not a worldwide priority claim.
