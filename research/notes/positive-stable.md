# Positive stable laws through index one half are super Cauchy

**PEAK Conjecture Lab · Noah Iyob (project owner) · Research checkpoint: 29 December 2026**
Research note, posted 30 December 2026 after internal mathematical review. Not peer-reviewed; priority remains provisional.

Alfred Müller [1, §4] asks whether a positive stable law of every index below one is a convex transformation of a Cauchy variable. The [companion note](ineq-stable.md) gives a negative answer near one. Here we prove an affirmative result on the entire lower half of the index interval, including the Lévy distribution.

**Theorem.** Suppose $X$ has Laplace transform $\mathbb E e^{-uX}=\exp(-u^\alpha)$ for $0<\alpha\le1/2$. Write $C$ for the standard Cauchy CDF and $F_X$ for the CDF of $X$. Then $F_X^{-1}\circ C$ is convex. This is invariant under positive scaling of $X$.

**Proof.** Put $T=\log X$, and let $g,F,S$ denote its density, CDF and survival function. By Simon [2, (1.1), (1.3) and main theorem], $g$ is log-concave. Indeed the density of $X$ evaluated at $e^t$ is log-concave in $t$, and multiplying by $e^t$ preserves this. The stable density is smooth on the positive axis by Fourier inversion, as the modulus of its characteristic function is $\exp(-|u|^\alpha\cos(\pi\alpha/2))$. It is positive there by log-concavity in logarithmic coordinates and full support. To see the support endpoints directly, the Laplace transform excludes a strictly positive lower endpoint and the infinite mean excludes a finite upper one.

Write $h=g'/g$. The function
$$
K(x)=C^{-1}(F_X(x))=-\cot(\pi F(\log x))
$$
is strictly increasing. Its concavity is equivalent to convexity of the inverse. Since
$$
\frac{d}{dt}\log K'(e^t)=h(t)-1-2\pi g(t)\cot(\pi F(t)),
$$
it suffices to show
$$
h-2\pi g\cot(\pi F)\le1. \tag{1}
$$

We first record three bounds. Log-concavity gives $h\le g/F$, by integrating the tangent exponential to the left when $h>0$, and trivially otherwise. Also $g/S$ is nondecreasing because
$$
\frac{S(t)}{g(t)}=\int_0^\infty\frac{g(t+u)}{g(t)}\,du
$$
is nonincreasing. Consequently $g/S\le\alpha$. A value larger than $\alpha$ would imply an exponential upper bound on $S$ of rate larger than $\alpha$ thereafter, forcing $\mathbb E X^\alpha<\infty$. In fact, for $0<b<1$, Tonelli's theorem gives
$$
\mathbb E X^b=\frac{b}{\Gamma(1-b)}
\int_0^\infty(1-e^{-u^\alpha})u^{-b-1}\,du,
$$
which is finite for $b<\alpha$ and diverges at $b=\alpha$.

Finally let $M=\max g$, attained since $g$ is continuous, log-concave and integrable. For $s>0$ the Gamma integral gives
$$
\mathbb E X^{-s}=\frac1{\Gamma(s)}\int_0^\infty e^{-u^\alpha}u^{s-1}du
=\frac{\Gamma(1+s/\alpha)}{\Gamma(1+s)}.
$$
Both signs of exponential moments of $T$ are finite near zero. Taking the second logarithmic derivative at zero and using $(\log\Gamma)''(1)=\pi^2/6$ yields
$\operatorname{Var}(T)=\pi^2(\alpha^{-2}-1)/6$. Since
$\Pr(|T-\mathbb ET|>z)\ge(1-2Mz)_+$,
integration against $2z\,dz$ gives $\operatorname{Var}(T)\ge1/(12M^2)$. In particular
$$
M/\alpha\ge\frac1{\pi\sqrt{2(1-\alpha^2)}}>1/5. \tag{2}
$$

We verify (1) in four ranges.

* For $F\le1/3$, the decreasing function $u\cot u$ on $(0,\pi/2]$ gives $2\pi F\cot(\pi F)\ge 2\pi/(3\sqrt3)>1$. Use $h\le g/F$.
* For $1/3\le F\le1/2$ the cotangent is nonnegative, and $h\le\alpha S/F\le1$.
* For $F\ge1/2$ and $h\le0$, the left side is at most $2\pi g\cot(\pi S)\le2g/S\le1$.
* For $F\ge1/2$ and $h>0$, a mode lies to the right by log-concavity. At that mode the survival is at least $M/\alpha$, so $1/5<S\le1/2$ by (2). For $0<u\le\pi/2$ one has $u\cot u\le1-u^2/3$, as the derivative of $(1-u^2/3)\sin u-u\cos u$ is $u(\sin u-u\cos u)/3\ge0$. Therefore
$$
h+2\pi g\cot(\pi S)
\le\alpha\left(\frac S{1-S}+2-\frac{2\pi^2}3 S^2\right)
\le 2\alpha\le1,
$$
where $S(1-S)\ge4/25>3/(2\pi^2)$ gives the penultimate inequality.

This proves (1) and the theorem. $\square$

The log-concavity hypothesis used here ends at one half by Simon's theorem. The proof gives no converse above that point. The present proof uses no numerical quadrature. The companion note includes a reproducible finite test for failure at $99/100$.

## References

1. A. Müller, [Some remarks on the effect of risk sharing and diversification for infinite mean risks](https://doi.org/10.1017/asb.2025.10054), *ASTIN Bulletin* (2025), final section.
2. T. Simon, [Multiplicative strong unimodality for positive stable laws](https://arxiv.org/pdf/1002.4977#page=3), arXiv:1002.4977, main theorem.


## Scope and priority

No claim is made for every index above one half, or for the exact threshold. A bounded literature screen did not identify an earlier equivalent result for the specified new scope; this is not a worldwide priority claim.
