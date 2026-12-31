# Randomized distribution-oblivious stopping with two i.i.d. costs: the constant up to 0.0017

**PEAK Conjecture Lab · Noah Iyob (project owner) · 31 December 2026**
Research note, not peer-reviewed. Proofs, code and text were produced with Claude (Anthropic) under Noah Iyob's direction. Priority is provisional.

## Result

Let $X_1,X_2$ be independent with the same distribution $F$ on $[1,b]$. A player sees $X_1$ and either stops and pays $X_1$, or continues and pays $X_2$. The player knows $b$ but not $F$. A randomized rule is a measurable function $q:[1,b]\to[0,1]$, the probability of stopping at the observed value. Its cost is $\mathrm{ALG}(q,F)=\mathbb E\bigl[q(X_1)X_1+(1-q(X_1))X_2\bigr]$, and the benchmark is $\mathrm{OPT}(F)=\mathbb E\min\{X_1,X_2\}$. Put
$$\rho_{\rm rand}(b)=\inf_q\sup_F\frac{\mathrm{ALG}(q,F)}{\mathrm{OPT}(F)} .$$

For deterministic thresholds the optimal ratio is $\frac12b^{1/4}(1+o(1))$, and for a player who knows $F$ it is $\frac1{2\sqrt2}b^{1/4}(1+o(1))$, by Yu [1, Theorem 1.1]. Jung [2, Section 3] asks for the constant of randomized rules and notes that for $n=2$ it lies in $[\frac1{2\sqrt2},\frac12]=[0.3535\ldots,0.5]$.

Let $\psi=2.743707\ldots$ be the unique zero of $\tan\psi=\frac\psi{1-\psi^2}$ in $(\frac\pi2,\pi)$, and
$$\kappa=\frac12\Bigl(\frac{\sin\psi}\psi-\cos\psi\Bigr)=0.531551\ldots$$

**Theorem 1.** For $b\ge257$,
$$\rho_{\rm rand}(b)\le\tfrac12\sqrt\kappa\,(b-1)^{1/4}+2(b-1)^{1/8}+3 .$$
This is attained by the random threshold $\theta=1+\sqrt{b-1}\,\xi$, where $\xi>0$ has the density
$$m(x)=\frac{k}{x^2-2cx+1},\qquad c=-\cos\psi,\quad k=\frac{\sin\psi}\psi .$$

**Theorem 2 [computer-assisted].** $\displaystyle\liminf_{b\to\infty}b^{-1/4}\rho_{\rm rand}(b)>0.3629.$

Hence every limit point of $b^{-1/4}\rho_{\rm rand}(b)$ lies in $(0.3629,\ 0.364539)$. So randomization gains about $27\%$ over the best deterministic threshold, and it does not reach the constant of a player who knows $F$.

## Proof of Theorem 1

**The density.** The function $1-\psi\cot\psi-\psi^2$ is negative at $\frac\pi2$ and tends to $+\infty$ at $\pi$, so it has a zero in $(\frac\pi2,\pi)$. It is unique: with $g(\psi)=1-\psi\cot\psi-\psi^2$ we have $g''=\frac{2(1-\psi\cot\psi)}{\sin^2\psi}-2>0$ there, because $\cot\psi<0$, and a convex function that is negative at the left end has at most one zero. We have $c\in(0,1)$, $k\in(0,1)$ and $x^2-2cx+1>0$. Since $\int_0^\infty\frac{dx}{x^2-2cx+1}=\frac{\psi}{\sin\psi}$, $m$ is a probability density. Let $M(x)=\int_x^\infty m$.

**Lemma 1.** For every real $\tau\ge0$, $\displaystyle\int_0^\infty\bigl(M(x)+(\tau-x)m(x)\bigr)^2dx=\kappa\,(1+\tau^2).$

*Proof.* Integration by parts gives $\int_0^\infty M^2dx=2\int_0^\infty xmM\,dx$; the boundary term $xM^2$ vanishes because $M(x)=O(1/x)$. Also $2\int_0^\infty mM\,dx=M(0)^2=1$. So the left side is $\int_0^\infty(\tau-x)^2m^2dx+\tau=\tau^2S_0-2\tau S_1+S_2+\tau$ with $S_j=\int_0^\infty x^jm^2dx$. Since $m(1/x)=x^2m(x)$, the substitution $x\mapsto1/x$ gives $S_2=S_0$. Let $w=x^2-2cx+1$. From $\int_0^\infty\frac{x-c}{w^2}dx=\frac12$ we get $S_1=cS_0+\frac{k^2}2$. From $\int_0^\infty w\,m^2dx=k\int_0^\infty m\,dx=k$ we get $2S_0-2cS_1=k$. Therefore $S_1=\frac{k^2+ck}{2(1-c^2)}$. Here $1-c^2=\sin^2\psi$, and $k^2+ck=\sin^2\psi$ is equivalent to $\frac1{\psi^2}-\frac{\cot\psi}{\psi}=1$, the equation for $\psi$. So $S_1=\frac12$ and $S_0=\frac{k+c}2=\kappa$. $\square$

**The cost.** Put $B=b-1\ge256$, $G(v)=P(X_1-1>v)$ for $v\ge0$, $T=\int_0^BG\,dv=\mathbb E X_1-1$ and $I=\int_0^BG^2dv$, so $\mathrm{OPT}=1+I$. For the threshold $1+y$ (stop if $X_1\le1+y$) the cost is $1+\int_0^yG\,dv+G(y)(T-y)$; for $y\ge B$ this is $1+T$. Let $m_B(v)=B^{-1/2}m(v/\sqrt B)$ be the density of $y=\sqrt B\,\xi$ and $M_B(v)=M(v/\sqrt B)$. Averaging over $y$ gives
$$\mathrm{ALG}=1+\int_0^BG(v)\bigl[M_B(v)+(T-v)\,m_B(v)\bigr]dv.$$
Mixtures of thresholds are rules of the form $q(x)=P(\theta\ge x)$. Let $K=B^{3/4}$, $\varepsilon=B^{-1/8}$, $I_1=\int_0^KG^2$ and $I_2=\int_K^BG^2$. By Cauchy–Schwarz
$$\frac T{\sqrt B}\le\sqrt{I_2}+\varepsilon\sqrt{I_1}=:\tau_0 .$$

*The part $v\le K$.* Let $\tau=T/\sqrt B$. By Cauchy–Schwarz, the substitution $v=\sqrt B\,x$ and Lemma 1, this part of the integral is at most $\sqrt{I_1}\,B^{1/4}\sqrt{\kappa(1+\tau^2)}$. By the triangle inequality in $\mathbb R^2$, $\sqrt{1+\tau_0^2}\le\sqrt{1+I_2}+\varepsilon\sqrt{I_1}$. Since $\sqrt{I_1(1+I_2)}\le\frac12(1+I)$, the part is at most
$$\sqrt\kappa\,B^{1/4}\bigl(\tfrac12+\varepsilon\bigr)\,\mathrm{OPT}\le\bigl(\tfrac12\sqrt\kappa\,B^{1/4}+B^{1/8}\bigr)\mathrm{OPT}.$$

*The part $v>K$.* Here $x=v/\sqrt B\ge B^{1/4}\ge4$, so $x^2-2cx+1\ge x^2-2x\ge\frac12x^2$, $m(x)\le2x^{-2}$ and $M(x)\le2x^{-1}$. We drop the term $-v\,m_B$. By Cauchy–Schwarz
$$\int_K^BG\,M_B\,dv\le\sqrt{I_2}\Bigl(\int_K^\infty\frac{4B}{v^2}dv\Bigr)^{1/2}=2B^{1/8}\sqrt{I_2}\le B^{1/8}\,\mathrm{OPT},$$
$$T\int_K^BG\,m_B\,dv\le T\sqrt{I_2}\Bigl(\int_K^\infty\frac{4B}{v^4}dv\Bigr)^{1/2}\le2B^{-5/8}\,T\sqrt{I}\le2B^{-1/8}\,I\le\mathrm{OPT},$$
where $T\le\sqrt{BI}$ and $B^{1/8}\ge2$ were used. Adding everything and $1\le\mathrm{OPT}$, we get $\mathrm{ALG}\le\bigl(\frac12\sqrt\kappa\,B^{1/4}+2B^{1/8}+2\bigr)\mathrm{OPT}$. $\blacksquare$

## Proof of Theorem 2

**Proposition 3.** Let $0=x_0<x_1<\dots<x_N$. For $1\le j\le J$ let $\nu_j>0$, $a_j>0$ and $\gamma_{j,1}\ge\dots\ge\gamma_{j,N}\ge\gamma_{j,N+1}=0$, and put $d_{j,i}=\gamma_{j,i}-\gamma_{j,i+1}$. Let
$$V=\sum_{i=1}^N\min\Bigl\{x_i\sum_j\nu_jd_{j,i},\ \sum_j\nu_ja_jd_{j,i}\Bigr\},\qquad W=\sum_j\nu_j\Bigl(1+a_j^2+\sum_{i=1}^N\gamma_{j,i}^2(x_i-x_{i-1})\Bigr).$$
Then $\liminf_{b\to\infty}b^{-1/4}\rho_{\rm rand}(b)\ge V/W$.

*Proof.* Let $B=b-1$ be so large that $\sqrt B\,x_N<B$ and $B^{-1/4}\gamma_{j,1}+B^{-1/2}a_j\le1$ for all $j$. Let $F_j$ be the distribution of $1+Y$, where $G_j(v)=P(Y>v)$ equals $B^{-1/4}\gamma_{j,i}+B^{-1/2}a_j$ on $[\sqrt Bx_{i-1},\sqrt Bx_i)$, equals $B^{-1/2}a_j$ on $[\sqrt Bx_N,B)$, and is $0$ from $B$ on. Then
$$\mathrm{OPT}(F_j)=1+\int_0^BG_j^2=1+a_j^2+\sum_i\gamma_{j,i}^2(x_i-x_{i-1})+O(B^{-1/4}),\qquad\mathbb E_{F_j}X_2\ge\sqrt B\,a_j .$$
$F_j$ has mass $B^{-1/4}d_{j,i}$ at $1+\sqrt Bx_i$. We count only these atoms. For any rule $q$, with $q_i=q(1+\sqrt Bx_i)$, which does not depend on $j$,
$$\sum_j\nu_j\,\mathrm{ALG}(q,F_j)\ge B^{1/4}\sum_i\Bigl[q_i\,x_i\sum_j\nu_jd_{j,i}+(1-q_i)\sum_j\nu_ja_jd_{j,i}\Bigr]\ge B^{1/4}V .$$
Since $\sum_j\nu_j\mathrm{OPT}(F_j)=W+O(B^{-1/4})$, some $j$ has $\mathrm{ALG}(q,F_j)/\mathrm{OPT}(F_j)\ge B^{1/4}\frac VW(1-o(1))$, where $o(1)$ does not depend on $q$. $\square$

The program contains integers for the data of Proposition 3 with $N=24$ and $J=8$. In exact arithmetic $V/W=0.36297\ldots>0.3629$. $\blacksquare$

## Verification

[`verify.py`](../code/randomized-oblivious-stopping/verify.py) (Python with mpmath, about a second) evaluates the certificate with exact fractions, encloses $\frac12\sqrt\kappa$ in interval arithmetic, compares Lemma 1 with numerical integration, checks the formulas for $\mathrm{ALG}$ and $\mathrm{OPT}$ exactly on random discrete distributions, and tests the bound of Theorem 1 on random step distributions.

## Scope and priority

The exact constant remains open. We do not claim that $\frac12\sqrt\kappa$ is optimal. The proof of Theorem 1 does not use that $G$ is nonincreasing, and numerically (floating point, not a proof) this costs a little: the optimal constant seems to be about $0.3636$. Nothing is claimed for $n\ge3$ or for small $b$. The statement for $\rho_{\rm rand}$ covers all rules that see only $X_1$, not only random thresholds.

The model and the threshold scale $\sqrt b$ are from Li and Wu [3, Theorem 4.1]. The deterministic constant and the constant for known $F$ are from [1], and the question is from [2]. Searches of arXiv, alphaXiv, Zenodo, GitHub and the web on 31 December 2026 found no earlier bound inside the interval $[\frac1{2\sqrt2},\frac12]$. The papers [1] and [2] appeared within the last week, so parallel work is likely.

## References

1. T. Yu, [Exact Tight Competitive Ratio for the Bounded-Cost Minimization Prophet Inequality](https://arxiv.org/abs/2612.41760), arXiv:2612.41760v1, 25 December 2026.
2. H. C. Jung, [Exact Deterministic Constants for Distribution-Oblivious Bounded-Cost Minimization Prophet Inequalities](https://doi.org/10.5281/zenodo.25827080), Zenodo 25827080, 31 December 2026.
3. H. Li, X. Wu, [Minimization Prophet Inequality with Bounded Costs](https://arxiv.org/abs/2609.06464), arXiv:2609.06464v1, 6 September 2026.
