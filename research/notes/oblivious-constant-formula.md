# Randomized distribution-oblivious stopping with two i.i.d. costs: a variational formula for the constant

**PEAK Conjecture Lab · Noah Iyob (project owner) · 31 December 2026**
Research note, not peer-reviewed. Proofs, code and text were produced with Claude (Anthropic) under Noah Iyob's direction. Priority is provisional.

## Result

Let $X_1,X_2$ be independent with the same distribution $F$ on $[1,b]$. A player who knows $b$ but not $F$ sees $X_1$ and stops with probability $q(X_1)$, where $q:[1,b]\to[0,1]$ is Borel measurable; otherwise the player pays $X_2$. Put $\mathrm{ALG}(q,F)=\mathbb E[q(X_1)X_1+(1-q(X_1))X_2]$, $\mathrm{OPT}(F)=\mathbb E\min\{X_1,X_2\}$ and
$$\rho_{\rm rand}(b)=\inf_q\sup_F\frac{\mathrm{ALG}(q,F)}{\mathrm{OPT}(F)} .$$
Jung [2, Section 3] asks for the limit of $b^{-1/4}\rho_{\rm rand}(b)$. For deterministic thresholds the limit is $\frac12$, and for a player who knows $F$ it is $\frac1{2\sqrt2}=0.3535\ldots$ [1, Theorem 1.1]. An earlier note [4] showed that all limit points for randomized rules lie in $(0.3629,0.36454)$. Here we show that the limit exists, characterize it by a variational problem and compute it to within $7\cdot10^{-5}$.

Let $H$ be the space of absolutely continuous $u:[0,\infty)\to\mathbb R$ with $u(0)=0$ and $\|u\|^2=\int_0^\infty u'^2<\infty$. For Borel measurable $M:(0,\infty)\to[0,1]$ and $a\ge0$ let
$$c_a(x)=xM(x)+a(1-M(x)),\qquad E(M,a)=\inf\{\|u\|^2:u\in H,\ u\ge c_a\text{ on }(0,\infty)\},$$
$$\kappa(M)=\sup_{a\ge0}\frac{E(M,a)}{1+a^2},\qquad\kappa_*=\inf_M\kappa(M).$$
So $E(M,a)$ is the energy of a string over the obstacle $c_a$.

**Theorem 1.** $\displaystyle\lim_{b\to\infty}b^{-1/4}\rho_{\rm rand}(b)=\tfrac12\sqrt{\kappa_*}.$

**Theorem 2 [computer-assisted].** $0.36359<\frac12\sqrt{\kappa_*}<0.36366.$

Here $M(x)$ is the probability of stopping at cost about $x\sqrt b$, and $a\sqrt b$ is about the mean cost under $F$.

## Proof of Theorem 1, upper bound

We use $|u(x)|\le\sqrt x\,\|u\|$ for $u\in H$. Hence $\{u\in H:u\ge c_a\}$ is closed and convex, and the infimum $E(M,a)$ is attained if it is finite.

**Lemma 1 (truncation).** Let $\kappa(M)<\infty$. For $X\ge1$ let $M_X$ be $1$ on $(0,\frac1X)$, $M$ on $[\frac1X,X]$ and $0$ on $(X,\infty)$. Then $\limsup_{X\to\infty}\kappa(M_X)\le\kappa(M)$.

*Proof.* Let $K=\kappa(M)$. For $a=0$ we get $xM(x)\le\sqrt{Kx}$, so $M(x)\le\sqrt{K/x}$. From $a(1-M(x))\le c_a(x)\le\sqrt{Kx(1+a^2)}$ and $a\to\infty$ we get $1-M(x)\le\sqrt{Kx}$. Let $c_{a,X}$ be the function $c_a$ for $M_X$. For $x>X$, $c_{a,X}(x)-c_a(x)=(a-x)M(x)\le a\sqrt{K/X}$. For $x<\frac1X$, $c_{a,X}(x)-c_a(x)=(x-a)(1-M(x))\le x\sqrt{K/X}$. So $c_{a,X}\le c_a+g$ with $g(x)=\sqrt{K/X}\,(1+a)\min\{x,1\}$, and $\|g\|=\sqrt{K/X}(1+a)\le\sqrt{2K/X}\sqrt{1+a^2}$. Adding $g$ to the minimizer for $c_a$ gives $\sqrt{E(M_X,a)}\le\sqrt{E(M,a)}+\|g\|$, hence $\sqrt{\kappa(M_X)}\le\sqrt{K}+\sqrt{2K/X}$. $\square$

**Proposition 2.** Let $X\ge1$, and let $M$ be $1$ on $(0,\frac1X)$ and $0$ on $(X,\infty)$, with $\kappa(M)<\infty$. Then $\limsup_{b\to\infty}b^{-1/4}\rho_{\rm rand}(b)\le\frac12\sqrt{\kappa(M)}$.

*Proof.* Let $B=b-1$ and use $q(1+\sqrt B\,x)=M(x)$ for $x>0$ and $q(1)=1$. Write $X_1=1+V$, $\xi=V/\sqrt B$, $T=\mathbb EV$, $\tau=T/\sqrt B$ and $G(v)=P(V>v)$. Then $\mathrm{OPT}=1+I$ with $I=\int_0^BG^2dv$, and
$$\mathrm{ALG}-1=\mathbb E\bigl[q(X_1)V+(1-q(X_1))T\bigr]=\sqrt B\;\mathbb E\bigl[c_\tau(\xi)\mathbf 1_{\xi>0}\bigr].$$
Let $u$ be the minimizer for $E(M,\tau)$. Since $c_\tau=\tau$ on $(X,\infty)$ and $u$ is continuous, $u(X)\ge\tau$. So $x\mapsto u(\min\{x,X\})$ is also admissible, and by minimality $u'=0$ on $(X,\infty)$. Therefore, by Fubini and Cauchy–Schwarz,
$$\mathrm{ALG}-1\le\sqrt B\,\mathbb Eu(\xi)=\sqrt B\int_0^Xu'(x)\,G(\sqrt B\,x)\,dx\le\sqrt B\,\|u\|\Bigl(\frac{I_1}{\sqrt B}\Bigr)^{1/2}\le B^{1/4}\sqrt{\kappa(M)}\sqrt{I_1(1+\tau^2)},$$
where $I_1=\int_0^{\sqrt BX}G^2dv$. Let $I_2=I-I_1$. Cauchy–Schwarz on $[0,\sqrt BX]$ and on $[\sqrt BX,B]$ gives $\tau\le\varepsilon\sqrt{I_1}+\sqrt{I_2}$ with $\varepsilon=X^{1/2}B^{-1/4}$. By the triangle inequality in $\mathbb R^2$, $\sqrt{1+\tau^2}\le\sqrt{1+I_2}+\varepsilon\sqrt{I_1}$, so $\sqrt{I_1(1+\tau^2)}\le\sqrt{I_1(1+I_2)}+\varepsilon I_1\le(\frac12+\varepsilon)(1+I)$. Hence $\mathrm{ALG}\le\bigl(1+(\frac12+\varepsilon)\sqrt{\kappa(M)}\,B^{1/4}\bigr)\mathrm{OPT}$ for every $F$. $\square$

Lemma 1 and Proposition 2 give $\limsup b^{-1/4}\rho_{\rm rand}(b)\le\frac12\sqrt{\kappa(M)}$ for every $M$ with $\kappa(M)<\infty$. Such $M$ exist, for example the indicator function of $(0,1)$: there $u(x)=(1+a)\min\{x,1\}$ is admissible, so $\kappa(M)\le2$.

## Proof of Theorem 1, lower bound

Let $\mathcal D$ be the set of continuous $d\ge0$ with compact support in $(0,\infty)$. Put $\langle c,d\rangle=\int cd\,dx$ and $Q(d)=\iint\min(x,y)d(x)d(y)\,dx\,dy$. The function $U_d(x)=\int\min(x,y)d(y)dy$ lies in $H$, and $\langle u,d\rangle=\int u'U_d'\,dx$ for $u\in H$. So $Q(d)=\|U_d\|^2$ and $\max_{\|u\|\le m}\langle u,d\rangle=m\sqrt{Q(d)}$. For $R>0$ let
$$f_{a,d}(M)=\langle c_a,d\rangle-R\bigl(1+a^2+Q(d)\bigr).$$

**Lemma 3.** If $R<\frac12\sqrt{\kappa_*}$, then for every Borel measurable $M:(0,\infty)\to[0,1]$ there are $a\ge0$ and $d\in\mathcal D$ with $f_{a,d}(M)>0$.

*Proof.* Assume $f_{a,d}(M)\le0$ for all $a\ge0$, $d\in\mathcal D$. Replacing $d$ by $\lambda d$ and optimizing over $\lambda>0$ gives $\langle c_a,d\rangle\le m_a\sqrt{Q(d)}$ with $m_a=2R\sqrt{1+a^2}$. Fix $a$. The ball $\{u\in H:\|u\|\le m_a\}$ is weakly compact. For $d\in\mathcal D$ let $A_d$ be the set of $u$ in it with $\langle u-c_a,d\rangle\ge0$. It is weakly closed. Finitely many of these sets have a common point: otherwise the compact convex set of vectors $(\langle u-c_a,d_i\rangle)_{i\le n}$ would be disjoint from $[0,\infty)^n$, and separation would give $\lambda\in[0,\infty)^n\setminus\{0\}$ with $\langle u-c_a,\sum\lambda_id_i\rangle<0$ for all $u$ in the ball. This contradicts $\max_u\langle u,d\rangle=m_a\sqrt{Q(d)}\ge\langle c_a,d\rangle$ for $d=\sum\lambda_id_i$. So some $u_a$ lies in all $A_d$, that is, $\|u_a\|\le m_a$ and $u_a\ge c_a$ almost everywhere.

Let $N$ be a Borel null set such that $u_a\ge c_a$ off $N$ for all rational $a\ge0$; it exists, since every null set is contained in a Borel null set. Put $\tilde M=M$ off $N$ and $\tilde M(x)=\limsup_{y\to x,\,y\notin N}M(y)$ for $x\in N$. The complement of $N$ is dense, so this is well defined, and the limit superior is an upper semicontinuous function of $x$. So $\tilde M$ is Borel measurable with values in $[0,1]$. Let $\tilde c_a$ be the function $c_a$ for $\tilde M$. For $x\in N$ choose $x_n\to x$ with $x_n\notin N$ and $M(x_n)\to\tilde M(x)$. Then $c_a(x_n)\to\tilde c_a(x)$, and by continuity of $u_a$ we get $u_a\ge\tilde c_a$ everywhere for rational $a$. For real $a$, take rational $a_n\to a$ and a weak limit of a subsequence of $u_{a_n}$. Weak convergence in $H$ implies pointwise convergence, so $E(\tilde M,a)\le m_a^2$. Hence $\kappa(\tilde M)\le4R^2<\kappa_*$, a contradiction. $\square$

Let $R<\frac12\sqrt{\kappa_*}$. The set $\mathcal M$ of classes of measurable functions with values in $[0,1]$ is weak-* compact and convex in $L^\infty(0,\infty)$, and each $f_{a,d}$ is well defined, affine and weak-* continuous on it. Every class contains a Borel function with values in $[0,1]$. So by Lemma 3 the open sets $\{f_{a,d}>0\}$ cover $\mathcal M$, so finitely many pairs $(a_j,d_j)$, $j\le J$, suffice. The compact convex set $\{(f_{a_j,d_j}(M))_j:M\in\mathcal M\}$ does not meet $(-\infty,0]^J$. Separation gives $\nu\in[0,\infty)^J$ and $\eta>0$ with $\sum_j\nu_jf_{a_j,d_j}(M)\ge\eta$ for all $M\in\mathcal M$.

For large $B=b-1$ let $F_j$ be the distribution of $1+V$, where $V/\sqrt B$ has density $B^{-1/4}d_j$ on $(0,\sqrt B)$, $V=B$ has probability $a_jB^{-1/2}$, and the remaining mass is at $V=0$. Then $\mathbb EV\ge a_j\sqrt B$, and
$$\mathrm{OPT}(F_j)=1+\mathbb E\min\{V,V'\}=1+Q(d_j)+a_j^2+2a_jB^{-1/4}\int xd_j\,dx .$$
For any rule $q$ put $M(x)=q(1+\sqrt B\,x)$ for $x\le\sqrt B$ and $M(x)=0$ otherwise. Counting only the part with a density, $\mathrm{ALG}(q,F_j)\ge B^{1/4}\langle c_{a_j},d_j\rangle$. So
$$\sum_j\nu_j\bigl(\mathrm{ALG}(q,F_j)-RB^{1/4}\mathrm{OPT}(F_j)\bigr)\ge B^{1/4}\eta-O(1),$$
where $O(1)$ does not depend on $q$. For large $b$ this is positive, so $\sup_F\mathrm{ALG}/\mathrm{OPT}>RB^{1/4}$ for every $q$. Thus $\liminf b^{-1/4}\rho_{\rm rand}(b)\ge R$. $\blacksquare$

## Proof of Theorem 2

**Proposition 4 [4, Proposition 3].** Let $x_1,\dots,x_N>0$ be distinct, and for $j\le J$ let $\nu_j>0$, $a_j>0$, $d_{j,i}\ge0$. Then $\frac12\sqrt{\kappa_*}\ge V/W$ with
$$V=\sum_i\min\Bigl\{x_i\sum_j\nu_jd_{j,i},\ \sum_j\nu_ja_jd_{j,i}\Bigr\},\qquad W=\sum_j\nu_j\Bigl(1+a_j^2+\sum_{i,l}\min(x_i,x_l)d_{j,i}d_{j,l}\Bigr).$$

*Proof.* Let $M$ satisfy $\kappa(M)<\infty$, let $u_j$ be the minimizer for $E(M,a_j)$, $w_j=1+a_j^2$ and $q_j=\sum_{i,l}\min(x_i,x_l)d_{j,i}d_{j,l}$. As above, $\sum_id_{j,i}c_{a_j}(x_i)\le\sum_id_{j,i}u_j(x_i)\le\|u_j\|\sqrt{q_j}\le\sqrt{\kappa(M)}\sqrt{w_jq_j}\le\frac12\sqrt{\kappa(M)}(w_j+q_j)$. Multiply by $\nu_j$ and add. The left side becomes $\sum_i\bigl[M(x_i)x_i\sum_j\nu_jd_{j,i}+(1-M(x_i))\sum_j\nu_ja_jd_{j,i}\bigr]\ge V$. $\square$

The program contains data with $N=51$ and $J=48$. In exact arithmetic $V/W=0.363599\ldots$

**Proposition 5.** Let $M$ be continuous, nonincreasing and piecewise linear, with $M=1$ on $(0,x_0]$ and $M=0$ on $[x_n,\infty)$. For $w=(s,a)\in[0,\infty)^2$ let $c_w=sxM+a(1-M)$. Let $w_0=(1,0),w_1,\dots,w_m=(0,1)$ divide the segment from $(1,0)$ to $(0,1)$, and let $u_i\in H$ with $u_i\ge c_{w_i}$. If $\kappa>0$ satisfies $\int u_i'u_l'\,dx\le\kappa\,w_i\cdot w_l$ for all $i$ and $l\in\{i,i+1\}$, then $\kappa(M)\le\kappa$.

*Proof.* Let $a\ge0$. The vector $(1,a)$ is a positive multiple of some $(1-\lambda)w_i+\lambda w_{i+1}$. By homogeneity we may replace $(1,a)$ by this vector $w$. The function $u=(1-\lambda)u_i+\lambda u_{i+1}$ satisfies $u\ge c_w$, and expanding both squares gives $\|u\|^2\le\kappa|w|^2$, since $(1-\lambda)^2$, $2\lambda(1-\lambda)$ and $\lambda^2$ are nonnegative. $\square$

The program contains a function $M$ with rational data, refines its nodes and uses $m=128$. On a cell of length $h$ where $M$ has slope $M'\le0$, $c_w$ is a concave parabola with second derivative $2sM'$, so it exceeds its chord by at most $\frac14s|M'|h^2$. The node values of $c_{w_i}$ are raised accordingly. The polygon $u_i$ is the least concave majorant of the raised values and of $(0,0)$, continued by a constant, with slopes rounded up. Let $\kappa$ be the largest of the quotients $\int u_i'u_l'\,dx/(w_i\cdot w_l)$ in Proposition 5. In exact arithmetic $\frac12\sqrt\kappa=0.363654\ldots<0.36366$. $\blacksquare$

## Verification

[`verify.py`](../code/oblivious-constant-formula/verify.py) (Python standard library, a few seconds) checks both certificates in exact arithmetic. It also checks at the cell midpoints that each $u_i$ lies above the obstacle, checks that the certificate does not reach $0.3636$, compares the obstacle problem on small instances with the dual maximization over all supports, and tests the cost formula on random distributions.

## Scope and priority

We have no closed form for $\kappa_*$. Numerical optimization (floating point, not a proof) gives $\frac12\sqrt{\kappa_*}\approx0.36362$. The numerical optimizer $M$ decreases from near $1$ at $x\approx0.5$ to near $0$ at $x\approx2$ and satisfies $M(1/x)=1-M(x)$. The error bounds in the proof depend on the chosen $M$, so nothing is claimed about the size of $b$ needed. Nothing is claimed for $n\ge3$.

The model is from Li and Wu [3], the constants for deterministic thresholds and for known $F$ are from [1], and the question is from [2]. That the maximum of $2\langle c,d\rangle-Q(d)$ over $d\ge0$ is an obstacle problem for the Brownian covariance kernel $\min(x,y)$ is classical. Searches of arXiv, alphaXiv, Zenodo, GitHub and the web on 31 December 2026 found no earlier determination of the limit.

## References

1. T. Yu, [Exact Tight Competitive Ratio for the Bounded-Cost Minimization Prophet Inequality](https://arxiv.org/abs/2612.41760), arXiv:2612.41760v1, 25 December 2026.
2. H. C. Jung, [Exact Deterministic Constants for Distribution-Oblivious Bounded-Cost Minimization Prophet Inequalities](https://doi.org/10.5281/zenodo.25827080), Zenodo 25827080, 31 December 2026.
3. H. Li, X. Wu, [Minimization Prophet Inequality with Bounded Costs](https://arxiv.org/abs/2609.06464), arXiv:2609.06464v1, 6 September 2026.
4. PEAK Conjecture Lab, [Randomized distribution-oblivious stopping with two i.i.d. costs](randomized-oblivious-stopping.md), note 018, 31 December 2026.
