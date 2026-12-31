# A sharper lower bound for Spearman's rho in ratio-type separable copulas

**PEAK Conjecture Lab · Noah Iyob (project owner) · 31 December 2026**
Research note, not peer-reviewed. Proofs, code and text were produced with Claude (Anthropic) under Noah Iyob's direction. Priority is provisional.

## Result

Let $\mathcal F_-$ be the class of copulas
$$C(u,v)=\frac{uv}{1+a(u)b(v)},\qquad(u,v)\in[0,1]^2,$$
with nonincreasing $a,b\in C^1([0,1])$, $a(1)=b(1)=0$ and $a(0)b(0)>0$. Let $\rho_*=\inf_{\mathcal F_-}\rho$, where $\rho(C)=12\iint C\,du\,dv-3$ is Spearman's rho. El Ktaibi, Portaluri and Sottocornola [1, Theorems 7.2 and 8.1] proved
$$-0.91390719<\rho_*<-0.75430690$$
and leave the sharp constant open [1, Section 9]. We raise the lower bound.

For $0<h<\sqrt2-1$ put $D(h)=1-2h-h^2>0$ and
$$\zeta(h)=\frac{h^2}{D(h)},\qquad G(h)=\frac{D(h)^{\sqrt2-1}}{\bigl(1+(\sqrt2-1)h\bigr)^{2\sqrt2}} .$$
As $h$ runs from $0$ to $\sqrt2-1$, $\zeta$ increases from $0$ to $\infty$ and $G$ decreases from $1$ to $0$.

**Theorem 1.** Let $C\in\mathcal F_-$ and $0<h<\sqrt2-1$. If $a(u)b(v)\ge\zeta(h)$, then $uv\le G(h)$. Equivalently, if $uv=G(h)$, then
$$C(u,v)\ge\frac{G(h)}{1+\zeta(h)} .$$

**Theorem 2 [computer-assisted].** $\rho_*>-0.8533$.

So $-0.8533<\rho_*<-0.7543$. The length of the interval drops from $0.160$ to $0.099$. The generators may be different; symmetry is not assumed.

The Fréchet–Hoeffding bound $C\ge u+v-1$ uses only that $C$ is a copula. Theorem 1 also uses the product form. For example, at $u=v=0.6$ it gives $C\ge0.2320$ instead of $0.2$, and it is positive for all $u,v>0$.

## Proof of Theorem 1

**Reduction.** By [1, Proposition 9.2 and its proof] every $C\in\mathcal F_-$ is a uniform limit of copulas $C_n\in\mathcal F_-$ with strictly decreasing polynomial generators and strictly positive density on $[0,1]^2$. Adding $\varepsilon(1-u)$ to $a$ and $\varepsilon(1-v)$ to $b$ with small $\varepsilon>0$ keeps the density positive, since it depends continuously on $(a,a',b,b')$. So we may also assume $a'<0$ and $b'<0$ on $[0,1]$. Theorem 1 passes to the limit in the following form. Suppose $a(u)b(v)\ge\zeta(h)$ and $u,v>0$, and let $h'<h$. Then $a_n(u)b_n(v)=uv/C_n(u,v)-1\ge\zeta(h')$ for large $n$, so $uv\le G(h')$, and $h'\to h$ gives the claim. The second form of the theorem follows from the first: if $uv=G(h)$ and $a(u)b(v)>\zeta(h)$, then $a(u)b(v)\ge\zeta(h'')$ for some $h''>h$, so $uv\le G(h'')<G(h)$, a contradiction. For $u=0$ or $v=0$ there is nothing to show.

**Lemma 1.** Let $a',b'<0$. Write $\varphi=-a/(ua')$ at $u$ and $\psi=-b/(vb')$ at $v$, for $0<u,v<1$, and $z=a(u)b(v)$. Then
$$\bigl((1+z)\varphi+z\bigr)\bigl((1+z)\psi+z\bigr)\ge z .$$

*Proof.* The density of $C$ is $P/(1+z)^3$ with $P=(1+z)\bigl(1+(a-ua')(b-vb')\bigr)-2uv\,a'b'\ge0$ [1, equation (5)]. Here $a-ua'=a(1+1/\varphi)$ and $-ua'=a/\varphi$, and likewise for $b$. So $\varphi\psi P=(1+z)\bigl(\varphi\psi+z(1+\varphi)(1+\psi)\bigr)-2z$, and this equals $\bigl((1+z)\varphi+z\bigr)\bigl((1+z)\psi+z\bigr)-z$. $\square$

Consequently, for $\alpha,\beta\ge0$, the inequality between arithmetic and geometric means gives
$$\alpha\varphi+\beta\psi\ge\frac{2\sqrt{\alpha\beta z}-(\alpha+\beta)z}{1+z}.\tag{1}$$

**The curve.** Fix $h$ and put $c=2+h$, $D=D(h)=1-hc$, and
$$Q(y)=(h+cy)^2-4y .$$
The zeros of $Q$ are $\bigl(\frac{1\pm\sqrt D}c\bigr)^2$. Let $y_m$ be the smaller one. So $Q>0$ on $[0,y_m)$. Define an even function $y(s)$, $s\in\mathbb R$, with $y(0)=y_m$ that decreases for $s>0$, by
$$s=\int_{y(s)}^{y_m}\frac{h+cy}{2\sqrt{Q(y)}}\,\frac{dy}y\qquad(s\ge0).$$
The integral converges at $y_m$, which is a simple zero of $Q$, and diverges at $0$. So $y$ is defined for all $s$ and tends to $0$ as $|s|\to\infty$. Put $w=\log y$. Then $w$ is $C^1$ and
$$w'(s)=-\operatorname{sgn}(s)\,\frac{2\sqrt{Q}}{h+cy},\qquad\sqrt{1-\tfrac14w'^2}=\frac{2\sqrt y}{h+cy}.\tag{2}$$
In particular $|w'|<2$. Let $\ell=\lim_{s\to\infty}\bigl(\frac{w(s)}2+s\bigr)$. The limit exists, because the derivative $1-\sqrt Q/(h+cy)$ is positive and is $O(y)$ as $y\to0$, and $y$ decays exponentially.

**Integration.** Let $a(u_0)b(v_0)\ge e^{2\ell}$. Put $x_0=\log a(u_0)$, so that $2\ell-x_0\le\log b(v_0)$. Consider
$$x(s)=x_0-\ell+\tfrac12w(s)+s,\qquad\eta(s)=\ell-x_0+\tfrac12w(s)-s .$$
Then $x$ increases from $-\infty$ to $x_0$, $\eta$ decreases from $2\ell-x_0$ to $-\infty$, and $x+\eta=w$. Since $a$ and $b$ are strictly decreasing with derivative $\neq0$, there are unique $u(s)>u_0$ and $v(s)>v_0$ with $a(u(s))=e^{x(s)}$ and $b(v(s))=e^{\eta(s)}$. By the definition of $\varphi$ and $\psi$, $\frac d{ds}\log\frac1{u(s)}=\varphi\,x'(s)$ and $\frac d{ds}\log\frac1{v(s)}=\psi\,\eta'(s)$. Here $u(s)\to1$ as $s\to-\infty$ and $v(s)\to1$ as $s\to\infty$. Apply (1) with $\alpha=x'=1+\frac12w'$, $\beta=-\eta'=1-\frac12w'$ and $z=y(s)$. Then $\alpha+\beta=2$, $\sqrt{\alpha\beta}=\sqrt{1-\frac14w'^2}$, and
$$\log\frac1{u_0v_0}\ge\int_{-\infty}^\infty(\alpha\varphi+\beta\psi)\,ds\ge\int_{-\infty}^\infty\frac{2\sqrt{y}\sqrt{1-\frac14w'^2}-2y}{1+y}\,ds=2\int_0^{y_m}\frac{2-h-cy}{(1+y)\sqrt{Q(y)}}\,dy=:\lambda(h).$$
The last step uses (2) and $ds=\frac{h+cy}{2y\sqrt Q}|dy|$.

**The integrals.** It remains to show $e^{2\ell}=\zeta(h)$ and $e^{-\lambda(h)}=G(h)$. Note $Q(y)=c^2y^2-2(2-hc)y+h^2$ with discriminant $\frac14\Delta=(2-hc)^2-h^2c^2=4D$.

*(i)* With $y=\frac{2-hc}{c^2}-\frac{2\sqrt D}{c^2}\cosh\theta$ one gets $\int_0^{y_m}\frac{dy}{\sqrt Q}=\frac1c\operatorname{arcosh}\frac{2-hc}{2\sqrt D}=-\frac1{2c}\log D$, because $\frac{2-hc}{2\sqrt D}=\frac12\bigl(\sqrt D+\frac1{\sqrt D}\bigr)$.

*(ii)* With $t=1/y$, $\int_\varepsilon^{y_m}\frac{h\,dy}{y\sqrt Q}=\operatorname{arcosh}\Bigl(\frac{h^2}{2\sqrt D}\bigl(\frac1\varepsilon-\frac{2-hc}{h^2}\bigr)\Bigr)=\log\frac{h^2}{\varepsilon\sqrt D}+o(1)$ as $\varepsilon\to0$.

*(iii)* With $t=1/(1+y)$ we have $t^2Q=8t^2-4(c+1)t+c^2$, with larger zero $\frac{c+1}4+\frac{\sqrt D}4$, which corresponds to $y_m$. So
$$\int_0^{y_m}\frac{dy}{(1+y)\sqrt Q}=\frac1{2\sqrt2}\operatorname{arcosh}\frac{1-h}{\sqrt D}=\frac1{2\sqrt2}\log\frac{1-h+\sqrt2\,h}{\sqrt D},$$
because $(1-h)^2-D=2h^2$.

By (i) and (ii),
$$2\ell=\log y_m+\int_0^{y_m}\Bigl(\frac{h+cy}{\sqrt Q}-1\Bigr)\frac{dy}y=\log\frac{h^2}{\sqrt D}-\frac12\log D=\log\zeta(h).$$
Since $\frac{2-h-cy}{1+y}=\frac4{1+y}-c$, (i) and (iii) give
$$\lambda(h)=\log D+2\sqrt2\,\log\frac{1+(\sqrt2-1)h}{\sqrt D}=-\log G(h).$$
Finally, $\zeta$ is increasing. The function $\log G=(\sqrt2-1)\log D-2\sqrt2\log\bigl(1+(\sqrt2-1)h\bigr)$ is decreasing, because both terms are. $\blacksquare$

The curve was found by maximizing the integral of (1) over all curves. The proof does not need its optimality.

## Proof of Theorem 2

For $0<p<1$ let $Z(p)=\zeta(h)$, where $h$ is the solution of $G(h)=p$. Theorem 1 and $C\ge u+v-1$ give, for $0<u,v<1$,
$$a(u)b(v)\le R(u,v):=\min\Bigl\{Z(uv),\ \frac{(1-u)(1-v)}{(u+v-1)_+}\Bigr\},$$
where the second term is $\infty$ if $u+v\le1$. Put $d(u)=R(u,u)$. For $z=a(u)b(v)$ and $z'=a(v)b(u)$ we have $z,z'\le R(u,v)$ and
$$zz'=a(u)b(u)\cdot a(v)b(v)\le M:=d(u)\,d(v).$$
This is the rank-one identity used in [1, Sections 6 and 7], now for the four points $(u,v),(v,u),(u,u),(v,v)$. Hence
$$C(u,v)+C(v,u)\ge uv\,\mu(M,R),\qquad\mu(M,R)=\min\Bigl\{\frac1{1+z}+\frac1{1+z'}:0\le z,z'\le R,\ zz'\le M\Bigr\}.$$

**Lemma 2.** $\mu(M,R)=\frac2{1+R}$ if $M\ge R^2$; $\mu(M,R)=\frac2{1+\sqrt M}$ if $1\le M<R^2$; and $\mu(M,R)=1+\frac{1-M}{1+M+R+M/R}$ if $M<\min\{1,R^2\}$.

*Proof.* The sum decreases in $z$ and in $z'$. If $M\ge R^2$, the minimum is at $z=z'=R$. Otherwise it is attained with $zz'=M$, where the sum equals $1+\frac{1-M}{1+M+z+z'}$. For $M\ge1$ it is smallest for the smallest $z+z'$, which is $2\sqrt M$. For $M<1$ it is smallest for the largest $z+z'$, which is $R+M/R$. $\square$

A copula is nondecreasing in each variable. So for every integer $N$
$$\iint C\,du\,dv\ge\frac1{N^2}\sum_{i,j=0}^{N-1}C\Bigl(\frac iN,\frac jN\Bigr)\ge\frac1{2N^2}\sum_{i,j=1}^{N-1}\frac{ij}{N^2}\,\mu\bigl(M_{ij},R_{ij}\bigr).$$
The program evaluates a lower bound of the right-hand side for $N=16000$ in integer arithmetic. It takes $Z$ from a table of rational $h$ with outward rounding, rounds every bound on $z$ up and every value of $\mu$ down, and uses $\mu\ge0$ where the bound for $R$ exceeds $2^{13}$. Where the bound for $d(i/N)$ or $d(j/N)$ exceeds $2^{13}$, it uses $\mu\ge\frac2{1+R}$. The result is $\rho(C)\ge-0.85321$ for every $C\in\mathcal F_-$. $\blacksquare$

## Verification

[`verify.py`](../code/copula-rho-lower-bound/verify.py) (Python with numpy, mpmath and sympy, less than a minute) checks the algebra of Lemma 1 symbolically, compares the closed forms of $\zeta$ and $G$ with numerical integration, tests Theorem 1 on the copula $H_1$ of [1] and Lemma 2 on random inputs, compares the entries of the sum for a small $N$ with a direct evaluation, and computes the certified sum.

## Scope and priority

The exact value of $\rho_*$ remains open, and the upper bound is unchanged. Numerical optimization over symmetric generators (floating point, not a proof) suggests about $-0.757$, so most of the remaining gap probably lies in the lower bound. A convex program for the smallest possible $C(u,u)$ agrees with Theorem 1 to about $10^{-3}$, which suggests that Theorem 1 cannot be improved on the diagonal. We do not prove this. In Theorem 2 only one pairing of points is used. With all rank-one conditions, the bound on $R$ alone leads numerically to about $-0.828$. A better result needs a different use of the density condition.

The class, the density formula, the reduction to positive densities and the idea of combining the rank-one identity with a pointwise lower bound are from [1]. New here are Theorem 1, the pairing in Theorem 2 and the constant. Searches of arXiv, alphaXiv, Zenodo, GitHub and the web on 31 December 2026 found no earlier improvement of the bounds in [1].

## References

1. F. El Ktaibi, A. Portaluri, N. Sottocornola, [Extremal Values for Spearman's ρ in Ratio-Type Separable Copulas](https://arxiv.org/abs/2612.12672), arXiv:2612.12672v2, 23 December 2026.
