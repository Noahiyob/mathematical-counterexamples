# Speed-robust scheduling of sand for total completion time: the optimal factor up to 0.00012

**PEAK Conjecture Lab · Noah Iyob (project owner) · 31 December 2026**
Research note, not peer-reviewed. Proofs, code and text were produced with Claude (Anthropic) under Noah Iyob's direction. Priority is provisional.

## Result

Sand of total volume one is divided into $M$ bags with volumes $b_1,\dots,b_M\ge0$. Then the number $m\in\{1,\dots,M\}$ of available identical machines is revealed, and every bag is assigned to one of them. If $y_1,\dots,y_m$ are the resulting loads, the total completion time divided by its optimum without bags is
$$R(m)=m\sum_{i=1}^m y_i^2$$
[1, Section 2]. An algorithm is $\rho$-robust if $R(m)\le\rho$ for all $M$ and $m$. Let $\rho_{\rm sand}$ be the infimum of all such $\rho$. Buchem, Megow and Weber [1, Theorems 1 and 2] proved $\frac{31}{30}\le\rho_{\rm sand}\le\frac{28}{27}$, that is, $1.03333\ldots\le\rho_{\rm sand}\le1.03703\ldots$, and point out the remaining gap of $1/270$.

Let $e_0,e_1,\dots$ be defined by $e_0=1$ and $\bigl(\sum_ne_nz^n\bigr)^2=\sum_n(n+1)!\,z^n$ (so $1,1,\frac52,\frac{19}2,\frac{379}8,\dots$), and let
$$y(t)=\frac1{\sqrt2}\sum_{n\ge0}\frac{e_n}{n!}\Bigl(\frac t2\Bigr)^n\qquad(0\le t\le1).$$
Let $a\in(0,1)$ be the solution of $\int_0^ay^2\,dt+(1-a)\,y(a)^2=1$, and
$$\bar\rho=\Bigl(\int_0^1\min\{y(t),y(a)\}\,dt\Bigr)^{-2}.$$

**Theorem 1.** For every $M$, the bag volumes $b_i=\sqrt{\bar\rho}\int_{(i-1)/M}^{i/M}\min\{y(t),y(a)\}\,dt$ admit assignments with $R(m)\le\bar\rho$ for all $m\le M$. Here $a=0.7603618413\ldots$ and
$$\bar\rho=1.0343650924\ldots$$

**Theorem 2 [computer-assisted].** No algorithm, deterministic or randomized against an oblivious adversary, is better than $1.03425$-robust. This already holds for $M=80$ bags.

So $1.03425<\rho_{\rm sand}\le1.0343651$. The gap is less than $0.00012$, compared with $0.0037$ before.

The function $y$ is a square root under convolution: $\int_0^sy(t)\,y(s-t)\,dt=\frac s{2-s}$. This makes $R(m)$ equal in the limit $M\to\infty$ for all $m/M\in[1-\frac a2,1]$. The profile cannot follow $y$ up to $t=1$, because the condition for $m=M$ fixes $\int_0^1x^2$. It is therefore cut off at the height $y(a)$. This can only decrease the convolution.

## Proof of Theorem 1

**The function $y$.** The sequence $A_n=(n+1)!$ is positive, $A_0=1$, and $A_{n+1}/A_n=n+2$ is increasing. By a theorem of Kaluza [2], $\sum A_nz^n=1/(1-K(z))$ with a formal power series $K$ with nonnegative coefficients and $K(0)=0$. Hence $\sum e_nz^n=(1-K(z))^{-1/2}$ has nonnegative coefficients, because the binomial series of $(1-w)^{-1/2}$ has positive coefficients. From $2e_0e_n\le A_n$ we get $e_n\le\frac12(n+1)!$ for $n\ge1$. So the series for $y$ converges for $|t|<2$. The function $y$ is nonnegative and increasing on $[0,1]$, since $e_1=1>0$. Because $\int_0^s\frac{t^i}{i!}\frac{(s-t)^j}{j!}\,dt=\frac{s^{i+j+1}}{(i+j+1)!}$, for $0\le s\le1$
$$\int_0^sy(t)\,y(s-t)\,dt=\frac12\sum_{n\ge0}\frac{s^{n+1}}{2^n\,(n+1)!}\sum_{i+j=n}e_ie_j=\frac12\sum_{n\ge0}\frac{s^{n+1}}{2^n}=\frac s{2-s}.\tag{1}$$

**The number $a$.** Let $F(a)=\int_0^ay^2+(1-a)y(a)^2$. Then $F(0)=y(0)^2=\frac12$ and $F'(a)=2(1-a)\,y(a)\,y'(a)>0$ on $[0,1)$. Exact rational bounds show $F(\frac12)<1<F(\frac9{10})$. So $a$ exists and is unique.

**The profile.** Put $\eta(t)=\min\{y(t),y(a)\}$ and $x=\sqrt{\bar\rho}\,\eta$ on $[0,1]$. By the definitions of $a$ and $\bar\rho$,
$$\int_0^1x\,dt=1,\qquad\int_0^1x^2\,dt=\bar\rho\,F(a)=\bar\rho .\tag{2}$$
Since $0\le\eta\le y$, equation (1) gives for $0\le s\le1$
$$\int_0^sx(t)\,x(s-t)\,dt\le\bar\rho\,\frac s{2-s}.\tag{3}$$

**At least $M/2$ machines.** Let $b_i=\int_{I_i}x$ with $I_i=[\frac{i-1}M,\frac iM]$. They sum to one. Let $\frac M2\le m\le M$, $k=M-m$ and $s=\frac{2k}M\in[0,1]$. Put bags $i$ and $2k+1-i$ on one machine for $1\le i\le k$, and each of the other $M-2k$ bags on a machine of its own. This uses $m$ machines. For $1\le i\le k$, the number $M(b_i+b_{2k+1-i})$ is the average of $x(t)+x(s-t)$ over $t\in I_i$, and $Mb_i$ is the average of $x$ over $I_i$. By Jensen's inequality, and since $t\mapsto x(t)+x(s-t)$ is symmetric about $\frac s2$,
$$R(m)\le\frac mM\Bigl[\int_0^{s/2}\bigl(x(t)+x(s-t)\bigr)^2dt+\int_s^1x^2\,dt\Bigr]
=\Bigl(1-\frac s2\Bigr)\Bigl[\int_0^1x^2\,dt+\int_0^sx(t)\,x(s-t)\,dt\Bigr].\tag{4}$$
By (2) and (3) the right-hand side is at most $\frac{2-s}2\,\bar\rho\,\bigl(1+\frac s{2-s}\bigr)=\bar\rho$.

**Fewer than $M/2$ machines.** This step is from [1]. If $m<\frac M2$, let $h$ be a power of two with $\frac M2<hm\le M$. Assign the bags to $hm$ virtual machines as above and merge groups of $h$ of them. By Cauchy–Schwarz, $R(m)\le R(hm)\le\bar\rho$.

The numerical values follow from an enclosure in exact rational arithmetic. There $a$ is bracketed by bisection, using that $F$ is increasing, and the tail of the series is bounded with $e_n\le(n+1)!$. The quantity $\int_0^1\min\{y,y(a)\}$ increases with $a$. $\blacksquare$

## Proof of Theorem 2

**Lemma 1.** Let $\frac M2\le m\le M$ and $k=M-m$. (a) If an assignment of $M$ bags to $m$ machines leaves a machine empty, then there is an assignment without empty machines whose sum of squared loads is not larger. (b) If no machine is empty, then at least $M-2k=2m-M$ machines receive exactly one bag.

*Proof.* (a) If a machine is empty, the other $m-1<M$ machines hold all $M$ bags, so one of them has at least two. Let its load be $Y$, and move one of its bags, of volume $v\le Y$, to the empty machine. The sum of squared loads changes by $v^2+(Y-v)^2-Y^2=-2v(Y-v)\le0$, and the number of empty machines decreases by one. Repeat this. Bags of volume zero count as bags here. (b) If exactly $u$ machines receive one bag, the others receive at least two. So $M\ge u+2(m-u)$, that is, $u\ge2m-M$. $\square$

**Lemma 2.** Let $0\le b_1\le\dots\le b_M$ with sum one, and let $m,k$ be as in Lemma 1. Let $c_1,\dots,c_M\ge0$, and if $k\ge1$ let $\ell=\frac1k\sum_{j\le2k}c_j$ and assume $\ell\ge c_j$ for all $j>2k$. Then for every assignment
$$R(m)\ge m\Bigl[\sum_{j\le2k}2\ell\,b_j+\sum_{j>2k}2c_j\,b_j-k\ell^2-\sum_{j>2k}c_j^2\Bigr].$$

*Proof.* By Lemma 1(a) we may assume that no machine is empty. Let $k\ge1$. By Lemma 1(b) we can choose a set $T$ of exactly $M-2k$ machines with one bag each. Let $Y$ be the total load on $T$. The other $m-(M-2k)=k$ machines have total load $1-Y$. By Cauchy–Schwarz their squared loads sum to at least $\frac{(1-Y)^2}k\ge2\ell(1-Y)-k\ell^2$. So
$$\sum_iy_i^2\ge2\ell-k\ell^2+\sum_{i\in T}(y_i^2-2\ell y_i).$$
Let $g(v)=\bigl(\max\{\ell-v,0\}\bigr)^2-\ell^2$. Then $v^2-2\ell v=(\ell-v)^2-\ell^2\ge g(v)$, and $g$ is nonincreasing. The loads on $T$ are the volumes of $M-2k$ different bags. So $\sum_{i\in T}g(y_i)\ge\sum_{j>2k}g(b_j)$, because the bags $j>2k$ are the $M-2k$ largest ones. For $0\le c\le\ell$ and $v\ge0$ we have $g(v)\ge2(\ell-c)(\ell-v)-(\ell-c)^2-\ell^2$. For $v\le\ell$ this is $\bigl((\ell-v)-(\ell-c)\bigr)^2\ge0$, and for $v>\ell$ the first term on the right is not positive. The right-hand side equals $-c^2-2(\ell-c)v$. Together with $\sum_jb_j=1$,
$$\sum_iy_i^2\ge\sum_j2\ell\,b_j-k\ell^2-\sum_{j>2k}\bigl(c_j^2+2(\ell-c_j)b_j\bigr),$$
which is the assertion. For $k=0$ there are as many machines as bags, so every machine has exactly one bag, and $\sum_iy_i^2=\sum_jb_j^2\ge\sum_j(2c_jb_j-c_j^2)$. $\square$

**The certificate.** Let $M=80$. The program contains rational numbers $c_1\le\dots\le c_{80}$ and probabilities $p_m$, $50\le m\le80$, that satisfy the assumptions of Lemma 2. Multiply the inequality of Lemma 2 by $p_m$ and add. This gives $\sum_mp_mR(m)\ge\sum_jB_jb_j-D$ with explicit rational $B_j$ and $D$, for all volumes and all assignments. Since $b_j\ge0$ and $\sum_jb_j=1$, the right-hand side is at least $\min_jB_j-D$. In exact arithmetic this is $1.0342509\ldots>1.03425$. So for every choice of the bags some $m$ has $R(m)>1.03425$. If the bags are chosen at random, independently of $m$, the same average over $p$ bounds $\sum_mp_m\,\mathbb E R(m)$ from below, so $\mathbb E R(m)>1.03425$ for some $m$. This is Yao's principle, as in [1]. $\blacksquare$

## Verification

[`verify.py`](../code/speed-robust-sand/verify.py) (Python with mpmath, a few seconds) checks the certificate and the enclosure of $\bar\rho$ with exact fractions. As tests it compares Lemmas 1 and 2 with an exhaustive search over all assignments for 4 to 7 bags, evaluates the bags of Theorem 1 in floating point for all $M\le40$ and $M=100,201$, and confirms that a changed certificate and the threshold $1.0343$ are rejected.

## Scope and priority

The exact value of $\rho_{\rm sand}$ remains open. We do not claim that $\bar\rho$ is optimal. Numerical optimization over the bag volumes, restricted to the assignments used in Theorem 1 (floating point, not a proof), gives $1.034351$ for $M=80$ and suggests a limit slightly below $\bar\rho$, by less than $10^{-6}$. The relaxation in Lemma 2 replaces the loads of all machines with two or more bags by their average. Numerically its own limit is about $1.03426$. So a better lower bound needs a finer argument.

The model, the pairing of small bags, the merging step and the use of Cauchy–Schwarz with Yao's principle for the lower bound are from [1]. New here are the reformulation of (4) as a convolution, the profile $y$ and the two constants. Nothing is claimed for bricks, rocks or general speeds. Searches of arXiv, alphaXiv, Zenodo, GitHub and the web on 31 December 2026 found no earlier improvement of the bounds in [1].

## References

1. M. Buchem, N. Megow, M. Weber, [Speed-Robust Scheduling for Total Completion Time](https://arxiv.org/abs/2611.20795), arXiv:2611.20795v1, 16 November 2026.
2. T. Kaluza, Über die Koeffizienten reziproker Potenzreihen, Mathematische Zeitschrift 28 (1928), 161–170.
