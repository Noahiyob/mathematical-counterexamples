# The constant C₃ in the permanent bound of Gurvits–Samorodnitsky type, and a lower bound in odd dimensions

**PEAK Conjecture Lab · Noah Iyob (project owner) · 31 December 2026**
Research note, not peer-reviewed. Proofs, code and text were produced with Claude (Anthropic) under Noah Iyob's direction. Priority is provisional.

## Result

For a row-stochastic $n\times n$ matrix $A$ let $F(A)=\prod_{i,j}(1-a_{ij})^{1-a_{ij}}$ with $0^0=1$, and let $C_n=\sup_A \mathrm{per}A/F(A)$. Nguyen [1] proved $\mathrm{per}A\le2^{n/2}F(A)$, with equality only for even $n$. So $C_n=2^{n/2}$ for even $n$. He writes that "for odd $n\ge3$ the value is unknown" and that numerical optimization suggests $C_3\approx2.696$, attained at a matrix $xI+\frac{1-x}2(J_3-I)$ with $x\approx0.67$ [1, Section 11, Problem 3].

**Theorem 1 [computer-assisted].** Let
$$f(x)=\log\Bigl(x^3+\tfrac{(1-x)^3}4+\tfrac{3x(1-x)^2}4\Bigr)-3(1-x)\log(1-x)-3(1+x)\log\tfrac{1+x}2 .$$
Then $C_3=\max_{0\le x\le1}e^{f(x)}$. The maximum is attained at a unique $x^*=0.6699983088\ldots$, and
$$C_3=2.695771939180\ldots$$
A row-stochastic matrix attains $C_3$ if and only if it is a row permutation of $A^*=x^*I+\frac{1-x^*}2(J_3-I)$.

**Theorem 2.** For odd $n\ge3$ let
$$\kappa_n=\max_{0\le u\le1}(1-u)\,u^{-u}\Bigl(1-\frac u{n-1}\Bigr)^{-(n-1-u)} .$$
Then $C_n\ge2^{(n-1)/2}\kappa_n$. The numbers $\kappa_n$ increase to $\kappa=\max_{0\le u\le1}(1-u)u^{-u}e^u=1.36224\ldots$, and $2^{-n/2}C_n$ is nondecreasing over odd $n$ (this part is also in [3]), so $\lim_{n\text{ odd}}2^{-n/2}C_n\ge\kappa/\sqrt2=0.9632\ldots$. Moreover $C_n>2^{(n-3)/2}C_3$ for every odd $n\ge5$.

So the extremal matrix for $n=3$ is not the model for larger odd $n$: direct sums of $A^*$ with blocks $\frac12J_2$ are not optimal. The number $\kappa$ is the constant of [1, Theorem 1.7].

## Proof of Theorem 2

Let $0<u<1$. Let the rows $1,\dots,n-1$ of $A$ be those of $\frac12J_2\oplus\dots\oplus\frac12J_2$ with a zero last column, and let the last row be $(\frac u{n-1},\dots,\frac u{n-1},1-u)$. Only the last row has a nonzero entry in the last column. So $\mathrm{per}A=(1-u)\,2^{-(n-1)/2}$. Each of the first $n-1$ rows contributes $(\frac12)^{1/2}(\frac12)^{1/2}=\frac12$ to $F(A)$. The last row contributes $u^u(1-\frac u{n-1})^{n-1-u}$. The quotient is $2^{(n-1)/2}$ times the function in the definition of $\kappa_n$.

Put $g(N)=-(N-u)\log(1-\frac uN)$. Then $g'(N)=-\log(1-\frac uN)-\frac uN>0$ for $0<u<1$, and $g(N)\to u$. So the functions in the definition of $\kappa_n$ increase with $n$ to $(1-u)u^{-u}e^u$. The convergence is uniform by Dini's theorem. Hence $\kappa_n\uparrow\kappa$ (the maxima are interior, since the functions equal $1$ at $u=0$, vanish at $u=1$ and have derivative $+\infty$ at $0$).

If $A$ is row-stochastic of order $n$, then $A\oplus\frac12J_2$ has the quotient $2\,\mathrm{per}A/F(A)$. So $C_{n+2}\ge2C_n$, and $2^{-n/2}C_n$ is nondecreasing over odd $n$. It is at most $1$ by [1, Theorem 1.3], so it converges, and the limit is at least $\lim2^{-1/2}\kappa_n=\kappa/\sqrt2$.

For the last claim, $2\kappa_n\ge2\kappa_5>2.7022>C_3$ for odd $n\ge5$, with $u=0.2481$ for $\kappa_5$ (interval arithmetic) and Theorem 1. Therefore $C_n\ge2^{(n-3)/2}\cdot2\kappa_n>2^{(n-3)/2}C_3$. $\square$

For $n=5$ this gives $C_5\ge4\kappa_5=5.404416\ldots$, compared with $2C_3=5.39154\ldots$ and $2^{5/2}=5.65685\ldots$. Unrestricted numerical maximization for $n=5$ (floating point, random starts, not a proof) found nothing larger than $4\kappa_5$. We do not know whether $C_n=2^{(n-1)/2}\kappa_n$ for odd $n\ge5$. For $n=3$ this fails, since $2\kappa_3=2.6810\ldots<C_3$.

## Proof of Theorem 1

Write $\varphi(u)=-(1-u)\log(1-u)$ on $[0,1]$, $\varphi(1)=0$, and $L(A)=\log\mathrm{per}A+\sum_{i,j}\varphi(a_{ij})$, with $L=-\infty$ if $\mathrm{per}A=0$. We maximize $L$. Note $\varphi'(u)=1+\log(1-u)$ and $\varphi''(u)=-\frac1{1-u}\le-1$. So $\varphi$ is concave. Denote the rows by $a,b,c$, and let
$$k(a,b)=(a_2b_3+a_3b_2,\;a_1b_3+a_3b_1,\;a_1b_2+a_2b_1),\qquad \mathrm{per}A=\sum_jk_jc_j .$$

**1. Reduction by symmetry.** $L$ is invariant under permutations of rows and of columns. Move a largest entry of $A$ to position $(1,1)$ and then, if necessary, exchange columns 2 and 3. So we may assume $a_1\ge a_2\ge a_3$ and $b_j\le a_1$ for all $j$.

**2. An upper bound that does not contain $c$.** For real $s$ let $\psi(s)=\max_{0\le u\le1}(us+\varphi(u))$. The derivative in $u$ is $s+1+\log(1-u)$, so $\psi(s)=s+e^{-1-s}$ for $s\ge-1$ and $\psi(s)=0$ for $s\le-1$. As a maximum of nondecreasing affine functions, $\psi$ is convex and nondecreasing. Let $t>0$ and $\lambda\in\mathbb R$. From $\log p\le\log t+\frac pt-1$ and $\sum_jc_j=1$,
$$\log\mathrm{per}A+\sum_j\varphi(c_j)\le\log t-1+\lambda+\sum_j\Bigl(c_j\bigl(\tfrac{k_j}t-\lambda\bigr)+\varphi(c_j)\Bigr)\le\log t-1+\lambda+\sum_j\psi\bigl(\tfrac{k_j}t-\lambda\bigr).\tag{1}$$

**3. Vertices suffice.** Let $T,T'$ be triangles in the simplex of probability vectors, $a\in T$, $b\in T'$. Replace $\varphi(a_j)$ and $\varphi(b_j)$ by tangent lines at points of $(0,1)$. By concavity these are upper bounds. Together with (1) we get an upper bound for $L$ that is convex in $a$ for fixed $b$ and convex in $b$ for fixed $a$, because $k_j$ is affine in each of them and $\psi$ is convex. So its maximum over $T\times T'$ is attained at one of the 9 pairs of vertices. This gives a rigorous bound for every cell $T\times T'$ and every choice of $t,\lambda$ and tangent points.

**4. Branch and bound.** Start with $T=T'=$ the whole simplex. Discard cells on which a condition of step 1 fails everywhere. Discard cells whose bound is below $\theta=0.991684597179562$. Otherwise divide the larger triangle into four by its midpoints. All vertices are dyadic and exact in floating point. All other operations in the bound are rounded upward, and the values of log and exp from numpy are enlarged by a relative error of $10^{-14}$, far above their documented error of a few units in the last place. The parameters $t,\lambda$ come from a Newton iteration, whose accuracy does not matter for validity. Cells that lie completely in
$$W=\{|a-a^*|_\infty\le r,\;|b-b^*|_\infty\le r\},\quad r=10^{-5},$$
or in its image under the exchange of columns 2 and 3 are set aside. Here $a^*=(x^*,y^*,y^*)$, $b^*=(y^*,x^*,y^*)$ and $y^*=\frac{1-x^*}2$. The search ends after 78,343 cells. Hence $L(A)<\theta$ for all matrices as in step 1 with $(a,b)$ outside $W$ and its image. Since $\theta<f(0.6699983088)\le\max f$ by interval arithmetic, no such matrix is a maximizer. By symmetry it remains to treat $(a,b)\in W$.

**5. The critical point.** By interval arithmetic $f'$ changes sign from $+$ to $-$ in $(0.6699983088,0.6699983089)$. Let $x^*$ be a zero of $f'$ there, and $A^*$ as in the theorem, with rows $a^*,b^*,c^*=(y^*,y^*,x^*)$. Since $f(x)=L(xI+\frac{1-x}2(J_3-I))$ and all rows play the same role, and since in each row the derivatives at the two places off the diagonal agree (exchange the two other indices in rows and columns), $f'(x^*)=0$ says that in each row all three derivatives $\partial L/\partial a_{ij}$ agree. So $A^*$ is a critical point of $L$ on the row-stochastic matrices.

**6. The third row.** Let $(a,b)\in W$ and $g(c)=\log\langle k(a,b),c\rangle+\sum_j\varphi(c_j)$ on the simplex. Since $\varphi''\le-1$ and the logarithm is concave,
$$g(c)\le g(c^*)+\langle h,c-c^*\rangle-\tfrac12|c-c^*|^2,\qquad h=\nabla g(c^*).$$
Let $h^*$ be the same gradient for $(a^*,b^*)$. By step 5 it is a multiple of $(1,1,1)$, so $\langle h,c-c^*\rangle=\langle h-h^*,c-c^*\rangle$. For the maximizer $c'$ of $g$ we get $|c'-c^*|\le2|h-h^*|$, where $h-h^*=\frac{k(a,b)}{\langle k(a,b),c^*\rangle}-\frac{k(a^*,b^*)}{\langle k(a^*,b^*),c^*\rangle}$. Rational interval arithmetic gives $2|h-h^*|<\rho=\frac1{4000}$ on $W$. So the matrix with rows $a,b,c'$ lies in $U=\{A:|a_{ij}-a^*_{ij}|\le\rho\text{ for all }i,j\}$.

**7. Local concavity.** On $U$ the Hessian of $L$, restricted to the 6-dimensional space of matrices with row sums zero, is negative definite. Its entries are rational functions of the $a_{ij}$. They are enclosed in exact rational intervals over $U$. An exact elimination shows that the midpoint matrix is negative definite with a margin larger than the norm of the matrix of interval radii. So $L$ is strictly concave on the convex set of row-stochastic matrices in $U$, and $A^*$ is its unique maximizer there. Therefore $L(a,b,c)\le L(a,b,c')\le L(A^*)$ for $(a,b)\in W$, with equality only for $A=A^*$.

Steps 4 to 7 show that $L(A)\le L(A^*)=f(x^*)$ for all $A$, with equality only for the images of $A^*$ under permutations of rows and columns. These are the row permutations of $A^*$, because $PA^*P^{\mathsf T}=A^*$ for permutation matrices $P$. Finally, every $x\in[0,1]$ gives a row-stochastic matrix with $L=f(x)$. So $f(x)\le f(x^*)$, with equality only if $xI+\frac{1-x}2(J_3-I)$ is a row permutation of $A^*$, that is, for $x=x^*$. The enclosure of $e^{f(x^*)}$ is computed with interval arithmetic. $\blacksquare$

## Verification

[`verify.py`](../code/permanent-c3/verify.py) (Python with numpy and mpmath, a few seconds) carries out steps 4 to 7, the enclosures of $x^*$ and $C_3$, and checks the construction of Theorem 2 with exact permanents for $n=3,5,7,9$. It also contains tests of the method itself: the search must not finish if $W$ is not excluded or if the false threshold $0.98$ is used, and the cell bound is compared with 20,000 random matrices in random cells.

## Scope and priority

Theorem 1 settles the case $n=3$ of Problem 3 in [1]. Theorem 2 gives only a lower bound for odd $n\ge5$. The values $C_5,C_7,\dots$ remain open, and so does the limit of $2^{-n/2}C_n$ over odd $n$. Theorem 1 depends on a computer calculation. Theorem 2 depends on one only for the comparison with $C_3$.

The matrix $A^*$ and the numerical value $2.696$ are due to [1]. The bound $C_3\ge2.69577$ is stated in [2], which lists the exact value as open. Stone [3] proved that $2^{-n/2}C_n$ is nondecreasing over odd $n$ and converges to a limit smaller than $1$. He leaves $C_3$ and the limit open. So the limit lies in $[\kappa/\sqrt2,1)$. The sharp stability estimates of Wu and Peng [4] also bound $C_n$ away from $2^{n/2}$ for odd $n$. Searches of arXiv, alphaXiv, Zenodo, GitHub and the web on 31 December 2026 found no earlier proof of either theorem. This is not a claim of worldwide priority.

## References

1. T. Nguyen, [Random-order entropy bounds for permanents and two conjectures of Gurvits and Samorodnitsky](https://arxiv.org/abs/2612.40351), arXiv:2612.40351v1, 24 December 2026.
2. Jung, [The rho(m) row-factor bound for m ≤ 69/200 and for 11/25 ≤ m ≤ 1/2 and failure of the Orlicz form near m = 1/2](https://zenodo.org/records/25676856), Zenodo, 27 December 2026.
3. B. Stone, [The sharp stability exponent for the Gurvits–Samorodnitsky permanent bound](https://github.com/blakestone-x/math/tree/38c528c42115787e6fd062826f1f8ec56e66a4f3/Combinatorics/Nguyen-PermanentSharpStability-ExactOneFifthRate-UniformOddGap-20261229), GitHub, 29 December 2026.
4. P. Wu, Q. Peng, [Sharp stability laws for random-order permanent bounds](https://zenodo.org/records/25711440), Zenodo, 28 December 2026.
