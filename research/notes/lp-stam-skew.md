# The finite free $\ell^p$ Stam inequality for oppositely skewed polynomials

**PEAK Conjecture Lab · Noah Iyob (project owner) · 30 December 2026**
Research note, not peer-reviewed. Proofs, code and text were produced with Claude (Anthropic) under Noah Iyob's direction. Priority is provisional.

Full text with all proofs: [lp-stam-skew.tex](../papers/lp-stam-skew.tex).

## Problem

For a monic real-rooted polynomial $f$ of degree $n$ with simple roots $\alpha_i$ let $s_i=\sum_{j\ne i}1/(\alpha_i-\alpha_j)$ and $\Phi_p(f)=\sum_i|s_i|^p$. Hashemi [1, Conjecture 5.2] conjectured for $1<p\le2$ that, with the finite free convolution $\boxplus_n$,

$$\Phi_p(f\boxplus_n g)^{-1/(p-1)}\ge\Phi_p(f)^{-1/(p-1)}+\Phi_p(g)^{-1/(p-1)}.$$

The case $p=2$ is a theorem of Garza-Vargas, Srivastava and Stier [2]. For $p<2$ the case $n=3$ was proved by Schubert [3] and later by Schubr [4]. **The full conjecture remains open.**

## Results

Let $\kappa_t(r)=\max(-t,\min(t,r))$. Call $f$ positively skewed if $\sum_i\kappa_t(s_i)\ge0$ for all $t>0$, and negatively skewed if $\le0$ holds for all $t>0$.

**Theorem 1.** The inequality holds for $1<p\le2$ in every degree $n\ge2$ if

* one polynomial is positively and the other negatively skewed, or
* the root set of one of them is symmetric about its mean, or
* $g$ is a translate of the mirror image of $f$.

**Theorem 2.** For all pairs, all $n\ge2$ and $1<p\le2$ the inequality holds with the additional factor $K_p^{-1/(p-1)}$ on the right side, where $K_p=1+\min(p-1,1-p/2)$. This factor does not depend on $n$ and tends to 1 as $p\to2$. It is better than the trivial factor $1/2$ only for $p>1.386\ldots$

**Proposition 3.** Let $E,F$ be the Jacobians of the roots of $f\boxplus_n g$ with respect to the roots of $f$ and $g$. For every $p\in(1,2)$ and all sufficiently large $n$, the linear estimate $\|Eu+Fv\|_p^p\le\|u\|_p^p+\|v\|_p^p$ fails for some such $E,F$ and centred $u,v$. So a proof of the full conjecture must use more about score vectors. A violation for $n=16$, $p=3/2$ was public earlier [5].

## Idea of the proof

From [2], $E$ and $F$ are doubly stochastic, $s(f\boxplus_n g)=E\,s(f)=F\,s(g)$, and $\|Eu+Fv\|_2^2\le\|u\|_2^2+\|v\|_2^2$ for centred $u,v$. Split each entry at height $t$ into $\kappa_t(r)$ and a remainder. Use the $\ell^2$ estimate on the first part and the $\ell^1$ contraction on the second. The only error is $2n\,a_tb_t$, with $a_t,b_t$ the means of the truncated vectors. It is at most 0 for opposite skewness. Integration over $t$ with weight $t^{p-3}$ gives the $p$-th powers. For general pairs the error is bounded by a multiple of the main term, which gives $K_p$.

## Verification

* [`skew.cjs`](../code/p-stam/skew.cjs): random tests of both theorems in floating point (about 4 million, no violation), and an exact integer check of the violation at $n=16$, $p=3/2$.
* [`optimize.cjs`](../code/hashemi/optimize.cjs), [`hp.cjs`](../code/hashemi/hp.cjs): adversarial search for a counterexample to the full conjecture with 400-bit rechecks, $n\le10$, no violation, [output](../code/hashemi/output.txt).

These computations are supporting evidence. The proofs do not use them.

## Scope and priority

Searches of GitHub, DataCite, arXiv and OpenAlex on 30 December 2026 found no earlier statement for $n\ge4$ and $p<2$ beyond pairs of Hermite polynomials. This is not a claim of worldwide priority. The method is a standard truncation argument of von Bahr-Esseen type.

## References

1. B. Hashemi, [Spectral structure in finite free information inequalities and p-Stam phase transitions](https://arxiv.org/abs/2604.11922), arXiv:2604.11922.
2. J. Garza-Vargas, N. Srivastava, Z. Stier, [Finite free information inequalities](https://arxiv.org/abs/2602.15822), arXiv:2602.15822.
3. T. Schubert, [doi:10.5281/zenodo.24406109](https://doi.org/10.5281/zenodo.24406109), 20 November 2026.
4. S. Schubr, [The finite free l^p Stam inequality in degree three](https://doi.org/10.5281/zenodo.25627295), 25 December 2026.
5. [Issue 205](https://github.com/1337isnot1337/solved-conjectures/issues/205) of 1337isnot1337/solved-conjectures, comment of 21 November 2026.
