# Reading the two ends of a Toeplitz SOS plateau from finite bandwidths

**English** · [简体中文](README.zh-CN.md) · [Proof of the bandwidth limit](../toeplitz-sos-threshold-selection.md) · [Repository overview](../../README.md)

Let $`\gamma_{n,b}`$ be the true finite Toeplitz SOS multiplier, $`g_{n,r}(b)`$ its supremum over trace-one feasible duals of rank at most $`r`$, and $`[a_-,a_+]`$ the unit level of the monotone continuous multiplier. The original bandwidth threshold satisfies $`b_{\rm SOS}(n)/n\to a_-`$. The following consequences use the [second-order multiplier theorem](grid-selection.md) and the [boundary and inward sampling theorem](../inward-sampling/README.md).

## One uniform estimate on integer bandwidths

Suppose $`a_-\lt a_+`$. For each fixed $`0\lt \epsilon\lt 1`$ there are constants $`\rho,\kappa,C,C_0\gt 0`$ such that, for every sufficiently large $`n`$ and every integer in the range

```math
\lfloor a_-n-\rho n^{2/3}\rfloor\le b\le \lfloor a_+n\rfloor-\lceil n^\epsilon\rceil
```

one has $`\kappa \le n^2(g_{n,r}(b)-1)\le n^2(\gamma_{n,b}-1)\le C`$ for every $`r\ge C_0 n^{4/5}`$. For the lower bound extend the single rank-bounded witness at the leftmost displayed integer by zero. For the upper bound the reverse comparison places the continuous band at $`(b+\lceil n^\epsilon\rceil)/n\le a_+`$ and costs at most $`Cn^{-2}`$ on the proper band. The constants and the order from which the statement holds are independent of all the integer bandwidths in this range. The assertion allows $`b/n`$ on either side of $`a_-`$.

## Two thresholds at a common sublinear rank

Put $`r_n=\lceil n^{4/5}\log(n+1)\rceil`$. For $`v=0,1`$ let $`k_n(v)`$ be the largest $`0\le b\lt n`$ satisfying $`g_{n,r_n}(b)\le 1+v/n`$. Unconditionally,

```math
\lim_{n\to\infty}\frac{k_n(0)}n=a_- ,\qquad
\lim_{n\to\infty}\frac{k_n(1)}n=a_+ ,\qquad
\lim_{n\to\infty}\frac{k_n(1)-k_n(0)}n=a_+-a_- .
```

To prove the first assertion on a positive plateau, every fixed proportion below $`a_-`$ eventually passes even the unrestricted test. The rank-bounded inward witness at $`a_-`$ gives an upper bound for the largest passing bandwidth. For the second assertion, at any fixed $`x\lt a_+`$, the unrestricted test eventually passes at $`1+1/n`$, by ordinary convergence if $`\gamma(x)\lt 1`$, and by the expansion $`1+O_x(n^{-2})`$ otherwise. For every fixed $`x\gt a_+`$, choose $`a_+\lt z\lt x`$. A true continuum witness at $`z`$ with energy strictly above one can first be approximated in trace norm by finite coefficient compressions onto smooth compactly supported profiles in $`(-x,x)`$. These preserve the four-label relations. Sampling those finitely many profiles with the fixed rank and the fixed positive energy margin gives eventual failure at $`\lfloor nx\rfloor`$ for both tests. This last argument also treats a singleton unit level for the first assertion. The second assertion in fact only needs $`r_n\to\infty`$. Taking the difference proves the length formula.

The first threshold may also use $`1+n^{-2}`$ in place of $`1`$, with the same rank cap and the same limit. The [lag estimate](unit-lag-bias.md) gives $`c_{\ast}(a_-)\ge13\pi^2/128\gt 1`$ when $`a_-\lt a_+`$. The capped expansion at $`\lfloor na_-\rfloor`$ then gives eventual failure there, while every fixed ratio below $`a_-`$ still passes. For a singleton the fixed-rank strict tests above it suffice. Thus the two positive tolerances $`n^{-2}`$ and $`n^{-1}`$ also recover the plateau length by subtracting their largest passing bandwidths and dividing by $`n`$.

## A necessary dyadic increment

If $`a_-\lt a_+`$, then for every fixed positive integer $`m`$,

```math
\limsup_{\substack{n=2^jm\\j\to\infty}}
\frac{b_{\rm SOS}(2n)-2b_{\rm SOS}(n)}{n^{2/3}}
\ \ge\ (2-2^{2/3})\rho\gt 0 .
```

Indeed $`d_n=a_-n-b_{\rm SOS}(n)\ge\rho n^{2/3}`$ eventually and $`d_n/n\to0`$. Put $`\Delta_n=b_{\rm SOS}(2n)-2b_{\rm SOS}(n)=2d_n-d_{2n}`$. Telescoping gives

```math
d_n=\sum_{j=0}^{\infty}2^{-j-1}\Delta_{2^jn}.
```

If the limsup on a ray were smaller than $`(2-2^{2/3})\rho`$, choose $`c`$ strictly between them. Eventually $`\Delta_N\le cN^{2/3}`$ on that ray, whence $`d_n\le c n^{2/3}/(2-2^{2/3})\lt \rho n^{2/3}`$ for all sufficiently large $`n`$ there, a contradiction.

The same dyadic lower bound holds for $`k_{2n}(0)-2k_n(0)`$. Its normalized deficit tends to zero by the preceding theorem, and the same inward witness gives $`a_-n-k_n(0)\ge\rho n^{2/3}`$ eventually. This deduction uses the coefficient $`1`$.

The two finite thresholds give a limit characterization of the plateau length. An effective width estimate for that limit, the value of $`a_-`$, and existence of a positive plateau remain open.
