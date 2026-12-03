# Two central profiles and rank-bounded Toeplitz bandwidth tests

**English** · [简体中文](two-cusp-rank.zh-CN.md) · [Doubling and endpoint tests](README.md)

Let $`g_{n,r}(b)`$ denote the finite Toeplitz SOS multiplier tested with trace-one Plücker duals of rank at most $`r`$, and let $`g_r(a)`$ be its continuous counterpart. Write $`\gamma`$ for the unrestricted continuous multiplier and $`[a_-,a_+]`$ for its unit level. We use the real, Frobenius-normalized signed coefficient variable. The row $`U(s)=Z(s,\cdot)`$ of a trace-one continuum optimizer is written in the isometric ordered antisymmetric tensor convention.

**Theorem.** Suppose $`0\lt a\lt a'\lt 1`$ and $`\gamma(a)=\gamma(a')=1`$. There are $`\rho,\kappa,C\gt 0`$ such that, for every sufficiently large $`n`$,

```math
g_{n,\lceil Cn^{2/3}\rceil}(\lfloor an-\rho n^{5/7}\rfloor)
 \ \ge\ 1+\kappa n^{-2}.
```

The same assumptions give $`0\le1-g_r(a)\le C r^{-3}`$ and $`0\le1-\gamma(a-h)\le C h^7`$ for small positive $`h`$. For each $`0\le w_n=o(n^{5/7})`$ and every $`L_n\to\infty`$, take $`b_n=\lfloor an-w_n\rfloor`$, $`r_n=\lceil n^{2/3}L_n\rceil`$. Then

```math
\lim_n n^2(g_{n,r_n}(b_n)-1)
 =\lim_n n^2(\gamma_{n,b_n}-1)=c_{\ast}(a).
```

Here $`c_{\ast}(a)`$ is the maximum signed sampling coefficient over the unit optimizers at $`a`$, with $`c_{\ast}(a)\ge13\pi^2/128\gt 1`$. The constants in the first assertion may depend on the two radii and the optimizer used. At inward displacement $`\rho n^{5/7}`$ the assertion is a strict margin. The exact leading coefficient above is for the little-oh displacement. [Two-profile physical proof](cubic-contact.md) · [Unrestricted second-order theorem](../finite-thresholds/grid-selection.md) · [Coefficient bound](../finite-thresholds/unit-lag-bias.md)

## Physical endpoint estimate

On the coefficient circle choose a smooth even cutoff $`\chi`$ supported close to zero and equal to one there. Set $`\psi_1=|s|\chi(s)`$ and $`\psi_2=s|s|\chi(s)`$. The physical proof gives rows $`d_i`$ such that the one-slot norm tail of $`Z-\sum_i\psi_i\otimes d_i`$ beyond $`N`$ is $`O_B(N^{-3})`$, with the transposed estimate in the other slot. We record two steps in passing to the edge estimate. Let $`v=s+t-u`$, and $`e`$ be an algebraic test row. Differentiating the four-label identity in its free last label and integrating by parts in $`u`$ gives

```math
\begin{aligned}
 \int A(u)\langle e(t),\partial_2 Z(u,v)\rangle\,du
 ={}&\int A(u)\langle e(u),\partial_2 Z(t,v)\rangle\,du
\\  &-\int A(u)\langle e(v),\partial_2 Z(t,u)\rangle\,du
 -\int\langle e(v), Z(t,u)\rangle\,dA(u).
\end{aligned}
```

Use the periodic zero extension of a cut fiber weight $`A`$. The last measure counts its endpoint jumps. The first two terms are bounded by $`C\|A\|_\infty\|e\|_2`$ since the partial derivative is bounded. The last term costs $`C\mathrm{Var}(A)\|e\|_2`$ by the uniform tested-column estimate. This estimate follows already from the one-cusp input: replace $`Z(x,y)`$ by normalized bumps of width $`1/k`$ in the two labels, costing $`C/k`$ in $`L^2_t`$ after contraction with a unit test. The four-label exchange bounds the high-frequency scalar tail of the smoothed contraction by $`CkJ^{-3/2}`$ at cutoff $`J`$. Choosing $`k`$ of order $`J^{3/4}`$ gives a summable bound $`CJ^{-1/4}`$ on the absolute Fourier coefficients in a dyadic shell. It supplies the required pointwise bound also at atoms of $`dA`$. Algebraic rows are absolutely continuous and the bound on the resulting functional permits completion in row norm. A moving wall confining $`t`$ to a strip of width $`h`$ therefore costs $`O(h)`$ after integrating the entire signed $`u`$ fiber. The other moving walls have $`u`$ sections of width $`O(h)`$.

For the last curvature term, each second-coordinate frequency shell of the corrected second derivative $`R_{vv}`$ has $`L^2`$ norm $`O(J^{-1})`$. Orthogonality gives

```math
\|\Delta_{h,v}^{\,2}R_{vv}\|_2^2
 \le C\sum_{J\ {\rm dyadic}} J^{-2}\min(1,J^4h^4)\le C h^2 .
```

The fixed-$`s`$ shear preserves $`du\,dt`$ and all terms differencing the Lipschitz physical kernel cost $`O(|h|)`$. Its zero at $`v=0`$ annihilates the atom of $`\psi_1''`$; the regular part and $`\psi_2''`$ have first translations of order $`|h|`$ in $`L^1`$. Thus the projected curvature has a forward second difference $`O(|h|)`$ near each endpoint. At $`a-h`$ its other two values, at $`a`$ and $`a+h`$, vanish. Integrating the resulting bound $`\|U''(a-h)\|\le Ch`$ twice with zero endpoint data gives $`\|U(a-h)\|\le Ch^3`$; at the other endpoint reverse the step. The discarded one-slot mass in a strip of width $`h`$ is $`O(h^7)`$. The stationary compression inequality gives the continuous bandwidth estimate in the theorem.

## A positive finite-rank coefficient map

Write $`l_j`$ for real even smooth Fourier multipliers valued in $`[0,1]`$, equal to one through $`j`$ and zero beyond $`2j`$. Take $`4M\lt K`$. Put

```math
b_i=l_K\psi_i,\qquad \delta_i=\langle (I-l_M)b_i,b_i\rangle,\qquad
 w_i=(I-l_M)b_i/\sqrt{\delta_i},\qquad
 S=l_M+w_1w_1^{\ast}+w_2w_2^{\ast} .
```

The two vectors $`(I-l_M)^{1/2}b_i`$ are orthogonal by parity. Bessel's inequality gives $`0\le S\le I`$, and $`Sb_i=b_i`$ for both profiles. The map fixes all modes through $`M`$. Its rank is at most $`4M+3`$ and its output has degree at most $`2K`$. The nonzero derivative jumps of $`\psi_i`$ give a nonzero leading Fourier coefficient proportional to $`(\mathrm{i}k)^{-i-1}`$, up to rapidly decreasing errors. Consequently $`\delta_i\asymp M^{-2i-1}`$, using $`2M\lt |k|\le4M`$ for the lower bound. Also $`\|w_i\|_{H^1}\le C M`$ and $`\|w_i\|_{H^{-1}}\le C/M`$ by shell summation and frequency support. Each rank-one correction is uniformly bounded on $`H^1`$; density of trigonometric polynomials gives strong convergence of $`S`$ there. Uniform boundedness and strong convergence of its tensor square follow from the two one-slot $`H^1`$ norms and the other slot's $`L^2`$ contraction.

Because $`S`$ fixes both $`b_i`$, its one-slot error on $`Z`$ is bounded by $`C_B(M^{-3}+K^{-3/2})`$. To obtain the fixed-rank continuous assertion, project instead in the old coefficient band onto the restrictions of the modes through $`M`$ and both actual profiles. This dimension-$`O(M)`$ space misses at most $`C_B M^{-3}`$ in one-slot norm: restrict the full-circle approximation obtained by projecting the two-profile remainder. Stationary compression has objective loss $`O_B(M^{-6})`$ after normalization and exterior rank $`O(M^2)`$. Choosing $`M`$ of order $`\sqrt r`$, with a sufficiently small prefactor, proves the stated bound for $`g_r(a)`$.

## Cropping before sampling

Take $`K=\lfloor n/40\rfloor`$. Apply first a smooth physical cutoff $`T_h`$ equal to one through $`a-3h`$ and zero from $`a-2h`$, then $`S`$. For $`A=S T_h`$, the one-slot errors of both $`I-A`$ and $`I-A^{\ast}`$ on $`Z`$ are $`O_B(M^{-3}+K^{-3/2}+h^{7/2})`$. This follows from the factorizations $`(I-S)+S(I-T_h)`$ and $`(I-T_h)+T_h(I-S)`$. By the stationary four-label compression inequality for a map and its adjoint, the continuous energy-minus-trace error costs $`O_B(M^{-6}+K^{-3}+h^7)`$. The squared $`H^1`$ cost from differentiating the spatial cutoff is $`O_B(h^{-2}h^7)`$. The other differentiated terms converge by absolute continuity of their squared integrals, so the filtered factors converge in $`H^1`$. The signed quadrature on the guarded output degrees retains $`c(B)n^{-2}+o_B(n^{-2})`$, and sampling the metric is exact up to rapid error before the final crop. [Stationary inequality and signed sampling](../inward-sampling/second-derivative.md#cropping-before-sampling)

Deleted rows lie at distance at least $`h-O(1/n)`$ from the initial support. Their $`l_M`$ contribution is negligible to arbitrary algebraic order whenever $`Mh`$ grows as a positive power of $`n`$. The two extra profiles have numerators $`(l_K-l_M)\psi_i`$, since $`l_M l_K=l_M`$. At removed nodes both scalar cusps have a fixed positive separation from the test location. Rapid kernel decay beats the polynomial normalization $`\delta_i^{-1/2}`$ for both $`i`$. Sampling the second slot is an isometry on the guarded degrees before its contractive cutoff. The final clipping therefore preserves the stated excess and the rank bound.

For a strict margin use $`M=\lceil Dn^{1/3}\rceil`$ and $`h=\rho n^{-2/7}`$. Then $`Mh\asymp n^{1/21}`$, and the leading loss is at most $`C_B(D^{-6}+\rho^7)n^{-2}`$. First take $`D`$ sufficiently large and then a sufficiently small fixed $`\rho\gt 0`$. For the exact coefficient use a maximizer of $`c(B)`$ and take

```math
M=\lceil n^{1/3}\min(L_n^{1/4},\log(n+1))\rceil,\qquad
 h=\max(2(w_n+1)/n,n^{-13/42}).
```

Now $`M^{-6}+K^{-3}+h^7=o(n^{-2})`$, $`Mh\ge n^{1/42}`$, and the exterior rank is at most $`r_n`$ eventually. The retained trace tends to one. For the opposite inequality use monotonicity in bandwidth and the full second-order upper bound at $`\lfloor an\rfloor`$.

## The actual doubling increment

If $`a_-\lt a_+`$, take $`a=a_-`$ and let $`d_n=a_-n-b_{\rm SOS}(n)`$. Then $`d_n\ge\rho n^{5/7}`$ eventually, while $`d_n/n\to0`$. Telescoping $`2d_n-d_{2n}`$ on each ray $`n=2^j m`$ yields

```math
\limsup_{j\to\infty}\frac{b_{\rm SOS}(2n)-2b_{\rm SOS}(n)}{n^{5/7}}
 \ \ge\ (2-2^{5/7})\rho,\qquad m\ge1 .
```

Hence a one-sided $`O(n^{2/3})`$ upper bound on even one entire dyadic ray would rule out a positive plateau. No such bound is derived here. For both finite threshold tests with tolerances $`n^{-2}`$ and $`n^{-1}`$, the common cap can now be taken to be $`\lceil n^{2/3}\log(n+1)\rceil`$: use exact coefficient recovery at $`a_-`$ on a positive plateau, ordinary finite convergence below it and fixed strictly separating finite-rank profiles above $`a_+`$. At a singleton the latter two strict tests suffice. The numerical location and length of the unit level remain open.
