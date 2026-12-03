# Comparing fixed-rank Toeplitz multipliers at the same bandwidth

**English** · [简体中文](same-band.zh-CN.md) · [Critical bandwidth results](README.md) · [Fixed-rank thresholds](../endpoints/rank-thresholds.md)

At bandwidth ratio $`a`$, let $`g_r(a)`$ be the supremum of the half-commutator energy over positive trace-one real Plücker duals of operator rank at most $`r`$. Let $`g_{n,r}(b)`$ denote the corresponding order-$`n`$, half-bandwidth-$`b`$ supremum in Frobenius-normalized coefficient coordinates. The convention $`r=\infty`$ gives the true SOS multipliers $`\gamma(a)`$ and $`\gamma_{n,b}`$. Put $`g_r(0)=0`$, and give a zero wedge the value zero. Write $`[x]_\beta=\max(x,\beta)`$, with $`\beta=23/25`$. This rational level exceeds the realified complex high-frequency bound $`u_{\ast}=\max(4(1-\sqrt{3/5}),\log(5/2),3/4)`$. Tests of strict separation at the original coefficient use the value one.

**Theorem.** With one effective absolute constant $`K`$, for $`0\le b/n\le A\lt 1`$, every $`n\ge2`$, and every $`r\in\mathbb N\cup\{\infty\}`$,

**(1)**

```math
|[g_{n,r}(b)]_\beta-[g_r(b/n)]_\beta| \le {K\over n(1-A)}.
```

Moreover, for every finite $`r`$ and $`0\le a\le A`$,

**(2)**

```math
0\le[\gamma(a)]_\beta-[g_r(a)]_\beta \le {K\over \sqrt r(1-A)}.
```

At a near-critical band these are estimates for the unclipped values whenever both exceed $`\beta`$. In particular taking $`A=b/n`$ gives $`K/(n-b)`$ with no rank factor. No regularity of eigenfunctions, rate of decay of an individual optimizer, or equality at a second bandwidth is assumed. The order of the error in (1) has not been shown optimal. We first prove both comparisons with $`(1-A)^{-2}`$; the shifted-fiber estimate below saves one power.

## Costs at the physical boundary

Write $`s=1-A`$. Fix the auxiliary bandwidth $`A'=1-s/2`$ and a coefficient circle of integer length $`L=6`$. Choose an even Lipschitz cutoff $`\zeta`$ with values in $`[0,1]`$, equal to one on $`I_A=[-A,A]`$, zero outside $`I_{A'}`$, and Lipschitz constant at most $`3/s`$. The four-slot natural kernel, in the isometric antisymmetric tensor convention, is

```math
K_0(p,q,u,v)= {\sigma(p,q)\sigma(u,v)\min_{x\in\{p,q,u,v\}}\{|x|,1-|x|\} \over 2\sqrt{\prod_{x\in(p,q,u,v)}(1-|x|)}} ,\qquad p+q=u+v .
```

The product uses four slots with multiplicity, and $`\sigma`$ gives the antisymmetric sign on opposite-sign slots and vanishes for equal signs. On $`I_{A'}^4`$ its absolute value is at most $`M\le c s^{-1}`$: writing $`m`$ for the nonnegative numerator and $`c_0=s/2`$ for the minimum depth, each depth is at least both $`m`$ and $`c_0`$, hence the square root of the product of the four depths is at least $`m c_0`$. The kernel multiplied by the four cutoffs and extended by zero has Lipschitz constant at most $`c s^{-2}`$ on the torus, also after setting $`v=p+q-u`$. The numerator vanishes at sign changes; on each smooth piece a one-slot derivative of the numerator contributes at most $`1/(2c_0^2)`$, and differentiating a depth factor costs at most $`1/(4c_0^2)`$ since $`m`$ is at most that depth. The cutoff derivative costs at most $`3M/s`$. Circle and ordinary sum constraints agree on the cutoff support. For fixed sum the grid kernel entries are $`K_0/n`$.

Let $`Z`$ denote the antisymmetric Hilbert-valued column factor of a trace-one maximizing test and $`W=CZ`$. The Hilbert–Schmidt norm of $`Z`$ is one. On the auxiliary band the continuous Gram has

**(3)**

```math
\sup_p\|W(p,\cdot)\|_2\le cM\|Z\|_2,\qquad \sup_i\|(C_nZ)_{i,\cdot}\|_{\ell^2}\le cM n^{-1/2}\|Z\|_{\ell^2}.
```

Indeed at fixed $`p,q`$ use Cauchy–Schwarz on the fiber in $`u`$ and then integrate in $`q`$; the change $`(u,q)\mapsto(u,p+q-u)`$ has Jacobian one. In the grid version there are at most $`2n+1`$ terms in each sum, and $`(k,j)\mapsto(k,i+j-k)`$ is injective. These operator estimates hold for all factors. On the *original* band a rank-capped optimizer at positive height $`\lambda`$ satisfies $`\lambda Z(p,\cdot)=P_E W(p,\cdot)`$ for the projection onto its closed row span, and the identical finite row equation. This follows by differentiating the trace-normalized quotient under the two-slot action of each real rank-one coefficient variation. Such changes preserve feasibility and the rank cap. Finite optima are attained. Continuum attainment above $`u_{\ast}`$ also holds at fixed rank: use the capped multiplier for the finite-rank low-frequency image, the unrestricted complex bound for the high image, continuity in radius and trace tightness under the two windows. Rank is closed in trace norm. [Rank-capped attainment](../endpoints/rank-thresholds.md) · [Projected row equation](../toeplitz-bandwidth-shape.md)

In particular all optimizing inputs of energy $`\gt \beta`$ have row norm at most $`cM/\beta`$ in the continuum, or $`cM/(\beta\sqrt n)`$ on the grid. The following estimate explains why an $`L^1`$ row bound is sufficient for cutting the output. For a factor $`X`$ of norm at most one, let $`Y`$ be its restriction in both slots and $`O`$ the omitted coefficient set. Expand the difference of the two energies as $`\langle CX,X-Y\rangle+\langle CY,X-Y\rangle`$. Partition the omitted pairs into those with first slot in $`O`$ and the remainder with second slot in $`O`$. Use (3) and antisymmetry, bounding the row norms of $`X-Y`$ on the first set and their column norms on the second by those of $`X`$. This gives respectively

**(4)**

```math
|E(X)-E(Y)|\le cM\int_O\|X(p,\cdot)\|_2\,dp,\qquad |E_n(X)-E_n(Y)|\le {cM\over\sqrt n}\sum_{i\in O}\|X_{i,\cdot}\|_2 .
```

## From the integer grid to its exact continuum band

Take a grid maximizer at height $`\gt \beta`$ and set $`a=b/n`$. Use the two real interpolation maps with kernels $`\sqrt n\,\phi_\nu(np-i)`$, plus the alternating input sign for the second, and the fixed cutoff $`\zeta`$. Their exterior squares share a trace budget at most one. Before any hard cut the sum of the two energies differs from the discrete energy by at most $`c s^{-2}/n`$. In the two-window formula this uses the Lipschitz constant of the four-slot cutoff kernel, the fixed absolutely summable first moments of the windows, and the $`O(n)`$ entries of each fixed-sum row. All costs are independent of the input and its rank. [Grid interpolation and effective moment bounds](../full-width/error.md)

For a window output factor $`X_\nu`$, apply the contraction in the second slot and the discrete optimizer row bound in the first slot. This gives $`\|X_\nu(p,\cdot)\|_2\le c M\beta^{-1}\sum_{|i|\le b}|\phi_\nu(np-i)|`$. On $`p\gt b/n`$ its integral is bounded by

```math
{cM\over\beta n}\sum_{j=0}^{2b}\int_j^\infty|\phi_\nu(v)|\,dv \le {cM\over\beta n}\int_0^\infty(1+v)|\phi_\nu(v)|\,dv .
```

The negative half has the same bound. By (4) clipping both outputs to precisely $`I_a`$ costs at most $`cM^2/(\beta n)`$ in energy. Each resulting real coefficient map preserves the rank cap; the two separate inequalities on energies can be added because their traces sum to at most one. This gives $`g_{n,r}(b)\le g_r(a)+c s^{-2}/n`$ whenever the left side exceeds $`\beta`$.

## From the continuum to the same integer or continuum radius

Take a continuum maximizer at height $`\lambda=g_r(a)\gt \beta`$. The smooth real low frequency multiplier $`L_N`$ equals one on $`|k|\le N`$ and zero on $`|k|\ge2N`$. Put $`Z_N=L_N^{\otimes2}Z`$ and $`t_N=\|Z_N\|^2`$. The real low / complex high decomposition gives

**(5)**

```math
\lambda\le E(\zeta^{\otimes2}Z_N)+u_{\ast}(1-t_N)+c s^{-2}/N.
```

The energy estimate holds on every real input: translations of a window from one slot to another cost at most its first absolute moment times the kernel Lipschitz constant and the fiber length. The translated smooth low and high-minus-identity windows have first moment $`O(N^{-1})`$. A degree-$`N`$ Jackson approximation of the Lipschitz kernel also separates the two conjugate high blocks with $`O(s^{-2}/N)`$ operator error. The two sign blocks give half the realified complex energy, hence the coefficient $`u_{\ast}`$. The norm budget for the high map uses the **uncut** low trace $`t_N`$. All absolute constants can be bounded from the fixed window moments and circle length. [Fourier comparison in operator norm](../toeplitz-sos-threshold-selection.md)

For the grid set $`N=\lfloor n/20\rfloor`$ and assume $`n\ge40`$; a larger constant covers smaller $`n`$ by boundedness of the natural Gram. Sample with the real coefficient map $`f\mapsto n^{-1/2}\zeta(i/n)(L_N f)(i/n)`$ on the $`Ln`$ nodes of the circle. Write $`X`$ for the sampled factor. Its trace is at most $`t_N`$ by exact uncut quadrature for squared trigonometric polynomials. The difference between the sampled natural energy and $`E(\zeta^{\otimes2}Z_N)`$ is $`O(s^{-2}/n)`$, uniformly in $`Z`$. Indeed approximate the three-variable cutoff kernel by its degree-$`\lfloor n/8\rfloor`$ tensor Jackson polynomial. The uniform error is $`O(s^{-2}/n)`$, which costs at most $`L`$ times this quantity by Schur on each fixed sum, both in the continuum and on the periodic grid. The two uncut low tensors have norm squared $`t_N`$ on either space. For the approximating kernel the triple integral and sum agree exactly: after substituting $`v=p+q-u`$, the frequency degree of the two tensor factors multiplied together in each variable is at most $`4N`$. The total degree in each variable is strictly less than $`Ln`$. The cutoff occurs inside the approximated kernel; no Fourier degree bound on the cutoff itself is needed.

Let $`\Lambda_N`$ be the periodic kernel of $`L_N`$. Its absolute integral is bounded and its first absolute moment is at most $`c/N`$. Exact sampling in the second slot and the input row bound give

```math
\sqrt n\,\|X_{i,\cdot}\|\le {cM\over\beta}\int_{I_a}|\Lambda_N(i/n-u)|\,du .
```

For fixed displacement $`y`$ on the circle, at most $`2+2n\,\mathrm{dist}(y,0)`$ grid nodes lie outside $`I_a`$ but have $`i/n-y\in I_a`$. Integrate this count against $`|\Lambda_N(y)|`$. It follows that $`n^{-1}\sum_{i/n\notin I_a}\sqrt n\,\|X_{i,\cdot}\|\le cM\beta^{-1}(n^{-1}+N^{-1})`$. Apply the discrete estimate in (4). Including a zero coefficient label is harmless; if the scalar identity label is suppressed it has zero natural Gram row and column, and its removal only reduces trace. The cropped energy is at most $`g_{n,r}(b)t_N`$, since the whole low construction is a single real coefficient map followed by exterior squaring. From (5) obtain

```math
\lambda\le\max\{g_{n,r}(b),u_{\ast}\}+c s^{-2}/n .
```

This and the grid-to-continuum inequality prove the preliminary version of (1) with denominator $`n(1-A)^2`$, including cases where a clipped side equals $`\beta`$.

For the corresponding preliminary rank bound, start instead at an unrestricted continuum optimizer and keep the low construction continuous. Its energy after restriction to $`I_a`$ is at most $`g_{R_N}(a)t_N`$ with $`R_N=\binom{4N+1}{2}`$, the wedge dimension of the real low frequency coefficient image. In the same boundary count replace the counting measure by length: $`| (I_a+y)\setminus I_a|\le2\,\mathrm{dist}(y,0)`$. The energy loss in (4) is $`O(s^{-2}/N)`$. Equation (5) proves the bound with denominator $`\sqrt r(1-A)^2`$ by choosing the largest $`N`$ with $`R_N\le r`$ and enlarging the constant for small $`r`$. More generally the same estimate descends from any cap to $`\min(r,R_N)`$.

## Saving a power of the minimum depth

Put $`c_0=s/2`$ and first assume $`nc_0\ge1`$. For the grid the fiber measure in the following estimates is $`n^{-1}`$ times counting measure. The bounds are uniform in the value of the fixed sum and in arbitrary fixed translations of the four slots; the affine sum of the input slots can differ from the affine sum of the output slots by a constant. On the parts where the kernel or a cutoff derivative is nonzero write $`d_i=1-|x_i|\ge c_0`$, $`t=\min(d_1,d_2)`$, $`v=\min(d_3,d_4)`$ and $`W_{12}=1/\sqrt{d_1d_2}`$, with $`W_{34}`$ defined likewise. The absolute natural kernel is at most $`1/(2\max(t,v))`$. Indeed its numerator is at most $`\min(t,v)`$ and its denominator at least $`2tv`$.

Along the single free coordinate of each fixed-sum pair, the minimum depth is obtained on at most four translated intervals or grids, according to the minimizing slot and its sign. Arguments on the circle can be lifted over their cutoff support; for each of the four choices the labeled slot parametrizes its depth injectively. For each fixed output pair, the integral in the input slot of the squared kernel is therefore at most $`C/c_0`$, using $`\int_0^\infty \max(t,v)^{-2}\,dv=2/t`$. A shifted grid of spacing $`1/n`$ contributes at most the integral plus $`1/(nt^2)`$, since the function is decreasing. Thus (3) holds with $`cM`$ replaced by $`C/\sqrt{c_0}`$, including $`n^{-1/2}`$ in its discrete formula. The same improvement applies to (4) and the input optimizer's row estimate. Together these two row factors cost $`C/c_0`$ in every boundary crop.

The derivative of the cutoff kernel in any one slot is bounded by

```math
\tfrac34 W_{12}W_{34}+{C\over s\,\max(t,v)} .
```

The length derivative contributes at most $`\tfrac12 W_{12}W_{34}`$; the derivative of a depth denominator costs at most $`\tfrac14 W_{12}W_{34}`$ since the length does not exceed that depth. The last term uses $`|\zeta'|\le3/s`$. The first matrix is rank one on a fiber. Its two squared factor norms are $`O(1/c_0)`$ by Cauchy–Schwarz applied to $`\int d_1^{-1}d_2^{-1}`$, integrating each $`d_i^{-2}`$ on the two depth branches. The shifted grid adds $`O(1/(nc_0^2))`$ to each such integral. For the other matrix, Schur's weight is $`t^{-1/2}`$ for the row and $`v^{-1/2}`$ for the column. For fixed $`t`$, the function $`\sqrt{t/v}/\max(t,v)`$ is decreasing with integral four, and its first eligible value for $`t,v\ge c_0`$ is at most $`1/c_0`$. Counting the four possible branches gives a uniform weighted row sum, and exchanging the pairs gives the column bound. Consequently every translated one-slot derivative has fiber operator norm $`O(1/s)`$. The same computations without translating any slots give the estimates. They require the derivative only almost everywhere; the zero extension is continuous across sign and cutoff edges.

These fiber estimates replace the earlier pointwise Lipschitz bound in all three window errors. In the integer-to-continuum calculation, fix the offset $`m=i+j-k-l`$ and the four integration displacements. The matrix is an orthogonal sum of rectangular blocks from one column sum to one row sum. Integrate along the displacement segment using the translated derivative bound, then sum its absolute first moments over $`m`$. The error is $`O(1/(ns))`$. In the continuous real/complex calculation the same translated operators occur when moving one coefficient convolution between slots. Their first absolute moments are $`O(1/N)`$, giving $`O(1/(Ns))`$. For each use of a three-variable Jackson polynomial write its difference from $`H(p,q,u)=K_\zeta(p,q,u,p+q-u)`$ as an average of translation differences. Moving the first three slots by $`(\delta_1,\delta_2,\delta_3)`$ moves the fourth by $`\delta_1+\delta_2-\delta_3`$. The row and column pairings remain on shifted fixed-sum fibers. Their norms differ by at most $`C\sum_i|\delta_i|/s`$ by the derivative bound. Integrate against the positive Jackson kernel of first moments $`O(1/d)`$ to obtain $`O(1/(ds))`$ in continuous and discrete operator norm. This applies both to removing cross-sign Fourier blocks and to the exact integration against low modes. It does not assert a better pointwise Lipschitz constant. [Shifted-grid Schur weights and the moment summation](../full-width/error.md)

The preceding bounds prove (1) and (2) as stated. When $`nc_0\lt 1`$, the absolute bound four for the natural multiplier covers (1) by increasing $`K`$; (2) uses only continuous fibers. On every proper band the same proof of (5) also gives the rank-at-most-$`\min(r,R_N)`$ comparison for either low target.

## Full width and the effective order of the two limits

Every common real log-depth window, the exact integer-corner embedding, dilation and clipping act on coefficients, preserving any cap. Applied to each test separately their trace budget gives, for $`v_L=1-e^{-L}/2`$ and proper radii,

```math
0\le g_r(1)-g_r(v_L)\le 164/L^2,\qquad g_{n,r}(n-1)\le\max\{g_r(1),g_{n,r}(\lfloor n v_L\rfloor)\}+164/L^2 .
```

Here $`g_r(1)=\sup_{a\lt 1}g_r(a)`$. Local dilation of the fixed-reference kernel also gives a Lipschitz bound $`c(1-A)^{-3}`$ on $`[0,A]`$, independent of the cap. To globalize (1), take $`L=(\log n)/8`$, use (1) below $`v_L`$, and above it use monotonicity with $`\lfloor n v_L\rfloor/n`$, including its rounding error. To globalize (2), take $`L=(\log r)/16`$ for $`r\ge2`$, compare at $`v_L`$ and use monotonicity. After increasing an effective absolute constant,

**(6)**

```math
\sup_{r,\,0\le b\lt n}|[g_{n,r}(b)]_\beta-[g_r(b/n)]_\beta|\le {K'\over\log^2(2+n)},\qquad \sup_{0\le a\le1}\big([\gamma(a)]_\beta-[g_r(a)]_\beta\big)\le {K'\over\log^2(2+r)} .
```

The constants are effective: one may fix the explicit grid windows and their moment majorants from the finite-order comparison. For the circle low/high partition use a smooth compact transition, or two complementary polynomial smoothsteps normalized by their fourth-power norm with six zero derivatives at the ends. Their Fourier kernels have computably bounded zeroth and first absolute moments by integration by parts. The squared Fejér kernel gives the Jackson constant by its first absolute moment. All row, counting and Schur bounds above use fixed finite interval lengths. [Full-width localization](../full-width/README.md)

For fixed $`r`$, $`a_r`$ denotes the unique interior unit crossing of $`g_r`$, or one if there is none. Let $`d_{n,r}`$ be the largest half-bandwidth without a strict grid witness of rank at most $`r`$. There is a single algorithm producing $`N(r,\epsilon)`$ for which $`|d_{n,r}/n-a_r|\lt \epsilon`$ at **every** $`n\ge N(r,\epsilon)`$. Search for rational $`p\lt q`$ of width $`\lt \epsilon/2`$ with certified strict margins $`g_r(p)\lt 1\lt g_r(q)`$. Accept $`q=1`$ unconditionally as a closed upper bound, and use $`p=0`$ if needed. These strict tests and their margins are computable near one; uniqueness of an interior crossing proves termination. At the lower endpoint apply (1) and monotonicity at $`\lfloor np\rfloor`$. At the upper endpoint use $`\lceil nq\rceil`$ and its fixed interior margin when $`q\lt 1`$, with a slightly larger fixed $`A\lt 1`$; for $`q=1`$ use $`d_{n,r}\lt n`$. Add $`1/n`$ for rounding. All selected radii and margins are rational or have certified rational bounds. This computes the claimed order without a rate assumption on $`a_r\downarrow a_+`$.

In particular put $`N_j\ge N(j,1/j)`$ in a computably strictly increasing sequence, and take $`r(n)=j`$ on each $`[N_j,N_{j+1})`$. Then $`r(n)\to\infty`$ is computable, $`d_{n,r(n)}/n\to a_+`$, and for all such $`n`$

```math
d_{n,r(n)}/n\gt a_+-1/j .
```

This gives a computable growing rank that is insufficient for strict separation throughout $`b/n\le a_+-1/j`$, independent of a numerical value for $`a_+`$. Against any given nondecreasing computable divergent upper envelope, the starts can also be delayed until that envelope permits rank $`j`$. No rate for the horizontal limit $`a_r\downarrow a_+`$ follows. A near-critical finite value exceeding one by more than the right side of (1) certifies that the continuous multiplier is strictly superunit. The unit plateau question itself remains open.

## Explicit constants for the two full-width rates

Let $`D_n`$ be the first supremum in (6) and $`H_r`$ the second. Write

```math
C_{\rm d}=\pi^2(48/e-8/e^2)\lt 164,\qquad C_{\rm c}=\frac{512\pi^2}{64-\sqrt{15}}\lt 85 .
```

For every integer $`1\le k\lt n/2`$ and every real $`0\lt h\lt \sqrt r/2`$,

**(7)**

```math
D_n\le \frac Kk+ \frac{C_{\rm d}+C_{\rm c}}{\log^2(n/(2k))},\qquad H_r\le \frac Kh+ \frac{C_{\rm c}}{\log^2(\sqrt r/(2h))}.
```

The improved continuum endpoint estimate $`g_r(1)-g_r(v_L)\le C_{\rm c}/L^2`$ holds at every cap. For a trace-one feasible test with mixed-block mass $`z`$, the two equivalent Plücker expressions bound its integrated window energy loss by $`\pi^2\min\{32z,\sqrt{15}\,z+32(1-z)\}/(2L^2)`$. Maximizing over $`0\le z\le1`$ gives $`C_{\rm c}/L^2`$. Each window and the relocation of its depths act by an exterior-square coefficient map. Each resulting state therefore has energy at most $`g_r(v_L)`$ times its own trace, and the integrated traces sum to at most one. Taking the supremum proves the rank-capped estimate. The discrete endpoint inequality uses $`C_{\rm d}/L^2`$ by the same individual trace budget and the cap-preserving corner embedding. [Continuous and discrete window bounds](../full-width/README.md)

For the first bound in (7), choose $`L=\log(n/(2k))`$, so that $`v_L=1-k/n`$ is exactly a mesh point. Up to that radius (1) costs at most $`K/k`$. Above it, monotonicity bounds the continuum values between $`g_r(v_L)`$ and $`g_r(1)`$. The discrete values lie between $`g_{n,r}(nv_L)`$ and $`\max\{g_r(1),g_{n,r}(nv_L)\}+C_{\rm d}/L^2`$. Clipping is monotone and one-Lipschitz. These two intervals give (7) in both directions. For the second bound apply (2) up to $`1-h/\sqrt r`$ and the continuum endpoint estimate for $`\gamma`$ thereafter, using monotonicity of $`g_r`$. With $`k=\lceil(\log n)^3\rceil`$ and $`h=(\log r)^3`$ for sufficiently large arguments, this yields the upper bounds

**(8)**

```math
\limsup_{n\to\infty}(\log n)^2 D_n\le C_{\rm d}+C_{\rm c}\lt 249,\qquad \limsup_{r\to\infty}(\log r)^2 H_r\le4C_{\rm c}\lt 340 .
```
