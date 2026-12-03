# Second-order selection of the true finite Toeplitz SOS multiplier

**English** · [简体中文](grid-selection.zh-CN.md) · [Finite bandwidth thresholds](README.md) · [Lower bound for the bias](unit-lag-bias.md)

Use Frobenius-normalized signed shifts, the isometric ordered antisymmetric tensor convention, and one half of the squared commutator. Write $`\gamma_{n,b}`$ for the full finite SOS multiplier and $`\gamma(x)`$ for its continuous counterpart. Suppose $`0\lt x\lt y\lt 1`$ and $`\gamma(x)=\gamma(y)=1`$. Let $`\mathcal O_x`$ be the trace-one continuous optimizers at $`x`$. In particular they remain optimal on the larger band. The [known location](../rational-bracket/README.md) implies $`x\gt 1/2`$. Then

**(1)**

```math
\gamma_{n,\lfloor nx\rfloor}=1+\frac{c_{\ast}(x)}{n^2}+o(n^{-2}),\qquad
c_{\ast}(x)=\max_{B\in\mathcal O_x} c(B)\ge \pi^2/12 .
```

Here $`c(B)`$ is the signed quadrature bias obtained previously for the sampling of one optimizer. Formula (1) optimizes over **every** discrete feasible dual. Furthermore every nonzero limiting carrier of an exact grid optimizer at this bandwidth, after normalization, maximizes $`c`$ on $`\mathcal O_x`$. The comparison giving the upper bound is valid without a plateau: for every $`A\lt 1`$ and $`0\lt \epsilon\lt 1`$, for large $`n`$ and $`b/n\le A`$ one has, for every rank cap $`r`$, including infinity,

**(2)**

```math
g_{n,r}(b)\le g_r((b+\lceil n^\epsilon\rceil)/n)+C_{A,\epsilon}n^{-2}.
```

The constants can be bounded in terms of the chosen proper band, fixed kernels and their moments.

Write $`[a_-,a_+]`$ for the continuous unit level. For each $`x\in[a_-,a_+)`$, formula (10) gives the same coefficient $`c_{\ast}(x)`$ at every inward displacement $`0\le w_n=o(n^{2/3})`$ in integer bandwidth, with dual rank capped at $`\lceil n^{4/5}L_n\rceil`$ for any positive $`L_n\to\infty`$. Formula (11) bounds the limiting threshold when the finite multiplier is compared with $`1+t/n^2`$. With a nonnegative moving parameter, $`\limsup t_n\lt \pi^2/12`$ selects $`a_-`$, while $`t_n\to\infty`$ and $`t_n=o(n^2)`$ select $`a_+`$.

## Interpolating in both directions of oscillation

Fix an exterior band strictly larger than $`A`$ and smaller than one. Use a smooth cutoff $`\zeta`$ supported there, equal to one on a neighborhood of $`[-A,A]`$. Use the two real coefficient maps of the [continuum comparison](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-sos-bandwidth-limit.md). Their kernels are $`\sqrt n\,\zeta(s)\phi_\nu(ns-i)`$, with $`(-1)^i`$ on the second map. The $`\phi_\nu`$ are real, even, Schwartz; their frequency windows have fourth powers that sum to one after the second is shifted back by $`\pi`$. Choose windows with the first identically one near zero and the second zero there. The two exterior images have joint trace at most the input trace. For a grid factor $`Z`$ of norm one put $`B=ZZ^{\ast}`$ and write $`\mathcal D_n(B)`$ for the grid energy minus the sum of the continuous energies of its two exterior images. The cutoffs are included exactly once in those energies. All estimates below hold with a uniform constant on each fixed proper band.

In an entry $`(i,j;k,l)`$ let $`m=i+j-k-l`$. Put $`a_1=u,a_2=v,a_3=w,a_4=u+v-w+m`$ for the four interpolation displacements in grid units, and $`D=1+\sum|a_s|`$. Both the entry integral and its point-evaluation term carry the factor $`1/n`$. For each channel, with the fourth displacement determined by the first three, its signed density is $`\prod_s\phi_\nu(a_s)`$, multiplied on the alternating channel by $`(-1)^m`$. Under this density the signed displacements $`(a_1,a_2,-a_3,-a_4)`$ are exchangeable on their affine hyperplane of sum $`-m`$: reflections use evenness and each change of three integration variables has unit absolute determinant. Each first moment thus equals $`-m/4`$ times that channel's zeroth moment, with signs reversed back on the last two slots. The sum of the two signed zeroth moments is $`\mathbf1_{m=0}`$ by Fourier inversion. Consequently **all four first moments vanish in the joint formula**, for each $`m`$. Any constant plus any linear function of the four displacements is integrated exactly at the grid point in the summed formula. All sums over $`m`$ of absolute moments of any fixed polynomial in $`D`$ are finite, by Schwartz decay and periodization.

## The three folds and a bounded representative for their error

On the plane $`s+t=u+v`$, consider first the mixed orientation $`s,u\gt 0`$ and $`t,v\lt 0`$. Twice the physical length numerator is

**(3)**

```math
1-|u-s|-|s+t|-|u-t-1| .
```

This follows from the minimum of the four magnitudes and their four complementary depths. The expression continues to give twice this **signed** minimum algebraically for the four assigned magnitudes $`s,-t,u,-v`$ on that plane even when an assigned magnitude becomes negative. Orient each pair separately by a permutation, and include the product of the two orientation signs. Freeze these choices at the grid point. For an old pair of equal signs take its formal kernel to be zero; assign the sign of label zero arbitrarily. For a mixed choice use (3), even off the sum plane, multiplying by the four separate smooth weights extending $`\zeta(s)/\sqrt{1-|s|}`$ from the assigned half-axes. Choose globally smooth bounded extensions with compact support in a fixed proper interval. Multiply by the constant of the ordered Gram convention. At $`m=0`$ the frozen kernel has the correct grid value, including at zero.

For each chamber choose a subgradient at each of the three absolute-value folds at the base point (zero at a tie). Subtract the resulting affine expansion, which costs zero by the preceding first-moment identity. Product terms involving a change of smooth weight times a change of length, and the smooth second-order remainder, have size $`O_A(D^k/n^2)`$ before the entry factor $`1/n`$, for a fixed $`k`$. At fixed $`m`$ each row and column has $`O(n)`$ partners, so these errors define a matrix of norm $`O_A(D^k/n^2)`$ by Schur's test. It is important here that the remaining errors of the three absolute values are separate and each is multiplied only by the **old**, factored weight.

The remainders of the two cross-pair folds $`u-s`$ and $`u-t-1`$ have size $`O(D/n)`$ and can be nonzero only within $`O(D)`$ grid units of the corresponding equality. At fixed $`m`$ each row and column then has $`O(D)`$ partners. Their norms including the entry factor are $`O_A(D^2/n^2)`$. The same estimates apply to each fixed orientation with separate one-slot sign indicators.

The remaining fold $`s+t`$ is constant on an entire fixed row sum $`\tau`$. Its remainder is bounded by $`CD/n`$ and is zero unless $`|\tau|\le CD`$. The column sum is $`\tau-m`$. For each such pair of sums the remaining bilinear form before the entry factor is the weighted pairing of the two matching sums of $`Z_{i,\tau-i}`$ and $`Z_{k,\tau-m-k}`$. The weights are products of bounded one-coordinate weights with the sign indicators. There is no factor of $`n`$ in its estimate, even for signed differences of feasible densities. In fact, in unit wedge coordinates the relation is

**(4)**

```math
B_{ij,kl}=B_{ik,jl}-B_{il,jk}.
```

The common conversion factor for ordered entries leaves this equality invariant, including repeated indices. With $`j=\tau-i`$ and $`l=\tau-m-k`$, each of the two terms summed over $`(i,k)`$ pairs the density against a bounded weighted partial permutation on ordered pairs. For the first term the coordinate maps $`(i,k)\mapsto(i,k)`$ and $`(i,k)\mapsto(j,l)`$ are injective, and for the second so are $`(i,k)\mapsto(i,l)`$ and $`(i,k)\mapsto(j,k)`$. Compression to antisymmetric tensors affects only the fixed convention factor. Each operator norm is bounded by the supremum of the product weights. This represents the fold error on the full linear space of feasible densities by an operator of norm $`O_A(D^2/n^2)`$ after counting $`O(D)`$ sums and inserting $`1/n`$.

Let $`H_n`$ be the sum of these frozen remainders, with the sign chosen for grid minus interpolation, integrated over the windows and multiplied by $`n^2`$. Symmetrize and restrict to the exterior space. We have $`\sup_n\|H_n\|\lt \infty`$. Only changes of physical sign between the base point and the displaced point have not been included. On those events at least one old label has magnitude $`\le D`$. The actual kernel there is $`O_A(D/n)`$ because one magnitude is at most $`2D/n`$. The formal expression obeys the same bound: each assigned magnitude can be negative by at most $`D/n`$, and one is within $`2D/n`$ of zero. On the support of its proper cutoffs the complementary depths have a fixed positive lower bound for correctly oriented magnitudes; the signed minimum identity after displacement suffices. If either expression vanishes the other still obeys its bound.

For the axis error, write $`z_i=(\sum_j\|Z_{ij}\|^2)^{1/2}`$, $`\|Z\|=1`$. At fixed $`m,i`$ the absolute output row with entries $`n^{-1}\sum_k\|Z_{k,i+j-m-k}\|`$ has $`\ell^2_j`$ norm at most $`C/\sqrt n`$, by Cauchy–Schwarz in $`k`$, then summation in $`j`$. Restricting any of the four old slots to magnitude $`\le D`$ therefore costs at most $`C_A D n^{-3/2}\sum_{|i|\le D}z_i`$ in the energy. For a normalized rank-capped grid optimizer of energy $`\lambda\gt 0`$, stationarity under coefficient variations gives

**(5)**

```math
z_i\le C_A\frac{|i|}{n^{3/2}\lambda}.
```

Indeed its row is $`1/\lambda`$ times the projection of the Gram output row onto the closed row span; the grid kernel magnitude is at most $`C_A|i|/n`$ before the entry factor. These variations preserve both the Plücker equations and the cap. In particular for every such optimizer

**(6)**

```math
n^2\mathcal D_n(B)=\mathrm{tr}(H_nB)+O_A(1/(n\lambda)).
```

For each fixed finite smooth sampled test supported away from the central axis the error in (6) is $`O_M(n^{-M})`$ for every $`M`$, without requiring stationarity: all crossing events with a nonzero column have $`D`$ of order $`n`$. This also holds after alternating modulation.

## Uniform comparison and the two-carrier limit

For (2) we also cover small heights, uniformly in the cap and bandwidth. When $`b\ge1`$, the simple wedge of the normalized uniform positive and negative profiles on magnitudes $`\lceil b/2\rceil,\ldots,b`$ gives $`\lambda\ge c_A b^2/n^2`$. Indeed these intervals have the same size $`d\ge b/2`$. At each contributing ordered mixed entry the physical length in integer units is at least $`\min(b/2,n-b)\ge c_A b`$ and the product of the four square-root depth denominators is at most $`n^2`$. The number of conserved quadruples is at least $`d^4/(2d-1)`$ by Cauchy–Schwarz on their difference counts, and the two wedge factors cost only $`d^{-2}`$ times a fixed convention factor. All contributions have the same sign. In the preceding axis-row bounds the number of summands in the absolute output row is $`2b+1`$, so its $`\ell^2`$ norm is at most $`C\sqrt b/n`$. The same improvement in the stationary row yields $`z_i\le C_A |i|\sqrt b/(n^2\lambda)`$. The full, unscaled axis error is therefore at most $`C_A b/(n^4\lambda)\le C_A/(b n^2)`$ after the window moments are summed. The zero wedge $`b=0`$ has multiplier zero. These facts prove $`\mathcal D_n(B)\le C_A/n^2`$ for all capped maximizers. For the original unit coefficient (6) gives the stronger little-oh statement for the axis part.

Cut each interpolant to width $`(b+\lceil n^\epsilon\rceil)/n`$. The discarded coefficient maps have Hilbert–Schmidt norm $`O_K(n(1+n^\epsilon)^{-K})`$ by the Schwartz bound; for fixed $`\epsilon`$ choose $`K`$ so that the trace and energy errors are $`o(n^{-2})`$. Exterior pushforward preserves feasibility and the rank cap, and the total interpolated trace is at most one before and after this cut. This proves (2).

For (1) choose the smooth cutoff inside $`(-y,y)`$, equal to one on a neighborhood of $`[-x,x]`$. At $`b=\lfloor nx\rfloor`$ let $`B_n`$ be a trace-one grid maximizer. The known zeroth-order convergence gives $`\gamma_{n,b}\to1`$. The [two-carrier reconstruction](../plateau/reconstruction.md) gives, after a subsequence, trace-norm convergence of the exterior image of $`B_n`$ in parity-cell coordinates. Its limit is $`B_0\oplus0\oplus B_1`$; $`B_\nu\ge0`$ are feasible at $`x`$, their traces sum to one, and each nonzero normalized component is in $`\mathcal O_x`$. In these coordinates a smooth fixed profile $`f`$ sampled by $`n^{-1/2}f(i/n)`$ converges strongly to $`(f,0)`$; its alternating sample converges to $`(0,f)`$. Smooth profiles supported strictly inside $`(-x,0)\cup(0,x)`$ suffice by density to approximate each $`B_\nu`$ by finite coefficient compressions in trace norm. These approximants are genuine unnormalized feasible densities. Their normalized or unnormalized ordinary and alternating samples fit in the grid band eventually. Thus for any such fixed approximants $`F_0,F_1`$, the trace-norm difference between $`B_n`$ and the sum of their sampled densities has limsup at most $`\sum_\nu\|F_\nu-B_\nu\|_1`$ along the chosen subsequence.

For a fixed smooth finite test $`F`$, sampling followed by the matching interpolation channel returns the original profiles to arbitrary algebraic order in $`L^2`$; the other channel tends to zero to that same order. This follows by Poisson summation, because the frequency windows are constant near zero after demodulation and the profiles have rapidly decreasing Fourier transforms. The cutoff is one on their support. Alternating both slots simply exchanges the matching channel and preserves grid energy by the fixed-sum relation. Hence on either sample $`n^2\mathcal D_n\to c(F)`$ by the [signed three-fold quadrature](../critical/profiles.md). The functional on such tests is linear, with $`|c(F)-c(F')|\le C_A\|F-F'\|_1`$ for feasible differences: apply the bounded $`H_n`$ to their two samples and use (6) in its smooth-test version. It therefore extends uniquely to the trace-norm closure. For an optimizer this extension agrees with its known signed quadrature coefficient. To see this explicitly, in raw mixed coordinates let $`q(u,w)=\sqrt2 Z(u,-w)/\sqrt{(1-u)(1-w)}`$, let $`Rq(u,w)=q(1-w,1-u)`$ with zero extension, and put $`q_e=(q+Rq)/2`$. The formula is

**(7)**

```math
12c(B)=2\|q_e\|_2^2+\left\|\int_0^1q(t,t)\,dt\right\|^2.
```

The first term is a bounded trace pairing on a proper band. The second term is also a bounded trace pairing on feasible densities. Apply (4) in a common finite orthonormal basis on the two sign spaces of positive magnitudes, with the raw weights absorbed by a bounded coefficient multiplier; the paired-coordinate sum becomes two partial permutations of norm at most a convention constant. Under increasing finite partitions the two permutations converge strongly (they are the exchanged identity pairings with the finite projections in each slot). On a continuous raw factor, the paired-coordinate sum converges to its diagonal integral by uniform continuity, using cell indicators divided by the square root of cell length. Both the stationary optimizer and smooth finite tests have such representatives. This proves the identification. On $`\mathcal O_x`$ compactness and (7) give existence of the stated maximum.

The boundedness of $`H_n`$ now permits trace-norm approximation first and then removal of the smooth finite test spaces. Thus $`n^2\mathcal D_n(B_n)\to c(B_0)+c(B_1)`$ along the subsequence. Both continuously interpolated energies sum to at most one on the unit band $`y`$. This proves the upper bound in (1). For the lower bound take an optimizer realizing $`c_{\ast}(x)`$, sample with the low window of width $`\lfloor n/20\rfloor`$ and cut at $`\lfloor nx\rfloor`$. The cutoff energy and trace deficits are $`O(n^{-3})`$ before sampling, by the [Fourier estimate](../endpoints/rank-rate.md); signed quadrature gives $`c(B)n^{-2}+o(n^{-2})`$. At the grid cut the row at distance $`t`$ from an endpoint is $`O_B(t^{3/2})`$. The stationary crop estimate costs $`O_B(n^{-4}+(n^{-5/4}+n^{-1})n^{-5/2})=o(n^{-2})`$ including rounding. [Boundary crop estimate](../endpoints/rank-rate.md#moving-the-cut-inside-the-old-band) This yields the opposite inequality in (1). Equality throughout the limiting upper bound forces each nonzero carrier to maximize (7).

## Values on the plateau and the doubling comparison

More precisely, at $`b=\lfloor nx\rfloor`$ the two-carrier limits of sequences with $`\gamma_{n,b}-E_n(B_n)=o(n^{-2})`$ are exactly the mixtures on the two pure carriers of optimizers maximizing (7). For the upper inclusion, (6) was stated for exact optimizers. For arbitrary tests at this finer accuracy one also needs an estimate on their central rows. This follows directly by deleting a central coefficient set. For a single-label deletion the two-slot-deleted component is zero by antisymmetry, and the feasible compression has energy at most $`\gamma_{n,b}`$ times its trace. The Gram rows through the removed label $`i`$ have norm $`O_A(|i|/n^{3/2})`$ on every normalized input. On expanding the deficit before and after deletion, and using positivity of the Gram, one obtains, with $`d=\gamma_{n,b}-E_n(B_n)`$ and $`\lambda=\gamma_{n,b}`$,

**(8)**

```math
2\lambda z_i^2\le d+C_A|i|n^{-3/2}z_i.
```

Indeed the removed mass is $`2z_i^2`$ and the energy loss is at most twice the absolute pairing of the original Gram output with the removed tensor. Thus $`z_i=O_A(\sqrt d+|i|n^{-3/2})`$ near unit height. In the axis estimate this makes the scaled omitted term $`O_A(\sqrt{nd}+1/n)=o(1)`$. All remaining terms pass to the limit exactly as for optimizers. Conversely recover each maximizing $`B`$ by the low-window samples with the final band crop used in the lower bound. Their two-cell embeddings converge in trace norm to $`B`$ in the first carrier and zero in the other. To check this, approximate by finite smooth compactly supported coefficient compressions; the normalized sampling maps before the final crop are uniformly bounded by the exact low-frequency quadrature, and convergence for each fixed smooth profile is the cell Riemann limit. The old-band crop removes vanishing mass. Modulating by $`(-1)^i`$ recovers the second carrier and leaves the grid energy unchanged. Mixing the two independent recoveries with the prescribed probabilities gives the desired $`o(n^{-2})`$ sequence by (1). The argument does not require that every maximizing mixture occur as the limit of **exact** finite optimizers.

Equivalently, in the common parity-cell trace-norm space, the functionals $`n^2(1-E_n)`$ (set to $`+\infty`$ off the embedded feasible densities) have a sequential $`\Gamma`$-limit. Its value is $`-c(B_0)-c(B_1)`$ on every mixture of two pure-carrier unit optimizers at $`x`$, and $`+\infty`$ elsewhere. Their bounded sublevels are relatively compact along sequences $`n\to\infty`$. Indeed a sequence with bounded-above scaled deficit has $`d=O(n^{-2})`$ by (1). The deletion estimate removes the entire axis contribution, and interpolation has total continuous energy at most one. These give the lower-limit inequality on its compact subsequences. The same individual samplers and convex mixtures recover each pair, whether or not the components maximize $`c`$. This statement concerns fixed $`x`$ with a right unit collar and uses no compactness of the unit sphere of arbitrary grid tensors.

The function $`c_{\ast}(x)`$ is nondecreasing, since an old unit optimizer remains optimal on any wider unit band. It is right-continuous before the right endpoint: a sequence of maximizing optimizers on decreasing radii is compact on a common proper unit band, the limit is supported on the limiting band, and (7) passes to the limit. For any $`b_n/n\to x`$ with a strict unit collar to the right the same upper argument gives $`\limsup n^2(\gamma_{n,b_n}-1)\le c_{\ast}(x)`$. At fixed $`x`$, or whenever $`b_n\ge\lfloor nx\rfloor`$ with $`b_n/n\to x`$, the limit equals $`c_{\ast}(x)`$. At interior continuity points the same holds for approach from either side by testing optimizers from strictly narrower bands. At every fixed $`x`$ covered by (1),

**(9)**

```math
n^2\big(\gamma_{n,\lfloor nx\rfloor}-\gamma_{2n,\lfloor2nx\rfloor}\big)
\longrightarrow \tfrac34 c_{\ast}(x)\gt 0.
```

This compares **optimized values at a fixed proportion**. The signs of the two original finite polynomials there are both eventually non-SOS. It leaves open the increment of the largest passing integer bandwidths, since that increment compares moving proportions close to the left endpoint.

## Selecting the two endpoints using all ranks

Fix $`a_-\le x\lt a_+`$. Let $`0\le w_n=o(n^{2/3})`$ and $`k_n=\lfloor nx-w_n\rfloor`$. For any positive sequence $`L_n\to\infty`$, the rank cap $`r_n=\lceil n^{4/5}L_n\rceil`$ gives the full second-order coefficient, including at $`x=a_-`$:

**(10)**

```math
\lim_n n^2\big(g_{n,r_n}(k_n)-1\big)=\lim_n n^2\big(\gamma_{n,k_n}-1\big)=c_{\ast}(x).
```

The upper bound follows from bandwidth monotonicity and (1), without a left-continuity assumption on $`c_{\ast}`$. For the lower bound choose $`B\in\mathcal O_x`$ maximizing (7). The corrected Fourier tail in one coefficient slot has norm $`O_B(M^{-5/2})`$, and the mass in boundary strips of thickness $`h`$ is $`O_B(h^6)`$. The geometric hypothesis $`15/16\lt x\lt y\lt 1`$ follows from the certified lower bound for $`a_-`$ and the unit collar. We use these estimates in the earlier construction that spatially crops the input before applying the finite Fourier map. [Cusp and boundary estimates](../inward-sampling/README.md) · [Crop-before-filter construction](../inward-sampling/second-derivative.md)

Take $`K=\lfloor n/40\rfloor`$, $`M=\lceil n^{2/5}\min(L_n^{1/4},\log(n+1))\rceil`$ and $`h=\max(2(w_n+1)/n,n^{-7/20})`$. First multiply by a smooth coefficient cutoff supported in $`[-x+2h,x-2h]`$, then apply the cusp-preserving finite Fourier map. Stationarity and the four-label identity for this map and its adjoint bound the absolute error in continuous energy minus trace by $`C_B(M^{-5}+K^{-3}+h^6)=o(n^{-2})`$. Indeed $`M/n^{2/5}\to\infty`$ and $`h=o(n^{-1/3})`$. The factors converge in $`H^1`$, since the derivative falling on the spatial cutoff costs squared norm $`O(h^{-2}h^6)`$. Signed quadrature therefore retains $`c_{\ast}(x)n^{-2}+o(n^{-2})`$. The final crop to $`k_n`$ deletes only nodes at distance at least $`h`$ from the initial support. We have $`Mh\ge n^{1/20}`$ eventually. Schwartz decay and the fixed positive distance from the central cusp make the cost of this deletion $`o(n^{-2})`$. The rank is $`O(M^2)\le r_n`$ eventually, and the trace tends to one. These estimates give the lower bound in (10). At $`w_n=\rho n^{2/3}`$ with $`\rho\gt 0`$ sufficiently small and fixed, the cusp theorem gives strict separation. The exact coefficient in (10) is established for $`w_n=o(n^{2/3})`$.

Let $`s_n(t)`$ be the largest half-bandwidth with $`\gamma_{n,b}\le1+t/n^2`$, for a fixed real $`t\ge0`$. For $`x\in[a_-,a_+)`$ define $`c_{\ast}(x)`$ as in (1). If the unit interval is nondegenerate, then

**(11)**

```math
\sup\big(\{a_-\}\cup\{x\in[a_-,a_+):c_{\ast}(x)\lt t\}\big)
\ \le\ \liminf_n s_n(t)/n\ \le\ \limsup_n s_n(t)/n\ \le\
\inf\big(\{a_+\}\cup\{x\in[a_-,a_+):c_{\ast}(x)\gt t\}\big).
```

Indeed each fixed strict test in (1) gives its eventual finite sign; strictly below or above the entire unit interval the zeroth-order convergence suffices. If the unit level is a singleton, every such threshold converges to that single point. In particular each $`0\le t\lt \pi^2/12`$ selects $`a_-`$. For a proper rational $`A`$ with $`a_+\lt A`$, every $`t\gt 1/[4(1-A)^2]`$ selects $`a_+`$. For this upper bound rescale both coefficient slots by $`(1-|s|)^{-1/2}`$ on the band. The trace of this raw density is at most $`(1-A)^{-2}`$. Its total mixed mass is $`\|q\|^2`$. The squared matched diagonal sum in (7) is bounded by its full trace: in an orthonormal matched partition basis, use (4) on each off-diagonal pair and $`2|\langle u,v\rangle|\le\|u\|^2+\|v\|^2`$; the two pure families and the nonmatching mixed family of unit wedge labels occur once each. Pass to the diagonal integral as above. Thus $`12c(B)\le3(1-A)^{-2}`$. Both signs in (11) are strict; the result does not choose between points where $`c_{\ast}(x)=t`$.

There is a parameter-free scale distinction. If $`t_n\ge0`$, $`t_n\to\infty`$ and $`t_n/n^2\to0`$, the threshold with coefficient $`1+t_n/n^2`$ always converges after division by $`n`$ to $`a_+`$. At every fixed point of the unit interval before its right end, (1) provides eventual passage. Proper points strictly above it eventually fail. Below it a singleton is handled by ordinary convergence. In contrast, any nonnegative sequence with $`\limsup t_n\lt \pi^2/12`$ selects $`a_-`$. These are full Gram tests on the original finite spaces. The coefficient $`1`$ itself corresponds to $`t_n=0`$.

In fact $`c(B)\ge13\pi^2/128\gt 1`$ at every optimizer used in (1). The two signed one-coordinate marginals have total mass one. The Plücker matching estimate with this shared mass bounds the first sine mode on each fixed lag; all the remaining modes have at most one ninth of its eigenvalue. The resulting one-dimensional integral has an upper bound $`11/32`$ certified by rational interval arithmetic. Thus every nonnegative tolerance sequence with $`\limsup t_n\lt 13\pi^2/128`$ selects $`a_-`$, including the fixed choice $`t_n=1`$. [Proof and finite certificate](unit-lag-bias.md) · [Two endpoint thresholds with a common rank cap](README.md)
