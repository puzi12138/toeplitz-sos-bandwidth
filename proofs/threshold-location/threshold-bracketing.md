# A terminating interval search for the Toeplitz SOS threshold

**English** · [简体中文](threshold-bracketing.zh-CN.md) · [Threshold bounds](toeplitz-threshold-location.md) · [Rational step profiles](step-fem.md)

Let $`\gamma(a)`$ be the continuous real sum-of-squares (SOS) multiplier at bandwidth ratio $`a`$. The original polynomial corresponds to multiplier one. Write $`[a_-,a_+]=\{a:\gamma(a)=1\}`$. The [limit theorem](../toeplitz-sos-threshold-selection.md) identifies $`a_-`$ with the limit of the largest finite-order SOS half-bandwidth divided by the order.

**Theorem.** A rational search returns $`p\lt a_-\le a_+\lt q`$ with $`q-p\lt 799/100000`$. The search also terminates for any prescribed positive rational tolerance strictly greater than $`a_+-a_-`$. The constants give a termination guarantee. The search has yet to produce numerical endpoints at that tolerance.

## Effective estimates for the lower-side test

Fix a rational $`p\in(0,1)`$ and choose a rational $`a'\in(p,1)`$. Work on the coefficient circle of length $`L=5`$. An even cutoff $`\zeta`$ equals one on $`[-p,p]`$, decreases linearly on each side to zero at $`\pm a'`$, and vanishes off $`[-a',a']`$. In the normalized coefficient space, $`C_\zeta`$ is the half-commutator Gram on the circle with one cutoff factor in each of its four slots. Its three-variable kernel is $`H(s,t,u)=K_\zeta(s,t,u,s+t-u)`$, where the last variable is taken modulo $`L`$. On the cutoff support the fixed-sum constraint agrees with its ordinary real counterpart because $`4a'\lt L`$.

Put $`c=1-a'`$. The kernel has an upper bound $`H_0`$ in absolute value and a maximum-coordinate Lipschitz bound $`H_1`$ given by

```math
H_0=\frac{1}{2c^2},\qquad
H_1=3\left(2c^{-3}+\frac{4H_0}{a'-p}\right).
```

The signed minimum of the absolute coordinates and their depths vanishes at changes of sign. On each smooth piece, the square-root depth weights are bounded away from zero by $`\sqrt c`$. The product rule gives $`2c^{-3}`$ for the Lipschitz contribution of the uncut kernel and $`4H_0/(a'-p)`$ from the four cutoffs. Substituting the fourth coordinate costs at most the factor three. The zero extension makes these estimates valid on the torus. [Kernel and real two-window inequality](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-dual-compactness.md)

For integer $`d\ge1`$, let $`M=\lfloor d/2\rfloor+1`$ and smooth $`H`$ with the product of the normalized squares of the Fejér kernel $`F_M`$. In angle coordinates,

```math
F_M(\theta)\le\min\left(M,\frac{\pi^2}{M\theta^2}\right),\qquad
\int_{-\pi}^{\pi}F_M(\theta)^2\,\frac{d\theta}{2\pi}
=\frac{2M^2+1}{3M}.
```

Splitting the moment integral at $`1/M`$ bounds the first absolute moment in physical coordinates by $`50L/M`$. The resulting trigonometric polynomial has coordinate degree at most $`d`$, sup norm at most $`H_0`$, and sup-norm error at most $`300LH_1/d`$. The operator acts separately on fixed-sum fibers. A uniform kernel error $`\eta`$ there gives operator error at most $`L\eta`$ by the Schur bound. Taking the real self-adjoint part and compressing to antisymmetric tensors preserves the error bound

```math
s_d=\frac{300L^2H_1}{d}.
```

The Fourier matrix entry from the pair $`(k,m)`$ to $`(i,j)`$ involves the frequencies $`m-i,m-j,k-m`$. A nonzero entry therefore has all four indices within $`2d`$ of each other. This property survives symmetrization and antisymmetric compression. Every row and column has at most $`(4d+1)^2`$ entries, each of modulus at most $`LH_0`$.

Choose even Lipschitz windows $`l,h`$ with $`l=1`$ on $`[-1,1]`$, $`l=0`$ off $`(-2,2)`$, and $`l^4+h^4=1`$. Normalize the linear transition and its complement by their fourth-power norm. The norm before normalization is at least $`2^{-3/4}`$, which gives Lipschitz constants below ten. For integer $`N\gt 2d`$, each window acts at frequency $`k`$ by $`l(k/N)`$ or $`h(k/N)`$. In each product of four window factors, replace the other three arguments by the first one. The replacement costs at most $`120d/N`$ over the two products, and the resulting fourth powers sum to one. The resulting operator error is at most

```math
t_{d,N}=\frac{120LH_0(4d+1)^2d}{N}.
```

Every nonzero high-window entry has indices of one sign. On real tensor inputs the two signs give equal quadratic values. The real low-frequency coefficient map $`E_0=\zeta l(D/N)`$ takes values in the real span $`U_N`$ of $`\zeta`$ times trigonometric polynomials of degree at most $`2N`$. Here $`D`$ is the integer Fourier index. The high-frequency map is $`E_1=\sqrt2\,\zeta P_+h(D/N)`$ into the complex profile space regarded as real, with $`P_+`$ the positive-frequency projection. The map from the real wedge of that target into its complex wedge takes $`u\wedge_{\mathbb R}v`$ to $`u\wedge_{\mathbb C}v`$. The two factors $`\sqrt2`$ give a factor four in the squared commutator energy. Multiplying this pulled-back Gram by $`1/2`$ therefore reproduces the sum of the two sign contributions.

For the uncut $`E_1`$, its real norm on a real input equals that of $`h(D/N)`$. The cutoff is a contraction. The fourth-power identity and Cauchy–Schwarz give

```math
l(i/N)^2l(j/N)^2+h(i/N)^2h(j/N)^2\le1 .
```

Thus the two real exterior maps share a squared norm budget at most one. The low tensor window and the two same-sign high tensor windows satisfy the same budget. Replacing the approximant by $`C_\zeta`$ before and after windowing costs at most $`2s_d`$.

The full-band complex estimate gives a uniform bound on half of the complex multiplier,

```math
\max\left\{4(1-\sqrt{3/5}),\log(5/2),3/4\right\}\lt 23/25 .
```

Indeed $`3/5\gt (77/100)^2`$ and $`\sum_{j=0}^5(23/25)^j/j!\gt 5/2`$. Push any finite positive trace-one Plücker dual through the exterior squares of the two real coefficient maps. Each remains feasible on the corresponding finite-dimensional image because exterior squares preserve decomposability. The trace budget and the kernel error imply

**(1)**

```math
\gamma(p)\le\max\{\gamma(U_N),23/25\}+2s_d+t_{d,N}.
```

[Complex multiplier bound and window norm estimates](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-dual-compactness.md)

## The strict lower and upper tests

For the **lower-side test**, the cutoff trigonometric basis of $`U_N`$ has a positive definite coefficient metric because trigonometric polynomials are linearly independent on the open interval where $`\zeta=1`$. In the corresponding wedge basis, denote the metric by $`D_U`$ and the half-commutator Gram by $`C_U`$. Their entries are computable by interval integration with explicit Lipschitz bounds. A rational multiplier $`\mu`$ is a strict upper certificate for the low-frequency multiplier if a rational Plücker correction $`P`$ makes $`\mu D_U-C_U+P`$ positive definite. Enumeration of rational corrections and refinements of the integration enclosures finds one whenever $`\mu\gt \gamma(U_N)`$. To see this, use a smaller feasible multiplier, add the positive metric margin, and approximate the correction in the rational linear space of Plücker relations.

For example, enumerate integers $`k\ge5`$. Choose $`a'_k=p+(1-p)2^{-k-1}`$ and choose $`d,N`$ so that $`N\gt 2d`$ and $`2s_d+t_{d,N}\le2^{-k}`$. Search the $`k`$-th low-frequency problem at $`\mu_k=1-2^{1-k}`$. Any success gives $`\gamma(p)\lt 1`$ by (1). If $`\gamma(p)\lt 1`$, then $`\gamma(U_N)\le\gamma(a'_k)`$ and $`\gamma(a'_k)\to\gamma(p)`$. For some $`k`$ the inequality $`\mu_k\gt \gamma(U_N)`$ holds. Interleaving the searches therefore halts with a lower-side certificate exactly in the strict regime $`\gamma(p)\lt 1`$.

For the **upper-side test**, enumerate rational interval partitions and positive semidefinite rational Plücker duals on their step-profile spaces. The half-commutator Gram and the metric are rational, and a strict objective above one certifies $`\gamma(q)\gt 1`$. The [step-profile proof](step-fem.md) establishes that such a certificate exists for each rational $`q`$ with $`\gamma(q)\gt 1`$. Interleave the enumeration of partitions with that of rational matrices so every candidate receives a finite test.

## Using step-profile Grams on both sides

The lower-side search can also use the exact rational integration from the upper-side test. Let $`S_\Delta`$ be the step-profile space in the normalized coordinates for a rational partition of $`[-a',a']`$ of mesh size $`\Delta`$. The projection $`Q_\Delta`$ is the interval-constant projection in the raw profile coordinates with weight $`1-|s|`$, transported to the normalized space. Let the coefficient metric of the cutoff trigonometric basis have lower bound $`bI`$, let the basis have $`m`$ entries, and let their raw profiles have a common Lipschitz bound $`J`$. The bound $`b\gt 0`$ follows by effective integration and strict positive definiteness. The cutoff slopes, lower depth bound, and trigonometric derivatives give $`J`$. Comparing to the midpoint value on each interval gives

```math
\|(I-Q_\Delta)|_{U_N}\|\le\Delta J\sqrt{m/b}=:\epsilon_\Delta .
```

In fact the raw metric has total mass at most one and Cauchy–Schwarz bounds the sum of the absolute basis coefficients by $`\sqrt{m/b}`$ times the normalized norm.

The exterior-square maps of the projection and the original inclusion are contractions and differ by at most $`2\epsilon_\Delta`$. The half-commutator Gram has norm at most $`LH_0`$. Pushing a test into $`S_\Delta`$ and using the operator norm to bound the change in its objective gives

```math
\gamma(U_N)\le\gamma(S_\Delta)+4LH_0\epsilon_\Delta .
```

Add $`4LH_0\epsilon_\Delta`$ to the error in (1). Choosing $`\Delta`$ small and reserving part of the strict margin for this extra term gives the same termination argument as before. In the raw interval basis, both Grams in the finite certificate then come from the rational integration in the [step-profile proof](step-fem.md).

## Termination at the stated tolerance

Let $`U\lt 1`$ be the ratio with $`\gamma(U)\gt 1`$ given by the [strict corner certificate](selection-explicit-corner.md). Continuity gives $`a_+\lt U`$. The [fixed-band comparison](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-fixed-band-order.md) places $`a_-`$ at or above $`99201/100000`$ whenever $`a_-\lt a_+`$. It follows that every positive length of the unit level is strictly below $`U-99201/100000\lt 799/100000`$. A singleton has length zero.

For a rational tolerance $`\epsilon\gt a_+-a_-`$, there exist rational $`0\lt p\lt a_-\le a_+\lt q\lt 1`$ with $`q-p\lt \epsilon`$. Interleave the two strict tests for all rational pairs of width less than $`\epsilon`$. Every returned pair is correct by monotonicity and continuity. There is a pair for which both tests terminate, so the interval search terminates. If the unit level has positive length, the left endpoint at arbitrarily small tolerances remains a separate problem.
