# The full-width limit of the Toeplitz SOS multiplier

**English** · [简体中文](README.zh-CN.md) · [Finite-order error bounds](error.md) · [PDF](../../pdf/toeplitz-full-width-limit.pdf)

## The endpoint theorem

For real Toeplitz matrices of order $`n`$ and half-bandwidth $`b`$, let $`\gamma_{n,b}`$ be the least $`m\ge0`$ for which

```math
m\bigl(\|X\|_F^2\|Y\|_F^2-\langle X,Y\rangle_F^2\bigr)
-\tfrac12\|XY-YX\|_F^2
```

is a sum of squares in the real coefficients. Thus the original question uses $`m=1`$. On the physical interval $`(0,1)`$ take the kernel $`T(f)(u,v)=f(u-v)/\sqrt{1-|u-v|}`$ with $`f`$ supported in $`[-a,a]`$. This identifies the coefficient metric with $`L^2(ds)`$. Let $`\gamma(a)`$ be the least multiplier giving SOS on every finite-dimensional real coefficient subspace. The established interior limit gives $`\gamma_{n,b_n}\to\gamma(a)`$ whenever $`b_n/n\to a\lt 1`$. Put $`\Gamma=\sup_{0\le a\lt 1}\gamma(a)`$ and set $`\gamma(1)=\Gamma`$. [Interior multiplier theorem](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-sos-bandwidth-limit.md)

**Theorem.** This extension equals the least SOS multiplier on all finite coefficient subspaces of the full continuous band. It satisfies

```math
\lim_{n\to\infty}\ \max_{0\le b\le n-1}
       |\gamma_{n,b}-\gamma(b/n)|=0 .
```

In particular the limit is $`\Gamma`$ for every $`b_n/n\to1`$, including fixed or varying $`n-b_n=o(n)`$. For every $`L\gt 0`$, set $`a_L=1-e^{-L}/2`$. If $`k`$ is the unique root in $`(0,\pi/L)`$ of $`k\tan(kL/2)=1/2`$, then

```math
0\le\Gamma-\gamma(a_L)\le
\Delta(L):=4-\frac{1}{1/4+k^2}
\lt \frac{16\pi^2}{L^2+4\pi^2}.
```

Using the Plücker relations gives the additional bound

```math
\Gamma-\gamma(a_L)\le \frac{C_{\ast}}{L^2},\qquad
C_{\ast}=\frac{512\pi^2}{64-\sqrt{15}}\lt 85 .
```

A certified trace-one full-width dual of energy at least $`1+\delta`$, with $`\delta\gt 0`$, therefore implies $`\gamma(a_L)\gt 1`$ for $`L=\sqrt{85/\delta}`$. The same implication holds if $`\limsup_n\gamma_{n,n-1}\ge1+\delta`$. By continuity the unit level has right endpoint $`a_+\lt 1-e^{-\sqrt{85/\delta}}/2`$, so this also bounds its left endpoint $`a_-`$. A new numerical bound on $`a_-`$ by this route would require a certified value of $`\delta`$ large enough to improve the existing bracket. [Unit-level endpoints and bandwidth limit](../toeplitz-sos-threshold-selection.md)

## Localizing feasible duals on the depth axis

Use the depth $`p=1-|s|\in(0,1)`$ on each sign in the continuum and $`p=n-|i|`$ for a noncentral finite diagonal. Work in normalized coefficient coordinates with Lebesgue or counting measure. The finite central diagonal commutes. Projecting it away leaves the energy unchanged and can only reduce a feasible dual's trace. It can thus be omitted from the multiplier calculation.

On each finite coefficient test, a dual $`B`$ is positive semidefinite on the exterior square and annihilates every Gram relation vanishing on simple wedges. Its energy is $`\mathrm{tr}(CB)`$, where $`C`$ represents half the commutator norm squared. The multiplier is the supremum of this energy for trace one. Indeed, an SOS of the deficit consists of squares of alternating bilinear forms. The Gram cone modulo relations is closed in each finite dimension since the wedge diagonals are fixed by the polynomial and control all entries of a positive Gram. The finite-dimensional dual formula follows by separation. For the continuum take the supremum over all finite coefficient spaces.

The natural operator $`C`$ acts only on mixed wedges, oriented with the positive label first. At positive depth difference of absolute value $`g`$ its two pairs have depths $`(p,p+g),(r,r+g)`$ in one of the two possible orders. The raw length is $`\min(p,r,N-p-g,N-r-g)`$, with $`N=1`$ or $`N=n`$. The normalized kernel is nonnegative and satisfies

```math
0\le K_g(p,r)\le
\frac{\min(p,r)}{\sqrt{p(p+g)\,r(r+g)}}
=\frac{1}{\max(p,r)\sqrt{(1+g/p)(1+g/r)}} .
```

The zero lag in the discrete case obeys the same formula with $`g=0`$. The factors arise by normalizing the four shifts; their commutators have opposite end intervals, and the factor $`1/2`$ cancels the two equal interval lengths. The two lag signs are separate fibers. A Schur bound with weight $`p^{-1/2}`$ gives $`\|C\|\le4`$, also at full width. In the integer case the row majorant $`(p/r)^{1/2}/\max(p,r)`$ is decreasing in $`r`$ and its integer sum is bounded by its integral. Compactly supported depth cutoffs approximate every finite list of full-width profiles in coefficient norm. Their metrics and commutators converge, proving by finite-dimensional closedness that $`\Gamma`$ is the full-width multiplier. [Four-label kernel with its normalization](../rational-bracket/depth-transfer.md)

Let $`\chi`$ be a bounded nonnegative window on the log-depth line supported in an interval of length $`L`$, with $`\int\chi^4=1`$. For $`h\in\mathbb R`$ multiply each signed coefficient at depth $`p`$ by $`\chi(\log p-h)`$. Denote the coefficient map by $`D_h`$, and set $`B_h=(\Lambda^2D_h)B(\Lambda^2D_h)^{\ast}`$. Each $`B_h`$ is feasible because the pullback of a Gram relation vanishes on simple wedges. By Cauchy–Schwarz, $`\int\chi(x-h)^2\chi(y-h)^2\,dh\le1`$. Applying this pointwise to a factorization of $`B`$ gives

```math
\int\mathrm{tr}B_h\,dh\le\mathrm{tr}B .
```

The integrated energy has the natural kernel multiplied by the overlap $`\Phi=\int\prod_{j=1}^4\chi(x_j-h)\,dh`$, where $`x_j`$ are the four log depths. Hölder gives $`0\le\Phi\le1`$. Fubini follows first for bounded compactly supported tensors, then by the kernel majorant and the trace bound, also for the discontinuous window used below.

For an even log-concave $`\chi`$ centered at zero, write $`D=\max_jx_j-\min_jx_j`$ and $`F=\chi^2`$. Then

```math
\Phi\ \ge\ A_F(D):=\int F(x)F(x-D)\,dx .
```

For $`D\gt 0`$, log concavity bounds the product below by a product of the two endpoint translates to exponents $`\theta`$ and $`4-\theta`$, with $`1\le\theta\le3`$. Its integral is symmetric in these exponents by reflection. Cauchy–Schwarz applied to the two reflected products bounds the integral below by its value at $`\theta=2`$. The statement remains true where an endpoint translate is zero and is exact at $`D=0`$.

## Continuum error and relocation

On the half of a lag fiber with $`r\ge p`$, the log diameter is $`D=\log(r+g)-\log p`$. Change the output coordinate to $`x=\log p`$ and the input coordinate to $`y=\log(r+g)`$. The two unitary changes multiply the kernel by $`\sqrt{p(r+g)}`$. It is therefore bounded by $`p/\sqrt{r(p+g)}\le\sqrt{p/(r+g)}=e^{-(y-x)/2}`$ on $`y\ge x`$. By domination by convolution, the norm of the localization error on this half is at most $`\int_0^\infty e^{-t/2}(1-A_F(t))\,dt`$. The other half is its adjoint. After extending $`F`$ by zero from its length-$`L`$ support and using $`\|F\|_2=1`$, the total error is at most

```math
4-\langle F,G_LF\rangle,\qquad
(G_LF)(x)=\int_{-L/2}^{L/2} e^{-|x-y|/2}F(y)\,dy .
```

Take $`F(x)`$ proportional to $`\cos(kx)`$ on that interval and zero outside, with the $`k`$ of the theorem. It is positive on the closed interval, and $`\sqrt F`$ extended by zero is an even log-concave window. The function $`G_LF`$ solves $`-u''+u/4=F`$ with $`u'(-L/2)=u(-L/2)/2`$ and $`u'(L/2)=-u(L/2)/2`$. The root equation gives these conditions for $`F`$ from inside the interval. Uniqueness, by integration of the homogeneous equation against its solution, gives $`G_LF=F/(1/4+k^2)`$. The left side of the root equation strictly increases from zero to infinity. Since $`\Delta(L)=16k^2/(1+4k^2)`$ and $`k\lt \pi/L`$, the stated rational function of $`L^2`$ follows. In particular,

```math
\mathrm{tr}(CB)\le\int\mathrm{tr}(CB_h)\,dh+\Delta(L)\mathrm{tr}B .
```

Let $`P`$ be the upper depth of the window after intersecting its supporting interval with $`(0,1)`$, ignoring empty intersections. Its occupied depths lie between $`Pe^{-L}`$ and $`P`$. If $`P\gt 1/2`$, they are already in $`[e^{-L}/2,1]`$. If $`P\le1/2`$, dilate both signed depth axes by $`1/(2P)`$ to put the upper depth at $`1/2`$. Before and after dilation the complementary depths do not enter the minimum, so the pure depth normalization and the commutator scale together. Explicitly, in normalized $`L^2(dp)`$ coordinates the unitary dilation by $`s`$ sends $`f(p)`$ to $`s^{-1/2}f(p/s)`$. The natural kernel scales by $`s^{-1}`$, its three integration variables by $`s^3`$, and the four coefficient factors by $`s^{-2}`$. The energy and the exterior trace are preserved. In either case $`\mathrm{tr}(CB_h)\le\gamma(a_L)\mathrm{tr}B_h`$. Integrate and take the supremum over the original tests to obtain the claimed continuum estimate.

## The additional gain from the Plücker relations

Use the even window with $`F=\chi^2`$ proportional to $`\cos(\pi x/L)`$ on $`[-L/2,L/2]`$ and zero outside. Its zero extension has $`\|F'\|_2=\pi/L`$, with $`\|F\|_2=1`$. The overlap bound and the $`L^2`$ translation inequality give

```math
0\le W:=1-\Phi\le1-A_F(D)\le hD^2,\qquad h=\pi^2/(2L^2).
```

The energy lost upon integration of the windows is represented on mixed tensors by the natural kernel times $`W`$. On half of each fixed-lag fiber the two log-coordinate changes used above dominate its absolute kernel by $`h t^2 e^{-t/2}`$, where $`t=y-x\ge0`$. Its integral is $`16h`$. Including the adjoint half gives norm at most $`32h`$. For a trace-one feasible dual let $`s`$ be the trace of its mixed block. The energy loss is at most $`32hs`$.

For a second estimate, orient mixed wedges with the positive label first and each pure wedge by increasing depth. Denote their coordinates by $`Z,A,B`$, respectively. Transfer the exact kernel times $`W`$ using

```math
Z_{p,q}Z_{p+g,q+g}
=Z_{p,q+g}Z_{p+g,q}+A_{p,p+g}B_{q,q+g}\qquad (g\gt 0).
```

All three terms have the same four depths, the same $`W`$, and the same normalized length kernel. The two orders of the original entries give the two receiving orders on the mixed side and the two off-diagonal blocks on the pure side. The pure cross kernel at fixed gap is bounded in norm by $`32h`$ by the preceding log-coordinate estimate. Its self-adjoint block with its adjoint on the opposite side has the same norm. The transfer identity holds first on bounded compactly supported simple wedges. All three operators are bounded by the estimates here, so the identity holds on all simple wedges by density. Its compression to any finite-dimensional coefficient space is a Gram relation and pairs to zero with every feasible dual there. This permits signed dual entries and arbitrary ranks. [Four-depth transfer and orientation](../rational-bracket/depth-transfer.md)

It remains to estimate the receiving mixed kernel at fixed sum $`u`$. Write its two pairs as $`(ux,u(1-x))`$ and $`(uy,u(1-y))`$. After the unitary change of scale, the folded length divided by the four-depth normalization is at most $`m/\sqrt{x(1-x)y(1-y)}`$, where $`m=\min(x,1-x,y,1-y)`$ and $`D=\log((1-m)/m)`$. Enlarge the domain to the unit square. The Hilbert–Schmidt norm squared of this majorant times $`D^2`$ is

```math
\begin{aligned}
8\int_0^{1/2}\frac{x}{1-x}\log^5\!\frac{1-x}{x}\,dx
 &=8\int_0^\infty \frac{v^5}{(1+e^v)^2}\,dv
\\  &\lt 8\int_0^\infty v^5 e^{-2v}\,dv=15 .
\end{aligned}
```

Indeed, symmetry reduces the square to $`0\lt x\lt y\lt 1/2`$, where the integral of $`1/[y(1-y)]`$ from $`x`$ to $`1/2`$ supplies one logarithm. Thus the transferred energy loss is at most $`h[\sqrt{15}\,s+32(1-s)]`$. The estimates used absolute kernel domination only in bounding operator norms. The maximum over $`s\in[0,1]`$ of the smaller of the two bounds occurs at $`s=32/(64-\sqrt{15})`$ and equals $`C_{\ast}/L^2`$. Relocate the windows as above and take the supremum over feasible duals. Since $`C_{\ast}\lt 16\pi^2`$, the true multiplier admits a strictly smaller asymptotic upper constant than the optimal unconstrained operator estimate proved below.

## Integer depths and the singular endpoint

For a uniform estimate on integer fibers use a second window, with $`F=\chi^2`$ proportional to $`\cos(\pi x/L)`$ for $`|x|\le L/2`$ and zero outside. Its zero extension lies in $`H^1`$, and $`\|F'\|_2=\pi/L`$. The translation inequality gives $`1-\Phi\le1-A_F(D)\le\pi^2D^2/(2L^2)`$. We claim the Schur norm of the positive kernel $`D^2 K_g`$ is bounded uniformly by $`M=96/e-16/e^2`$, where $`e`$ here denotes the base of the natural logarithm.

Indeed write $`t=|\log(p/r)|`$, $`v=\log(1+g/\max(p,r))`$. Then $`D=t+v`$ and the two extra square roots in the normalized kernel give a factor at most $`e^{-v}`$. Maximizing $`(t+v)^2e^{-v}`$ over $`v\ge0`$ gives $`J(t)=4e^{t-2}`$ for $`0\le t\le2`$ and $`J(t)=t^2`$ otherwise. For fixed $`p`$ the Schur-weighted row majorant

```math
\frac{\sqrt{p/r}}{\max(p,r)}J(|\log(p/r)|)
```

decreases in $`r\gt 0`$. Below $`p`$ this follows from monotonicity of $`J`$; above $`p`$ it follows from $`J'/J\le1`$. Its sum on the positive integers is at most its integral, equal to $`2\int_0^\infty e^{-t/2}J(t)\,dt=M`$. Symmetry gives the other Schur bound. Thus the same energy localization holds at every order with error $`C_d/L^2`$, where $`C_d=\pi^2(48/e-8/e^2)\lt 164`$.

A nonempty integer window whose highest occupied depth exceeds $`n/2`$ has all depths at least $`n e^{-L}/2`$, so it belongs to the band $`\lfloor a_L n\rfloor`$. If its highest depth is at most $`n/2`$, its two physical blocks are disjoint Hankel corners with identical discrete coefficient and commutator metrics to those on the discrete half-line. Every such finite corner has multiplier at most $`\Gamma`$.

For the last assertion let $`a_0,\ldots,a_{m-1}`$ be one signed corner profile, extended by zero, with physical Hankel entries $`a_{i+j}`$. Write $`\ell_j(x)=e^{-x/2}L_j(x)`$ for the orthonormal Laguerre functions. Set $`c_j=\sum_{s=j}^{m-1}a_s`$, $`h(x)=\sum_{j\lt m}c_j\ell_j(x)`$. The half-line kernel $`h(x+y)`$ has range in the span of the first $`m`$ Laguerre functions by polynomial expansion. Its entry there is $`c_{i+j}-c_{i+j+1}=a_{i+j}`$ because $`\ell_i*\ell_j=\ell_{i+j}-\ell_{i+j+1}`$, as seen by multiplying their Laplace transforms. Thus both signed blocks are realized on the same physical subspace with zero extension, preserving both products and metrics. Clip their finite list of lifted profiles to $`[\varepsilon,H]`$, dilate the upper depth to $`1/2`$, and then let the clipping vanish. Hilbert–Schmidt convergence gives convergence of the commutators. The resulting bound by $`\Gamma`$ holds for each finite restriction, with no needed rate uniform in its dimension. [Finite Laguerre identity and its proof](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/laguerre-band-obstruction.md) · [Yafaev on the two Hankel representations](https://arxiv.org/abs/1607.04988)

Consequently for every $`L\gt 0`$ and $`n\ge2`$,

```math
\gamma_{n,n-1}\le
\max\{\Gamma,\gamma_{n,\lfloor a_Ln\rfloor}\}+C_d/L^2 .
```

First fix $`L`$ and let $`n\to\infty`$ using the interior multiplier theorem, then let $`L\to\infty`$. This proves the upper bound $`\limsup_n\gamma_{n,n-1}\le\Gamma`$. If $`b_n/n\to1`$, restriction to $`\lfloor an\rfloor`$ for each fixed $`a\lt 1`$ gives $`\liminf_n\gamma_{n,b_n}\ge\gamma(a)`$. Taking the supremum and using the full-width upper bound proves endpoint convergence. Finally, any sequence contradicting uniform convergence has a subsequence with $`b_n/n`$ converging in $`[0,1]`$. Both multipliers on that subsequence converge to the same value by the interior theorem, the endpoint theorem, and continuity of the extended $`\gamma`$. This proves the uniform statement. The continuum endpoint modulus also gives a uniform finite-order upper error when combined with the interior estimates. [Finite-order error bounds](error.md)

## What the error measures

Even a single fixed feasible dual prevents an improvement in the order $`L^{-2}`$ for the energy loss of the common window before any allowance for the trace lost in localization. On each sign take the unit profile $`f=2\mathbf1_{[1/8,3/8]}`$, and use the rank-one projection onto $`f_+\wedge f_-`$. For any bounded real window of support length at most $`L`$ with $`\int\chi^4=1`$, put $`d=\log(4/3)`$. The loss on this dual is at least

```math
\frac{1}{144}\left(1-\cos\frac{\pi}{\lceil L/d\rceil+1}\right).
```

In fact, grouping the two extreme translates in Cauchy–Schwarz gives $`|\Phi|\le\sqrt{A_F(D)}`$ and hence $`1-\Phi\ge(1-A_F(D))/2`$. Split the support of $`F`$ into fibers modulo $`D\gt 0`$. Almost every fiber lies on at most $`\lceil L/D\rceil`$ consecutive sites. On $`j`$ sites the sum of products at neighboring sites is bounded by $`\cos(\pi/(j+1))`$ times the sum of squares, by the sine eigenvectors of the tridiagonal matrix with off-diagonals $`1/2`$. Integrating over the fibers proves the corresponding upper bound on $`A_F(D)`$. On the box $`1/8\lt p\lt 3/16`$, $`1/4\lt r\lt 5/16`$, $`0\lt g\lt 1/16`$ we have $`D\ge d`$, $`K_g\ge(1/8)/(3/8)^2=8/9`$, and the product of the mixed coordinates equals $`16`$. There are four disjoint copies up to null sets, by interchanging $`p,r`$ and taking both lag signs. Their common volume is $`1/4096`$ per box, and all omitted contributions are nonnegative. This proves the bound. The example gives no lower bound for the error on optimizing duals or for $`\Gamma-\gamma(a_L)`$.

The continuous operator-norm step has a sharp constant for this class of localization schemes. Take any bounded real window $`\chi`$ of support length at most $`L`$ and normalize $`\int\chi^4=1`$. At lag zero in an unfolded corner the kernel becomes $`1/\max(p,r)`$. In unitary log coordinates $`x=\log p`$, $`y=\log r`$, its localization error becomes convolution with the nonnegative kernel $`e^{-|x-y|/2}(1-A_F(|x-y|))`$, for $`F=\chi^2`$. Test on a normalized constant on a log interval of length $`R`$ entirely below $`\log(1/2)`$. For fixed $`R`$ one may send the lag $`g`$ to zero through positive values in the actual band, keeping the depth interval compact inside $`(0,1/2)`$. On this interval the fiber kernels converge, including the window overlap by $`L^4`$ translation continuity. The resulting test quotients can be approached on intervals of positive lag measure. This justifies the lower bound despite the zero continuum measure of the zero-lag fiber. Letting $`R\to\infty`$ gives the kernel integral $`4-\langle F,G_LF\rangle`$. For each finite $`R`$ one can use a band ratio strictly below one. The positive cosine eigenfunction previously found gives $`\|G_L\|=1/(1/4+k^2)`$ by the weighted Schur test. Thus the best uniform natural-operator error over these windows is exactly $`\Delta(L)`$, asymptotic to $`16\pi^2/L^2`$. This lower bound tests general mixed tensors. Whether the true multiplier difference has the same order involves the additional Plücker conditions.

The number $`\Gamma`$ is computable to arbitrary prescribed error. For rational $`r\lt 1`$ the existing strict upper and lower tests, run at rational target levels above $`23/25`$, enclose $`\max(23/25,\gamma(r))`$ to arbitrary tolerance. The upper test splits off a high-frequency contribution bounded by $`23/25`$ and adds an effective kernel approximation error to a finite Gram bound. The lower test enumerates rational positive Plücker witnesses on step profiles. Both are strict tests, so one enumerates enclosing rational intervals instead of requiring an equality decision. The known strict corner obstruction gives $`\Gamma\gt 1`$. For accuracy $`\epsilon\gt 0`$, choose $`j`$ with $`16\pi^2/(j\log2)^2\lt \epsilon/2`$ and set $`r=1-2^{-j-1}`$. Enclose $`\max(23/25,\gamma(r))`$ within $`\epsilon/2`$ and add the localization error only to the upper endpoint. This encloses $`\Gamma`$ within $`\epsilon`$. It gives no complexity estimate and does not compute the left endpoint of a possible positive-length unit plateau to arbitrary accuracy. [Effective interior tests](../threshold-location/threshold-bracketing.md) · [Strict corner obstruction](../threshold-location/selection-explicit-corner.md)
