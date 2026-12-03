# What linear interpolation retains at the first non-SOS Toeplitz band

**English** · [简体中文](first-failure.zh-CN.md) · [Doubling and endpoint tests](README.md)

Write $`s_n=b_{\rm SOS}(n)`$. At the first failing half-bandwidth $`b_n=s_n+1`$, choose an exact real trace-one Plücker dual maximizing half-commutator energy in Frobenius-normalized shift coordinates. Such maximizers exist at every sufficiently large order, their energies exceed one, and those energies tend to one because $`b_n/n\to a_-`$ and $`\gamma(a_-)=1`$. This note computes what happens to an entire family of these exact optimizers under the ordinary nodal interpolation of the actual matrix diagonals.

## Simultaneous failure at every refined order

Let $`D_ne_j=(-1)^je_j`$ in signed shift coordinates. There is a choice of exact maximizers $`B_n`$ invariant under $`\Lambda^2D_n`$. Indeed this real coefficient isometry preserves the metric, all four-label relations, and the energy by the signed-sum constraint on the physical Gram. Average a maximizer with its conjugate. Interpolate its raw diagonals linearly, with a zero node immediately outside each end, and sample the same profile at order $`kn`$. Use the exterior pushforward and normalize at the new order. This is the nodal construction of the [exact four-order identity](step-certificate.md).

**Theorem.** Uniformly over the choices of invariant maximizer and all integers $`k\ge2`$, the resulting normalized energy is

**(1)**

```math
\frac{1+e(k^{-2})}{1+t(k^{-2})^2}+o(1),\qquad
 t(z)=\frac{1+2z}{3},\qquad
 e(z)=\frac{17}{315}+\frac8{45}z+\frac{14}{45}z^2+\frac{16}{35}z^3 .
```

In particular the supremum over **all** $`k\ge2`$ tends to $`166/175\lt 1`$. The same limit holds for the ratio of the continuous Grams of the interpolated profiles. At doubling the limiting energy is $`9/10`$. The source is an actual exact optimizer at the first failing band, and the image is an actual feasible dual at bandwidth $`k(b_n+1)-1`$. Already the uncut interpolation loses its separating sign. The optimal finite multipliers on the target bands can use other duals.

## Two lattice frequencies and the four-index energy

The established reconstruction theorem applies at $`a_-`$, whether the unit level is a singleton or has positive length. In its isometric sum-and-difference embedding on each pair of consecutive integer sites, any near-optimal subsequence has a further trace-norm convergent subsequence. Its limit is the direct sum of two pure wedge blocks $`uB_0,(1-u)B_1`$, with a zero mixed block and normalized unit-energy $`B_\nu`$ for the nonzero components. Ordinary smooth samples realize the first channel and alternating smooth samples realize the second. On each cell $`D_n`$ exactly exchanges the two channels. Invariance hence gives $`u=1/2`$ and identical normalized blocks. [Two-carrier reconstruction at every level above the escape bound](../plateau/reconstruction.md)

Fix an integer $`k`$. On a compact proper band interpolation is bounded in the normalized coefficient norms uniformly in $`n`$. In fact the fine coefficient at $`j=ki+r`$, $`0\le r\lt k`$, is a convex combination of the adjacent raw values times its fine normalization. In normalized coordinates its multipliers are $`k^{-1/2}(1-r/k)`$ and $`k^{-1/2}r/k`$, each with the corresponding factor $`\sqrt{(1-|j|/(kn))/(1-|i'|/n)}`$, $`i'=i,i+1`$; zero neighbors are omitted. These factors are bounded on the proper band. Summing Jensen's inequality over $`i,r`$ proves the operator bound. The fine natural Grams are likewise uniformly bounded there. Thus the trace-norm reconstruction allows each channel first to be tested on finite smooth sampled profiles, with the approximation removed after the limit. Smooth profiles compactly supported away from the signed origin and outer endpoints suffice by density.

On an ordinary smooth profile the refined normalized sample agrees with the smooth fine-grid sample up to $`o(1)`$ in coefficient norm. On an alternating sample the leading fine profile is multiplied by the real $`2k`$-periodic wave

```math
r_j=(-1)^{\lfloor j/k\rfloor}\left(1-\frac{2(j\bmod k)}{k}\right).
```

Smoothness on the fixed support makes the replacement error $`O(1/n)`$ in coefficient norm. In the metric its effect on the one-slot pairing is multiplication by $`t_k=(2k)^{-1}\sum_j r_j^2=(1+2/k^2)/3`$, hence on exterior trace by $`t_k^2`$. In a physical Gram entry there are three independent signed shift indices and the fourth is their signed sum. The residue triples modulo $`2k`$ each give a Riemann sum with mesh $`2/n`$, and the limiting energy weight is

**(2)**

```math
e_k=\frac1{(2k)^3}\sum_{i,j,h\bmod 2k} r_i r_j r_h r_{i+j-h}
     =\frac1{2k}\sum_{\ell\bmod 2k}
           \left(\frac1{2k}\sum_{i\bmod 2k}r_i r_{i+\ell}\right)^2 .
```

The first channel has weight one in both pairings. Thus along each reconstructed subsequence the trace and the unnormalized energy tend to $`(1+t_k^2)/2`$ and $`(1+e_k)/2`$ respectively.

At $`k=1,2,4,8`$, the finite sum (2) gives $`1,1/8,17/256,931/16384`$. Interpolating these four values at $`z=1,1/4,1/16,1/64`$ gives $`e(z)`$ in (1). The trace polynomial is $`(1+t(z)^2)/2`$. The four-order identity holds for each individual $`n,B_n`$. Convergence of the four scalar values implies convergence of all coefficients of the two cubics, hence uniform convergence on the entire interval $`0\le z\le1`$, including $`z=0`$. The limiting trace is bounded below by $`1/2`$, permitting uniform normalization. The argument applies to every subsequence and to varying maximizers, establishing the uniform claim.

For $`0\le z\le1/4`$ direct subtraction gives

```math
\frac{1+e(z)}{1+t(z)^2}-\frac{166}{175}
 =\frac{3z(120z^2-29z-64)}{175(2z^2+2z+5)}\le0 .
```

Equality holds at zero, which is approached by $`k\to\infty`$. This proves the stated supremum.

## A finite observable required for a successful transfer

For any sequence of exact maximizers at the first failure, without the invariance assumption, let $`R_n`$ be its one-coordinate marginal of trace one in the ordered isometric wedge convention. Let $`L`$ be translation by one site on the zero-extended coefficient grid and put

```math
m_n=\mathrm{tr}\big[R_n(L+L^{\ast})/2\big].
```

If there exist $`k_n\ge2`$ for which ordinary nodal refinement retains normalized energy at least one along a subsequence, then $`m_n\to1`$ on that subsequence. Indeed, on any further reconstructed subsequence with low-channel weight $`u`$, the one-site translation has limiting expectation $`+1`$ on ordinary smooth samples and $`-1`$ on alternating ones. Trace-norm approximation passes this bounded observable to the limit, giving $`m_n\to2u-1`$. The preceding cubic argument with unequal weights gives the refined trace $`u+(1-u)t(z)^2+o(1)`$ and energy $`u+(1-u)e(z)+o(1)`$, uniformly in $`z=k^{-2}`$. By (1) and the rational bound above, $`t(z)^2-e(z)\ge(9/175)(1+t(z)^2)`$ on $`0\le z\le1/4`$. The normalized refined energy can reach one in the limit only if $`u=1`$. The criterion applies to every choice of successful refinement factors.

For an invariant maximizer $`m_n=0`$ exactly, since $`D_nLD_n=-L`$. This necessary condition is accessible from a single optimizer's marginal. It does not give an upper bound on $`s_{2n}-2s_n`$ for the unrestricted target problem, nor does it decide the length of the physical unit level.

There is also an obstruction without taking any convex average. Given any sequence of exact first-failure maximizers, at each order choose the member of $`\{B_n,(\Lambda^2D_n)B_n(\Lambda^2D_n)^{\ast}\}`$ with nonpositive $`m_n`$. This preserves its rank, spectrum and any extremality in the maximizing face. Every limiting ordinary-channel weight then satisfies $`u\le1/2`$. Since $`t(z)^2\gt e(z)`$ on $`0\le z\le1/4`$, the limiting normalized energy $`[u+(1-u)e(z)]/[u+(1-u)t(z)^2]`$ increases in $`u`$. It follows that the limsup over this choice of optimizers and all $`k\ge2`$ is at most $`166/175`$. In particular the obstruction can be realized by a maximizer of the smallest possible rank at each order.

## A certificate with a measured error at the current order

For any normalized source dual, let $`p(z)`$ be its exact cubic energy minus trace under refinement. At the four nodes $`z_j=1,1/4,1/16,1/64`$ compute

```math
\varepsilon=\max_j
  \left|p(z_j)-\frac{1-m_n}{2}\big(e(z_j)-t(z_j)^2\big)\right|.
```

The polynomials on both sides have degree at most three. On $`0\le z\le1/4`$ the absolute values of the four Lagrange basis polynomials are respectively bounded by $`1/32,\ 4/3,\ 64/9,\ 5`$, directly from their three distance factors. Their sum is less than 16. The absolute difference is therefore at most $`16\varepsilon`$ on the entire interval. Since $`t(z)^2-e(z)=(18+84z+42z^2-144z^3)/315\ge2/35`$ there, the finite inequality

```math
560\varepsilon\lt 1-m_n
```

certifies strict negative unnormalized excess for this source at **every** integer refinement $`k\ge2`$ and at the continuum limit. For the selected exact first-failure optimizers with $`m_n\le0`$, this finite test eventually succeeds: on any convergent reconstruction subsequence the four differences tend to zero, since $`m_n\to2u-1`$, while $`1-m_n\ge1`$. This gives an a posteriori error certificate for the whole interpolation family of a specific measured source. It places no restriction on other duals that can be chosen independently at the finer orders.
