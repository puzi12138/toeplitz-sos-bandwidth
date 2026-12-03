# A strict finite test from the two parity spline spaces

**English** · [简体中文](parity-margin.zh-CN.md) · [Doubling and endpoint tests](README.md)

Let $`b\ge1,\ b+2\lt n,\ h=1/n,\ q=(b+2)h`$. For each parity $`c=0,1`$ interpolate the old real coefficients $`x_i`$ with $`|i|\le b,\ i\equiv c\bmod 2`$ by hats of radius $`2h`$ centered at $`ih`$, setting the other nodes of the same parity to zero. Denote the resulting function by $`f_c`$ and its space by $`V_c`$. Use the real Hilbert space $`H=L^2((-q,q),(1-|s|)\,ds)`$. Set $`U_0x=(f_0+f_1)/2,\ U_1x=(f_0-f_1)/2,\ Jx=(U_0x,U_1x)`$. The old coefficient space is equipped with the metric $`J^{\ast}J`$, which is positive definite.

For any nonzero positive old dual $`B`$ satisfying the four-label Plücker relations, let $`T`$ be the total trace of its pushforward under $`\Lambda^2J`$. Let $`T_{\rm mix}`$ be the trace in the sector with one coefficient in each copy of $`H`$. Write $`E`$ for the sum of the two continuum energies of the pushforwards under $`\Lambda^2U_0`$ and $`\Lambda^2U_1`$. For parity-preserving nodal interpolation the four even refinements $`2n,4n,8n,16n`$ of this same $`B`$ determine $`E-T`$ exactly. [Four-evaluation identity](parity-interpolation.md)

**Finite certificate.** Each pure pushforward is feasible. Its energy is at most $`\gamma(q)`$ times its trace. Consequently

```math
\gamma(q)\ \ge\ \frac{E}{T-T_{\rm mix}} .
```

In particular $`E-T+T_{\rm mix}\gt 0`$ proves $`a_+\lt q`$, where $`a_+`$ is the right endpoint of the unit level. This includes every nonzero witness with $`E=T`$. The correction can be computed before solving any continuum optimization: $`T-T_{\rm mix}`$ is the contraction of $`B`$ with the sum of the two exterior metrics induced by $`U_0^{\ast}U_0,U_1^{\ast}U_1`$. These one-dimensional hat integrals are rational in the raw nodal basis.

## Exact minimum over old witnesses

The two spline spaces have zero intersection. Extend a common function by zero outside the band. Its distributional second derivative is supported both on the even nodes and on the odd nodes, including the outer knots of each hat. It therefore vanishes. The only compactly supported affine function is zero. It follows that both $`U_0`$ and $`U_1`$ are injective and every nonzero $`B`$ has positive pure trace.

Take orthonormal coordinates on each $`V_c`$. Let $`X:V_1\to V_0`$ be the cross Gram of these coordinates and put $`K=\left(\begin{smallmatrix}0&X\\X^{\ast}&0\end{smallmatrix}\right)`$. In an orthonormal basis for $`J^{\ast}J`$, the two channel metrics are $`(I+K)/2`$ and $`(I-K)/2`$. The eigenvalues $`\kappa_i`$ of $`K`$ consist of the positive and negative singular values of $`X`$, with zeros counted to the full dimension. All satisfy $`|\kappa_i|\lt 1`$ by the intersection result and finite dimensionality. On the normalized exterior product of two distinct eigenvectors, the pure fraction is $`(1+\kappa_i\kappa_j)/2`$. The metrics are simultaneously diagonal in these exterior coordinates. Thus

```math
\eta_{n,b}=\min_{B}\frac{T_{\rm mix}}{T}
 =\frac{1-\max_{i\lt j}\kappa_i\kappa_j}{2}\gt 0 .
```

The minimum is attained by the projection onto a simple wedge, which satisfies every Plücker equation. Every witness with $`E/T\gt 1-\eta_{n,b}`$ certifies a strict upper endpoint at $`q`$. A given witness can use its own exact $`T_{\rm mix}`$. The two tests make no assumption about equality in a stationary row equation.

## Size of the uniform correction

Put $`\theta=(1-q)/(24(b+2)^4)`$. Then

```math
\eta_{n,b}\ge \theta-\theta^2/2,\qquad
 \eta_{n,b}=\Theta_a(n^{-4})\quad\text{if }b/n\longrightarrow a\in(0,1).
```

For the lower estimate write $`w=f_0-f_1`$, $`w_i=w(ih)`$. On the fine grid the exact mass of a linear segment gives $`\|w\|_H^2\ge (1-q)h\sum_i w_i^2/3`$. At an occupied-parity node, the other spline is affine across that node. Hence the second difference on the fine grid equals half the coarse second difference of its own spline, with sign depending on the parity. The unweighted sum of squares of both coarse second differences, restricted to their respective active nodes, is at most $`4\sum_i|\Delta^2w_i|^2\le64\sum_i w_i^2`$. Here the fine sequence has been extended by zero.

Each parity has $`m\le b+1`$ active nodes with zero neighboring coarse nodal values at both ends. The smallest eigenvalue of the positive Dirichlet second-difference matrix is $`4\sin^2(\pi/(2(m+1)))\ge4/(b+2)^2`$. Thus the squared sum of all active coefficients is at most $`4(b+2)^4\sum_i w_i^2`$. Convexity on the segments of length $`2h`$ bounds $`\|f_0\|_H^2+\|f_1\|_H^2`$ by $`2h`$ times this coefficient sum. Combining the estimates gives $`\|f_0-f_1\|_H^2\ge\theta(\|f_0\|_H^2+\|f_1\|_H^2)`$. Applying this to both signs of $`f_1`$ bounds $`\|X\|\le1-\theta`$ and proves the lower estimate.

For the reverse order bound choose a fixed two-dimensional space of smooth functions with compact support in $`(-a/2,a/2)`$. The nodal interpolation error on either parity grid in $`H`$ is $`O_a(h^2)`$ uniformly on its unit sphere. The even interpolation is injective on this space for large $`n`$ and its norm is uniformly bounded below there. On its two-dimensional image the distance to the odd spline space is therefore at most $`C_a h^2`$ times the norm. Orthogonal projection and the min-max principle give $`\sigma_2(X)^2\ge1-C_a h^4`$. The two leading positive eigenvalues of $`K`$ are $`\sigma_1,\sigma_2`$; their product is at least $`\sigma_2^2`$. This gives the asserted upper order bound.

The fourth power describes the best uniform correction over the entire old feasible cone. The minimizing simple wedge need not maximize the original Toeplitz energy. A larger correction, including one of order $`n^{-2}`$, for true first-failure optimizers remains possible. The sign of the refined excess for those optimizers and the length of the unit level remain open. [Ordinary interpolation at first failure](first-failure.md)

## Testing a single channel, including equality

Write $`E_\nu,T_\nu`$ for the pure channel readings. Each $`T_\nu\gt 0`$. A nonzero finite nodal spline dual cannot attain the unit multiplier on its own proper band: the stationary raw row would be continuously differentiable on each open half-band, piecewise affine there, and zero both at the center and at the outer edge. The same-band equality proof checks the regularity across all interior knots. Hence even $`\max_\nu(E_\nu/T_\nu)\ge1`$ suffices to give $`a_+\lt q`$. This includes $`E-T+T_{\rm mix}=0`$. [Same-band equality proof](step-certificate.md#finite-endpoint-and-doubling-criteria)

Each pure channel also has a finite reading in the ordinary hat basis. For $`\phi(x)=(1-|x|)_+`$, use $`\phi(x/2)=\phi(x)+(\phi(x-1)+\phi(x+1))/2`$. At the fine nodes $`U_0x`$ has values $`y_j=(x_{j-1}+2x_j+x_{j+1})/4`$; $`U_1`$ has the same formula after replacing $`x_j`$ by $`(-1)^j x_j`$. Their common image consists precisely of the nodal vectors supported on $`[-b-1,b+1]`$ with $`\sum_j(-1)^j y_j=\sum_j j(-1)^j y_j=0`$. Convolution gives both relations; injectivity and the two independent constraints give equality of dimensions. Thus the ordinary spline identity in the same source computes both readings. In particular, neither parity refinement nor testing the two pure channels requires a sign assumption on the other channel.
