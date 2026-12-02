# The limiting SOS bandwidth for real Toeplitz matrices

**English** · [简体中文](toeplitz-sos-threshold-selection.zh-CN.md) · [PDF](../pdf/toeplitz-sos-threshold-selection.pdf)

For real Toeplitz matrices $`X,Y`$ of order $`n`$ and half-bandwidth at most $`b`$, let $`b_{\rm SOS}(n)`$ denote the largest $`b`$ for which

```math
2\big(\|X\|_F^2\|Y\|_F^2-\langle X,Y\rangle_F^2\big)-\|XY-YX\|_F^2
```

is a sum of squares of real polynomials in their diagonal coefficients. Let $`\gamma_{n,b}`$ be the least coefficient multiplying the squared exterior norm when the commutator term has coefficient $`1/2`$. Thus the original problem has coefficient one. The [continuum variational theorem](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-sos-bandwidth-limit.md) gives $`\gamma_{n,b_n}\to\gamma(x)`$ whenever $`b_n/n\to x\lt 1`$, for a continuous nondecreasing $`\gamma`$. Its unit level is a nonempty interval $`[a_-,a_+]\subset(0,1)`$, with $`a_-=\sup\{x:\gamma(x)\lt 1\}`$.

**Theorem.** The bandwidth ratio $`b_{\rm SOS}(n)/n`$ converges to $`a_-`$. If $`a_-\lt a_+`$ and $`a_-\lt x\lt a_+`$, then for every $`b_n/n\to x`$ there are trace-one feasible finite duals $`B_n`$ with

```math
\operatorname{tr}(C_{n,b_n}B_n)=1+\frac{c_B}{n^2}+o(n^{-2}),\qquad c_B\ge\pi^2/12 .
```

The constant comes from a fixed continuum optimizer on a narrower unit band. The statement leaves the length of the unit level and the finite sign at its endpoints undetermined.

## Normalization and prior results

Use the shift matrices of Frobenius norm one as the orthonormal coefficient basis. A feasible finite dual is a positive semidefinite operator on the real exterior square annihilating the quadratic Plücker relations. The largest objective $`\operatorname{tr}(C_{n,b}B)`$ among trace-one duals is $`\gamma_{n,b}`$, where $`C_{n,b}`$ is the natural half-commutator Gram. This dual tests all Gram representations. Under any real coefficient map the exterior-square pushforward of a feasible dual is feasible, before trace normalization.

In the continuous problem the coefficient space at width $`a`$ is $`L^2([-a,a];\mathbb R)`$. Write $`\omega(s)=1-|s|`$. Use the ordered tensor embedding $`f\wedge g\mapsto(f\otimes g-g\otimes f)/\sqrt2`$. In these coordinates the Gram $`C`$ acts by integrating over $`s+t=u+v`$ with kernel

```math
K(s,t,u,v)=
\frac{\sigma(s,t)\sigma(u,v)\min_{y\in\{s,t,u,v\}}\{|y|,1-|y|\}}
{2\sqrt{\omega(s)\omega(t)\omega(u)\omega(v)}} .
```

Here $`\sigma(s,t)`$ is $`1`$ for $`s\gt 0\gt t`$, $`-1`$ for $`t\gt 0\gt s`$, and zero otherwise. On the grid the corresponding entry is $`n^{-1}K(i/n,j/n,k/n,l/n)`$ if $`i+j=k+l`$, and zero otherwise. These formulas follow by taking the overlaps of the two end intervals of the commutators.

For each finite-dimensional real $`U\subset L^2([-a,a])`$, compress $`C`$ to $`\bigwedge^2U`$ and maximize its trace pairing over positive trace-one operators annihilating all quadratic relations on simple wedges there. The supremum of these maxima over $`U`$ is $`\gamma(a)`$. Thus $`a_-`$ is the first bandwidth ratio at which this continuum variational problem reaches one.

In the positive-length case fix $`a_-\lt a\lt a'\lt x\lt a_+`$. At width $`a`$ there is a trace-one trace-class optimizer $`B`$. Write its Hilbert–Schmidt square root as a tensor factor $`Z(s,t)`$ with values in a real Hilbert space of columns, and extend by zero. The squared $`L^2`$ norm of $`Z`$ and its Gram objective both equal one. We use the strict upper bound $`\mu=\gamma_{\mathbb C}(a')/2\lt 1`$ for the continuum multiplier on complex profiles viewed as a real coefficient space. Attainment and this gap were proved in the [compactness theorem](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-dual-compactness.md).

The optimizer satisfies $`\|Z(s,\cdot)\|_{L^2}\le C_a|s|`$ on the old interval, by its row projection identity and the bound $`|s|`$ on the kernel numerator. Define the raw mixed factor and its reflected correlation by

```math
q(u,w)=\frac{\sqrt2 Z(u,-w)}{\sqrt{(1-u)(1-w)}}\quad(0\lt u,w\lt a),
\qquad
k_B(1)=\int_{\mathbb R^2}\langle q(u,w),q(1-w,1-u)\rangle\,du\,dw ,
```

with $`q`$ extended by zero. We will estimate the combined contribution of $`q`$ and its reflection using the raw kernel on each lag. For the row identity see [Boundary identities for optimal duals](toeplitz-optimizer-boundary-identities.md).

## Fourier regularity from equality on two bands

Fix $`0\lt a\lt a'\lt 1`$ with $`\gamma(a)=\gamma(a')=1`$ and a trace-one optimizer $`B`$ at $`a`$. Extend it by zero to the real wedge of the coefficient circle $`\mathbb T_L`$ of integer length $`L\gt \max(4a',4)`$. Choose a real even smooth cutoff $`0\le\zeta\le1`$, supported in $`(-a',a')`$ and equal to one on a neighborhood of $`I_a=[-a,a]`$. Multiplying the four coefficient variables of the tensor kernel $`K`$ by $`\zeta`$ gives $`K_\zeta`$. The signs in $`K`$ can change only where its length numerator vanishes, and its depth denominators are bounded away from zero on the cutoff support. Thus $`K_\zeta`$ is Lipschitz after periodization. The operator $`C_\zeta`$ integrates this kernel along $`v=s+t-u`$ on the circle. No alias occurs on its support since $`L\gt 4a'`$. In particular $`\operatorname{tr}(BC_\zeta)=1`$.

Take smooth real even windows $`0\le l,h\le1`$ with $`l^4+h^4=1`$, $`l=1`$ on $`[-1,1]`$ and $`l=0`$ outside $`(-2,2)`$. These can be made by normalizing two smooth nonnegative windows by the fourth root of their fourth-power sum. Write $`L_N,H_N`$ for the circle Fourier multipliers $`l(k/N),h(k/N)`$, $`P_+`$ for the positive-frequency projection, and $`R_{0,N},R_{1,N}`$ for the real exterior squares of $`\zeta L_N,\sqrt2\,\zeta P_+H_N`$, respectively. The second target is the realification of complex profiles. Then

```math
C_\zeta=R_{0,N}^*C_{a'}R_{0,N}
+\tfrac12 R_{1,N}^*C_{a',\mathbb C}R_{1,N}+\mathcal E_N,
\qquad \|\mathcal E_N\|=O(N^{-1})
```

on the real wedge, with $`C_{a',\mathbb C}`$ the half-commutator Gram on the realified coefficient space.

For the norm bound, translation by $`r`$ in an output slot can be moved to either input slot at operator cost $`O(\operatorname{dist}_{\mathbb T_L}(r,0))`$. Changing variables on the shifted fiber makes the two integrands act on the same input. For the first output and input slots the kernels become $`K_\zeta(s-r,t,u,s-r+t-u)`$ and $`K_\zeta(s,t,u+r,s-r+t-u)`$. Their difference is bounded by the Lipschitz estimate, and Schur's bound on each length-$`L`$ fiber gives the operator estimate. The convolution kernels for $`L_N,H_N-I`$ are periodizations of scaled Schwartz functions, since $`l,h-1`$ are smooth and compactly supported. Their absolute integrals are bounded and their first absolute moments are $`O(N^{-1})`$. Integrating the translation estimate moves each window between slots at cost $`O(N^{-1})`$. For $`A_N=L_N,H_N`$, move both output factors of $`(A_N\otimes A_N)^*C_\zeta(A_N\otimes A_N)`$ to the first input slot. Comparing both input slots to the same output slot also gives $`C_\zeta(A_{N,2}-A_{N,1})=O(N^{-1})`$. This reduces the product to $`C_\zeta A_{N,1}^4`$ with the same order of error. The two fourth powers sum to the identity.

To split the high term, approximate $`H(s,t,u)=K_\zeta(s,t,u,s+t-u)`$ by a trigonometric polynomial of degree at most $`N`$ in each variable with uniform error $`O(N^{-1})`$. Convolve each variable with a normalized square of a Fejér kernel of degree $`\lfloor N/2\rfloor`$. The original kernel is bounded by $`C_L N(1+N\operatorname{dist}_{\mathbb T_L}(r,0))^{-2}`$ and is comparable to $`N`$ near zero on a scale $`N^{-1}`$. Its square therefore has integral comparable to $`N`$, and the normalized square has first absolute moment $`O(N^{-1})`$. Schur's bound transfers the error to operator norm. For an entry from modes $`(k,m)`$ to $`(i,j)`$, substitution of $`v=s+t-u`$ gives the phase $`((m-i)s+(m-j)t+(k-m)u)2\pi/L`$. Thus the approximant has such an entry only when $`|i-m|,|j-m|,|k-m|\le N`$. With $`H_N`$ in all four slots, surviving indices have magnitude greater than $`N`$ and share their sign. Replacing the two sign blocks by those of the original kernel costs $`O(N^{-1})`$. They give equal quadratic values on real tensors by complex conjugation. The real-to-complex wedge map sends $`R_{1,N}z`$ to $`2(\zeta P_+H_N\otimes\zeta P_+H_N)z`$, first on simple wedges and then by density. The commutator factors through this map by complex bilinearity. Thus its objective is four times the positive block, and the two blocks together give the factor $`1/2`$ in the decomposition.

Let $`P_N`$ be projection onto coefficient modes $`|k|\le N`$, $`\Pi_N=P_N\otimes P_N`$ on the real wedge, and $`Q_N=I-\Pi_N`$. The low window is the identity and the high window is zero on these modes, so $`\Pi_N\mathcal E_N\Pi_N=0`$. For a fixed finite Fourier tensor $`z`$ and sufficiently large $`N`$,

```math
\mathcal E_N z=(I-L_N\otimes L_N)C_\zeta z.
```

The fiber integral makes $`C_\zeta z`$ Lipschitz, hence it belongs to $`H^1`$ and its Fourier tail past $`N`$ has norm $`o(N^{-1})`$. Density and boundedness of $`N\mathcal E_N`$ therefore give $`N\mathcal E_N\to0`$ strongly on the real wedge of the circle.

## Fourier tails and the cutoff deficit

Write $`Z=B^{1/2}`$, $`h_N=\|Q_N Z\|_{\rm HS}^2`$ and $`t_N=\|(L_N\otimes L_N)Z\|_{\rm HS}^2`$. The low and high pushforwards are feasible, since exterior squares pull wedge relations back to wedge relations. Denote the trace and objective of the cutoff low pushforward by $`\tau_N,p_N`$. Denote half the complex objective of the cutoff high pushforward by $`q_N`$. Then $`p_N\le\tau_N\le t_N`$. The high trace is at most $`1-t_N`$. In fact $`\sqrt2 P_+`$ is an isometry on the real zero-mean subspace with the target realified, the cutoff is contractive, and

```math
l(i/N)^2l(j/N)^2+h(i/N)^2h(j/N)^2\le1.
```

Using the real and complex multiplier bounds on the larger band yields $`q_N\le\mu(1-t_N)`$, where $`\mu=\gamma_{\mathbb C}(a')/2\lt 1`$. The bounds apply to trace-class tests by finite-dimensional compression and trace-norm continuity. With $`\varepsilon_N=\operatorname{tr}(B\mathcal E_N)`$ the decomposition now gives

```math
\varepsilon_N\ge(1-\mu)(1-t_N)+(t_N-\tau_N)+(\tau_N-p_N).
```

All terms on the right are nonnegative. Also $`h_{2N}\le1-t_N`$ since the low window is supported on modes $`|k|\le2N`$. The vanishing low-low compression permits writing the trace as the sum of pairings of $`Q_N Z`$ with $`\mathcal E_N Z`$ and of $`\Pi_N Z`$ with $`\mathcal E_N Q_N Z`$. Thus $`|\varepsilon_N|\le2\|\mathcal E_N\|\sqrt{h_N}`$ and $`h_{2N}\le C N^{-1}\sqrt{h_N}`$. For $`u_j=4^j h_{2^j}`$ this becomes $`u_{j+1}\le4C\sqrt{u_j}`$. By induction $`u_j\le\max(1,16C^2)`$, and monotonicity gives $`h_N=O(N^{-2})`$. On dyadic tensor-frequency shell $`j`$ the squared Sobolev weight is $`O(2^{2\sigma j})`$ and the squared mass is $`O(2^{-2j})`$. Thus $`\|Z\|_{H^\sigma}\lt \infty`$ for $`0\lt \sigma\lt 1`$.

Strong convergence of $`N\mathcal E_N`$ implies $`\|\mathcal E_N\Pi_N Z\|_{\rm HS}=o(N^{-1})`$ by finite-rank approximation of $`Z`$ and $`\|Q_N Z\|_{\rm HS}=O(N^{-1})`$. Splitting $`Z=\Pi_N Z+Q_N Z`$ in the trace pairing gives

```math
|\varepsilon_N|\le2\|\mathcal E_N\Pi_N Z\|_{\rm HS}\|Q_NZ\|_{\rm HS}
+\|\mathcal E_N\|\|Q_NZ\|_{\rm HS}^2=o(N^{-2}).
```

Consequently $`h_N=o(N^{-2})`$ and each of $`1-t_N`$, $`t_N-\tau_N`$, and $`\tau_N-p_N`$ is $`o(N^{-2})`$ for the fixed optimizer.

Finally take $`N=\lfloor n/20\rfloor`$ and sample the cutoff low coefficient map at $`i/n`$ with weight $`n^{-1/2}`$. If the sampled band contains the cutoff support, the sampled and continuous cutoff traces differ by $`O(n^{-m})`$ for every fixed $`m`$. Expand $`\zeta^2`$ in its absolutely convergent Fourier series and use orthogonality on the $`Ln`$ mesh nodes. The single-coefficient metric entries on modes $`|k|\le2N`$ differ by the sum of the Fourier coefficients at translates of the mode difference by nonzero multiples of $`Ln`$, times the two window weights. Since the mode differences are at most $`4N`$, each translate has magnitude at least $`Ln|r|/2`$ for a nonzero integer $`r`$. Smoothness bounds the sum by $`O(n^{-m})`$ for any $`m`$. There are $`O(n)`$ modes, so taking a matrix norm preserves the bound for every $`m`$ by increasing the decay exponent. The induced metric on the wedge is the restriction of the tensor square of the coefficient metric. Both metrics are contractions by the cutoff and exact sampling isometry on low modes, so passing to the tensor square preserves the estimate. The sampled trace is therefore $`1-o(n^{-2})`$.

## The trapezoidal error on Sobolev factors

Write $`h=1/n`$. Work on a circle of fixed integer length $`L\gt 4a'`$, so the grid has $`Ln`$ nodes. With the smooth cutoff $`\zeta`$ in all four coefficient slots, the fiber kernel on the three-dimensional torus is

```math
H(s,t,u)=K_\zeta(s,t,u,s+t-u).
```

It is Lipschitz and is $`C^2`$ with uniformly bounded first and second derivatives on each piece of a finite affine hyperplane arrangement in a fundamental cube. This follows from the signs, the affine pieces of magnitudes and depths, and the minimum of those pieces. The cutoff keeps the denominators away from zero. A finite collection of periodic lifts of the faces suffices for estimates in that cube.

For a periodic function $`H`$, use the interpolation

```math
(\mathcal I_h H)(x)=
\sum_{m\in\mathbb Z^3} H(hm)\prod_{j=1}^3\beta(x_j/h-m_j),
```

where $`\beta`$ is real, even and Schwartz, its Fourier transform is one on $`[-\pi/2,\pi/2]`$, and its Fourier transform has support inside $`(-\pi,\pi)`$. All sums converge absolutely. Integration against the character at frequency $`2\pi k/L`$ gives the grid sum with a factor $`\prod_j\widehat\beta(2\pi h k_j/L)`$. Thus for any trigonometric polynomial $`P`$ whose separate degrees are at most $`4\lfloor n/20\rfloor`$,

```math
\int_{\mathbb T_L^3} (\mathcal I_h H)(x)P(x)\,dx
=h^3\sum_{m\bmod Ln}H(hm)P(hm).
```

The product of the two tensors in the low-frequency commutator energy has these degrees. For a fixed smooth periodic $`P`$, the same equality has an error $`O_{P,M}(h^M)`$ for every $`M`$. Indeed integrating the interpolant against $`P`$ averages $`P`$ around each grid node against a product of Schwartz functions. Its constant term is exactly preserved and all positive-order moments vanish because $`\widehat\beta`$ is constant near zero. Taylor expansion bounds the remainder uniformly over the grid.

The identities $`\sum_m\beta(y-m)=1`$ and $`\sum_m(m-y)\beta(y-m)=0`$ follow by computing their integer Fourier coefficients. Hence $`\mathcal I_h`$ reproduces affine functions on the covering space. If $`F`$ ranges over the finitely many crease planes, Taylor expansion within the piece containing $`x`$ and the Lipschitz bound on all other pieces give, for any fixed $`M\gt 1`$,

```math
|\mathcal I_h H(x)-H(x)|
\le C h^2 + C_M h\sum_F(1+\operatorname{dist}(x,F)/h)^{-M}.
```

For grid points closer to $`x`$ than the nearest crease, the Taylor remainder is bounded by a constant times squared distance. For grid points beyond that distance, the remainder is bounded by a constant times distance. Summing with the rapidly decreasing interpolation weights proves the estimate, with an arbitrary power in the tail. Grid points outside a fixed neighborhood of the fundamental cube contribute $`O(h^M)`$ for every $`M`$, which justifies restricting the arrangement to finitely many lifts. The bound extends by continuity to points on the planes.

To pair this estimate with coefficient tensors, put $`d=s+t`$ and $`Z_d(r)=Z(r,d-r)`$. The map from $`(s,t,u)`$ to $`(d,s,u)`$ is a measure-preserving automorphism of the torus. The linear coordinate change of each tensor acts boundedly on $`H^\sigma`$, as follows directly from its action on Fourier indices. The integral of
$`\|Z_d(s)\|\|Y_d(u)\|`$ in the strip $`|ad+bs+cu-r_0|\le\epsilon`$ is at most

```math
C\epsilon\|Z\|_{H^\sigma(\mathbb T_L^2)}
\|Y\|_{H^\sigma(\mathbb T_L^2)},\qquad \sigma\gt 1/2.
```

If $`b,c\ne0`$, the indicator of the strip has row and column integrals $`O(\epsilon)`$ at each $`d`$. The fiberwise Schur bound and Cauchy–Schwarz in $`d`$ give the estimate already with $`L^2`$ norms. If exactly one of $`b,c`$ is zero, suppose $`c=0`$. Bound the $`s`$ integral by $`C\epsilon\sup_s\|Z_d(s)\|`$, the $`u`$ integral by $`C\|Y_d\|_{L^2}`$, then apply Cauchy–Schwarz in $`d`$. The embedding $`H^\sigma_s\subset L^\infty_s`$ controls the squared integral of the first supremum. If $`b=c=0`$, the strip restricts $`d`$ to length $`O(\epsilon)`$. Apply $`H^\sigma_d(L^2_s)\subset L^\infty_d(L^2_s)`$ to both factors. These Sobolev embeddings hold for Hilbert-valued functions by Cauchy–Schwarz on the one-dimensional Fourier series and summability of $`(1+|j|^2)^{-\sigma}`$. Taking finitely many lifts gives the same bounds for strips intersecting the edges of a fundamental cube.

Integrating the interpolation estimate over dyadic strips of widths $`2^j h`$ now proves that the bilinear forms

```math
\mathcal T_h(Z,Y)=h^{-2}\int_{\mathbb T_L^3}
(\mathcal I_h H-H)(s,t,u)
\langle Z(s,t),Y(u,s+t-u)\rangle\,ds\,dt\,du
```

are uniformly bounded on $`H^\sigma\times H^\sigma`$. This holds for tensors with values in the Hilbert space of Gram factors. If the low-frequency tensors $`Z_N`$ converge to $`Z`$ in $`H^\sigma`$, then $`\mathcal T_h(Z_N,Z_N)-\mathcal T_h(Z,Z)\to0`$. By the grid identity, $`\mathcal T_h(Z_N,Z_N)`$ is exactly $`h^{-2}`$ times the difference of the sampled and continuous energies of the low-frequency factors with cutoff. The termwise grid weights are $`h^2`$ from the two sampled tensors and $`h`$ from the Gram entry.

For the optimizer it suffices to evaluate the limit on smooth antisymmetric tensors supported away from the two central coordinate axes. Indeed the row estimate $`\|Z(s,\cdot)\|_{L^2}=O(|s|)`$ holds as $`s\to0`$, and antisymmetry gives the analogous column estimate. Let $`\chi_\epsilon`$ be an even smooth cutoff equal to zero on $`|s|\le\epsilon`$ and one on $`|s|\ge2\epsilon`$, with derivative bounded by $`C/\epsilon`$. The difference $`Z-\chi_\epsilon(s)\chi_\epsilon(t)Z`$ has $`L^2`$ norm $`O(\epsilon^{3/2})`$. Its $`H^{7/8}`$ norm is $`O(\epsilon^{-7/8})`$ since $`Z\in H^{7/8}`$. For the multiplication bound, use the fractional difference norm on the two-torus and the estimate $`C\min(1,|x-y|/\epsilon)`$ on the difference of cutoff values. Integrating its square against $`|x-y|^{-2-2(7/8)}`$ costs $`O(\epsilon^{-2(7/8)})`$. Equivalence of the difference and Fourier norms follows by integrating on each Fourier mode and rescaling the increment. Interpolation in the Fourier norm between $`L^2`$ and $`H^{7/8}`$ then gives $`O(\epsilon^{3/40})`$ for the difference in $`H^{21/40}`$. Smooth mollification in both coefficient slots with the same kernel preserves antisymmetry and leaves a gap at the axes if the mollification radius is smaller than $`\epsilon/2`$. This constructs the desired approximation at $`\sigma=21/40\gt 1/2`$.

For each smooth approximant, absorb the four cutoffs in $`H`$ into the two factors. Their cutoff versions are smooth and compactly supported away from the axes, as required to compute the signed coefficient. The squared mixed $`L^2`$ norm is continuous under the approximation. The reflected covariance is continuous by Cauchy–Schwarz since reflection is a measure-preserving change of variables on the mixed plane. The diagonal-lag term uses the trace $`d=0`$ of $`Z_d`$ in $`L^2_s`$, bounded by the same Hilbert-valued Sobolev embedding. Each of these statements also holds with multiplication by the bounded smooth depth and cutoff factors on the positive-magnitude domains. These give convergence of the coefficient, while the uniform bilinear estimate gives convergence of the left-hand side at the same $`h^2`$ scale.

## The signed second-order term for smooth profiles

Fix $`A\lt 1`$. Let $`Z`$ be a smooth Hilbert-space-valued antisymmetric tensor compactly supported in $`(-A,A)^2`$ away from the signed coordinate axes. Use the isometric convention for antisymmetric tensors. In the mixed block define the raw factor

```math
q(u,w)=\frac{\sqrt2\,Z(u,-w)}{\sqrt{(1-u)(1-w)}}\qquad (u,w\gt 0)
```

and extend it by zero. It is smooth and compactly supported. Put $`h=1/n`$ and sample the normalized factor as $`Z_n(i,j)=hZ(ih,jh)`$, for every signed label in a discrete band containing the support of $`Z`$. Write $`N_h=\|Z_n\|^2`$, $`H_h=\langle C_n Z_n,Z_n\rangle`$, $`N=\|Z\|^2`$ and $`H=\langle CZ,Z\rangle`$, with the identity implicit on the factor Hilbert space. Then

```math
N_h-N=o(h^2),\qquad
H_h-H=\frac{h^2}{12}
\left(
\int_{\mathbb R^2}\|q(u,w)\|^2\,du\,dw
+\left\|\int_{\mathbb R}q(w,w)\,dw\right\|^2
+\int_{\mathbb R^2}\langle q(u,w),q(1-w,1-u)\rangle\,du\,dw
\right)+o(h^2).
```

In the isometric mixed coordinates, the pair with magnitudes $`(u,w)`$ and its partner $`(u+g,w+g)`$ have the same lag $`u-w`$. On the support of the pairing the normalized Gram denominator is absorbed into the four raw factors. If $`m=(u+w)/2`$ and $`d=u-w`$, the minimum of the four magnitudes and their four depths is

```math
\ell(u,w,g)=\min(m,m+g,1-m,1-m-g)-\frac{|d|}{2}
=\frac{1-|g|-|u-w|-|u+w+g-1|}{2}.
```

Indeed the minimum is the smaller of the least magnitude and the least depth. The pair means $`m`$ and $`m+g`$ are at distance $`|g|`$ and each pair has the same absolute lag $`|d|`$. The displayed algebra follows by expressing minimum and maximum of the pair means through their midpoint and distance.

Put $`A(u,w,g)=\langle q(u,w),q(u+g,w+g)\rangle`$. This scalar function is smooth and compactly supported in three variables. The exact mixed energy expressions are $`H=\int_{\mathbb R^3}\ell A`$ and $`H_h=h^3\sum_{i,j,l\in\mathbb Z}(\ell A)(ih,jh,lh)`$. One factor $`h`$ in the sum comes from the discrete normalized Gram entry and the other two from the sampled wedge columns. Using the wedge orientation with positive label first in both factors accounts for the factor $`\sqrt2`$ in $`q`$.

For each of the three absolute values, make one of the respective coordinate changes

```math
(u,w,g)\mapsto (g,u,w),\qquad
(u,w,g)\mapsto (u-w,w,g),\qquad
(u,w,g)\mapsto (u+w+g-1,u,w).
```

Each change has determinant of absolute value one, and maps the mesh $`h\mathbb Z^3`$ bijectively onto itself because $`1=nh`$. Call the first coordinate $`r`$. For each $`r`$, integrate the transformed smooth factor in the two tangential coordinates to get $`a(r)`$. Their trapezoidal sum differs from $`a(r)`$ by $`O(h^3)`$ uniformly in $`r`$. This follows from the smooth compact-support one-dimensional estimate applied twice, with bounded derivatives uniform on a common support. The remaining quadrature contribution is therefore the one-dimensional error for $`F(r)=-|r|a(r)/2`$, up to $`O(h^3)`$. On each half-line $`F`$ is smooth. The trapezoid error on a cell with left endpoint $`r`$ is $`h^3F''(r)/12+O(h^4)`$, using the derivative from inside that half-line at the origin. The origin lies on the mesh. Summing over the two half-lines gives

```math
h\sum_{l\in\mathbb Z}F(lh)-\int_{\mathbb R}F(r)\,dr
=-\frac{h^2}{12}\bigl(F'(0+)-F'(0-)\bigr)+O(h^3)
=\frac{h^2}{12}a(0)+O(h^3).
```

The same argument without a derivative jump gives $`O(h^3)`$ for the smooth constant part of the mixed kernel and for the sampled squared norm. Finally the integrals $`a(0)`$ are the displayed three terms. At $`u=w`$ use $`g\mapsto w+g`$ for the second factor. At $`u+w+g=1`$ the partner is $`(1-w,1-u)`$.

The three displayed functionals extend continuously to normalized tensors supported in $`[-A,A]^2`$ in the $`H^\sigma`$ topology for $`\sigma\gt 1/2`$. The first and third use the $`L^2`$ norm and pairing, since the normalization is bounded and the reflection preserves Lebesgue measure. For the middle term, the restriction to $`(u,-u)`$ is an $`L^2`$ trace by the Sobolev trace bound, and its integral is taken on a bounded interval in $`u`$ with a smooth bounded depth weight. The trace bound also holds for Hilbert-space-valued tensors. It follows by Fourier transform in coordinates tangent and normal to the line and Cauchy--Schwarz with the integrable weight $`(1+|\xi_{\rm normal}|^2)^{-\sigma}`$. Positive and negative slots can be restricted to their respective signs after taking these traces.

## Finite sign and selection of the left endpoint

Take $`N=\lfloor n/20\rfloor`$ and $`Z_N=(L_N\otimes L_N)Z`$. The uncut factors tend to $`Z`$ in $`H^{21/40}`$ by bounded convergence of the Fourier multipliers. The actual dual is produced by the coefficient map

```math
(E_n f)_i=n^{-1/2}\zeta(i/n)(L_N f)(i/n),\qquad |i|\le b_n,\qquad
B_n=\frac{(\bigwedge^2E_n)B(\bigwedge^2E_n)^*}
{\operatorname{tr}((\bigwedge^2E_n)B(\bigwedge^2E_n)^*)}.
```

The denominator is positive for all sufficiently large $`n`$ and equals $`1+o(n^{-2})`$. This construction preserves every Plücker test, including when the old optimizer has infinite rank. Smooth tensors used to evaluate the quadrature limit need no dual feasibility of their own. The cutoff low continuum objective is $`1+o(n^{-2})`$, and the uniform quadrature estimate and smooth computation give

```math
\operatorname{tr}(C_{n,b_n}B_n)=1+\frac{c_B}{n^2}+o(n^{-2}),\qquad
c_B=\frac1{12}\left(\|q\|_2^2+
\left\|\int q(w,w)\,dw\right\|^2+k_B(1)\right).
```

In fact $`c_B\ge2/3`$. Extend $`q`$ by zero to the full unit square and let $`(Rq)(u,w)=q(1-w,1-u)`$. At lag $`d=u-w`$, put $`T=1-|d|`$ and take $`y=\min(u,w)`$, so $`0\le y\le T`$. The change of variables to $`(d,y)`$ has Jacobian of absolute value one on each sign of $`d`$. Reflection sends $`y`$ to $`T-y`$. The raw kernel $`\min(y,T-y,y',T-y')`$ is invariant under reflecting either argument separately. Consequently the raw objective is unchanged on replacing both factors by $`q_e=(q+Rq)/2`$. At row $`y_0`$ put $`m=\min(y_0,T-y_0)`$. The full row integral is

```math
\int_0^T\min(m,y,T-y)\,dy=m(T-m)\le T^2/4 .
```

Symmetry and Schur's bound give $`1=\langle CZ,Z\rangle\le\|q_e\|_2^2/4`$. Since $`R`$ is a self-adjoint isometry, $`\|q\|_2^2+k_B(1)=2\|q_e\|_2^2\ge8`$. The remaining term in $`12c_B`$ is a squared norm. This proves strict separation at the finite orders.

The exact norm on each full lag improves this bound to $`c_B\ge\pi^2/12`$. Use the positive weight $`v(y)=\sin(\pi\min(y,T-y)/T)`$ inside $`(0,T)`$. For $`0\lt y\le T/2`$, reflection of the second variable and integration by parts give

```math
2\int_0^{T/2}\min(y,z)\sin(\pi z/T)\,dz
=\frac{2T^2}{\pi^2}\sin(\pi y/T).
```

Reflection gives the same relation on the other half. Thus the weighted Schur bound is $`2T^2/\pi^2`$, and the weight attains it. The vanishing of the weight at the two endpoints affects a null set. Integrate the bound over the lags and use $`T\le1`$ to obtain $`1\le(2/\pi^2)\|q_e\|_2^2`$. Substituting $`2\|q_e\|_2^2`$ into the numerator proves the claim.

For every fixed $`x\lt a_-`$ in $`(0,1)`$ the strict inequality $`\gamma(x)\lt 1`$ gives eventual SOS at $`\lfloor xn\rfloor`$. Hence $`\liminf b_{\rm SOS}(n)/n\ge a_-`$. If $`a_-=a_+`$, the strict inequality on the right gives the reverse upper bound. Otherwise for each $`a_-\lt x\lt a_+`$ choose $`a,a'`$ between $`a_-`$ and $`x`$ as above. The sampled negative pairing yields $`b_{\rm SOS}(n)\lt \lfloor xn\rfloor`$ for all large $`n`$, using restriction in bandwidth. Letting $`x\downarrow a_-`$ proves the upper bound. No uniformity as $`x`$ approaches the endpoint is needed.

**An upper bound near a plateau endpoint.** If $`a_-\lt a_+`$, then for every fixed $`0\lt \epsilon\lt 1`$,

```math
b_{\rm SOS}(n)\lt \lfloor a_- n+n^\epsilon\rfloor
\quad\text{for all sufficiently large }n .
```

Use an optimizer at $`a=a_-`$ and two fixed larger widths $`a'\lt x`$ in the same unit interval. All preceding optimizer, regularity and sign arguments apply at this endpoint because only a band of equal value on its right is required. Form the witness first at $`b_n/n\to x`$. On old coefficients supported in $`I_a`$, the part of $`E_n`$ on indices $`|i|\gt \lfloor an+n^\epsilon\rfloor`$ has operator norm $`O_M(n(1+n^\epsilon)^{-M})`$ for every $`M`$. Indeed its kernel is $`n^{-1/2}\zeta(i/n)`$ times the low convolution kernel at $`i/n-s`$, bounded there by $`C_M n(1+n^\epsilon)^{-M}`$ by periodized Schwartz decay; the Hilbert–Schmidt bound sums over $`O(n)`$ rows and integrates over a bounded interval. The circle length rules out a shorter wrap-around distance on the support. Taking $`M`$ sufficiently large yields $`o(n^{-2})`$. The full coefficient map is a contraction by the sampling isometry and the cutoff. The exterior-square difference is thus $`o(n^{-2})`$ in operator norm, so truncation changes the trace and the pairing with the bounded finite Gram by $`o(n^{-2})`$. The strictly positive margin survives.

## Comparison with the one-step deficit test

For the old finite band $`b_n`$ in the interior of a possible plateau, write $`\delta_B=1-\operatorname{tr}(C_{n,b_n}B)`$ for an old trace-one dual. In the [one-step extension theorem](toeplitz-two-label-extension.md), $`G_1(B)`$ is the maximal reduction in this deficit when adding the two boundary diagonals. Its auxiliary gain $`D_1(B)\ge0`$ satisfies $`|G_1(B)-D_1(B)|\le C_A D_1(B)/n`$ when $`(b_n+1)/n\le A\lt 1`$ for large $`n`$. For the sampled block above, $`\delta_{B_n}=-c_B/n^2+o(n^{-2})`$. Thus $`D_1(B_n)-\delta_{B_n}\ge c_B/n^2+o(n^{-2})`$, and the error divided by $`D_1(B_n)-\delta_{B_n}`$ is $`O_A(1/n)`$, regardless of how small $`D_1(B_n)`$ is. This puts a strict witness inside the formerly unresolved scale. The old band already fails the SOS test here.

One can also realize a nonnegative old deficit in the same band. Use a trace-one interval-supported block $`P_n`$ from the rank-three examples of the one-step theorem, with $`p_n=\delta_{P_n}\ge3/4`$ and $`D_1(P_n)`$ of order $`1/n`$. Put $`r_n=-\delta_{B_n}\gt 0`$ and $`t_n=r_n/(r_n+p_n)`$. The convex combination $`(1-t_n)B_n+t_nP_n`$ has zero deficit and auxiliary gain at least $`t_nD_1(P_n)`$, of order at least $`n^{-3}`$. Indeed feasible extensions add and the auxiliary objective is linear in the extension, so the gain is superadditive and positively homogeneous. To obtain a strictly positive deficit, replace the mixing weight by $`(r_n+t_nD_1(P_n)/2)/(r_n+p_n)`$. This is in $`(t_n,1)`$ eventually, produces deficit $`t_nD_1(P_n)/2`$, and gives gain at least twice that deficit. These mixed examples use an old band already known to fail. They give no sign at the integer nearest to $`a_-n`$ and do not determine a second-order asymptotic for the optimized finite multiplier.

For the optimized comparison the appendix proves a uniform improvement along sequences of blocks whose objective tends to one. On a unit level with room to the right, the suprema of the true and auxiliary gains minus the old deficit differ by $`o(n^{-2})`$. Thus the positive margin above is also decisive after optimization.

## Appendix. Near-optimal blocks in the one-step test

Suppose $`0\lt a\lt a'\lt 1`$ and $`\gamma(a)=\gamma(a')=1`$. Let $`b_n/n\to a`$, $`k_n=b_n+1\lt n`$, and let $`B_n`$ be trace-one feasible real Plücker duals on the old wedges, with $`\operatorname{tr}(C_{00,n}B_n)\to1`$. Use the normalized signed coefficient basis and let $`f_{\pm,n}=\mathcal P_{B_n}e_{\pm k_n}`$ as in the two-label extension theorem. Then

```math
n\left(\|f_{+,n}\|_{\rm HS}^2+\|f_{-,n}\|_{\rm HS}^2\right)\longrightarrow0.
```

In particular, $`D_1(B_n)=o(n^{-1})`$, $`G_1(B_n)=o(n^{-1})`$, and $`|D_1(B_n)-G_1(B_n)|=o(n^{-2})`$. These conclusions allow singular $`B_n`$ and do not assume the old finite bands are SOS.

### Discrete and continuous boundary rows

Put $`U_n=V_{n,b_n}`$, $`U'=V_{a'}`$, and $`X'=\bigwedge^2 U'`$. Use the two coefficient maps $`E_{\nu,n}:U_n\to U'`$ of the window comparison, $`\nu=0,1`$, and write $`R_{\nu,n}=\bigwedge^2 E_{\nu,n}`$. Their cutoff $`\zeta`$ equals one on a neighborhood of $`[-a,a]`$. Their Schwartz functions $`\phi_\nu`$ have integral one, since the corresponding window has value one at the center of its frequency chart. Also $`\|E_{\nu,n}\|\le1`$ and $`\sum_\nu R_{\nu,n}^*R_{\nu,n}\preceq I`$.

Fix a choice $`j_n=k_n`$ or $`j_n=-k_n`$ and put $`s_0=\lim j_n/n=\pm a`$. In the old-first orientation $`J_{j_n}u=u\wedge e_{j_n}`$, define

```math
Q_n=\sqrt n\,J_{j_n}^*C_n|_{\bigwedge^2 U_n} .
```

This map is uniformly bounded. In antisymmetric tensor coordinates its row with old label $`i`$ has entries $`\sqrt{2/n}\,K(i/n,j_n/n,p/n,q/n)`$ on $`p+q=i+j_n`$, and zero elsewhere. Different rows are supported on disjoint sums and each row contains at most $`2b_n+1`$ entries. The factor $`\sqrt2`$ accounts for the two ordered tensor entries of an old-first wedge.

For $`s\in[-a',a']`$ define $`Q(s):X'\to U'`$ by

```math
(Q(s)z)(t)=\sqrt2\int K(t,s,u,t+s-u)\,z(u,t+s-u)\,du,\qquad t\in[-a',a'] .
```

Here $`z`$ is an antisymmetric tensor extended by zero. A Cauchy–Schwarz bound in $`u`$, followed by the substitution $`v=t+s-u`$, gives a uniform operator bound. For smooth compactly supported tensors, $`Q(s)`$ depends continuously on $`s`$ in $`U'`$ by the Lipschitz bound on $`K`$. Density and the uniform operator bound extend this to strong continuity on $`X'`$. For a unit $`e`$ supported outside the old band, the adjoint of the old-first continuum map $`J_e x=x\wedge e`$ applied to the Gram on an old tensor is $`\int e(s)Q(s)z\,ds`$, restricted to $`V_a`$.

For each smooth antisymmetric tensor $`z`$ compactly supported in $`(-a,a)^2`$,

```math
\|Q_nR_{\nu,n}^*z-(-1)^{\nu j_n} E_{\nu,n}^*Q(s_0)z\|_{U_n}\longrightarrow0.
\tag{1}
```

Indeed the entries of $`R_{\nu,n}^*z`$ are

```math
(-1)^{\nu(p+q)}n^{-1}z(p/n,q/n)+O_z(n^{-2})
```

uniformly in $`p,q`$. This follows by changing variables in the two Schwartz integrals, using their unit integral, their finite first moments and $`\zeta z=z`$ in both coordinates. The entrywise error has tensor norm $`O_z(n^{-1})`$, so the uniform bound on $`Q_n`$ absorbs it. On each retained sum, the checkerboard factor becomes $`(-1)^{\nu(i+j_n)}`$. Applying the row of $`Q_n`$ to the sampled tensor gives a Riemann sum for the integral defining $`Q(j_n/n)z`$, times $`n^{-1/2}(-1)^{\nu(i+j_n)}`$. The Riemann error before this factor is $`O_z(n^{-1})`$, uniformly for old $`i`$, by compact support and the uniform Lipschitz bound on the integrand. Values of $`z`$ outside the old grid vanish for all large $`n`$. Replacing $`j_n/n`$ by $`s_0`$ gives uniform $`o_z(1)`$ in the unscaled values. Finally, $`E_{\nu,n}^*Q(s_0)z`$ is $`n^{-1/2}(-1)^{\nu i}(Q(s_0)z)(i/n)`$ plus an error tending to zero in $`U_n`$, by the same Schwartz integral estimate. The function $`\zeta Q(s_0)z`$ is Lipschitz and compactly supported in $`(-a',a')`$. This proves (1).

### Passing the projected couplings to the continuum

Write $`F_n=B_n^{1/2}`$. It suffices to show $`\operatorname{tr}(Q_nF_nT_n)\to0`$ for arbitrary $`T_n\in\mathcal K_{B_n}`$ of Hilbert–Schmidt norm at most one. In fact the supremum of the absolute value of this trace is $`\sqrt n\,\|f_{\pm,n}\|_{\rm HS}`$, by orthogonal projection. Put $`X_n=F_n T_n`$. The operator

```math
M_n=\begin{pmatrix} B_n&X_n\\X_n^*&T_n^*T_n\end{pmatrix}
```

is positive and feasible on wedges after adjoining a single abstract unit label. Its trace is at most two. Feasibility follows because the only new Plücker equations are $`\operatorname{Alt}(F_nT_n)=0`$.

Along any subsequence, the established two-window compactness theorem allows a further subsequence such that $`B_{\nu,n}=R_{\nu,n}B_nR_{\nu,n}^*\to B_\nu`$ in trace norm. The two limit traces add to one. Each $`B_\nu`$ is supported on $`\bigwedge^2 V_a`$, is feasible, and has zero deficit at multiplier one. Push $`M_n`$ through $`E_{\nu,n}`$ on the old coefficients and the identity on the abstract new coefficient. Its old compression is $`B_{\nu,n}`$ and its cross block is $`Y_{\nu,n}=R_{\nu,n}X_nE_{\nu,n}^*`$. The two pushed operators are positive and trace bounded, and after another subsequence have trace-class limits in the weak star topology given by pairing with compact operators. This follows from weak star compactness of the trace-class ball on a separable Hilbert space. The limits are positive and every finite Plücker equation passes by finite-rank pairing. Their old blocks are $`B_\nu`$, and their new diagonal traces are at most one. Let $`Y_\nu`$ denote their cross blocks. The output and input of $`Y_\nu`$ are supported on $`\bigwedge^2 V_a`$ and $`V_a`$, respectively. For the input, if $`P_\epsilon`$ projects onto $`a+\epsilon\lt |t|\le a'`$, then $`\|P_\epsilon E_{\nu,n}\|\to0`$ by Schwartz decay and the old bandwidth assumption. Since $`\|X_n\|_1\le1`$, it follows that $`Y_\nu P_\epsilon=0`$, and then $`Y_\nu|_{V_a^\perp}=0`$. Output support follows from positivity and the old support of $`B_\nu`$.

For each $`\nu`$ the scalar function $`s\mapsto\operatorname{tr}(Q(s)Y_\nu)`$ is continuous by strong continuity, the uniform bound and trace-norm approximation of $`Y_\nu`$ by finite-rank maps. It vanishes almost everywhere in $`a\lt |s|\lt a'`$. To see this, replace the abstract new label in the limit extension by any unit $`e`$ supported in $`a\lt |s|\lt a'`$, and multiply that label by $`r\in\mathbb R`$. All finite coefficient compressions remain feasible, and the whole continuum pairing with $`I-C`$ is nonnegative since $`\gamma(a')=1`$. The constant term is zero. The linear coefficient is $`-2\int e(s)\operatorname{tr}(Q(s)Y_\nu)\,ds`$ and hence vanishes for all such $`e`$. In particular,

```math
\operatorname{tr}(Q(s_0)Y_\nu)=0 .
\tag{2}
```

Take a finite-rank projection $`\Pi`$ onto wedges of a finite-dimensional space of smooth coefficient functions compactly supported in $`(-a,a)`$. It can be chosen so that $`\epsilon_\Pi=\sum_\nu\operatorname{tr}((I-\Pi)B_\nu)`$ is arbitrarily small. Set $`A_n=\sum_\nu R_{\nu,n}^*\Pi R_{\nu,n}`$, a positive contraction. Then

```math
\limsup_n\|(I-A_n)F_n\|_{\rm HS}^2
\le\lim_n\operatorname{tr}((I-A_n)B_n)=\epsilon_\Pi .
```

Here we used $`(I-A_n)^2\preceq I-A_n`$, trace-norm convergence of the two old blocks, and their total trace one. Inserting $`A_n`$ after $`Q_n`$ in $`\operatorname{tr}(Q_nX_n)`$ therefore costs at most $`O(\sqrt{\epsilon_\Pi})`$ in upper limit. By (1), applied in operator norm on the finite-dimensional range of $`\Pi`$, the resulting trace is

```math
\sum_\nu (-1)^{\nu j_n}\operatorname{tr}\!\left(Q(s_0)\Pi Y_{\nu,n}\right)+o(1).
```

The traces converge for fixed $`\Pi`$, since $`Q(s_0)\Pi`$ is finite rank. By (2) and positivity of each limit extension,

```math
|\operatorname{tr}(Q(s_0)\Pi Y_\nu)|
\le\|Q(s_0)\|\sqrt{\operatorname{tr}((I-\Pi)B_\nu)} .
```

For this inequality factor the cross block as the product of two Hilbert–Schmidt Gram factors and use that the trace of the new diagonal is at most one. The checkerboard signs have absolute value one, so no parity assumption is needed. Letting $`\epsilon_\Pi`$ tend to zero proves $`\operatorname{tr}(Q_nX_n)\to0`$ on the extracted subsequence. As every original subsequence has such a further subsequence, the result holds for every sequence of the trial maps. Apply this argument to both boundary labels. The gain assertions follow from the old bound $`D_1(B_n)\le\sum_\pm\|f_{\pm,n}\|_{\rm HS}^2`$ and the relative comparison of $`G_1`$ with $`D_1`$.

### Consequences for the optimized tests

Let $`\delta_B=1-\operatorname{tr}(C_{00,n}B)`$ and let $`\delta_{\min,n}=1-\gamma_{n,b_n}`$. All suprema here are over trace-one feasible old $`B`$. For both $`D_1`$ and $`G_1`$ the crude uniform bound is $`O(n^{-1})`$, by the disjoint-lag row estimate and the relative comparison. Their suprema after subtracting $`\delta_B`$ are at least $`-\delta_{\min,n}\to0`$ from zero extension. Thus an $`o(n^{-2})`$-maximizing sequence for either supremum has $`\delta_B\to0`$ and obeys the suppression theorem. Consequently

```math
\begin{aligned} \sup_B(D_1(B)-\delta_B)&=-\delta_{\min,n}+o(n^{-1}),\\ \sup_B(G_1(B)-\delta_B)&=-\delta_{\min,n}+o(n^{-1}),\\ \left|\sup_B(G_1(B)-\delta_B)-\sup_B(D_1(B)-\delta_B)\right|&=o(n^{-2}). \end{aligned}
```

If the old finite band is SOS and the enlarged band is not, any trace-one old block of a separating extension has $`0\le\delta_B\lt G_1(B)=O(n^{-1})`$, and therefore $`\delta_B=o(n^{-1})`$ by the theorem. The old multiplier gap also satisfies $`0\le 1-\gamma_{n,b_n}\le\delta_B=o(n^{-1})`$. Conversely, if $`1-\gamma_{n,b_n}\ge c/n`$ for some $`c\gt 0`$ along a sequence, the new band is SOS eventually along that sequence. This applies at the left endpoint of a putative positive-length unit interval and in its interior, provided there is a wider unit-width parameter $`a'\gt a`$. The second-order sampling argument in the main theorem resolves the sign at fixed interior proportions.

There is also a statement without fixing the finite coefficient to one. Along the same sequences,

```math
0\le \gamma_{n,b_n+1}-\gamma_{n,b_n}=o(n^{-1}).
```

Indeed, take a trace-one maximizer on the new band and denote its old trace by $`t_n`$. The old-to-one-new commutator block has norm $`O(n^{-1/2})`$, its old-to-double-new block has norm $`O(n^{-1/2})`$ by the zero-lag entry bound, and the new compression has norm $`O(n^{-1})`$. Positive block Cauchy–Schwarz bounds the objective by $`t_n\gamma_{n,b_n}+O(n^{-1/2})`$. Both multipliers tend to one, so $`t_n\to1`$ and the normalized old compression $`B_n`$ has objective tending to one. At $`\lambda_n=\gamma_{n,b_n}`$, this compression has nonnegative deficit. The gain bound gives $`G_{\lambda_n}(B_n)\le(1+O(n^{-1}))\,D_{\lambda_n}(B_n)\le(1+O(n^{-1}))\sum_\pm\|f_{\pm,n}\|_{\rm HS}^2/\lambda_n=o(n^{-1})`$. Multiplying the fixed-block comparison by $`t_n`$ bounds the nonnegative multiplier increment.
