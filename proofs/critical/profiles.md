# An SOS sign reversal on smooth Toeplitz profiles when the matrix order doubles

**English** · [简体中文](profiles.zh-CN.md) · [Repeating diagonal coefficients](repetition.md) · [Toeplitz bandwidth results](../../README.md)

In every proportional band where the continuous Toeplitz SOS multiplier exceeds one, a fixed finite-dimensional family of smooth coefficients exhibits the following reversal. At each sufficiently large order $`n`$, some member is non-SOS at order $`n`$ and has an SOS multiplier strictly below one at order $`2n`$. The same member is sampled at both orders and both multipliers optimize over all Gram representations on that coefficient space. The member may vary with $`n`$. The proof gives a comparison uniform over all subspaces of a fixed smooth space and all imposed dual-rank bounds.

## The two physical Grams

Let $`0\lt A\lt 1`$. At order $`n`$ use the real Toeplitz shifts of Frobenius norm one with signed offsets $`|i|\le\lfloor An\rfloor`$ as the orthonormal coefficient basis. The multiplier is the least $`\lambda`$ making the following polynomial a sum of squares on the indicated coefficient subspace.

```math
\lambda\big(\|X\|_F^2\|Y\|_F^2-\langle X,Y\rangle_F^2\big)
 -\tfrac12\|XY-YX\|_F^2 .
```

The full continuous multiplier at proportional bandwidth $`A`$ is $`\gamma(A)`$. Its coefficient Hilbert space is $`L^2([-A,A];\mathbb R)`$. Fix a finite-dimensional real subspace $`W\subset C_c^\infty((-A,0)\cup(0,A))`$ with the $`L^2`$ metric. Sample by $`(S_nf)_i=n^{-1/2}f(i/n)`$. On $`\Lambda^2W`$ let $`C_\infty^W`$ be the continuous natural Gram of the energy $`\|XY-YX\|_F^2/2`$. Let $`C_n^W,D_n^W`$ be the pullbacks under $`\Lambda^2S_n`$ of the order-$`n`$ natural Gram and exterior metric. In this common coordinate system the smooth compactly supported metric integrands give $`D_n^W=I+O_{W,M}(n^{-M})`$ for every positive integer $`M`$.

There is a self-adjoint operator $`Q^W`$ with the following expansion and lower bound in the order of self-adjoint operators. The error is in operator norm.

**(1)**

```math
C_n^W=C_\infty^W+n^{-2}Q^W+O_W(n^{-3}),\qquad
Q^W\succeq\frac{\pi^2}{12}C_\infty^W.
```

For a real exterior vector $`z`$, let $`Z`$ be its antisymmetric kernel under the isometry sending $`f\wedge g`$ to $`(f\otimes g-g\otimes f)/\sqrt2`$. On positive magnitudes set

```math
q(u,w)=\frac{\sqrt2\,Z(u,-w)}{\sqrt{(1-u)(1-w)}},\qquad
(Rq)(u,w)=q(1-w,1-u),\qquad q_e=\tfrac12(q+Rq),
```

extending $`q`$ by zero. The overlap of the two end intervals in the shift commutator gives the physical energy as the integral of $`q(u,w)q(u+g,w+g)`$ against the folded length below. Its discrete counterpart is the same three-dimensional grid sum with spacing $`1/n`$ and volume factor $`n^{-3}`$.

```math
\ell(u,w,g)=\tfrac12\big(1-|g|-|u-w|-|u+w+g-1|\big).
```

Each of the three crease planes becomes a coordinate plane by an affine unimodular substitution preserving the mesh. The two tangential trapezoidal sums have error of arbitrarily high inverse-power order. For the normal variable, the difference between the trapezoidal sum of $`-|r|h(r)/2`$ and its integral is $`h(0)/(12n^2)+O(n^{-3})`$. This follows by summing the ordinary cell error on each half-line, keeping the jump in the derivative at zero. The three planes therefore give

```math
12\langle Q^Wz,z\rangle=2\|q_e\|_2^2+
                 \left|\int q(w,w)\,dw\right|^2 .
```

At a fixed lag $`u-w`$, put $`T=1-|u-w|`$ and $`y=\min(u,w)`$. The kernel $`\min(y,T-y,y',T-y')`$ on $`[0,T]`$ is invariant under reflecting either variable separately, so only $`q_e`$ contributes to the continuous energy. The positive function $`\sin(\pi\min(y,T-y)/T)`$ is an eigenfunction of eigenvalue $`2T^2/\pi^2`$, by integration on $`[0,T/2]`$ and reflection. The weighted Schur bound gives the same number as the operator norm. Integrating in the lag proves $`\langle C_\infty^Wz,z\rangle\le (2/\pi^2)\|q_e\|_2^2`$. Polarization on the fixed finite space gives the operator-norm remainder in (1). [Physical quadrature and lag norm in the bandwidth selection theorem](../toeplitz-sos-threshold-selection.md)

Subtracting the expansion at $`2n`$ from the one at $`n`$ gives

**(2)**

```math
C_n^W-C_{2n}^W\succeq
       \frac{\pi^2}{16n^2}C_\infty^W-K_W n^{-3}I.
```

## Optimizing over Gram representations and rank

For $`V\subset W`$ with $`\dim V\ge2`$, let $`g_{n,r}(V)`$ maximize $`\mathrm{tr}(C_n^WB)/\mathrm{tr}(D_n^WB)`$ over positive trace-one duals $`B`$ on $`\Lambda^2V`$ of rank at most $`r`$ that annihilate every quadratic Plücker relation. Write $`g_n(V)`$ for the unrestricted value. For large $`n`$, sampling is injective on $`W`$. It identifies the whole feasible cone on $`V`$ with that on $`S_nV`$ by exterior pushforward and its inverse. Hence $`g_n(V)`$ is the true least SOS multiplier on the finite sampled subspace.

Use an optimizer at order $`2n`$ as the abstract dual at order $`n`$. Both metric traces are $`1+O_{W,M}(n^{-M})`$. Its continuous energy differs from its normalized fine energy by $`O_W(n^{-2})`$. Equation (2) then gives, uniformly over $`V`$ and all integers $`r\ge1`$, including the unrestricted maximum,

**(3)**

```math
g_{n,r}(V)\ge
   \left(1+\frac{\pi^2}{16n^2}\right)g_{2n,r}(V)-K'_W n^{-3}.
```

## Strict sign reversal

Assume $`\gamma(A)\gt 1`$. There are a fixed smooth ambient space $`W`$, an integer $`d`$, and a smooth one-parameter family of $`d`$-dimensional subspaces of $`W`$ such that, for every sufficiently large $`n`$, a member $`V_n`$ satisfies

**(4)**

```math
g_{2n}(V_n)=1-\frac{\pi^2}{32n^2},\qquad
g_n(V_n)\ge 1+\frac{\pi^2}{32n^2}-O_W(n^{-3}).
```

Indeed strictness and finite-dimensional approximation give smooth orthonormal profiles $`f_1,\ldots,f_d`$ supported strictly inside the band away from zero, whose continuous subspace multiplier exceeds one. One can approximate a strict finite witness and orthonormalize the approximating profiles, since exterior pushforward preserves feasibility and the natural Gram is bounded. Choose smooth orthonormal $`u_1,\ldots,u_d`$ supported strictly on the positive half-band, orthogonal to all $`f_i`$. Such functions exist after imposing finitely many orthogonality conditions. Take

```math
W=\mathrm{span}\{f_i,u_i:1\le i\le d\},\qquad
V(t)=\mathrm{span}\{\cos(t)f_i+\sin(t)u_i:1\le i\le d\}.
```

At $`t=0`$ the fine-grid multiplier exceeds one for all sufficiently large $`n`$ by (1). At $`t=\pi/2`$ it is zero, since every matrix in the sampled subspace is a polynomial in the same one-sided shift. In the displayed orthonormal coordinates, optimizing a continuous quotient over the fixed compact trace-one Plücker set in $`\Lambda^2\mathbb R^d`$ makes $`g_{2n}(V(t))`$ continuous in $`t`$. The intermediate value theorem gives $`t_n`$ with the fine value in (4), and (3) proves the coarse bound. Both sampled subspaces fit inside the original proportional band. This result assumes no positive-length unit level. At bandwidth $`\lfloor 2nA\rfloor`$, the unrestricted multiplier converges to $`\gamma(A)\gt 1`$. Thus the full fine band eventually has a strict separating dual using directions outside $`S_{2n}V_n`$.
