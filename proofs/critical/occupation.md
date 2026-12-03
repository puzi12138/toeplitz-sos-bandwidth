# Occupation of escaping coefficient subspaces at the Toeplitz SOS threshold

**English** · [简体中文](occupation.zh-CN.md) · [Critical-band criteria](README.md) · [Approximation under the correlation bound](density.md)

For $`0\lt a\lt 1`$ let $`V=L^2([-a,a];\mathbb R)`$. Let $`C=C_a\ge0`$ be the natural Gram operator for half the squared Toeplitz commutator. Its largest expectation over real positive trace-one Plücker duals $`B`$ is the genuine SOS multiplier $`\gamma(a)`$. Feasibility means that $`B`$ pairs to zero with all quadratic relations on simple wedges. We use the isometric embedding $`x\wedge y=(x\otimes y-y\otimes x)/\sqrt2`$. Write $`Z=(z_\nu)_\nu`$ for a Hilbert-valued factor of $`B=\sum_\nu z_\nu z_\nu^{\ast}`$ and $`R=\mathrm{Tr}_2 B`$ for its one-coordinate marginal.

## Double and single occupation

**Theorem 1.** Suppose a fixed dual attains $`\lambda=\gamma(a)\gt u_{\ast}`$, where

```math
u_{\ast}=\max\{4(1-\sqrt{3/5}),\,\log(5/2),\,3/4\}\lt 1 .
```

Let $`Q_N`$ be any real orthogonal coefficient projections tending strongly to zero. They may have infinite rank and need not preserve either sign of the coefficient. Let $`t_{j,N}`$ be the probability under $`B`$ that exactly $`j`$ of the two coefficients belong to $`\mathrm{ran}Q_N`$. Then

**(1)**

```math
t_{2,N}=o(\sqrt{t_{1,N}}).
```

Precisely, for all sufficiently large $`N`$, zero single occupation implies zero double occupation. Along every subsequence of positive double occupation, $`t_{1,N}/t_{2,N}^2\to\infty`$. The result holds at every proper-band unit optimizer, including the two endpoints of a possible unit plateau. No assumption on its length is required.

**Energy in the escaping subspace.** For each $`N`$, let $`\mu_N`$ be the supremum over all *normalized feasible* densities supported in $`\Lambda^2\mathrm{ran}Q_N`$, taking zero for an empty test class. Then $`\limsup_N\mu_N\le u_{\ast}`$. To verify uniformity, fix $`a\lt a'\lt 1`$ and a smooth cutoff equal to one on the old band and supported inside the larger band. The real and realified-complex Fourier window comparison, with cutoff frequency $`m`$, gives for every such density $`D`$

**(2)**

```math
\mathrm{tr}(CD)\le\gamma(a')\mathrm{tr}(L_m D L_m^{\ast})+u_{\ast}+e_m, \qquad e_m\longrightarrow0 .
```

Here $`L_m`$ is the real low-window exterior map of finite rank. The realified high-window multiplier, including its factor $`1/2`$, is at most $`u_{\ast}`$ and its trace is at most one. The operator error $`e_m`$ is uniform on trace-one inputs. Since $`\Lambda^2 Q_N\to0`$ strongly and is self-adjoint, $`\|L_m\Lambda^2Q_N\|\to0`$ for fixed $`m`$. This follows by applying strong convergence to the finite-dimensional range of $`L_m^{\ast}`$. The low trace is bounded by the square of this norm for every $`D`$ in the supremum. Take the upper limit over $`N`$, then let $`m`$ increase. In particular, the estimate applies first to the normalized double-occupation compression, even when its trace is arbitrarily small. [High-frequency bound and rank thresholds](../endpoints/rank-thresholds.md) · [Effective real and complex windows](../endpoints/finite-windows.md)

**The old and escaping coefficient blocks.** Suppress $`N`$ and put $`Q=Q_N`$, $`P=I-Q`$. Write $`Z_0=(P\otimes P)Z`$, $`Z_2=(Q\otimes Q)Z`$, $`Z_1=Z-Z_0-Z_2`$ and $`t_j=\|Z_j\|^2`$. Let $`\Pi_1=P\otimes Q+Q\otimes P`$, $`E_{ij}=\langle CZ_i,Z_j\rangle`$ and $`W=(P\otimes Q)Z`$. Thus $`\|W\|^2=t_1/2`$. The only term that couples two retained slots directly to two discarded slots satisfies

**(3)**

```math
|E_{02}|\le M_a t_1,\qquad M_a=2a\|K_a\|_\infty.
```

Here $`K_a(s,t,u,v)`$ is the bounded natural kernel on $`s+t=u+v`$ in the ordered antisymmetric convention. It is alternating in both pairs. To see the placement in (3), first take $`z=x\wedge y`$ and $`w=(P\otimes Q)z`$. Expanding the four products gives $`z_0(s,t)z_2(u,v)=w(s,u)w(t,v)-w(s,v)w(t,u)`$. The two terms contribute equally after exchanging $`u,v`$ in the integral. For the first term, the row $`(s,u)`$ has difference $`d=s-u`$, the column $`(t,v)`$ has difference $`-d`$, and every such row or column section has length at most $`2a`$. Schur's inequality, after identifying section $`-d`$ with $`d`$, bounds this term by $`M_a\|w\|^2`$. The pulled-back factors are defined almost everywhere on the integration plane, since each scalar coordinate pulls null sets back to null sets. The resulting identity equates bounded quadratic forms on all simple wedges. Their difference therefore pairs to zero with every feasible trace-class $`B`$, by finite coefficient compression and convergence in trace norm. This proves (3) for arbitrary orthogonal $`P,Q`$ and column rank. [Fixed-band compression and Plücker reshuffling](../endpoints/rank-rate.md#compression-on-the-original-band)

**Stationarity.** Dilation by $`I+sQ`$ on both coefficients preserves feasibility. Differentiating the energy minus $`\lambda`$ times the trace at $`s=0`$ gives $`\langle CZ,Z_1+2Z_2\rangle=\lambda(t_1+2t_2)`$. Exterior compression preserves feasibility, so $`E_{22}\le\mu_N t_2`$ if $`t_2\gt 0`$ by normalizing first and then multiplying by $`t_2`$. The same inequality is automatic at $`t_2=0`$. Regrouping the stationarity identity yields

**(4)**

```math
\lambda t_1+2(\lambda t_2-E_{22}) =\langle\Pi_1 CZ,Z_1\rangle+2E_{02}+2E_{12}.
```

Set $`h=(\lambda-u_{\ast})/2\gt 0`$. For all sufficiently large $`N`$, $`\mu_N\le\lambda-h`$. Put $`v_N=\|\Pi_1 CZ\|`$. This tends to zero by strong convergence, since $`CZ`$ is fixed in the column tensor space. Also $`|E_{12}|\le\|C\|\sqrt{t_1t_2}`$. Equations (3)–(4) and Young's inequality give

**(5)**

```math
h t_2\le v_N\sqrt{t_1}+(2M_a+\|C\|^2/h)t_1.
```

As $`t_1\to0`$, this proves (1). In particular a positive unit optimizer cannot have double occupation $`\mu\gt 0`$ and single occupation $`O(\mu^2)`$ on a sequence of escaping coefficient subspaces.

## A weighted sufficient condition for opening a larger band

Let $`R_\sigma`$ be the compression of the marginal to one coefficient sign. Let $`(e_i^\sigma)`$ be an orthonormal basis of its active eigenfunctions with eigenvalues $`\alpha_i^\sigma\gt 0`$. Write $`c_{ij}`$ for the vector coefficient of $`Z`$ in the ordered positive-negative tensor basis. Define the four-slot covariance, in order $`+,-,+,-`$, by

**(6)**

```math
L_{ijkl}=\frac{\langle c_{ij},c_{kl}\rangle} {\sqrt{\alpha_i^+\alpha_j^-\alpha_k^+\alpha_l^-}}.
```

**Theorem 2.** Suppose the supplied dual has positive energy $`\lambda`$ and is stationary under every old same-sign rank-one coefficient variation. Choose weights $`w_i^\sigma\ge1`$ with $`\sum_{\sigma,i}\alpha_i^\sigma(w_i^\sigma)^2\lt \infty`$. Denote the four weights of each entry of (6) by $`w_1,\ldots,w_4`$. If for each output slot $`h`$ the array

**(7)**

```math
L_{ijkl}\,\frac{w_h}{\prod_{j'\ne h}w_{j'}}
```

is bounded on four independent $`\ell^2`$ unit balls, then every larger proper band admits a same-sign coefficient shear that strictly increases the dual quotient. Exchange of the two ordered pairs makes the two output signs sufficient. In particular an old optimizer remaining optimal on a larger band must violate this test for every admissible choice of weights.

**Proof.** Define the signed raw profiles on $`0\lt s\lt a`$ by $`f_i^\sigma(s)=w_i^\sigma\sqrt{\alpha_i^\sigma}\,e_i^\sigma(\sigma s)/\sqrt{1-s}`$, and extend them by zero. The weight assumption gives Hilbert-valued $`L^2\cap L^1`$ profiles. Let $`T_\sigma^w`$ be the bounded trilinear map supplied by (7) with a sign-$`\sigma`$ output. If every shell derivative vanished on a larger band of radius $`b`$, the projected Euler row on $`0\lt s\lt b`$ would read

**(8)**

```math
\lambda(1-s)f^\sigma(s)=\iint\ell(s,w,p)\, T_\sigma^w(f^{-\sigma}(w),f^\sigma(p),f^{-\sigma}(w+p-s))\,dw\,dp .
```

Indeed test one ordinary projected coordinate against the normalized old row and multiply by its output weight. Truncating that row's remaining coefficient gives convergence in $`L^2(dw)`$ of its column vector. The other truncated mixed factor converges in $`L^2(dp\,dv)`$. Their scalar pairing converges in $`L^1(ds\,dw\,dp)`$ on the bounded domain after setting $`v=w+p-s`$. Independently the three weighted profiles converge under coordinate cutoff in $`L^1`$ and the right side of (8) converges in $`L^1(ds;\ell^2)`$ by (7). Its fixed output coordinates are the preceding limits. There is no application of an unbounded diagonal map to an uncontrolled error. [Projected Euler row and analytic continuation](../plateau/correlations.md)

On this domain $`2\ell=1-|s-w|-|s-p|-|p+w-1|`$. Thus the four terms are outer convolutions with bounded continuous compactly supported inner kernels. For the inner convolutions use $`\|g*h\|_\infty\le\|g\|_2\|h\|_2`$ in the projective tensor product and continuity of $`L^2`$ translation. The factors $`1,|x|,|x-1|`$ preserve continuity. Equation (8) now gives bounded continuous weighted profiles, including the zero limit at the center. Indeed removing the weights by their bounded injective inverse identifies that limit with the ordinary stationary row, which vanishes at zero. The profiles also vanish beyond $`a`$.

The convolution regularity proof gives analyticity on $`(0,1)`$. Briefly, approximate each inner kernel in $`L^1`$ by a smooth kernel. Translating onto this smooth kernel costs $`O(|t|)`$ and translating the remainder onto the outer profile costs an arbitrarily small multiple of the largest profile translation difference. Multiplication by the compactly supported piecewise coefficient agreeing with $`1/(1-s)`$ on the old half and cut off in the zero interval also costs $`O(|t|)`$ in $`L^1`$. Absorption gives differences $`O(|t|)`$ for the profiles, hence continuous first derivatives for their convolutions with continuous kernels. Off the integer knots each $`n`$th convolution derivative is the ordinary first derivative convolved with the $`(n-1)`$st, plus integer translates of products of jumps and derivatives of total order $`n-1`$. A possible jump of the undifferentiated first input multiplies the $`(n-1)`$st derivative as well. All supports and knot counts are fixed. The estimate $`\sum_{j=0}^m j!(m-j)!\le3m!`$ therefore bounds the $`n`$th right-hand derivative in (8) by $`C A^{n-1}(n-1)!`$ if the earlier profile derivatives are bounded by $`B_0 A^j j!`$. Differentiating $`(1-s)f^\sigma`$ on $`0\lt s\lt b_0`$ for $`a\lt b_0\lt b`$ closes the induction with fixed sufficiently large $`A`$. The analytic profiles vanish on $`(a,1)`$ and consequently vanish identically, contrary to positive trace. Some shell shear therefore has nonzero first derivative. Taking its favorable sign and normalizing the feasible image proves the claim.

In decreasing signed marginal order, a unit optimizer remaining optimal to the right has $`\sum_{i\gt m}\alpha_i^\sigma=O_B(m^{-3})`$. This follows by restricting the known finite Fourier approximation to the corresponding half and using best approximation there. The weight assumption in Theorem 2 then holds for $`w_i^\sigma=(1+i)^s`$ at every $`0\le s\lt 3/2`$. A genuine example separating this criterion from bounded unweighted correlation uses orthogonal positive axes $`p_0,p_i`$ and negative axes $`q_0,q_i`$. Put masses $`s_i,t_i,t_i`$ on the simple wedge projectors for $`p_i\wedge q_i,p_0\wedge p_i,q_0\wedge q_i`$, respectively, and normalize the sum. With $`t_i=2^{-i}`$ and $`s_i=(1+i)t_i^2`$, the only nonzero mixed entries of (6) are $`L_{iiii}\asymp1+i`$ and both marginals at index $`i`$ are comparable to $`t_i`$. Taking $`w_i^\pm=\sqrt{1+i}`$ gives bounded (7). In contrast, $`s_i=t_i=2^{-i}`$ gives $`L_{iiii}\asymp1/t_i`$. Both output tests would force $`(w_i^\pm)^2\gtrsim1/t_i`$, contradicting weight summability. The latter example also works with any strictly decreasing summable $`t_i`$, including superexponential decay. These examples are feasible and make no stationarity claim. [Fourier tail estimate](../endpoints/rank-rate.md)

## A marginal bound on every exterior vector

For every positive trace-class Plücker dual, including away from stationarity,

**(9)**

```math
0\preceq B\preceq 2\Lambda^2(R^{1/2}).
```

To prove this, let $`A_\nu`$ be the real skew matrix with entries $`\langle z_\nu,e_i\wedge e_j\rangle`$. Both $`\sum A_\nu^{\ast}A_\nu`$ and $`\sum A_\nu A_\nu^{\ast}`$ equal $`2R`$. Let $`S=\sum A_\nu\otimes A_\nu`$ on ordered tensors, convergent in operator norm. Its restriction to the exterior square is $`B`$ since the four-index equation says $`B_{ik,jl}-B_{il,jk}=B_{ij,kl}`$. Cauchy–Schwarz, followed by exchanging the two slots, bounds $`|\langle Sx,y\rangle|`$ by both $`2\|(\sqrt R\otimes I)x\|\|(I\otimes\sqrt R)y\|`$ and $`2\|(I\otimes\sqrt R)x\|\|(\sqrt R\otimes I)y\|`$. Compress to the tensor square of any finite positive marginal eigenspan with restricted marginal $`D`$. On the strip $`0\le\mathrm{Re}z\le1`$, apply the three-lines theorem to the coefficients of

```math
(D^{-z/2}\otimes D^{-(1-z)/2})S_{\rm comp} (D^{-(1-z)/2}\otimes D^{-z/2}).
```

Both vertical boundaries have norm at most two. The midpoint, exhaustion of the support, and vanishing of every $`A_\nu`$ on $`\ker R`$ give (9). In particular a unit wedge eigenvector $`v`$ of $`B`$ of eigenvalue $`\beta\gt 0`$ satisfies $`\sum_{i\lt j}|\langle v,e_i\wedge e_j\rangle|^2/\sqrt{\alpha_i\alpha_j}\le2/\beta`$ in the full marginal eigenbasis. This follows by testing $`\beta vv^{\ast}\preceq2\Lambda^2(R^{1/2})`$ on the finite weighted coordinate truncations of $`v`$.

Average the dual under the coefficient sign change $`I_+\oplus(-I_-)`$ to make the full marginal $`R_+\oplus R_-`$ while retaining its signed blocks and the mixed covariance. The ordered mixed matrix $`S_{ij,kl}=\langle c_{ij},c_{kl}\rangle`$ is half the unit wedge block. Equation (9) gives $`0\preceq S\preceq R_+^{1/2}\otimes R_-^{1/2}`$. The matrix obtained by dividing each of its four slots by the corresponding fourth root of its marginal eigenvalue is thus a positive contraction. At a unit plateau the balanced weights $`w_i^\sigma=(\alpha_i^\sigma)^{-1/4}`$ have finite cost. To get (7) from this contraction requires multiplying the chosen output by a further $`1/\sqrt{\alpha_h}`$. Theorem 2 forces that four-linear bound to fail for at least one output sign at a narrower optimizer of a constant level. The results leave the length and numerical endpoints of the unit level undetermined.
