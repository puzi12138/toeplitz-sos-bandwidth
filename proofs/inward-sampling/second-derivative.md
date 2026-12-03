# A second boundary condition and sublinear witness rank for the Toeplitz SOS threshold

**English** · [简体中文](second-derivative.zh-CN.md) · [Inward sampling theorem](README.md) · [Four-label Fourier estimate](four-label-estimates.md) · [Central cusp](central-cusp.md)

Write $`s_n`$ for the largest half-bandwidth for which the real order-$`n`$ Toeplitz Böttcher–Wenzel polynomial with its original coefficient is a sum of squares. Write $`\gamma(a)`$ for the limiting optimal multiplier at bandwidth ratio $`a`$, and $`[a_-,a_+]`$ for its unit level. At each order the dual maximizes the half-commutator energy over positive trace-one operators on the real exterior square annihilating all quadratic Plücker relations. Energy above one gives strict separation. The unrestricted bandwidth limit $`s_n/n\to a_-`$ and the positive signed grid correction at an optimizer with a wider collar of equal value are inputs. [Threshold selection](../toeplitz-sos-threshold-selection.md)

## The theorem

**Theorem.** Suppose $`41/42\lt a\lt a'\lt 1`$ and $`\gamma(a)=\gamma(a')=1`$. Fix any trace-one optimizer at $`a`$. Its zero-extended row $`U(s)=Z(s,\cdot)`$, for its column factor $`B=ZZ^{\ast}`$ in the isometric antisymmetric tensor convention, is $`C^{2,1/6}`$ in row norm near each of $`\pm a`$. Its value and its first and second derivatives there vanish. In particular

```math
1-\gamma(a-h)=O_B(h^{16/3}),\qquad
 1-\gamma_r(a)=O_B(r^{-13/6}).
```

Here $`\gamma_r`$ restricts the dual rank to at most $`r`$. There exist $`\rho,\kappa,C\gt 0`$ such that, for every sufficiently large $`n`$, there is a trace-one feasible dual at

```math
b_n=\lfloor an-\rho n^{5/8}\rfloor,\qquad
 \operatorname{rank}B_n\le Cn^{12/13},\qquad E_n(B_n)\ge1+\kappa n^{-2}.
```

The rank and bandwidth bounds apply to the same witness. The strict lower bound already known for $`a_-`$ exceeds $`41/42`$, so any nondegenerate unit level satisfies the hypotheses at its left endpoint. The deterministic cap $`\lceil n^{12/13}\log(n+1)\rceil`$ recovers the unrestricted limiting threshold whether or not the unit level has positive length. [Certified lower bound](../rational-bracket/README.md)

## The physical kernel and the central row

Work on a circle of integer length $`L\gt 4`$. Position and frequency inequalities use one centered period. A smooth real cutoff $`\zeta`$ equals one near the old band and is supported in the larger band. With $`v=s+t-u`$ denote the cutoff fixed-sum operator by $`C`$. Its kernel before the four cutoffs is

```math
H_0(s,t,u)=\frac{\sigma(s,t)\sigma(u,v)
   \min_{x\in\{s,t,u,v\}}\{|x|,1-|x|\}}
 {2\sqrt{(1-|s|)(1-|t|)(1-|u|)(1-|v|)}} ,
```

where $`\sigma(s,t)`$ is $`+1`$ for $`s\gt 0\gt t`$, $`-1`$ for $`t\gt 0\gt s`$, and zero otherwise. Let $`H`$ denote the cutoff kernel. The row space $`E`$ is the closed span of $`\int f(x)Z(x,\cdot)\,dx`$. Stationarity on the larger band gives $`U(s)=P_E(CZ)(s,\cdot)`$ on the circle. For a hard coefficient Fourier projection $`P_N`$ write $`Q_N=I-P_N`$. We use the established square-tail norm $`O_B(N^{-3/2})`$, $`Z\in H^\sigma`$ for every $`\sigma\lt 3/2`$, and

```math
\|Q_{N,1}(Z-\psi\otimes d)\|=O_B(N^{-15/8}),
 \qquad \psi(s)=|s|\chi(s).
```

The real smooth $`\chi`$ is even and equals one near zero. The vector $`d`$ is half the central derivative jump. Antisymmetry transposes this formula with opposite sign. [Central cusp and four-label identity](four-label-estimates.md)

We first strengthen the one-sided expansion to $`U(s)=s c_\pm+O_B(s^2)`$, with $`d=(c_+-c_-)/2`$. For $`s\to0^\pm`$, compare $`H(s,t,u)/s`$ with its one-sided limit at zero. Outside strips of width $`O(|s|)`$ around $`t=0,u=0,t-u=0`$, the length minimum is $`|s|`$ wherever the cutoff can be nonzero: all complementary depths stay uniformly positive there. The signs agree with the limiting signs and the discrepancy in the smooth weights is $`O(|s|)`$. The two kernels are bounded everywhere. Replacing $`Z(u,s+t-u)`$ by $`Z(u,t-u)`$ costs $`O(|s|)`$ in $`L^2_{t,u}`$ by $`H^1`$. On the $`u`$-transverse strips use their $`u`$-length at each $`t`$ and boundedness of $`Z`$. On the $`t`$-only strip, for a dense row $`e=\int f(x)Z(x,\cdot)\,dx`$, use

```math
\langle e(t),Z(u,t-u)\rangle
 =\langle e(u),Z(t,t-u)\rangle-\langle e(t-u),Z(t,u)\rangle .
```

The integral in $`u`$ of the absolute values on the right is at most $`2\sqrt L\,\|e\|\,\|Z\|_\infty`$, uniformly in $`t`$. Thus after projecting onto $`E`$ the error from each strip is $`O_B(|s|)`$, proving the strengthened expansion. The identity follows from the full Plücker equations by continuity of the factor on the circle.

Average the expansion over $`\ell\le|s|\le2\ell`$ on each side, with normalization proportional to $`\ell^{-2}`$. The uncorrected second-slot tail gives

```math
\|Q_N c_\pm\|\le C_B(\ell+N^{-3/2}\ell^{-3/2}).
```

Taking $`\ell=N^{-3/5}`$ gives $`O(N^{-3/5})`$, so $`d`$ is bounded as a function of the other coordinate by one-dimensional dyadic Bernstein summation. Repeat the average using the established $`N^{-15/8}`$ second-slot remainder. The subtracted term $`-d(s)\psi(\cdot)`$ has high norm on this strip at most $`C_B\sqrt\ell\,N^{-3/2}`$. Consequently

```math
\|Q_N c_\pm\|\le C_B(\ell+N^{-15/8}\ell^{-3/2}+N^{-3/2}\ell^{-1})
          =O_B(N^{-2/3}),\qquad \ell=N^{-2/3}.
```

## Tangential oscillation in the low input

Let $`h=h_N`$ be a real smooth high Fourier multiplier, zero through $`N`$ and one beyond $`2N`$. Put $`v_N=h^2\psi/\|h^2\psi\|`$, $`S=v_Nv_N^{\ast}`$, $`D=h^2(I-S)h^2`$, and $`s_N=\|(I-S_1)h_1^2 Z\|^2`$. A slot index indicates where an operator acts. Here $`s_N`$ denotes this Fourier remainder only in this and the next section. Choose a smooth low multiplier $`l=l_{\lfloor N/8\rfloor}`$, one on $`|k|\le\lfloor N/8\rfloor`$ and zero from $`2\lfloor N/8\rfloor`$ onwards. The low input is $`Z_l=l_1l_2Z`$.

We claim $`|\langle CZ_l,D_1Z\rangle|\le C_B N^{-13/6}\sqrt{s_N}`$. The aggregate four-label and Parseval estimates give the errors

```math
C_B N^{-3/2}\sqrt{s_N}\,[M^{-1}+\sqrt M\,J^{-3/2}]
```

for the inputs outside the $`M`$-square and the second outputs above $`J`$ of the remaining inputs. To recall the estimates, the mixed sum of second Fourier coefficient norms in $`L^2`$ on the omitted input is bounded by $`C M^{-1}`$, by square annuli and the known square-tail norm. The line-kernel tail on this low input costs $`CN^{-3/2}`$. For high second outputs, on expanding the remaining input into coefficient pairs $`(i,j)`$, the sum of squared contractions of any testing row with all those pairs, above second frequency $`J`$, is at most $`4\|Q_{J,1}Z\|^2`$ times the squared row norm, by the four-label relation. Meanwhile summing squared scalar first-output tails over $`i`$ costs only $`CN^{-3}`$ for each $`j`$, by Parseval in $`u`$. Cauchy–Schwarz and $`\|D_1Z\|\le\sqrt{s_N}`$ give the stated second term. The smooth low window has norm at most one and is identically one on the smaller $`M`$-square below. [Aggregate estimates](aggregate-sampling.md)

For the remaining outputs write ordinary characters $`e_k(x)=\exp(2\pi ikx/L)`$, absorbing period factors in constants. For input $`e_i(u)e_j(v)`$ and output index $`(k,m)`$ the phase on the three-variable torus is

```math
(j-k)s+(j-m)t+(i-j)u,\qquad |i|,|j|\le M,\quad |m|\le J,\quad |k|\gt N.
```

Differentiate $`H`$ twice in $`s`$ with the other variables fixed. Its distributional derivative has smooth bulk densities and smooth bounded face densities on the finitely many chamber pieces. The only active vertical face of positive area is $`s=0`$. At $`|s|=1/2`$ an active vertical face would require all four folded lengths to be $`1/2`$, a null subset on that face. On every nonvertical face select a fixed tangent vector with $`ds(V)=1`$. For $`M=J=\lfloor N^{2/3}\rfloor`$, the absolute directional frequency of the full phase along $`V`$ is at least $`|k|/2`$ at large $`N`$. One integration by parts on each face differentiates its geometric density, with edge terms of uniformly bounded mass. On a bulk chamber use $`\partial_s`$ with its boundary terms. Thus the nonvertical contribution to the original Fourier coefficient, after division by the second-derivative multiplier, is $`O(|k|^{-3})`$, uniformly in all the indicated indices.

On $`s=0`$ let $`a(t,u)`$ denote the bounded jump density, including all active face pieces. Its tested amplitude $`A_{ij,m}=\int a(t,u)e_{j-m}(t)e_{i-j}(u)\,dt\,du`$ satisfies $`\|(A_{ij,m})_m\|_2\le C`$ uniformly by Parseval in $`t`$. The atomic denominator is $`(k-j)^{-2}`$, up to fixed constants. Replacing it by $`k^{-2}`$ costs $`C|j|\,|k|^{-3}`$. The latter profile is a fixed multiple of $`\widehat\psi(k)`$ up to rapidly decaying terms, and $`(I-S)h^2\psi=0`$. If $`F_{ij}`$ are the vector Fourier coefficients of $`Z`$, then $`\sum\|F_{ij}\|\lt \infty`$ and $`\sum_{|i|,|j|\le M}|j|\|F_{ij}\|\le C_B\sqrt M`$: a dyadic square ring of radius $`d`$ contributes at most $`C d^{-1/2}`$ to the unweighted sum. For each $`k`$ the total remaining norm over $`|m|\le J`$ is therefore $`O_B(|k|^{-3}(\sqrt J+\sqrt M))`$. The atomic shift uses the square-sum estimate in $`m`$. Pairing with the factor $`(I-S_1)h_1^2Z`$ costs $`O_B(N^{-5/2}(\sqrt J+\sqrt M))\sqrt{s_N}`$. At our choice of $`M,J`$ the three errors are all $`O_B(N^{-13/6})\sqrt{s_N}`$.

## Removing both central packets before moving the high window

Set $`Z_t=Z-Z_l`$. In estimates prior to the final high-frequency energy comparison use the exact decomposition $`(I-l_1)Z+l_1(I-l_2)Z`$. The earlier $`15/8`$ estimate splits this as two central packets and a remainder of norm $`O_B(N^{-15/8})`$. The packets are $`\psi_{\rm hi}\otimes d`$ and the transposed $`- (l d)\otimes\psi_{\rm hi}`$, with $`\psi_{\rm hi}=(I-l)\psi`$. The tensor notation includes the column fibers. For any of the finitely many powers $`h^j`$ used here,

```math
\int \mathrm{dist}(x,0)|(h^j\psi_{\rm hi})(x)|\,dx=O(N^{-3}).
```

Indeed the cusp coefficients equal a constant times $`k^{-2}`$ up to a rapidly decaying sequence. After smooth high filtering their principal part is the periodization of $`N^{-1}`$ times a function of $`Nx`$ rapidly decreasing away from zero, by integration by parts in the inverse transform. Since $`|H|\le C\,\mathrm{dist}(x,0)`$ in either input slot, Young's inequality on each sum fiber bounds the image of such a packet under $`C`$ by $`O_B(N^{-3})`$, including after high windows in the other slot.

The window-transfer operator

```math
T=C h_1^4-(h_1h_2)C(h_1h_2)
```

has norm $`O(N^{-1})`$ by the established first-moment comparison. Both $`T`$ and $`T^{\ast}`$ acting on either packet have norm $`O_B(N^{-3})`$ by the preceding weighted estimate. Since $`\|Z_t\|=O_B(N^{-3/2})`$, the pairing of $`T`$ on $`Z_t`$ against itself costs at most $`O_B(N^{-9/2}+N^{-1-15/4})`$. Replacing $`h_1^4`$ by $`D_1`$ costs $`O_B(N^{-9/2})`$ by the normalized rank-one packet bound from the physical-kernel proof. The real/complex high-frequency comparison is applied to the true feasible high factor $`h_1h_2 Z`$. Its squared norm is $`O_B(N^{-15/4})`$: apply $`h_1h_2`$ to the old remainder and to the central packets, using $`\|Q_Nd\|=O_B(N^{-2/3})`$. Its comparison error is thus $`O_B(N^{-1-15/4})`$. The packet subtraction is only used to bound errors.

The localization of $`h^2v_N`$ and the central $`O(s^2)`$ expansion give

```math
S_1h_1^2Z=v_N\otimes\big(\|h^2\psi\|d+O_B(N^{-5/2})\big).
```

The constant and linear smooth terms have vanishing high contribution to arbitrary order. Since $`\|h^2\psi\|=O(N^{-3/2})`$, the opposite high projection has norm $`O_B(N^{-13/6})`$. The same is true with slots interchanged. Splitting $`\langle h_1^2Z,h_2^2Z\rangle`$ into its two central projections and their complements gives $`\|h_1h_2Z\|^2\le(\sqrt{s_N}+O_B(N^{-13/6}))^2`$. The stationary identity $`s_N=\langle CZ,D_1 Z\rangle`$, the low-input estimate and the strict high bound $`\mu=\gamma_{\mathbb C}(a')/2\lt 1`$ now yield

```math
(1-\mu)s_N\le C_B N^{-13/6}\sqrt{s_N}+C_B N^{-13/3}.
```

Absorption and restoration of the central packet give $`\|Q_{N,1}(Z-\psi\otimes d)\|=O_B(N^{-13/6})`$. Projection onto the restrictions of the low modes together with $`\psi`$ costs marginal mass $`O_B(N^{-13/3})`$ at exterior rank $`O(N^2)`$; stationarity converts this mass into an energy deficit of the same order. This proves the continuous rank bound. [Stationary compression inequality, equation (10b)](../endpoints/rank-rate.md#compression-on-the-original-band)
## The second derivative at the physical boundary

For a direct statement of the boundary condition, put $`A_s(t,u)=Z(u,s+t-u)`$. The distributional second derivative of the unprojected output, followed by $`P_E`$, has three contributions:

```math
U''(s)=P_E\int \big[(\partial_s^2H)A_s
        +2(\partial_sH)\partial_v Z(u,v)
        +H\,\partial_v^2Z(u,v)\big]\,du,\qquad v=s+t-u.
```

We justify the face measures and the strong row regularity of this formula near the old boundaries. Use the four slots $`s,t,u,v`$ in $`[-1,1]^4`$ with the plane $`s+t-u-v=0`$. All chamber walls come from slot signs and equality of two affine branches of a folded length. Their normals have integer entries and norm at most two, including $`2x_i=\pm1`$. The box faces also have integral equations. Every vertex solves the sum-plane equation and three independent such wall equations. Hadamard's determinant bound gives absolute denominator at most $`2^4=16`$ by Cramer's rule. Thus the less restrictive exclusion used in the theorem, no projected vertex in $`41/42\lt |s|\lt 1`$, holds. The smooth cutoff is a weight on these chambers and adds no faces. The proper band and the choice of circle produce no periodic alias on its support.

In the first term, the bulk is piecewise smooth. A displacement of size $`h`$ changes its bounded chamber weights by $`O(h)`$ except on strips of transverse area $`O(h)`$, contributing at most $`O(\sqrt h)`$ to the row norm when multiplied by bounded $`Z`$. The variation of $`Z(u,v)`$ itself costs $`O(h)`$ in $`L^2_{t,u}`$. For a face with nonzero $`u`$-normal, solve its affine equation for $`u`$. At fixed $`s`$ the integral tested against a unit $`e\in E`$ is then an integral in $`t`$ of $`\langle e(t),Z(u,v)\rangle`$ times a smooth bounded face density and a constant Jacobian. Each interval of integration has endpoints affine in $`s`$ locally: plane sections of a fixed polygon vary on fixed edges between vertex levels. Changes in these endpoints cost $`O(\sqrt h)`$, also for rows in $`L^2`$. Within the interval the change in the amplitude is $`O(h^{1/4})`$, since $`Z\in H^{11/8}(\mathbb T^2)`$ has a $`C^{0,1/4}`$ representative by Sobolev embedding.

For a face with zero $`u`$-normal, $`t`$ is affine in $`s`$; purely $`s`$-vertical faces are absent here. The four-label identity from the central proof, now at $`v=s+t-u`$, rewrites the row test $`\langle e(t),Z(u,v)\rangle`$ as two tests against $`e(u)`$ and $`e(v)`$. In the second, change from $`u`$ to $`v`$. Both now have a fixed row test in the integration variable and the same interval and amplitude bounds. This argument first tests on the dense rows $`\int fZ`$, where pointwise evaluation is legitimate, and then extends uniformly to their closure. It proves the existence and $`1/4`$-Hölder continuity of the projected face term in the strong row norm.

For the second term, $`\partial_v Z\in H^{3/8}(\mathbb T^2)\subset L^{16/5}`$; the cost in $`L^2`$ of crossing the bounded jump strips of area $`O(h)`$ is $`O(h^{3/16})`$. In the translation of $`\partial_vZ`$ use its second-slot decomposition. The regular part is Lipschitz under translation in $`L^2`$ because it has two square-integrable derivatives in that slot. The translated jump of $`\psi'`$ costs $`O(\sqrt h)`$, since it multiplies $`d(u)`$ and the change of variables $`(t,u)\mapsto(v,u)`$ preserves measure. In the third term the atomic part of $`\psi''(v)`$ dies because $`H=0`$ at $`v=0`$. This assertion can also be obtained by convolution in the input $`v`$ with a smooth approximate identity of width $`\epsilon`$; the weighted kernel $`|v|`$ times this approximate identity has $`L^1`$ norm $`O(\epsilon)`$, so Young's inequality applies. The regular second derivative of the corrected input has $`L^2`$ translation modulus $`O(h^{1/6})`$, because its squared mass on the dyadic frequency ring of radius $`j`$ is $`O(j^{-1/3})`$. Sum this bound times $`\min(1,j^2h^2)`$. The smooth part of $`\psi''`$ and translation of the Lipschitz factor $`H`$ give $`O(h)`$.

These distributional operations can be justified first with smooth input regularization. On the face measures the factors converge uniformly, and in the last two terms the preceding $`L^2`$ and weighted-atom bounds pass to the limit. The limiting distribution is a $`C^{0,1/6}`$ row-valued function by the estimates, so the row has the claimed classical derivatives. Its exterior zero extension gives $`U(\pm a)=U'(\pm a)=U''(\pm a)=0`$. In particular $`\|U(\pm(a-h))\|\le C_B h^{13/6}`$. Both boundary strips together have marginal mass $`O_B(h^{16/3})`$. The stationary physical compression estimate proves the continuous contact assertion.

## Cropping before sampling

The following argument explains how the inward displacement and the sublinear rank occur simultaneously. Set $`p=13/6`$, $`M=\lceil D n^{1/p}\rceil`$, $`K=\lfloor n/40\rfloor`$, $`h=\rho n^{-2/(2p+1)}`$. The constants $`D,\rho`$ are fixed in that order. Let $`T_h`$ be a smooth real multiplier equal to one on $`|s|\le a-3h`$, zero from $`|s|\ge a-2h`$, with derivative bounded by $`C/h`$. For the smooth low windows $`l_M,l_K`$ use the positive self-adjoint contraction

```math
b=l_K\psi,\quad w=(I-l_M)b,\quad d_M=\langle w,b\rangle\asymp M^{-3},
 \qquad L_M=l_M+ww^{\ast}/d_M .
```

It fixes every mode through $`M`$ and $`b`$, has rank at most $`4M+2`$, produces degrees at most $`2K`$, and acts uniformly on $`H^\sigma`$ for $`0\le\sigma\lt 3/2`$. These facts follow from Cauchy–Schwarz for $`I-l_M`$ and the $`k^{-2}`$ cusp coefficients. The one-slot error of $`L_M`$ on $`Z`$ is $`O_B(M^{-p}+K^{-3/2})`$. [Cusp-preserving coefficient map](aggregate-sampling.md)

Set $`A=L_M T_h`$, $`Q=I-A`$, $`Y=A_1 A_2 Z`$. Since $`Q=(I-L_M)+L_M(I-T_h)`$ and $`Q^{\ast}=(I-T_h)+T_h(I-L_M)`$, the $`L^2`$ norms of both $`Q_1Z`$ and $`Q_1^{\ast}Z`$ are bounded by

```math
\varepsilon_B=C_B(M^{-p}+K^{-3/2}+h^{p+1/2}).
```

Stationarity allows general real coefficient variations, hence $`\langle(I-C)Z,Q_i Z\rangle=0`$. The trace cross term $`\langle Z,Q_1Q_2Z\rangle=\langle Q_1^{\ast}Z,Q_2Z\rangle`$ is $`O(\varepsilon_B^2)`$. For the energy pairing $`\langle CZ,Q_1Q_2Z\rangle`$, exchange the slots by the Plücker identity. Each resulting fixed-difference integral involves $`(I\otimes Q)Z`$ twice and a bounded kernel on fibers of bounded length; thus its modulus is at most $`C\varepsilon_B^2`$. This follows on simple wedges as a determinant identity and passes to the full feasible cone by boundedness and finite coefficient compression. Expanding $`Y-Z=-Q_1Z-Q_2Z+Q_1Q_2Z`$, and noting $`\|Y-Z\|\le2\varepsilon_B`$ by contractivity of $`A`$, gives $`\langle(I-C)Y,Y\rangle=O(\varepsilon_B^2)`$. Applying the cutoff to its physical trace only reduces this deficit.

For the signed grid formula one needs convergence of the input in $`H^{21/40}`$. In fact $`T_{h,1}T_{h,2}Z\to Z`$ in $`H^1`$. Differentiated cutoff factors contribute squared norm $`O(h^{-2}h^{2p+1})`$ by the boundary row estimate; all terms containing a first derivative of $`Z`$ on the disappearing strips tend to zero by absolute continuity. The maps $`L_M`$ are uniformly bounded on $`H^1`$ and converge strongly there by density, giving $`Y\to Z`$ in $`H^1`$. Thus the unnormalized grid energy minus trace on the larger band is at least

```math
c_B n^{-2}-C_B(M^{-2p}+K^{-3}+h^{2p+1})+o(n^{-2}),\qquad c_B\ge\pi^2/12 .
```

The signed quadrature applies to this sequence because of the degree guard and the $`H^{21/40}`$ convergence. First choose $`D`$ large, then $`\rho\gt 0`$ small. Their choices leave a fixed positive multiple of $`n^{-2}`$.

Finally restrict to $`|i|\le\lfloor n(a-h)\rfloor`$. Each deleted node is separated by at least $`h`$ from the support of $`T_h`$. The discarded coefficient map from the smooth convolution part has Hilbert–Schmidt norm bounded by $`C_j M(1+Mh)^{-j}`$; this follows from the periodized Schwartz convolution kernel and the $`n^{-1/2}`$ sample weights. The deleted nodes are also at a fixed positive distance from zero, where $`w=(l_K-l_M)\psi=O_j(M^{-j})`$ for each $`j`$. Division by $`d_M`$ and the other slot of the rank-one operator cost only fixed powers of $`M`$. Since $`Mh`$ grows as a positive power of $`n`$, the final deletion costs less than any prescribed inverse power of $`n`$. The sampled coefficient map is bounded by exact mesh isometry on the degree range followed by a contractive cutoff. Its exterior rank is at most $`\binom{4M+2}{2}`$, and all maps preserve full dual feasibility. The retained trace tends to one. This finishes the simultaneous finite-order result.

## What this tests about a unit interval

If the unit level has positive length, apply the theorem at $`a_-`$. On each fixed dyadic ray $`n=2^jm`$,

```math
\limsup_{j\to\infty}\frac{s_{2n}-2s_n}{n^{5/8}}
       \ge (2-2^{5/8})\rho ,
```

by telescoping $`s_n/n\to a_-`$. A one-sided $`o(n^{5/8})`$ upper bound on one ray would preclude a nondegenerate unit level. Alternatively, if one actual optimizer at $`a_-`$ violates the proved boundary decay, a unit collar to its right is impossible. A nonzero one-sided second boundary derivative, when it exists, suffices. For the rank schedule in the statement, below $`a_-`$ the unrestricted tests eventually pass. On a nondegenerate interval the inward separator gives the required upper threshold. In the singleton case, a finite-coefficient strictly separating test at each fixed strictly larger radius transfers to the integers with bounded rank, using a slightly smaller radius first. These arguments give the unconditional rank schedule and do not identify the numerical endpoint or the length of the level set.
