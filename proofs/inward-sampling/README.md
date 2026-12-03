# Removing a cusp to bound the rank of an inward Toeplitz SOS witness

**English** · [简体中文](README.zh-CN.md) · [Second boundary derivative](second-derivative.md) · [Four-label estimate](four-label-estimates.md) · [Summed sampling](aggregate-sampling.md) · [Central cusp](central-cusp.md) · [Endpoint tests](../finite-thresholds/README.md) · [Research index](../../README.md)

[The theorem](#the-conditional-theorem) · [The row estimate](#geometric-row-estimate) · [The high-frequency map](#removing-the-cusp-from-the-high-window) · [Finite witnesses](#boundary-regularity-and-finite-witnesses) · [Sharpness](#sharpness-for-a-smooth-simple-wedge) · [The second-order coefficient](#the-whole-second-order-coefficient-on-inward-moving-bands)

## The conditional theorem

For real $`n`$-by-$`n`$ Toeplitz matrices $`X,Y`$ of half-bandwidth $`b`$, let $`b_{\rm SOS}(n)`$ denote the largest $`b`$ for which

```math
2\big(\|X\|_F^2\|Y\|_F^2-\langle X,Y\rangle_F^2\big)-\|[X,Y]\|_F^2
```

is a sum of squares. Write $`\gamma(a)`$ for the continuous real multiplier at bandwidth ratio $`a`$, and $`\gamma_r(a)`$ for the supremum after restricting dual rank to at most $`r`$. In both problems the positive dual operators have trace one and satisfy every Plücker equation. The established limit of $`b_{\rm SOS}(n)/n`$ is the left endpoint $`a_-`$ of the unit level $`[a_-,a_+]`$. [Continuous and finite-order threshold theorem](../toeplitz-sos-threshold-selection.md)

**Theorem.** Suppose $`15/16\lt a\lt a'\lt 1`$ and $`\gamma(a)=\gamma(a')=1`$. Fix any trace-one optimizer $`B`$ at $`a`$. There are constants $`C,\rho,\kappa_0\gt 0`$, depending on this optimizer and the two bands, such that

**(1)**

```math
\begin{aligned}
 0\le 1-\gamma(a-x)&\le Cx^6\qquad(0\lt x\ll1),
\\  0\le 1-\gamma_r(a)&\le Cr^{-5/2}\qquad(r\ge1).
 \end{aligned}
```

For all sufficiently large integers $`n`$, the band $`b_n=\lfloor an-\rho n^{2/3}\rfloor`$ has a real feasible trace-one dual of rank at most $`Cn^{4/5}`$ and normalized energy at least $`1+\kappa_0 n^{-2}`$. Hence $`b_{\rm SOS}(n)\lt b_n`$. In particular, all conclusions apply at $`a=a_-`$ if the unit level has positive length. Every radius of the physical unit level exceeds $`15/16`$, by the certified lower bound $`a_-\gt 127/128`$. [Rational lower bound](../rational-bracket/README.md)

We use the signed coefficient labels $`s,t,u,v`$ on a circle of fixed integer length $`L\gt 4`$, with $`v=s+t-u`$ on the physical support. Let $`Z(s,t)`$ be the real antisymmetric column factor of $`B`$, in the ordered isometric normalization, extended by zero and taking values in a Hilbert space $`\mathcal G`$. Write $`U(s)=Z(s,\cdot)`$ and let $`E`$ be the closed span of these rows in $`L^2(\mathbb T_L;\mathcal G)`$. The physical Gram acts by

```math
\begin{aligned}
 (CY)(s,t)&=\int H(s,t,u)Y(u,s+t-u)\,du,
\\  H&=\frac{\zeta(s)\zeta(t)\zeta(u)\zeta(v)\sigma(s,t)\sigma(u,v)}
             {2\sqrt{(1-|s|)(1-|t|)(1-|u|)(1-|v|)}}
          \min_{y\in\{s,t,u,v\}}\{|y|,1-|y|\}.
 \end{aligned}
```

Here $`\zeta`$ is smooth, real and contractive, equals one near $`[-a,a]`$ and is supported in $`(-a',a')`$. The orientation factor is $`\sigma(s,t)=\mathbf{1}_{s\gt 0\gt t}-\mathbf{1}_{t\gt 0\gt s}`$. Write $`P_E`$ for row projection and $`Q_N`$ for the coefficient Fourier projection onto $`|k|\gt N`$. Stationarity under real coefficient variations on the wider unit band gives $`P_E(CZ)(s)=U(s)`$ on the circle.

We use three conclusions of the preceding boundary theorem. For a smooth even cutoff $`\chi`$ supported near zero, equal to one there, let $`\psi(s)=|s|\chi(s)`$. There are one-sided row derivatives $`c_\pm`$, and $`d=(c_+-c_-)/2`$, with

```math
U(s)=s c_\pm+O(|s|^2)\quad(s\longrightarrow 0^\pm),\qquad
 \|Q_{N,1}(Z-\psi\otimes d)\|=O(N^{-p_0}),\qquad p_0=13/6.
```

Antisymmetry gives the transposed estimate. The uncorrected norm outside the two-dimensional Fourier square is $`O(N^{-3/2})`$. We prove the stronger corrected exponent $`5/2`$. We also show that the one-cusp estimate for smooth low-frequency inputs is sharp on a feasible simple wedge. [Second boundary derivative and corrected tail](second-derivative.md)

## Geometric row estimate

Fix a scale $`N`$. Take a real smooth multiplier $`l`$ identical to one through $`N/8`$ and
zero beyond $`N/4`$, with its symbol obtained by dilating a single smooth
function. Let $`Y=l_1l_2Z`$ and put $`D_v e_j=j e_j`$ on the second-coordinate characters $`e_j(v)=L^{-1/2}\exp(2\pi ijv/L)`$. There exists an $`A\in E`$, allowed to depend on $`Y,N`$,
such that

**(2)**

```math
\|Q_{N,1}\{P_E(CY)-\psi\otimes A\}\|\le C N^{-5/2}.
```

For $`m\ge0`$ put $`Y_m=(D_v/N)^mY`$. The coefficient filters on $`Y_m`$
are $`l`$ and $`(D/N)^ml`$. Their convolution kernels have $`L^1`$ bounds
$`C`$ and $`b_m=C(1+m)^2 4^{-m}`$, respectively. Indeed, writing $`l(j)=\ell(j/N)`$, the symbol $`x^m\ell(x)`$ is supported on $`[-1/4,1/4]`$. Each of its first two derivatives is bounded by $`C(1+m)^2 4^{-m}`$, with the fixed factors from differentiating twice absorbed in $`C`$.
The inverse Fourier transform has $`L^1`$ norm bounded by these derivatives
and the symbol's norm, and rescaling and periodization preserve that bound.
Thus every $`Y_m`$ has joint $`C^{0,1/2}`$ norm at most $`C b_m`$, since
a raw dyadic Fourier ring of radius $`R`$ has $`\ell^1`$ coefficient mass at most $`CR\cdot R^{-3/2}`$. Summing over rings with the factor $`\min(1,R|\delta|)`$ bounds the modulus of continuity of $`Z`$ by $`C|\delta|^{1/2}`$.

Apply both $`s`$-derivatives to the physical kernel to define the row-valued distribution

**(3)**

```math
W_m=P_E\int(\partial_s^2 H)(s,t,u)\,Y_m(u,s+t-u)\,du.
```

It is a sum $`A_m\delta_0+W_m^o`$.
The atom can come only from the vertical face $`s=0`$. The formal vertical half-depth faces have zero active area. The orientation factors, depth
denominators and smooth cutoffs are included in their geometric amplitudes.
The vertical coefficient is bounded by

**(4)**

```math
\|A_0\|\le C,\qquad \|A_m\|\le C N^{-1}4^{1-m}\|\partial_v Z\|_2
                       \quad(m\ge1).
```

Indeed its raw integral operator takes an $`L^2_{u,v}`$ input boundedly to
row $`L^2_t`$, using Cauchy–Schwarz in $`u`$ and $`v=t-u`$. For $`m\ge1`$ reserve one derivative $`D_v Z`$ and bound each of the other $`m-1`$ factors $`|j|/N`$ by $`1/4`$.

We claim the uniform estimate

**(5)**

```math
\|Q_{N,1}W_m^o\|\le C b_m N^{-1/2}.
```

First partition the $`s`$-circle by the projections of all vertices of the
fixed physical polytope subdivision and its vertical faces. On each open
interval $`W_m^o`$ has row-valued $`C^{0,1/2}`$ norm $`C b_m`$, and it is
bounded by the same quantity across the finitely many partition points.
For the ordinary second derivatives in the finitely many chamber interiors
this follows from the $`1/2`$-Hölder bound on $`Y_m`$. The kernel changes
by $`O(|h|)`$ off the strips of crossed faces. A strip of $`u`$-section
$`O(|h|)`$ costs $`O(b_m|h|)`$ in row norm, and a $`t`$-only strip costs
$`O(b_m\sqrt{|h|})`$. Each density on a nonvertical jump face is the trace
of a fixed smooth function times a fixed area factor. On a face with nonzero
$`u`$-normal, solve for $`u`$ and integrate against $`e(t)`$ for $`e\in E`$. The $`t`$-interval has affine endpoints. Its change costs $`O(b_m\sqrt{|h|})`$ by Cauchy–Schwarz. The smooth amplitude and $`Y_m`$ give the same estimate on its common portion.

For faces $`t=t(s)`$, $`u`$ ranges in a similarly moving interval. On
algebraic test rows the full four-label equations imply

```math
\langle e(t),F(f_u,g_v)\rangle
    =\langle e(f_u),F(t,g_v)\rangle-\langle e(g_v),F(t,f_u)\rangle ,
                   \qquad v=s+t-u .
```

Here $`F(x,y)=Z(x,y)`$, and $`f_u,g_v`$ are the translates of the two convolution
profiles defining $`Y_m`$. In a complex notation this uses bilinear
extensions, or the corresponding conjugate filters in a Hermitian pairing.
The first expression on the right integrates the filtered test row
$`e(f_u)`$ against a $`C^{0,1/2}`$ amplitude in $`s,u`$ of norm $`C b_m`$.
In the second expression change the integration variable from $`u`$ to $`v`$. The $`L^2`$ norm of the resulting filtered test $`e(g_v)`$ is at most
$`b_m\|e\|_2`$, and the remaining amplitude has $`C^{0,1/2}`$ norm $`C`$.
Both intervals have affine endpoints on the chosen subinterval of $`s`$.
All these bounds are uniform in $`e`$, hence extend from algebraic rows
to their closure. The pointwise four-label equality and convolution
identity follow by testing the original equality with smooth functions
and using continuity of $`Z`$.

The resulting piecewise Hölder bounds give
$`\|\Delta_h W_m^o\|_{L^2_s(E)}\le C b_m |h|^{1/2}`$, even across the
partition points because those exceptional $`s`$ have total length
$`O(|h|)`$. Averaging the squared Fourier translation identity for
$`0\lt h\lt L/N`$ bounds the full $`k\gt N`$ and $`k\lt -N`$ tails by $`C b_m^2/N`$.
This proves (5) at the stated exponent.

Expand $`Y=\sum_j Y_j(u)e_j(v)`$, $`|j|\le N/4`$. At first output
frequency $`|k|\gt N`$, differentiating $`H`$ alone at its frequency $`k-j`$
and summing the absolutely convergent geometric derivative gives

**(6)**

```math
\widehat{P_E(CY)}(k)
    =-\left(\frac{L}{2\pi}\right)^2 k^{-2}
           \sum_{m\ge0}(m+1)(N/k)^m\widehat W_m(k).
```

Common Fourier normalization constants for the delta are understood with
the same convention on both sides. The identity also follows termwise
before integrating the two physical variables, since
$`(1-j/k)^{-2}=\sum_{m\ge0}(m+1)(j/k)^m`$. The operators and tests in
the other coefficient and column variables commute with first-frequency
extraction. By (5), the $`L^2`$ tail from all $`W_m^o`$ is $`O(N^{-5/2})`$.
In (4) the atom for $`m=0`$ is the Fourier tail of a row multiple of
$`\psi`$, modulo a rapidly decaying sequence, because
$`\psi''=2\delta_0+\text{smooth}`$.
For $`m\ge1`$ the atom terms together cost $`O(N^{-1})`$ times the
$`k^{-2}`$ tail, also $`O(N^{-5/2})`$. These summations are absolute
in row $`L^2`$. This proves (2).

## Removing the cusp from the high window

Let $`h=h_N`$ be the smooth real even high multiplier with $`0\le h\le1`$, zero through $`N`$ and one beyond $`2N`$. For this coefficient map $`h`$ define

```math
p=h\psi,\qquad \kappa=\langle h\psi,\psi\rangle,\qquad
   t=h-pp^{\ast}/\kappa .
```

Here the vector $`p`$ denotes a packet and $`\kappa`$ its normalization. They satisfy $`\kappa\asymp N^{-3}`$ and $`\|p\|\asymp N^{-3/2}`$.
Cauchy–Schwarz for the positive form $`h`$ gives $`0\le t\le h`$.
This real map annihilates both $`\psi`$ and all modes through $`N`$, and
its output lies beyond $`N`$. In particular $`t`$ is a contraction.
Write $`s_N=\|(t_1)^2 Z\|^2`$. Then

**(7)**

```math
\|t_1t_2 Z\|^2=\langle(t_1)^2Z,(t_2)^2Z\rangle\le s_N
```

by antisymmetry. The factor $`t_1t_2 Z`$ comes from the same real
coefficient map in both slots. It therefore satisfies all dual equations.
It is supported in $`|k|,|j|\gt N`$. To apply the real/complex carrier estimate, choose an auxiliary high Fourier window at scale $`\lfloor N/3\rfloor`$, identically one on these frequencies. The accompanying low window vanishes there. The sign blocks have equal real energies and the complexified positive block has twice their combined energy. Its trace budget is at most the original trace of this feasible exterior-square pushforward. Therefore the energy of $`t_1t_2Z`$ is at most $`(\mu+O(1/N))\|t_1t_2 Z\|^2`$, where $`\mu=\gamma_{\mathbb C}(a')/2\lt 1`$. [Real and complex carrier comparison](../toeplitz-sos-threshold-selection.md)

Let

```math
T_t=Ct_1^4-t_1t_2 C t_1t_2,\qquad
       T_h=Ch_1^4-h_1h_2 C h_1h_2 .
```

We have $`\|T_t\|=O(1/N)`$. In fact $`\|T_h\|=O(1/N)`$ by the known
window comparison. The difference $`t^4-h^4`$ is a finite sum of
rank-one operators with both coefficient profiles scalar multiples of
$`h^j p/\|p\|`$, coefficients bounded independently of $`N`$. Each
normalized profile has $`\||s|\cdot\|_1=O(N^{-3/2})`$. Thus
$`\|C(t_1^4-h_1^4)\|=O(N^{-3/2})`$ by the following estimate on either occupied coefficient slot,

```math
\|C(f_0\otimes g)\|_2\le C\|\,|s|f_0\|_1\|g\|_2 .
```

The length factor gives one power of the occupied offset, and Young's convolution inequality on the fixed-sum fiber proves the bound.
The same conclusion holds for $`C(t_1t_2-h_1h_2)`$ by expanding the
difference and using the normalized rank-one profile in its occupied
slot. Self-adjointness supplies the required bound when the difference is
on the other side of $`C`$.

Decompose $`Z_t=(I-l_1l_2)Z`$ by $`(I-l_1)+l_1(I-l_2)`$, using the two corrected marginal bounds at $`p_0=13/6`$. With $`f=(I-l)\psi`$ this gives

```math
Z_t=f\otimes d-(l d)\otimes f+V,\qquad \|V\|=O(N^{-p_0}).
```

The unnormalized packet $`f`$ and each $`h^j f`$, for $`0\le j\le4`$, have $`L^1`$ norm $`O(N^{-2})`$ and first absolute weighted $`L^1`$ norm $`O(N^{-3})`$. Indeed the coefficients of $`\psi`$ equal a nonzero multiple of $`k^{-2}`$ up to rapid decay. The smooth rescaled high cutoff times this symbol has an inverse Fourier transform with every absolute moment finite, and periodization preserves these bounds on circle distance. The same packet estimate applies to $`h^j p`$. [Central packet localization](aggregate-sampling.md)

A positive power of $`t`$ kills $`f`$, since $`tl=0`$ and $`t\psi=0`$. The energy error satisfies

**(8)**

```math
|\langle T_t Z_t,Z_t\rangle|
     \le C(N^{-3-p_0}+N^{-1-2p_0}).
```

Indeed both $`t_1^4`$ and $`t_1t_2`$ kill both displayed cusp tensors: their first slots are either $`f`$ or $`ld`$. Thus $`T_t`$ vanishes on those inputs. In the reverse pairing only $`C t_1^4 V`$ can contribute against the packets. Move $`C`$ onto each packet and use its first absolute weighted moment to bound that pairing by $`C N^{-3}\|V\|`$. The remaining term is at most $`\|T_t\|\|V\|^2`$. At $`p_0=13/6`$, the right side of (8) is $`O(N^{-5})`$.

The row equation admits the test $`t_1^4 Z`$. The low pairing has absolute
value at most $`C N^{-5/2}\sqrt{s_N}`$ by (2), since $`t\psi=0`$ and
$`\langle P_E CY,t_1^4Z\rangle=\langle t_1^2P_E CY,t_1^2Z\rangle`$.
On the other pairing $`t_1^4 Z=t_1^4 Z_t`$. Equations (7) and (8) give

**(9)**

```math
(1-\mu-O(1/N))s_N\le C N^{-5/2}\sqrt{s_N}
                          +C(N^{-5}+N^{-3-p_0}+N^{-1-2p_0}).
```

For completeness, on $`|k|\gt 2N`$ one has

**(10)**

```math
Q_{2N,1}Z=Q_{2N,1}t_1^2 Z+(Q_{2N}\psi)\otimes d_N,\qquad
 d_N=\frac{\langle p,Z\rangle+\langle hp,Z\rangle}{\kappa}
       -\frac{\|p\|^2\langle p,Z\rangle}{\kappa^2}.
```

On input $`\psi\otimes d`$ this recovers exactly $`d_N=d`$. By the one-sided expansion at the origin,
$`\langle h^j\psi,Z-\psi\otimes d\rangle=O(N^{-4})`$ for $`j=1,2`$. The localized odd linear part has zero pairing against the even packet, and the remaining term uses the packet's second absolute moment. It follows that $`\|d_N-d\|=O(N^{-1})`$. Equation (9) with $`p_0=13/6`$ implies $`\sqrt{s_N}=O(N^{-5/2})`$ by the strict gap $`1-\mu\gt 0`$. The extra term after (10) has norm at most $`O(N^{-3/2})O(N^{-1})=O(N^{-5/2})`$. This proves the corrected tail in the first slot, and antisymmetry gives it in the second.

## Boundary regularity and finite witnesses

Put $`Z(u,v)=d_{\ast}(u)\psi(v)+R(u,v)`$, incorporating the transposed orientation in $`d_{\ast}`$. The corrected second-slot estimate gives $`R_{vv}\in L^2`$ and $`\|\Delta_{\delta,v}R_{vv}\|_2=O(|\delta|^{1/2})`$. Indeed a dyadic frequency ring of the second coordinate of radius $`M`$ has differentiated squared mass $`O(M^{-1})`$. Summing these bounds times $`\min(1,M^2\delta^2)`$ gives the asserted translation estimate. Also the $`L^2_u`$ norm of $`\sup_v\|Z_v(u,v)\|`$ is finite, by the bounded jump in $`\psi'`$ and one-dimensional Sobolev embedding for $`R_v`$.

Twice differentiating the projected row in the sense of distributions gives the three terms $`P_E\int H_{ss}Z\,du,\ 2P_E\int H_s Z_v\,du,\ P_E\int H Z_{vv}\,du`$. Apply the projected piecewise $`1/2`$-Hölder face estimate with unfiltered $`Z`$ to the first term. At each geometric vertex, three independent active four-label chamber normals $`e_i,2e_i,\pm e_i\pm e_j`$, together with the fixed-sum normal $`(1,1,-1,-1)`$, have integer entries and norm at most two. Their right sides are integers. By Cramer's rule and Hadamard's determinant inequality, the denominator of any projected vertex coordinate is at most $`16`$, so neither open interval $`\pm(15/16,1)`$ contains one. Smooth physical cutoffs stay in the amplitudes. [Geometric row estimate](#geometric-row-estimate)

The active mixed chamber admits a more precise description. Write the four magnitudes as $`x,w,x+g,w+g`$ and set $`q=x-w,\ r=x+w+g-1,\ z=g`$. Their folded minimum is $`(1-|q|-|r|-|z|)/2`$. Indeed the largest absolute value of $`2y-1`$ over the four magnitudes $`y`$ equals $`|q|+|r|+|z|`$. The physical region is the octahedron $`|q|+|r|+|z|\le1`$. On each of its eight fixed-sign tetrahedra the vertices project under $`s=x=(1+q+r-z)/2`$ to $`0,1/2,1`$. Reflection accounts for the negative signs. Thus the active vertex projections lie in $`\{0,\pm1/2,\pm1\}`$.

For the middle term, translating $`R_v`$ costs $`O(|\delta|)`$. Translating the jump of $`\psi'`$ costs $`O(|\delta|)`$ after convolution with $`d_{\ast}`$. Changing $`H_s`$ across a $`u`$-transverse strip of section length $`O(|\delta|)`$ costs $`O(\sqrt{|\delta|})`$ by Cauchy–Schwarz. On a $`t`$-strip, use the pointwise bound $`\int\sup_v\|Z_v(u,v)\|\,du`$. In the last term $`H`$ annihilates the atom at $`v=0`$. Mollifying the atom and using the bound $`C|v|`$ on the kernel gives the same cancellation. The regular part has translation error $`O(\sqrt{|\delta|})`$. Uniform approximation of $`Z`$ on the geometric faces and $`L^2`$ convergence of the differentiated regular input justify the distributional computation. Hence

```math
U\in C^{2,1/2}\ \text{near }\pm a,\qquad U(\pm a)=U'(\pm a)=U''(\pm a)=0,\qquad
 \|U(\pm(a-x))\|\le Cx^{5/2}.
```

The three vanishing conditions follow from the exterior zero extension. The discarded marginal mass on the two inward strips of thickness $`x`$ is $`O(x^6)`$. Projection onto the restricted Fourier modes through $`N`$ and the one extra profile $`\psi`$ loses $`O(N^{-5})`$ marginal mass at exterior dimension $`O(N^2)`$. In each case the true stationary compression inequality bounds the normalized objective loss by a constant times the missed mass. These are the two continuous conclusions in (1). [Stationary compression inequality, equation (10b)](../endpoints/rank-rate.md#compression-on-the-original-band)

For the integer conclusion apply the cutoff-before-sampling argument with $`p=5/2`$. In that argument the required hypotheses are the corrected one-coordinate norm tail $`O(N^{-p})`$, the inward row bound $`O(x^p)`$, and the stationary identity on the larger band. To make the powers explicit, set $`M=\lceil Dn^{2/5}\rceil,\ K=\lfloor n/40\rfloor,\ h=\rho n^{-1/3}`$. First multiply by the smooth physical cutoff which equals one through $`a-3h`$ and vanishes from $`a-2h`$, then apply the degree-$`2K`$ cusp-preserving filter of coefficient rank $`O(M)`$. The two maps, taken in this order, cost at most $`C(M^{-5}+K^{-3}+h^6)`$ in continuous energy minus trace, by stationarity and the exact four-label exchange for the map and its adjoint. The bounded factors converge to $`Z`$ in $`H^1`$, so the signed grid energy correction retains the coefficient $`c_B\ge\pi^2/12`$ at order $`n^{-2}`$. The spacing between the cutoff support and the discarded nodes gives $`Mh\asymp n^{1/15}`$, so the discarded sampled rows cost less than any fixed inverse power of $`n`$. Choose $`D`$ large and then $`\rho\gt 0`$ small, both fixed. This leaves a strict positive fraction of $`n^{-2}`$ in the normalized objective at bandwidth $`\lfloor an-\rho n^{2/3}\rfloor`$. The exterior square of the entire real coefficient map has rank $`O(M^2)=O(n^{4/5})`$ and preserves all Plücker constraints. [Cutoff-before-sampling proof](second-derivative.md#cropping-before-sampling) · [Signed quadrature](../toeplitz-sos-threshold-selection.md)

## Sharpness for a smooth simple wedge

A fixed smooth rank-one simple wedge attains the order of (2) for the physical Toeplitz kernel and its own closed row span. We show that after an arbitrary row multiple of $`\psi`$ is removed, the remaining Fourier tail has norm at least $`c N^{-5/2}`$ for all large $`N`$.

Choose a real, nonnegative smooth bump $`g`$ compactly supported in
$`(-a,0)`$, and put $`\widetilde g(t)=g(t)/\sqrt{1+t}`$ on that support,
with smooth zero extension. The autocorrelation
$`A(x)=\int\widetilde g(t)\widetilde g(t+x)\,dt`$ is smooth and even,
$`A(0)\gt 0`$, $`A'(0)=0`$. Take a nonzero smooth $`f\ge0`$ supported in a
small compact interval strictly inside $`(0,a)`$, chosen so close to zero
that throughout its support

```math
A(-u)\gt 0,\qquad A'(-u)+\tfrac12 A(-u)\gt 0 .
```

The two profiles have disjoint supports. Normalize the real simple wedge
$`Z_0=f\wedge g`$ to unit norm and orient it in that order. Its real
rank-one Gram satisfies all Plücker equations. Its closed row span $`E_0`$
contains $`g`$.

Consider the scalar output $`G(s)=\langle g,(C Z_0)(s,\cdot)\rangle`$.
For $`s\lt 0`$ the output pair has the same sign on the support of $`g`$, so
$`G(s)=0`$. For all sufficiently small $`s\gt 0`$ the least folded length is
$`s`$ on the nonzero integrand because the other three occupied offsets lie in the
two fixed compact support intervals, each at positive distance from the
origin and the physical endpoints. The exchanged input orientation doubles
the same quantity. With $`w(u)=f(u)/\sqrt{1-u}`$ and a fixed positive
normalization constant $`c`$, one gets exactly

```math
G(s)=c\,s(1-s)^{-1/2}\int w(u)A(s-u)\,du .
```

Thus, as a two-sided function, $`G(s)=c_1s_++c_2s_+^2+O(|s|^3)`$,
where $`c_1,c_2\gt 0`$ by the choice of support. The two pieces are smooth
up to the origin. Since $`g\in E_0`$, the same scalar $`G`$ is obtained
after projecting the output onto $`E_0`$.

The odd part of $`G`$ is locally $`c_1s/2+c_2s|s|/2+O(|s|^3)`$.
Multiplication by a smooth even cutoff $`\xi`$ supported in this chart and
equal to one near zero gives a function whose third derivative is
$`2c_2\delta_0`$ plus $`L^1`$. Its Fourier coefficients therefore have a
nonzero $`k^{-3}`$ leading magnitude, and
$`\|Q_{2N}(\xi G_{\rm odd})\|\ge c' N^{-5/2}`$ for all large $`N`$.
Since $`Q_{2N}\xi P_N`$ has norm $`O_M(N^{-M})`$ for every $`M`$, the
same lower bound, with a possibly smaller constant, holds for
$`\|Q_NG_{\rm odd}\|`$. The odd part annihilates $`\psi`$ for every
coefficient multiplying it, including coefficients chosen anew at each
$`N`$. The input $`l_1l_2 Z_0`$ differs from $`Z_0`$ in $`L^2`$ by
$`O_M(N^{-M})`$ for every $`M`$. The bounded physical Gram, fixed row
test and projection preserve that error. It follows that the left side
of (2) for this fixed smooth seed has infimum over all $`A_N\in E_0`$ at
least $`c''N^{-5/2}`$.

The lower bound applies to the geometric row estimate with exactly one cusp removed. The chosen trial vanishes as a row near $`s=0`$, while $`\langle g,P_{E_0}(CZ_0)(s,\cdot)\rangle=G(s)\gt 0`$ for sufficiently small positive $`s`$. It therefore fails the stationary row equation of a plateau optimizer. Whether an optimizing dual has this second-derivative jump, and whether the actual unit level has positive length, remain open.

## The whole second-order coefficient on inward-moving bands

This corollary combines the physical row estimate with the independent reverse grid comparison. Let $`a_- \le x\lt a_+`$ and $`k_n=\lfloor nx-w_n\rfloor`$, where $`0\le w_n=o(n^{2/3})`$. For every positive sequence $`L_n\to\infty`$, write $`r_n=\lceil n^{4/5}L_n\rceil`$. Let $`g_{n,r_n}(k_n)`$ denote the finite multiplier computed over feasible duals of rank at most $`r_n`$. Then

```math
\lim_{n\to\infty} n^2(g_{n,r_n}(k_n)-1)
 =\lim_{n\to\infty} n^2(\gamma_{n,k_n}-1)
 =c_{\ast}(x)\ge \pi^2/12 .
```

Here $`c_{\ast}(x)`$ is the maximum signed sampling coefficient over the continuous optimizers at $`x`$. The fixed-ratio identity for the fully optimized grid multiplier supplies the upper bound by bandwidth monotonicity. [Fixed-ratio second-order comparison](../finite-thresholds/grid-selection.md)

For the lower bound, use an optimizer giving $`c_{\ast}(x)`$ in the cutoff-before-sampling proof. Set

```math
K=\lfloor n/40\rfloor,\quad M=\lceil n^{2/5}\min\{L_n^{1/4},\log(n+1)\}\rceil,\quad
 h=\max\{2(w_n+1)/n,\ n^{-3/8}\}.
```

The continuous loss is $`O(M^{-5}+K^{-3}+h^6)=o(n^{-2})`$, and $`Mh\ge n^{1/40}`$ at large orders. The final grid crop is separated by at least $`h`$ from the initial spatial support and costs $`o(n^{-2})`$. The true unnormalized excess is $`c_{\ast}(x)n^{-2}+o(n^{-2})`$, the trace tends to one, and the rank is $`O(M^2)\le r_n`$ eventually. This proves the lower bound on the same moving bandwidths, including approach from below to $`x=a_-`$ in the case of a positive-length level. At $`w_n=\rho n^{2/3}`$ the preceding theorem establishes strict separation for sufficiently small fixed $`\rho`$; the full second-order coefficient here is proved for the stated little-oh range.

For the coefficient-one problem, the cap $`\lceil n^{4/5}\log(n+1)\rceil`$ selects $`a_-`$ without any assumption on the length of the unit level. Below $`a_-`$ unrestricted feasibility holds eventually. On a nontrivial level use the inward separator at $`a_-`$. At a singleton, any strictly larger fixed radius admits a persistent finite-rank separation by first working at a slightly smaller radius. Finally, on each ray $`n=2^j m`$ a positive-length level would imply

```math
\limsup_{j\to\infty}\frac{s_{2n}-2s_n}{n^{2/3}}\ge (2-2^{2/3})\rho,
 \qquad s_n=b_{\rm SOS}(n).
```

This follows by summing the increments with weights $`2^{-i-1}`$ and using the unrestricted limit. Proving a one-sided $`o(n^{2/3})`$ bound on one ray would exclude that level. Its actual length and the numerical value of $`a_-`$ remain open.

A separate estimate for the first sine mode on every fixed-lag fiber strengthens the lower bound on the coefficient to $`c_{\ast}(x)\ge13\pi^2/128\gt 1`$. Consequently the two finite tests with the common rank cap $`\lceil n^{4/5}\log(n+1)\rceil`$ and respective passing thresholds $`1+n^{-2}`$ and $`1+n^{-1}`$ recover $`a_-`$ and $`a_+`$. For the first test at a positive-length level, the moving-band formula at $`x=a_-`$, $`w_n=0`$, already gives eventual failure; all smaller fixed proportions pass. For the second, each fixed interior unit point passes by the $`O(n^{-2})`$ expansion. Strict continuum separation above $`a_+`$ persists under finite-rank compression and sampling. These strict-side arguments also treat a singleton. The difference between the two largest passing bandwidths, divided by $`n`$, thus tends to the plateau length. An effective error bound for that length remains open. [First-mode calibration and rational certificate](../finite-thresholds/unit-lag-bias.md) · [Integer verification program](../../code/verify_toeplitz_unit_lag_bias.py)
