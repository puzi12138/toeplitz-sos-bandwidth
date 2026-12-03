# Cubic contact at a Toeplitz SOS band edge

**English** · [简体中文](cubic-contact.zh-CN.md) · [Doubling and endpoint tests](README.md)

For real $`n\times n`$ Toeplitz matrices $`X,Y`$ of half-bandwidth at most $`b`$, let $`s_n`$ be the largest $`b`$ for which

```math
2(\|X\|_F^2\|Y\|_F^2-\langle X,Y\rangle_F^2)-\|[X,Y]\|_F^2
```

is a real polynomial sum of squares. Write $`\gamma(a)`$ for the continuous optimal multiplier of the area term at relative bandwidth $`a`$. Its dual maximizes the half-commutator energy over positive trace-one operators on the real exterior square satisfying every quadratic Plücker identity in trace pairing. Its unit level is $`[a_-,a_+]`$, and $`s_n/n\to a_-`$. [Threshold selection theorem](../toeplitz-sos-threshold-selection.md)

Let $`0\lt a\lt a'\lt 1`$ with $`\gamma(a)=\gamma(a')=1`$. Take any real trace-one optimizer on the smaller band, with antisymmetric Hilbert-valued factor $`Z(s,t)`$ extended by zero, on a fixed circle of length $`L\gt 4`$. Let $`E`$ be the closed span of $`e_f(t)=\int f(x)Z(x,t)\,dx`$. Write $`U(s)=Z(s,\cdot)`$ and $`C Y(s,t)=\int H(s,t,u)Y(u,s+t-u)\,du`$ with the physical four-slot cutoff supported in the wider band. The projected row equation is $`U=P_E C Z`$, with $`P_E`$ acting on the row. The shear $`v=s+t-u`$ preserves measure when either $`s`$ or $`t`$ is fixed in the integrations used below. Write $`Q_N`$ for the projection onto Fourier frequencies $`|k|\gt N`$.

Explicitly, set $`x_1=s,x_2=t,x_3=u,x_4=v=s+t-u`$, and choose an even smooth $`\zeta`$ supported in $`(-a',a')`$, equal to one near $`[-a,a]`$. For $`\sigma(s,t)=\mathbf1_{s\gt 0\gt t}-\mathbf1_{t\gt 0\gt s}`$, on the cutoff support the kernel is

```math
H(s,t,u)=\frac{\sigma(s,t)\sigma(u,v)}2
 \min_{1\le i\le4}\{|x_i|,1-|x_i|\}
 \prod_{i=1}^4\frac{\zeta(x_i)}{\sqrt{1-|x_i|}} .
```

It is set to zero off that support. [Physical normalization and stationarity](../inward-sampling/aggregate-sampling.md)

**Theorem.** For a smooth even cutoff $`\chi`$ supported in the origin chart and equal to one near zero, set $`\psi_1=|s|\chi`$, $`\psi_2=s|s|\chi`$. There are $`d_1,d_2\in E`$ such that

**(1)**

```math
e_N:=\left\|Q_{N,1}\left(Z-\psi_1\otimes d_1-\psi_2\otimes d_2\right)\right\|_2
 \le C_B N^{-3}.
```

The second slot has the transposed estimate with opposite signs. Locally on either open side of zero, the continuous curvature $`U''`$ satisfies $`\|\Delta_h^2 U''(s)\|_E\le C_B |h|`$. At the old endpoints,

**(2)**

```math
\|U''(\pm(a-x))\|_E\le C_B x,\qquad
 \|U(\pm(a-x))\|_E\le C_B x^3,\qquad
 0\le1-\gamma(a-x)\le C_B x^7.
```

All constants may depend on the optimizer, both bands and the fixed smooth cutoffs. At all sufficiently large orders, the bandwidth $`\lfloor an-\rho n^{5/7}\rfloor`$ admits a true trace-one separating dual of rank $`O_B(n^{2/3})`$ and of normalized energy at least $`1+\kappa n^{-2}`$, for some fixed $`\rho,\kappa\gt 0`$. The corresponding continuous multiplier with a rank cap $`r`$ has deficit $`O_B(r^{-3})`$.

## Estimates already available at one cusp

The [single-cusp theorem](../inward-sampling/README.md) gives the raw joint tail $`O(N^{-3/2})`$ and the two transposed, single-slot, corrected norm tails $`O(N^{-5/2})`$ after removing $`\psi_1`$ times its row. It also gives $`U\in C^{2,1/2}`$ with one-sided uniform bounds at zero. The latter uniformity follows from the exact chamber description at the end of the [physical differentiation argument](#chambers-and-the-central-row). On each open side the interval endpoints are piecewise affine with bounded slopes and there is just one half-depth vertex per chamber. The estimate of the distributional curvature there is uniform up to zero from each side. Thus

**(3)**

```math
U(s)=s c_\pm+s^2q_\pm+O_E(|s|^{5/2}),\qquad
 d_1=(c_+-c_-)/2,\quad d_2=(q_+-q_-)/2.
```

The two-profile corrected row has the same degree-two Taylor polynomial from the two sides. The [central-row estimate](#chambers-and-the-central-row) gives $`\|Q_Nd_1\|\le C N^{-3/4}`$, in particular $`d_1\in H^{2/3}`$. The following details use these one-cusp inputs before invoking any improvement in (1).

First $`Z`$ is jointly Lipschitz. Indeed set $`R_2(u,v)=Z(u,v)+d_1(u)\psi_1(v)`$. On the part of a dyadic square ring of radius $`J`$ with $`|j|\ge|i|`$, the coefficient $`\ell^1`$ norm of $`j\widehat R_2(i,j)`$ is $`O(J^2J^{-5/2})`$. On $`|i|\gt |j|`$, use instead the first-slot corrected tail and the two remaining cusp products. Their respective bounds are

```math
C J^{-1}J^{3/2-2/3},\qquad
 C J^{1/2-2/3}\log(2+J).
```

These follow from $`|\widehat\psi_1(k)|\le C(1+|k|)^{-2}`$ and Cauchy–Schwarz for $`d_1\in H^{2/3}`$. The ring estimates are summable even after multiplication by $`J^{1/8}`$. Thus $`\partial_v R_2`$ is bounded and jointly $`1/8`$-Hölder. The weak $`\partial_v Z`$ differs by the bounded function $`d_1(u)\psi_1'(v)`$. Antisymmetry supplies the same bound for $`\partial_u Z`$, proving the assertion. In particular $`\partial_2Z`$ is jointly continuous on each open side of its second-coordinate zero. These arguments apply to the periodic zero extensions.

For every algebraic row $`e=e_f`$ one has the uniform scalar pairing

**(4)**

```math
|\langle e(t), Z(x,y)\rangle|\le C\|e\|_2
                         \quad\text{for every }t,x,y.
```

To verify it, let $`F(f,g)=\int f(x)g(y)Z(x,y)\,dx\,dy`$. Replace $`Z(x,y)`$ by $`b=F(f_{x,k},g_{y,k})`$, using two smooth positive bumps of integral one, width $`1/k`$ and $`L^2`$ norm $`O(\sqrt k)`$. Joint Lipschitz continuity bounds the difference in column norm by $`C/k`$. The four-label identity reads

```math
\langle e(t),b\rangle
 =\langle e(f_{x,k}),F(t,g_{y,k})\rangle
  -\langle e(g_{y,k}),F(t,f_{x,k})\rangle .
```

Its high-$`t`$ Fourier tail in scalar $`L^2`$ is at most $`C k J^{-3/2}\|e\|_2`$, by the raw first-slot tail and the two bump norms. The replacement error contributes at most $`C k^{-1}\|e\|_2`$ in $`L^2_t`$. Set $`k\asymp J^{3/4}`$. Multiplying the resulting tail $`O(J^{-3/4})\|e\|_2`$ by the shell factor $`O(J^{1/2})`$ gives a summable series over dyadic $`J`$, proving (4). The scalar contraction has its continuous representative for the algebraic row. Subsequent integrated estimates extend to $`E`$ by density.

## Low incoming frequencies

Let $`l`$ be a fixed smoothly rescaled low multiplier equal to one through $`N/8`$ and zero past $`N/4`$. With $`D e_j=j e_j`$, put $`Y_m=(D_2/N)^m l_1l_2Z`$. Write $`W_m=P_E\int H_{ss}(s,\cdot,u)Y_m(u,s+\cdot-u)\,du=A_m\delta_0+W_m^o`$. All derivatives in this expression apply to the kernel. The two filters have $`L^1`$ norms $`O(1)`$ and $`b_m=C(1+m)^24^{-m}`$. For $`m\ge1`$ the second has mean zero and absolute first moment at most $`b'_m/N`$, where $`b'_m=C(1+m)^44^{-m}`$, by four integrations by parts for its smoothly rescaled symbol. Thus

**(5)**

```math
\|Y_m\|_{\mathrm{Lip}}\le C b_m,\qquad
  \|Y_m\|_\infty\le C b'_m/N\quad (m\ge1).
```

Here and below $`\mathrm{Lip}`$ includes the sup norm. On either side of zero $`W_m^o`$ is Lipschitz with norm $`C b_m`$, uniformly up to zero. We give the geometric argument since a raw norm on a thin $`t`$-strip would lose a half power. In the bulk the common chamber pieces are controlled by (5). On the union of swept strips, pair each column of $`Y_m`$ against $`e(t)`$ using (4) under its two filters. Its contribution is bounded by $`C b_m\|e\|_2`$ times the strip area $`O(|h|)`$. On a nonvertical face with nonzero $`u`$-normal, solve for $`u`$ with $`t`$ free. The integration interval moves by length $`O(|h|)`$, where the same pointwise bound applies. On the common interval keep $`e(t)`$ fixed and use joint Lipschitz continuity. On a face $`t=t_F(s)`$, write $`Y_m(u,v)=F(f_u,g_v)`$ with the two translated filters. The four-label identity gives

```math
\langle e(t),Y_m(u,v)\rangle
 =\langle e(f_u),F(t,g_v)\rangle-\langle e(g_v),F(t,f_u)\rangle .
```

Integrate the first term in $`u`$ and the second in $`v`$. On common intervals the filtered tests are fixed and have $`L^2`$ norms bounded by $`C\|e\|_2`$ and $`b_m\|e\|_2`$, respectively. Their remaining filtered columns have joint Lipschitz norms bounded by $`C b_m`$ and $`C`$, respectively. On the changed intervals use (4) under the two filters. The endpoints of the intervals are continuous and piecewise affine even across the half-depth level, and the interval shrinks to a point when the face ends at that level. This follows by writing each active magnitude chamber as the cone from $`(1/2,1/2,1/2,1/2)`$ over a face of $`[0,1]^4\cap\{x_1+x_2=x_3+x_4\}`$, whose vertices have only zero or one coordinates.

Set $`J_m=W_m^o(0+)-W_m^o(0-)`$. The estimates give $`\|J_0\|\le C`$ and $`\|J_m\|\le C b'_m/N`$ for $`m\ge1`$. Indeed (5) handles the bulk and the $`u`$-transverse faces. On a contributing $`t=t_F(s)`$ face the only possible intercepts $`t_F(0)`$ are $`0,\pm1`$. Comparisons between $`s,t`$ give $`\pm s\pm t=0,\pm1`$, and a comparison of $`u,v`$ which eliminates $`u`$ uses $`u+v=s+t`$. A wall depending on $`t`$ alone has zero $`s`$-normal. In the preceding four-label identity the raw column at $`t_F(s)`$ therefore tends uniformly to zero, since $`Z(0,\cdot)=0`$ and the support is strictly interior at $`\pm1`$. Its two integrals tend to zero using the $`L^2`$ filtered tests. The estimate of the raw vertical atom $`A_m`$ requires only the bounded $`L^2_{u,v}`$-to-$`L^2_t`$ operator on $`s=0`$. In particular,

**(6)**

```math
\|A_0\|\le C,\quad \|A_1\|\le C/N,\quad
 \|A_m\|\le C\,4^{2-m}N^{-3/2}\quad(m\ge2).
```

For the last inequality, on $`|j|\le N/4`$ extract $`4^{2-m}`$ and estimate
$`\|D_2^2 l_1l_2Z\|_2^2\le C+C\sum_{J\le N/4}J^4 J^{-3}\le C N`$ on dyadic shells.

Subtract $`J_m\mathrm{sgn}(s)\chi(s)/2`$ from $`W_m^o`$ to obtain a globally Lipschitz row of norm $`C b_m`$ and $`Q_N`$-tail $`C b_m/N`$. The exact [incoming-carrier expansion](../inward-sampling/README.md#geometric-row-estimate) at $`|k|\gt N`$ is a fixed constant times

```math
k^{-2}\sum_{m\ge0}(m+1)(N/k)^m\widehat W_m(k).
```

The Lipschitz remainders cost $`O(N^{-3})`$ in the tail. The jumps with $`m\ge1`$ cost $`O(N^{-7/2})`$. The atoms with $`m\ge2`$ cost $`O(N^{-3})`$ by (6). The three remaining terms are a multiple of $`k^{-2}`$ and two multiples of $`k^{-3}`$, modulo rapid tails. They correspond to $`\psi_1,\psi_2`$, since their second and third derivatives respectively are an atom at zero plus a smooth function. All series are absolutely bounded by a polynomial times $`4^{-m}`$. Thus for suitable actual row coefficients $`b_{i,N}`$,

**(7)**

```math
\left\| Q_{N,1}
     \left(P_E C(l_1l_2 Z)-\sum_{i=1}^2\psi_i\otimes b_{i,N}\right)\right\|
 \le C N^{-3}.
```

## Exact two-packet cancellation and closure across scales

Let $`h_N`$ be the real even positive Fourier window vanishing through $`N`$, equal to one past $`2N`$, and taking values in $`[0,1]`$. Put $`p_i=h_N\psi_i`$, $`\kappa_i=\langle h_N\psi_i,\psi_i\rangle`$ and

```math
t=h_N-\sum_{i=1}^2 p_i p_i^{\ast}/\kappa_i .
```

The two $`h_N^{1/2}\psi_i`$ have opposite parity. Consequently $`0\le t\le h_N`$, $`t\psi_i=0`$, and $`tl=lt=0`$. The high-carrier bound and commutation estimate from the [single-cusp proof](../inward-sampling/README.md#removing-the-cusp-from-the-high-window) apply. In detail $`\mu\lt 1`$ controls the energy of the feasible double-high $`t_1t_2 Z`$ up to $`O(N^{-1})`$ times its squared norm, since both slots use the same real map. Also

```math
T=Ct_1^4-t_1t_2 C t_1t_2,\qquad \|T\|\le C/N .
```

For the latter assertion, the smooth-window statement has this bound. Replacing the smooth windows by $`t`$ introduces finite sums of normalized packet operators; $`\kappa_i\asymp N^{-2i-1}`$ and $`\|p_i\|_2\asymp N^{-i-1/2}`$. Every normalized $`h_N^j p_i/\|p_i\|_2`$, for bounded $`j`$, has weighted first absolute moment $`O(N^{-3/2})`$, by scaling the rapidly localized high cutoff applied to the Fourier symbols $`k^{-i-1}`$. The physical bound $`\|C(f\otimes d)\|_2\le C\||s|f\|_1\|d\|_2`$ and its transposed counterpart therefore bound the added operator terms by $`O(N^{-3/2})`$. Self-adjointness of $`C`$ gives the estimate for a correction on its opposite side.

Set $`f_i=(I-l)\psi_i`$. By antisymmetry and the definition of $`e_N`$, splitting $`I-l_1l_2=(I-l_1)+l_1(I-l_2)`$ gives

**(8)**

```math
Z_t=(I-l_1l_2)Z=X+V,\qquad
 X=\sum_{i=1}^2\big(f_i\otimes d_i-(ld_i)\otimes f_i\big),\qquad
 \|V\|\le 2e_{\lfloor N/8\rfloor}.
```

The first coefficient of each summand of $`X`$ belongs to the kernel of $`t`$. It follows that $`T X=0`$ and $`T^{\ast}X=t_1^4 C X`$. For the unnormalized packets $`\||s| f_i\|_1=O(N^{-i-2})`$, so that $`\|T^{\ast}X\|\le C N^{-3}`$. Hence

**(9)**

```math
|\langle T Z_t,Z_t\rangle|
 \le C N^{-3}\|V\|+C N^{-1}\|V\|^2 .
```

Let $`x_N=\|t_1^2Z\|`$. Antisymmetry gives $`\|t_1t_2Z\|^2\le x_N^2`$. Use the row stationarity equation with test $`t_1^4 Z`$. Its low-input term is at most $`C N^{-3}x_N`$ by (7), since $`t`$ kills both profiles and is supported on $`Q_N`$. The remaining term differs from the energy of $`t_1t_2 Z`$ by the pairing in (9). Thus for all sufficiently large $`N`$,

**(10)**

```math
(1-\mu-O(N^{-1}))x_N^2
 \le C N^{-3}x_N+C N^{-3} e_{\lfloor N/8\rfloor}
               +C N^{-1} e_{\lfloor N/8\rfloor}^2 .
```

We specify the recovery of the actual row coefficients from the two shorted high windows. Above $`2N`$,

```math
Q_{2N,1} Z=Q_{2N,1}t_1^2 Z+\sum_i(Q_{2N}\psi_i)\otimes d_{i,N},\quad
 d_{i,N}=\frac{\langle p_i,Z\rangle+\langle h_N p_i,Z\rangle}{\kappa_i}
 -\frac{\|p_i\|^2\langle p_i,Z\rangle}{\kappa_i^2}.
```

There are no cross terms by parity, and the reconstruction is exact on each true profile. Against the corrected row in (3) remove its common localized smooth quadratic polynomial. Each remaining moment against $`h_N^j\psi_i`$, $`j=1,2`$, is $`O(N^{-i-7/2})`$ since the row remainder near zero is $`O(|s|^{5/2})`$. Indeed the packet scales in physical amplitude as $`N^{-i}`$, is rapidly localized on scale $`1/N`$, and the integral with $`|s|^{5/2}`$ supplies the other power $`N^{-7/2}`$. Its pairing with the smooth polynomial and its distant contribution decay faster than every inverse power. Therefore $`\|d_{i,N}-d_i\|=O(N^{i-5/2})`$. Multiplying by $`\|Q_{2N}\psi_i\|=O(N^{-i-1/2})`$ gives $`e_{2N}\le x_N+C N^{-3}`$.

Solving (10) and taking the dyadic scales $`N\ge8`$ now yields

**(11)**

```math
e_{2N}\le C\left(N^{-3}+N^{-3/2}e_{N/8}^{1/2}
                       +N^{-1/2}e_{N/8}\right).
```

For $`F(N)=N^3 e_N`$ this gives $`F(2N)\le C_0(1+\sqrt{F(N/8)}+N^{-1/2}F(N/8))`$, with a fixed $`C_0`$ including the fixed ratio of scales. Choose a dyadic starting scale with $`C_0N^{-1/2}\le1/4`$; take an induction bound $`K`$ covering the finitely many starting dyadic scales and satisfying $`C_0(1+\sqrt K)\le K/2`$. Each step from scale $`N/8`$ to $`2N`$ then stays below $`K`$. Equivalently one uses the four dyadic residue chains. Monotonicity of $`e_N`$ between dyadic scales supplies (1) for all integers. This closes the exponent exactly.

## The moving $`t`$-strip and the critical second difference

On a compact interval away from the origin the projected curvature has the three terms with integrands $`H_{ss}A_sZ`$, $`2H_sA_s Z_v`$, and $`HA_s Z_{vv}`$, where $`A_sY(t,u)=Y(u,s+t-u)`$. The [distributional calculation](#chambers-and-the-central-row) includes the exposed face measures in the first term and the exact cancellation of the central atom in the last. The first projected term is Lipschitz by the unfiltered version of the common-interval and swept-strip proof of (7).

For the middle term translation of $`Z_v`$ under a fixed bounded kernel costs $`O(|h|)`$. The corrected single-cusp remainder has an $`L^2`$ second derivative, and $`\|\Delta_h\psi_1'\|_1=O(|h|)`$ gives the same integrated row bound for the remaining cusp by convolution with $`\|d_1(u)\|`$. The variation of $`H_s`$ on the common pieces is $`O(|h|)`$. On a crossed wall with nonzero $`u`$-normal its $`u`$-slice length is $`O(|h|)`$, and $`Z_v`$ is bounded. For the union of the remaining intervals of $`t`$-length $`O(|h|)`$ we give an estimate for each entire $`u`$-fiber. It is important here to integrate the signed scalar fiber before taking its absolute value.

For any bounded piecewise smooth scalar weight $`A(u)`$ with total variation at most $`K`$, for every dense row $`e=e_f`$, uniformly in $`s,t`$,

**(12)**

```math
\left|\int A(u)\langle e(t),Z_v(u,s+t-u)\rangle\,du\right|
       \le C(\|A\|_\infty+K)\|e\|_2.
```

Indeed differentiate the four-label identity in its free last label and then set $`v=s+t-u`$. The result is $`\langle e(u),Z_v(t,v)\rangle-\langle e'(v),Z(t,u)\rangle`$. Each $`e_f`$ is absolutely continuous since $`Z_v`$ is bounded, with a row-dependent derivative bound. On $`v\ne0`$ the differentiation holds pointwise by the open-side regularity already proved, and a single exceptional $`u`$ does not affect the integral. The first term integrates at cost $`C\|A\|_\infty\|e\|_1`$. In the second, $`e'(v)=-\partial_u e(s+t-u)`$. Integration by parts moves the derivative to $`A(u)Z(t,u)`$. The part with $`\partial_2 Z(t,u)`$ has the same $`L^1`$ bound. All variations and jumps of $`A`$, including endpoint terms for a cut interval, have total contribution bounded by $`CK\|e\|_2`$ by (4). This proves (12) without a bound on $`e'`$ uniform in the test. The weights $`H_s(s,t,\cdot)`$ and $`H_s(s+h,t,\cdot)`$ have uniformly bounded variation since their restrictions are smooth on a fixed finite affine subdivision with bounded derivatives and jumps. Applying (12) to their difference on the entire $`u`$-fiber for each bad $`t`$ gives $`O(|h|)`$ on integration in $`t`$. A union of pure $`t`$-strips and the remaining $`u`$-transverse strips can be partitioned by assigning the entire fibers of the former first. The middle term is consequently locally Lipschitz after projection.

For the last term write $`R=Z+\sum_i d_i\otimes\psi_i`$ in the second coordinate. By (1), each dyadic shell of $`R_{vv}`$ at second frequency $`J`$ has $`L^2`$ norm at most $`C J^{-1}`$. Orthogonality of these shells gives

**(13)**

```math
\|\Delta_{h,v}^2 R_{vv}\|_2^2
 \le C\sum_{J\text{ dyadic}}J^{-2}\min\{1,(|h|J)^4\}\le C |h|^2.
```

In $`\Delta_h^2(HA_s R_{vv})`$, the two terms with differences on $`H`$ cost $`O(|h|)`$, using $`\|\Delta_h H\|_\infty+\|\Delta_h^2H\|_\infty\le C|h|`$ and $`\|A_sR_{vv}\|_2=\|R_{vv}\|_2`$. Term (13) handles the remaining one. The singular part of $`\psi_1''`$ vanishes against $`H`$ at $`v=0`$. Its smooth part and the bounded-variation function $`\psi_2''`$ have $`O(|h|)`$ first translation cost in $`L^1`$, giving locally Lipschitz integrated row terms by convolution with $`d_i\in L^2`$. These estimates prove the asserted local second-difference bound on $`U''`$. The previously established continuity of $`U''`$ picks the pointwise representative.

For the right edge evaluate the second forward difference at $`s=a-x`$, step $`x\gt 0`$. Both remaining curvature values are zero, one at $`a`$ by continuity and one outside the support. Thus $`\|U''(a-x)\|\le C x`$. At the left edge use step $`-x`$ from $`-a+x`$. Since the exterior zero also forces $`U=U'=0`$ at both endpoints, integration twice gives (2). The squared removed one-slot mass is $`O(x^7)`$; applying the true stationary marginal compression inequality gives the asserted multiplier contact. This uses the second difference at the endpoints; an unrestricted first difference on the whole interval would only directly give $`O(|h|\sqrt{\log(2/|h|)})`$.

## True finite-order consequence using the original one-cusp filter

In the [cutoff-before-sampling proof](../inward-sampling/second-derivative.md#cropping-before-sampling), retain the original filter preserving $`\psi_1`$, with $`M=\lceil D n^{2/5}\rceil`$, $`K=\lfloor n/40\rfloor`$, and choose $`x=\rho n^{-2/7}`$. The single-cusp $`O(M^{-5/2})`$ marginal estimate and (2) give a continuous energy-minus-trace loss at most $`C_B(M^{-5}+K^{-3}+x^7)`$. This follows by applying the same estimate to the nonsymmetric map and its adjoint after the physical cutoff, which costs $`O(x^{7/2})`$ in marginal norm. Its $`H^1`$ convergence also follows as the differentiated cutoff costs $`O(x^{-2}x^7)`$ in squared norm. The buffer has $`Mx\asymp n^{4/35}`$, so the final sampled crop costs less than any fixed inverse power. The inherited physical second-order sampling coefficient is strictly positive. Taking $`D`$ large and then $`\rho\gt 0`$ small leaves a fixed positive excess $`\kappa/n^2`$. The unchanged real coefficient map has exterior rank $`O(M^2)=O(n^{4/5})`$ and preserves the full Plücker equations.

If the unit level has positive length, taking $`a=a_-`$ and summing the adjacent doubling increments along any fixed dyadic ray therefore gives

```math
\limsup_{j\to\infty}
 \frac{b_{\rm SOS}(2n)-2b_{\rm SOS}(n)}{n^{5/7}}
 \ge (2-2^{5/7})\rho,\qquad n=2^j m .
```

The estimate uses the proved full-limit identity $`b_{\rm SOS}(n)/n\to a_-`$. The result gives a necessary increment under this hypothesis.

## Preserving both cusps at rank $`O(n^{2/3})`$

Write $`l_M,l_K`$ for smooth even low Fourier contractions equal to one through $`M,K`$, respectively, and zero past $`2M,2K`$. With $`K=\lfloor n/40\rfloor`$, $`M=\lceil D n^{1/3}\rceil`$, set

```math
b_i=l_K\psi_i,\quad a_i=\langle(I-l_M)b_i,b_i\rangle,\quad
 w_i=(I-l_M)b_i/\sqrt{a_i},\qquad L_{M,K}=l_M+\sum_{i=1}^2 w_iw_i^{\ast} .
```

The two $`(I-l_M)^{1/2}b_i`$ are orthogonal by parity. Hence $`0\le L_{M,K}\le I`$; it fixes both $`b_i`$ and all modes through $`M`$, has coefficient rank $`O(M)`$, and produces frequencies through $`2K`$. The estimates $`a_i\asymp M^{-2i-1}`$ follow from $`\widehat\psi_i(k)`$ on $`2M\lt |k|\lt 4M\lt K`$. From (1),

```math
\|(I-L_{M,K})_1 Z\|\le C_B(M^{-3}+K^{-3/2}).
```

The first term uses the two-cusp residual, and the second bounds the discarded true cusp tails past $`K`$. The filter is uniformly bounded on $`H^1`$: the explicit coefficients give $`\|w_i\|_{H^1}\le C M`$ and $`\|w_i\|_{H^{-1}}\le C/M`$. The frequency localization also makes $`w_i`$ rapidly small at cropped nodes a fixed distance from the support of $`\psi_i`$, even after the polynomial normalization by $`a_i^{-1/2}`$. All steps of the preceding cutoff and quadrature argument therefore hold, now with loss $`O_B(M^{-6}+K^{-3}+x^7)`$, $`Mx\asymp n^{1/21}`$ and exterior rank $`O(M^2)=O(n^{2/3})`$. Choosing $`D`$ large and $`\rho`$ small leaves the same order $`\kappa n^{-2}`$ of strict excess.

For continuous compression on the smaller band itself, let $`V_M`$ be the span in $`L^2([-a,a])`$ of the restricted modes through $`M`$ and the two restricted cusps. Its orthogonal projection loses $`O_B(M^{-3})`$ in each marginal norm by (1). The stationary marginal compression estimate squares this norm; the exterior square of $`V_M`$ has dimension $`O(M^2)`$. Writing $`\gamma_r`$ for the multiplier with rank cap $`r`$, take $`M`$ proportional to $`\sqrt r`$ with a sufficiently small proportionality constant to obtain $`0\le1-\gamma_r(a)\le C_B r^{-3}`$.

The same sampling also retains the entire second-order coefficient on inward-moving bands. Let $`a_- \le a\lt a_+`$, $`0\le w_n=o(n^{5/7})`$, $`L_n\to\infty`$, $`r_n=\lceil n^{2/3}L_n\rceil`$, $`k_n=\lfloor an-w_n\rfloor`$. Take an optimizer realizing the maximum physical quadrature coefficient $`c_{\ast}(a)`$. Choose $`M=\lceil n^{1/3}\min\{L_n^{1/4},\log(n+1)\}\rceil`$ and $`x=\max\{2(w_n+1)/n,n^{-13/42}\}`$. Then $`M^{-6}+K^{-3}+x^7=o(n^{-2})`$, $`Mx\ge n^{1/42}`$ eventually, and $`O(M^2)\le r_n`$ eventually. The lower test and the fixed-band fully optimized upper expansion by monotonicity give

```math
n^2\bigl(\gamma_{n,r_n}(k_n)-1\bigr)\ \longrightarrow\ c_{\ast}(a),
 \qquad n^2\bigl(\gamma_{n,k_n}-1\bigr)\ \longrightarrow\ c_{\ast}(a).
```

Here $`\gamma_{n,r}(k)`$ means the true finite multiplier with rank cap $`r`$, and $`\gamma_{n,k}`$ is its unrestricted value. [Fixed-band optimized second-order expansion](../finite-thresholds/grid-selection.md)

Whether the unit level has positive length remains open.

## Chambers and the central row

On an active sign sector permute the four magnitudes into the coordinates of

```math
P=\{x\in[0,1]^4:x_1+x_2=x_3+x_4\},\qquad c=(1/2,1/2,1/2,1/2).
```

For $`m=\min_i(x_i,1-x_i)\lt 1/2`$, the rescaled point $`(x-m\mathbf1)/(1-2m)`$ lies on the cube side that realizes the minimum. Conversely the segment between any point of that side in $`P`$ and $`c`$ stays in the corresponding chamber. Each chamber is therefore the convex hull of $`c`$ and one side of $`P`$. Every vertex of the side has coordinates zero or one. Two fractional coordinates could be perturbed while preserving the sum constraint, and just one fractional coordinate is incompatible with it. Thus the only interior nonzero projected vertex levels are the signed half-depths. Each chamber contains just one vertex at its half-depth level. A face section that ends there shrinks to a point at linear rate, and on a surviving face the interval endpoints are continuous, piecewise affine with bounded slopes.

Consequently the [distributional curvature calculation](../inward-sampling/second-derivative.md#the-second-derivative-at-the-physical-boundary) is uniform up to zero on each side. In the face terms with a nonzero $`u`$-normal, the moved interval of $`t`$ has length $`O(h)`$ and costs $`O(\sqrt h)`$ against a unit row. On a face $`t=t_F(s)`$ the four-label exchange transfers its two tests to $`u`$ and $`v`$, so the same bound holds after $`v=s+t_F(s)-u`$. On common intervals the uncorrected dyadic square tail $`O(N^{-3/2})`$ gives joint $`1/2`$-Hölder continuity by Fourier summation. For the middle curvature term the corrected second-slot tail $`O(N^{-5/2})`$ implies $`R_v\in L^2_uH^1_v`$ after removal of the single cusp. Hence $`\|\partial_2 Z(u,v)\|\le D(u)`$ for some $`D\in L^2`$, and the crossed $`u`$ or $`t`$ strips cost $`O(\sqrt h)`$. Translation costs $`O(h)`$ on $`R_v`$ and $`O(\sqrt h)`$ on the bounded jump multiplied by the cusp row. In the last term the kernel kills the atom at $`v=0`$. The remaining corrected second derivative has squared norm on each dyadic shell $`O(J^{-1})`$, whose sum with weight $`\min(1,h^2J^2)`$ is $`O(h)`$. All these constants are uniform on a closed one-sided segment up to the origin. Integration of the one-sided curvature estimate gives the quadratic Taylor rows in (3). [Single-cusp tail and boundary regularity](../inward-sampling/README.md#boundary-regularity-and-finite-witnesses)

For the central row tail use the [one-sided averaging inequality](../inward-sampling/second-derivative.md#the-physical-kernel-and-the-central-row). Average $`U(s)/s`$ on $`\ell\le|s|\le2\ell`$ within one sign. The Taylor error is $`O(\ell)`$. The raw second-slot tail gives $`O(N^{-3/2}\ell^{-3/2})`$. At $`\ell=N^{-3/5}`$ this first gives $`\|Q_Nd_1\|=O(N^{-3/5})`$, so $`d_1`$ is bounded by one-dimensional dyadic summation. Repeat with the second-slot corrected tail, using the weaker bound $`O(N^{-15/8})`$. The missing cusp contributes $`O(N^{-3/2}\ell^{-1})`$ since the norm of $`d_1`$ on the averaging interval is $`O(\sqrt\ell)`$. Hence

```math
\|Q_N c_\pm\|\le C_B(\ell+N^{-15/8}\ell^{-3/2}
                                +N^{-3/2}\ell^{-1})=O_B(N^{-3/4}),
 \qquad \ell=N^{-3/4}.
```

This gives the asserted estimate for their half-difference $`d_1`$.
