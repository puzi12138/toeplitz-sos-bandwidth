# Fourier regularity and inward displacement at a Toeplitz bandwidth plateau

**English** · [简体中文](aggregate-sampling.zh-CN.md) · [Inward sampling theorem](README.md) · [Four-label Fourier estimate](four-label-estimates.md) · [Central derivative jump](central-cusp.md)

For the real Toeplitz problem let $`\gamma(a)`$ be the continuous sum-of-squares multiplier at half-bandwidth ratio $`a`$. Its value is the supremum of the natural half-commutator energy over positive trace-one operators on the real exterior square which satisfy all Plücker relations. Write $`\gamma_r(a)`$ for the same supremum with dual rank at most $`r`$. At order $`n`$, let $`b_{\rm SOS}(n)`$ be the largest half-bandwidth for which the original coefficient-one polynomial is a sum of squares. Write $`s_n=b_{\rm SOS}(n)`$.

**Theorem.** Assume $`1/2\lt a\lt a'\lt 1`$ and $`\gamma(a)=\gamma(a')=1`$. Fix a trace-one optimizer $`B`$ at $`a`$, which exists by trace compactness. At the old radius and as $`h\downarrow0`$,

**(1)**

```math
0\le 1-\gamma(a-h)\le C_B h^{38/9},\qquad
  0\le 1-\gamma_r(a)\le C_B r^{-29/18}.
```

There are $`\rho,\kappa,C\gt 0`$ such that at every sufficiently large order, at the bandwidth

**(2)**

```math
b=\lfloor an-\rho n^{10/19}\rfloor,
```

there is a trace-one feasible dual of energy at least $`1+\kappa n^{-2}`$ and rank at most $`C n^{36/29}`$. In particular $`b_{\rm SOS}(n)\lt b`$. If the unit level is a positive-length interval, these conclusions apply at its left endpoint $`a=a_-`$. The constants can depend on the chosen optimizer and the two bands.

Use the isometric convention $`x\wedge y=(x\otimes y-y\otimes x)/\sqrt2`$. Extend the column factor $`Z=B^{1/2}`$ by zero to a circle of fixed integer length $`L\gt 4`$. Its values lie in the real column space $`G`$. Each slot has a hard Fourier cutoff $`P_N`$ to $`|k|\le N`$; write $`Q_N=I-P_N`$, $`\Pi_N=P_N\otimes P_N`$. Let $`\psi(s)=|s|\chi(s)`$ with $`\chi`$ even, smooth, supported in a circle chart and equal to one near zero. We will identify the row vector $`d`$ for which

**(3)**

```math
\|Q_{N,1}(Z-\psi\otimes d)\|=O_B(N^{-29/18}),\qquad
 \|Z(\pm(a-h),\cdot)\|_{L^2_t(G)}=O_B(h^{29/18}).
```

The first estimate refers to one slot; interchange of the two slots changes the sign. The central cusp may contribute a full $`N^{-3/2}`$ term to the ordinary uncorrected one-slot tail.

## The four-label estimate in a Fourier basis

Let $`F(x,y)\in G`$ be the antisymmetric coefficient pairing of $`Z`$ with $`x\otimes y`$. The row space is $`E=\overline{\{F(f,\cdot):f\in L^2\}}\subset L^2_t(G)`$. For an orthonormal coefficient basis write $`F_{ij}=F(e_i,e_j)`$ and $`T_{ij}e=\langle e(\cdot),F_{ij}\rangle_G`$ for $`e\in E`$. For a coefficient test $`g`$ the Plücker relation yields

```math
(T_{ij}e)(g)=
     \langle e(e_i),F(g,e_j)\rangle-\langle e(e_j),F(g,e_i)\rangle .
```

First take $`e=F(f,\cdot)`$, then extend by continuity. The notation $`e(g)`$ denotes integration against the coefficient test $`g`$. In a real Fourier basis, squaring, summing and using Cauchy–Schwarz gives

**(4)**

```math
\begin{aligned}
 \sum_{i,j}\|Q_J T_{ij}e\|^2
 &\le4\sum_{i,j,\,|k|\gt J}|\langle e(e_i),F(e_k,e_j)\rangle|^2
\\  &\le4\|e\|^2\|Q_{J,1} Z\|^2.
\end{aligned}
```

The bound holds for every finite partial sum and for $`e\in L^2_s(E)`$ after integrating its pointwise inequality. Complex Fourier notation is equivalent here by a unitary basis change within each pair of real sine and cosine modes. Conjugation reverses Fourier indices and preserves all cutoffs used below.

Take a real smooth physical cutoff $`\zeta`$, supported in $`I_{a'}`$ and equal to one near $`I_a`$, in all four slots of the natural Gram; call the resulting circle operator $`C`$. Its output is $`\int H(s,t,u)Y(u,s+t-u)\,du`$ for an input $`Y`$, where the kernel on the support of the cutoffs is

**(5)**

```math
H(s,t,u)=
 \zeta(s)\zeta(t)\zeta(u)\zeta(v)
 \frac{\sigma(s,t)\sigma(u,v)\min_{x\in\{s,t,u,v\}}(|x|,1-|x|)}
 {2\sqrt{(1-|s|)(1-|t|)(1-|u|)(1-|v|)}},\qquad v=s+t-u.
```

Here $`\sigma(s,t)=\mathbf{1}_{s\gt 0\gt t}-\mathbf{1}_{t\gt 0\gt s}`$. There is no wrap-around on physical support. The established Fourier and variational estimates give

**(6)**

```math
\|(I-\Pi_N)Z\|=O_B(N^{-3/2}),\qquad
 U(s):=Z(s,\cdot)=P_E(CZ)(s,\cdot).
```

The second formula holds on the entire circle: stationarity holds on the larger band, three occupied slots are unchanged by the cutoffs, and $`\zeta Z=Z`$ on the fourth. In particular
$`\langle Z,D_1 Z\rangle=\langle CZ,D_1 Z\rangle`$ for any bounded real one-slot operator $`D`$ whose first-slot image is tested in that equality. The Fourier bound gives $`Z\in H^\sigma`$ for $`\sigma\lt 3/2`$ and absolute summability of its column-valued two-dimensional Fourier coefficients. Indeed a dyadic frequency ring of size $`M`$ has $`O(M^2)`$ terms and its squared mass is $`O_B(M^{-3})`$. Thus $`Z`$ has a bounded continuous representative. [Projected rows and the preliminary Fourier tail](../endpoints/rank-rate.md)

For a scalar basis input $`e_i\otimes e_j`$ the output is a fixed period factor times $`e_j(s+t)\int H(s,t,u)e_{i-j}(u)\,du`$. At fixed $`t,u`$, each Fourier coefficient of $`H`$ in $`s`$ is bounded by $`C_A(1+|k|)^{-2}`$. The kernel is continuous and piecewise $`C^2`$ with uniformly bounded derivatives and a fixed finite number of chambers. Two integrations by parts in distributions prove the bound, uniformly on coordinate lines. Summing over *all* first input indices by Parseval in $`u`$ yields, whenever $`|j|\le K\lt N/2`$,

**(7)**

```math
\sum_i\|Q_{N,1} C(e_i\otimes e_j)\|^2
                \le C_A (N-|j|)^{-3}\le C_A' N^{-3}.
```

## Removing the derivative jump at the central coefficient

Let $`H_N`$ denote the real, even high Fourier window from the two-window comparison, zero through $`N`$ and one beyond $`2N`$; here the subscript distinguishes it from (5). Define

```math
v_N=\frac{H_N^2\psi}{\|H_N^2\psi\|},\quad S_N=v_Nv_N^{\ast},\quad
 w_N=H_N^2v_N,\quad D_N=H_N^2(I-S_N)H_N^2,\quad
 s_N=\langle D_{N,1}Z,Z\rangle .
```

Then $`D_N\psi=0`$. The scalar Fourier coefficients of $`\psi`$ are $`c_L k^{-2}+O_M(|k|^{-M})`$ with $`c_L\ne0`$. Hence $`\|H_N^2\psi\|\asymp N^{-3/2}`$, and for $`z_N=v_N,w_N`$ we have $`\int {\rm dist}(s,0)^j |z_N(s)|\,ds\le C_j N^{-j-1/2}`$ for every real $`j\ge0`$. The cutoff and its powers multiplied by $`x^{-2}`$ have integrable derivatives of all orders; their inverse transforms have rapid decay and periodization gives the estimate.

At $`s=0`$ the two one-sided derivatives of $`U`$ exist. More precisely $`U(s)=s c_\pm+O_B(|s|^{3/2})`$ as $`s\to0`$ from the indicated side. The numerator of (5) is bounded by $`|s|`$. In the transverse $`(t,u)`$ domain, the region where another slot's magnitude is at most $`2|s|`$ has area $`O(|s|)`$, including the change in the fourth slot. On the complementary set the small slot attains the minimum, signs stabilize and $`H(s,t,u)/s`$ differs from its one-sided limiting kernel by $`O(|s|)`$. The cutoffs keep all depth denominators uniformly positive. Bound the omitted strips using boundedness of $`Z`$ and translate the second input in $`L^2`$ at cost $`O(|s|)`$ by (6). Integration and row projection give the asserted expansion.

Put $`d=(c_+-c_-)/2`$, the half-jump. For either $`c_\pm`$, averaging the preceding approximation on $`[\ell,2\ell]`$ or its negative and using (6) in the other coefficient gives
$`\|Q_N c_\pm\|\le C_B(\ell^{1/2}+N^{-3/2}\ell^{-3/2})`$. Take $`\ell=N^{-3/4}`$ to obtain $`\|Q_Nd\|=O_B(N^{-3/8})`$. The localized scalar packet has

**(8)**

```math
z_N^{\rm row}:=\int w_N(s)U(s)\,ds
                   =\|H_N^2\psi\|d+O_B(N^{-2}).
```

Indeed the cutoff linear part is smooth (or odd against the even packet), the remainders use its $`3/2`$ moment, and $`\langle w_N,\psi\rangle=\|H_N^2\psi\|`$.

Split $`Z=Z_\ell+Z_t`$ at $`Z_\ell=\Pi_{\lfloor N/2\rfloor}Z`$. We now show

**(9)**

```math
|\langle C Z_\ell,D_{N,1}Z\rangle|
                            \le C_B N^{-3-2/9}.
```

Approximate $`Z_\ell`$ by $`Y=\Pi_K Z`$, with $`K\lt N/2`$. For an input $`V=Z_\ell-Y`$ with second frequencies $`|j|\le N/2`$, its first high output is bounded by $`C_A N^{-3/2}\sum_j\|V_j\|_{L^2_u}`$. This follows from the scalar line tail in the proof of (7), using Cauchy–Schwarz in $`u`$ for each second coefficient. That sum is $`O_B(K^{-1})`$: at $`|j|\le K`$ it is at most $`C\sqrt K\|Q_{K,1}Z\|`$, and for dyadic $`M\le |j|\lt 2M`$, $`M\ge K`$, use $`C\sqrt M M^{-3/2}`$ and sum. Since $`\|D_{N,1}Z\|=O_B(N^{-3/2})`$, the relative error in (9), after multiplication by $`N^3`$, is $`O_B(K^{-1})`$.

For input $`Y`$, its part of the pairing at second output frequencies $`\gt J`$ contracts $`D_{N,1}Z`$ with each $`F_{ij}`$ appearing in $`Y`$. Its rows belong to $`E`$. Apply Cauchy–Schwarz in both input indices, (7) in the scalar factor, and (4) in the column factor. The result is

**(10)**

```math
\big(C_A K N^{-3}\big)^{1/2}
       \cdot 2\|Q_{J,1}Z\|\|D_{N,1}Z\|
       \le C_B N^{-3}\sqrt K\,J^{-3/2}.
```

For $`|m|\le J`$, write $`g_m(s)=\int(CY)(s,t)\overline{e_m(t)}\,dt`$. Its second distributional derivative is $`A_m\delta_0+f_m(s)\,ds`$, with

**(11)**

```math
\|f_m\|_{BV}+\|A_m\|\le C_B(1+K+J)^3.
```

To see this, split the compact three-variable domain among the affine chambers of (5). The sup norms of derivatives through order three of the chamber integrands $`H(s,t,u)Y(u,s+t-u)\overline{e_m(t)}`$ are bounded by the right side of (11), since the full Fourier series of $`Z`$ is absolutely summable. Continuity leaves bounded bulk terms and first-derivative jump densities on finitely many faces in the second distributional derivative. A face transverse to $`(t,u)`$ projects onto the $`s`$-axis with an absolutely continuous density. Its variation is controlled by integration by parts in a fixed tangential direction with $`ds=1`$; the resulting integrals are bounded by the face area and its edge lengths times the same derivative bound. Bulk terms use integration by parts in $`s`$ inside the fixed polytopes. Faces giving atoms in the $`s`$ projection must have $`s`$ constant. The four slot variables $`s,t,u,s+t-u`$ in (5) show that only $`0,\pm1/2`$ are candidates. At $`|s|=1/2`$ a switch between its two depth branches can be active only if all other slot minima are also $`1/2`$, a subset of zero area on the face. This proves (11).

After subtraction of a suitable vector multiple of $`\psi`$, (11) bounds the $`k`$-th coefficient of $`g_m`$ by $`C_B(1+K+J)^3 |k|^{-3}`$, $`k\ne0`$. The part proportional to $`\psi`$ vanishes in the pairing by $`D_N\psi=0`$. Summing the squared remainder over $`|k|\gt N, |m|\le J`$ bounds the relative error by $`C_B N^{-1}\sqrt J(1+K+J)^3`$. Together with (10) the three relative errors are

```math
C_B\left(K^{-1}+\sqrt K J^{-3/2}
                          +N^{-1}\sqrt J(1+K+J)^3\right).
```

Taking $`K=J=\lfloor N^{2/9}\rfloor`$ proves (9).

## The high-frequency gap and the corrected row

Stationarity gives $`s_N=\langle CZ,D_{N,1}Z\rangle`$. In the $`Z_t`$ pairing the two-window commutation estimate gives

```math
\|C H_{N,1}^4-(H_{N,1}H_{N,2})C(H_{N,1}H_{N,2})\|\le C_A/N.
```

This follows also by commuting and transferring each smooth coefficient window across (5); the error is bounded by the Lipschitz constant times the first absolute moment $`O(1/N)`$ of the low-frequency convolution kernels, with the identity part of a high window transferred exactly. The term replacing $`H_N^4`$ by $`D_N`$ is $`w_Nw_N^{\ast}`$. Its composition with $`C`$ in one slot has norm $`O(N^{-1/2})`$: the image of $`w_N(u)g(v)`$ is bounded by $`C_A(|w_N|*\|g\|)(s+t)`$, and $`\|w_N\|_1=O(N^{-1/2})`$. Both estimates multiply $`\|Z_t\|^2=O_B(N^{-3})`$. The high windows vanish on $`Z_\ell`$.

The real/complex high-window estimate gives a fixed $`\mu=\gamma_{\mathbb C}(a')/2\lt 1`$ and

```math
s_N\le \mu\,\|H_{N,1}H_{N,2}Z\|^2+O_B(N^{-3-2/9}).
```

Indeed the positive/negative carrier split costs $`O_A(1/N)`$ times the squared high norm and the real-to-complex exterior map uses only that trace budget. [Real and complex Fourier windows](../toeplitz-sos-threshold-selection.md)

Set $`x=H_{N,1}^2Z,\ y=H_{N,2}^2 Z`$; $`\langle x,y\rangle=\|H_{N,1}H_{N,2}Z\|^2`$. Both vectors have norm $`O_B(N^{-3/2})`$. The term $`S_{N,1}x=v_N\otimes z_N^{\rm row}`$ has second high projection $`O_B(N^{-3/2-3/8})`$ by (8), and the transposed statement holds for $`S_{N,2}y`$. Thus deleting these packets in $`\langle x,y\rangle`$ costs $`O_B(N^{-3-3/8})`$, including the term with both projections. The remaining pairing is at most $`s_N`$ by symmetry and Cauchy–Schwarz. Absorb $`\mu s_N`$ to obtain $`s_N=O_B(N^{-3-2/9})`$. Equations (8) and $`\|(I-S_{N,1})x\|^2=s_N`$ now give $`\|H_{N,1}^2(Z-\psi\otimes d)\|=O_B(N^{-29/18})`$. Since $`H_N=1`$ past $`2N`$, this proves the first part of (3).

Enlarge the real Fourier space through $`N`$ by the single profile $`\psi`$, and restrict these $`O(N)`$ coefficient functions to $`I_a`$. The orthogonal coefficient projection has missed one-slot mass $`O_B(N^{-29/9})`$ by (3). At stationarity the normalized deficit under its exterior-square compression is at most a fixed constant times the missed mass, once it is small. The projection uses wedge dimension $`O(N^2)`$. This proves the rank estimate in (1). [Stationary compression inequality, equation (10b)](../endpoints/rank-rate.md#compression-on-the-original-band)

## Projection of the moving folds at the outer endpoints

Fix $`s_0=\pm a`$, put $`h=|s-s_0|`$, and set $`A_s(u,t)=Z(u,s+t-u)`$. The row derivative of $`CZ`$ is the integral of $`H'_s A_s+H_s A'_s`$. To justify it, use $`Z\in H^1`$, uniformly Lipschitz $`H`$, and the fact that at each such $`s`$ the transverse $`(t,u)`$-section of the walls has zero area. Terms differencing $`H`$ in $`H_s A'_s`$ or differencing $`A`$ in $`H'_s A_s`$ cost $`O_B(h)`$ in norm. For the differentiated input remainder in the second-slot version of (3), each dyadic frequency ring of size $`m`$ has differentiated squared mass $`O_B(m^{-11/9})`$. Translation through $`h`$ multiplies this by at most $`C\min(1,m^2h^2)`$, giving an $`L^2`$ norm $`O_B(h^{11/18})`$ after summation. The central cusp term from this second slot costs $`O_B(h)`$ after multiplication by $`H_{s_0}`$: the jump in $`\psi'`$ is at $`v=0`$, and on the swept interval $`|v|\le h`$ the numerator in (5) bounds $`|H_{s_0}|\le C_A|v|`$. Away from the swept interval the change in $`\psi'`$ is $`O(h)`$. The remaining multiplier of the scalar bound is $`d(u)\in L^2_u(G)`$.

For the wall term write $`L_h(t,u)=H'_s(t,u)-H'_{s_0}(t,u)`$. It is bounded, with $`\int|L_h|\le C_A h`$ and $`\int|L_h|^2\le C_A h`$. Every moving wall here has a nonzero transverse normal, so its crossed strip has area $`O(h)`$; away from these strips the pointwise change is $`O(h)`$. Replacing $`Z`$ in $`A_{s_0}`$ by $`Y=\Pi_K Z`$ costs $`O_B(K^{-1/2}\sqrt h)`$ since the dyadic Fourier sup tail is $`O_B(K^{-1/2})`$. The whole truncated vector row $`\int L_h(t,u)Y(u,s_0+t-u)\,du`$ has $`L^1_t(G)`$ norm $`O_B(h)`$. Consequently its $`P_J`$ part has $`L^2_t(G)`$ norm $`O_B(\sqrt J h)`$.

For the remaining part set $`k_{ij}(t)=\int L_h(t,u)e_i(u)e_j(s_0+t-u)\,du`$. Parseval in $`u`$ gives $`\sum_i\|k_{ij}\|_2^2\le C_A h`$ for every $`j`$. Test the projected row against any unit $`e\in E`$. Cauchy–Schwarz over the input frequency pairs and (4) bound the corresponding sum of $`\langle k_{ij},Q_J T_{ij}e\rangle`$ by $`C_B\sqrt{Kh}\,J^{-3/2}`$. The full wall cost divided by $`\sqrt h`$ is therefore at most

```math
C_B\big(K^{-1/2}+\sqrt K J^{-3/2}+\sqrt{Jh}\big).
```

Set $`K=J=\lfloor h^{-1/2}\rfloor`$; this gives a wall cost $`O_B(h^{3/4})`$. With the other derivative estimates and (6), $`\|U'(s)-U'(s_0)\|\le C_B h^{11/18}`$. The row and its derivative vanish at the old endpoint by continuity from the larger band. Integration proves the second part of (3).

The missed mass on both strips of width $`h`$ is $`O_B(h^{2p+1})`$ with $`p=29/18`$, so the same stationary projection bound yields $`1-\gamma(a-h)\le C_Bh^{38/9}`$. With the earlier sampling window $`N_0=\lceil D_0 n^{2/3}\rceil`$, uncropped margin $`c_B/n^2`$, and $`h=\rho n^{-9/19}+O(n^{-1})`$, the crop costs at most

```math
(C_B\rho^{38/9}+o(1))n^{-2}
       +O_B(n^{-5/6-47/38})=(C_B\rho^{38/9}+o(1))n^{-2}.
```

The second term is the mesh-row comparison $`O_B(N_0^{-5/4}+n^{-1})(h+N_0^{-1})^{p+1}`$. Choosing $`\rho\gt 0`$ small gives (2) with the earlier $`O_B(n^{4/3})`$ rank bound. The corrected sampling argument below retains that physical bandwidth and gives the stated $`O_B(n^{36/29})`$ rank.

## A cusp-preserving coefficient map and the signed grid test

Write $`l_j`$ for a real even smooth Fourier multiplier, between zero and one, equal to one through frequency $`j`$ and zero from $`2j`$ onwards. Let $`K=\lfloor n/40\rfloor`$, $`M=\lceil D n^{18/29}\rceil`$, with $`D`$ fixed. At large orders $`2M\lt K`$. Put

```math
b=l_K\psi,\quad v=(I-l_M)b,\quad d_M=\langle (I-l_M)b,b\rangle,\qquad
 L=l_M+vv^{\ast}/d_M,\quad R=I-L .
```

Cauchy–Schwarz for $`I-l_M`$ shows $`0\le L\le I`$. It fixes $`b`$ and every frequency through $`M`$, has rank at most $`4M+2`$, and has degree at most $`2K`$. The nonzero $`k^{-2}`$ leading coefficient of $`\widehat\psi(k)`$ gives $`d_M\asymp M^{-3}`$, by summing on $`2M\lt |k|\lt 4M`$ for the lower bound. In the first slot, $`R`$ kills the low frequencies of the corrected remainder and $`Rb=0`$. The part of $`\psi`$ above $`K`$ has squared norm $`O(K^{-3})`$. Hence

```math
q^2:=\|R_1 Z\|^2\le C_B(M^{-29/9}+K^{-3}).
```

Both $`L`$ and its tensor square are uniformly bounded on $`H^\sigma`$ for $`0\le\sigma\lt 3/2`$: the bounds for $`v`$ in $`H^\sigma,H^{-\sigma}`$ are $`C_\sigma M^{\sigma-3/2},C_\sigma M^{-\sigma-3/2}`$. The two-slot norm is equivalent to the sum of the two one-slot squared Sobolev norms after taking squares. Density of fixed trigonometric polynomials gives $`Y=L_1L_2Z\to Z`$ in all these spaces. In particular $`Y`$ is uniformly bounded pointwise, and $`\|Y-Z\|\le2q`$.

There is a quadratic bound on the lost continuous excess. With $`C=C_\zeta`$, stationarity gives $`\langle(I-C)Z,R_i Z\rangle=0`$ for each slot. Also $`\langle Z,R_1R_2Z\rangle=\langle R_1Z,R_2Z\rangle`$. To bound the energy pairing with $`R_1R_2Z`$, exchange the two original-to-new pairs by the Plücker relation. The two resulting forms act on $`(I\otimes R)Z`$ along fixed-difference fibers. The absolute kernel is bounded and each fiber has length at most the fixed circle length, so each integral is at most $`C_B q^2`$. The exchange holds on each simple wedge, and extends to all feasible densities by finite coefficient compression and the boundedness of the rearranged forms. Expanding $`Y=Z-R_1Z-R_2Z+R_1R_2Z`$ gives $`\langle(I-C)Y,Y\rangle=O_B(q^2)`$. Multiplication by the physical cutoff in the trace can only decrease this deficit. Write $`p=\langle CY,Y\rangle`$, $`\tau=\|\zeta^{\otimes2}Y\|^2`$. Feasibility on the wider band gives $`0\le\tau-p\le C_Bq^2`$.

Sample $`z_{ij}=n^{-1}\zeta(i/n)\zeta(j/n)Y(i/n,j/n)`$. Its degree is within the quadrature guard. Convergence in $`H^{21/40}`$ therefore lets the signed quadrature theorem act on this sequence, with the same coefficient $`c_B\ge\pi^2/12`$. The excess before removing rows is at least $`c_B n^{-2}-C_Bq^2+o(n^{-2})`$. First fix $`D`$ large enough to retain a positive fraction of $`c_B n^{-2}`$. [Signed quadrature theorem](../toeplitz-sos-threshold-selection.md)

Here are the estimates required to crop at the claimed radius with the smaller rank. Write $`s_i=i/n`$, $`g_s=(L_1Z)(s,\cdot)`$, $`h=a-b_n/n`$, $`p_0=29/18`$. For $`j=1,2`$,

```math
\frac1n\sum_{|s_i|\gt a-h}\|g_{s_i}\|^j
 \le C_B(h+M^{-1})^{jp_0+1}+O_{B,k}(M^{-k})
```

on the coefficient circle, for every fixed $`k`$. For $`l_M`$ this is the Schwartz convolution estimate applied to the endpoint row bound. The additional row is $`v(s)\int v(t)U(t)\,dt/d_M`$. Its coefficient is bounded, since $`\|v\|\|(I-P_M)_1Z\|=O(M^{-3})`$. At all discarded nodes the distance to zero is bounded below. There $`v=(l_K-l_M)\psi=O_k(M^{-k})`$ for every $`k`$. This follows either from the $`k^{-2}`$ Fourier expansion of the cutoff cusp with rapidly decaying remainder, or by localizing to the smooth part of $`\psi`$ and using Schwartz kernel decay on the separated supports.

For clarity, the row comparison on the grid gives

```math
n\sum_j\langle(C_n z)_{ij},z_{ij}\rangle
 =\langle U(s_i),g_{s_i}\rangle
    +O_B(M^{-5/4}+q+n^{-1})\|g_{s_i}\|.
```

Indeed truncation of the integration-slot kernel at degree $`\lfloor n/10\rfloor`$ costs $`O(n^{-1})`$; the remaining fiber product is integrated exactly since $`Y`$ has degree $`2K`$ in each slot. Replacing $`Y`$ by $`Z`$ in a continuous output row costs $`O(q)`$ in $`L^2`$, with bounded $`H^{5/4}`$ norm. Passing to its mesh norm adds $`O(n^{-5/4})`$. Pairing with the bandlimited second slot is exact on low output frequencies with the same high-frequency bound. Finally moving $`L`$ onto the old output row costs $`O(M^{-5/4})`$ by $`L P_M=P_M`$ and its uniform row $`H^{5/4}`$ bound. The row equation pairs the remaining term with $`g_{s_i}\in E`$. The original four-label exchange on cells with both slots removed bounds the overlap by a constant times removed squared mass. These are the row and overlap estimates of the [inward crop proof](../endpoints/rank-rate.md#moving-the-cut-inside-the-old-band), now with the new coefficient map.

Take $`b_n=\lfloor an-\rho n^{10/19}\rfloor`$, so $`h=\rho n^{-9/19}+O(n^{-1})`$ and $`M^{-1}=o(h)`$. The mass loss is at most $`(C_B\rho^{38/9}+o(1))n^{-2}`$. The remaining error is $`O((M^{-5/4}+q+n^{-1})(h+M^{-1})^{47/18})+O_k(M^{-k})=o(n^{-2})`$, because

```math
\frac{45}{58}+\frac{47}{38}=\frac{1109}{551}\gt 2 .
```

Choose $`\rho\gt 0`$ sufficiently small. The remaining trace tends to one and its normalized energy is at least $`1+\kappa_B n^{-2}`$ for all sufficiently large $`n`$. The rank is at most $`\binom{4M+2}{2}=O_B(n^{36/29})`$. The cutoff, sampling and coordinate deletion all act by real exterior squares, preserving positivity and every Plücker equation.

In particular the deterministic cap $`\lceil n^{36/29}\log(n+1)\rceil`$ selects $`a_-`$ unconditionally. Below $`a_-`$ all unrestricted tests eventually pass. For a positive-length unit level apply the inward test at $`a_-`$. For a singleton, every strictly larger radius admits a finite separating test at a slightly smaller ratio whose integer realizations have bounded rank at every sufficiently large order. Monotonicity in bandwidth gives the two threshold inequalities. On a nontrivial unit level, writing $`\theta=10/19`$, each fixed dyadic ray $`n=2^j m`$ further satisfies

```math
\limsup_{j\to\infty}\frac{s_{2n}-2s_n}{n^\theta}\ \ge\ (2-2^\theta)\rho .
```

Indeed $`a_- n-s_n=\sum_{i\ge0}2^{-i-1}(s_{2^{i+1}n}-2s_{2^in})`$ by the unrestricted limit. An eventual upper bound smaller than the displayed constant contradicts $`a_-n-s_n\ge\rho n^\theta`$ by summing the geometric series. An $`o(n^\theta)`$ upper bound on one dyadic ray would therefore force a singleton. No such estimate for the actual thresholds is established here.
