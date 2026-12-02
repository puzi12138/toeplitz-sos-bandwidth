# A strict explicit upper bound for the continuum SOS threshold

**English** · [简体中文](selection-explicit-corner.zh-CN.md) · [Threshold bounds](toeplitz-threshold-location.md)

Let $`\gamma(a)`$ be the least multiplier of the squared exterior norm giving an SOS on every finite-dimensional real subspace of the Toeplitz coefficient space of half-bandwidth ratio $`a`$. The coefficient of the squared commutator norm is $`1/2`$. Let

```math
\Omega=2^{8192},\qquad H=2^{25}\Omega,\qquad \varepsilon=2^{-H},\qquad
a=1-\frac{\varepsilon}{2H}.
```

Then $`\gamma(a)\gt 1`$, so the limit $`a_-`$ of the maximal SOS half-bandwidth ratios satisfies $`a_-\lt a`$. One explicit finite restriction consists of the real polynomial profiles of degree less than $`m=128\Omega H`$ on $`[\varepsilon,H]`$, with one copy on each side. A 128-node Gram test on projected exponential profiles and dimension-independent continuation bounds establishes this restriction. The finite real coefficient dimension is $`2m=2^{16417}`$. The 128 nodes determine the final test matrix.

The general-Gram symmetrization, realignment and complex test follow the strategy of Zhu and Nie for full-width Toeplitz matrices. Here the cutoff in physical depth, the finite polynomial restriction and the 128 test parameters are specified directly for the continuous band. [Zhu and Nie, Lemma 2.4 and Appendices B–C](https://arxiv.org/abs/2610.08980v3)

## Corner Gram and positivity consequences

Work with two copies of the real depth space $`\mathcal H=L^2(I,t\,dt)`$, $`I=[\varepsilon,H]`$. Use $`1/2\le |s|\le a`$ on each signed side and extend by zero elsewhere. Put $`t=2H(1-|s|)`$ and $`\omega(s)=1-|s|`$. The raw kernel profile is $`k(s)=2Hf(t)`$. The coefficient in $`L^2(ds)`$ is $`x(s)=\sqrt{\omega(s)}k(s)=\sqrt{2Ht}\,f(t)`$. On each sign interval,

```math
\int |x(s)|^2\,ds=\int_I t|f(t)|^2\,dt.
```

The same change of variables preserves the mixed commutator objective. For the latter, the three raw integration variables and the length kernel give $`(2H)^{-4}`$, canceled by the four coefficients. Here the length kernel is the minimum of the four depths because every signed magnitude is at least $`1/2`$. Thus it suffices to test this raw corner problem at coefficient one.

We identify a raw pure wedge with its alternating determinant on increasingly ordered depth pairs. Its squared exterior norm is the integral of the squared determinant over this triangle with the two depth weights. The exterior square is the direct sum of two pure wedge spaces and a mixed tensor space. Orient the first pure wedge by increasing depths and reverse the second orientation. With the mixed wedge having the first copy first, the four-label relation has the form

```math
u_{ac}v_{bd}+w_{ab}w_{cd}-w_{ad}w_{cb}=0 .
```

The old mixed Gram couples $`w_{ab},w_{cd}`$ on $`a-b=c-d`$ with kernel $`\min(a,b,c,d)`$. Apply the relation to $`a\lt c,\ b\lt d`$ and then add the transposed terms. This gives the baseline Gram with equal pure diagonal blocks $`D=I`$, pure cross block $`K`$, and mixed block $`B=I-U`$. The coordinate description of $`K`$ is a kernel $`\min(x,y)`$ on each positive common gap $`j`$ between pure coordinates $`(x,x+j)`$ and $`(y,y+j)`$. The operator $`U`$ is the mixed kernel $`\min(x,s-x,y,s-y)`$ on fixed depth sums $`s`$. The measures in both cases are the ordinary integrals in $`j,x,y`$ or $`s,x,y`$. The description by Plücker transfer applies first to bounded profiles and extends by the estimates below.

All three blocks may also be defined on the full positive half-line and compressed to $`I`$. On a pure gap, after normalization by the depth weights, the absolute kernel of $`K`$ is at most $`1/\max(x,y)`$. Its Schur integral against $`y^{-1/2}`$ is $`4x^{-1/2}`$, giving $`\|K\|\le4`$. The same estimate holds for the original mixed commutator kernel, using the smaller depth on each signed gap. On a mixed sum $`s`$, let $`w(x)=\sqrt{x(s-x)}`$. The normalized kernel of $`U`$ against this weight integrates to $`w(x)`$, since the raw row integral is $`x(s-x)`$. Also $`U\succeq0`$ because the kernel on that fiber is the minimum of two nonnegative numbers and can be written as an integral of the product of their interval indicators. Consequently $`0\preceq B\preceq I`$, including on the full half-line. There $`B(f_z\otimes f_z)=0`$ for $`f_z(t)=e^{-zt}`$, $`\Re z\gt 0`$, since the raw tensor depends only on the sum and attains the row identity.

Suppose the restriction to polynomial profiles of degree less than $`m`$ is SOS at coefficient one. The quartic vanishes when either coefficient vector is zero and when they are equal. Thus each summand in an SOS is bilinear and alternating, so the SOS gives a positive Gram on the exterior square. In a basis of polynomial profiles the Gram relations are exactly the four-label identities, by separating the repeated indices and the multidegrees of the four distinct indices. Averaging over a sign change on one copy and the exchange of the copies yields pure blocks

```math
P_\pm=D+E_0\pm (K+E_1)\succeq0,\qquad M=B+\mathbf R E_1\succeq0 .
```

The form $`E_0`$ is alternating in its four slots. The realignment on bilinear forms is

```math
(\mathbf R E)[x\otimes y,z\otimes w]=E[x\wedge z,y\wedge w].
```

The sign change kills terms with one or three labels on either side. The exchange of copies makes the two same-side corrections identical and the cross correction symmetric. The stated realignment then follows by the four-label relation.

Factor these positive forms as Gram maps $`\Gamma_\pm,\Gamma_M`$. For real pure decomposable vectors, the sum of the two squared factor norms is $`2\|p\wedge q\|^2`$, since $`E_0`$ vanishes on decomposable wedges. For a real mixed decomposable vector $`p\otimes q`$, the $`M`$-pairing is the value of the corner form on the two opposite-side coefficients, at most $`\|p\|^2\|q\|^2`$. Splitting a complex vector into two real vectors shows that on the complexified spaces

```math
\|\Gamma_\pm(p\wedge q)\|\le 2\sqrt2\,\|p\|\,\|q\|,
\qquad
\|\Gamma_M(p\otimes q)\|\le 2\,\|p\|\,\|q\|.
```

All real bilinear identities extend by complexification. Write $`p_z`$ for the weighted orthogonal projection of $`\mathbf 1_I f_z`$ to the polynomial space, treated as zero outside $`I`$. This map is holomorphic in $`z`$ and commutes with complex conjugation.

## The fixed kernel and its strict negative direction

For this paragraph use the full depth half-line, and put $`f_z(t)=e^{-zt}`$ for $`\Re z\gt 0`$. For four exponents $`\alpha_1,\alpha_2,\alpha_3,\alpha_4`$, write

```math
A=(\alpha_1+\alpha_3)(\alpha_2+\alpha_4),\quad
C=(\alpha_1+\alpha_2)(\alpha_3+\alpha_4),\quad
\Delta=(\alpha_1+\alpha_4)(\alpha_2+\alpha_3).
```

Take the four-slot bilinear evaluations of $`D,B,K`$ on the corresponding pure wedges or mixed products. Direct integration gives

```math
D=A^{-2}-\Delta^{-2},\qquad
B=A^{-2}-(A\Delta)^{-1},\qquad
K=\frac{(\alpha_1-\alpha_2)(\alpha_3-\alpha_4)}{AC\Delta}.
```

Indeed the metric uses $`\int t e^{-z t}\,dt=z^{-2}`$. For $`U`$ use the integral of the indicator that all four depths exceed the common threshold $`m`$. Subtracting $`m`$ from the four labels on their common-sum fiber gives $`1/\sum_i\alpha_i`$ from $`m`$, times the integral of the product of the two exponential convolutions. Writing each convolution as the quotient of a difference of exponentials gives

```math
\frac{1}{(\alpha_1-\alpha_2)(\alpha_3-\alpha_4)\sum_i\alpha_i}
\left(\frac1{\alpha_2+\alpha_4}-\frac1{\alpha_2+\alpha_3}
-\frac1{\alpha_1+\alpha_4}+\frac1{\alpha_1+\alpha_3}\right)
=\frac1{A\Delta}.
```

Coincident arguments follow by continuity. For $`K`$, the two smaller depths at fixed pure gap give $`1/(C\sum_i\alpha_i)`$ after the same minimum-kernel integration. The gap then integrates the product of the two differences of exponentials, giving the displayed $`K`$. Realignment exchanges the middle two arguments of $`D`$ and $`K`$. It follows that

```math
L_\infty=D+B+\mathbf R(D-K)
=2A^{-2}+C^{-2}-(AC)^{-1}-2\Delta^{-2}.
```

In the putative positive Gram, take test features $`p_\ell\wedge\bar p_\ell`$ in the $`P_+`$ and $`P_-`$ sectors with factors $`1/\sqrt2`$, and $`p_\ell\otimes\bar p_\ell`$ in the mixed sector. Here $`p_\ell=p_{z_\ell}`$, with $`z_\ell=r_\ell+i(\beta_\ell-\Omega)`$, and $`r_\ell\in\{1,6\}`$, $`\beta_\ell=\pm 2j`$, $`1\le j\le32`$. The Hermitian test matrix must be positive semidefinite. Its entries have the form $`L_I-\mathcal R`$, where $`L_I`$ is the fixed kernel $`D+B+\mathbf R(D-K)`$ on the projected profiles, and

```math
\mathcal R_{\ell h}=\|\Gamma_-(\bar p_\ell\wedge p_h)\|^2.
```

For this identity, the two pure diagonal pairings average to $`D+E_0`$. The realignment of the alternating four-form cancels the pure $`E_0`$ pairing. Indeed permuting the middle two slots negates a four-form. The remaining realigned correction comes from $`E_0-E_1=P_--(D-K)`$. On the two mixed feature vectors, $`(\mathbf RP_-)[\bar p_\ell\otimes p_\ell,p_h\otimes\bar p_h]`$ pairs a pure wedge with its conjugate, giving the displayed norm.

## The 128-node integer test

For the fixed test, $`A_0=(r_\ell+r_h)^2+(\beta_\ell-\beta_h)^2`$, $`C_0=4r_\ell r_h`$, and $`\Delta=(r_\ell+r_h)^2+(\beta_\ell+\beta_h-2\Omega)^2\ge\Omega^2`$. Define the rational matrix $`L_*=2A_0^{-2}+C_0^{-2}-(A_0 C_0)^{-1}`$ entrywise. Assign the signed coefficient $`d_{r,\pm2j}=\pm q_{rj}`$, with $`q_{1j}=j(33-j)`$ and $`q_{6j}=10j(33-j)`$. Then $`\|d\|_1=131648`$ and $`d^*L_*d\lt -16000`$. Here is an exact finite integer check. The $`C_0^{-2}`$ term cancels by the signed sum in each family. On the four sign choices, put $`A_p=(r+s)^2+4(j-k)^2`$, $`A_m=(r+s)^2+4(j+k)^2`$. With $`C=4rs`$ the contribution is

```math
\frac{2q_{rj}q_{sk}(A_m-A_p)[\,2C(A_m+A_p)-A_pA_m\,]}
{C A_p^2 A_m^2}.
```

The [integer verifier](../../code/verify_toeplitz_corner_nodes.py) sums the floor of each contribution multiplied by $`2^{40}`$. The error in recovering the exact total is less than $`4096/2^{40}`$.

In particular $`d^*L_*d\lt -2^{-21}\|d\|_1^2`$.

## Clipping and polynomial projection

For $`\Re z\ge 1/4`$, the weighted norm of $`f_z`$ is at most $`2`$, and its part discarded by clipping has squared norm at most

```math
\frac{\varepsilon^2}{2}+(2H+4)e^{-H/2}
\le 2^{-H/4}+2^{-2H}.
```

The last inequality uses $`2H+4\lt e^{H/4}`$, which holds for $`H\ge128`$, and $`e\gt 2`$. In particular the discarded norm is at most $`2^{-H/16}/16`$ for our $`H`$. All the rectangles used below have $`|z|\le6\Omega`$ in the coefficient exponent. To bound projection error, use the polynomial given by the first $`m`$ Taylor terms of $`e^{-zt}`$. On $`I`$, $`|zt|\le6\Omega H`$, and the first omitted term is bounded by $`(6e\Omega H/m)^m\le 4^{-m}`$, using $`m!\ge(m/e)^m`$. The ratios of subsequent terms are at most $`6/128`$, so the uniform error is at most $`2\cdot4^{-m}`$, and the weighted $`L^2(I)`$ error is at most $`2H\,4^{-m}\le2^{-H}`$. The orthogonal projection is the best approximation. It follows that $`\|f_z-p_z\|\le 2^{-H/16}/8`$ in all of the rectangles where a clipping estimate is used, and $`\|p_z\|\le\|f_z\|`$ on the whole half-plane. For real $`z`$ on the base of the first rectangle, the mixed Gram value on the projected repeated tensor equals its fixed $`B`$-value. The full repeated tensor is in the kernel of $`B`$, and its difference from the projected tensor has norm at most $`4\|f_z-p_z\|`$. As $`0\preceq B\preceq I`$, we get

```math
\|\Gamma_M(p_z\otimes p_z)\|\le 2^{-H/16}.
```

## From repeated parameters to conjugate pairs

The same vector-valued function of $`z`$ is holomorphic on $`\Re z\gt 0`$. It is bounded by $`8`$ on $`\Re z\ge1/4`$ by the complexified bilinear bound. On the rectangle based on $`[1/4,1/4+4\Omega]`$ of height $`4\Omega`$, the harmonic function

```math
\sin\!\left(\frac{\pi(x-1/4)}{4\Omega}\right)
\frac{\sinh(\pi(4\Omega-y)/(4\Omega))}{\sinh\pi}
```

is zero on the other three edges and at most one on the base. It is at least $`1/(64\Omega)`$ if $`1/2\le x\le2^{22}`$ and $`0\le y\le2\Omega`$. Use $`\sin u\ge2u/\pi`$ on $`[0,\pi/2]`$ and $`\sinh(\pi/2)/\sinh\pi=1/(2\cosh(\pi/2))\gt 1/8`$. Applying the maximum principle to each scalar pairing of the Gram-valued function, or the subharmonic function given by its log norm, gives

```math
\|\Gamma_M(p_z\otimes p_z)\|
\le8\,2^{-H/(1024\Omega)}=8\,2^{-32768}\le\frac1{2\Omega}
\qquad(1/2\le\Re z\le2^{22},\ |\Im z|\le2\Omega).
```

The lower rectangle gives the same bound on $`\Im z\lt 0`$. The comparison works on the real edge because the scalar bound there is uniform over the unit ball of the Gram space.

For $`\Re z\ge1/2`$, the full exponential norm is at most one. Each fixed four-slot $`D,B,\mathbf R(D-K)`$ changes under clipping and projection by at most its norm/product bound times four coefficient errors. In particular the $`L`$ difference is bounded by $`28\cdot 2^{-H/16}`$, and the difference of the pure $`D-K`$ pairing by $`20\cdot2^{-H/16}`$. This uses the established bounds $`1,1,5`$ for $`D,B,D-K`$, and the exact formula for realignment on separable tests. In the conjugate case $`p_z\wedge\bar p_z`$, the full $`D-K`$ pairing equals

```math
\frac{\Delta-A}{A\Delta^2}
\le\frac1{16 x^2 y^2},
\qquad x=\Re z,\quad y=\Im z,\quad A=4x^2,\quad\Delta=4|z|^2.
```

For a real symmetric bilinear form $`S`$ extended complex bilinearly, put $`h_S(u,v)=S[\bar u,v]`$. With $`U=p_z\wedge\bar p_z`$ and $`v=p_z\otimes p_z`$, we have $`\bar U=-U`$ and $`h_{E_0}(U,U)=0`$ by alternation. Hence

```math
h_{M-B}(v,v)=E_1[U,U]=-h_{E_1}(U,U),
\qquad
h_{P_-}(U,U)=h_{D-K}(U,U)+h_M(v,v)-h_B(v,v).
```

Positivity of $`B`$, the $`M`$-bound and the fixed clipping error therefore give

```math
\|\Gamma_-(p_z\wedge\bar p_z)\|\le 2/\Omega
\qquad(1/2\le x\le2^{22},\ \bigl||y|-\Omega\bigr|\le2^{22}).
```

Indeed the full fixed contribution is at most $`\Omega^{-2}`$, the clipping contribution is at most $`\Omega^{-2}/4`$, and the repeated-node bound costs at most $`\Omega^{-2}/4`$.

## Continuation to all pairs of nodes

For any two nodes put $`u=r_\ell-1/2+i\beta_\ell`$, $`v=r_h-1/2+i\beta_h`$. For hyperbolic distance $`d`$ of curvature $`-1`$ in the right half-plane,

```math
L=e^{d(u,v)/2}=\frac{|u+\bar v|+|u-v|}{2\sqrt{\Re u\,\Re v}}\lt 260,
\qquad \rho=\frac{L-1}{L+1}\lt \frac{259}{261}.
```

Indeed the two moduli are bounded by $`\sqrt{11^2+128^2}`$ and $`\sqrt{5^2+128^2}`$, and the denominator is at least one. For distinct points there is a biholomorphism $`F`$ from the unit disk to the right half-plane with $`F(\rho)=u`$ and $`F(-\rho)=v`$. To construct it, put $`\psi(w)=(w-u)/(w+\bar u)`$. Compose $`\tau\mapsto(\rho-\tau)/(1-\rho\tau)`$ with the rotation to the argument of $`\psi(v)`$ and then with $`\psi^{-1}`$. This works since $`|\psi(v)|=2\rho/(1+\rho^2)`$. For a repeated point we already have the conjugate-pair bound.

Write $`R=511/512`$. By invariance and the triangle inequality for hyperbolic distance, for $`|\tau|\le R`$ we have

```math
e^{d(u,F(\tau))}\le \frac{1+\rho}{1-\rho}\frac{1+R}{1-R}\lt 260\cdot 1024 .
```

The half-plane ball of radius $`D`$ about $`u`$ has Euclidean center $`\Re u\cosh D+i\Im u`$ and radius $`\Re u\sinh D`$, by completing the square in $`|\psi(w)|\le\tanh(D/2)`$. Thus $`|F(\tau)|\le|\Im u|+\Re u\,e^{d(u,F(\tau))}\lt 64+(11/2)260\cdot1024\lt 2^{21}`$.

On the right half-disk $`\Re\tau\gt 0`$, $`|\tau|\lt R`$ use the holomorphic function

```math
G(\tau)=\Gamma_-\!\left(
p_{1/2+F(\tau)-i\Omega}\wedge
p_{1/2+\overline{F(-\bar\tau)}+i\Omega}\right).
```

On the arc both exponents have real part at least $`1/2`$, so $`\|G\|\le4`$. On the diameter $`-\bar\tau=\tau`$. The two exponents are conjugates, and the bound on $`|F|`$ places them in the previously proved range. Therefore $`\|G\|\le 2/\Omega`$ on the diameter. The map $`(1+i\tau/R)/(1-i\tau/R)`$ sends the half-disk to the first quadrant, its diameter to the positive real axis and its arc to the positive imaginary axis. The harmonic measure of the diameter at $`\rho`$ satisfies

```math
\omega=1-\frac4\pi\arctan(\rho/R)
\ge\frac2\pi(1-\rho/R)\gt \frac{R-\rho}{2}\gt \frac1{512}.
```

Integrate $`(1+t^2)^{-1}\ge1/2`$ from $`\rho/R`$ to $`1`$ for the first inequality, and use $`R-259/261=763/133632\gt 1/256`$ for the last. The two-constants theorem applied to scalar pairings now gives

```math
\|\Gamma_-(p_\ell\wedge\bar p_h)\|=\|G(\rho)\|\le4(2\Omega)^{-\omega}
\lt 4(2\Omega)^{-1/512}\lt 2^{-14}.
```

The conjugate wedge has the same norm after the real Gram factor, so $`|\mathcal R_{\ell h}|\lt 2^{-28}`$.

The difference between $`L_I`$ and $`L_*`$ is entrywise bounded by $`2\Omega^{-4}+28\cdot2^{-H/16}\lt 2^{-28}`$. Consequently, the supposedly positive Gram test on $`d`$ is at most

```math
d^*L_*d+2^{-27}\|d\|_1^2\lt 0 .
```

This contradiction proves the strict non-SOS assertion on the specified $`2m`$-dimensional real coefficient restriction. Closedness of the finite-dimensional SOS cone gives a strictly larger least multiplier there. Therefore $`\gamma(a)\gt 1`$, and the threshold conclusion follows from continuity of $`\gamma`$.
