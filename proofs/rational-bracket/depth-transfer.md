# A rational interval for the limiting Toeplitz SOS bandwidth

**English** · [简体中文](depth-transfer.zh-CN.md) · [Interval overview](README.md) · [PDF](../../pdf/toeplitz-rational-band.pdf)

Let $`b_{\rm SOS}(n)`$ be the largest half-bandwidth $`b`$ for which

```math
F_{n,b}(X,Y)
=2\bigl(\|X\|_F^2\|Y\|_F^2-\langle X,Y\rangle_F^2\bigr)
-\|XY-YX\|_F^2
```

is a sum of squares of real polynomials in the diagonal coefficients of real $`n\times n`$ Toeplitz matrices $`X,Y`$. Here the allowed labels are $`-b,\ldots,b`$. Write $`a_-=\lim_{n\to\infty}b_{\rm SOS}(n)/n`$ and let $`\gamma`$ be the continuum SOS multiplier defined below. We prove

```math
\gamma(127/128)\le\frac{9999}{10000},
\qquad
\frac{127}{128}\lt a_-\lt 1 .
```

A Plücker transfer with fractions depending on both gap and depth proves the multiplier bound. The mixed-block verification covers the entire depth domain by 129,032 triangles. Using the verified row margin to dilate this certificate gives the stricter rational interval

```math
0.99218841\lt a_-\lt 1,\qquad 1-0.99218841=0.00781159.
```

The same data also give an explicit finite-order result at the original ratio $`127/128`$ for every $`n\ge 10^{12}`$.

A separate test of 52 Taylor coefficients sharpens the right endpoint. [Corner upper bound](corner-taylor.md)

## The continuum multiplier and the transfer

For $`0\lt a\lt 1`$ let $`V_a=L^2([-a,a];\mathbb R)`$. Extend its coefficient functions by zero. Define $`T(x)`$ on $`L^2(0,1)`$ by the kernel $`x(u-v)/\sqrt{1-|u-v|}`$ on $`|u-v|\le a`$. Then $`\|T(x)\|_{\rm HS}=\|x\|_2`$. The multiplier $`\gamma(a)`$ is the least $`\lambda`$ for which

```math
\lambda\|x\wedge y\|^2-\tfrac12\|[T(x),T(y)]\|_{\rm HS}^2
```

is a real polynomial sum of squares on every finite-dimensional real coefficient subspace. Use the unit exterior norm, so $`\|x\wedge y\|^2=\|x\|_2^2\|y\|_2^2-\langle x,y\rangle^2`$. At finite order the shifts of Frobenius norm one give the same convention, with the original coefficient $`\lambda=1`$. The established continuum and threshold theorems give continuity of $`\gamma`$ and identify $`a_-=\sup\{a:\gamma(a)\lt 1\}\in(0,1)`$. In particular, $`\gamma(127/128)\lt 1`$ implies the strict lower endpoint. [Continuum multiplier](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-sos-bandwidth-limit.md) · [Threshold theorem](../toeplitz-sos-threshold-selection.md)

Put $`c=1-a`$. For each sign, label the offsets by their depths $`p=1-|\text{offset}|`$ in $`[c,1]`$. Let $`W_{p,q}`$ be the mixed wedge, with the positive label first, and orient each pure wedge $`A_{p,r}`$ and $`B_{q,t}`$ by increasing depth. These coordinates have ordinary $`L^2`$ exterior norms on the mixed rectangle and on the respective pure triangles. The natural operator of half the squared commutator norm has zero entries on the pure wedges. On each fixed signed depth difference it has mixed kernel

```math
\frac{\min(p,q,r,t,1-p,1-q,1-r,1-t)}{\sqrt{pqrt}},
\qquad p-q=r-t .
```

To see its normalization, take positive and negative magnitudes $`\xi,\eta\gt 0`$ with output offset $`\xi-\eta`$. At a physical output point $`(u,v)`$ on this fiber the two product indicators are $`\mathbf 1_{[0,1]}(u-\xi)`$ and $`\mathbf 1_{[0,1]}(u+\eta)`$. Their difference is supported on the two ends of the allowed $`u`$ segment, with opposite signs and common length $`\min(\xi,\eta,1-\xi,1-\eta)`$. For fixed output offset these end intervals are nested. The pairing of two such differences is twice the shorter common length. The coefficient $`1/2`$ in the commutator term cancels this factor of two. For same-sign magnitudes the two indicators agree. Integration along a fixed offset uses one input depth and has unit Jacobian in these coordinates.

For $`g\gt 0`$ use

```math
W_{p,q}W_{p+g,q+g}
=W_{p,q+g}W_{p+g,q}+A_{p,p+g}B_{q,q+g}.
```

Retain the fraction $`f(g,m)=\min(1,m^2/D(g)^2)`$ of the original term, where $`m=\max(p,q)`$, and transfer the fraction $`1-f(g,m)`$. Set $`f=0`$ when $`D(g)=\infty`$. Each fixed-gap term in the original mixed quadratic form has two orientations. The two receiving mixed entries and the two pure off-diagonal blocks give exactly the corresponding factor of two. Re-pairing preserves the four-depth minimum and denominator. The change of variables for the receiving mixed pair has Jacobian one. Thus the resulting mixed operator is the sum of two entrywise nonnegative symmetric kernels, with coefficients $`f`$ on fixed differences and $`1-f`$ on fixed sums. The pure part has zero diagonal blocks and the transferred kernel on the two cross blocks at each common gap $`g`$. The integrated Plücker identity first holds on wedges of bounded profiles. Boundedness from the Schur estimates below extends the identity by density.

For $`c=1/128`$, the profile $`D(g)`$ has 29 steps. Its starts, in units of $`1/256`$, are the integers from $`0`$ through $`16`$ followed by the even integers from $`18`$ through $`40`$. The matching cutoff depths in the same units are

```math
\begin{gathered}
13,19,25,32,39,47,54,62,69,77,85,93,101,109,117,124,132,
\\ 148,165,181,198,217,239,265,299,347,428,612,\infty .
\end{gathered}
```

Each step extends to the next start, with the final step unbounded. [Transfer profile](../../code/rational-bracket/depth127/profile-127-128-coarse.json)

## Pure-block Schur bound

At a common gap $`g`$ the pure cross kernel on $`[c,1-g]`$ is

```math
K_g(p,q)
=\frac{\min(p,q,1-g-p,1-g-q)}
{\sqrt{p(p+g)q(q+g)}}
\left(1-\frac{\max(p,q)^2}{D(g)^2}\right)_+ .
```

On a step of the profile, increasing $`g`$ shrinks the interval, decreases the numerator and increases the denominator. After zero extension, compare the Rayleigh quotients on absolute values of the test functions. The supremum of the norms on a step is bounded by the norm at its left endpoint. The operator on the two pure wedge spaces is a direct integral of blocks with off-diagonal entries $`K_g,K_g^*`$, so its norm is bounded by $`\sup_g\|K_g\|`$.

Take $`N=16384`$. At a left endpoint $`g=q_0/N`$ put $`C=Nc=128`$ and $`E=N-q_0`$. For the depth cell $`[i/N,(i+1)/N)`$ with $`C\le i\lt E`$ put $`T_i=\min(i+1,E-i)`$ and $`u_i=i(i+q_0)`$. These control the folded length from above by $`T_i/N`$ and the squared normalization from below by $`u_i/N^2`$. With $`L=2^{14}`$ define

```math
\beta_i=\left\lceil L\frac{((ND(g))^2-i^2)_+}{(ND(g))^2}\right\rceil ,
```

using $`\beta_i=L`$ at $`D(g)=\infty`$. The transfer fraction on a pair of cells is at most $`\beta_{\max(i,j)}/L`$. After including the cell measure $`1/N`$, the constant kernel that bounds $`K_g`$ has the operator matrix

```math
M_{ij}=\frac{\min(T_i,T_j)\beta_{\max(i,j)}}{L\sqrt{u_i u_j}}
```

on the orthonormal cell indicators. Its nonnegative entries give an operator norm bound for $`K_g`$. Rows with $`\beta_i=0`$ vanish since $`\beta`$ is nonincreasing.

For integers $`w_i\gt 0`$ on the active rows set $`v_i=w_i/\sqrt{u_i}`$. Use $`w_i=0`$ on the zero rows. Set $`R=2^{20}`$ and $`x_i=\lceil Rw_i/u_i\rceil`$. The exact row inequality at cap $`\kappa=255/256`$ is

```math
\sum_j\min(T_i,T_j)\beta_{\max(i,j)}x_j\le RL\kappa w_i
\quad(C\le i\lt E).
```

This implies $`Mv\le\kappa v`$ on the active set. The weighted Schur inequality for a symmetric kernel with nonnegative entries then gives $`\|M\|\le\kappa`$. Split the sum at $`j=i`$ and use $`T_j\ge T_i`$ exactly on $`T_i-1\le j\le E-T_i`$. Prefix sums of $`x_j`$, $`T_jx_j`$, $`\beta_jx_j`$ and $`T_j\beta_jx_j`$ evaluate all row inequalities.

The verifier starts the active weights at $`2^{23}`$. If a test fails, it divides each left side by $`RL`$, rounds upward and rescales by the largest resulting value to return positive integers at most $`2^{23}`$ on the active rows. It tests at most 22 vectors at each gap start. The final row comparison establishes the certificate. The integer bounds also control intermediate prefixes. Since $`T_i\le 2i`$, $`u_i\ge i^2`$ and $`\sum_{i=C}^{N-1}1/i\le1+\log 256\lt 7`$, the sum of $`T_ix_i`$ is less than $`2^{47}`$. Adding the transfer factor keeps each corresponding prefix below $`2^{61}`$, and the prefix corrections below $`2^{63}`$. The weight rescaling before division is bounded by $`2^{51}`$. In the ceiling defining $`\beta_i`$ the numerator is at most $`2^{52}`$ since $`ND(g)\le32N`$ for finite cutoff. The supplied verifier uses Python integers. Exact checks at all 29 left endpoints give $`\sup_g\|K_g\|\le255/256`$. [Pure-block verifier](../../code/rational-bracket/depth127/verify_pure.py)

## Mixed Schur rows

By the symmetry interchanging signs put $`s=p+q`$ and $`d=|p-q|`$. Write $`F(s)=\min(s,2-s)`$ and $`b(s)=\min(s-2c,2-s)`$. The closed domain is the triangle $`0\le d\le b(s)`$. Use the Schur weight $`\sqrt{pq}\,z(s,d)`$ with a real bilinear spline $`z`$ on the rectangular grid of spacing $`1/128`$ in $`[0,2]\times[0,1]`$. The supplied integer table uses index order $`[d][s]`$. We require $`z\gt 0`$ on the physical triangle. The table includes extrapolated nodes outside that triangle, and entries there may have either sign. [Mixed Schur weights](../../code/rational-bracket/depth127/weights-127-128.json)

The weighted row quotient of the mixed kernel is $`(A+B)/((s^2-d^2)z(s,d))`$, where

```math
\begin{aligned}
A(s,d)={}&\int_{d+2c}^{2-d}
\bigl(\min(F(s),F(t))-d\bigr)
f\left(\frac{|s-t|}{2},\frac{\min(s,t)+d}{2}\right)z(t,d)\,dt,
\\ B(s,d)={}&\sum_{\eta=\pm1}\int_0^{b(s)}
\bigl(F(s)-\max(d,e)\bigr)
\left[1-f\left(\frac{|d-\eta e|}{2},
\frac{s+\eta\min(d,e)}{2}\right)\right]z(s,e)\,de .
\end{aligned}
```

For $`A`$ the partner depths are $`(t+d)/2,(t-d)/2`$. The larger starting depth is $`(\min(s,t)+d)/2`$. For $`B`$, write the signed partner difference as $`\eta e`$ and recover the two starting depths by taking the smaller depth in each original sign. The larger of these two minima is $`(s+\eta\min(d,e))/2`$. The length and the measure in either formula each contribute $`1/2`$, canceled by the factor in $`pq=(s^2-d^2)/4`$ after applying the Schur weight. Both integrals have nonnegative weights and kernels on the physical domain once $`z\gt 0`$ there.

At $`\lambda=9999/10000`$ define the residual

```math
P(s,d)=\lambda(s^2-d^2)z(s,d)-A(s,d)-B(s,d).
```

To control $`P`$ between samples, split the square lattice of spacing $`1/256`$ into triangles. On the square with lower-left indices $`(i,j)`$ use the rising diagonal when $`i+j`$ is even and the falling diagonal when $`i+j`$ is odd. Retain the closed triangles inside the physical domain.

In $`A`$, besides the integration endpoints and the weight grid, all breakpoints in $`t`$ are among $`F(s),2-F(s),s,s\pm 2G_j,2D_j-d`$, where $`G_j`$ are the starts and $`D_j\lt \infty`$ range over the finite cutoffs. A branch constant in $`t`$ can switch on $`s+d=2D_j`$. In the $`\eta=1`$ part of $`B`$ the breakpoints in $`e`$ are $`d,d\pm2G_j,2D_j-s`$. In the $`\eta=-1`$ part they are $`d,2G_j-d,s-2D_j`$. Include the endpoints and the weight grid in both lists, and the row-only switches $`s\pm d=2D_j`$. The switches of $`F(s)`$ and $`b(s)`$ at $`s=1,1+c`$ are grid lines.

All these breakpoints are constants in $`(1/128)\mathbb Z`$ plus one of $`0,\pm s,\pm d`$ on each side of the switches. Their order can change only at $`s,d\in(1/256)\mathbb Z`$ or $`s\pm d\in(1/128)\mathbb Z`$. These lines are edges of the chosen triangles, including the oblique physical boundaries $`s-d=2c`$ and $`s+d=2`$. On each integration piece the integrand is a polynomial of total degree at most five in the integration variable and $`(s,d)`$. Indeed the length has degree at most one, the transfer fraction at most two and the bilinear weight at most two. Integrating between affine endpoints gives degree at most six in $`(s,d)`$. The metric term has degree at most four. Since every moving gap jump affects a finite set of integration points at a fixed row, dominated convergence extends each polynomial to its closed triangle. This covers exactly $`2\cdot254^2=129032`$ triangles, as the domain has area $`(127/128)^2`$ and each triangle has area $`1/(2\cdot256^2)`$.

## Exact signs on the triangles

At a triangle's vertices $`v_1,v_2,v_3`$ use the 28 points $`(i v_1+j v_2+k v_3)/6`$ with $`i+j+k=6`$ and nonnegative integer indices. Evaluation at these points determines each polynomial of total degree at most six. For example, for a polynomial vanishing at all nodes, first restrict to one side and divide by its line equation. Then restrict the remaining polynomial to the next parallel line and continue through the seven layers of the lattice. The corresponding Bernstein basis is $`6!\lambda_1^i\lambda_2^j\lambda_3^k/(i!j!k!)`$ in barycentric coordinates $`\lambda_1,\lambda_2,\lambda_3`$. Its functions are nonnegative and sum to one. Consequently strict positivity of every Bernstein coefficient gives strict positivity on the closed triangle. The verifier uses the inverse of the rational evaluation matrix multiplied by $`600`$ to clear denominators.

The sample coordinates and all the integration breakpoints at those coordinates have denominator dividing $`1536=256\cdot6`$. With $`Q_f=1536`$ and $`h=Q_f/128=12`$, exact integration on a fixed coordinate line reduces to four moments of the piecewise linear weight. On each shape segment, write the length times the transfer coefficient as $`\sum_{\ell=0}^3 c_\ell x^\ell/B_0`$ with integer $`c_\ell`$ and $`B_0\gt 0`$. The evaluator uses exact rational primitives of $`x^\ell z(x,y)`$ at fine coordinates $`x=X/Q_f`$ and coarse outer vertices $`y`$. It stores each primitive multiplied by an integer scale $`S`$ and rounded down using true signed floor, including at negative values. A difference of two stored entries differs from the scaled exact moment by at most one. Interpolating in $`y`$ uses integer weights $`h-r,r`$ with sum $`h`$, followed by division by $`h`$. Thus the corresponding numerator formed from the stored moments has absolute error at most $`h\sum_\ell |c_\ell|`$ before division by $`hSB_0`$. This enclosure holds with signed spline data. For the fixed-point table one can use $`S=\lfloor(2^{63}-1)/(16h\max(1,\max|w|))\rfloor`$, where $`\max|w|`$ is the largest absolute nodal value. The primitive integral of $`x^\ell`$ on the interval of length two is less than seven for the powers used here. This keeps the table and interpolation within the checked signed integer range. Accumulated and scaled row comparisons use arbitrary-precision integers. [Mixed row evaluator](../../code/rational-bracket/depth127/ExactMixedRows.cs)

The row evaluator first gives outward integer bounds for $`64Q_f^2(A+B)`$. Together with the exact bilinear samples these give outward bounds for $`2^{20}P`$ at the sample points. When applying an integer row of the inverse evaluation matrix, use a lower sample bound for each positive coefficient and an upper sample bound for each negative coefficient. This gives a lower bound on the Bernstein coefficient. The same rational transform tests the coefficients of $`z`$ using its exact bilinear samples. The full run verifies strictly positive coefficients for $`z`$ on all 129032 triangles. The smallest outward lower bound on the coefficients of $`P`$ is $`10420266960/629145600\gt 0`$ for the supplied integer table. These two inequalities prove that $`z`$ is an admissible Schur weight and the mixed operator has norm at most $`9999/10000`$. [Triangle verifier](../../code/rational-bracket/depth127/verify_triangles.py)

For a symmetric nonnegative kernel, the bound by its weighted rows follows by applying

```math
2|u(x)u(y)|\le
\frac{v(y)}{v(x)}|u(x)|^2+\frac{v(x)}{v(y)}|u(y)|^2
```

and using symmetry. The mixed cap and the pure cap $`255/256\lt 9999/10000`$ bound the whole transferred commutator Gram from above. Subtract this representative from $`\lambda I`$ on the exterior square and compress to each finite real coefficient space. The resulting positive semidefinite matrix gives a real polynomial sum of squares by Gram factorization. Continuity gives $`a_-\gt 127/128`$. Multiplier convergence also gives $`b_{\rm SOS}(n)\ge\lfloor127n/128\rfloor`$ for all sufficiently large $`n`$. The upper endpoint $`1`$ is strict by the prior non-SOS bound. [Strict upper bound](../threshold-location/selection-explicit-corner.md)

## Dilation of the certificate

Fix $`a=127/128`$, $`c=1/128`$, and write $`\mu=10420266960/629145600`$ for the certified lower bound on the raw residual $`P`$.

### The common norm bound

Every closed cell $`[i/128,(i+1)/128]\times[j/128,(j+1)/128]`$ that meets the physical triangle already meets it on its lower edge because the inequalities $`d\le s-2c`$ and $`d\le2-s`$ become weaker as $`d`$ decreases. Equivalently,

```math
\max(i,j+2)\le \min(i+1,256-j).
```

On the physical part of each such cell,

```math
0\lt (s^2-d^2)z(s,d)
 \le \frac{(i+1)^2-j^2}{128^2}\,
 \max(w_{j,i},w_{j,i+1},w_{j+1,i},w_{j+1,i+1}),
```

where the $`w`$'s are the grid values. The second factor bounds $`z`$ by bilinear interpolation with nonnegative coefficients adding to one. The maximum of these rational bounds over 16,511 cells is $`Q=59844097137/1024`$, attained at $`(i,j)=(70,5)`$.

The Bernstein basis is a partition of unity, so the residual is at least $`\mu`$ at each point. Thus the mixed weighted row bound is at most $`9999/10000-\mu/Q`$. Both the pure and mixed norms are bounded by

```math
\beta=\max\left(\frac{255}{256},\frac{9999}{10000}-\frac{\mu}{Q}\right)
=\frac{6382730215169747}{6383370361280000}.
```

### Transport to a wider band

Let $`a\lt r\lt 1`$, $`t=r/a`$, and $`\alpha=1-1/t`$. Assume $`0\lt \alpha\lt \min(c,1/4)`$. Dilation of the signed offsets by $`t`$ sends each depth $`x`$ to $`t(x-\alpha)`$ and its complement to $`t(1-x)`$. The sign, ordering, and the equalities of depths' sums, differences and gaps are preserved. Transport the transfer fractions by taking their old values at the four inverse images. The Plücker identity gives a representative of the new commutator form with these fractions.

The coefficient-space isometry sends $`v(\xi)`$ to $`t^{-1/2}v(\xi/t)`$. On pairs it induces the $`t^{-1}`$ factor, which cancels with the inverse isometry. Conjugating each kernel into the old depth coordinates leaves a factor $`t`$ from the one-dimensional fibre measure. The length factor contributes another $`t`$ and the product of the four depth square roots contributes $`t^2`$. The resulting kernel ratio on each unzeroed entry is

```math
\frac{\min(m-\alpha,1-M)}{\min(m,1-M)}
\left[\prod_{i=1}^4 h(x_i)\right]^{1/2},
\qquad h(x)=\frac{x}{x-\alpha},
```

where $`m=\min_i x_i`$ and $`M=\max_i x_i`$. A zero entry remains zero. The four depths arise from $`\{p,q,p+g,q+g\}`$, so the two middle depths sum to $`m+M`$. Since $`(\log h)''=1/(x-\alpha)^2-1/x^2\gt 0`$, their combined $`h`$-product is at most $`h(m)h(M)`$.

For $`M\le1-m`$, the ratio is at most $`h(M)\le h(c)`$. For $`1-m\lt M\lt 1-m+\alpha`$, it is at most $`m h(M)/(1-M)`$. Here $`M\ge1/2`$. This expression increases with $`M`$, since its logarithmic derivative is

```math
\frac{1}{1-M}-\frac{\alpha}{M(M-\alpha)}
=\frac{M^2-\alpha}{(1-M)M(M-\alpha)}\gt 0.
```

For $`M\ge1-m+\alpha`$, the ratio is bounded by $`h(m)h(M)`$, which decreases in $`M`$. Thus if $`m\le(1+\alpha)/2`$, the latter two ranges are both bounded by

```math
h(m)h(1-m+\alpha)=1+\frac{\alpha}{(m-\alpha)(1-m)}
\le 1+\frac{\alpha}{a(c-\alpha)}.
```

The denominator in the middle expression is increasing up to $`m=(1+\alpha)/2`$. If $`m\gt (1+\alpha)/2`$, the bound $`h(m)^2`$ decreases in $`m`$ and at $`m=(1+\alpha)/2`$ equals the preceding envelope. Therefore the displayed uniform bound also holds in this range.

The old and new kernels have nonnegative entries, with the same fibre and block structure after the isometry. Taking absolute values in each quadratic form and using the old common norm bound yields

```math
\gamma(r)\le\beta\left(1+\frac{\alpha}{a(c-\alpha)}\right).
```

The right-hand side is below one exactly when

```math
r\lt \frac{a(a+\beta c)}{a^2+\beta(1-a^2)}
=\frac{103767987294411677869}{104584976761953405485}.
```

At $`r=99218827/100000000`$, the parameter $`\alpha`$ meets the stated hypothesis and the multiplier bound is

```math
\frac{16085502508805437684565219}{16085505168383970889152000}\lt 1.
```

Continuity of $`\gamma`$ gives $`r\lt a_-`$, and the previously established corner obstruction gives $`a_-\lt 1`$.

Run the standard-library verifier with the certified integer weight file as its positional argument. It recomputes the cell maximum and the exact rational comparisons using the residual bound from the full triangle verification. [Exact rational verifier](../../code/rational-bracket/depth127/verify_dilation.py)

### Normalizing each Bernstein coefficient

On each triangle write $`M=(s^2-d^2)z`$ and $`P=(9999/10000)M-A-B`$ in the same degree-six Bernstein basis. If $`\underline P_i`$ is the verified lower bound on coefficient $`i`$ and $`M_i`$ is its exact metric coefficient, any $`\delta\ge0`$ satisfying $`\underline P_i\ge\delta M_i`$ for every coefficient gives $`P\ge\delta M`$ on the entire domain. The exact $`M_i`$ are obtained by applying the same inverse evaluation matrix to the values of $`M`$ at the 28 nodes.

An independent full run found all $`28\cdot129032=3612896`$ metric coefficients positive. By integer cross multiplication it found $`\min_i\underline P_i/M_i=2968061191/160186779234560`$. The resulting common norm bound and dilation cutoff are

```math
\beta_{\ast}=\frac{9999}{10000}-\frac{2968061191}{160186779234560}
=\frac{20020974061930693}{20023347404320000},
\qquad
\frac{a(a+\beta_{\ast}c)}{a^2+\beta_{\ast}(1-a^2)}
=\frac{325499233990142478011}{328061918670069606715}.
```

Here $`\beta_{\ast}\gt 255/256`$ includes the pure blocks. At $`r=0.99218841`$ the dilation gives the strict multiplier bound $`50456075830603144451127463/50456086297339151153504000\lt 1`$. This proves the stated open interval of width $`0.00781159`$. [Coefficientwise verifier](../../code/rational-bracket/depth127/VerifyNormalizedTriangles.cs)

## A finite-order bound

Let $`\gamma_{n,b}`$ be the least $`\lambda`$ for which

```math
\lambda\bigl(\|X\|_F^2\|Y\|_F^2-\langle X,Y\rangle_F^2\bigr)
-\tfrac12\|XY-YX\|_F^2
```

is a real polynomial sum of squares on real $`n`$-by-$`n`$ Toeplitz matrices of half-bandwidth at most $`b`$. If $`n\ge 10^{12}`$ and $`b\le\lfloor127n/128\rfloor`$, then

```math
\gamma_{n,b}\le 9999/10000 .
```

In particular the original coefficient $`\lambda=1`$ gives a sum of squares throughout this finite-order range. The proof uses the same transfer profile and weight table as the continuous certificate, together with its positive row residual on the full triangle.

### Exact discrete kernel

Use the Frobenius-orthonormal shift basis. The zero shift commutes with every shift, so all wedge coordinates containing the zero shift belong to a zero block of the commutator Gram. For a nonzero label $`i`$ let $`p=1-|i|/n`$ be its depth. Put $`c=1/128`$ and $`h=1/n`$. All allowed nonzero depths are on $`h\mathbb Z\cap[c,1)`$.

To compute the mixed kernel, take shift magnitudes $`i,j\gt 0`$. The output diagonal of their commutator has offset $`i-j`$. The row index on that diagonal ranges over the integer interval $`[L,R]`$ with $`L=\max(1,1+i-j)`$ and $`R=\min(n,n+i-j)`$. The two product indicators there are $`\mathbf 1_{u\ge L+\min(i,j)}`$ and $`\mathbf 1_{u\le R-\min(i,j)}`$. Their difference has opposite signs at the two ends, with common length $`\min(i,j,n-i,n-j)`$. For two pairs on the same output diagonal the signed end intervals are nested. Their inner product is therefore twice the smaller length. The factor $`1/2`$ in the squared commutator cancels the two. After shift normalization each natural mixed entry, between depths $`(p,q)`$ and $`(u,v)`$ on $`p-q=u-v`$, is exactly

```math
h\,\frac{\ell(p,q,u,v)}{\sqrt{pquv}},
\qquad
\ell(p,q,u,v)=\min(p,q,u,v,1-p,1-q,1-u,1-v).
```

Same-sign shifts commute.

Apply the four-label identity from the continuous certificate to each non-diagonal entry, with $`g`$ and both starting depths measured in units of $`1/n`$. The resulting difference, sum and pure cross-block entries are the corresponding continuous fiber kernels multiplied by $`h`$. At $`g=0`$ assign the fractions $`f(0,\max(p,q))`$ and $`1-f(0,\max(p,q))`$ of the diagonal entry to the difference and sum blocks. Their sum is the same diagonal entry. This convention supplies an actual summand at the lattice point where the two depths coincide with the source depths. Pure wedges have $`g\gt 0`$.

### Mixed rows and the lattice error

Let $`z`$ be the bilinear spline from the integer table, with mesh $`1/H`$, $`H=128`$, and put $`W=1012824566`$. The largest absolute nodal value is $`W`$, as found by an integer scan of the table. Thus $`|z|\le W`$ on its whole rectangle. Its positivity on the physical triangle and the global lower residual

```math
(9999/10000)(s^2-d^2)z(s,d)-A(s,d)-B(s,d)
\ \ge\ \mu=\frac{10420266960}{629145600}\gt 16
```

follow from the continuous certificate. [Integer weights](../../code/rational-bracket/depth127/weights-127-128.json)

Use the finite Schur weight $`\sqrt{pq}\,z(p+q,|p-q|)`$. Fix its source depths $`(p,q)`$, write $`s=p+q`$ and $`d=|p-q|`$, and let $`u`$ be the first partner depth. On the difference fiber take $`v=u-p+q`$, $`m=\max(\min(p,u),\min(q,v))`$ and use the factor $`f(|u-p|,m)`$. On the sum fiber take $`v=s-u`$, the same formula for $`m`$, and the factor $`1-f(|u-p|,m)`$. In either case let $`\phi(u)`$ be the product of the factor, $`\ell(p,q,u,v)`$ and $`z(u+v,|u-v|)`$. Extend $`\phi`$ by zero outside the closed interval where $`u,v\in[c,1]`$. The two functions $`\phi_D`$ and $`\phi_S`$ are nonnegative. The continuum numerator $`A+B`$ is $`4(\int\phi_D+\int\phi_S)`$ because $`pq=(s^2-d^2)/4`$. The finite numerator with denominator $`(s^2-d^2)z(s,d)`$ is at most $`4h\sum_{k\in\mathbb Z}(\phi_D(kh)+\phi_S(kh))`$. In fact the admissible partner depths in the finite row form a subset of this lattice count.

The folded length is bounded by $`1/2`$ and is $`1`$-Lipschitz in $`u`$ on the fiber. The restriction of $`z`$ to either fiber is $`4HW`$-Lipschitz, since at most one spline coordinate varies and its speed is at most two. Within a gap step, the retention factor and its complement are $`2/c`$-Lipschitz in $`u`$. Indeed the starting-depth maximum is $`1`$-Lipschitz and the clipped function $`m\mapsto \min(1,m^2/D^2)`$ has derivative bounded by $`2/c`$ on $`m\ge c`$. The product has Lipschitz constant at most $`W(1+1/c+2H)`$ within the step, and the total interval length is at most one. The gap $`|u-p|`$ meets each positive gap threshold at most twice. Each jump contributes at most $`W/2`$, and the two endpoints of the zero extension together contribute at most $`W`$. This gives

```math
\mathrm{Var}(\phi_D),\mathrm{Var}(\phi_S)
\ \le\ W(2+1/c+2H+29)=415W .
```

At an interior gap threshold the prescribed value belongs to one of the two limiting branches. If an endpoint is a gap threshold, include its difference from the one-sided interior limit in the jump count and its difference from zero in the endpoint contribution. If the allowed interval is a singleton, two endpoint contributions of at most $`W/2`$ suffice.

For a compactly supported function $`\phi`$ of bounded variation,

```math
\left|h\sum_{k\in\mathbb Z}\phi(kh)-\int_{\mathbb R}\phi\right|
\le h\mathrm{Var}(\phi).
```

This follows by comparing each lattice value with each point of its length-$`h`$ interval and summing the variations over the intervals. Consequently the total increase in the unnormalized finite mixed numerator is at most

```math
8(415W)/n=3362577559120/n\lt 4
\qquad(n\ge10^{12}).
```

The residual $`\mu\gt 16`$ absorbs this error. The finite mixed rows therefore obey the cap $`9999/10000`$.

### Pure blocks

For any finite-order pure gap $`g\gt 0`$ use the continuum pure envelope at the left endpoint $`g_0\le g`$ of the same transfer step. The entrywise comparison holds for all admissible partner depths by monotonicity in $`g`$. Every admissible starting depth is strictly below $`1-g`$, because the upper depth in a pure wedge is a nonzero shift label of depth at most $`(n-1)/n`$. Therefore it lies in one of the pure envelope's half-open cells up to $`1-g_0`$, including when $`g=g_0`$.

Let $`N=16384`$. Each half-open cell of length $`1/N`$ contains at most $`\lceil n/N\rceil`$ points on the lattice of spacing $`1/n`$. The continuum envelope matrix $`M`$ includes cell measure $`1/N`$. Its entries multiplied by $`N/n`$ bound the discrete entries between individual depths in the corresponding cells. Assign to each lattice point the Schur weight of its cell. Summing over partner cells and applying the verified pure rows gives the cap

```math
\frac{N\lceil n/N\rceil}{n}\,\frac{255}{256}
\ \le\ (1+16384/n)\frac{255}{256}
\ \lt \ \frac{9999}{10000}\qquad(n\ge10^{12}).
```

Cells of zero weight have zero kernel rows and columns and can be omitted. The same bound applies to the two pure cross blocks. Together with the mixed estimate and the zero-label block, this yields the stated finite-order multiplier by real Gram factorization.

## Reproducing the integer checks

In the certificate directory, run the following in PowerShell with Python assertions enabled. The pure verifier uses Python's standard library. The mixed verifier also uses the Windows .NET Framework C# compiler. The complete mixed run uses the full domain with no strip restriction.

~~~powershell
$p = 'profile-127-128-coarse.json'
$w = 'weights-127-128.json'
python -B verify_pure.py $p
python -B verify_triangles.py $p $w --normalized
python -B verify_dilation.py $w
~~~

The pure verifier reports its 29 accepted gap endpoints and the cap $`255/256`$. The mixed verifier reports the cumulative triangle count and the smallest outward lower Bernstein bound after each strip. Completion requires all 129032 triangles, strictly positive lower bounds for $`P`$, and strictly positive coefficients for $`z`$ on all triangles.
