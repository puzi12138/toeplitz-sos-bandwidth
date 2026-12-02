# A 52-coefficient test for the real Toeplitz SOS threshold

**English** · [简体中文](corner-taylor.zh-CN.md) · [Rational interval](README.md)

Let $`\gamma(a)`$ be the least real continuum SOS multiplier, with coefficient one for the original Toeplitz Böttcher–Wenzel inequality. Put $`\Omega=2^{304}, H=2^{334}, \varepsilon=2^{-H/256}`$, and $`m=128\Omega H`$. On each of the two sign copies take the real polynomial profiles of degree less than $`m`$ on the depth interval $`[\varepsilon,H]`$ in $`L^2(t\,dt)`$. Then

```math
\gamma(U)\gt 1,\qquad U=1-\frac{\varepsilon}{2H}=1-2^{-(2^{326}+335)} .
```

The proof tests 52 Taylor coefficients of a putative positive Gram. The integer vector giving the contradiction belongs to this test matrix. The coefficient restriction itself has dimension $`2m`$. We use the corner Gram and realignment identities from the [fixed corner calculation](../threshold-location/selection-explicit-corner.md). Their finite-dimensional antecedents are the corner normal form of Zhu and Nie. [Zhu and Nie, Sections 2.2.1–2.2.2](https://arxiv.org/pdf/2610.08980)

## Bounds on the projected exponentials

The raw Toeplitz profiles in signed coordinate $`s`$ are $`2Hf(t)`$, with $`t=2H(1-|s|)`$, and the normalized coefficient is $`\sqrt{2Ht}\,f(t)`$. Thus the metric is $`\int t|f(t)|^2dt`$, and the three fiber integrations and the minimum-length factor cancel the four raw scaling factors. The chosen profiles are supported in the band of radius $`U`$.

Write $`p_z`$ for the weighted polynomial projection of $`f_z(t)=e^{-zt}`$ clipped to $`[\varepsilon,H]`$, extended by zero. For $`\Re z\ge1/128`$ its norm is at most 64. The discarded squared norm is bounded by $`\varepsilon^2/2+(64H+4096)e^{-H/64}\le 2\cdot2^{-H/128}`$. For $`|z|\le6\Omega`$ the first $`m`$ Taylor terms of the exponential have uniform error $`\le2\cdot 4^{-m}`$ on the interval, by $`6e\Omega H/m\lt 1/4`$ and the geometric tail. Hence $`\|p_z-f_z\|\le2^{-H/512}`$ in this region.

Assume a positive Gram exists and factor its averaged pure positive, pure negative, and mixed blocks as $`\Gamma_+,\Gamma_-,\Gamma_M`$. On real $`z`$ the four-label correction in the repeated mixed tensor vanishes. The fixed mixed deficit $`B`$ kills $`f_z\otimes f_z`$, and $`0\preceq B\preceq I`$. On the real base $`[1/128,1/128+4\Omega]`$ this gives $`\|\Gamma_M(p_z\otimes p_z)\|\le128\|p_z-f_z\|\le2^{-H/1024}`$. The remaining edges of the square of height $`4\Omega`$ have bound $`2^{13}`$ from the complexified bilinear bound. The harmonic barrier

```math
\sin\!\bigl(\pi(x-1/128)/(4\Omega)\bigr)\,
\sinh\!\bigl(\pi(4\Omega-y)/(4\Omega)\bigr)/\sinh\pi
```

is at least $`1/(2048\Omega)`$ for $`1/64\le x\le2^{12}`$, $`0\le y\le2\Omega`$. The sine factor is at least $`1/(256\Omega)`$ there and the remaining ratio exceeds $`1/8`$. The maximum principle and reflection give $`\|\Gamma_M(p_z\otimes p_z)\|\le2^{13-H/(2^{21}\Omega)}=2^{-499}\lt 1/\Omega`$ for both signs of $`y`$.

For $`w=p_z\wedge\bar p_z`$, the bilinear realignment identity is $`(M-B)[\bar p_z\otimes\bar p_z,p_z\otimes p_z]=-E_1[\bar w,w]`$ and the four-form vanishes on $`(\bar w,w)`$. Thus $`\|\Gamma_-(w)\|^2\le (D-K)[\bar w,w]+\|\Gamma_M(p_z\otimes p_z)\|^2`$. The full half-line value of the fixed pure term is at most $`1/(16x^2y^2)`$. In the strip $`1/64\le x\le2^{12}`$, $`\bigl||y|-\Omega\bigr|\le2^{12}`$, this is at most $`1024/\Omega^2`$. Projection costs at most $`20\cdot32^3\,2^{-H/512}\lt 1/\Omega^2`$. Hence $`\|\Gamma_-(w)\|\le64/\Omega`$.

## Independent disk arguments

Let $`Z(u)=(1+u)/(1-u)`$, $`c=1/64`$. For $`|u|\le1/2`$, $`\Re Z(u)\ge1/3`$ and $`|Z(u)|\le3`$. In the right half-plane the Cayley coordinate of $`Z(u)-c`$ relative to $`1-c`$ has modulus $`|u/(1-c+cu)|\le64/125=\beta`$. Given two such points $`x,y`$, their hyperbolic distance $`d`$ (curvature $`-1`$) has $`\rho=\tanh(d/4)\le\beta`$ by the triangle inequality. Choose an isometry $`F`$ of the unit disk onto the half-plane with $`F(\rho)=x,\ F(-\rho)=y`$. Map the first point to zero and rotate to obtain this isometry. Set $`R=63/64`$. For $`|t|\le R`$,

```math
\exp d(x,F(t))\le\frac{1+\beta}{1-\beta}\frac{1+R}{1-R}\lt 394,\qquad
|F(t)|\lt 3+3\cdot394\lt 2^{11}.
```

The latter bound follows from the Euclidean center $`(\Re x)\cosh D+i\Im x`$ and radius $`(\Re x)\sinh D`$ of the hyperbolic ball of radius $`D`$.

Use $`\Gamma_-(p_{c+F(t)-i\Omega}\wedge p_{c+\overline{F(-\bar t)}+i\Omega})`$ on the right half of this disk. On the diameter both parameters are conjugate, giving $`64/\Omega`$. On the arc both real parts are at least $`c`$, giving $`2\sqrt2\,32^2\lt 2^{12}`$. Mapping the half-disk to a quadrant gives diameter harmonic measure $`1-(4/\pi)\arctan(\rho/R)\gt 3/8`$ at $`\rho`$. Indeed $`\rho/R\le4096/7875\lt 8124/15379\lt \tan(5\pi/32)`$, by $`\tan(\pi/8)\gt 414/1000,\ \tan(\pi/32)\gt 3/32`$ and tangent addition. The two-constants bound, including the direct diameter estimate at $`\rho=0`$, gives for all independent $`|u|,|v|\le1/2`$

```math
\|\Gamma_-(p_{Z(u)-i\Omega}\wedge p_{Z(v)+i\Omega})\|
\lt 2^{12}(2^{-6}/\Omega)^{3/8}.
```

## The polarized kernel and its coefficient matrix

Write $`A(u)=p_{Z(u)-i\Omega}`$, $`B_1(u)=p_{Z(u)+i\Omega}`$. Let $`V(u,v)`$ be the direct sum of the two features $`\Gamma_\pm(A(u)\wedge B_1(v))/\sqrt2`$ and the mixed feature $`\Gamma_M(A(u)\otimes B_1(v))`$. The holomorphic bilinear pairing $`\overline{V(\bar s,\bar t)}\cdot V(u,v)`$ uses slots $`(P_1,P_2,P_3,P_4)=(B_1(s),A(t),A(u),B_1(v))`$. In the average of the two pure features the correction $`E_0`$ cancels its middle-slot transpose in the mixed realignment. The resulting fixed expression is $`D+B+\mathbf R(D-K)`$ and the residual is

```math
-\Gamma_-(P_1\wedge P_3)\cdot\Gamma_-(P_2\wedge P_4).
```

Both pairings involve opposite carriers, so the residual has modulus below $`2^{24}(2^{-6}/\Omega)^{3/4}=2^{-208.5}`$. On the four independent circles of radius $`1/2`$ the fixed four-slot expression has projection error $`\lt 128\,2^{-H/512}`$, using profile norms at most $`3/2`$ and three fixed form bounds of $`1,1,5`$. The same-carrier term $`-2\Delta^{-2}`$ in the full half-line formula has modulus at most $`2\Omega^{-4}`$, since each of its two denominator factors has modulus at least $`\Omega`$. The total unnormalized error is less than $`2^{-208}`$.

Normalize $`V(u,v)`$ by the multiplier $`4/((1-u)^2(1-v)^2)`$. Its polarized pairing amplifies the error by at most $`2^{12}`$. The identity $`Z(s)+Z(u)=2(1-su)/((1-s)(1-u))`$ gives the remaining rational kernel

```math
\frac{2}{(1-su)^2(1-tv)^2}+\frac{1}{(1-st)^2(1-uv)^2}
-\frac{1}{(1-su)(1-tv)(1-st)(1-uv)} .
```

In each side take the Taylor monomials $`s^it^{i-1}`$ and $`u^jv^{j-1}`$, $`1\le i,j\le52`$. They have angular frequency one when the second argument on each side is the conjugate of the first. The three terms respectively contribute $`2i(i+1)\mathbf 1_{i=j}`$, zero, and $`-\min(i,j)`$. For the last count the exponent of $`tv`$ can be any integer from 0 through $`\min(i-1,j-1)`$, and the other exponents are then forced.

The true matrix is the Hermitian Gram of the Taylor coefficient vectors of the normalized feature, so it is positive semidefinite. By Cauchy's inequality its error from the integer matrix $`M_{ij}=2i(i+1)\mathbf 1_{i=j}-\min(i,j)`$ has entries bounded by $`2^{-196}2^{2i-1}2^{2j-1}`$. The integer vector $`w`$ in the accompanying verifier satisfies

```math
w^\top Mw=-160853,\qquad
\left(\sum_i|w_i|2^{2i-1}\right)^2\lt 2^{213}.
```

Thus the true quadratic value is less than $`-160853+131072\lt 0`$, a contradiction. The SOS Gram image on this finite coefficient space is closed, giving $`\gamma(U)\gt 1`$. [Exact integer certificate](../../code/rational-bracket/verify_corner_jet.py)

The order 52 is sharp for these consecutive first-angular-mode tests of the fixed kernel. With $`K_{ij}=\min(i,j)`$ and $`D_{ii}=2i(i+1)`$, $`D-K`$ and $`K^{-1}-D^{-1}`$ have the same inertia by congruence and inversion of positive matrices. The latter is tridiagonal with off-diagonals $`-1`$ and the inverse-minimum-kernel diagonal $`2,\ldots,2,1`$ before subtracting $`D^{-1}`$. The verifier checks the exact pivots at every size up through 52. This sharpness concerns the specified test family.
