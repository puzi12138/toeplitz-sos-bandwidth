# A normalized finite corner gap from the 52-coefficient test

**English** · [简体中文](seed.zh-CN.md) · [Translation theorem](README.md) · [Rational witness](rational.md) · [Worst-case window length](window.md) · [Exact arithmetic check](verify.py)

Set

```math
\Omega=2^{304},\qquad d=2^{-2^{321}},\qquad m=2^{644}.
```

On two signed copies of the first $`m`$ integer Hankel antidiagonals, with the original Frobenius coefficient metric, the least real SOS multiplier is strictly larger than $`1+d`$. The same lower bound holds for the full continuous Toeplitz multiplier $`\Gamma`$. Applying the common translation of an optimal finite dual gives

```math
a_-\le a_+\lt 1-2^{-(2^{320}+1300)}.
```

The actual continuous multiplier at the displayed upper ratio exceeds $`1+d/6`$. [Translation and upper-tail estimates](README.md)

For a real profile $`a=(a_j)_{0\le j\lt m}`$, the physical Hankel block has entries $`a_{i+k}`$ with $`a_j=0`$ outside the indicated range. The matrices in the seed have two such off-diagonal blocks and zero diagonal blocks. The multiplier is the least $`\lambda`$ for which

```math
\lambda(\|X\|_{\rm HS}^2\|Y\|_{\rm HS}^2-\langle X,Y\rangle_{\rm HS}^2)
-\tfrac12\|XY-YX\|_{\rm HS}^2
```

is a real polynomial sum of squares on this space. Finite-dimensional Gram duality therefore yields a positive trace-one Plücker dual of energy strictly exceeding $`1+d`$. The comparison with the former upper bound $`1-2^{-(2^{326}+335)}`$ concerns the exponent of its distance from one.

## The fixed finite coefficient space

Work on the raw depth half-line with real profile Hilbert space $`H=L^2((0,\infty),t\,dt)`$. Let $`s=64\Omega`$, and let $`P_m`$ project onto

```math
e_j^s(t)=\frac{2s}{\sqrt{j+1}}e^{-st}L_j^{(1)}(2st),
\qquad 0\le j\lt m.
```

These are the common unitary depth dilation of the ordinary normalized associated Laguerre profiles. On both signed sides, the ordinary profiles have physical Hankel matrices equal to the first $`m`$ normalized integer antidiagonals in the same orthonormal physical Laguerre basis, with zero on its complement. Indeed $`L_j^{(1)}=\sum_{k=0}^jL_k`$, and the convolution of the $`i`$-th and $`k`$-th physical Laguerre functions is the difference of functions $`i+k`$ and $`i+k+1`$. The dilation sends a raw profile $`g(t)`$ to $`2s\,g(2st)`$ and conjugates its Hankel operator by the physical unitary dilation. It preserves the Hilbert–Schmidt metric and all matrix products. This identifies the restricted continuum problem exactly with the finite seed, including its multiplier. [Finite Laguerre identity](../full-width/README.md)

Write $`f_z(t)=e^{-zt}`$, $`x=\Re z\gt 0`$, $`p_z=P_m f_z`$. The associated Laguerre generating function, or integration of its polynomial expansion against $`t e^{-(z+s)t}`$, gives the coefficient

```math
\langle e_j^s,f_z\rangle =
2s\sqrt{j+1}\frac{(z-s)^j}{(z+s)^{j+2}}.
```

Consequently, with $`q=|(z-s)/(z+s)|^2`$,

```math
\|(I-P_m)f_z\|^2
=\|f_z\|^2[1+m(1-q)]q^m,\qquad \|f_z\|=\frac1{2x}.
```

Here the factor in square brackets comes from the tail of
$`(1-q)^2\sum_{j\ge0}(j+1)q^j=1`$. Put $`a_0=2^{-10}`$. Whenever $`x\ge a_0`$ and $`|z|\le33\Omega`$, the inequalities $`|z+s|\le2s`$ and

```math
1-q=\frac{4sx}{|z+s|^2}\ge\frac{a_0}{s}=2^{-320}
```

give $`m(1-q)\ge 2^{324}`$. For $`v\ge4`$, $`\sqrt{1+v}\,e^{-v/2}\le e^{-v/4}`$. Thus throughout this region

```math
\|p_z-f_z\|\le512 e^{-2^{322}}\lt d,\qquad \|p_z\|\le\|f_z\|.
```

The projection commutes with conjugation, and the vector-valued function $`z\mapsto p_z`$ is holomorphic in the open right half-plane.

## The first continuation at an increased multiplier

Suppose the finite restriction has a positive Gram at $`\lambda=1+d`$. In the orientation of the corner calculation, its symmetric Gram factors have the form

```math
P_\pm=\lambda D+E_0\pm(K+E_1),\qquad M=B+dI+\mathbf{R} E_1 .
```

The pure blocks use increasing depth order on the positive sign and the reverse order on the negative sign. The mixed orientation puts the positive sign first. Here $`E_0`$ is a four-form and $`\mathbf{R}`$ exchanges the middle two slots. The exterior metric is $`D`$. On equal pure gaps $`g\gt 0`$, $`K`$ has raw kernel $`\min(x,y)`$ for the pairs $`(x,x+g),(y,y+g)`$. On a fixed sum $`s`$, $`U`$ has raw kernel $`\min(x,s-x,y,s-y)`$ for ordinary integration in $`x,y`$. The row integral of this kernel is $`x(s-x)`$, so the full transferred mixed deficit $`B=I-U`$ satisfies $`0\preceq B\preceq I`$ and $`B(f_z\otimes f_z)=0`$. Write $`\Gamma_\pm,\Gamma_M`$ for real Gram factors. On complex decomposable tensors their norms are bounded by $`2\sqrt{2\lambda}\|p\|\|q\|`$ for pure wedges and $`2\sqrt\lambda\|p\|\|q\|`$ for mixed products. These follow from the real simple tests and the two real parts of each input. [Gram identities and factors](../threshold-location/selection-explicit-corner.md)

Consider $`G(z)=\Gamma_M(p_z\otimes p_z)`$. For every real $`x`$ with $`a_0\le x\le a_0+32\Omega`$, the four-label correction vanishes on the repeated tensor. Since $`\|p_x\|,\|f_x\|\le512`$,

```math
\|G(x)\|\le\|p_x\otimes p_x-f_x\otimes f_x\|
+\sqrt d\,\|p_x\|^2
\le 1024d+2^{18}\sqrt d \lt 2^{20}\sqrt d .
```

On the entire right upper quarter-disk about $`a_0`$ of radius $`R=32\Omega`$, we have $`\|G(z)\|\le 2\sqrt\lambda\,512^2\lt 2^{20}`$. Write $`\sigma=x-a_0`$ and $`y=\Im z\gt 0`$. The harmonic lower barrier for the real edge is

```math
h(z)=\frac2\pi\arctan(\sigma/y)-\frac{\sigma}{R}.
```

It vanishes on the vertical edge and is at most one on the real edge. On the circular arc, its first term is $`(2/\pi)\arcsin(\sigma/R)\le \sigma/R`$, by convexity of the inverse sine. At the vertex the Gram vector itself is continuous and satisfies the real bound. Applying the two-constants estimate to scalar pairings, followed by conjugation for the lower half-plane, gives

```math
\|G(z)\|\le 2^{20} d^{h(z)/2}.
```

We need this only for $`1/64\le x\le 2^{12}`$ and $`\bigl||y|-\Omega\bigr|\le2^{12}`$. For $`y\gt 0`$ in this range, $`y\le17\Omega/16`$ and $`0\lt \sigma/y\lt 1/4`$. On $`[0,1/4]`$ the derivative of $`\arctan`$ is at least $`16/17`$. Together with $`2/\pi\gt 3/5`$, this shows

```math
h(z)\ge \left(\frac{768}{1445}-\frac1{32}\right)\frac{\sigma}{\Omega}
\gt \frac{\sigma}{2\Omega}
\ge\frac{15}{2048\Omega}\gt \frac1{144\Omega}.
```

Thus $`\|G(z)\|\le 2^{20-2^{320}/(144\Omega)}\lt  1/\Omega`$ throughout the two carrier strips. They are inside the projection region and the appropriate quarter-disks.

## The second continuation and the integer contradiction

For $`w=p_z\wedge\bar p_z,\ v=p_z\otimes p_z`$, use the complex bilinear extension of each real form, so $`Q[\bar w,w]`$ is its Hermitian diagonal value. The realignment identity gives

```math
\|\Gamma_-(w)\|^2
= (D-K)[\bar w,w]+\|G(z)\|^2-B[\bar v,v]
+d(\|w\|^2-\|v\|^2).
```

The last term is nonpositive because the squared exterior norm of two vectors is at most the product of their squared norms. The fixed pure term for the full exponentials is at most $`1/(16x^2y^2)\le1024/\Omega^2`$ on the two strips. Its change under projection is at most $`20\cdot32^3 d\lt \Omega^{-2}`$, by four-slot telescoping and $`\|D-K\|\le5`$. It follows that $`\|\Gamma_-(w)\|\lt 64/\Omega`$.

Put $`Z(u)=(1+u)/(1-u)`$, $`c_0=1/64`$, and take independent $`|u|,|v|\le1/2`$. The points $`x_1=Z(u)-c_0,\ x_2=\overline{Z(v)}-c_0`$ are in the right half-plane. Their disk coordinates based at $`1-c_0`$ have modulus at most $`\beta=64/125`$, by $`|u/(1-c_0+c_0u)|\le64/125`$. By the hyperbolic triangle inequality there is a disk-to-half-plane isometry $`F`$ with $`F(\rho)=x_1,F(-\rho)=x_2`$, where $`\rho=\tanh(d(x_1,x_2)/4)\le\beta`$. Use the direct conjugate bound if $`\rho=0`$. For $`R_0=63/64`$ and $`|t|\le R_0`$, one has

```math
e^{d(x_1,F(t))}\le\frac{1+\beta}{1-\beta}\frac{1+R_0}{1-R_0}\lt 394.
```

The Euclidean center and radius of a half-plane hyperbolic ball of radius $`r`$ about $`x_1`$ are $`(\Re x_1)\cosh r+i\Im x_1`$ and $`(\Re x_1)\sinh r`$. Since $`|x_1|\lt 4`$, this gives $`|F(t)|\lt 2^{11}`$. On the right half-disk consider the holomorphic vector

```math
\Gamma_-\!\left(p_{c_0+F(t)-i\Omega}
\wedge p_{c_0+\overline{F(-\bar t)}+i\Omega}\right).
```

On the diameter the exponents are conjugates in the two strips just estimated. On the arc both real parts exceed $`c_0`$, so the norm is at most $`2\sqrt{2\lambda}\,32^2\lt 2^{12}`$. Mapping the half-disk to a quadrant gives diameter harmonic measure $`1-(4/\pi)\arctan(\rho/R_0)\gt 3/8`$ at $`\rho`$. The inequality follows from $`\rho/R_0\le4096/7875\lt \tan(5\pi/32)`$. The two-constants theorem bounds each required independent-pair factor by $`2^{12}(2^{-6}/\Omega)^{3/8}`$. [Disk calculation with rational trigonometric bounds](../rational-bracket/corner-taylor.md)

In the four-slot Hermitian Taylor test the fixed form changes from $`D+B+\mathbf{R}(D-K)`$ to $`\lambda D+(B+dI)+\mathbf{R}(\lambda D-K)`$. The difference is $`d(D+I+\mathbf{R} D)`$ in the indicated slots. On the four independent Cayley circles of radius $`1/2`$ all exponential norms are at most $`3/2`$, so this perturbation is at most $`3(3/2)^4d`$. The fixed multiplier-one projection error is at most $`28(3/2)^3d`$, from the three form bounds $`1,1,5`$. The sum is less than $`128d`$. The opposite-carrier residual is bounded by the product of the two pure factors above, at most $`2^{-208.5}`$. The same-carrier fixed term has modulus at most $`2\Omega^{-4}`$. Together they give a pre-normalization error below $`2^{-208}`$. The Cayley feature normalization costs at most $`2^{12}`$.

More explicitly, let $`A(u)=p_{Z(u)-i\Omega}`$, $`B_1(u)=p_{Z(u)+i\Omega}`$. Take the two pure vectors $`\Gamma_\pm(A(u)\wedge B_1(v))/\sqrt2`$ and the mixed vector $`\Gamma_M(A(u)\otimes B_1(v))`$ in orthogonal output summands. Their Hermitian kernel uses slots $`(P_1,P_2,P_3,P_4)=(B_1(s'),A(t),A(u),B_1(v))`$, with $`s',t,u,v`$ independent holomorphic variables. Alternation reverses the sign of $`E_0`$ when its middle arguments are interchanged. The unknown term left after this cancellation is $`-\Gamma_-(P_1\wedge P_3)\cdot\Gamma_-(P_2\wedge P_4)`$. Both factors use opposite carriers. On full exponentials of parameters $`z_j`$, set $`A_0=(z_1+z_3)(z_2+z_4)`$, $`C_0=(z_1+z_2)(z_3+z_4)`$, $`D_0=(z_1+z_4)(z_2+z_3)`$. The multiplier-one fixed combination is $`2A_0^{-2}+C_0^{-2}-(A_0C_0)^{-1}-2D_0^{-2}`$. The corner calculation evaluates the four-slot integrals and the conjugate pure term. [Four-slot integral formulas](../threshold-location/selection-explicit-corner.md)

Normalize the vector by $`4/((1-u)^2(1-v)^2)`$. Since $`Z(s')+Z(u)=2(1-s'u)/((1-s')(1-u))`$, the main fixed kernel becomes

```math
\frac{2}{(1-s'u)^2(1-tv)^2}
+\frac{1}{(1-s't)^2(1-uv)^2}
-\frac{1}{(1-s'u)(1-tv)(1-s't)(1-uv)} .
```

The coefficient matrix with indices $`(s')^it^{i-1}`$ and $`u^jv^{j-1}`$ is $`2i(i+1)\mathbf{1}_{i=j}-\min(i,j)`$, for $`1\le i,j\le52`$. In the last product the exponent of $`tv`$ can be any integer from zero to $`\min(i,j)-1`$. Under the SOS assumption, the coefficient vectors of the holomorphic feature have a positive semidefinite Hermitian Gram matrix. For the supplied integer weights $`w_i`$, the fixed quadratic value is $`-160853`$ and $`(\sum_i |w_i|2^{2i-1})^2\lt 2^{213}`$. Cauchy's coefficient estimate on the four circles bounds the quadratic error by $`2^{213-196}=131072`$. The quadratic value of this putative Gram matrix is consequently less than $`-160853+131072=-29781`$, contradicting its positivity. A positive Gram has fixed diagonal entries on basis wedges, which bound all its entries by Cauchy–Schwarz. A convergent sequence of polynomial coefficients at the endpoint thus has a subsequence of positive Grams converging to a positive Gram for the limiting coefficients. This proves the strict finite seed inequality. [Weights and exact integer evaluation](../../code/rational-bracket/verify_corner_jet.py)

## From the finite gap to the band

Let $`H_0=12m+96+12\lceil\log_2(1/d)\rceil`$. For an optimal finite dual the translation estimate takes $`c_{\ast}=\sqrt d/(2m)`$, then clips at $`H_0+c_{\ast}`$. Its renormalized objective is strictly greater than $`1+d/6`$. The resulting Toeplitz band has distance $`c_{\ast}/(2(H_0+c_{\ast}))\gt \sqrt d/(64m^2)=2^{-(2^{320}+1294)}`$ from one. Monotonicity gives the same strict multiplier bound at the stated ratio with $`+1300`$. Continuity gives the strict inequality for the right endpoint $`a_+`$ of the unit level. Its left endpoint is $`a_-`$. [Proof using stationarity at the original optimum](README.md)

Compact approximation of the uncut finite list of Laguerre profiles, followed by a common dilation placing the upper depth at $`1/2`$, preserves the metric and energy in the limit. Thus the full-width multiplier $`\Gamma=\sup_{a\lt 1}\gamma(a)`$ is at least the multiplier of this finite corner, giving $`\Gamma\gt 1+d`$.

## A direct cutoff estimate for comparison

There is a second placement estimate that also applies to finite duals without a translation stationarity assumption. In the standard undilated Laguerre realization let $`F=(f_0,\ldots,f_{m-1})`$, $`H_0=12m+96+12\lceil\log_2(1/d)\rceil`$ and $`c=\sqrt d/(8m^{3/2})`$. For an exterior vector $`z`$, write its mixed raw coefficient as $`\xi(x,y)=F(x)^\mathsf T Q F(y)`$, with $`\|Q\|_{\rm HS}\le\|z\|`$. Laguerre orthogonality and the diagonal coefficient $`2(j+1)`$ in the multiplication-by-$`t`$ recurrence give

```math
\int_0^\infty f_j^2\,dt=1,\qquad \int_0^\infty t f_j^2\,dt=1,\qquad
\int_0^\infty t^2 f_j^2\,dt=2(j+1).
```

Consequently $`\int\|F\|^2=m`$ and $`\int\|F\|\le\sqrt{m(m+4)}\le2m`$, by Cauchy–Schwarz with weight $`(1+t)^{-1}`$. For $`t\le c\le1/m`$, the coefficient identity $`L_j^{(1)}(t)=\sum_{k=0}^j\binom{j+1}{k+1}(-t)^k/k!`$ gives $`|L_j^{(1)}(t)|\le(j+1)e^{jt}`$, hence $`\|F(t)\|\le3m`$.

At positive lag $`g`$, removal of depths below $`c`$ omits $`\mathbf{1}_{x\lt c}\xi(x,x+g)`$. The preceding integrals give $`\int_0^\infty|\xi(y,y+g)|\,dy\le m\|z\|`$ and, for $`x\lt c`$, $`\int_0^\infty|\xi(x,x+g)|\,dg\le6m^2\|z\|`$. Since $`\min(x,y)\le x`$, the absolute cross pairing between the full and omitted vectors is at most $`3m^3c^2\|z\|^2`$ on a positive lag integrated over $`g`$. Transposing $`Q`$ gives the same bound on negative lags. The energy loss is at most twice the absolute cross pairing, hence at most $`12m^3c^2\|z\|^2\le d\|z\|^2/4`$.

The upper-tail estimate in the translation proof gives $`\int_{H_0}^{\infty}t\|F(t)\|^2dt\le d^2/4096`$. After the lower cutoff, the exterior vector discarded by the upper cutoff has norm at most $`\sqrt2(d/64)\|z\|`$, by the projection inequality $`I-P\otimes P\preceq(I-P)\otimes I+I\otimes(I-P)`$. As the natural energy operator has norm at most four, the additional energy loss is at most $`8\sqrt2(d/64)\|z\|^2\le d\|z\|^2/4`$. Push a trace-one finite dual of energy at least $`1+d`$ through the exterior square of the clipped coefficient map. The Plücker conditions persist, the trace is at most one and the energy is at least $`1+d/2`$. Normalizing the trace and scaling the upper depth to $`1/2`$ now gives $`\gamma(1-c/(2H_0))\ge1+d/2`$. For the displayed $`m,d`$, one has $`H_0\lt 2^{648}`$ and $`16m^{3/2}H_0\lt 2^{1618}`$, hence also $`a_+\lt 1-2^{-(2^{320}+1618)}`$. [Upper-tail and dilation estimates](README.md)
