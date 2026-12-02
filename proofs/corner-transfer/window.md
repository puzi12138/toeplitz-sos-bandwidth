# Worst-case log-depth window length for a Toeplitz sum-of-squares witness

**English** · [简体中文](window.zh-CN.md) · [Finite-band upper bound](README.md) · [Repository overview](../../README.md)

Let $`W(d)`$ be the infimum of log-depth window lengths that guarantee extraction of positive excess from every finite-profile, trace-one real Toeplitz witness of excess at least $`d`$. The same window multiplies both signed coefficient profiles, and its shape and position may depend on the witness. We prove $`W(d)=\Theta(d^{-1/2})`$ as $`d\downarrow0`$. For each sufficiently small $`d`$, the lower-bound example has excess exactly $`d`$ and uses finitely many profiles in a single nonoverlapping corner.

On the physical interval $`(0,1)`$, the normalized real Toeplitz coefficient $`f`$ represents the kernel $`f(x-y)/\sqrt{1-|x-y|}`$. A signed diagonal offset $`s`$ has depth $`p=1-|s|`$. On any finite-dimensional coefficient space a feasible Plücker dual is a positive semidefinite operator $`B`$ on the exterior square annihilating every quadratic Gram relation that vanishes on simple wedges. Its exterior trace is $`T(B)=\operatorname{tr}B`$. Its energy is $`E(B)=\operatorname{tr}(CB)`$, where $`C`$ is the natural Gram operator for one half the squared Hilbert–Schmidt norm of the commutator. The excess $`q(B)=E(B)-T(B)`$ is positive precisely when this dual certifies failure of the original sum-of-squares condition. The bound $`0\preceq C\preceq4I`$ holds at full width and on the unfolded half-line. [Full-width multiplier theorem and depth normalization](../full-width/README.md)

A common bounded real coefficient window $`w(\log p-j)`$ on the two signed depth axes is supported on a log-depth interval of length at most $`L`$. It is normalized by $`\int_{\mathbb R}w^4=1`$. If $`W_j`$ denotes multiplication by this window, write $`R_j=\Lambda^2W_j`$ and $`B_j=R_jBR_j^{\ast}`$. Pullback of Gram relations preserves their vanishing on simple wedges, so each $`B_j`$ remains feasible. The averaged test seeks positivity of $`\int q(B_j)\,dj`$, which would supply a positive translate whose occupied depths have ratio at most $`e^L`$.

**Theorem 1 (translation averages).** Fix any trace-one finite-dimensional full-width Plücker witness $`B^+`$ of excess $`\delta_{\ast}\gt 0`$ on smooth, compactly supported positive-depth profiles. There is an $`\alpha=\alpha(B^+)\gt 0`$ such that for every sufficiently large $`L`$ there is a trace-one finite-dimensional feasible dual $`B_L`$, supported in a band strictly below full width, satisfying the following two relations for every such real window of length at most $`L`$.

```math
q(B_L)=\alpha/L^2,\qquad \int_{\mathbb R} q((B_L)_j)\,dj\lt 0
\tag{1}
```

The same witness $`B_L`$ tests all shapes including windows of arbitrarily small effective width. The supremum of the integrals in (1) is zero. Equivalently, for each sufficiently small prescribed excess $`\delta\gt 0`$ there is such a witness for which every average of width at most $`\sqrt{\alpha/\delta}`$ is negative. Theorem 2 below treats windows selected individually, including their positions.

A smooth witness $`B^+`$ exists. The known strict finite-band obstruction gives a finite witness. Approximate its coefficient basis in the real $`L^2`$ metric by smooth compactly supported profiles in positive depth and push the dual forward by the exterior square of this linear map. Feasibility is preserved, and trace and energy converge because the natural energy operator has norm at most four. A sufficiently close approximation, normalized by its trace, has strictly positive excess. [Explicit finite corner witness](../threshold-location/selection-explicit-corner.md)

## A relative inequality for the unit Hankel contact

The raw profile $`f(p)=2e^{-p}`$, $`p\gt 0`$, has norm one in $`L^2(p\,dp)`$. Put one copy on each sign in the half-line model and let $`z=f_+\wedge f_-`$. The kernel $`2e^{-(x+y)}`$ is the orthogonal projection onto the unit vector $`\sqrt2e^{-x}`$. We abbreviate $`T(zz^{\ast})`$ and $`E(zz^{\ast})`$ by $`T(z)`$ and $`E(z)`$, obtaining $`T(z)=E(z)=1`$. We prove the uniform relative bound

```math
\int [T(R_jz)-E(R_jz)]\,dj
\ge\frac{\eta}{(L+2)^2}\int T(R_jz)\,dj
\tag{2}
```

for every admissible real window. One choice of constants is

```math
h=\log2,\qquad \mu=3h-2\gt 0,\qquad b_0=\frac{4160h}{\mu},\qquad
\eta=\frac18\left(\frac{\mu}{1040b_0}\right)^2\gt 0.
\tag{3}
```

A simultaneous translation allows the support of $`w`$ to lie in $`[0,L]`$. Let $`H_j(x,y)=2e^{-(x+y)}w(\log(x+y)-j)`$. Its squared Hilbert–Schmidt norm is $`t(j)\gt 0`$. For $`F=w^2`$ and $`\rho(u)=4e^{2u}\exp(-2e^u)`$,

```math
t(j)=\int \rho(j+v)F(v)\,dv,\qquad T(R_jz)=t(j)^2.
```

The opposite physical blocks have commutator diagonal blocks $`H_j^2`$ and $`-H_j^2`$, so the half-commutator energy is $`\|H_j^2\|_{\rm HS}^2`$. Use the physical observable $`b(x)=e^{-2x}`$. Define $`D(j)`$ by

```math
D=t\int H_j(x,y)^2b(x)b(y)\,dx\,dy
-\left(\int H_j(x,y)^2b(x)\,dx\,dy\right)
 \left(\int H_j(x,y)^2b(y)\,dx\,dy\right).
```

For $`u=H_j(x,y)H_j(x',y')`$ and $`v=H_j(x,y')H_j(x',y)`$,
$`D=\int b(x)b(y)(u^2-v^2)`$. Since $`0\le b\le1`$, $`\int|u-v|^2=2(T-E)`$ and $`\int|u+v|^2\le4T`$, Cauchy–Schwarz gives

```math
\int [T(R_jz)-E(R_jz)]\,dj\ge\tfrac18\|D/t\|_2^2.
\tag{4}
```

To express the covariance through translates of $`t`$, write $`Kt(j)=\int_0^h k(v)t(j+v)\,dv`$, $`k(v)=2e^{-v}`$ on $`[0,h]`$. Then

```math
D(j)=\tfrac14\big[t(j)t(j+h)-(Kt(j))^2\big].
\tag{5}
```

Indeed $`x/(x+y)`$ is uniform on $`[0,1]`$ under the product exponential density conditional on $`x+y`$. Both observables together replace $`t(j)`$ by $`t(j+h)/4`$. One observable replaces it by $`\int_0^1 (1+s)^{-2}t(j+\log(1+s))\,ds=Kt(j)/2`$.

## A lower bound on the covariance

Let $`Jt=t(\cdot+h)+t-2Kt`$, and $`\ell(v)=-1+2\int_0^v k(s)\,ds`$. Integration by parts gives

```math
Jt(j)=\int_0^h\ell(v)t'(j+v)\,dv,\qquad
|\ell|\le1,\qquad \int_0^h\ell(v)\,dv=h-2\int_0^h v k(v)\,dv=\mu.
```

Equation (5) implies $`4D/t=Jt-(Kt-t)^2/t\le Jt`$. We test this one-sided inequality against a nonnegative function selected from $`t`$.

Take $`s=32`$, $`h_s(x)=e^{-|x|/s}/(2s)`$, and $`g=h_s*t`$. The inequalities $`e^{-v/s}g(j)\le g(j-v)\le e^{v/s}g(j)`$ give

```math
\int_0^h\ell(v)g(j-v)\,dv
\ge[\mu-h(e^{h/s}-1)]g(j)\ge\tfrac12\mu\,g(j).
```

The last bound follows, for instance, from $`0.693\lt h\lt 0.694`$ and $`e^{0.022}\lt 1.023`$. Also $`\rho(u-v)\ge e^{-2v}\rho(u)`$ for $`v\ge0`$. Hence $`t(j-v)\ge e^{-2v}t(j)`$ on that half-line, and by symmetry of its autocorrelation

```math
\langle t,g\rangle\ge(2s+1)^{-1}\|t\|_2^2=\tfrac1{65}\|t\|_2^2.
```

The probability density $`\rho`$ puts at least $`1/4`$ of its mass in $`[-1,1]`$. Indeed its unlogged density is $`4p e^{-2p}`$, whose integral on $`[1/2,1]`$ is at least $`2e^{-2}\gt 1/4`$. The convolution formula for $`t`$ puts at least $`\|t\|_1/4`$ of its mass in $`[-L-1,1]`$. Consequently

```math
\|t\|_1^2\le16(L+2)\|t\|_2^2.
\tag{6}
```

Set $`R=b_0(L+2)`$ and $`\varphi(j)=\int_0^\infty e^{-v/R}g(j-v)\,dv`$. This gives $`\varphi\ge0`$, $`\varphi'=g-\varphi/R`$, $`\|\varphi\|_2\le R\|t\|_2`$ and $`\|\varphi\|_\infty\le\|t\|_1`$. Taking adjoints in the formula for $`J`$ yields

```math
\begin{aligned}
-4\langle D/t,\varphi\rangle
&\ge-\langle t,J^{\ast}\varphi\rangle
=\int t(j)\!\int_0^h\ell(v)\varphi'(j-v)\,dv\,dj\\
&\ge\tfrac{\mu}{130}\|t\|_2^2-\tfrac hR\|t\|_1^2
\ge\tfrac{\mu}{260}\|t\|_2^2.
\end{aligned}
```

The smooth density $`\rho`$ and its first derivative are integrable, so these convolution and adjoint identities hold also for a merely bounded measurable $`w`$ by approximation. Since $`t\gt 0`$, (4) and the bound on $`\|\varphi\|_2`$ prove (2) with (3). In particular the relative estimate still applies when the retained average trace is arbitrarily small.

## Cropping the contact with an error relative to its retained trace

For large $`L`$, truncate $`f`$ to $`[e^{-2L},L^2]`$ on both signs and denote the resulting unnormalized wedge by $`\tilde z`$. In the original trace distribution, the two depths $`P,Q`$ are independent with density $`4p e^{-2p}`$. Their sum $`Z=P+Q`$ has the Gamma distribution of shape four and rate two, independently of $`P/(P+Q)`$. This follows directly by the change $`(P,Q)=(Zu,Z(1-u))`$. In particular the log ratio $`V=\log(P/Q)`$ has density

```math
h_0(v)=\frac{6e^{2v}}{(1+e^v)^4}\gt 0
\tag{7}
```

and is independent of $`Z`$. The window average of squared norms weights this joint law by $`A_F(v)=\int F(s)F(s+v)\,ds`$. It vanishes for $`|v|\gt L`$. For $`|v|\le L`$, the removal of one depth above $`L^2`$ forces $`Z\gt L^2`$, and the removal of one below $`e^{-2L}`$ forces $`Z\le 2e^{-L}`$. Thus

```math
\int\|R_j(z-\tilde z)\|^2\,dj
\le r_L\int T(R_jz)\,dj,\qquad
r_L=\Pr(Z\le2e^{-L})+\Pr(Z\gt L^2)=O(e^{-4L}+L^6e^{-2L^2}).
\tag{8}
```

The natural excess operator $`C-I`$ has norm at most three. The cut is an orthogonal coefficient projection commuting with the windows and decreases each localized trace. Cauchy–Schwarz in $`j`$ and (8) bound the change of the integrated excess by $`6\sqrt{r_L}\int T(R_jz)\,dj`$. Normalize $`\tilde z`$ and dilate its upper depth to $`1/2`$ in the actual Toeplitz interval. Denote the resulting feasible simple projector by $`B_L^0`$. Common dilation only translates $`j`$ in the integrals, and all the occupied depths belong to an unfolded corner. Since the unnormalized integrated excess is negative for sufficiently large $`L`$, division by $`\|\tilde z\|^2\le1`$ preserves its upper bound. We have

```math
\int q((B_L^0)_j)\,dj
\le\left[-\frac{\eta}{(L+2)^2}+6\sqrt{r_L}\right]\int T(R_jz)\,dj.
\tag{9}
```

The singular values of the repeated Hankel profile give $`q_L^0\le0`$ for its unwindowed excess. Before dilation, the loss of squared norm on either coefficient is at most $`2e^{-4L}+(1+2L^2)e^{-2L^2}`$. The cropped wedge therefore converges in Hilbert norm fast enough to give $`q_L^0=o(L^{-2})`$.

## Adding a smooth witness of strictly positive energy excess

The trace distribution of $`B^+`$ has a bounded, compactly supported density in its two log-depth coordinates. Indeed a finite factorization consists of finite sums of products of smooth compactly supported signed profiles, and the trace density sums their squares. Its pushforward by the coordinate difference is a bounded compactly supported density $`h_+(v)`$. By (7) there is a finite $`K\ge1`$ with $`h_+\le K h_0`$ everywhere up to null sets. For every real window, $`A_F\ge0`$ and

```math
\int T((B^+)_j)\,dj\le K\int T(R_jz)\,dj,\qquad
\int q((B^+)_j)\,dj\le 3K\int T(R_jz)\,dj ,
\tag{10}
```

where the second inequality uses the full natural energy bound four. Choose $`\alpha=\eta\delta_{\ast}/(6K)\gt 0`$, set

```math
t_L=\frac{\alpha/L^2-q_L^0}{\delta_{\ast}-q_L^0},\qquad
B_L=(1-t_L)B_L^0+t_L B^+.
```

For large $`L`$ both coefficients are nonnegative, $`L^2t_L\to\alpha/\delta_{\ast}`$, and $`q(B_L)=\alpha/L^2`$. Extension to the finite span of the two signed profile lists and convex combination preserve feasibility. Combining (9)–(10), the upper bound for the averaged excess divided by the strictly positive retained contact trace, and multiplied by $`L^2`$, has upper limit at most $`-\eta+3K\alpha/\delta_{\ast}=-\eta/2\lt 0`$, uniformly in $`w`$. The retained contact trace is strictly positive since $`A_F(0)=1`$, $`A_F`$ is continuous, and $`h_0\gt 0`$. This proves (1).

Finally for any fixed finite-dimensional test in the continuous band, the diagonal trace distribution gives zero mass to equal depths. Choose normalized windows of effective support width tending to zero. Their trace overlaps are bounded by one and vanish off successively smaller neighborhoods of coincident depths. Both the averaged traces and the averaged energies then tend to zero, using $`E\le4T`$. This proves the assertion about the supremum in (1).

## Worst-case length even when a single window can be chosen freely

For $`d\gt 0`$ let $`W(d)`$ be the infimum of the lengths $`L`$ with the following property. For every trace-one finite-profile feasible dual of energy at least $`1+d`$, there is a common real bounded coefficient multiplier $`w`$ on the two signs, supported on a log-depth interval of length at most $`L`$, whose exterior pushforward has positive excess. The position, amplitude and shape of $`w`$ can depend on the dual. Multiplying the resulting test by a positive scalar preserves the sign.

**Theorem 2 (individual windows).** For some fixed $`\alpha\gt 0`$ and every sufficiently small $`d\gt 0`$,

```math
 \sqrt{\alpha/d}\le W(d)\le\sqrt{C_{\ast}/d},
 \qquad C_{\ast}=\frac{512\pi^2}{64-\sqrt{15}}.
```

For the lower bound, one finite convex combination of feasible duals in an unfolded Toeplitz corner of bandwidth ratio strictly below one defeats every window of the prescribed length. The bound concerns extraction from this particular witness by common depth multiplication. At a different bandwidth the optimized SOS multiplier may use a different witness.

The upper bound follows from the two representations of the common-window energy loss. For each witness the integrated energy loss is at most $`C_{\ast}/L^2`$ times the trace, and the integral of the localized traces is at most the original trace. If $`L\gt \sqrt{C_{\ast}/d}`$, the average localized excess is positive and at least one window succeeds. [Full-width localization for feasible duals](../full-width/README.md)

For the lower bound fix a smooth compactly supported trace-one **unfolded corner** witness $`B^1`$ with $`q(B^1)=d_1\gt 0`$. Such a witness exists by smooth approximation and normalization of a finite corner witness. On each sign the map $`f\mapsto\psi`$, $`\psi(x)=e^x f(e^x)`$, identifies the raw space $`L^2(p\,dp)`$ with $`L^2(dx)`$. Common unitary dilation $`D_t`$ becomes the translation $`\psi(x)\mapsto\psi(x-t)`$, preserving both trace and energy on the homogeneous half-line. Write $`P_w B`$ and $`D_t B`$ for exterior pushforwards under multiplication by $`w`$ and under this dilation, respectively. A final common dilation puts all profiles back in the physical Toeplitz band. [Finite nonoverlapping corner witness](../threshold-location/selection-explicit-corner.md)

Use a smooth version of the unit-contact truncation above. Multiply the raw exponential by a smooth function between zero and one, equal to one on $`[e^{-2L},L^2]`$ and supported on $`[e^{-3L},2L^2]`$. Let $`B^0_L`$ be the normalized simple projector. The relative cropping bound above still applies because the additional vector error is supported outside the smaller interval and is dominated in modulus by the original exponential wedge there. Its unwindowed excess $`q_0`$ is nonpositive and $`o(L^{-2})`$. After any dilation and any common real window the two signed copies still give the same self-adjoint Hankel operator $`H`$. For its singular values $`s_i`$, the excess equals $`\sum_i s_i^4-(\sum_i s_i^2)^2\le0`$.

Let $`T_0(w)=\int h_0(v)A_F(v)\,dv`$ be the integrated retained trace of the uncut unit contact. For nonzero $`w`$ choose $`\int w^4=1`$. The relative estimate above, with a common dilation absorbed into the integration variable, gives for all large $`L`$

```math
 \int_{\mathbb R}q(P_w D_tB^0_L)\,dt\le-\frac{\eta}{2L^2}T_0(w),\qquad
 \int_{\mathbb R}T(P_w D_tB^1)\,dt\le K T_0(w).
```

Here $`K`$ depends only on $`B^1`$. For the positive witness the energy never exceeds four times the trace. Its excess integrated over **any subset** of dilation parameters is at most $`3K T_0(w)`$. Also

```math
 T_0(w)\ge m_L\|w\|_2^4,\qquad
 m_L=\min_{|v|\le L}\frac{6e^{2v}}{(1+e^v)^4}\gt 0.
```

Indeed the squared-window autocorrelation is nonnegative, supported in $`[-L,L]`$, and has integral $`\|w\|_2^4`$.

Enclose the log supports of the contact and positive profile lists in $`[u_0,v_0]`$ and $`[u_1,v_1]`$. Choose $`S=L+1+\max(0,v_0-u_1,v_1-u_0)`$ and $`R=2S`$. Mix $`D_t B^1`$ at density $`b_L`$ on $`0\le t\le R`$, and $`D_t B^0_L`$ at density one on $`-S\le t\le R+S`$. Take

```math
 \alpha=\frac{\eta d_1}{48K},\qquad
 b_L=\frac{2(\alpha/L^2-q_0)}{d_1-\alpha/L^2}.
```

Then $`b_L\gt 0`$ and $`b_LL^2\to\eta/(24K)`$, so $`b_L\le\eta/(12KL^2)`$ eventually. The contact integration interval has length $`2R`$. Dilation preserves trace and energy, so this mixture, normalized by its trace $`R(2+b_L)`$, has excess exactly $`\alpha/L^2`$.

Consider any single window with supporting interval $`[j,j+L]`$. If it misses every translated positive profile support, all its excess terms are nonpositive. Otherwise $`u_1-L\le j\le R+v_1`$. Every contact dilation which the window can meet has $`j-v_0\le t\le j+L-u_0`$. This entire interval lies in $`[-S,R+S]`$ by construction. The contact contribution to the unnormalized mixture is therefore the complete integral over translations. The positive-family contribution is at most $`3K b_L T_0(w)\le\eta T_0(w)/(4L^2)`$. Together they give localized excess at most $`-\eta T_0(w)/(4L^2)`$ for each such window.

Finally replace both finite-interval integrals by finite positive Riemann sums, preserving the total parameter lengths. This can be done simultaneously for all bounded real windows of length at most $`L`$.

A factor column $`z`$ in the two normalized log coordinates is smooth with compact support. Represent each pure component by its antisymmetric tensor on the full square. Both $`z`$ and $`(\partial_1+\partial_2)z`$ have bounded norm pointwise. Writing $`z_t(x,y)=z(x-t,y-t)`$, the two bounds are $`\|w(x)w(y)z_t(x,y)\|_2\le\|z\|_\infty\|w\|_2^2`$ and the same inequality for $`\partial_t z_t`$, with $`\|(\partial_1+\partial_2)z\|_\infty`$ on the right. The derivative acts on the profile alone. The bounded excess operator $`C-I`$ gives a derivative bound $`C_L\|w\|_2^4`$ for the localized excess, summed over the finite factorization, independent of the position, shape and amplitude of the window.

Choose the two meshes sufficiently fine that the total unnormalized error is less than $`\eta m_L\|w\|_2^4/(8L^2)`$ on windows meeting the possible positive support. Outside that support the discrete contact samples remain individually nonpositive. The unwindowed excess stays exactly $`\alpha/L^2`$ since every dilation on each side had the same trace and energy before discretization. The result is a finite-profile feasible dual. A final common dilation places all depths in $`[p_{\min},1/2]`$ for some $`p_{\min}\gt 0`$, preserving the excess and the class of admissible window functions. For each sufficiently small $`d`$ use $`L=\sqrt{\alpha/d}`$. Every admissible window on this witness has excess at most zero. This gives $`W(d)\ge\sqrt{\alpha/d}`$.
