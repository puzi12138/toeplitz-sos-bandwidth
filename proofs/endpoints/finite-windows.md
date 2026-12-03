# Effective Fourier windows for the real and complex fixed-rank multipliers

**English** · [简体中文](finite-windows.zh-CN.md) · [Fixed-rank thresholds](rank-thresholds.md) · [Endpoint results](README.md)

Fix a positive integer $`r`$. The real quantity $`g_r(a)`$ is the supremum of the half-commutator energy at bandwidth $`a`$ over positive trace-one duals of real operator rank at most $`r`$ that annihilate every quadratic Plücker relation. Write $`c_r(a)`$ for the corresponding quantity on complex coefficient profiles regarded as a real Hilbert space, with the same real rank bound. The following estimates compute the full value $`g_r(a)`$, including values below the high-frequency bound $`23/25`$ used to locate its threshold. [Definition of the dual tests](rank-thresholds.md) · [Real low- and high-frequency windows](../threshold-location/threshold-bracketing.md)

## A finite approximation on two enlarged bands

Given rational $`0\lt a\lt a'\lt a''\le A\lt 1`$, construct a real finite-dimensional space $`U_R\subset V_{a'}`$ and a complex finite-dimensional space $`U_C\subset V_{a''}^{\mathbb C}`$. Write $`g_r(U_R)`$ and $`c_r(U_C)`$ for the restricted optima. Let $`m=\max\{g_r(U_R),c_r(U_C)/2\}`$. With the two errors $`e_R,e_C`$ below, one has

```math
m-12(1-A)^{-3}(a''-a)\ \le\ g_r(a) \le\ m+e_R+\tfrac12e_C. \tag{1}
```

Each error tends effectively to zero at fixed enlarged bands. The constants do not depend on $`r`$.

For either enlargement $`u\lt v`$, use a circle of length $`L=5`$ and an even piecewise linear cutoff $`\zeta`$, equal to one on $`[-u,u]`$, zero off $`(-v,v)`$, and affine on each intervening interval. Put $`\omega(s)=1-|s|`$ and $`\sigma(s,t)=\mathbf1_{s\gt 0\gt t}-\mathbf1_{t\gt 0\gt s}`$. The normalized tensor Gram integrates the following kernel along $`s+t=x+y`$, with $`y=s+t-x`$. The formula is set to zero wherever a cutoff vanishes.

```math
K_\zeta(s,t,x,y)= \frac{\zeta(s)\zeta(t)\zeta(x)\zeta(y)\sigma(s,t)\sigma(x,y) \min_{z\in\{s,t,x,y\}}\min(|z|,1-|z|)} {2\sqrt{\omega(s)\omega(t)\omega(x)\omega(y)}} .
```

Embed the exterior square by $`f\wedge g=(f\otimes g-g\otimes f)/\sqrt2`$. The complex energy on the real exterior square is the pullback of the complexified tensor Gram by $`\rho(f\wedge_{\mathbb R}g)=f\wedge_{\mathbb C}g`$, using the real part of the complex inner product. In the real basis $`e_j,ie_j`$ built from a complex orthonormal basis, each real or imaginary output coordinate of $`\rho`$ is the sum or difference of two input coordinates. Thus $`\|\rho\|^2\le2`$.

Let $`H(s,t,x)=K_\zeta(s,t,x,s+t-x)`$ on the circle. There is no wrap on its support since $`4v\lt L`$. Bounds for its supremum and Lipschitz constant in the maximum norm are, with $`c=1-v`$,

```math
H_0=\frac1{2c^2},\qquad H_1=3\left(2c^{-3}+\frac{4H_0}{v-u}\right).
```

The signed minimum vanishes at each change of sign and the four depth factors are bounded below by $`c`$. The cutoff product adds at most $`4H_0/(v-u)`$ to the four-coordinate Lipschitz bound. Eliminating the fourth variable costs at most a factor of three. On the fixed reference band $`[-1,1]`$, the dilation to radius $`b`$ instead gives the kernel $`bK(bs,bt,bx,by)`$ without cutoffs. At $`0\le b,\tilde b\le A`$ its change is at most $`3(1-A)^{-3}|b-\tilde b|`$ in supremum norm. Each reference fiber has length at most two. Schur's bound and the common set of trace-one tests give the valid Lipschitz constant $`12(1-A)^{-3}`$ for both real and realified complex optima.

For an integer $`d\ge1`$, convolve $`H`$ in its three variables with normalized squares of the Fejér kernel of parameter $`\lfloor d/2\rfloor+1`$. The result has coordinate degree at most $`d`$, supremum at most $`H_0`$, and uniform error at most $`300LH_1/d`$. Indeed the Fejér kernel at parameter $`M`$ is bounded by $`\min(M,\pi^2/(M\theta^2))`$ and its squared average is $`(2M^2+1)/(3M)`$. Splitting the first absolute moment of its normalized square at $`1/M`$ gives at most $`50L/M`$ in circle length coordinates. The fixed-sum fibers have length $`L`$, so the operator error is at most $`s_d=300L^2H_1/d`$. Take the real self-adjoint and antisymmetric parts of the resulting tensor operator. Its entries from frequencies $`(k,m)`$ to $`(i,j)`$ occur only when the four indices are pairwise within $`2d`$. Before symmetrization the three frequency differences in $`H`$ are $`m-i,m-j,k-m`$. Every row and column has at most $`(4d+1)^2`$ entries of magnitude at most $`LH_0`$.

## The real two-window estimate

Apply the preceding construction to $`(u,v)=(a,a')`$. Take real even windows $`l,h`$ in $`[0,1]`$ with $`l=1`$ on $`[-1,1]`$, $`l=0`$ off $`(-2,2)`$ and $`l^4+h^4=1`$. One can use a linear taper and its complement divided by their fourth-power norm. Both Lipschitz constants are at most ten. For integer $`N\gt 2d`$ and integer Fourier frequency $`D`$, act on real coefficients by

```math
E_0=\zeta\,l(D/N),\qquad E_1=\sqrt2\,\zeta P_+ h(D/N),
```

where $`P_+`$ retains positive frequencies and the second target is complex with its real metric. The first target $`U_R`$ is the span of $`\zeta`$ times the real trigonometric polynomials of degree at most $`2N`$. On any real input, the positive-frequency part of the uncut second map has the same norm after the factor $`\sqrt2`$ as the full high window. For $`\bigwedge^2_{\mathbb R} E_i`$, the sum of their squared pullback metrics is at most the identity. Indeed the cutoff is contractive and $`l(p)^2l(q)^2+h(p)^2h(q)^2\le1`$ by Cauchy–Schwarz.

In any entry of the polynomial approximant the four frequency arguments differ by at most $`2d/N`$. Replacing three arguments by the first one costs at most $`120d/N`$ across the two window products, whose fourth powers then sum to one. All surviving high indices have the same sign, and the two signed high energies agree on real tensors. After $`\rho`$, the exterior square of $`E_1`$ has twice the positive-positive tensor amplitude. Multiplying its squared energy by $`1/2`$ restores the contribution of the two signs. The low and both same-sign high tensor windows share the squared norm budget one. Returning to the exact tensor Gram on both sides therefore costs at most $`2s_d`$. Applying Schur's bound to the entrywise error gives

```math
g_r(a)\le\max\{g_r(U_R),c_r(a')/2\}+ e_R,\qquad e_R=2s_d+\frac{120LH_0(4d+1)^2d}{N}. \tag{2}
```

Every exterior coefficient map preserves feasibility and the real rank cap. Apply the bound to each window image and add its scalar energy and trace.

## Finite windows for the complex high term

Apply the kernel construction with $`(u,v)=(a',a'')`$, with independent integers $`d\ge1`$ and $`N\gt 2d`$. Translate the tent $`\theta(x)=(1-|x|)_+`$ by each $`j\in\mathbb Z`$ and set

```math
\eta_j(x)=\frac{\theta(x-j)} {\big(\sum_k\theta(x-k)^4\big)^{1/4}},\qquad F_j=\exp(-2\pi i jNs/L)\,\zeta\,\eta_j(D/N).
```

The denominator is at least $`2^{-3/4}`$, so every window is Lipschitz with constant at most ten. Modulation preserves the complex Gram because both tensor slots together acquire a phase depending only on their sum. Each $`F_j`$ has image in the **same** complex span $`U_C`$ of $`\zeta(s)e^{2\pi i ks/L}`$ for $`|k|\le N`$. The identity $`\sum_j\eta_j^4=1`$ and Cauchy–Schwarz give $`\sum_j\eta_j(p)^2\eta_j(q)^2\le1`$. Both the complex tensor windows and the real exterior squares of $`F_j`$ therefore share a squared norm budget of one.

On an entry of the polynomial approximant the four arguments occur in an interval of length at most $`2d/N`$. At most seven translates can be active across them. Replacing three arguments of every product by the first one changes the sum by at most $`500d/N`$. The same row and column count gives an operator error $`500LH_0(4d+1)^2d/N`$. Returning to the exact kernel before and after the windows costs at most $`2s_d`$. Pulling both errors back by $`\rho`$ costs a factor at most two. With $`H_0,s_d`$ evaluated for this second enlargement we obtain

```math
c_r(a')\le c_r(U_C)+e_C,\qquad e_C=4s_d+\frac{1000LH_0(4d+1)^2d}{N}. \tag{3}
```

## Recovering a real test and enclosing the finite values

For every $`v\lt 1`$, $`c_r(v)/2\le g_r(v)`$. On a fixed finite-dimensional real subspace of complex profiles use the single real coefficient map
$`J_K f=(e^{iKs}f+e^{-iKs}\overline f)/\sqrt2`$.
Its real metric tends to the original one as $`K\to\infty`$ by the Riemann–Lebesgue lemma. After taking its exterior square, the two same-sign terms are $`e^{iK(s+t)}\rho(z)/2`$ and its conjugate. Each contributes one quarter of the complex energy. Their cross pairing tends to zero upon integration in the sum variable. In the other two terms the input phase oscillates in the integration variable on each fixed-sum fiber. The kernel is bounded there, so Riemann–Lebesgue gives convergence to zero on almost every fiber, and the squared output norm on a fiber is bounded by a fixed multiple of the squared input norm there. Dominated convergence gives convergence in norm for these terms. This proves convergence of the pulled-back energy on the fixed finite space to one half of the complex Gram. The pushforwards of a given trace-one dual have traces tending to one. Dividing each by its own trace preserves the cap and the limiting energy. Finite coefficient compressions approximate arbitrary trace-class tests in trace norm and preserve their rank bound.

It follows that $`m\le g_r(a'')`$. The dilation bound proves the left side of (1), and (2)–(3) prove the right side. Given a tolerance, first choose the band enlargements, then increase $`d`$ and afterwards $`N`$ separately in each estimate. The metrics and Grams on the two finite spaces can be enclosed by interval integration. Their basis metrics are positive definite since a trigonometric polynomial vanishing where $`\zeta=1`$ vanishes identically. Orthonormalize with certified error, and approximate the resulting Gram by a rational symmetric matrix $`Q`$ in operator norm. If the real wedge dimension is $`D`$, exact real quantifier elimination encloses $`\operatorname{tr}(QXX^*)`$ maximized over real $`D\times\min(D,r)`$ matrices with $`\operatorname{tr}(XX^*)=1`$ and the linear Plücker equations for $`XX^*`$. The error in each normalized objective is bounded by the error in $`Q`$. This also applies to $`U_C`$ with its real metric.

At $`a=0`$ the value is zero. For $`a=1`$ define $`g_r(1)=\sup_{a\lt 1}g_r(a)`$. The continuous depth windows give $`0\le g_r(1)-g_r(1-e^{-L}/2)\le16\pi^2/L^2`$, since each individual exterior map preserves the rank bound. Taking $`L=j\log 2`$ makes the cutoff bandwidth rational. This extends the enclosure uniformly to the closed unit interval. [Full-width localization](../full-width/README.md)
