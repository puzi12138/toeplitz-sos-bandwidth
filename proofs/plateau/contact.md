# The order of contact of a stationary Toeplitz witness with its bandwidth

**English** · [简体中文](contact.zh-CN.md) · [Plateau theorems](README.md) · [Opposite-sign correlations](correlations.md)

Let $`0\lt a\lt 1`$. We determine how the objective of a fixed stationary Toeplitz SOS dual changes when its bandwidth is increased or decreased by $`h`$. We assume a bound on the joint mass of one positive and one negative coefficient in terms of their marginal masses. The result allows infinite rank. There is an odd positive integer $`2m+1`$ and a positive coefficient $`A_B`$ such that the best sign-preserving coefficient extension gains $`A_B h^{2m+1}+o(h^{2m+1})`$, while cropping the given dual loses the same leading amount. Two exterior directions suffice for the leading gain. One exterior direction already gives a strict gain.

## Statement

Write $`I_s=[-s,s]`$ and fix $`a\lt A\lt 1`$. Embed the real wedge of $`L^2(I_a)`$ as antisymmetric tensors in $`L^2(I_A^2)`$ by sending $`x\wedge y`$ to $`(x\otimes y-y\otimes x)/\sqrt2`$. Let $`C_A`$ be the natural half-commutator Gram. A feasible dual is a positive trace-class operator on the wedge annihilating all quadratic Plücker relations in trace pairing. The continuum SOS multiplier $`\gamma(s)`$ is the supremum of the natural objective over trace-one feasible duals on $`I_s`$. Write $`B=\sum_\nu z_\nu z_\nu^*`$, $`Z=(z_\nu)_\nu`$, $`\|Z\|_2^2=\mathrm{tr}\,B=1`$, and $`W=(C_A\otimes I)Z`$. Let $`R=\mathrm{Tr}_2 B`$, using the tensor embedding and zero extension. For a nonzero factor $`L`$ write $`\mathcal Q(L)=\langle C_A L,L\rangle/\|L\|^2`$.

Denote the old positive and negative coefficient spaces by $`X_+`$ and $`X_-`$. Suppose $`\lambda=\mathcal Q(Z)\gt 0`$ and the first variation of this quotient vanishes for coefficient changes $`I+t\,k\langle g,\cdot\rangle`$ with $`g,k`$ both in the old positive half or both in the old negative half. Such changes act through their exterior square. Every exact optimizer has this stationarity. Assume that some finite $`M`$ satisfies

```math
\langle B(x\otimes y),x\otimes y\rangle
 \le M\langle Rx,x\rangle\langle Ry,y\rangle
 \qquad(x\in X_+,\ y\in X_-).
```

With finite coefficient support each signed marginal has a positive least eigenvalue on its own positive spectral support, giving the product bound. In particular the bound holds for a feasible dual of rank $`r\lt \infty`$, whose one-coordinate support has dimension at most $`2r`$. The bound is imposed only on opposite-sign inputs. [Support theorem for the dual](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-unit-level-duals.md)

For $`\sigma\in\{+,-\}`$ let $`E_\sigma`$ be the closed span in the row Hilbert space $`L^2(I_A;\ell^2_\nu)`$ of $`Z_g=\int g(s)Z(s,\cdot)\,ds`$ with $`g`$ in the old sign $`\sigma`$. Write $`H_\sigma(s)=P_{E_\sigma}W(\sigma s,\cdot)`$ for positive magnitude $`s`$. There is a least integer $`m\ge0`$ for which the following two old one-sided derivatives are not both zero,

**(1)**

```math
v_\sigma=\lambda \left.\frac{d^m}{ds^m} Z(\sigma s,\cdot)\right|_{s=a-},
\qquad
A_B=\frac{2(\|v_+\|^2+\|v_-\|^2)}
           {\lambda(2m+1)(m!)^2}\gt 0 .
```

All the lower one-sided derivatives exist and vanish at both ends. The derivative uses increasing positive magnitude $`s`$ on each side. Write $`S_h=I_{a+h}\setminus I_a`$. A sign-preserving exterior coefficient map $`D`$ is any bounded map from the old space into $`L^2(S_h)`$ carrying each old sign into the new half of the same sign. Use the inclusion on the old interval in $`I+D`$. Let $`P_{a-h}`$ denote old coefficient restriction to $`I_{a-h}`$. Then

**(2)**

```math
\begin{aligned} \sup_D\mathcal Q\big((I+D)^{\otimes2}Z\big) &=\lambda+A_Bh^{2m+1}+o(h^{2m+1}),\\ \mathcal Q\big(P_{a-h}^{\otimes2}Z\big) &=\lambda-A_Bh^{2m+1}+o(h^{2m+1}) \end{aligned} \qquad(h\downarrow0).
```

Restricting the first supremum to maps with at most one exterior direction on each sign gives the same leading coefficient. Every exterior graph preserves dual feasibility and rank, since projecting its coefficient map back onto the old band gives the identity. If $`B`$ attains $`\gamma(a)`$, (2) gives a lower bound for $`\gamma(a+h)`$ and excludes a constant interval to the right of $`a`$. The two equalities in (2) describe the fixed dual and its specified coefficient changes. Neither an upper bound for the unrestricted gain of $`\gamma`$ nor a witness-independent bound on $`m`$ or $`A_B`$ is asserted.

## Projected signed rows

For a fixed sum $`s+t`$ the operator $`C_A`$ integrates the input at $`(p,s+t-p)`$. Its real kernel on four points $`s,t,p,r\in I_A`$ is

```math
K(s,t,p,r)=\frac{\eta(s,t)\eta(p,r)
\min_{\xi\in\{s,t,p,r\}}\min\{|\xi|,1-|\xi|\}}
{2\sqrt{(1-|s|)(1-|t|)(1-|p|)(1-|r|)}} ,
```

where $`\eta`$ is $`1`$ on positive-negative pairs, $`-1`$ on negative-positive pairs, and zero otherwise. Thus $`W`$ has only mixed-sign entries. The first variation and antisymmetry give $`H_\sigma(s)=\lambda Z(\sigma s,\cdot)`$ for $`0\lt s\lt a`$. This follows by testing against $`Z_g`$ with $`g`$ in the same old sign and taking arbitrary same-sign target functions. The same kernel gives $`\|W(s,\cdot)\|\le C_A'|s|\,\|Z\|_2`$ by Cauchy–Schwarz along the fiber. For a strip $`S`$ on the coefficient axis let $`Q_S`$ be the wedge projection onto tensors having at least one coordinate in $`S`$. At fixed sum its retained parameter set has length at most $`2|S|`$, so Schur's bound gives $`\|Q_S C_A Q_S\|\le 2|S|\|K\|_\infty`$. [Continuum Gram and row variation](../toeplitz-bandwidth-shape.md)

Here are the row coordinates needed for the regularity at $`a`$. Diagonalize the two sign compressions $`R_\sigma`$, using positive eigenvalues $`\alpha_i^\sigma`$ and eigenvectors $`e_i^\sigma`$. Slots in their kernels contribute zero tensor mass. The rows $`g_i^\sigma=Z_{e_i^\sigma}/\sqrt{\alpha_i^\sigma}`$ are orthonormal for each sign and span $`E_\sigma`$. Denote the resulting isometry from its coordinate $`\ell^2_\sigma`$ onto $`E_\sigma`$ by $`U_\sigma`$. Put $`F_\sigma(s)=(\sqrt{\alpha_i^\sigma}e_i^\sigma(\sigma s))_i/\sqrt{1-s}`$ on $`0\lt s\lt a`$, zero elsewhere. The row on the old sign is $`U_\sigma\sqrt{1-s}\,F_\sigma(s)`$.

Expand $`Z`$ in the signed coefficient bases with vector coefficients $`c_{i\sigma,j\tau}\in\ell^2_\nu`$, the value space indexing its factor columns. The array $`c_{i+,j-}/\sqrt{\alpha_i^+\alpha_j^-}`$ defines a bounded bilinear map $`P_{+-}`$ on the two coordinate spaces, of norm at most $`\sqrt M`$. This follows by testing the assumed product inequality on finite sums with coefficients divided by the square roots of their eigenvalues, then completing. Put $`P_{-+}(v,u)=-P_{+-}(u,v)`$. The map $`\mathcal T_\sigma`$ given by

```math
\langle d,\mathcal T_\sigma(u,v,w)\rangle
=\langle P_{\sigma,-\sigma}(d,u),P_{\sigma,-\sigma}(v,w)\rangle
```

is trilinear of norm at most $`M`$, with $`d,v`$ in the sign $`\sigma`$ and $`u,w`$ in the opposite sign. For $`0\lt s\lt A`$, putting $`r=w+p-s`$, the signed projected field is

**(3)**

```math
V_\sigma(s):=\sqrt{1-s}\,U_\sigma^*H_\sigma(s)
=\iint \ell(s,w,p,r)\,
\mathcal T_\sigma(F_{-\sigma}(w),F_\sigma(p),F_{-\sigma}(r))\,dw\,dp .
```

Only positive magnitudes in the support enter this integral. Its folded length is the minimum of the four magnitudes and their four complementary depths. To see (3), the old mixed entry at $`(\sigma p,-\sigma r)`$ is $`\sqrt{(1-p)(1-r)}P_{\sigma,-\sigma}(F_\sigma(p),F_{-\sigma}(r))`$. The corresponding opposite-sign entry of $`g_i^\sigma`$ is $`\sqrt{1-w}P_{\sigma,-\sigma}(\epsilon_i,F_{-\sigma}(w))`$. These identities follow by finite coordinate truncation in $`L^2`$. Both input orientations in the kernel give the same contribution by antisymmetry. They remove the factor $`1/2`$, and the three inner depth weights cancel. In these coordinates stationarity on the old band reads $`\lambda(1-s)F_\sigma(s)=V_\sigma(s)`$.

## The first nonzero endpoint derivative

Since $`p+w=s+r`$, twice the folded length is $`1-|s-w|-|s-p|-|p+w-1|`$. In fact $`|s-w|+|s-p|`$ is the range of the four magnitudes, and their maximum plus minimum is $`p+w`$. Twice their minimum complementary depth or magnitude is therefore one minus their range minus $`|p+w-1|`$. Group the three absolute-value terms by $`s-w=p-r`$, $`s-p=w-r`$ and $`s+r=p+w`$, respectively. The right side of (3) is a sum of four ordinary triple convolutions. Each uses a reflected input and has the form of a bounded trilinear evaluation of $`F*[\phi(G*H)]`$, with $`\phi`$ equal to $`1`$, $`|x|`$ or $`|x-1|`$. The inner convolution can be formed in the projective tensor product, with $`\|u\otimes v\|_\pi=\|u\|\|v\|`$. The trilinear evaluation is bounded in each required ordering. This supplies an extension of the expression to the whole line. Its kernel equality is needed only for $`0\lt s\lt A`$.

The two profiles initially have compact support and belong to $`L^2`$. Thus every inner convolution is continuous and bounded by $`L^2`$ Cauchy–Schwarz and translation continuity. Every weighted inner kernel $`K_0=\phi(G*H)`$ is integrable and bounded. Convolution with the outer $`L^1`$ input makes $`V_\sigma`$ continuous and bounded. The old equation makes $`F_\sigma`$ bounded with one-sided endpoint limits. Use the multiplier $`\theta=\mathbf1_{(0,a)}/[\lambda(1-s)]`$, taken as zero elsewhere, so $`F_\sigma=\theta V_\sigma`$ on the line. This scalar function has bounded variation. Approximate each frozen kernel $`K_0`$ in Bochner $`L^1`$ within $`\varepsilon`$ by a smooth kernel with integrable first derivative, for example by scalar mollification. For $`D_1(t)=\max_\sigma\|\tau_t F_\sigma-F_\sigma\|_1`$, the product difference and the convolution decomposition give

```math
D_1(t)\le C_\varepsilon |t|+C\varepsilon D_1(t).
```

Indeed the jump contribution is at most $`\mathrm{Var}(\theta)|t|\max\|V_\sigma\|_\infty`$. Move the translation onto the smooth kernel in its part, and onto the outer input in the remainder. Reflection preserves the difference norm. Choosing $`C\varepsilon\lt 1/2`$ gives $`D_1(t)=O(|t|)`$. It follows directly that $`G*H`$ is Lipschitz in projective norm, using $`\|\tau_tG-G\|_1\|H\|_\infty`$. Multiplying by $`\phi`$ on compact supports preserves this bound, and (3) makes $`F_\sigma`$ Lipschitz on the closed old half from within. Such a Hilbert-valued function has a bounded Bochner derivative almost everywhere. After zero extension its distributional derivative is this density plus the endpoint jump atoms. Consequently the inner tensor convolution has an essentially bounded Bochner derivative given by convolving that density and the atoms with the bounded other input. The weighted inner function is continuous and has bounded derivative. Convolution with the outer $`L^1`$ input gives a continuous first derivative by translation continuity in $`L^1`$. Thus the exterior formula for $`H_\sigma`$ is $`C^1`$ near $`a`$ on both sides, irrespective of the old boundary values.

If some old endpoint value is nonzero, take $`m=0`$. Otherwise the two zero extensions are continuous on the line, including at zero by the row bound. Inspect their first old derivatives at $`a`$. When both vanish, the zero extensions are $`C^1`$ on the open intervals between integers, with bounded one-sided derivatives at zero. Inductively, if all old boundary derivatives through $`n-1`$ vanish, the profiles are $`C^{n-1}`$ on these unit intervals with bounded one-sided derivatives through that order. For $`n\ge2`$ the distributional identity $`D^n(F*G)=DF*D^{n-1}G`$ gives on open unit intervals

**(4)**

```math
(F*G)^{(n)}
=F'_{\rm pw}*G^{(n-1)}_{\rm pw}
 +\sum_{k\in\mathbb Z}\sum_{j=0}^{n-2}
 F^{(n-1-j)}_{\rm pw}(\,\cdot-k)\otimes[G^{(j)}_{\rm pw}]_k .
```

Here derivatives are ordinary on the cells, the bracket is the right limit minus the left limit, and the outer factor $`F`$ is continuous. Formula (4) follows by expanding $`D^{n-1}G`$ into its piecewise density and the derivatives of its jump atoms. Extra distributions at integer sums vanish on the open cells. The regular convolution is continuous by translation of $`F'_{\rm pw}`$ in $`L^1`$, and all terms have one-sided limits. The inner weight is affine on each cell. Applying (4) successively to the inner and outer convolutions gives a $`C^n`$ exterior expression for $`H_\sigma`$ throughout the cell containing $`a`$, and hence the next old derivative of the row at $`a`$. The multiplier $`\sqrt{1-s}`$ and its reciprocal are smooth and nonzero near $`a`$, so vanishing through a given order is identical for the rows and raw profiles.

If this process never stopped, let $`m_j(f)`$ denote the supremum norm of the ordinary cell derivatives. Fix $`B_0\ge1`$ bounding the actual zeroth and first norms of the two profiles. Assume $`m_j(F_\sigma)\le B_0 L^j j!`$ through $`n-1`$, with $`L\ge1`$. In (4) the first coefficient $`\|F'_{\rm pw}\|_1`$ is fixed before $`L`$ is chosen. There are boundedly many integer knots on the fixed supports, the orders in each jump product add to $`n-1`$, and $`\sum_{j=0}^t j!(t-j)!\le3t!`$. Thus an inner convolution at order $`k\ge2`$ costs at most $`C L^{k-1}(k-1)!`$ through $`k=n-1`$. Multiplication by $`\phi`$ adds at most $`k`$ times the preceding derivative to a bounded multiple of the current derivative. The weighted inner derivatives at order $`j\le n-1`$ are consequently bounded by $`C' L^j j!`$. A second use of (4) gives $`m_n(V_\sigma)\le C'' L^{n-1}(n-1)!`$, independently of $`L,n`$. On the old band differentiate $`\lambda(1-s)F_\sigma=V_\sigma`$. Since $`1-s\ge1-a`$, the new bound on $`m_n(F_\sigma)`$ is at most $`(nB_0+C''/\lambda)L^{n-1}(n-1)!/(1-a)`$. All the old jets at $`a`$ join to zero by the supposition, so this controls the full open cell $`(0,1)`$. A fixed sufficiently large $`L`$ closes the induction. Taylor's theorem makes the profiles analytic on $`(0,1)`$. Their vanishing on $`(a,1)`$ forces zero trace, a contradiction.

The finite stopping order therefore exists. At this order the exterior field is $`C^m`$ across $`a`$ and the old stationary row gives, in Hilbert norm,

**(5)**

```math
H_\sigma(a+t)=\frac{t^m}{m!}v_\sigma+o(t^m),\qquad
Z(\sigma(a-t),\cdot)=\frac{(-t)^m}{\lambda m!}v_\sigma+o(t^m).
```

## A prescribed exterior direction

Choose a sign with $`v_\sigma\ne0`$ and a fixed old same-sign $`g`$ for which $`u=Z_g`$ has $`\langle v_\sigma,u\rangle\ne0`$. Such $`u`$ exist by density in $`E_\sigma`$. On its new sign half choose the unit exterior function

```math
e_h(\sigma(a+t))=\sqrt{2m+1}\,h^{-m-1/2}t^m,\qquad 0\lt t\lt h ,
```

zero elsewhere. Under the rank-one shear $`I+\epsilon e_h\langle g,\cdot\rangle`$ the new factor is exactly $`Z+\epsilon Y`$. Its two summands are orthogonal, $`\|Y\|^2=2\|u\|^2`$, and $`\langle W,Y\rangle=2\langle\int e_h(\sigma s) H_\sigma(s)\,ds,u\rangle`$. The integral is $`h^{m+1/2}v_\sigma/[m!\sqrt{2m+1}]+o(h^{m+1/2})`$. The diagonal energy of $`Y/\|Y\|`$ is $`O(h)`$ by the strip bound. The larger eigenvalue of the real $`2`$-by-$`2`$ compression with first diagonal $`\lambda`$ gives the asymptotic formula for the maximum over $`\epsilon`$,

**(6)**

```math
\sup_\epsilon \mathcal Q(Z+\epsilon Y)-\lambda
=\frac{2|\langle v_\sigma,u\rangle|^2}
{\lambda(2m+1)(m!)^2\|u\|^2}\,h^{2m+1}+o(h^{2m+1}).
```

The positivity in (6) uses a single fixed old direction. Different old directions may be needed to approach the full coefficient in (1).

## All sign-preserving exterior graphs

Write $`T=(D\otimes I)Z`$, $`Y=(D\otimes I+I\otimes D)Z`$ and $`V=(D\otimes D)Z`$. The expanded factor is $`Z+Y+V`$, with orthogonal old, single-exterior and double-exterior pieces. Put $`y_\sigma=\|(D_\sigma\otimes I)Z\|`$, where $`D_\sigma`$ is $`D`$ on the old sign $`\sigma`$ and zero on the other, and $`y^2=\sum_\sigma y_\sigma^2`$. Then $`\|Y\|^2=2y^2`$. The rows of $`T`$ on the new sign lie in $`E_\sigma`$, by tensor approximation, giving $`\langle W,Y\rangle=2\sum_\sigma\langle H_\sigma,T_\sigma\rangle`$ as integrals over the new strips. Here $`T_\sigma`$ is the corresponding restriction of $`T`$.

For the mixed part $`V_{\rm mix}`$ one has

**(7)**

```math
\|V_{\rm mix}\|^2\le 2M y_+^2 y_-^2\le (M/2)y^4 .
```

Indeed sum the product bound over $`x=D_+^*e_i`$, $`y'=D_-^*d_j`$ for orthonormal bases of the new halves. Parseval identifies the two sums of marginal masses with $`y_+^2,y_-^2`$, and antisymmetry supplies the second orientation. This proof applies to all bounded $`D`$. Equal-sign entries of $`V`$ pair to zero with $`W`$, so $`|\langle W,V\rangle|\le\|\mathbf1_{S_h^2}W\|\sqrt{M/2}\,y^2=o(1)y^2`$ uniformly in $`D`$. Set $`k_h^2=\sum_\sigma\int_0^h\|H_\sigma(a+t)\|^2dt`$. The objective of the new unnormalized factor minus $`\lambda`$ times its trace is at most

**(8)**

```math
4 k_h y-(2\lambda-o(1))y^2-(\lambda-O(h))\|V\|^2 .
```

Here the strip compression bounds the entire quadratic remainder on $`Y+V`$ by $`O(h)(2y^2+\|V\|^2)`$. In particular a large pure exterior component still has a nonpositive net coefficient for small $`h`$. A nonpositive numerator gives no improvement. For a positive numerator the new squared norm is at least one, so maximizing the upper quadratic in $`y`$ gives a quotient gain at most $`(2/\lambda+o(1))k_h^2`$.

For the lower bound choose $`\tilde v_\sigma`$ in the range of $`g\mapsto Z_g`$ from its own sign, approximating $`v_\sigma`$ to arbitrary fixed accuracy. On each new strip use $`D`$ so that $`T(\sigma(a+t),\cdot)=t^m\tilde v_\sigma/(\lambda m!)`$. A fixed preimage of $`\tilde v_\sigma`$ defines this rank-one map on that sign. Now $`\|D\|=O(h^{m+1/2})`$, $`\|V\|=O(h^{2m+1})`$ and the trace tends to one. The contribution from $`\langle W,V\rangle`$ is $`o(h^{2m+1})`$ by (7). The remaining leading numerator is $`4\sum_\sigma\langle H_\sigma,T_\sigma\rangle-2\lambda y^2`$. Using (5), its coefficient at $`h^{2m+1}`$ is

```math
\frac{2}{\lambda(2m+1)(m!)^2}
\sum_\sigma\big(\|v_\sigma\|^2-\|v_\sigma-\tilde v_\sigma\|^2\big).
```

Take the lower limit in $`h`$ before letting the fixed approximation errors tend to zero. Equation (5) also gives $`k_h^2/h^{2m+1}\to\sum_\sigma\|v_\sigma\|^2/[(2m+1)(m!)^2]`$. This proves the first part of (2), including the two-direction assertion. The two signed row spaces need not be orthogonal.

## Cropping the old bandwidth

Let $`S=I_a\setminus I_{a-h}`$, and let $`p_\sigma`$ be the marginal mass in its sign $`\sigma`$. Put $`p=p_++p_-`$. From (5),

```math
p=\frac{h^{2m+1}(\|v_+\|^2+\|v_-\|^2)}
{\lambda^2(2m+1)(m!)^2}+o(h^{2m+1}).
```

The part $`Z_{SS}`$ with both coefficients in $`S`$ has $`\|Z_{SS}\|^2=o(h^{2m+1})`$. Indeed $`t^{-m}Z(\sigma(a-t),\cdot)`$ converges to a fixed Hilbert vector, and the norm of that fixed vector restricted to the shrinking second strip tends to zero. The mixed part satisfies $`\|(Z_{SS})_{\rm mix}\|\le\sqrt{2M p_+p_-}=O(h^{2m+1})`$ by the same orthonormal-basis sum as (7). Therefore $`\langle W,Z_{SS}\rangle=o(h^{2m+1})`$ because $`\|\mathbf1_{S^2}W\|\to0`$.

The discarded orthogonal projection $`Y=Z-P_{a-h}^{\otimes2}Z`$ has $`\|Y\|^2=2p-\|Z_{SS}\|^2`$. Stationarity on each old sign gives $`\langle W,Y\rangle=2\lambda p-\langle W,Z_{SS}\rangle`$. Also $`0\le\langle C_A Y,Y\rangle\le O(h)\|Y\|^2`$. The retained numerator is $`\lambda-4\lambda p+o(h^{2m+1})`$ and its squared norm is $`1-2p+o(h^{2m+1})`$. Their ratio proves the second part of (2).
