# One-sided bandwidth derivatives of the Toeplitz SOS multiplier

**English** · [简体中文](toeplitz-bandwidth-shape.zh-CN.md)

> This earlier note gives supporting results. The later proof establishes unconditional convergence of the bandwidth ratio. [Limiting bandwidth theorem](toeplitz-sos-threshold-selection.md)

For real Toeplitz matrices of order $`n`$ and half-bandwidth $`b`$, let $`\gamma_{n,b}`$ be the least multiplier $`\lambda`$ for which $`\lambda(\|X\|_F^2\|Y\|_F^2-\langle X,Y\rangle_F^2)-\|[X,Y]\|_F^2/2`$ is a sum of squares. As $`n\to\infty`$ and $`b/n\to a\lt 1`$, these multipliers tend to a continuous nondecreasing function $`\gamma(a)`$. The threshold for the original polynomial is at height one. We derive both one-sided derivatives of $`\gamma`$ in a neighborhood of this height. The formula involves only the endpoint densities of exact dual optimizers and applies at arbitrary rank. [Continuum variational theorem](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-sos-bandwidth-limit.md)

An optimizer whose mixed covariance is strictly positive almost everywhere on the product of its active set with itself forces strict increase at every larger bandwidth. We also construct feasible duals of every finite rank with positive objective and zero exterior coupling. Their objectives lie below one.

## The boundary formula

Put $`I_a=[-a,a]`$, $`V_a=L^2(I_a;\mathbb R)`$. Identify $`\bigwedge^2 V_a`$ isometrically with antisymmetric tensors, sending $`f\wedge g`$ to $`(f\otimes g-g\otimes f)/\sqrt2`$. The Hilbert–Schmidt operator $`T(f)`$ on $`L^2(0,1)`$ has kernel $`f(r-t)/\sqrt{1-|r-t|}`$, with $`f`$ extended by zero. Let $`C_a`$ be the bounded natural commutator Gram, so its value on $`f\wedge g`$ is $`\|[T(f),T(g)]\|_{\rm HS}^2/2`$. A dual is a positive trace-class operator $`B`$ on the wedge which annihilates in trace pairing every bounded symmetric quadratic relation vanishing on decomposable wedges. The supremum of $`\operatorname{tr}(C_a B)`$ over duals of trace one is $`\gamma(a)`$. Finite coefficient compressions suffice for this supremum. This description allows all Plücker relations.

Set

```math
u_*=\max\{4(1-\sqrt{3/5}),\ \log(5/2),\ 3/4\}\lt 1 .
```

Fix $`0\lt a\lt 1`$ with $`\lambda=\gamma(a)\gt u_*`$. Write $`\mathcal O_a`$ for the set of trace-one maximizers. For a factorization $`B=\sum_j z_j z_j^*`$, use the isometric antisymmetric kernels $`z_j(s,t)`$ and define the one-coordinate density, initially almost everywhere, by

```math
m_B(s)=\sum_j\int_{I_a}|z_j(s,t)|^2\,dt,\qquad \int_{I_a}m_B(s)\,ds=1.
```

This density depends only on $`B`$: its integral against any bounded function $`f`$ is the trace of $`B`$ against the compression of multiplication by $`f(s)`$ on tensors. Each optimizer has a continuous representative of $`m_B`$ up to both endpoints, using the limits from inside $`I_a`$. Define $`d_a(B)=2\lambda[m_B(-a)+m_B(a)]`$.

**Theorem.** The optimizer set is nonempty. Both ordinary one-sided derivatives exist and satisfy

```math
\lim_{h\downarrow0}\frac{\gamma(a+h)-\gamma(a)}h=\max_{B\in\mathcal O_a} d_a(B),
\qquad
\lim_{h\downarrow0}\frac{\gamma(a)-\gamma(a-h)}h=\min_{B\in\mathcal O_a} d_a(B).
```

If any optimizer has positive density at either endpoint, every larger band has strictly larger multiplier. If $`a`$ is the left endpoint of a nontrivial unit-level interval, every old optimizer has zero density at both endpoints and $`1-\gamma(a-h)=o(h)`$. The derivative formula also covers a tangential crossing through level one.

## Compactness for moving intervals

We record how the fixed-band compactness proof gives the uniformity used below. In a fixed ambient wedge (or on the coefficient circle of that proof), let $`a_j\to a`$ and let $`B_j`$ be trace-one duals on $`I_{a_j}`$ with objectives tending to $`\lambda=\gamma(a)\gt u_*`$. Extend them by zero. They form a relatively trace-norm compact sequence, and all limits belong to $`\mathcal O_a`$.

Indeed choose $`a\lt a'\lt 1`$ and a smooth cutoff supported in $`I_{a'}`$ equal to one on a neighborhood of $`I_a`$. It equals one on $`I_{a_j}`$ eventually. The low- and high-frequency estimates in the compactness proof give a finite-rank projection $`P_N`$ independent of $`j`$ and an error $`e_N\to0`$ at fixed cutoff such that

```math
\limsup_j\operatorname{tr}((I-P_N)B_j)
\le\frac{\gamma(a')-\lambda+e_N}{\gamma(a')-u_*}.
```

Here the low-frequency image has objective at most $`\gamma(a')`$ times its mass and the high-frequency image at most $`u_*`$ times its mass. Their masses sum to at most one. The norm comparison is uniform for profiles supported where the cutoff equals one. Finite coefficient compressions give the same inequalities for trace-class tests. First take $`a'`$ close to $`a`$ using continuity of $`\gamma`$, then take $`N`$ large. The denominator stays at least $`\lambda-u_*\gt 0`$. An arbitrarily small trace tail gives relative compactness, since $`\|B-P_NBP_N\|_1\le 2\sqrt{\operatorname{tr}((I-P_N)B)}`$ for positive $`B`$ of trace one. A limit is supported on the wedge of $`I_a`$ by first testing the projection outside $`I_{a+\epsilon}`$ for each $`\epsilon\gt 0`$. Its trace, dual feasibility and objective pass to the limit, the last using the common bounded Gram on any fixed larger band. In particular $`\mathcal O_a`$ is nonempty and compact. The same argument applies at all nearby widths because their multipliers exceed $`u_*`$. [Fourier window estimates and the complex multiplier bound](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-dual-compactness.md)

## Continuous rows of an optimizer

Choose an ambient interval $`I_A`$ with $`a\lt A\lt 1`$ containing all nearby bands. Fix an orthonormal basis $`(v_j)`$ of the ambient wedge. Use $`z_j=B^{1/2}v_j`$ after zero extension, write $`Z(s,t)=(z_j(s,t))_j`$ and regard $`Z(s)=Z(s,\cdot)`$ as a vector in $`\mathcal D=L^2(I_A;\ell^2)`$. Thus $`m_B(s)=\|Z(s)\|^2`$. Write $`W=(C_A\otimes I)Z`$, meaning that $`C_A`$ acts on each column. For clarity, its row formula is

```math
W(s,t)=\int K(s,t,u,s+t-u)\,Z(u,s+t-u)\,du,\qquad
K(s,t,u,v)=\frac{\sigma(s,t)\sigma(u,v)\min_{x\in\{s,t,u,v\}}\{|x|,1-|x|\}}
{2\sqrt{(1-|s|)(1-|t|)(1-|u|)(1-|v|)}} .
```

Here $`\sigma(s,t)`$ is $`1`$ for $`s\gt 0\gt t`$, $`-1`$ for $`t\gt 0\gt s`$, and zero otherwise. In the integral all four slots belong to $`I_A`$. This is the fixed-sum fiber formula for the commutator Gram with the stated tensor normalization. Its sign changes meet a zero of the numerator, so $`K`$ is continuous on the compact four-dimensional cube.

The row map $`Z\mapsto W`$ is bounded from tensor $`L^2`$ into $`C(I_A;\mathcal D)`$. For fixed $`s`$, apply Cauchy–Schwarz in the integral in $`u`$ and then change from $`(t,u)`$ to $`(s+t-u,u)`$. This gives $`\sup_s\|W(s)\|\le\sqrt{2A}\|K\|_\infty\|Z\|_2`$. Continuity follows first for finite-column continuous inputs compactly supported in the open square, by dominated convergence, then for every input by that bound and density.

Let $`E`$ be the closed span in $`\mathcal D`$ of $`Z_f=\int_{I_a}f(r)Z(r)\,dr`$ for $`f\in V_a`$. For an optimizer,

```math
\lambda Z(s)=P_E W(s)\quad\text{for almost every }s\in I_a .
```

To prove the identity, push $`B`$ by the exterior square of $`I+\epsilon D`$ for any bounded real coefficient map $`D:V_a\to V_a`$. Pushforwards preserve dual feasibility because relations pull back to relations. The objective minus $`\lambda`$ times the trace has maximum zero at $`\epsilon=0`$. Its derivative gives $`\langle (D\otimes I+I\otimes D)Z,W-\lambda Z\rangle=0`$. Antisymmetry makes the two terms equal. Taking $`Dg=\langle f,g\rangle k`$ for arbitrary $`f,k`$ yields $`\langle Z_f,W(s)-\lambda Z(s)\rangle=0`$ almost everywhere. Separability and the definition of $`E`$ give the identity. The input $`Z(s)`$ is in $`E`$ almost everywhere by the same orthogonality argument. Projection onto $`E`$ already removes second coordinates outside the old band.

Use the displayed identity to define the continuous rows on the closed old interval. In any convergent subsequence of optimal $`B_j`$ at $`a_j\to a`$, the canonical factors $`Z_j`$ converge in tensor $`L^2`$ to $`Z`$. Indeed $`B_j^{1/2}\to B^{1/2}`$ in operator norm by continuity of the positive square root. The factors, all of Hilbert–Schmidt norm one, then converge weakly in Hilbert–Schmidt space by density of finite-rank tests. Equality of their norms with the limit norm gives strong convergence. The row bound gives $`W_j\to W`$ uniformly in $`s`$. The projections $`P_{E_j}`$ are contractions and $`\gamma(a_j)\to\lambda\gt 0`$, so the continuous $`Z_j`$ have a common modulus of continuity on their own closed intervals. On each compact interior interval, $`L^2`$ convergence and this common modulus imply uniform convergence of the rows. Comparing each moving endpoint with a point a fixed distance inside $`I_a`$, and then letting that distance decrease to zero, gives $`Z_j(\pm a_j)\to Z(\pm a)`$. Consequently the values $`d_a`$ attain both extrema on $`\mathcal O_a`$.

## Removing and copying boundary strips

Let $`c`$ denote a current width near $`a`$, let $`Z`$ be an optimal factor there, and put $`\lambda_c=\gamma(c)`$ and $`M_c=m_B(-c)+m_B(c)`$. If a wedge has at least one coordinate in a measurable set $`S\subset I_A`$ of length $`|S|`$, denote this wedge projection by $`Q_S`$. On each fixed-sum fiber $`s+t=d`$, its retained $`s`$ values have length at most $`2|S|`$. A row and column sum bound for the kernel on that fiber gives

```math
\|Q_S C_A Q_S\|\le 2|S|\,\|K\|_\infty .
```

In what follows the little-oh estimates hold for each fixed optimizer. They also hold along any sequence $`c\to a`$, $`h\downarrow0`$ of optimizers after taking the compact subsequence just established. The rows approaching either endpoint then form relatively compact sets in $`\mathcal D`$. Their squared integrals in the second coordinate over sets of length tending to zero tend uniformly to zero, by a finite-net argument. This applies to both $`Z`$ on its old band and $`W`$ on the ambient interval.

**Restriction.** Remove $`S=I_c\setminus I_{c-h}`$ and put $`Y=Q_S Z`$. The remaining factor $`Z-Y`$ is induced by coefficient projection. By antisymmetry and endpoint continuity,

```math
\|Y\|^2=2\int_S\|Z(s)\|^2\,ds-\|{\bf1}_{S\times S}Z\|^2=2hM_c+o(h).
```

The double-strip squared norm is $`o(h)`$ by the uniform absolute continuity just proved. The same bound holds for $`W`$ on that double strip. Hence

```math
\langle W,Y\rangle=2\int_S\langle W(s),Z(s)\rangle\,ds+o(h)
=2\lambda_c hM_c+o(h).
```

The compressed-operator bound gives $`\langle C_A Y,Y\rangle=O(h^2)`$. In pairings with factors we suppress the identity on the column index. The commutator objective of $`Z-Y`$ divided by its squared norm is therefore $`\lambda_c-2\lambda_c hM_c+o(h)`$.

**Extension.** Send a coefficient function on $`I_c`$ to itself on $`I_c`$, and on the two outer strips $`S'=I_{c+h}\setminus I_c`$ copy its values from the adjacent inner strips by translation through $`+h`$ or $`-h`$. Explicitly the source point for $`s\in S'`$ is $`\tau(s)=s-h\,\operatorname{sgn}(s)`$. The map $`J`$ is bounded. Its exterior square gives an admissible factor $`Z+Y`$ on $`I_{c+h}`$ with $`Y`$ supported where at least one coordinate is in $`S'`$. On $`S'\times I_c`$ it equals $`Z(\tau(s),t)`$, and on $`S'\times S'`$ it equals $`Z(\tau(s),\tau(t))`$. The first piece and its transpose have total squared norm $`2hM_c+o(h)`$, and the double-strip squared norm is $`o(h)`$. In particular $`\|Z+Y\|^2=1+2hM_c+o(h)`$. For the energy cross term,

```math
\langle W,Y\rangle
=2\int_{S'}\langle W(s),Z(\tau(s))\rangle\,ds+o(h)
=2\lambda_c hM_c+o(h).
```

In the last equality replace $`W(s)`$ by $`W(\tau(s))`$ using row continuity and then apply stationarity on $`I_c`$. The $`S'\times S'`$ error is $`o(h)`$ by Cauchy–Schwarz on the two double strips. Again the compressed-operator bound gives $`\langle C_A Y,Y\rangle=O(h^2)`$. The new Rayleigh quotient is $`\lambda_c+2\lambda_c hM_c+o(h)`$.

For the right derivative, extend any optimizer at $`a`$ and take the maximum, giving the claimed lower bound for the lower limit. In the opposite direction, choose optimizers at $`a+h`$, take a compact subsequence along an upper limit, and restrict to $`a`$. The endpoint convergence bounds this upper limit by the maximum at $`a`$. For the left derivative, restrict any optimizer at $`a`$ to $`a-h`$ to bound the upper limit by the minimum. Extending optimizers from $`a-h`$ to $`a`$, with the same compactness argument, bounds the lower limit from below by the minimum. These four comparisons prove the theorem.

## A test on the whole added band

Let $`b\gt a`$ with $`b\lt 1`$, choose the ambient interval to contain $`I_b`$, and keep an exact optimizer at $`a`$. Define the bounded operator from $`L^2(I_b\setminus I_a)`$ into the row space $`E`$ by

```math
\mathcal R e=P_E\int_{I_b\setminus I_a} e(s)\,W(s)\,ds .
```

Even at arbitrary dual rank the following lower bound holds:

```math
\gamma(b)\ \ge\ \frac{\lambda+\sqrt{\lambda^2+8\|\mathcal R\|_{\rm op}^2}}2 .
```

For a unit new direction $`e`$ and an old coefficient $`f`$ take $`Dg=e\langle f,g\rangle`$. The exterior square of the inclusion plus $`\epsilon D`$ gives exactly $`Z+\epsilon V`$ with $`V=(D\otimes I+I\otimes D)Z`$, because $`D`$ has rank one. Its old and new factors are orthogonal. Moreover $`\|V\|^2=2\|Z_f\|^2`$ and $`\langle W,V\rangle=2\langle\mathcal R e,Z_f\rangle`$. When $`Z_f\ne0`$, optimization over $`\epsilon`$ yields the top Rayleigh value on the two-dimensional span of $`Z,V`$. The second diagonal entry there is nonnegative by positivity of $`C_A`$. Replacing that entry by zero and taking the supremum over $`f`$ and $`e`$ proves the bound, since the $`Z_f`$ form a dense linear subspace of $`E`$. A strict gain produces a witness already on a finite coefficient subspace by trace-norm convergence of finite coefficient compressions.

Thus a unit plateau requires $`P_EW(s)=0`$ on the entire added open band for every old optimizer, by continuity. We next exclude this possibility for a class of optimizers at any rank.

## A support obstruction for positive mixed correlations

Use the positive label first in the mixed wedge, and put $`q(u,v)=Z(u,-v)`$ for $`0\lt u,v\lt a`$. Let $`S=\{(u,v):\|q(u,v)\|\gt 0\}`$ modulo null sets. The mixed covariance kernel $`X(x,y)=\langle q(x),q(y)\rangle`$ is determined almost everywhere by $`B`$. Positivity of $`B`$ as an operator does not imply a pointwise sign for $`X`$.

**Proposition.** Suppose $`\gamma(a)\gt 0`$ is attained by a trace-one dual for which $`X(x,y)\gt 0`$ for almost every $`(x,y)\in S\times S`$. Then $`\gamma(b)\gt \gamma(a)`$ for every $`a\lt b\lt 1`$. No rectangular support or reflection symmetry is required.

**Proof.** Suppose $`\gamma(a)=\gamma(b)=\lambda`$. Extend the optimizer by zero. It still attains the supremum on $`I_b`$, so its row stationarity identity holds on all of $`I_b`$. The set $`S`$ has positive area since the objective is positive and $`C_b`$ uses only mixed tensors. Let $`P,T,D`$ be the closed supports of the pushforwards of area restricted to $`S`$ under $`(u,v)\mapsto u,v,u-v`$, respectively. The positive row marginal is supported on $`P`$. Indeed, if its mixed row vanishes then $`\lambda\|Z(s)\|^2=\langle W(s),Z(s)\rangle=0`$ there, since $`W(s,t)=0`$ for $`s,t`$ of the same sign. Conversely an active mixed row has positive full row norm. The negative row marginal in magnitude has support $`T`$ by antisymmetry.

We claim

```math
(T+D)\cap(0,b)\subset P,\qquad (P-D)\cap(0,b)\subset T .
```

For the first inclusion take $`f={\bf1}_{(0,a)}`$ in the row identity. The scalar field $`\langle Z_f,W(s)\rangle=\lambda\langle Z_f,Z(s)\rangle`$ on $`0\lt s\lt b`$ is supported on $`P`$. Test it against a continuous nonnegative $`\psi`$ supported in $`(0,b)`$. In the fiber integral for $`W(s,-t)`$, the two input orientations give the same term by antisymmetry. Setting $`s=t+u-v`$, the resulting integral runs over $`(r,t),(u,v)\in S`$ with integrand

```math
2\,\psi(t+u-v)\,K(s,-t,u,-v)\,X((r,t),(u,v)).
```

Take the integrand as zero if $`s`$ lies outside $`(0,b)`$. The Jacobian is one. These products are integrable since $`K`$ is bounded and $`\|q\|`$ is integrable on the bounded square. Where $`\psi(t+u-v)\gt 0`$ the kernel factor is strictly positive, since the four magnitudes lie strictly between zero and one. By hypothesis the integral is positive whenever the product of the two restricted area measures gives positive mass to $`\{\psi(t+u-v)\gt 0\}`$. The pushforward of that product by $`t+u-v`$ has support $`T+D`$: every pair of support points has positive measure in all product neighborhoods, and the supports are compact. This proves the first inclusion. Interchanging the positive and negative labels yields the second, since the lag changes sign and both mixed orientations reverse together.

Let $`\alpha=\max P\le a`$. The portion of $`S`$ with $`u\gt \alpha-(b-a)/2`$ has positive area. Almost everywhere there, $`0\lt \alpha-(u-v)\lt b`$, using $`u\le\alpha`$ and $`0\lt v\le a`$. Its lag pushforward is a nonzero absolutely continuous measure by the change of coordinates $`(u,v)\mapsto(u-v,v)`$. Hence one can choose $`d_1\lt d_2`$ in $`D`$ with $`0\lt \alpha-d_1\lt b`$ and $`0\lt d_2-d_1\lt b-\alpha`$. The second inclusion gives $`\alpha-d_1\in T`$ and the first then gives $`\alpha+d_2-d_1\in P`$, contradicting maximality. This proves the proposition.

In particular, at a unit plateau every old optimizer has a set of pairs of positive product measure inside $`S\times S`$ on which the mixed covariance is zero or negative.

## Exact exterior cancellation for feasible duals

Fix $`1/2\lt c\lt d\lt a\lt b\lt 1`$, let $`J=(c,d)`$ and set $`U_J=L^2(J\cup(-J);\mathbb R)`$. Choose a nonzero real function $`f\in C_c^\infty(J)`$, extended by zero outside $`J`$. On mixed pairs with positive magnitude $`u`$ and negative magnitude $`v`$, define the raw profile and the corresponding normalized mixed wedge by

```math
w_{\rm raw}(u,v)=(\partial_u+\partial_v)[f(u)f(v)],\qquad
w(u,v)=\sqrt{(1-u)(1-v)}\,w_{\rm raw}(u,v)
\quad ((u,v)\in J^2).
```

Use zero for the normalized profile outside $`J^2`$. Here $`w`$ is in the isometric mixed block $`V_+\otimes V_-`$, with the positive label first. For any real lag $`\delta`$, the fundamental theorem of calculus gives

```math
\int_{\mathbb R}w_{\rm raw}(u,u-\delta)\,du
=\int_{\mathbb R}\frac{d}{du}[f(u)f(u-\delta)]\,du=0 .
```

Take a mixed output pair with one magnitude $`s\in(a,b)`$ and the other magnitude $`t\in J`$. All four magnitudes in any mixed kernel entry touching $`w`$ exceed $`1/2`$, and $`s`$ is the largest. Thus the minimum of the four depths and four magnitudes is $`1-s`$. In mixed coordinates the natural row of $`C_b w`$ factors as a scalar depending on $`s,t`$ times the full raw lag integral above, with lag $`s-t`$ or $`t-s`$ according to the signs. The scalar is $`\sqrt{(1-s)/(1-t)}`$. Consequently the output is zero on the product of the added band and the old coefficient support. The argument still applies if $`t`$ is in any union of intervals in $`(1/2,a)`$.

The old objective is strictly positive. On $`J^2`$ the depth of a mixed pair with lag $`\delta`$ is $`1-\max(u,u-\delta)`$. Express the minimum of two depths as the integral of the product of their two level indicators. In the isometric mixed block this gives

```math
\langle C_a w,w\rangle=
\int_{\mathbb R}\int_0^\infty
\left|\int_{\mathbb R}
{\bf1}_{\{r\lt 1-\max(u,u-\delta)\}}
w_{\rm raw}(u,u-\delta)\,du\right|^2dr\,d\delta .
```

For each lag at which the raw profile is nonzero, its cumulative integral in $`u`$ is nonzero on an interval of thresholds. As $`r`$ varies over positive values, the indicator traverses all thresholds across the support, since that support has $`\max(u,u-\delta)\lt 1`$. The inner squared integral therefore has positive integral in $`r`$ for those lags. Such lags have positive measure because $`w_{\rm raw}\ne0`$, as follows by evaluating it where $`u=v`$ and $`f(u)f'(u)\ne0`$ and using continuity.

To complete the mixed wedge to a Plücker dual, put $`p(u)=\sqrt{1-u}f(u)`$ and $`q(u)=\sqrt{1-u}f'(u)`$. These two functions are linearly independent on $`J`$. The normalized mixed wedge is $`p\otimes q+q\otimes p`$ in the two sign copies, so it has Schmidt rank two. Write $`w=s_1 x_1\wedge y_1+s_2 x_2\wedge y_2`$, with $`x_i`$ positive and $`y_i`$ negative coefficient profiles, both orthonormal families supported on the corresponding copies of $`J`$. The simple wedge

```math
z=(x_1+y_2)\wedge(s_1y_1-s_2x_2)
```

has mixed part $`w`$ and same-sign remainder. Thus $`B=zz^*/\|z\|^2`$ is a trace-one feasible dual. The natural commutator Gram annihilates the same-sign remainder, so $`B`$ has positive objective and $`C_b(\operatorname{ran}B)`$ vanishes on added labels paired with coefficients in $`U_J`$.

This also gives zero coupling against every Plücker-admissible off-diagonal block in the full one-direction extension test. Fix a unit $`e\in V_b\ominus V_a`$. If a positive feasible extension has leading block $`B`$, its block $`L:V_a\to\bigwedge^2 V_a`$ from $`V_a\wedge e`$ to the old wedge has range in $`\operatorname{ran}B\subset\bigwedge^2 U_J`$ by positivity. The Plücker relation on $`u,v,r,e`$ for $`u,v\in U_J`$ and $`r\perp U_J`$ forces $`\langle u\wedge v,Lr\rangle=0`$. The other two terms pair wedges having one coefficient in $`U_J^\perp`$ with vectors in $`\bigwedge^2 U_J`$. This proves $`Lr=0`$. On $`U_J`$ the pairing of $`L`$ with the old-to-new commutator block vanishes by the preceding calculation. The coupling therefore vanishes for every $`e`$ and every admissible $`L`$.

For any integer $`k\ge1`$, choose $`k`$ disjoint intervals contained in $`(1/2,a)`$ and average their trace-one rank-one duals. Their coefficient supports are orthogonal, so the average has rank $`k`$. It retains positive objective and zero exterior coupling for every $`a\lt b\lt 1`$, using the same calculation with $`U_J`$ replaced by the union of the signed intervals. These duals are mixtures of simple-wedge tests and have objective strictly below one by the strict simple-wedge bound on fixed bands. [Simple-wedge bound](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-unit-level-duals.md)

## Remaining question

The boundary and exterior tests reduce a possible unit plateau to optimizing duals with vanishing boundary density and projected exterior coupling and with mixed correlations outside the strict positivity condition. The cancellation examples show that feasibility, positive objective and high rank alone allow zero exterior coupling. Whether this cancellation can persist at the unit optimum, or whether the finite-order signs select a unique limit inside a plateau, remains open. Accordingly the unconditional limit of the largest SOS bandwidth divided by $`n`$ remains unresolved.
