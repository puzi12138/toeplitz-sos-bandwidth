# Boundary identities for optimal Toeplitz sum-of-squares duals

**English** · [简体中文](toeplitz-optimizer-boundary-identities.zh-CN.md)

> This earlier note gives supporting results. The later proof establishes unconditional convergence of the bandwidth ratio. [Limiting bandwidth theorem](toeplitz-sos-threshold-selection.md)

Let $`\gamma(a)`$ be the continuous sum-of-squares multiplier for real Toeplitz matrices at half-bandwidth ratio $`a`$. A nontrivial interval with $`\gamma=1`$ can obstruct the passage from convergence of the finite multipliers to convergence of the maximal SOS bandwidth ratio. We show that the full-lag cancellation in the known exterior-decoupled examples cannot occur for any optimizer on such an interval. We also bound the second-order approach to the interval from below and treat extensions that keep the old dual block fixed.

## The optimizer and its two lag integrals

Set $`I_a=[-a,a]`$, $`V_a=L^2(I_a;\mathbb R)`$ and $`\omega_s=1-|s|`$. For $`f\in V_a`$, extended by zero, form the Hilbert–Schmidt operator $`T_f`$ on $`L^2(0,1)`$ with kernel $`f(r-t)/\sqrt{\omega_{r-t}}`$. The multiplier $`\gamma(a)`$ is the least $`\lambda`$ for which $`\lambda\|f\wedge g\|^2-\|[T_f,T_g]\|_{\rm HS}^2/2`$ is SOS on every finite-dimensional real coefficient subspace. It is the supremum of $`\operatorname{tr}(C_a B)`$ on positive trace-one wedge operators $`B`$ annihilating all bounded Gram relations that vanish on simple wedges. Here $`C_a`$ is the natural half-commutator Gram. This optimization tests all Plücker relations. [Continuum variational theorem](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-sos-bandwidth-limit.md)

Take $`0\lt a\lt 1`$ and any such dual attaining $`\lambda=\gamma(a)\gt 0`$. Attainment is known throughout a neighborhood of height one, in particular at every $`a`$ with $`\gamma(a)=1`$. Factor $`B=\sum_j z_jz_j^*`$ and represent its columns as the vector-valued antisymmetric tensor $`Z(s,t)=(z_j(s,t))_j`$. The isometry sends $`f\wedge g`$ to $`(f\otimes g-g\otimes f)/\sqrt2`$, so $`\|Z\|_2^2=1`$. Work in a fixed larger interval $`I_A`$ with $`A\lt 1`$. Write $`W=C_A Z`$, with the identity acting on the column index. The row variational equation gives continuous representatives of $`W(s,\cdot)`$ on $`I_A`$ and $`Z(s,\cdot)`$ on the closed old band, satisfying $`\langle W(s,\cdot),Z(s,\cdot)\rangle=\lambda m_B(s)`$, where $`m_B(s)=\|Z(s,\cdot)\|^2`$. More precisely $`\lambda Z(s,\cdot)`$ is the orthogonal projection of $`W(s,\cdot)`$ onto the closed span of the old rows. This follows by varying the coefficients by arbitrary rank-one maps. The row map $`Z\mapsto C_AZ`$ is bounded from tensor $`L^2`$ into continuous $`L^2`$ rows. The kernel numerator is at most $`|s|`$, so the same fiberwise Cauchy–Schwarz bound yields $`\|Z(s,\cdot)\|\le C_{A,\lambda}|s|`$. [Row equation and boundary variation](toeplitz-bandwidth-shape.md)

Write

```math
v(s,t)=\frac{Z(s,t)}{\sqrt{\omega_s\omega_t}},\qquad
q(u,w)=\sqrt2\,v(u,-w)\quad(0\lt u,w\lt a).
```

Extend both functions by zero. Put

```math
N=\iint\omega_s\omega_t\|v(s,t)\|^2\,ds\,dt=1,\qquad
L_B=\iint(\omega_s+\omega_t)\|v(s,t)\|^2\,ds\,dt,\qquad T_B=\|v\|_2^2 .
```

On a common lag $`d`$ use $`(u,w)=(u,u-d)`$ and $`(p,t)=(p,p-d)`$ and the measure $`du\,dp\,dd`$. Let $`\alpha`$ be the minimum of the four magnitudes $`u,w,p,t`$ and $`\beta`$ the minimum of their four depths $`1-u,1-w,1-p,1-t`$. The half-commutator objective $`H=\lambda`$ is the integral of $`\min(\alpha,\beta)\langle q(u,w),q(p,t)\rangle`$. The two opposite boundary intervals on this lag each have overlap $`\min(\alpha,\beta)`$. Define $`R_{\rm lo}`$ and $`R_{\rm hi}`$ by replacing the length in this integral by $`\mathbf1_{\alpha\le\beta}`$ and $`\mathbf1_{\alpha\gt \beta}`$, respectively. Adding the largest and smallest magnitudes on the common lag gives $`\alpha-\beta=u+t-1`$. Ties have measure zero. Thus

```math
R_B=R_{\rm lo}+R_{\rm hi}
=\int_{\mathbb R}\left\|\int_{\mathbb R}q(u,u-d)\,du\right\|^2\,dd .
```

The integrals exist for $`L^2`$ factors by Cauchy–Schwarz on bounded fibers. A change of factorization leaves these pairings unchanged.

## Two affine variations at a fixed bandwidth

**Theorem.** Put $`D_B=2\lambda[m_B(a)+m_B(-a)]`$. Every attained positive optimizer satisfies

```math
R_{\rm lo}=(1-a)D_B,\qquad R_B=\lambda L_B-(2a-1)D_B.
```

These identities apply to each optimizer, including when different optimizers give different one-sided derivatives of the optimized multiplier.

Both trial families below are exterior squares of bounded coefficient maps. Apply the same change of magnitude on each sign to the raw coefficient, with its stated scalar amplitude, and multiply by the square root of the target depth to restore normalized coordinates. These maps preserve dual feasibility. Let $`c=a+O(h)`$ be the moved endpoint and $`Z_h`$ the transformed normalized factor. As $`h\to0`$, $`Z_h\to Z`$ in tensor $`L^2`$ by strong continuity of translations and dilations and bounded multiplication. Its rows within $`O(|h|)`$ of either endpoint, from inside, converge in $`L^2`$ to the corresponding row $`Z(\pm a,\cdot)`$. Indeed the old first coordinate tends to $`\pm a`$ and the second slot undergoes a uniformly bounded weighted change of variable converging strongly to the identity. Also $`C_A Z_h\to W`$ uniformly in the first coordinate.

If $`c\gt a`$, trim the moved factor to $`I_a`$. If $`c\lt a`$, copy the adjacent inner strips of width $`a-c`$ into the vacant outer strips by translation, keeping the old part. Both operations act on normalized coefficients. Their correction to the trial objective minus $`\lambda`$ times its trace is

```math
-D_B(c-a)+o(|h|).
```

Indeed, for strip width $`\ell=|c-a|`$ the squared mass of the added or deleted tensors is $`2\ell[m_B(a)+m_B(-a)]+o(|h|)`$. Their inner product with $`C_AZ_h`$ is $`2\ell\lambda[m_B(a)+m_B(-a)]+o(|h|)`$ by the endpoint row limits. The double-strip pieces have squared norm $`o(|h|)`$ by uniform absolute continuity in the second coordinate for rows approaching the two limits. On each fixed-sum fiber the region meeting the two strips in at least one slot has length at most $`4\ell`$. Its compressed Gram has norm $`O(\ell)`$ by the bounded kernel, so the strip self-energy is $`O(h^2)`$. Expanding trace and energy gives the correction with the respective signs for restriction and copying. Optimality of the moved factor is unnecessary.

First translate both magnitudes by $`h`$, with amplitude one on raw coefficients. Delete labels of magnitude at most $`|h|`$ before translating to avoid a sign crossing. Their discarded raw squared mass is $`O(|h|^3)`$ by the bound at the origin; their effect on bounded energy pairings is $`o(|h|)`$ by Cauchy–Schwarz. The metric becomes $`N-hL_B+h^2T_B`$ up to $`o(|h|)`$. The new kernel length is $`\min(\alpha+h,\beta-h)`$, so the half-commutator objective becomes $`H+h(R_{\rm lo}-R_{\rm hi})+o(|h|)`$. Indeed the branch error is at most $`2|h|`$ on $`|u+t-1|\le2|h|`$ and zero elsewhere. On each lag every row and column meets the strip in length at most $`4|h|`$, giving operator error $`O(h^2)`$. Here $`c=a+h`$. After returning to $`I_a`$ the trial objective minus $`\lambda`$ times the trace is nonpositive for either sign of $`h`$ and vanishes at zero. Its linear term gives

```math
D_B=\lambda L_B+R_{\rm lo}-R_{\rm hi}.
```

Next dilate both magnitudes by $`1+h`$ and multiply each raw coefficient by $`1/(1+h)`$. Put $`r=(1+h)^{-1}-1`$. Changing variables gives metric $`N+rL_B+r^2T_B`$ and commutator length $`\min(\alpha,\beta+r)`$. The four raw coefficient factors supply $`(1+h)^{-4}`$, the three fiber variables supply $`(1+h)^3`$, and the physical length supplies $`1+h`$. The two-variable metric has the same total scaling. The branch estimate yields energy $`H+r R_{\rm hi}+O(h^2)`$. Here $`c=(1+h)a`$. Returning to the old band and using both signs gives $`aD_B=\lambda L_B-R_{\rm hi}`$. Combining these identities proves the theorem.

If $`\gamma(a)=\gamma(b)=\lambda\gt 0`$ with $`a\lt b\lt 1`$, every old optimizer has $`D_B=0`$: otherwise copying outer strips gives a strict gain inside $`I_b`$. Consequently $`R_{\rm lo}=0`$ and $`R_B=\lambda L_B\gt 2\lambda`$. The strict inequality follows from $`N=1`$ and $`\omega_s+\omega_t\gt 2\omega_s\omega_t`$ almost everywhere. Thus no positive plateau optimizer at any rank has the full-lag cancellation $`R_B=0`$ of the exterior-decoupled examples. For $`a\gt 1/2`$, the weaker bound $`R_B\le2\lambda`$ already forces positive endpoint density and strict increase on every larger band. Vanishing projected exterior couplings have yet to be shown to imply such a lag bound.

## An implication for nonnegative mixed covariances

Suppose the mixed covariance $`\langle q(u,w),q(p,t)\rangle`$ is nonnegative on almost all common-lag triples in the low branch $`\alpha\le\beta`$. If $`q`$ is nonzero on a set of positive area in $`u+w\lt 1`$, then $`R_{\rm lo}\gt 0`$. Indeed for a positive measure of lags the fiber has a positive-measure set of such nonzero values. Two points from this set give $`\alpha\lt \beta`$ because $`u+t`$ is the mean of $`u+w`$ and $`p+t`$. A separable real Hilbert space minus the origin is covered by countably many sets on each of which every pair has strictly positive inner product (use small balls away from zero). On each such fiber one set is met in positive measure. Its Cartesian square contributes strictly positively and the rest of the low branch has nonnegative contribution. Fubini gives the claim. In particular the sign condition holds if the covariance is nonnegative almost everywhere on the full product of active sets: the essential range of $`q`$ then has pairwise nonnegative inner products by continuity of the inner product.

Hence a plateau under this nonnegativity assumption requires $`q=0`$ almost everywhere on $`u+w\lt 1`$. The row stationarity identity then kills all signed coefficient rows of magnitude below $`1-a`$: the mixed component vanishes on such a row, and the commutator has only mixed components. If $`a`$ is the left endpoint of a unit plateau, the essential infimum of $`u+w`$ on $`\{q\ne0\}`$ must equal one. Indeed if it exceeds one by $`\epsilon\gt 0`$, stretch both depths by $`t\gt 1`$ close to one, putting $`u'=1-t(1-u)`$ and multiplying each raw coefficient by $`1/t`$. The gap at zero keeps all occupied magnitudes positive, and the triangle condition with slack persists on the new mixed support. For pairs on each lag the depth branch determines every active kernel entry before and after this change. All depths and lengths multiply by $`t`$. The same Jacobian calculation preserves both norm and objective exactly. The occupied bandwidth is at most $`1-t(1-a)\lt a`$, contradicting minimality of $`a`$. The support condition still permits contact with $`u+w=1`$.

## Reflection at the boundary between the two kernel branches

For real $`\sigma`$ set

```math
k_B(\sigma)=\iint_{\mathbb R^2}
\langle q(u,w),q(\sigma-w,\sigma-u)\rangle\,du\,dw .
```

Reflection followed by translation is strongly continuous as a function of $`\sigma`$ on $`L^2`$. Hence $`k_B`$ is continuous, supported in $`[0,2a]`$, with absolute value at most $`\|q\|_2^2`$. On a lag $`d=u-w=p-t`$ the substitution $`\sigma=u+t`$ gives $`(p,t)=(\sigma-w,\sigma-u)`$ with unit Jacobian. Thus $`R_{\rm lo}=\int_{-\infty}^1 k_B(\sigma)\,d\sigma`$.

**Second-order contact.** If $`\gamma(a)=\gamma(b)=\lambda\gt 0`$ for some $`b\gt a`$ and $`B`$ attains the old value, then $`k_B(1)\ge0`$ and

```math
0\le\limsup_{h\downarrow0}\frac{\lambda-\gamma(a-h)}{h^2}
\le \frac{k_B(1)}{2(1-a)^2}.
```

In particular at coefficient one the approach from below is $`O(h^2)`$, including at the left endpoint of a nontrivial plateau.

To prove this, dilate depths by a factor $`t_0`$ near one, taking $`u'=1-t_0(1-u)`$ and multiplying every raw coefficient by $`1/t_0`$. With $`\eta=1/t_0-1`$, the metric in the old coordinates is unchanged. The formal energy $`G(\eta)`$ uses the length $`\min(\alpha+\eta,\beta)`$. These claims follow by the change of variables in the preceding dilation calculation. Differentiate under the integral using the Lipschitz bound on the length and the null tie set. The common-lag substitution then gives

```math
G(0)=\lambda,\qquad G'(\eta)=\int_{-\infty}^{1-\eta}k_B(\sigma)\,d\sigma,\qquad
G''(\eta)=-k_B(1-\eta).
```

The last equality and continuity give an ordinary two-sided second derivative.

For $`t_0\gt 1`$, delete the old magnitudes $`u\le -\eta`$ before mapping, so all transformed magnitudes remain positive. The resulting feasible quotient is $`G(\eta)+O(|\eta|^3)`$. Indeed the raw factor removed when at least one label lies in this central strip has squared norm $`O(|\eta|^3)`$ by the central row bound. On mixed fibers, any formal length touching a removed row or column is bounded in absolute value by $`2|\eta|`$. At fixed lag the removed row set has length at most $`2|\eta|`$, while the full fiber has bounded length. The off-diagonal operator between removed and retained rows has norm $`O(|\eta|^{3/2})`$ by the Hilbert–Schmidt bound on each fiber. Its pairing with the removed and retained factors therefore costs $`O(|\eta|^3)`$. The removed-to-removed block obeys the same bound on its contribution, even by boundedness of the full operator. The change to the metric is $`O(|\eta|^3)`$, so normalization preserves the stated error. For $`t_0\lt 1`$ deletion is unnecessary.

To reach bandwidth $`a-h`$, take $`t_0=1+h/(1-a)`$, so $`\eta=-h/(1-a+h)`$. On a plateau $`G'(0)=R_{\rm lo}=0`$. By monotonicity the feasible quotient is at most $`\gamma(a-h)\le\lambda`$. Taylor's formula now yields the two assertions. For example $`\|q\|_2^2\le (1-a)^{-2}`$ gives the optimizer-independent upper bound $`1/[2(1-a)^4]`$ in the displayed estimate.

**Location of the first possible reflected correlation.** With no covariance sign assumption,

```math
k_B(\sigma)=0\ \text{for every }\sigma\lt 1
\quad\Longleftrightarrow\quad
q(u,w)=0\ \text{for almost every }u+w\lt 1 .
```

Write $`m=(u+w)/2`$ and $`d=u-w`$, with Jacobian of absolute value one, and set $`F(m)(d)=q(m+d/2,m-d/2)`$ in the real Hilbert space $`L^2(\mathbb R_d;\ell^2)`$. This compactly supported $`L^2`$ function is also integrable in $`m`$. Then $`k_B(\sigma)=\int\langle F(m),F(\sigma-m)\rangle\,dm`$. Support of $`F`$ in $`[1/2,\infty)`$ implies the claimed support of $`k_B`$. Conversely suppose $`k_B`$ is supported in $`[1,\infty)`$. Fubini and the real inner product give, for each nonnegative integer $`n`$,

```math
\left\|\int e^{-nm}F(m)\,dm\right\|^2
=\int e^{-n\sigma}k_B(\sigma)\,d\sigma
\le e^{-n}\|k_B\|_1 .
```

For each scalar component against a fixed vector of the Hilbert space, push the resulting real signed measure forward by $`x=e^{-m}`$. Its moments are bounded by a constant times $`r^n`$, $`r=e^{-1/2}`$. Such a measure has no support in $`(r,\infty)`$. For completeness its Cauchy transform $`\int(z-x)^{-1}d\mu(x)`$ has a moment expansion $`\sum_{n\ge0}z^{-n-1}\int x^n\,d\mu`$ for large $`|z|`$. The moment bound continues the expansion to $`|z|\gt r`$. This equals the original transform in the upper half-plane there by analytic continuation and is real on the real interval $`(r,\infty)`$. Its imaginary part therefore tends uniformly to zero on compact subintervals when approached from above. Its negative imaginary part divided by $`\pi`$ is the convolution of $`\mu`$ with the Poisson kernel. Testing against continuous compactly supported functions in $`(r,\infty)`$ and using the approximate identity gives zero integral against $`\mu`$. Applying this to a countable dense family of scalar components gives $`F(m)=0`$ almost everywhere below $`1/2`$ and proves the equivalence.

Consequently, on a plateau, either the mixed factor vanishes on $`u+w\lt 1`$, or $`k_B`$ takes both signs on open subintervals of $`(0,1)`$. In the first case continuity gives $`k_B(1)=0`$ and $`\lambda-\gamma(a-h)=o(h^2)`$. The same conclusion follows if only $`k_B\ge0`$ on $`(0,1)`$ is known: its integral up to one is zero, so the equivalence gives triangular support. This is a condition on an integrated correlation, weaker than requiring nonnegative covariance for every pair of active positions.

## A fixed leading dual block and a thin added band

Let $`A\lt 1`$ and let $`O,S`$ be disjoint measurable subsets of $`[-A,A]`$. Write $`U=L^2(O;\mathbb R)`$ and $`W=L^2(S;\mathbb R)`$. The enlarged exterior space decomposes as

```math
\bigwedge^2(U\oplus W)=X_0\oplus X_1\oplus X_2,\qquad
X_0=\bigwedge^2 U,\quad X_1=U\otimes W,\quad X_2=\bigwedge^2 W .
```

Here $`X_1`$ is identified by $`f\otimes g\mapsto f\wedge g`$, so the old label comes first. Let $`P_i`$ be the projections onto $`X_i`$ and $`Q=P_1+P_2`$. Use the isometric antisymmetric tensor embedding $`x\wedge y\mapsto(x\otimes y-y\otimes x)/\sqrt2`$. In this embedding the natural commutator Gram $`C`$ acts by integration along $`s+t=u+v`$ against

```math
K(s,t,u,v)=
\frac{\sigma(s,t)\sigma(u,v)\min_{x\in\{s,t,u,v\}}\{|x|,1-|x|\}}
{2\sqrt{(1-|s|)(1-|t|)(1-|u|)(1-|v|)}} .
```

The sign $`\sigma(s,t)`$ is $`1`$ for $`s\gt 0\gt t`$, $`-1`$ for $`t\gt 0\gt s`$, and zero otherwise. In particular $`K`$ is bounded by $`\kappa=\|K\|_{L^\infty([-A,A]^4)}`$. A feasible dual is a positive trace-class operator annihilating in trace pairing every bounded self-adjoint Gram relation that vanishes on each simple wedge.

**Proposition.** Fix $`\lambda\gt 0`$ and a feasible old dual $`B`$ with $`\operatorname{tr}((\lambda I-C_{00})B)=0`$, where $`C_{00}=P_0C|_{X_0}`$. Suppose that for each unit $`e\in W`$, the coefficient-$`\lambda`$ pairing is nonnegative on every feasible dual on $`\bigwedge^2(U\oplus\mathbb R e)`$ whose leading block is exactly $`B`$. Then every feasible dual $`M`$ on the full enlarged space whose leading block is $`B`$ satisfies

```math
\operatorname{tr}((\lambda I-C)M)
\ \ge\ (\lambda-4\kappa |S|)\operatorname{tr}(QMQ).
```

Consequently, whenever $`4\kappa |S|\lt \lambda`$, a negative pairing with leading block $`B`$ exists on the full enlarged space if and only if one exists on a single-direction extension of $`U`$. Under the nonnegativity assumption, zero extension of $`B`$ is the unique feasible $`M`$ with that leading block and zero pairing for such an $`S`$.

**Proof.** Let $`J_e:U\to X_1`$ send $`f`$ to $`f\wedge e`$. Compress $`M`$ to $`X_0\oplus J_eU`$. This is a feasible one-direction extension with leading block $`B`$, because pulling a relation back by the exterior square of the coefficient projection preserves its vanishing on simple wedges. Now multiply the new coefficient direction $`e`$ by any real $`r`$ and keep the old coefficients fixed. The resulting pushforward is still feasible. Its pairing is a polynomial in $`r`$ with zero constant term. Nonnegativity for all real $`r`$ forces its linear coefficient to vanish. This coefficient is

```math
-2\,\operatorname{tr}_{U}\big(J_e^*P_1CP_0MP_1J_e\big).
```

Choose an orthonormal basis $`(e_j)`$ of $`W`$. The operator $`P_1CP_0MP_1`$ on $`X_1`$ is trace class. Summing its diagonal trace over the orthogonal spaces $`J_{e_j}U`$ therefore gives

```math
\operatorname{tr}\big((P_0CP_1+P_1CP_0)M\big)=0 .
```

On a fiber $`s+t=d`$, the projection $`Q`$ retains $`s`$ only when either $`s\in S`$ or $`d-s\in S`$. This limits the length of each compressed row and column to $`2|S|`$, even before imposing $`s,d-s\in O\cup S`$. The fiberwise Schur estimate yields $`\|QCQ\|\le 2\kappa |S|`$.

We transfer the remaining old-to-new cross term to $`X_1`$. Put $`\widetilde z(s,t)=x(s)y(t)-y(s)x(t)`$ for two coefficient vectors. In the old-first coordinates, the $`X_1`$ component has value $`g(s,u)=\widetilde z(s,u)`$ for $`s\in O,u\in S`$. The mixed quadratic form of $`P_0CP_2+P_2CP_0`$ on a simple wedge is

```math
\int_{\substack{s,t\in O,\ u,v\in S\\s+t=u+v}}
K(s,t,u,v)\widetilde z(s,t)\widetilde z(u,v)\,ds\,dt\,du ,
```

with $`v=s+t-u`$. The factor two from the two cross blocks cancels the two tensor factors $`1/\sqrt2`$. The Plücker relation replaces the product by $`g(s,u)g(t,v)-g(s,v)g(t,u)`$. Swapping $`u,v`$ at fixed $`s,t`$ in the second integral preserves its domain and measure and reverses the sign of $`K`$. Therefore the transferred quadratic form equals $`\langle g,Tg\rangle`$, where

```math
(Tg)(s,u)=2\int_{\substack{t\in O\\v=t+s-u\in S}} K(s,t,u,v)\,g(t,v)\,dt .
```

The operator is self-adjoint since $`K(t,s,v,u)=K(s,t,u,v)`$. For $`d=s-u`$ it maps the input fiber $`t-v=-d`$ into the output fiber $`s-u=d`$. In these coordinates each row and column ranges over a set of length at most $`|S|`$. Indeed either coordinate is determined by the other, and the new coordinate must be in $`S`$. The map $`d\mapsto-d`$ preserves Lebesgue measure. Schur on the paired fibers yields $`\|T\|\le2\kappa |S|`$.

This calculation first holds for bounded coefficient functions. All operators in the equality are bounded, so the equality extends to all simple wedges by density. It therefore defines a bounded vanishing Gram relation, which $`M`$ annihilates. Thus its pairing with $`P_0CP_2+P_2CP_0`$ is $`\operatorname{tr}(T P_1MP_1)`$. The old block has zero deficit, and the first cross pairing vanished. Since $`M\succeq0`$, we obtain

```math
\begin{aligned} \operatorname{tr}((\lambda I-C)M) &=\lambda\operatorname{tr}(QMQ) -\operatorname{tr}(QCQ\,QMQ)-\operatorname{tr}(TP_1MP_1)\\ &\ge(\lambda-4\kappa |S|)\operatorname{tr}(QMQ). \end{aligned}
```

If the last coefficient is positive, equality with zero forces $`QMQ=0`$. Positivity of $`M`$ then forces the associated off-diagonal blocks to be zero. The other implication in the negative-pairing equivalence follows by zero extending a single-direction witness. This completes the proof.

The proposition concerns extensions with the same leading $`B`$. An optimizer on the larger band may have a different old compression. In particular, applying the proposition only at exact old optimizers leaves open gains mediated by near-optimal old blocks. The proof uses vanishing trace pairings against admissible one-direction blocks. Even when all those pairings vanish, $`BC_{01}`$ can be nonzero, where $`C_{01}=P_0C|_{X_1}`$.

To see the latter distinction, choose old band $`O=[-0.90,0.90]`$, added set $`S=(-0.93,-0.90)\cup(0.90,0.93)`$ and smooth nonnegative raw profiles supported near magnitudes $`0.75`$ on the positive side and $`0.65`$ on the negative side, both with support radius $`0.01`$ and positive in a neighborhood of their centers. Let the corresponding normalized real profiles be $`f_+`$ and $`g_-`$, and let $`B`$ be the normalized rank-one dual of the simple wedge $`z=f_+\wedge g_-`$. Its raw mixed lag integral is nonzero near lag $`0.10`$ and vanishes outside $`[0.08,0.12]`$. For an output with one label in $`S`$, the length in $`K`$ is determined by the output, since the new magnitude exceeds $`0.90`$ and all input magnitudes lie in the two indicated intervals. The mixed output thus factors as a scalar times the raw lag integral. Every such output paired with an active old label of the opposite sign has lag outside $`[0.08,0.12]`$. Set $`U_0=\operatorname{span}\{f_+,g_-\}`$. Positivity of a one-direction extension puts its old-to-new block $`L:U\to X_0`$ in $`\bigwedge^2U_0`$. Testing the Plücker relation with $`p,q\in U_0`$, $`r\in U_0^\perp`$, and the new direction gives $`\langle p\wedge q,Lr\rangle=0`$, so $`Lr=0`$. This proves every admissible coupling vanishes. However, for a new positive output $`s`$ near $`0.92`$ and an old negative output of magnitude $`t`$ near $`s-0.10`$, the lag belongs to the region of strict positivity. Thus $`P_1Cz\ne0`$, and $`BC_{01}\ne0`$. This example uses a feasible dual below level one.

## Allowing the old compression to change

There is a quantitative test for the remaining case. Keep the preceding decomposition and let $`B`$ be any feasible old trace-class block. Write $`\delta=\operatorname{tr}((\lambda I-C_{00})B)`$, $`J_e u=u\wedge e`$, and let $`\mathcal K_B`$ consist of Hilbert–Schmidt maps $`T:U\to(\ker B)^\perp\subset X_0`$ satisfying

```math
\langle x\wedge y,B^{1/2}Tz\rangle-\langle x\wedge z,B^{1/2}Ty\rangle+
\langle y\wedge z,B^{1/2}Tx\rangle=0\qquad(x,y,z\in U).
```

This is a closed subspace. Define the linear operator on the added coefficient space by $`\mathcal P_B e=\Pi_{\mathcal K_B}(B^{1/2}P_0C J_e)`$, with values in $`\mathcal K_B`$. It is Hilbert–Schmidt, since the sum of the squares of the unprojected Hilbert–Schmidt norms over an orthonormal basis of $`W`$ is $`\|B^{1/2}P_0CP_1\|_{\rm HS}^2`$.

**Proposition.** Let $`m(B)`$ be the infimum of $`\operatorname{tr}((\lambda I-C)M)`$ over feasible extensions with leading block $`B`$. For $`\lambda\gt 4\kappa|S|`$,

```math
\delta-\frac{\|\mathcal P_B\|_{\rm HS}^2}{\lambda-4\kappa|S|}
\ \le\ m(B)\ \le\
\delta-\frac{\|\mathcal P_B\|_{\rm op}^2}{\lambda}.
```

In fact any positive completion has $`P_0MP_1=B^{1/2}T`$ and $`\|T\|_{\rm HS}^2\le\operatorname{tr}(P_1MP_1)`$, with $`T:X_1\to(\ker B)^\perp`$. This follows by representing the functional $`\langle v,P_0MP_1w\rangle`$ on the range of $`B^{1/2}`$ using the positive-block Cauchy–Schwarz inequality. The Plücker equations on three old coefficients and $`e`$ give $`TJ_e\in\mathcal K_B`$. Summing over an orthonormal basis of $`W`$, the old-to-one-new pairing is bounded in absolute value by $`2\|\mathcal P_B\|_{\rm HS}\sqrt{\operatorname{tr}(P_1MP_1)}`$. Use the two Schur bounds proved above for the remaining blocks and minimize the resulting quadratic over $`\sqrt{\operatorname{tr}(QMQ)}`$. This proves the lower bound.

For a unit $`e`$, take a completion on $`X_0\oplus J_e U`$ with off-diagonal block $`B^{1/2}T_e`$ and new diagonal block $`T_e^*T_e`$, where $`T_e=\mathcal P_Be/\lambda`$. It is positive by factorization, and the displayed three-old Plücker equations are all the new conditions when only one coefficient is adjoined. This can be checked on every finite coefficient compression using the four-label relations. The new commutator diagonal has nonnegative pairing. Therefore the value is at most $`\delta-\|\mathcal P_Be\|_{\rm HS}^2/\lambda`$. Take the supremum over $`e`$ to get the upper bound.

For the order-$`n`$ Toeplitz problem, suppose $`(b+1)/n\le A\lt 1`$ so the kernel bound covers both newly added labels. Use the normalized diagonal basis. In antisymmetric tensor coordinates each entry on a common-sum fiber is $`1/n`$ times the continuous kernel $`K`$ at the scaled labels, and all other entries vanish. Both Schur estimates and the Plücker permutation hold with counting measure and with $`|S|`$ replaced by $`\#S/n`$. Increasing the integer half-bandwidth by one adds precisely two signed labels, giving $`\|\mathcal P_B\|_{\rm HS}^2\le2\|\mathcal P_B\|_{\rm op}^2`$. If the old band is SOS at coefficient one and the enlarged band is not, then for $`8\kappa/n\lt 1`$ some trace-one old feasible $`B`$ must satisfy

```math
(1-8\kappa/n)\,\delta \lt  2\|\mathcal P_B\|_{\rm op}^2 .
```

Indeed compress a strictly separating new dual. Its old block is nonzero by the lower bound and may be rescaled to trace one together with the extension. Conversely, $`\|\mathcal P_B\|_{\rm op}^2\gt \delta`$ suffices for failure in the enlarged band. The gap between these two inequalities still permits either finite-order sign inside a continuum plateau.

## Status at coefficient one

On a nontrivial unit plateau every exact optimizer has strictly positive full-lag energy, has zero integrated covariance on the low branch, and satisfies the second-order boundary estimate. These requirements apply simultaneously at every rank. An exact old optimizer with no single-direction gain cannot give a negative pairing by adjoining an arbitrarily large number of directions from a sufficiently thin band while keeping its old block fixed. The two-norm estimate quantifies how much projected coupling a changed old block must have. We have neither ruled out every optimizer satisfying these conditions nor selected a unique finite-order sign within such a plateau. Unconditional convergence of $`b_{\rm SOS}(n)/n`$ remains open.
