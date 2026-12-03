# Opposite-sign coefficient correlations at a Toeplitz SOS plateau

**English** · [简体中文](correlations.zh-CN.md) · [Plateau theorems](README.md) · [Order of contact](contact.md) · [Discrete reconstruction](reconstruction.md)

At half-bandwidth $`s`$ the continuous multiplier $`\gamma(s)`$ is the supremum of $`\mathrm{tr}(C_sB)`$ over positive trace-one duals that annihilate every quadratic Plücker relation in trace pairing. Here $`C_s`$ is the natural Gram operator for half the squared commutator norm. The original SOS question has coefficient one. [The continuum multiplier and its unit level](../toeplitz-sos-threshold-selection.md)

For $`0\lt a\lt b\lt 1`$ put $`H=L^2([-b,b];\mathbb R)`$, and identify $`x\wedge y`$ isometrically with $`(x\otimes y-y\otimes x)/\sqrt2`$. Extend a positive trace-one feasible Toeplitz Plücker dual $`B`$ from the old band $`[-a,a]`$ by zero to $`H\otimes H`$. Write $`R=\mathrm{Tr}_2 B`$ for its one-coordinate marginal. Antisymmetry gives the same marginal in the second slot. Write $`H_+,H_-`$ for the positive and negative coefficient spaces, $`P_\sigma`$ for their projections and $`R_\sigma=P_\sigma R P_\sigma`$ for the respective compressions. Define

```math
J_B(x,y)=\langle B(x\otimes y),x\otimes y\rangle,\qquad
r_B(x)=\langle Rx,x\rangle .
```

All Hilbert spaces are real. For $`x\in H_\sigma`$, $`r_B(x)=\langle R_\sigma x,x\rangle`$.

**Theorem 1 (one coefficient variation).** Suppose $`B`$ has positive quotient $`\lambda=\mathrm{tr}(C_aB)\gt 0`$ and is stationary for the quotient under rank-one coefficient variations inside each old sign half. Every old-band optimizer has this stationarity. Assume that for some finite constant $`M`$,

**(1)**

```math
J_B(x,y)\le M r_B(x)r_B(y)\qquad (x\in H_+,\ y\in H_-).
```

For every $`b\in(a,1)`$ there is one sign $`\sigma`$, an old coefficient $`f`$ on that sign and a new coefficient $`g`$ of the same sign supported in $`\{a\lt |s|\lt b\}`$, such that the exterior square of $`I+t\,g\langle f,\cdot\rangle`$ applied to $`B`$ gives a strictly larger trace-normalized quotient for one sign of small nonzero $`t`$. In particular an optimizer with (1) certifies $`\gamma(b)\gt \gamma(a)`$ for every $`b\gt a`$ below one. At $`\lambda=1`$ the extension gives a strict non-SOS certificate. A finite compression preserves the strict inequality.

There is also a consequence for a supplied witness for which stationarity has not been checked. If its positive quotient is not stationary under all old same-sign rank-one variations, one of those variations already strictly increases it. Otherwise Theorem 1 applies on every larger band. In either case one same-sign coefficient variation gives a strict improvement at the same dual rank, since a sufficiently small old-band shear is invertible and projection of an exterior graph onto the old band is the identity. Thus a feasible witness of value exactly one satisfying (1) certifies strict non-SOS at every larger real bandwidth, without certifying old global optimality.

**Theorem 2 (necessary concentration).** If $`\gamma(a)=\gamma(b)=1`$, every old trace-one optimizer has the following property. Remove arbitrary finite collections of positive-eigenvalue eigenvectors of $`R_+`$ and $`R_-`$, with spans $`V_+`$ and $`V_-`$. Then

**(2)**

```math
\sup_{\substack{x\in H_+\ominus V_+,\,y\in H_-\ominus V_-\\r_B(x)r_B(y)\gt 0}}
\frac{J_B(x,y)}{r_B(x)r_B(y)}=\infty .
```

In fact (2) holds after removing arbitrary finite-dimensional coefficient subspaces on the two signs. Both $`R_+`$ and $`R_-`$ have infinite rank, even when the unrestricted same-sign blocks of $`B`$ have arbitrary rank. For the full marginal, after deleting any finite spectral span $`V`$ of $`R`$, the ratio is unbounded over unrestricted $`x,y\in V^\perp`$. These last tests allow either sign in each vector. All the spectral and rank conclusions for an individual optimizer also hold whenever $`\gamma(a)=\gamma(b)\gt 0`$. Every compact set of unit radii strictly below the right endpoint has a uniform positive gap below one both for the class (1) with fixed $`M`$ and, separately, for tests with either one-sign marginal of rank at most a fixed integer. The latter gap requires no lower bound on its positive eigenvalues.

The signed row equation reduces to triple convolutions through the three absolute values in the folded length formula. Compactness on moving bands then turns the obstruction for an individual optimizer into uniform gaps. [Projected rows and moving-band compactness](../toeplitz-bandwidth-shape.md) · [Folded length and convolution identities](profiles.md)

## Row equation using just the mixed block

Write $`B=\sum_\nu z_\nu z_\nu^*`$, $`D=\ell^2_\nu`$, and $`Z=(z_\nu)_\nu`$. For $`\sigma\in\{+,-\}`$ choose an orthonormal eigenbasis $`(e_i^\sigma)`$ of $`\overline{\mathrm{ran}\,R_\sigma}`$ with eigenvalues $`\alpha_i^\sigma\gt 0`$. Regard each eigenvector as zero on the other sign. These two bases together contain all coefficient support, since a zero marginal occupation gives zero tensor mass in that coefficient direction. Denote the factor coefficients of $`Z`$ by $`c_{ij}^{\sigma\tau}\in D`$, so $`c_{ij}^{\sigma\tau}=-c_{ji}^{\tau\sigma}`$. For a fixed sign the factor row functions

```math
G_i^\sigma(t)=(\alpha_i^\sigma)^{-1/2}\int e_i^\sigma(r)Z(r,t)\,dr
```

are orthonormal in $`L^2_t(D)`$. They span $`E_\sigma`$, the closed span of the rows integrated against old coefficients of that sign. The two spaces $`E_+,E_-`$ need not be mutually orthogonal.

Put $`W_b=(C_b\otimes I) Z`$. The variational formula inside the old band gives $`\lambda Z(\sigma s,\cdot)=P_{E_\sigma}W_b(\sigma s,\cdot)`$ for $`0\lt s\lt a`$. Indeed, the derivative of energy minus $`\lambda`$ times trace under $`g\langle f,\cdot\rangle`$ is $`4\langle\int g(s)(W_b-\lambda Z)(s,\cdot)\,ds,\int f(r)Z(r,\cdot)\,dr\rangle`$ by antisymmetry and self-adjointness. On the old output coefficients, projection of $`W_b`$ to $`E_\sigma`$ agrees with projection of $`C_aZ`$ because the test rows have old second-slot support. If every same-sign old-to-new pairing in the theorem vanishes, the same row equation holds on $`0\lt s\lt b`$, with both sides zero on $`(a,b)`$. The map $`s\mapsto W_b(s,\cdot)`$ is bounded and continuous and is zero at zero by the folded kernel. Thus the old rows have continuous compactly supported representatives across both sign cuts and both old edges under this assumption.

For $`\tau=-\sigma`$, condition (1) says that the mixed coefficients define a bounded bilinear map

```math
P_{\sigma\tau}(u,v)=\sum_{ij}\frac{c_{ij}^{\sigma\tau}u_i v_j}
 {\sqrt{\alpha_i^\sigma\alpha_j^\tau}},\qquad \|P_{\sigma\tau}\|\le\sqrt M .
```

For finite supports the squared norm is $`J_B(\sum_i u_i e_i^\sigma/\sqrt{\alpha_i^\sigma},\sum_j v_j e_j^\tau/\sqrt{\alpha_j^\tau})`$, and density gives the extension. Reversing the signs and arguments multiplies the map by $`-1`$. Denote the two sequence Hilbert spaces by $`K_\sigma`$. Define $`T_\sigma:K_\tau\times K_\sigma\times K_\tau\to K_\sigma`$ by

**(3)**

```math
\langle h,T_\sigma(u,v,w)\rangle
   =\langle P_{\sigma\tau}(h,u),P_{\sigma\tau}(v,w)\rangle .
```

This is bounded trilinear with norm at most $`M`$. The construction never inverts either marginal on its whole range.

In the above sign-specific row basis the coordinates of $`Z(\sigma s,\cdot)`$ are $`(\sqrt{\alpha_i^\sigma}e_i^\sigma(\sigma s))_i`$. Put

```math
F^\sigma(s)=\left(\frac{\sqrt{\alpha_i^\sigma}e_i^\sigma(\sigma s)}
{\sqrt{1-s}}\right)_i\quad (0\lt s\le a)
```

and take zero on the rest of the line. The bounded continuous row representatives and $`b\lt 1`$ give $`F^\sigma\in C_c\cap L^1\cap L^\infty`$. Let $`v=w+p-s`$ and $`\ell`$ be the folded length. The projected row equation becomes

**(4)**

```math
\lambda(1-s)F^\sigma(s)=\iint \ell\,T_\sigma(F^\tau(w),F^\sigma(p),F^\tau(v))\,dw\,dp,\qquad 0\lt s\lt b .
```

In fact $`Z(\sigma p,\tau v)=\sqrt{(1-p)(1-v)}P_{\sigma\tau}(F^\sigma(p),F^\tau(v))`$. In the scalar test with $`G_i^\sigma`$ the output $`W_b(\sigma s,t)`$ is supported on sign $`\tau`$ in $`t`$. There $`G_i^\sigma(\tau w)=\sqrt{1-w}\,P_{\sigma\tau}(\epsilon_i,F^\tau(w))`$, with $`\epsilon_i`$ the standard coordinate vector. The same-sign parts of $`G_i^\sigma`$ enter its orthonormality and the marginal eigenvalues, but no bound on their factor coefficients is needed. Substitution in the row pairing cancels the three inner depth weights. The two equal input orientations remove the factor $`1/2`$ in the isometric kernel. Multiplication by $`\sqrt{1-s}`$ gives (4). Finite coordinate projections converge in $`L^2`$ to the original factor components, and uniformly on the compact range of each $`F^\sigma`$. Boundedness of $`P_{\sigma\tau}`$ identifies the continuous expressions with the same components.

## Analyticity without a dimension bound

On the support of the integrands in (4),

**(5)**

```math
2\ell=1-|s-w|-|s-p|-|p+w-1| .
```

Thus each of the four terms in twice (4) is the convolution of one outer input with $`\phi`$ times the convolution of the other two, followed by the appropriate fixed bounded trilinear evaluation. The multipliers are $`1, |x|, |x|, |x-1|`$. Reflection of the $`v`$-input implements $`v=w+p-s`$. For the first difference use $`s-w=p-v`$, for the second $`s-p=w-v`$, and for the last $`s+v=p+w`$. All integrals are Bochner integrals. One may take the inner convolution in the projective tensor product of its input spaces, since $`\|u\otimes v\|_\pi=\|u\|\|v\|`$ and (3) factors through this norm under every permutation.

Here is an initial derivative bound from the row equation itself. In the outer convolutions write $`K=\phi(g*h)`$ for each of the finitely many inner kernels, with tensor order and reflections as above. Every $`K`$ is continuous, compactly supported and belongs to its projective tensor $`L^1`$ space. Choose a smooth cutoff $`\eta`$ equal to one on $`[0,a]`$ and supported strictly below $`b`$, and use the compactly supported bounded-variation function $`\theta(s)={\bf1}_{s\gt 0}\eta(s)/(1-s)`$ on its support. Since each $`F^\sigma`$ is zero on $`(a,b)`$ and (4) holds there, it satisfies the whole-line identity $`F^\sigma=\theta\sum \pm T_\sigma(f*K)/(2\lambda)`$. The outer $`f`$ is a signed-side profile or its reflection. Let $`D(h)=\max_\sigma\|F^\sigma(\cdot+h)-F^\sigma\|_1`$. Moving the translation to $`\theta`$ costs $`O(|h|)`$ in $`L^1`$, since the unconstrained convolutions are bounded. Approximate the finitely many $`K`$ within $`\varepsilon`$ in $`L^1`$ by smooth compactly supported tensor-valued $`K_0`$. For $`f*K_0`$ move the translation onto $`K_0`$, costing $`O_\varepsilon(|h|)`$ in $`L^1`$. For the remainder move it onto $`f`$, costing at most $`\varepsilon D(h)`$ before the fixed bounded evaluations. Thus $`D(h)\le C_\varepsilon |h|+C\varepsilon D(h)`$ with $`C`$ independent of the approximations. Choosing $`C\varepsilon\lt 1/2`$ gives $`D(h)=O(|h|)`$.

It follows that convolution of any profile or reflection $`f`$ with any compactly supported continuous tensor-valued $`k`$ has a continuous bounded derivative. Indeed approximate $`k`$ uniformly by smooth compactly supported $`k_j`$. The convolutions $`f*k_j`$ converge uniformly, and their derivative differences have uniform norm at most $`C\|k_j-k_i\|_\infty`$ by the translation quotient in $`f`$ and $`D(h)=O(|h|)`$. Their derivatives therefore converge uniformly as well. This first applies to the inner convolutions with another profile, then to the outer ones with $`K`$. Multiplication by piecewise affine $`\phi`$ gives one-sided derivatives of each $`K`$ at its integer corners. Equation (4) gives bounded first derivatives of $`F^\sigma`$ through any $`b_0\in(a,b)`$, and the profiles are already zero beyond. One-sided derivative limits exist at both integer endpoints.

Here are details of the factorial estimate, including jump propagation. For each compactly supported piecewise smooth function $`f`$ with possible knots at the integers, let $`m_j(f)`$ be the supremum of the norms of its ordinary derivatives of order $`j`$ on the open unit intervals. Require finite one-sided endpoint limits through the orders already constructed. Write $`[f]_k=f(k+)-f(k-)`$. For $`n\ge2`$ and functions with piecewise derivatives through $`n-1`$, on the open unit intervals the ordinary $`n`$th derivative of a tensor convolution $`f*g`$ consists of

**(6)**

```math
f'_{\rm reg}*g^{(n-1)}_{\rm reg},\qquad
\sum_k[f]_k\otimes g^{(n-1)}_{\rm reg}(\cdot-k),\qquad
\sum_{j=0}^{n-2}\sum_k f^{(j+1)}_{\rm reg}(\cdot-k)\otimes[g^{(n-2-j)}]_k .
```

In the first term the convolution retains the order of the two tensor factors. Formula (6) is the expansion of $`(Df)*(D^{n-1}g)`$. Terms supported at sums of integer knots disappear on the open intervals. In particular the last group comes from convolution with derivatives of delta masses and belongs to the stated regular part there. Formula (6) holds at the regularity used in the induction because repeated integration by parts needs only the lower piecewise derivatives, the bounded last derivatives on the intervals, and their one-sided limits. The first term is continuous by translation in $`L^1`$ of the first factor and boundedness of the other. All terms have finite one-sided limits and continuous interior values. Hence the corresponding distribution has the asserted classical derivative on the open intervals. All supports lie in fixed intervals of bounded length, and the numbers of possible integer knots in all the convolutions are fixed.

Choose $`B_0\ge1`$ to bound the actual zeroth and first derivatives of the two profiles. Suppose that $`m_j(F^\pm)\le B_0 A^j j!`$ through $`j=n-1`$, with $`A\ge1`$. Apply (6) to an inner convolution at orders up to $`n-1`$. Its zeroth and first derivatives already have fixed bounds from the preceding paragraph. At every order $`k\ge2`$, the first term uses the fixed actual first derivative of the first input, while the products in the last sum have total order $`k-1`$. Since $`\sum_{j=0}^r j!(r-j)!\le3r!`$ for every $`r\ge0`$, the result is bounded by $`C_{B_0} A^{k-1}(k-1)!`$, independent of $`n,A`$. Multiplication by the piecewise affine $`\phi`$ takes at most $`\|\phi\|_\infty m_k+k m_{k-1}`$ on the common compact support. Thus the inner product after this multiplier has derivatives through order $`n-1`$ bounded by $`C'_{B_0} A^j j!`$, including orders zero and one. Apply (6) to the outer convolution at order $`n`$, keeping the actual first derivative of the outer profile fixed. After the bounded trilinear evaluation the result is at most $`C''_{B_0,M}A^{n-1}(n-1)!`$. The constants can incorporate the finitely many signs, permutations and compact supports.

Fix $`b_0\in(a,b)`$. On $`(0,b_0)`$ differentiating the left side of (4) gives $`\lambda[(1-s)F^{(n)}-nF^{(n-1)}]`$. It follows that $`m_n(F^\pm)\le B_0 A^n n!`$ for a fixed sufficiently large $`A`$, for instance whenever $`(1-b_0)B_0 A\ge B_0+C''_{B_0,M}`$ with the constant enlarged to include the finite sum and the factor $`1/\lambda`$. The profiles vanish on a neighborhood of $`b_0`$ and everywhere beyond it. The estimates in (6) give the required one-sided limits for the induction. Uniform factorial bounds imply real analyticity in the Hilbert space on $`(0,1)`$ by Taylor's theorem. Each $`F^\pm`$ vanishes on $`(a,1)`$, hence identically. This contradicts $`\mathrm{tr}\,B=1`$, so the projected shell fields cannot vanish simultaneously. Some same-sign rank-one variation therefore has nonzero derivative. Taking the sign of $`t`$ making it positive and normalizing the resulting positive feasible dual proves Theorem 1.

For the particular witness and a chosen new direction $`g`$, the gain can be bounded from measured row data. Write $`Z_f=\int f(s)Z(s,\cdot)\,ds`$, $`w=\langle\int g(s)W_b(s,\cdot)\,ds,Z_f\rangle`$, and assume $`w\ne0`$. For $`D_0=g\langle f,\cdot\rangle`$ the factor after the shear is exactly $`Z+tY`$, where $`Y=(D_0\otimes I+I\otimes D_0)Z`$. Indeed $`(D_0\otimes D_0)Z=0`$ by antisymmetry. Its two one-new-slot terms are orthogonal, so $`\langle Y,Z\rangle=0`$, $`\|Y\|^2=2\|g\|^2 r_B(f)`$ and $`\langle C_b Z,Y\rangle=2w`$. Dropping the nonnegative quadratic energy of $`Y`$ and maximizing over $`t`$ gives

**(7)**

```math
\gamma(b)\ge \frac{\lambda+\sqrt{\lambda^2+8|w|^2/(\|g\|^2r_B(f))}}2\gt \lambda .
```

A nonzero $`w`$ remains nonzero under sufficiently accurate approximation of $`f,g`$ by step functions on their prescribed sign domains. Formula (7) gives a gain for the supplied witness whenever one such pairing is known. [Bandwidth variation](../toeplitz-bandwidth-shape.md)

## Concentration in every marginal tail and the uniform gaps

An old optimizer when $`\gamma(a)=\gamma(b)\gt 0`$ allows no positive variation in the larger band. Thus (1) fails for every finite constant. For unit $`x,y`$, $`J_B(x,y)\le\min(r_B(x),r_B(y))`$, by $`|y\rangle\langle y|\le I`$ in the second slot and the analogous first-slot inequality. An unbounded ratio requires both marginal masses to tend to zero.

Fix finite spectral spans $`V_\sigma`$ of the two sign compressions. In a nonempty span let $`\alpha_*\gt 0`$ be its smallest eigenvalue. The bilinear map on finite coordinate inputs used above satisfies $`\|P_{\sigma\tau}(u,v)\|\le\alpha_*^{-1/2}\|u\|\|v\|`$ whenever the corresponding input belongs to that span, by the marginal bound in the other slot. If the restriction with both arguments in the respective orthogonal complements were bounded as well, decomposing both inputs would bound all four terms. This proves (2). For any sequence $`M_j\to\infty`$ one can choose unit test pairs in mutually disjoint finite groups of marginal eigenvectors on each side, of ratios exceeding $`M_j`$. At step $`j`$, use (2) outside the previously chosen groups, then truncate to sufficiently many remaining eigenvectors. Positivity of the denominator and strict inequality are preserved by a sufficiently accurate truncation. For the full-marginal statement, boundedness of $`J_B/(r_Br_B)`$ for all unrestricted pairs would imply (1). Use the same finite-head argument, now in one eigenbasis of $`R`$ and with all coefficient signs allowed. This proves the assertion for every full-marginal spectral tail. The two tail assertions have distinct choices of eigenvectors and test spaces.

One can in fact remove arbitrary finite-dimensional physical coefficient spaces $`V_\sigma\subset H_\sigma`$ in (2). To see this, use the weighted coordinate domain $`\mathcal D_\sigma=\mathrm{ran}\,R_\sigma^{1/2}`$ in $`K_\sigma=\overline{\mathrm{ran}\,R_\sigma}`$. In these coordinates $`P_{\sigma\tau}`$ is defined on $`\mathcal D_\sigma\times\mathcal D_\tau`$ even before imposing (1), by returning to any physical preimages. For a fixed physical $`y`$ one has $`\|P_{\sigma\tau}(u,R_\tau^{1/2}y)\|\le\|y\|\|u\|`$, and likewise for a fixed first input, by the marginal identity. Let $`D_\sigma'=R_\sigma^{1/2}(H_\sigma\ominus V_\sigma)`$ and $`K_\sigma'=\overline{D_\sigma'}`$. Its codimension in $`K_\sigma`$ is at most $`\dim V_\sigma`$, since adjoining the image of $`V_\sigma`$ spans $`\mathcal D_\sigma`$ densely. If $`P`$ were bounded on $`D_+'\times D_-'`$, this bound would persist on $`(\mathcal D_+\cap K_+')\times(\mathcal D_-\cap K_-')`$. Indeed, for a fixed second input in $`D_-'`$ first approximate the first argument by $`D_+'`$ and use separate continuity. Then keep that physical first argument fixed and approximate the second by $`D_-'`$. Choose finitely many vectors in $`\mathcal D_\sigma`$ whose classes form a basis of $`K_\sigma/K_\sigma'`$. Every element of $`\mathcal D_\sigma`$ splits into an element of $`\mathcal D_\sigma\cap K_\sigma'`$ and a combination of those fixed vectors with coefficients bounded by a constant times its norm. Expanding both arguments and applying the one-variable bound for fixed physical preimages to the remaining terms bounds $`P`$ globally, a contradiction. The same proof removes arbitrary finite physical directions for the unrestricted full marginal statement. It does not require $`R_\sigma^{-1/2}`$ to exist on the removed directions.

If $`R_+`$ has finite positive rank with smallest positive eigenvalue $`\alpha_*`$, the zero-mass directions outside its range contribute nothing to $`J_B`$. For $`x\in H_+`$ and $`y\in H_-`$ this yields

```math
J_B(x,y)\le\|\mathrm{proj}_{\mathrm{ran}\,R_+}x\|^2 r_B(y)
           \le\alpha_*^{-1}r_B(x)r_B(y).
```

The zero-rank case has zero mixed block. Interchanging signs proves infinite rank on each side. In particular the total dual rank is infinite, using the $`2\mathrm{rank}\,B`$ upper bound on coefficient support for a finite-rank Plücker dual.

For the uniform gaps take any contrary sequence of radii in the indicated compact set and trace-one feasible tests with objectives tending to one. Moving-band trace compactness after zero extension gives a limiting radius and a trace-one optimizer $`B`$ in trace norm. The compressed marginal operators converge in trace norm. Each fixed inequality (1) passes to the limit. Separately, for a sequence with at least one sign rank bounded by $`r`$, pass to a subsequence with a common choice of sign. Its marginal limit has rank at most $`r`$ by operator-norm convergence. Either conclusion contradicts Theorem 2 because the limiting radius admits a strictly larger radius of the same value. The sign-rank argument needs no uniform product constant or lower spectral bound.

## Infinite-rank examples

Choose orthonormal sequences $`u_i\in H_+`$ and $`v_j\in H_-`$ and positive probability weights $`p_i,q_j`$. The mixture of simple-wedge projectors onto $`u_i\wedge v_j`$ with weights $`p_iq_j`$ is feasible of infinite rank. For $`x\in H_+,y\in H_-`$ its joint occupation equals $`\tfrac12\sum_i p_i|\langle u_i,x\rangle|^2\sum_j q_j|\langle v_j,y\rangle|^2=2r_B(x)r_B(y)`$. A direct sum mixture with any finite-support feasible dual on orthogonal coefficient spaces still has a finite constant in (1) for fixed positive mixing weights. The finite component may be nonseparable. A pure same-sign component can likewise create unbounded unrestricted correlations without changing the finiteness of the mixed bound. For example mix a positive amount of the preceding example with disjoint positive-sign simple pairs of weights tending to zero in an orthogonal coefficient space.

Instead mix only the matched opposite-sign wedges $`u_i\wedge v_i`$ with positive weights $`p_i`$ summing to one. For the $`i`$th pair the joint and both marginals all equal $`p_i/2`$, giving ratio $`2/p_i`$. The weights can decay arbitrarily rapidly. Thus rapid spectral decay alone does not yield (1). Neither example assumes optimality at any particular Toeplitz radius.
