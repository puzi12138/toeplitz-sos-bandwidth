# An exact two-order test for a Toeplitz bandwidth endpoint

**English** · [简体中文](step-certificate.zh-CN.md) · [Doubling and endpoint tests](README.md)

Let $`a=b/n`$, with $`0\lt b\lt n`$ integers. Let $`V`$ be the space of real raw diagonal profiles constant on each of the $`2b`$ intervals of length $`1/n`$ in $`(-a,a)`$, with zero extension. Its physical operator is $`T_f u(x)=\int_0^1f(x-y)u(y)\,dy`$; its coefficient metric is $`\int(1-|s|)fg`$. Denote the continuous Gram of the half commutator energy and the exterior metric on $`\Lambda^2 V`$ by $`C_\infty,D_\infty`$. Here $`C`$ is the Gram of the linear map $`f\wedge g\mapsto [T_f,T_g]/\sqrt2`$. This definition also fixes it on general exterior vectors.

## A finite matrix identity

At order $`kn`$, form two actual Toeplitz matrices for each step profile. For $`0\le i,j\lt kn`$ their entries are

```math
T^{\pm}_{k,f}(i,j)=(kn)^{-1}f\big((i-j)/(kn)\,\pm0\big).
```

Use the right and left limits of the zero extension, including at the origin and the two band endpoints. Both matrices have half-bandwidth at most $`kb`$. Their center diagonals may differ. For each convention pull back both physical Grams to the same $`\Lambda^2 V`$. Let $`\bar C_k,\bar D_k`$ be the respective averages over the two conventions, without trace normalization.

**Theorem.** For every integer $`k\ge1`$,

**(1)**

```math
\bar C_k=C_\infty+k^{-2}(\bar C_1-C_\infty),\qquad
 \bar D_k=D_\infty+k^{-2}(\bar D_1-D_\infty).
```

In particular, for any real $`\lambda`$,

**(2)**

```math
C_\infty-\lambda D_\infty=
 \frac{4(\bar C_2-\lambda\bar D_2)-(\bar C_1-\lambda\bar D_1)}{3}.
```

Only orders $`n,2n`$ enter the right side. All entries in a raw step-indicator wedge basis are rational.

## Counting four physical matrix indices

A term in the energy pairing is a sum over four physical indices $`i,j,h,l`$. Its four profile arguments are the differences on the directed edges $`i\to j,\ j\to h,\ i\to l,\ l\to h`$. Indeed the first two edges give a term of the first commutator entry, and the last two give a term of the second commutator at that same entry. Expanding the two commutators changes the four profiles or the overall sign. Terms in the exterior metric are products of two Hilbert–Schmidt pairings; here use four indices and repeat each of two disjoint directed edges. Every term has prefactor $`(kn)^{-4}`$.

Write each index as $`kI+r`$, with $`I\in\{0,\ldots,n-1\}`$, $`0\le r\lt k`$. Fix the four coarse indices. Choose four distinct priorities $`\delta`$ decreasing along every edge, which is possible for both edge lists. In the right-limit convention, sort the four residues by increasing value, breaking ties by increasing priority. Along any edge $`u\to v`$, the profile takes the value of the upper adjacent cell at $`(I_u-I_v)/n`$ if $`r_u\gt r_v`$ or $`r_u=r_v`$; otherwise it takes the lower cell. The same outcome is obtained by inspecting the relative positions in the sorted order. For the left convention reverse the tie priorities and use the same rule on the sorted positions. This also handles a zero argument, the boundary of the support and repeated physical indices. Consequently each permutation $`\pi`$ has a single profile product, common to both conventions, determined by the order and the coarse indices.

Let $`d\in\{0,1,2,3\}`$ count descents of the priorities in this permutation. The right-limit count is $`\binom{k+3-d}{4}`$. In fact the four sorted residues are weakly increasing with a strict increase at each descent. Subtract the number of preceding descents to get an arbitrary weakly increasing four-tuple in $`0,\ldots,k-1-d`$. In the other convention the descent count is $`3-d`$, hence the count is $`\binom{k+d}{4}`$. At positive $`k`$ with insufficient residues, these polynomials vanish as required. Moreover

```math
\binom{-k+3-d}{4}=\binom{k+d}{4},\qquad \binom{3-d}{4}=0 .
```

The average count is therefore an even polynomial in $`k`$ of degree four with zero constant term. Division by $`k^4`$ leaves exactly a constant plus a multiple of $`k^{-2}`$. Summing the permutations and coarse cells proves this form entry by entry. The constant is the continuous pairing: the bounded four-variable integrand has jumps only on finitely many difference hyperplanes, so both endpoint sums converge to the same Riemann integral. This proves (1) and (2).

## A finite upper certificate for the unit level

For a nonzero positive semidefinite $`B`$ on the step-profile exterior coordinates, impose all four-label Plücker equations. Define $`F_k(B)=\mathrm{tr}[(\bar C_k-\bar D_k)B]`$. If

**(3)**

```math
4F_2(B)\ \ge\ F_1(B),
```

then $`a_+\lt b/n`$, where $`[a_-,a_+]`$ is the full continuous multiplier's unit level. In fact $`D_\infty`$ is positive definite, so the same $`B`$, normalized by its continuous metric trace, gives continuous energy at least one on $`V`$. Strict inequality certifies a superunit value at once. At equality the positive optimum on this finite step space strictly increases when every coefficient cell is split into four, by the fourfold refinement theorem. This also gives a superunit value at $`a`$. Monotonicity then proves the strict endpoint bound. [Fourfold refinement theorem](#strict-improvement-on-the-fourfold-grid)

For fixed $`n,b`$, (3) is an exact finite feasibility test. One may set $`\mathrm{tr}B=1`$ in the step-indicator coordinates. For any fixed rational radius, running it on the nested dyadic subdivisions of its starting partition succeeds at some stage **if and only if** $`\gamma(a)\gt 1`$. For sufficiency, approximate a finite strict continuous witness by projecting its coefficient slots onto the step spaces. These projections converge strongly in the weighted coefficient metric. Their exterior pushforwards preserve all four-label equations, and energy and trace converge, so the strict margin persists at a finite subdivision. The converse is (3). At a unit point every individual finite test fails.

The four evaluations in (3) use the same $`B`$ and the same list of coefficient profiles. Optimizing the two orders separately changes this expression. A positive finite-order excess by itself cannot be substituted for (3). The criterion supplies a checkable upper endpoint whenever a witness passes; it supplies neither a uniform stopping order nor a numerical improvement to the currently certified bracket.

If only an unrestricted-rank certificate is sought, let $`Jf(s)=f(-s)`$ and $`R=\Lambda^2J`$ in the step-indicator basis. The identity $`T^-_{k,f}=(T^+_{k,Jf})^{\mathsf T}`$ and invariance of both pairings under simultaneous transposition show that one can replace $`B`$ by $`(B+RBR^{\ast})/2`$ and evaluate just the right-limit convention at both orders. This averaging can increase the rank.

## Exact continuation of an original finite-order witness

Assume $`0\lt b\le n-2`$. Use the actual order-$`n`$ diagonal entries as nodal data for a continuous piecewise-affine profile $`f`$: its value at $`i/n`$ is $`n`$ times the prescribed matrix entry on shift $`i`$, for $`|i|\le b`$. Prescribe zero at $`\pm(b+1)/n`$, interpolate linearly between consecutive nodes, and use zero outside. Thus $`T_{k,f}(i,j)=(kn)^{-1}f((i-j)/(kn))`$ at $`k=1`$ is exactly the given matrix, including its center. At order $`kn`$ these matrices have half-bandwidth at most $`k(b+1)-1`$. This same real linear map acts on all profiles and its exterior square preserves every Plücker equation. Write $`C_k^h,D_k^h`$ for the pulled-back physical Grams of these nodal profiles.

**Four-order theorem.** There are matrix polynomials $`\mathcal C,\mathcal D`$ of degree at most three such that for every positive integer $`k`$

```math
C_k^h=\mathcal C(k^{-2}),\qquad D_k^h=\mathcal D(k^{-2}).
```

Their values at zero are the continuous physical Grams of the same profiles. Evaluations at $`k=1,2,4,8`$ determine both polynomials exactly. No side convention or averaging is needed.

To prove this, fix a coarse quadruple and a residue order as above. Each of the four sampled profile values is $`k^{-1}`$ times a homogeneous linear expression in $`k`$ and the consecutive residue differences. This holds because the profile is affine on the side selected by the ordering; at ties either side takes exactly the nodal value. Thus the product, after multiplication by $`k^4`$, is a homogeneous polynomial $`P`$ of degree four. For the ordered residues $`r_1,\ldots,r_4`$, write $`\epsilon_i\in\{0,1\}`$ for the three descent indicators, $`d=\sum\epsilon_i`$, and introduce five gaps

```math
g_0=r_1,\qquad g_i=r_{i+1}-r_i-\epsilon_i\ (1\le i\le3),\qquad
 g_4=k-1-r_4 .
```

They are nonnegative integers with sum $`k-1-d`$. The polynomial to sum over these gaps is $`P(k,g_1+\epsilon_1,g_2+\epsilon_2,g_3+\epsilon_3)`$. Denote its sum by $`S_\epsilon(k)`$. In the following computation the subscript also keeps the fixed ordering and polynomial $`P`$.

Expand in the polynomial basis $`k^m\prod_{i=0}^4\binom{g_i}{j_i}`$, with $`m+J\le4,\ J=\sum j_i`$. The sum of the binomial product on the gap simplex is $`\binom{k+3-d}{J+4}`$, by extracting the coefficient of degree $`k-1-d`$ in $`z^J/(1-z)^{J+5}`$. It vanishes when that simplex is empty. Thus $`S_\epsilon`$ has degree at most eight and $`S_\epsilon(0)=0`$. At $`-k`$ the binomial becomes $`(-1)^J\binom{k+d+J}{J+4}`$. This is precisely the sum of $`\prod\binom{-1-g_i}{j_i}`$ over the complementary simplex $`\sum g_i=k-4+d`$, by the same generating function. The factor $`k^m`$ in the expansion is evaluated at $`-k`$ on both sides. Therefore the negative argument evaluates the original summand at $`(-k,-1-g)`$ on that complementary simplex. Homogeneity of degree four gives

```math
P(-k,-1-g_1+\epsilon_1,-1-g_2+\epsilon_2,-1-g_3+\epsilon_3)
   =P(k,g_1+1-\epsilon_1,g_2+1-\epsilon_2,g_3+1-\epsilon_3).
```

These are exactly the reversed tie priorities. Summing over the permutations gives the same total for both priority rules since the profiles are continuous at every tie. Hence the total is even, has degree at most eight and vanishes at zero. Division by the physical factor $`n^4k^8`$ gives only the powers $`1,k^{-2},k^{-4},k^{-6}`$. The Riemann limit identifies the constant term. This proves the theorem, including its matrix-valued form by taking individual basis entries.

The cubic term can occur even on one simple wedge. At $`n=3,\ b=1`$, take the two unit-height nodal hats at $`-1/3`$ and $`1/3`$. Direct physical pairings at $`k=1,2,4,8`$ give the energy values $`1/81,13/2592,10967/2654208,671123/169869312`$, respectively. The resulting exact polynomials are

```math
\mathcal C(z)=\frac{3179}{816480}+\frac{211}{58320}z+
           \frac{353}{116640}z^2+\frac{41}{22680}z^3,\qquad
 \mathcal D(z)=\frac{16+16z+4z^2}{729}.
```

Here the two symbols denote the scalar pairings on this wedge. Thus degree two would not suffice for the general energy identity. [Direct verification on physical Toeplitz matrices](../../code/verify_toeplitz_refinement.py)

## Finite endpoint and doubling criteria

For a true fixed old dual $`B\ne0`$, set $`p(z)=\mathrm{tr}[(\mathcal C(z)-\mathcal D(z))B]`$ and $`q=(b+1)/n`$. Every positive value $`p(k^{-2})`$ certifies actual non-SOS at order $`kn`$ and half-bandwidth $`k(b+1)-1`$. Thus the four orders determine exactly when this continued witness is strict, including all later doublings. For rational raw data this uses polynomial interpolation and real root isolation in degree at most three. A zero or negative value leaves other witnesses available.

If $`p(0)\ge0`$, then $`a_+\lt q`$, including at equality. To prove the equality case, suppose instead that $`\gamma(q)=1`$. The interpolated wedge density then attains the full optimum after trace normalization. Let $`Z(s,t)`$ be its normalized antisymmetric column factor, in ordered coordinates, and $`E`$ its closed row span. One-slot stationarity gives $`Z(s,\cdot)=P_E(CZ)(s,\cdot)`$ for almost every $`|s|\lt q`$. Indeed vary the coefficient map as $`I+tD`$ with an arbitrary real rank-one $`D`$ on the band; the two slot derivatives agree by antisymmetry. Testing all such $`D`$ gives the row equation. The raw factors are finite nodal profiles, so their zero extensions and $`Z`$ are bounded and Lipschitz. In normalized coordinates the physical kernel is, up to orientation and fixed convention factor, the minimum of $`|y|,1-|y|`$ for $`y=s,t,u,v=s+t-u`$, divided by the product of the four square-root depths. Smooth proper-band cutoffs can be inserted equal to one on the support. This signed kernel is Lipschitz since it vanishes at every sign wall. For fixed $`s\ne0`$ its active break sets have two-dimensional $`(t,u)`$ measure zero. In particular at $`|s|=1/2`$ a tie involving only $`s`$ can be active only when all four folded lengths equal $`1/2`$. All remaining contributing faces involve $`t`$ or $`u`$. Ties between identical affine forms have no derivative jump. The knots of $`Z(u,s+t-u)`$ in its second coordinate also have null sections. Bounded piecewise derivatives and dominated convergence in both free variables now give strong $`C^1`$ regularity of the row $`CZ(s,\cdot)`$ separately on $`0\lt \pm s\lt q`$, by differentiation under the integral. [Physical kernel and stationary rows](../inward-sampling/README.md)

The raw row $`Z(s,\cdot)/\sqrt{1-|s|}`$ consequently is $`C^1`$ on each open half-band. It is piecewise affine with finitely many knots, and is therefore affine on each whole half. At zero the physical kernel vanishes and continuity in the row equation gives $`Z(0,\cdot)=0`$. The two outer endpoint rows vanish by nodal construction. Each affine piece has both endpoint values zero, contradicting trace one. Positive $`p(0)`$ gives the assertion immediately, and $`\gamma(q)\lt 1`$ was impossible at equality. This establishes the strict endpoint test.

In particular, if $`b=s_n+1`$ is the first failure and a witness there satisfies $`p(0)\ge0`$, it certifies $`a_+\lt (s_n+2)/n`$. If this happens at unbounded orders then $`a_+=a_-`$, because $`s_n/n\to a_-`$. A second check uses only the sign at $`k=2`$. If such a continued first-failure witness has $`p(1/4)\gt 0`$, then $`s_{2n}\le2s_n+2`$. Finding one at every sufficiently large order along one fixed doubling ray would exclude a positive-length plateau by the established dyadic increment theorem. Occurrence at isolated orders does not suffice for this last argument. Neither occurrence condition has been established for the actual first failures.

## Strict improvement on the fourfold grid

Fix integers $`Q\gt k\gt 0`$, put $`a=k/Q`$, and equip the raw real step functions $`U_Q`$ of mesh $`1/Q`$ on $`[-a,a]`$ with the inner product $`\int(1-|s|)fg`$. Write $`\gamma_Q^{\mathrm{step}}(a)`$ for the optimal SOS multiplier on this coefficient space. Every feasible finite dual of positive energy admits a strictly better normalized energy at the same bandwidth after each cell is split into four. In particular,

```math
0\lt \gamma_Q^{\mathrm{step}}(a)\lt \gamma_{4Q}^{\mathrm{step}}(a)\lt \gamma(a).
```

Thus at a unit radius every one of these finite optima is strictly below one.

### The coefficient variation on each cell

For a nonzero old dual let $`\lambda\gt 0`$ be its energy divided by its trace. Push it forward by the exterior square of the real map $`I+\epsilon D`$. This preserves positivity and all the Plücker equations. Write $`F_D(\epsilon)`$ for its new energy minus $`\lambda`$ times its new trace, so $`F_D(0)=0`$. Vary one old basis function by a real direction $`h`$. Then $`F'_D(0)=\int h(x)R_i(x)\,dx`$ for its row density $`R_i`$. The derivative is linear in the columns of $`D`$.

Use magnitudes on each sign half-band. After exchanging either pair of slots or reversing all signs, the energy variations are finite sums of terms of the following form, up to fixed signs and constants, for zero-extended old step factors $`A,B_1,D_1`$:

```math
\iint A(v)B_1(p)D_1(p+v-x)
   (1-|p-x|-|x-v|-|p+v-1|)\,dp\,dv .
```

The parenthesis is twice the raw folded length on the four occupied slots. The four depth weights in the raw coefficient convention cancel the corresponding normalizing denominators. The trace variation is the affine weight $`1-|x|`$ times a constant on each old cell.

For the term containing $`|p-x|`$, set $`w=p-x`$. The integral $`\int A(v)D_1(v+w)\,dv`$ is piecewise affine with knots on the old mesh. Multiplication by $`|w|`$ raises the degree to at most two. Integration against $`B_1(x+w)`$ takes translated differences of a primitive, so the result has degree at most three on each cell. The term $`|x-v|`$ has the same argument. For $`|p+v-1|`$ first use $`w=p+v`$ and the piecewise affine convolution $`A*B_1`$. Its added knot $`1`$ is a mesh point. The constant term obeys the same degree bound. Hence $`R_i`$ is piecewise cubic. If all first variations into the fourfold refinement vanish, each $`R_i`$ integrates to zero on the four equal subcells of every old cell. The primitive of the cubic there, normalized to vanish at the left endpoint, has degree at most four and five distinct zeros. It vanishes identically. All first variations in arbitrary coefficient directions would then vanish.

### Strict improvement

In normalized coordinates let $`Z(s,\cdot)`$ be the factor row, $`W=(C\otimes I)Z`$ the half-commutator Gram applied to the factor, and $`\mathcal E`$ the closed span of the integrated rows. Stationarity under every rank-one coefficient variation and antisymmetry give

```math
\lambda Z(s,\cdot)=P_{\mathcal E}W(s,\cdot),\qquad |s|\le a
```

almost everywhere. The continuous fixed-sum kernel and strong continuity of translation in $`L^2`$ make $`W`$ continuous in row norm. The folded length vanishes at the central coefficient, so $`W(0,\cdot)=0`$. The raw row $`Z(s,\cdot)/\sqrt{1-|s|}`$ is therefore continuous and zero at the origin. A continuous step row must be constant across neighboring cells, forcing the whole factor to vanish, contrary to positive trace. [Coefficient variations and continuity](../toeplitz-bandwidth-shape.md)

Consequently a variation supported in a single refined cell and changing one old basis function has a nonzero derivative. Choose its sign and a sufficiently small rational parameter so that $`F_D(\epsilon)\gt 0`$. Normalization by its positive trace yields the strict improvement. For rational input the derivative and the trial excess can be checked from rational Grams. The finite optimum exists and is positive, since the two raw short-interval Volterra operators on opposite sides of zero do not commute. Applying the argument first to an old optimizer and then to a refined optimizer gives both strict inequalities. Density of step functions gives convergence to the full multiplier along successive refinements. [Rational integrals and dual certificates](../threshold-location/step-fem.md)

For example, at $`a=1/2,\ Q=2`$ there is one cell on each side and the unit simple wedge has quotient $`2/27`$. In the fourfold refinement take the positive profile identically one and assign the negative cells the values $`(4,3,2,1)`$ in order toward zero. The same triangle integrals give $`737/7440\gt 2/27`$. The argument gives no common lower bound for the gain per refinement.
