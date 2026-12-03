# Exposed infinite-rank Plücker duals near every finite seed

**English** · [简体中文](exposed.zh-CN.md) · [Endpoint tests](README.md) · [Exact energy slices](slices.md) · [Removal inequality](removal.md)

## The result and its relation to the Toeplitz multiplier

Let $`V=V_+\oplus V_-`$ be a separable real Hilbert space with both sign spaces infinite dimensional. Use the Hilbert exterior square, so that wedges of distinct orthonormal basis vectors in increasing order have norm one. Write $`X=\Lambda^2V`$. A positive trace-one operator $`B`$ on $`X`$ is feasible if it annihilates every Plücker Gram relation. Finite coefficient four-forms suffice. Indeed wedge projections associated to increasing finite coefficient subspaces converge strongly to the identity, and their compressions of a trace-class operator converge in trace norm. On a finite coefficient space the four-index relations span the quadratic forms vanishing on decomposable wedges.

**Theorem 1.** Every trace-one feasible dual is a trace-norm limit of infinite-rank exposed points of the full trace-one feasible set. Each approximant $`B`$ is the unique feasible density on its closed support $`S=(\ker B)^\perp`$. The bounded observable $`P_S`$ exposes it. The following conditions hold simultaneously.

1. Every nonzero element of the closed support $`S`$ has infinite coefficient rank as a skew Hilbert–Schmidt matrix. In particular, this holds throughout the actual range of $`B^{1/2}`$.
2. For every finite coefficient subspace $`U`$, writing $`P=\Lambda^2P_U`$, the whole image $`B^{1/2}\mathrm{ran}P`$ belongs to $`\overline{B^{1/2}\ker P}`$.
3. With the unit antisymmetric tensor embedding, put $`r_B(x)=\langle(\mathrm{Tr}_2 B)x,x\rangle`$ and $`J_B(x,y)=\langle B(x\otimes y),x\otimes y\rangle`$. On every pair of closed finite-codimensional subspaces of the opposite sign spaces, the supremum of $`J_B(x,y)/(r_B(x)r_B(y))`$, over pairs with positive denominator, is infinite.

If the initial dual $`B_0`$ is supported on a fixed finite coefficient subspace $`U_0`$, then for every $`\epsilon\gt 0`$ one may choose an unnormalized ray generator $`B`$ whose compression to $`\Lambda^2U_0`$ is **exactly** $`B_0`$ and which has additional trace less than $`\epsilon`$. The normalized approximation has the stated properties and compresses to a positive scalar multiple of $`B_0`$. The construction works for every such seed, including nonextreme ones.

On any fixed Toeplitz band $`0\lt a\lt 1`$ the natural Gram $`C_a`$ of the half squared commutator is bounded. Its supremum over feasible trace-one duals is the actual SOS multiplier $`\gamma(a)`$. Theorem 1 supplies exposed states with objectives arbitrarily close to $`\gamma(a)`$. If $`\gamma(a)\gt 1`$, some of them strictly separate at coefficient one. The normalized construction admits no nonconstant probability decomposition into feasible states of any rank. It therefore meets the additional irreducibility requirement that excluded the earlier non-atomic mixtures. Whether a positive-length interval of the value one exists remains open. The Baire category distinction between the closed support and the actual square-root range is recorded below. [Continuum multiplier and the bandwidth limit](../toeplitz-sos-threshold-selection.md)

## Four-index equations and domination

Factor $`B=F^*F`$, with $`F:X\to K`$ Hilbert–Schmidt, and choose $`K=\overline{\mathrm{ran}F}`$. In an orthonormal coefficient basis, write $`z_{ij}=F(e_i\wedge e_j)=-z_{ji}`$. Feasibility is exactly

**(1)**

```math
\langle z_{ij},z_{kl}\rangle-\langle z_{ik},z_{jl}\rangle +\langle z_{il},z_{jk}\rangle=0.
```

For $`0\le D\le B`$ there is a unique positive contraction $`H`$ on $`K`$ with $`D=F^*HF`$. To see this, the quadratic form of $`D`$ on the preimages of vectors in $`\mathrm{ran}F`$ is well-defined and bounded by the squared norm there. Polarization and continuity give $`H`$. The signed version with $`-B\le D\le B`$ gives a self-adjoint contraction, by applying the positive version to $`(D+B)/2`$. Feasibility of a positive $`D`$ says that (1) holds with $`H`$ in every pairing. Consequently $`B`$ generates an extreme ray exactly when every bounded self-adjoint $`H`$ satisfying the modified (1) is scalar. For the reverse direction an arbitrary such $`H`$ can be rescaled and shifted to a positive contraction. A nonscalar perturbation then gives a nontrivial positive decomposition. The dense image of $`F`$ gives uniqueness throughout. Polar decomposition also gives $`\mathrm{ran}B^{1/2}=\mathrm{ran}F^*`$, as actual ranges.

## Joining two finite arrays

Let $`u_{ij}`$, $`1\le i,j\le m`$, and $`v_{\alpha\beta}`$, $`1\le\alpha,\beta\le n`$, be finite signed arrays satisfying (1), with their output vectors regarded in a common real Hilbert space $`K_0`$. They may have overlapping or identical output vectors. Retain the two arrays as the pure blocks on the orthogonal direct sum of their *coefficient* spaces. Put the mixed vectors $`w_{i\alpha}`$ in a fresh output space perpendicular to $`K_0`$. Choose their Gram to be

**(2)**

```math
\langle w_{i\alpha},w_{j\beta}\rangle =M\delta_{ij}\delta_{\alpha\beta} +\tfrac12\langle u_{ij},v_{\alpha\beta}\rangle.
```

The second matrix is symmetric in the paired indices. Choosing $`M`$ larger than its operator norm gives a positive Gram. If the two pure output spaces are orthogonal, one can instead take every $`w_{i\alpha}=0`$. The equation with indices $`i,j,\alpha,\beta`$ follows by subtracting the two mixed pairings in (2). The equations with one or three new indices follow from orthogonality of the mixed and pure output spaces. All repeated-index identities are automatic by skew symmetry. This proves the extension. The new coefficient vectors may be scaled by any common factor $`t\gt 0`$ in this array. Pure new outputs then scale by $`t^2`$, mixed outputs by $`t`$. This preserves (1), fixes the old block, and makes its added trace as small as desired. At finite stages no bound on $`M`$ as dimensions grow is needed.

Fix an orthonormal output basis at each stage by extending the basis previously chosen. All new outputs are taken in the span of the vectors actually used. There are three finite constructions.

* **Determining an output pairing.** For distinct existing unit output vectors $`k_i,k_j`$, adjoin four coefficients and prescribe only $`v_{12}=k_i,v_{34}=k_j`$, together with the forced skew transposes. Feasibility of the new pure block follows from $`k_i\perp k_j`$. Its equation after insertion of $`H`$ reads $`\langle Hk_i,k_j\rangle=0`$. To force equality of the diagonal entries, prescribe $`v_{12}=v_{34}=k_i`$, $`v_{13}=v_{24}=k_j`$, with other entries zero. Then the ordinary equation reads $`1-1=0`$ and the modified equation reads $`\langle Hk_i,k_i\rangle=\langle Hk_j,k_j\rangle`$. The factor $`t^4\gt 0`$ cancels from each homogeneous equation.
* **Forcing infinite coefficient rank.** Given $`k_j`$ and an integer $`m\ge1`$, adjoin $`p_1,\ldots,p_m,q_1,\ldots,q_m`$. For $`i\lt l`$ take fresh orthonormal outputs $`h_{il}\perp K_0`$, extended by $`h_{li}=-h_{il}`$ and $`h_{ii}=0`$. Prescribe $`v(p_i,q_l)=\delta_{il}k_j`$ and $`v(p_i,p_l)=v(q_i,q_l)=h_{il}`$. The only nontrivial two-plus-two equations reduce to $`\langle h_{ij},h_{kl}\rangle=\delta_{ik}\delta_{jl}-\delta_{il}\delta_{jk}`$. Three-plus-one equations use orthogonality to $`k_j`$, and pairings of distinct wedges inside the same group vanish. Thus (1) holds. For any algebraic linear functional $`\ell`$ on the span of the outputs, the rectangular array $`\ell(F(p_i\wedge q_l))`$ equals $`t^2\ell(k_j)I_m`$. Future extensions preserve it.
* **An opposite-sign test pair.** Adjoin one positive unit coefficient $`p`$ and one negative unit coefficient $`q`$ with $`v(p,q)=s k_\mathrm{new}`$ for an output orthogonal to every old output. Set the old–new mixed vectors to zero, as allowed in (2). This adds trace $`\mu=s^2\gt 0`$, with no change to old entries. It gives a fixed pure-wedge diagonal of size $`\mu`$ on $`p\wedge q`$.

## The infinite extension and its properties

Start with any finite trace-one seed. Run finite rounds, appending one opposite-sign pair in each and applying the first two constructions by (2). At round $`n`$, take all the first $`\min(n,\dim K_{\rm start})`$ output axes at its start. Impose the off-diagonal and common-diagonal equations for all pairs among them and apply the rank construction for each of these axes with $`m=n`$. Include each newly used output direction in the extended basis. Since the basis is extended by appending finite sets, every fixed axis belongs to these lists at all sufficiently large rounds. The separate opposite-sign pairs ensure that infinitely many output axes occur. Each dimension used at a finite round is finite.

The trace budgets can be chosen as follows. Number the individual additions $`l=1,2,\ldots`$ in order. Require the trace added at step $`l`$ to be at most $`2^{-l}\min(\epsilon,1,\mu_1,\ldots,\mu_j)`$, where the $`\mu_i\gt 0`$ are masses of all opposite-sign pairs installed at earlier steps. Make a strict choice when necessary. At every step this is a positive number. A later step can always obey the budget by rescaling its new coefficients. The sum of later trace costs after any marked pair is at most that pair's mass, and all added traces sum to less than $`\epsilon`$. Let the countably many coefficient vectors be an orthonormal family extending the initial coefficient space in $`V`$, with each marked pair in the prescribed physical signs. There is ample room in both signs. Define zero outputs on unused orthogonal coefficient directions.

All pairings defined at a finite stage are fixed forever. The sum of squared norms of the output vectors over unordered coefficient pairs is the total trace $`1\le T\lt 1+\epsilon`$. The array therefore defines a Hilbert–Schmidt map $`F`$, and $`F^*F`$ is a genuine positive trace-class dual by (1) and continuity. At each stage the basis spans the finite output space actually generated by its pair vectors. In (2) the fresh space can be chosen as the span of the Gram vectors; new pure outputs are generated by their specified entries. Thus, for the algebraic span $`X_0`$ of the basis wedges, $`F(X_0)`$ is exactly the algebraic span of the output basis. Unused wedge coordinates have zero image. Infinitely many orthogonal output axes occur, so $`B`$ has infinite operator rank.

**Closed support and exposure.** Set $`S=(\ker F)^\perp=(\ker B)^\perp`$. Let $`D`$ be any positive feasible trace-class operator supported in $`S`$. The formula $`s(Fx,Fy)=\langle Dx,y\rangle`$ for $`x,y\in X_0`$ defines a symmetric bilinear form on $`F(X_0)`$: if $`F(x-x')=0`$, then $`D(x-x')=0`$. This algebraic form can be evaluated on every output basis vector. The determining constructions force $`s(k_i,k_j)=0`$ for $`i\ne j`$ and $`s(k_i,k_i)=c`$ for all $`i`$. Consequently $`\langle Dx,y\rangle=c\langle Fx,Fy\rangle`$ on $`X_0`$, and boundedness on the original wedge space gives $`D=cB`$ there. This proof imposes no continuity assumption on $`s`$ in the output norm. For a positive trace-one state $`D`$, equality $`\mathrm{tr}(P_SD)=1`$ is equivalent to its support lying in $`S`$, since $`\|(I-P_S)D^{1/2}\|_{\rm HS}^2=1-\mathrm{tr}(P_SD)`$. Thus $`B/T`$ is the unique maximizer of this bounded linear functional. A trace-class functional exposes it as well. For an orthonormal basis $`(g_j)`$ of $`\ker F`$, take $`Q=-\sum_j2^{-j}g_jg_j^*`$. Then $`\mathrm{tr}(QD)\le0`$ and equality forces $`D^{1/2}g_j=0`$ for every $`j`$.

For $`0\ne z\in S`$ the formula $`\ell_z(Fx)=\langle z,x\rangle`$ defines a nonzero linear functional on $`F(X_0)`$. It is well-defined because $`z\perp\ker F`$, and nonzero because $`X_0`$ is dense. Choose $`k_j`$ with $`\ell_z(k_j)\ne0`$. In every rank construction for this axis the rectangular submatrix of the wedge coordinates of $`z`$ is $`t^2\ell_z(k_j)I_m`$, for arbitrarily large $`m`$. Hence $`z`$ has infinite coefficient rank. This argument applies to the entire closed support, even when $`z`$ is outside $`\mathrm{ran}B^{1/2}`$. For any finite $`U`$ its wedge projection $`P`$ has finite-coefficient range, and

**(3)**

```math
(\overline{B^{1/2}\ker P})^\perp =\{h:B^{1/2}h\in\mathrm{ran}P\}=\ker B^{1/2}.
```

This proves assertion 2, even with $`\overline{\mathrm{ran}B^{1/2}}`$ in place of $`B^{1/2}\mathrm{ran}P`$.

For a marked pair, put $`\widehat B=B/T`$. The antisymmetric normalization gives $`J_{\widehat B}(p,q)=\mu/(2T)`$. In the final normalization its original contribution to each marginal is also $`\mu/(2T)`$. Subsequent costs increase the sum of incident squared output norms at each of those vertices by at most the total later trace, at most $`\mu`$. Thus $`r_{\widehat B}(p),r_{\widehat B}(q)\le\mu/T`$, giving ratio at least $`T/(2\mu)`$. The marked masses tend to zero, so the ratios are unbounded.

To remove arbitrary finite physical directions, let $`R_\pm`$ be the two sign compressions of the marginal of $`\widehat B`$, and put $`D_\pm=\mathrm{ran}R_\pm^{1/2}`$ in the closures of their ranges. The map $`P(R_+^{1/2}x,R_-^{1/2}y)=\widehat B^{1/2}(x\otimes y)`$ is well-defined and bilinear. The marginal bound $`J_{\widehat B}(x,y)\le r_{\widehat B}(x)\|y\|^2`$ gives $`\|P(u,R_-^{1/2}y)\|\le\|u\|\|y\|`$, and likewise in the other variable. If $`P`$ were bounded on the images of two finite-codimensional physical spaces, successive separate approximation gives the same bound on the intersections of $`D_\pm`$ with the two closed image spans. Each span has finite codimension. Decompose $`D_\pm`$ into that intersection and finitely many fixed representatives of its quotient, using bounded quotient coordinates. The one-variable bounds for the representatives then give a global bound, contradicting the marked pairs. [Opposite-sign occupation correlations](../plateau/correlations.md)

The original compression after normalization is $`B_0/T`$. For the trace-norm assertion decompose $`F`$ relative to $`P=\Lambda^2P_{U_0}`$ and its complement. The squared Hilbert–Schmidt norms of the columns are $`1`$ and $`T-1`$. Their off-diagonal Gram block has trace norm at most $`\sqrt{T-1}`$ by the Schatten inequality. Hence

**(4)**

```math
\|\widehat B-B_0\|_1\le[2(T-1)+2\sqrt{T-1}]/T .
```

For an arbitrary trace-one feasible dual use increasing finite coefficient compressions and renormalize. They stay feasible, and converge in trace norm. Applying (4) proves density.

Any barycentric representation of an extreme point by feasible trace-one states is concentrated on that point. Indeed the integral over any measurable set is a dominated feasible part, hence equals its mass times the barycenter. Testing a countable determining family of matrix elements then gives almost sure constancy. In particular these explicit approximants escape the earlier exclusion of barycenters of finite-rank feasible duals.

## Baire category and the two operator ranges

The feasible trace-one set is closed in trace class, hence is a complete metric space. The nonextreme points form a countable union of closed sets: for some $`k`$ they are the midpoints of two feasible states separated in trace norm by at least $`1/k`$. To prove closedness, if the midpoints $`B_n\to B`$, both component states are bounded by $`2B_n`$. A finite-rank projection capturing all but $`\eta`$ of the trace of $`B`$ therefore captures all but $`O(\eta)`$ of both components for large $`n`$. Positivity bounds the off-diagonal errors by $`O(\sqrt\eta)`$. The components are relatively compact in trace norm, and the defining conditions pass to a subsequence and its limit. Thus extremality is $`G_\delta`$; infinite operator rank is also $`G_\delta`$ since rank at most $`m`$ is closed.

The presence of a nonzero finite-coefficient-rank vector in the *actual range* of $`B^{1/2}`$ amounts, for some positive integers $`k,m`$, to the existence of $`z`$ with coefficient rank at most $`m`$, $`\|z\|\ge1/k`$, and $`zz^*\le B`$. Indeed a square-root image can be rescaled to satisfy this domination, and conversely domination makes the functional $`B^{1/2}x\mapsto\langle z,x\rangle`$ bounded. Each such set is closed. For a convergent sequence of $`B_n`$ the same finite-rank tightness bounds show that the possible $`z_n`$ are relatively compact in the wedge Hilbert norm. Coefficient rank at most $`m`$ is closed under Hilbert–Schmidt convergence of the associated skew matrices. Condition 3 is $`G_\delta`$: global unboundedness is the intersection over integers $`M`$ of the open conditions that $`J_B(x,y)\gt M r_B(x)r_B(y)`$ for some opposite-sign pair. Zero marginal implies zero joint mass. The finite-codimensional reduction makes the global and all-tail formulations equivalent.

Faithful feasible states, those with $`\ker B=0`$, also form a dense $`G_\delta`$. A positive summable diagonal with every basis wedge assigned a nonzero weight is faithful and feasible, since each diagonal term is a simple-wedge projector. Mixing an arbitrarily small amount into any feasible state proves density. Faithfulness is equivalent to dense image of $`B`$, and hence to the conjunction, for each vector $`e`$ in a countable orthonormal wedge basis and each integer $`k\gt 0`$, of the open conditions $`\|e-Bx\|\lt 1/k`$ for some $`x\in X`$. Baire's theorem and the exposed approximations above now give a dense $`G_\delta`$ of faithful infinite-rank extreme states whose actual square-root ranges contain no nonzero vector of finite coefficient rank and whose opposite-sign correlations diverge on every pair of finite-codimensional tails. In contrast, the approximants in Theorem 1 have closed supports missing every nonzero finite-rank coefficient skew matrix. This stronger family is dense and meagre because all its states are unfaithful.

## Exact energy excludes the marked exposed approximants

Let $`C`$ be a bounded self-adjoint observable on $`X`$, and let $`\lambda`$ be an upper bound for its energy on the feasible trace-one states. Write $`G=\lambda I-C`$ and $`d(B)=\mathrm{tr}(GB)`$, allowing any finite positive trace. For a marked physical pair $`p,q`$, put $`e=p\wedge q`$, $`\mu=\|Fe\|^2`$, and $`P=\Lambda^2P_{\{p,q\}^\perp}`$. The compression $`PBP`$ is feasible because coefficient projection preserves (1). The rank-one operator $`ee^*`$ is feasible since $`e`$ is simple. With $`N=B-PBP-\mu ee^*`$, trace duality gives

**(5)**

```math
d(B)\ \ge\ \mu\bigl(\lambda-\langle Ce,e\rangle\bigr)-\|G\|\|N\|_1.
```

There is a quantitative estimate specific to these arrays. Let $`\delta`$ be the total trace added after this pair was installed. Decompose the kept coefficient wedge into its old part $`P_0`$ before the marked pair and its remaining part $`P_1`$. The discarded wedge equals $`\mathbb Re\oplus Q_1`$. The columns of $`FQ_1`$ through a coefficient earlier than the pair are zero. Every nonzero later column of $`FQ_1`$ is an old–new mixed output in (2) and is perpendicular both to $`Fe`$ and to all outputs in $`FP_0`$. Also $`Fe\perp FP_0`$ by construction. Set $`t=\|FQ_1\|_{\rm HS}^2`$ and $`u=\|FP_1\|_{\rm HS}^2`$. Then $`t+u=\delta`$. The diagonal block of $`N`$ on the discarded wedge is positive with trace $`t`$. Its other diagonal block is zero. The single off-diagonal block has trace norm at most $`\sqrt{\mu u}+\sqrt{tu}`$ by the Schatten inequality. Therefore

**(6)**

```math
\|B-PBP-\mu ee^*\|_1 \le t+2\sqrt{\mu u}+2\sqrt{tu} \le 2\sqrt{\mu\delta}+2\delta .
```

At step $`l`$ the trace budget above gives $`\delta/\mu\le 2^{-l}`$. In the Toeplitz problem every fixed $`a\lt 1`$ has a number $`\eta_a\gt 0`$ such that $`\langle C_a e,e\rangle\le1-\eta_a`$ for every unit simple wedge $`e`$. Thus, whenever $`\lambda=\gamma(a)\ge1`$, the right side of (5) is strictly positive for all sufficiently late marked pairs. Every state in this particular exposed construction is strictly suboptimal, including those lying arbitrarily close to the true optimum. No uniform positive gap for the whole family follows, since the mass $`\mu`$ of the usable pair can tend to zero. [Uniform gap for simple wedges](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-unit-level-duals.md)

More generally, suppose a finite group of new coefficients is first attached with mixed columns to the previous coefficients zero and pure output perpendicular to the previous output. Write $`D`$ for its positive feasible pure block, $`\mu=\mathrm{tr}D\gt 0`$, and $`P`$ for deletion of the entire group. If future columns coupling the group to later inputs are perpendicular to both old pure output spaces, the proof of (6) applies with $`D`$ in place of $`\mu ee^*`$. Formula (5) then uses the gap $`g=\lambda-\mathrm{tr}(CD)/\mu`$. For $`g\gt 0`$ and $`\|G\|\gt 0`$, an exact optimizer requires $`\delta/\mu\ge(\sqrt{1+2g/\|G\|}-1)^2/4`$. For an approximate optimizer the bound retains the absolute deficit $`d(B)`$ on its left.

## A two-dimensional occupation bound for every optimizer

Let $`B`$ be any positive trace-class Plücker dual with marginal $`R=\mathrm{Tr}_2B`$. For a coefficient plane $`U`$ with orthonormal basis $`p,q`$, put $`e=p\wedge q`$, $`\mu=\langle Be,e\rangle`$, $`W=U^\perp`$ and $`R_U=P_UR|_U`$. Let $`M=2R_U-\mu I_U`$. Its diagonal entries are $`t_p=\sum_j\|F(p\wedge w_j)\|^2`$ and $`t_q=\sum_j\|F(q\wedge w_j)\|^2`$ for any orthonormal basis $`(w_j)`$ of $`W`$. The off-diagonal entry is the corresponding summed inner product. These identities follow by the unit antisymmetric embedding and show that $`M`$ is positive semidefinite.

Choose an orthonormal basis of $`U`$ diagonalizing $`M`$. The orientation of $`e`$ affects none of the estimates. On the basis of the output space of $`F`$, write $`a_\nu,b_\nu\in W`$ for the coefficient rows of $`w\mapsto F(p\wedge w),F(q\wedge w)`$. Relation (1) gives $`P_{\Lambda^2W}Be=\sum_\nu a_\nu\wedge b_\nu`$. The sum converges absolutely and has norm at most $`\sqrt{t_pt_q}=\sqrt{\det M}`$ by Cauchy–Schwarz. On the sector $`U\wedge W`$ the squared norm of the projection of $`Be`$ is at most $`\mu(t_p+t_q)`$, by Cauchy–Schwarz applied to $`Fe`$ and each one-slot column. These sectors are orthogonal. Thus $`\|Be-\mu e\|^2\le\det M+\mu\mathrm{tr}M`$ and $`\|Be\|^2\le\det(\mu I_U+M)=4\det R_U`$. Multilinearity of the wedge and the transformation law for a two-dimensional Gram determinant give, for arbitrary $`x,y\in V`$,

**(7)**

```math
\|B(x\wedge y)\|^2 \le4\bigl(r_B(x)r_B(y)-\langle Rx,y\rangle^2\bigr).
```

For every $`\sigma\gt 0`$, the spectral part $`B_\sigma=B\mathbf1_{[\sigma,\infty)}(B)`$ satisfies $`B_\sigma\preceq B^2/\sigma`$. Projecting $`x\otimes y`$ to the unit antisymmetric embedding gives $`(x\wedge y)/\sqrt2`$. Hence $`J_{B_\sigma}(x,y)\le 2r_B(x)r_B(y)/\sigma`$ at every pair, whether or not the spectral part is feasible. Relative to the marginal of the original $`B`$, divergence of the opposite-sign occupation ratio on any two tails must already occur in $`B-B_\sigma`$ for every fixed $`\sigma\gt 0`$.

For the natural Gram $`C\ge0`$, write $`G=\lambda I-C`$, $`d=\mathrm{tr}(GB)`$, $`g=\lambda-\langle Ce,e\rangle`$ and $`h_e=\|(I-ee^*)Ce\|`$. Assume $`\lambda`$ is an upper bound for the feasible trace-one energy, so $`d,g\ge0`$. Then every feasible $`B`$ satisfies

**(8)**

```math
\mu g\ \le\ \lambda\sqrt{\det M} +h_e\sqrt{\det M+\mu\mathrm{tr}M} +\sqrt{d\mu g}.
```

Indeed represent $`B`$ by a column factor $`Z=\sum_\nu z_\nu\otimes k_\nu`$, with $`z_\nu=F^*k_\nu`$. In the basis of $`U`$ just chosen take the coefficient shear $`I+sA`$ with $`Ap=u q`$, $`Aq=u^{-1}p`$, $`A|_W=0`$ and $`u\gt 0`$. Its determinant on $`U`$ is $`1-s^2`$. Write $`Z_e`$ for the factor in $`\mathbb Re`$. The exterior image of $`Z`$ is $`Z+sY-s^2Z_e`$, where $`\|Y\|^2=u^2t_p+u^{-2}t_q`$. This uses orthogonality of the $`q\wedge W`$ and $`p\wedge W`$ images. Every exterior pushforward is feasible for all real $`s`$. Its deficit, averaged at $`s`$ and $`-s`$, is a nonnegative polynomial $`d+a_2s^2+\mu g s^4`$. Thus $`a_2\ge-2\sqrt{d\mu g}`$, including zero constant or leading coefficients. On the other hand $`a_2=\langle GY,Y\rangle-2\langle GZ,Z_e\rangle`$, with $`G`$ acting on the wedge factor. Here $`G\preceq\lambda I`$, and $`\langle GZ,Z_e\rangle=\langle Ge,Be\rangle\ge\mu g-h_e\|Be-\mu e\|`$. Taking the infimum over $`u\gt 0`$ gives (8), including vanishing $`t_p`$ or $`t_q`$.

In particular let $`K=\|G\|\gt 0`$ and $`\mu\gt 0`$. The quadratic coefficient also satisfies $`\langle GY,Y\rangle\le K\|Y\|^2`$ and $`h_e\le K`$. At exact optimality $`d=0`$, using $`\sqrt{\det M}\le \mathrm{tr}M/2`$ and inverting $`y=x/2+\sqrt{x+x^2/4}`$ gives

**(9)**

```math
\frac{\mathrm{tr}M}{\mu} \ \ge\ \frac{(g/K)^2}{1+g/K}.
```

There is also a lower bound linear in $`g/K`$. Every vector in $`p\wedge V`$ is simple, so $`G`$ restricts to a positive form there, and likewise on $`q\wedge V`$. Write $`Z_p,Z_q`$ for the two one-slot sectors and $`t=\mathrm{tr}M`$. Cauchy–Schwarz within each positive form gives $`|\langle G(Z_p+Z_q),Z_e\rangle|\le\sqrt{K\mu g}(\sqrt{t_p}+\sqrt{t_q})\le\sqrt{2K\mu g t}`$. Using $`u=1`$ in the shear and bounding the fully external term by $`K\sqrt{\det M}\le Kt/2`$ yields $`\mu g\le Kt+\sqrt{2K\mu g t}+\sqrt{d\mu g}`$. At an exact optimizer this gives $`t/\mu\ge g/[(2+\sqrt3)K]`$.

Thus every optimizer on a fixed Toeplitz band with $`\gamma(a)\ge1`$ places a uniformly positive mass relative to $`\mu`$ in the one-slot sector for every coefficient plane with $`\mu\gt 0`$. This conclusion holds for arbitrary ranks and original signs, without the construction of Theorem 1. If $`Ce=0`$ and $`\lambda\gt 0`$, (8) gives $`\mu^2\le\det M`$ at exact optimality. Since $`M=2R_U-\mu I`$, this says $`J_B(p,q)\le\det R_U/\mathrm{tr}R_U`$ when $`\mathrm{tr}R_U\gt 0`$. It applies in particular when $`p,q`$ have the same physical sign: their one-sided Toeplitz operators commute. For the marked approximants $`\mathrm{tr}M/\mu\to0`$, violating (9). Whether another exposed optimizer can remain optimal on a strictly larger unit band is open.
