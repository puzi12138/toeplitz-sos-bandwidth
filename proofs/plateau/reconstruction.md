# Trace-norm reconstruction of discrete Toeplitz witnesses on a unit interval

**English** · [简体中文](reconstruction.zh-CN.md) · [Plateau theorems](README.md) · [Opposite-sign correlations](correlations.md) · [Order of contact](contact.md)

Let $`0\lt a\lt b\lt 1`$, $`\gamma(a)=\gamma(b)=1`$, and let the integer half-bandwidths satisfy $`k_n/n\to a`$. Take real finite Plücker duals $`B_n`$ of trace one in the normalized coefficient metric, with natural half-commutator energy tending to one. Write $`H=L^2(\mathbb R;\mathbb R)`$, $`I_a=[-a,a]`$. Denote the continuous trace-one optimizers at $`a`$ by $`\mathcal O_a`$, extended by zero. In exterior coordinates we use the isometric antisymmetric tensor convention. The two coefficient copies in this result represent low frequency and alternating frequency on the integer grid. Each contains both signed Toeplitz labels.

Write $`[a_-,a_+]=\{s:\gamma(s)=1\}`$ for the unit level. Its left endpoint is the limiting fraction of SOS half-bandwidth for the original coefficient. The last section shows how the concentration of opposite-sign correlations can disappear on the remaining directions if the number of directions removed at each order grows without bound. [Limiting SOS bandwidth](../toeplitz-sos-threshold-selection.md)

## The possible limits

Extend the coefficient sequence $`u_i`$ by zero at missing labels. Embed it isometrically by $`J_n`$ in $`H\oplus H`$. On the cell $`[2j/n,(2j+2)/n)`$ its two component functions are

```math
(J_{\nu,n}u)(s)=\frac{\sqrt n}{2}\big(u_{2j}+(-1)^\nu u_{2j+1}\big),\qquad \nu=0,1 .
```

The cell length and the two-by-two orthogonality identity give $`\|J_nu\|^2=\sum_i|u_i|^2`$. Write $`\widetilde B_n=(\Lambda^2J_n)B_n(\Lambda^2J_n)^*`$. These operators are relatively compact in trace norm. In the orthogonal decomposition of the wedge of $`H\oplus H`$ into its first pure sector, mixed sector and second pure sector, their possible limits, as the near-optimal sequence varies, are exactly

**(1)**

```math
tB_0\ \oplus\ 0\ \oplus\ (1-t)B_1,
          \qquad 0\le t\le1,\quad B_0,B_1\in\mathcal O_a .
```

In particular both the mixed-sector mass and the coherence between the two pure sectors tend to zero in trace norm. The characterization includes sequences $`k_n/n\to a`$ approaching the left endpoint of a plateau from below.

**Proof.** Use the real Schwartz interpolation windows $`E_{\nu,n}`$ in the continuous compactness theorem, with spatial cutoff $`\zeta=1`$ near $`I_a`$ and real kernels $`\phi_\nu`$ of integral one. For each fixed smooth compactly supported $`\psi`$, in the old coefficient space,

**(2)**

```math
\|J_{\nu,n}^*\psi-E_{\nu,n}^*\psi\|_2=O_\psi(1/n).
```

Indeed the cell integral for the first adjoint is $`(-1)^{\nu i}n^{-1/2}\psi(i/n)+O_\psi(n^{-3/2})`$ per active label. The second adjoint, after the change of variables $`x=ns-i`$, has the same leading term since $`\zeta(i/n)=1`$. The absolute first moment of $`\phi_\nu`$ bounds the remainder by $`\|(\zeta\psi)'\|_\infty n^{-3/2}\int |x\phi_\nu(x)|\,dx`$. There are $`O(n)`$ labels. Both adjoints are contractions, so their difference tends strongly to zero on fixed tests in $`H`$. This carries over to exterior squares on each fixed wedge test by multilinearity and density.

The compactness theorem for the original two windows gives, on a subsequence, trace-norm limits $`D_\nu`$ of $`(\Lambda^2 E_{\nu,n}) B_n(\Lambda^2 E_{\nu,n})^*`$, with $`\sum_\nu\mathrm{tr}\,D_\nu=1`$ and each nonzero $`D_\nu/\mathrm{tr}\,D_\nu\in\mathcal O_a`$. The proof uses the actual energy comparison in operator norm and the sum of the two exterior trace budgets. By (2) the pure diagonal blocks of $`\widetilde B_n`$ have the same limits in matrix elements. Extract a weak-star limit $`D`$ of the trace-one positive operators along a further subsequence, testing against compact operators. The fixed Hilbert space is separable. Positivity gives $`\mathrm{tr}\,D\le1`$, while its two diagonal blocks already account for mass one. Thus its mixed diagonal block vanishes, as do all rows and columns through that sector. For any low vectors $`u,v`$ and alternating vectors $`w,z`$, the four-label Plücker relation identifies $`\langle u\wedge v,D(w\wedge z)\rangle`$ with a signed difference of two mixed–mixed entries. This finite-rank relation passes through the weak-star limit because $`J_n`$ is a coefficient map. Both entries vanish, and density eliminates the entire off-diagonal block. This proves the asserted form of $`D`$. A finite-rank projection capturing all but $`\varepsilon`$ of its trace captures all but $`2\varepsilon`$ eventually for the subsequence. Cauchy–Schwarz bounds the off-projection trace-norm error by $`2\sqrt{2\varepsilon}`$. Finite-dimensional matrix element convergence gives trace-norm convergence of the whole subsequence. [Two-window compactness](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-dual-compactness.md)

For the converse fix the two weighted optimizers in (1), calling their direct sum $`D`$. Set $`B'_n=(\Lambda^2 J_n^*)D(\Lambda^2 J_n^*)^*`$. This is feasible by pullback of quadratic relations, and its trace tends to one. Indeed $`J_nJ_n^*`$ converges strongly to the identity on the two copies of $`L^2(I_a)`$ after zero extension, since its action on full interior cells is cell averaging and smooth compactly supported interior tests are dense. Missing labels in any bounded number of cells, including the zero label, have vanishing effect on such tests. This also proves that the paired-cell images of $`B'_n`$ converge to $`D`$ in trace norm by finite-rank approximation.

For a pure input on copy $`\nu`$, (2) and this projection convergence give weak convergence of $`E_{\nu,n}J_n^*`$ to the identity from that copy on $`L^2(I_a)`$ to $`H`$. Contractivity upgrades weak convergence to strong convergence on each such vector. Exterior squares therefore recover the designated optimizer in trace norm. The other-window image has trace tending to zero by the common trace budget. Apply this argument to the two summands separately. The two-window comparison in operator norm implies that the discrete energy of $`B'_n`$ tends to $`\sum_\nu\mathrm{tr}(C_bD_\nu)=1`$. Normalizing its trace proves attainability of (1) for the prescribed bandwidth sequence. This asserts convergence of energies, with no sign or rate specified. [Discrete-to-continuum comparison](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-sos-bandwidth-limit.md)

## Joint probabilities relative to their marginals

For a trace-one wedge density $`B`$, extend it by zero to the symmetric sector. Put $`R_B=\mathrm{Tr}_2 B`$ and set

```math
\mathcal K(B)=\sup_{r_B(x)r_B(y)\gt 0}
 \frac{\langle B(x\otimes y),x\otimes y\rangle}{r_B(x)r_B(y)},
 \qquad r_B(x)=\langle R_B x,x\rangle .
```

This is invariant under coefficient isometries. A zero marginal forces the joint probability to vanish by positivity. Each finite sublevel $`\mathcal K(B)\le M`$ is closed in trace norm since partial trace is contractive. For the limit (1), a test in a single copy with weight $`t_\nu\gt 0`$ gives $`\mathcal K(D)\ge\mathcal K(B_\nu)/t_\nu`$. The maximum of these two bounds is attained as a supremum, since the numerator is the sum of the two pure contributions and the two marginal factors multiply to give all four nonnegative products. Zero-weight copies are omitted.

The companion theorem shows $`\mathcal K(B_\nu)=\infty`$ at every $`a`$ with a wider equal unit band. Consequently **every** such discrete near-optimal sequence satisfies $`\mathcal K(B_n)\to\infty`$. For every compact $`K\subset[a_-,a_+)`$ on a positive-length unit level and every finite $`M`$, there are $`\delta,\varepsilon\gt 0`$ and $`N`$ such that all orders $`n\ge N`$ and ratios at distance less than $`\varepsilon`$ from $`K`$ have objective at most $`1-\delta`$ for every trace-one feasible test with $`\mathcal K(B)\le M`$. Otherwise select $`n_j\ge j`$, distances below $`1/j`$ and objectives above $`1-1/j`$. A subsequence converges in ratio to some $`a\in K`$. Fixed-ratio convergence along such sequences bounds the objectives from above by $`1+o(1)`$. The reconstructed limit then contradicts closure of the sublevel. The same argument bounds the endpoint. If a sequence with uniformly bounded $`\mathcal K`$ and objective at least $`1-o(1)`$ has ratios tending to $`r\lt 1`$, then $`a_+\le r`$. This criterion uses a sequence and supplies no certified rate from a single finite matrix.

## Opposite signs and the tails of each signed marginal

It suffices throughout the endpoint criterion to bound the ratio only for a positive-label vector $`x`$ and a negative-label vector $`y`$. Use the signed marginals $`R_\pm=P_\pm R_B P_\pm`$ and call the corresponding supremum $`\mathcal K_{+-}`$. The companion proof uses only opposite signs in the commutator integral. The paired-cell isometry preserves this split, since zero is a cell boundary. A missing zero label may be set to zero. If the scalar identity label is retained and excluded from both signed tests, the embedded unit vector at zero is supported on a cell of length $`2/n`$ and tends weakly to zero. Its mass in the marginal tends to zero by trace-norm convergence to a compact marginal. Deleting that direction changes the compressed marginal by $`o(1)`$ in trace norm by Cauchy–Schwarz, so the same signed limit and spectral-head argument apply. Thus the proof by closedness applies to $`\mathcal K_{+-}`$ itself. In (1) the same maximum formula holds with $`\mathcal K_{+-}`$ in place of $`\mathcal K`$.

There is also a condition independent of the value of the smallest retained marginal eigenvalue. For each fixed integer $`s`$ and each sign, the mass of the signed marginal after the $`s`$ largest eigenvalues has a strictly positive lower limit along every near-optimal sequence at a plateau point with room to its right. Indeed the reconstructed signed marginal converges along a subsequence in trace norm to the direct sum of the two weighted continuous signed marginals. Each nonzero summand has infinite rank by the companion theorem. The trace minus the sum of the first $`s`$ eigenvalues is continuous for positive trace-class operators, by the rank-$`s`$ variational principle. A subsequence with this tail tending to zero is impossible. The same compact-ratio contradiction as above yields a uniform positive tail for objectives sufficiently close to one at all sufficiently large orders near each compact $`K\subset[a_-,a_+)`$. In particular bounding the coefficient dimension on just one sign, while leaving the opposite side unrestricted, gives a uniform objective gap there.

The ratio condition is stronger still in a precise sense. Even after removing the first $`s`$ eigenvectors from each signed marginal of each $`B_n`$, the supremum of the remaining opposite-sign ratios tends to infinity, for **any** choices within degenerate eigenspaces. Suppose the restricted ratios stay bounded along a subsequence. Take the trace-norm limit (1). Each limiting signed marginal has infinitely many positive eigenvalues, so its $`s`$th eigenvalue is positive when $`s\ge1`$. The embedded orthonormal leading eigenvectors have convergent subsequences in norm. Indeed each equals its image under the signed marginal divided by an eigenvalue bounded away from zero, and the marginals converge in norm to a compact operator. Their limits span finite spectral subspaces of the two limiting signed marginals. Project fixed test vectors orthogonal to these heads off the moving heads to pass the ratio inequality to the two limiting tails. In any nonzero pure channel the components of the limiting head vectors belong to finitely many positive eigenspaces of that channel's signed marginal, because the latter is a direct summand. Removing those whole finite-dimensional eigenspaces still leaves unbounded ratios by the continuous theorem, a contradiction. Embedding by zero preserves all tests by coefficient projection. For $`s=0`$ no heads are removed.

## Reconstruction at every level above the Fourier escape bound

The characterization (1) works without an equal wider band at every $`0\lt a\lt 1`$ with $`\lambda=\gamma(a)\gt u_*`$, where $`u_*=\max\{4(1-\sqrt{3/5}),\log(5/2),3/4\}`$. In this version $`\mathcal O_a`$ denotes the trace-one optimizers of value $`\lambda`$, and the discrete objectives tend to $`\lambda`$. In particular (1) applies to a singleton unit level and its right endpoint.

To supply the tightness step fix any ambient $`A\in(a,1)`$ and a cutoff equal to one near $`I_a`$. Put $`c_n=k_n/n+n^{-1/2}`$ (eventually below $`A`$) and $`Q_n=\mathbf1_{|s|\gt c_n}`$. Summing the squared column tails of the interpolation map gives

```math
\|Q_n E_{\nu,n}\|_{\rm HS}^2\le(2k_n+1)\int_{|t|\ge\sqrt n}|\phi_\nu(t)|^2\,dt=o(1).
```

The corresponding exterior cutoff thus changes each unnormalized window output by $`o(1)`$ in trace norm, since the coefficient maps are contractions. Both its trace $`t_{\nu,n}`$ and its energy $`m_{\nu,n}`$ change by $`o(1)`$, with the natural Gram bounded on $`I_A`$. The cutoff output is feasible at $`c_n`$, so $`m_{\nu,n}\le(\lambda+o(1))t_{\nu,n}+o(1)`$ by continuity. The original two-window operator comparison gives $`\sum_\nu m_{\nu,n}\to\lambda`$ and the exterior trace budget gives $`\sum_\nu t_{\nu,n}\le1`$. Since $`\lambda\gt 0`$, along any subsequence on which the two traces converge one has $`\sum_\nu t_\nu=1`$ and $`m_{\nu,n}\to\lambda t_\nu`$. For $`t_\nu\gt 0`$ the trace-normalized cutoff outputs are maximizing sequences on moving bands $`c_n\to a`$. Moving-band compactness above $`u_*`$ now gives their trace-norm limits in $`\mathcal O_a`$. The zero-weight case follows by positivity. This proves exactly the tightness used in (2) and the argument identifying (1). The same recovery proof gives energy tending to $`\lambda`$. [Moving-band compactness theorem](../toeplitz-bandwidth-shape.md)

If $`a`$ is a unit point and for every integer $`p\gt 0`$ one has $`\liminf_{h\downarrow0}(\gamma(a+h)-1)/h^p=0`$, the finite-order boundary contact theorem excludes bounded opposite-sign correlations at every optimizer at $`a`$. The reconstruction just proved transfers the same divergence to every finite-order near-optimal sequence with ratios tending to $`a`$, even without an equal wider band. Conversely a uniformly bounded opposite-sign correlation along one such sequence forces a power-law lower bound $`\gamma(a+h)-1\ge c h^{2m+1}`$ at that point for all sufficiently small positive $`h`$, with $`c\gt 0`$ and finite $`m\ge0`$. This is a sufficient condition for strict separation, with constants depending on a limiting witness. [Contact theorem and its hypotheses](contact.md)

## Removing arbitrary finite-dimensional coefficient spaces

Fix $`s\ge0`$. At order $`n`$, let $`V_{n,+}`$ and $`V_{n,-}`$ be any subspaces of the positive and negative Toeplitz coefficient spaces, both of dimension at most $`s`$. Use the original marginals of $`B_n`$ and restrict the product tests to $`x\perp V_{n,+}`$ and $`y\perp V_{n,-}`$. Then

```math
\inf_{\dim V_{n,+},\,\dim V_{n,-}\le s}
\ \sup_{\substack{x\perp V_{n,+},\,y\perp V_{n,-}\\ r_+(x)r_-(y)\gt 0}}
\frac{\langle B_n(x\otimes y),x\otimes y\rangle}{r_+(x)r_-(y)}
\ \longrightarrow\ \infty .
```

Here $`x`$ uses positive labels, $`y`$ uses negative labels and $`r_\sigma(z)=\langle R_\sigma z,z\rangle`$. Thus the spaces removed can be chosen after inspecting the witness at every order. Removing the leading marginal eigenvectors considered above is one instance.

**Finite-codimension lemma.** For any positive trace-class tensor density $`G`$ on the ambient coefficient tensor square, take its first positive and second negative marginal compressions $`R_\pm`$. If its opposite-sign joint-to-product ratio is bounded on $`V_+^\perp\times V_-^\perp`$ for some finite-dimensional coefficient spaces $`V_\pm`$, the ratio is bounded on the entire signed product.

To prove this, set $`A_\sigma=R_\sigma^{1/2}`$, $`\mathcal D_\sigma=\mathrm{ran}\,A_\sigma`$ and $`K_\sigma=\overline{\mathcal D_\sigma}=(\ker A_\sigma)^\perp`$ in the signed Hilbert space. Identify a coefficient vector modulo $`\ker A_\sigma`$ with its image under $`A_\sigma`$. On $`\mathcal D_+\times\mathcal D_-`$ define the bilinear map with values in the ambient tensor Hilbert space by

```math
Q(A_+x,A_-y)=G^{1/2}(x\otimes y).
```

Its squared norm is at most both $`\|x\|^2\|A_-y\|^2`$ and $`\|y\|^2\|A_+x\|^2`$, by the two partial traces. Thus $`Q`$ is well defined on the quotients. For each fixed argument from its domain, $`Q`$ is continuous in the norm of the other $`K_\sigma`$.

Put $`E_\sigma=A_\sigma(V_\sigma^\perp)`$. A ratio bound $`M`$ gives $`\|Q(u,v)\|\le\sqrt M\|u\|\|v\|`$ on $`E_+\times E_-`$. First fix $`v\in E_-`$ and extend this inequality to $`u\in\mathcal D_+\cap\overline E_+`$ by the continuity just proved. For each such $`u`$ then extend it to $`v\in\mathcal D_-\cap\overline E_-`$. Inside $`K_\sigma`$, every $`h\perp E_\sigma`$ satisfies $`A_\sigma h\in V_\sigma`$. Injectivity on $`K_\sigma`$ gives $`\dim(K_\sigma\ominus\overline E_\sigma)\le\dim V_\sigma`$. The dense range $`\mathcal D_\sigma`$ projects onto this finite-dimensional complement. Choose a finite list $`d_i^\sigma\in\mathcal D_\sigma`$ whose projections form a basis. Then every $`u\in\mathcal D_\sigma`$ is a sum $`u_0+\sum_i c_i d_i^\sigma`$ with $`u_0\in\mathcal D_\sigma\cap\overline E_\sigma`$ and $`\|u_0\|+\sum_i|c_i|\le C_\sigma\|u\|`$, by finite-dimensional coordinate continuity. Expand both arguments of $`Q`$ this way. The term with both zero-subscript arguments satisfies the extended product bound. Each remaining term has a fixed $`d_i^\sigma`$ in one slot and is bounded in the other by the marginal estimate. This proves the lemma.

Suppose the displayed conclusion failed. Select a bounded-ratio subsequence and removal subspaces of fixed dimensions after extraction. Reconstruct its trace-norm limit $`D`$ as in (1). From an embedded orthonormal basis of each $`J_nV_{n,\sigma}`$ extract weak limits of the finitely many basis vectors, and let $`W_\sigma`$ be their span. For each fixed $`x`$ of the correct sign orthogonal to $`W_\sigma`$, the finitely many basis coefficients of $`x`$ tend to zero. Thus $`(I-P_{J_nV_{n,\sigma}})x\to x`$ in norm. Apply the finite ratio inequality to the coefficient pullbacks of these projected vectors. The signed tests lie in the required orthogonal complements. If the scalar zero label is present and excluded, its component in each pullback tends to zero by the shrinking-cell argument above and can be deleted. Trace-norm convergence passes the bound to $`D`$ on $`W_+^\perp\times W_-^\perp`$. The lemma now bounds its full signed ratio, contradicting the unbounded ratio on any positive-weight pure channel of (1).

The compact-set objective gap and the criterion $`a_+\le r`$ above therefore hold when a uniform ratio bound can be obtained *after* removing at most $`s`$ directions on each side at each order. Both $`s`$ and the ratio bound are fixed along the sequence.

**Sharpness of the dimension bound.** Let $`s_n\to\infty`$ be any prescribed sequence of integers, however slowly, and fix any $`k_n/n\to a`$ under the unit-interval hypotheses. There are trace-one feasible tests of energy tending to one and subspaces of dimension at most $`s_n`$ per sign for which the remaining ratio is exactly zero at every sufficiently large order. Both surviving marginal spaces have vectors of positive mass.

Choose a continuum optimizer $`B`$ at $`a`$. On each sign take an increasing sequence of spaces of dimension $`m`$ with dense union, spanned by smooth profiles of compact support in the interior of that sign. Compress both coefficient slots of $`B`$ to their signed sum and normalize for sufficiently large $`m`$. Strong convergence of the coefficient projections gives trace-norm convergence to $`B`$, so the compressed energies tend to one. For fixed $`m`$ the recovery construction in the first carrier also applies to these compressed densities. It gives trace tending to one and energy tending to the energy at that $`m`$. For sufficiently large $`n`$ their coefficient images respect the signs and miss the scalar zero label, by the compact interior supports. A diagonal choice $`m=m(n)\to\infty`$ can be made with $`m\lt s_n`$ and $`m\lt k_n/2`$, and with the normalized recovered energy tending to one.

On each side let $`V_{n,\sigma}`$ contain the recovered coefficient space and choose a unit vector $`h_\sigma`$ in it, adding one dimension if needed. Each $`V_{n,\sigma}`$ can have dimension at most $`m+1\le s_n`$, leaving a unit $`u_\sigma\perp V_{n,\sigma}`$ for large $`n`$. Mix the recovered density with the two simple-wedge projectors on $`u_+\wedge h_-`$ and $`h_+\wedge u_-`$, giving each weight $`\epsilon_n/2`$ and the recovered density weight $`1-\epsilon_n`$, where $`0\lt \epsilon_n\to0`$. Feasibility and trace one are preserved. Nonnegativity of the Gram and $`\gamma_{n,k_n}\to1`$ give convergence of the new energy to one. For every remaining product test the recovered part vanishes and each added wedge pairs to zero, because one of its factors lies in a removed space. Yet $`u_+`$ and $`u_-`$ each have marginal mass $`\epsilon_n/4`$. Thus the residual ratio is zero with a nonempty positive-denominator test set.

There is also no lower rate of divergence for the *unrestricted* opposite-sign ratio in terms of the order alone. For every prescribed $`M_n\to\infty`$ and $`k_n/n\to a`$ as above, there are trace-one feasible tests with energies tending to one and $`\mathcal K_{+-}(B_n)\le M_n`$ eventually. Indeed, each normalized finite compression at a fixed $`m`$ has finite ratio $`K_m`$, by restricting to the supports of its two finite marginals. On its finite signed coefficient space let $`T_{n,m}`$ be the recovery map into the grid. Its metric $`T_{n,m}^*T_{n,m}`$ tends to the identity in norm. For large $`n`$ the map $`T_{n,m}(T_{n,m}^*T_{n,m})^{-1/2}`$ is therefore a sign-preserving isometry differing from $`T_{n,m}`$ by $`o_m(1)`$ in norm. The exterior pushforward by this isometry preserves $`K_m`$ exactly and changes the recovered energy by $`o_m(1)`$, since the discrete Grams are uniformly bounded near $`a\lt 1`$. Choose the diagonal sequence $`m(n)\to\infty`$ slowly enough that $`K_{m(n)}\le M_n`$ and the energy errors tend to zero. The divergence theorem still forces $`\mathcal K_{+-}(B_n)\to\infty`$. This construction prescribes no rate for the convergence of energies.
