# Two coefficient directions cannot carry an almost unit Toeplitz dual

**English** · [简体中文](two-directions.zh-CN.md) · [Occupation graphs](graph.md)

Let $`B`$ be a positive, trace-one operator on the real exterior square of a coefficient Hilbert space. Assume that it satisfies every Plücker dual equation. Given a coefficient plane $`U`$, define the mass of label pairs with both slots outside the plane by

```math
h_U(B)=\mathrm{tr}\bigl[(\Lambda^2 P_{U^\perp})B\bigr].
```

On each compact range of bandwidth ratios below one, every true Toeplitz dual of energy sufficiently close to one from below or larger has $`h_U(B)`$ uniformly bounded away from zero for **every** plane. This applies to the continuous problem and to all sufficiently large matrix orders in that range. The plane may depend on the dual and the order. We first identify the exact face $`h_U=0`$ by linear algebra.

## The face covered by two directions

**Theorem 1.** If $`\dim U\le2`$ and $`h_U(B)=0`$, the dual $`B`$ belongs to the trace-norm closed convex hull of the projections onto simple unit bivectors. In finite dimension a finite convex combination suffices.

**Proof.** Positivity and zero mass imply that the range is contained in $`U\wedge H=(\Lambda^2 U^\perp)^\perp`$, where the exterior square on the right is taken on $`U^\perp`$. The one-dimensional case is a single star. In finite dimension choose an orthonormal pair $`p,q`$ spanning $`U`$, put $`W=U^\perp`$, and order the allowed slots as $`p\wedge q`$, $`p\wedge W`$, $`q\wedge W`$. The last two form the positive principal block

```math
M=\begin{pmatrix}A&T\\T^{\ast}&D\end{pmatrix}.
```

The equation with labels $`p,q,i,j`$, $`i,j\in W`$, gives $`T=T^{\ast}`$ because the column $`i\wedge j`$ vanishes. Positivity gives $`\mathrm{ran}T\subset\mathrm{ran}A`$ and $`D-TA^\dagger T\ge0`$ by the Schur complement on $`\mathrm{ran}A`$. Diagonalize $`J=(A^\dagger)^{1/2}T(A^\dagger)^{1/2}`$ there with real eigenpairs $`u_j,t_j`$. With $`v_j=A^{1/2}u_j`$ we obtain

```math
M=\sum_j(v_j,t_jv_j)(v_j,t_jv_j)^{\ast}
  +\begin{pmatrix}0&0\\0&D-TA^\dagger T\end{pmatrix}.
```

The first columns represent $`(p+t_jq)\wedge v_j`$. A square-root factorization of the last block gives columns $`q\wedge v`$. Write the complete column matrix as $`L`$, so $`M=LL^{\ast}`$. If the central variance is $`d`$ and its covariance column against these two slots is $`c`$, positivity gives $`c=Lh`$ with $`\|h\|^2\le d`$. This follows from $`c\in\mathrm{ran}M`$ and $`c^{\ast}M^\dagger c\le d`$ by taking the minimal-norm solution. Adjoin $`h_jp\wedge q`$ to each column. The result remains simple because $`(p+tq)\wedge v+h_jp\wedge q=(p+tq)\wedge(v+h_jq)`$, and $`q\wedge v+h_jp\wedge q=q\wedge(v-h_jp)`$. The remaining central variance $`d-\|h\|^2`$ is simple as well. Normalizing the columns gives convex weights summing to one. For separable $`H`$ take increasing finite coefficient compressions containing $`U`$. They preserve the equations and the zero outside mass and converge in trace norm. Their traces tend to one, giving the asserted closure.

## The dimension is sharp in the abstract cone

Take the five-dimensional space of real traceless symmetric $`3\times3`$ matrices and let $`W`$ be its two-dimensional diagonal subspace. The complementary off-diagonal plane of dimension three will serve as $`U`$. For a vector $`w\in\mathbb R^3`$, let $`J_wx=w\times x`$, and identify the skew operator $`Q\mapsto[J_w,Q]`$ on the symmetric matrices with its bivector $`z_w`$. Every nonzero $`z_w`$ has skew rank four. Indeed a rotation reduces to $`w`$ parallel to the third axis, and the traceless symmetric matrices commuting with $`J_w`$ then form a one-dimensional space. The diagonal matrices commute with each other, so all $`z_w`$ vanish on $`\Lambda^2 W`$ by cyclicity of trace.

The positive block $`\sum_{i=1}^3 z_{e_i}z_{e_i}^{\ast}`$ satisfies all Plücker equations. Its obstruction four-vector $`\sum_i z_{e_i}\wedge z_{e_i}`$ is rotation invariant. Its Hodge dual is a rotation-invariant traceless symmetric matrix, hence zero. The range contains no nonzero simple bivector by the rank calculation, so the normalized block is outside the convex hull in this finite dimension. Thus replacing two by three in Theorem 1 fails even for a rank-three test. Its value on a physical Toeplitz commutator is a separate question. [Construction and feasibility](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-unit-level-duals.md)

## Uniform exclusion on compact ranges of bandwidth

Normalize the physical Gram $`C`$ so that the simple wedge $`x\wedge y`$ has energy $`\|[T(x),T(y)]\|_{\rm HS}^2/2`$ in orthonormal coefficient coordinates. At finite order $`T`$ denotes the Toeplitz matrix map with the corresponding Frobenius normalization. Write $`E(B)=\mathrm{tr}(CB)`$.

**Theorem 2.** For every $`0\lt A\lt 1`$ there are $`\varepsilon_A,\tau_A\gt 0`$ and an integer $`n_A`$ such that $`E(B)\ge1-\varepsilon_A`$ implies $`h_U(B)\ge\tau_A`$ for every plane of dimension at most two. This holds for all continuous bands $`a\le A`$ and all integer orders $`n\ge n_A`$ with $`b/n\le A`$. Neither constant requires a unit-level interval.

**Proof.** We recall two inputs. On any band $`A'\lt 1`$ the energy of a simple unit wedge is bounded by $`s(A')\lt 1`$. The continuous two-window comparison for inputs on $`[-A,A]`$, with cutoff in $`(-A',A')`$, has a real finite-rank coefficient map $`L_N`$ of norm at most one and a high-frequency map. On true positive trace-one tests, writing $`B^0=(\Lambda^2 L_N)B(\Lambda^2 L_N)^{\ast}`$ and $`t_0=\mathrm{tr}B^0`$, the comparison gives

```math
E(B)\le E_{A'}(B^0)+u(A')(1-t_0)+e_N,\qquad u(A')\lt 1,\qquad e_N\longrightarrow0.
```

Here $`u(A')`$ includes the realification factor of the complex high-frequency channel. Both comparisons are uniform in the input test. [Simple-wedge gap](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-unit-level-duals.md) · [Window comparison and trace budget](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-dual-compactness.md)

For any contraction $`L`$ and $`V=LU`$ of dimension at most two, one has

```math
h_V\bigl[(\Lambda^2 L)B(\Lambda^2 L)^{\ast}\bigr]\le h_U(B).
```

This follows by taking exterior squares of $`P_{V^\perp} L=P_{V^\perp}LP_{U^\perp}`$ and comparing squared Hilbert–Schmidt norms after multiplication by $`B^{1/2}`$. The same notation $`h`$ applies without trace normalization.

Suppose $`h_{U_j}(B_j)\to0`$. Fix $`N`$. In the fixed finite-dimensional range of $`L_N`$, pass to convergent subsequences of the low blocks and of the projections onto $`L_N U_j`$, allowing smaller dimensions, along a subsequence attaining the energy upper limit. The limit low block has zero mass outside its limiting plane. By Theorem 1 and the simple-wedge gap its energy is at most $`s(A')`$ times its trace, including when that trace is zero. The window inequality therefore gives

```math
\limsup_j E(B_j)\le \max\{s(A'),u(A')\}+e_N.
```

Taking $`N\to\infty`$ proves a strict gap independent of the varying planes. In particular a sequence with $`h_{U_j}(B_j)\to0`$ and $`\liminf E(B_j)\ge1`$ is impossible.

For integer orders choose $`A\lt A_0\lt A'\lt 1`$. The discrete-to-continuous comparison on the fixed band $`A_0`$ gives two real coefficient contractions with total exterior trace budget at most one. The sum of their continuum energies equals the discrete energy up to $`o(1)`$ uniformly for $`b/n\le A`$ as $`n\to\infty`$. Both images have mass outside their respective image planes tending to zero by the same contraction inequality. Along a subsequence take the two limiting traces. A channel of positive limiting trace inherits the continuous bound after normalization, using $`A_0,A'`$. Channels whose trace tends to zero have energy tending to zero because $`C_{A_0}`$ is bounded. Summing gives the same strict gap. Negating the simultaneous assertion of Theorem 2 would produce tests with $`h_U\lt 1/j`$, $`E\ge1-1/j`$, and either continuous or of orders $`n\ge j`$. One of the two contradictions applies. [Discrete-to-continuous two-window comparison](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-sos-bandwidth-limit.md)

The theorem excludes arbitrarily good two-direction covers even when the rank of the tested dual tends to infinity. It gives no explicit value of $`\tau_A`$ and leaves open whether the two endpoints of the unit level coincide.
