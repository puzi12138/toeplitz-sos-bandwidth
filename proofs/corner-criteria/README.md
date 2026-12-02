# Every three-by-five Toeplitz corner restriction is a sum of squares

**English** · [简体中文](README.zh-CN.md) · [Positive mixed deficit](deficit.md) · [PDF](../../pdf/toeplitz-three-by-five-corner.pdf)

## Statement and scope

Let $`E`$ and $`V`$ be the real profile spaces on the positive and negative offsets of a Toeplitz corner. A profile can specify any linear combination of the admissible diagonals. The two signs may use different spaces. Nonoverlap concerns the disjoint coordinate ranges for the two physical ends of the matrix. The signs may use the same depth profiles. A nonoverlapping corner has the two off-diagonal Hankel blocks $`H_f(u,v)=f(u+v)`$ after reversing the coordinates on one half of the physical space. The coefficient metric is $`L^2((0,\infty),t\,dt)`$ in the continuous model. For an order-$`n`$ finite matrix, the integer depth of a noncentral offset $`k`$ is $`p=n-|k|`$. Depths $`p\le\lfloor n/2\rfloor`$ give this model with entries $`f_{i+j+1}`$ and metric $`\sum_p p f_p^2`$. An additional scalar diagonal commutes and contributes only its exterior metric.

**Theorem.** If $`\dim E\le3`$ and $`\dim V\le5`$, the original Böttcher–Wenzel quartic on the corner is a sum of squares of real bilinear polynomials in the coefficients of $`X,Y`$. The signs may be interchanged. The conclusion holds for finite discrete corners and for finite-dimensional restrictions of the continuous half-line, with arbitrary support overlap among the profiles. In particular it covers all feasible duals with positive mixed deficit.

Together with the earlier results for two profiles on either side and for four on each side, this requires at least nine independent signed profiles in total for a strict nonoverlapping corner witness. At total dimension nine the remaining unordered pairs are $`(3,6)`$ and $`(4,5)`$. The last section gives an extension to actual Toeplitz bands with unequal depth cutoffs or small overlap. The limiting bandwidth interval and the question of a positive-length unit level remain as before. [Earlier dimension bounds and corner normal form](background.md)

## The two Hankel blocks

Write $`L_W(A\wedge B)=[A,B]/\sqrt2`$ for a profile subspace $`W`$ identified with its real self-adjoint Hilbert–Schmidt Hankel operators. Equip the common target of the $`L_W`$ with the Hilbert–Schmidt metric. For $`z=x\wedge y`$, the half deficit at multiplier $`m`$ is $`m\|z\|^2-\|[X,Y]\|_{\rm HS}^2/2`$. At $`m=1`$, after the full Plücker transfer, the mixed block is $`I-U`$ and the pure block is
```math
\begin{pmatrix} I&T\\ T^*&I\end{pmatrix},
\qquad T=L_E^*L_V .
```
Here the two pure spaces have opposite orientations. To recall the normalization, transferring a mixed pair at $`(p,q),(p+h,q+h)`$ exchanges its two negative indices and introduces a pure pair of gap $`h`$. The new mixed length on a sum-$`s`$ fiber is $`\min(x,s-x,y,s-y)`$. Integrating in $`y`$ over $`(0,s)`$ gives $`x(s-x)`$, the row metric. The same row sum holds on the integer fiber by summing its level sets. The length is an integral or sum of rank-one positive kernels, so $`0\preceq U\preceq I`$. For the pure term the physical commutator on the upper diagonal of gap $`h`$ is the integral of $`(f\wedge g)(x,x+h)`$ for $`x\ge u`$ at position $`(u,u+h)`$. Squaring, integrating, and including the negative transpose gives the gap kernel $`\min(x,y)`$ for the half squared commutator. The corresponding finite sum starts at $`x=u+1`$. Polarization gives the displayed cross map. These identities persist under compression to the two profile spaces. [Corner transfer with both metrics](background.md)

A four-form $`\phi`$ on $`V`$ defines the self-adjoint operator $`R_\phi`$ by $`R_\phi[u,v]=\langle\phi,u\wedge v\rangle`$ on $`\Lambda^2 V`$. It evaluates to zero on a simple bivector. Since the projection of $`x\wedge y`$ to $`\Lambda^2 V`$ is simple, $`R_\phi`$ can be added to the negative pure diagonal without changing the polynomial. It suffices to find $`\phi`$ with $`I+R_\phi-T^*T\succeq0`$, the Schur complement of the first identity block.

## Two output directions on a five-dimensional exterior square

**Lemma.** Let $`V`$ be a real Euclidean space of dimension at most five. Suppose $`S`$ is a linear map on $`\Lambda^2 V`$ with rank at most two and $`\|Sz\|\le\|z\|`$ for every simple bivector $`z`$. Then $`I+R_\phi-S^*S\succeq0`$ for some four-form $`\phi`$.

It suffices to prove the statement in dimension five, by extending $`S`$ through the exterior square of an orthogonal projection. For a positive operator $`D=\sum_j z_j z_j^*`$ write $`\mathcal B(D)=\sum_j z_j\wedge z_j`$. This depends linearly on $`D`$, since $`\langle\phi,\mathcal B(D)\rangle=\operatorname{tr}(R_\phi D)`$. The cone of sums of a positive operator and a four-form operator is closed. Indeed the four-form has trace zero, so convergence of such sums bounds the traces and hence the norms of their positive summands. Finite-dimensional separation reduces the lemma to
```math
\operatorname{tr}(S D S^*)\le\operatorname{tr}D
\quad\text{whenever }D\succeq0,\quad\mathcal B(D)=0 .
```
Let $`\Pi`$ project onto $`\operatorname{ran}(D^{1/2}S^*)`$ and set $`Q_0=D^{1/2}\Pi D^{1/2}`$. Then $`0\preceq Q_0\preceq D`$, $`\operatorname{rank}Q_0\le2`$ and $`S Q_0 S^*=S D S^*`$. We construct $`Q'\succeq Q_0`$ as a sum of simple bivector projectors with $`\operatorname{tr}Q'\le\operatorname{tr}D`$. The sectional bound applied to those factors proves the trace inequality.

Two elementary observations will be used. On a four-plane, a positive operator with $`\mathcal B=0`$ is a sum of simple bivector projectors. Indeed the self-wedges of a list of Gram factors give the diagonal of a real symmetric trace-zero quadratic form on factor space, in units of oriented four-volume. Choose a unit zero of the form and repeat on its trace-zero orthogonal complement. The resulting orthonormal change of factors makes every self-wedge zero, hence every factor simple. In dimension five the same conclusion holds when the operator has rank at most two. With two factors $`b_1,b_2`$ their self-wedges are opposite. If both vanish we are done. Otherwise the skew normal form shows that each bivector is supported on the four-plane determined by this common nonzero four-vector.

Write $`Q_0=\sum_{i=1}^k b_i b_i^*`$ with $`k\le2`$ and $`r=\sum_i b_i\wedge b_i`$. For $`r=0`$ take $`Q'=Q_0`$. For $`r\ne0`$, choose the unit normal $`v`$ and orient $`H=v^\perp`$ so that $`r=\|r\|\operatorname{vol}_H`$, using the metric to identify forms and vectors. Every bivector $`z`$ in dimension five has at most two skew planes, so $`\|z\wedge z\|\le\|z\|^2`$. Applying this to the factors of $`D-Q_0`$ gives $`\|r\|\le\operatorname{tr}(D-Q_0)`$. Choose an anti-self-dual bivector $`e`$ of $`H`$ with $`\|e\|^2=\|r\|`$. Then
```math
Q'=Q_0+ee^*,\qquad \mathcal B(Q')=0,\qquad
\operatorname{tr}Q'\le\operatorname{tr}D .
```
If all $`b_i`$ lie in $`\Lambda^2 H`$, the four-plane observation applies. Otherwise write one factor as $`b=v\wedge w+b_H`$ with $`0\ne w\in H`$. Orthogonal projection from the anti-self-dual bivectors of $`H`$ to $`\Lambda^2(H\cap w^\perp)`$ is an isomorphism. Both spaces have dimension three, and the Hodge star exchanges the kernel of the unrestricted projection, $`w\wedge H`$, with its perpendicular complement. Choose an anti-self-dual $`e_0`$ canceling the projection of $`b_H`$. Then $`b_H+e_0\in w\wedge H`$ and $`b+e_0`$ is nonzero and simple. If $`e_0\ne0`$, choose $`e`$ parallel to $`e_0`$. If $`e_0=0`$, any allowed $`e`$ works. The simple bivector $`b+e_0`$ lies in $`\operatorname{ran}Q'`$. Subtract the largest positive multiple of its projector that preserves positivity. This drops the rank by one by conjugating on the range with $`(Q')^{-1/2}`$. The remainder still has $`\mathcal B=0`$ and rank at most two, so it too decomposes into simple projectors. This proves the lemma.

## A trace bound for three orthonormal symmetric operators

For real self-adjoint Hilbert–Schmidt operators, $`\|L_W(A\wedge B)\|\le\|A\wedge B\|`$. For an orthonormal pair, diagonalize $`A`$ and use $`(d_i-d_j)^2\le2\sum_k d_k^2`$ for its eigenvalues $`d_i`$. Orthogonalizing the pair gives the claim for arbitrary simple wedges.

First take $`\dim E=3`$ and write $`\lambda_1\ge\lambda_2\ge\lambda_3\ge0`$ for the eigenvalues of $`L_E^*L_E`$. Every bivector is simple, so $`\lambda_1\le1`$. Two orthonormal eigenbivectors for the largest two eigenvalues can be written, up to signs, as $`A\wedge B,A\wedge C`$ for an orthonormal triple of symmetric operators. Their two planes share a unit direction $`A`$, and orthogonality of the wedges makes the other two directions orthogonal. In an eigenbasis for $`A`$, the squared commutator on unit symmetric off-diagonal modes has weights $`(d_i-d_j)^2`$, one mode per unordered pair; diagonal modes have weight zero. Any two different pairs have sum of weights at most $`3\|A\|_{\rm HS}^2`$. Indeed their two incidence vectors $`e_i-e_j`$ have squared length two and mutual inner product of absolute value at most one. Bessel's inequality on $`B,C`$ gives weights in $`[0,1]`$ with total at most two on these modes. Hence
```math
\lambda_1+\lambda_2
=\tfrac12\bigl(\|[A,B]\|_{\rm HS}^2+\|[A,C]\|_{\rm HS}^2\bigr)
\le\tfrac32 .
```

We next show $`\lambda_3\le1/2`$. First take real symmetric matrices of size $`d`$. For a unit $`A`$ write its eigenvalues as $`a_1\ge\cdots\ge a_d`$. For $`d\ge3`$, on a unit circle in $`E`$ consider the two open conditions
```math
a_1-a_{d-1} \gt 1,\qquad a_2-a_d \gt 1.
```
For $`d\ge4`$ the two pairs are disjoint, and the sum of their squared gaps is at most $`2\sum a_i^2=2`$. For $`d=3`$ the two gaps add to $`a_1-a_3\le\sqrt2`$. Thus the open sets are disjoint. The antipodal map $`A\mapsto-A`$ exchanges them. They cannot cover the connected circle. At a point outside both sets, every gap except possibly $`(1,d)`$ has absolute value at most one. For $`d=2`$ there is only one unordered pair to begin with. In $`E\cap A^\perp`$ choose a unit $`B`$ perpendicular also to the symmetric off-diagonal mode of the exceptional pair, if present. This is possible because $`\dim(E\cap A^\perp)=2`$. It follows that $`\|[A,B]\|_{\rm HS}^2\le1`$, so the Rayleigh value at $`A\wedge B`$ gives $`\lambda_3\le1/2`$.

Consequently, for every orthonormal triple $`A_1,A_2,A_3`$ of real symmetric operators,
```math
\sum_{i \lt j}\|[A_i,A_j]\|_{\rm HS}^2
=2\operatorname{tr}(L_E^*L_E)\le4 .
```
For real self-adjoint Hilbert–Schmidt operators, compress the three operators by common increasing finite-rank projections converging strongly to the identity on their joint support. These compressions converge in Hilbert–Schmidt norm. Their $`3`$-by-$`3`$ Gram matrices converge to the identity, so multiplying the triples by the inverse Gram square roots gives orthonormal triples with the same limits. The commutators and their Gram matrices converge in norm. This proves the trace and eigenvalue bounds on the half-line as well.

## Projection decomposition and the clipped multiplier

Put $`M=L_E L_E^*`$ on the physical skew space. Its nonzero eigenvalues agree with those of $`L_E^*L_E`$, so $`0\preceq M\preceq I`$ and $`\operatorname{tr}M\le2`$. It is a convex combination of orthogonal projections of rank at most two. To see this, the eigenvalue vector lies in the cube $`[0,1]^3`$ cut by $`\sum x_i\le2`$, adjoining zero coordinates if needed. A point with two fractional coordinates is not a vertex by opposite perturbations. With just one fractional coordinate the sum constraint is slack and that coordinate can be perturbed. Every vertex is thus a zero-one vector with at most two ones. Use its coordinate projection in an eigenbasis of $`M`$.

For every projection $`P_j`$ in this combination, $`P_j L_V`$ contracts simple bivectors. The lemma gives $`L_V^*P_jL_V\preceq I+R_{\phi_j}`$. Taking the same convex combination yields $`T^*T=L_V^*ML_V\preceq I+R_\phi`$. The Schur complement and $`I-U\succeq0`$ give the required real Gram factorization. For $`\dim E \lt 3`$ the range of $`M`$ has dimension at most one, and the same argument applies directly.

For depths in $`[c,H]`$ with $`c \gt 0`$, set $`\sigma=1-(c/H)^2/64`$. For integer depths $`C,\ldots,H`$ set $`\sigma=1-\lfloor C/2\rfloor^2/(16H^2)`$. The sectional estimates for clipped Hankel operators give $`\|L_V z\|^2\le\sigma\|z\|^2`$ on simple bivectors, as well as $`U\preceq\sigma I`$. Applying the lemma to $`P_jL_V/\sqrt\sigma`$ gives $`\sigma I`$ plus a four-form for each projection. Convex combination yields $`T^*T\preceq\sigma I+R_\phi`$. At multiplier $`m=\sqrt\sigma`$ put $`R_\phi/m`$ on the second pure diagonal in addition to $`mI`$. Its Schur complement is positive semidefinite, and $`U\preceq mI`$. This gives a uniform strict gain for continuous $`c \gt 0`$ and for integer $`C\ge2`$. [Proof of the clipped sectional estimates](background.md)

## Actual Toeplitz bands with unequal depth cutoffs

Let $`N`$ be the order in the discrete case or the physical interval length in the continuous case. Let $`H_+,H_- \lt N`$ be upper depth bounds for the two signs and put $`\Delta=(H_++H_--N)_+`$ and $`B=(N-H_+)(N-H_-) \gt 0`$. When $`\Delta=0`$, the coefficient-one theorem extends to these spaces even if some depths exceed $`N/2`$. More generally take $`m_0=\sqrt\sigma`$ from the preceding section, using $`H=\max(H_+,H_-)`$ and a common lower depth cutoff. An admissible multiplier for the actual folded restriction is $`m_0+e`$, where
```math
e=\frac{\Delta^2}{\sqrt{12}\,B}\quad\text{in the continuum},\qquad
e=\frac{\Delta\sqrt{\Delta^2-1}}{\sqrt{12}\,B}
\quad\text{for integral }\Delta\ge1 .
```
For $`\Delta=0`$ set $`e=0`$. In particular $`m_0+e\le1`$ suffices for SOS at the original coefficient.

On a mixed sum-$`s`$ fiber the folded kernel subtracts the nonnegative constant $`(s-N)_+`$ from the half-line kernel. This is a positive semidefinite rank-at-most-one correction to the mixed deficit. On a pure gap $`g \gt 0`$, the raw folded kernel is $`\min(p,r,N-p-g,N-r-g)`$ for the two pairs $`(p,p+g),(r,r+g)`$. Its loss relative to $`\min(p,r)`$ is $`(p+r+g-N)_+`$. On the loss support, $`p \gt N-H_-`$ and $`r \gt N-H_+`$, so the metric denominator $`\sqrt{p(p+g)r(r+g)}`$ is at least $`B`$. Set $`x=H_+-g-p`$, $`y=H_--g-r`$. The loss is bounded by $`(\Delta-g-x-y)_+`$ on $`x,y\ge0`$. The integral of its square is $`(\Delta-g)_+^4/12`$. For integers with $`d=\Delta-g\ge0`$, the sum of its square is $`d(d+1)^2(d+2)/12`$, by grouping according to $`x+y`$. Since $`g\ge1`$ in the discrete case, these fiber Hilbert–Schmidt bounds give operator norm at most $`e`$ uniformly in $`g`$. Taking the direct integral or sum and compressing to the profile wedges preserves the bound. The norm of the pure perturbation with off-diagonal entries given by this loss and its adjoint is also at most $`e`$. Increasing the multiplier by $`e`$ absorbs it. For larger overlaps this comparison alone leaves the sign open. [Folded depth kernels](background.md)
