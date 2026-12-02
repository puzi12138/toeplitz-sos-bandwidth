# Toeplitz corner kernels and lower-dimensional SOS results

**English** · [简体中文](background.zh-CN.md) · [Three-by-five theorem](README.md)

This excerpt from *Corner witnesses for the Toeplitz sum-of-squares bandwidth* gives the corner model, the earlier dimension bounds, and the clipped sectional estimates used in the three-by-five theorem.

For real banded Toeplitz matrices consider the quartic
```math
2(\|X\|_F^2\|Y\|_F^2-\langle X,Y\rangle_F^2)-\|[X,Y]\|_F^2 .
```
A corner restriction uses two disjoint off-diagonal Hankel blocks. Each sign may have its own real profile space, and a profile may prescribe an arbitrary linear combination of diagonals. A strict non-SOS witness on a finite-dimensional restriction at a specified clipped band would give an upper bound on the allowed bandwidth. A feasible dual is a positive trace-class operator on the exterior square whose trace pairing vanishes on every bounded Gram relation that vanishes on simple wedges. A negative pairing with the coefficient-one deficit excludes a positive Gram representative.

The certified bounds for the limiting bandwidth include $`0.99218841 \lt a_- \lt 1`$. [Bandwidth interval](../rational-bracket/README.md) · [Zhu and Nie on the full-width Toeplitz form](https://arxiv.org/abs/2610.08980v3)

## The corner model and the low-dimensional theorem

Let $`I`$ be a compact interval in $`(0,\infty)`$. Use two signed copies of the real raw depth space $`\mathcal H=L^2(I,t\,dt)`$ and extend profiles by zero. The corner matrix model on two copies of $`L^2(0,\infty)`$ uses the off-diagonal Hankel blocks $`H_f`$, where $`H_f(u,v)=f(u+v)`$. Its half Böttcher–Wenzel deficit is the squared exterior norm minus half the squared Hilbert–Schmidt commutator norm. Scaling the depth variable realizes the continuous Toeplitz restriction whenever all retained magnitudes are at least $`1/2`$. The same formulas apply to discrete corner depths $`1,\ldots,\lfloor n/2\rfloor`$, with counting measure in the raw kernels and coefficient metric $`\sum_j j f_j^2`$.

**Theorem 1.** Fix arbitrary finite-dimensional real profile spaces $`E_+,E_-\subset\mathcal H`$, one in each signed copy. The coefficient-one corner deficit on $`E_+\oplus E_-`$ is a real polynomial sum of squares if either of the following holds.

- One of the two profile dimensions is at most two.
- Both profile dimensions are at most four.

The same result holds for the discrete corner. For continuous depths in $`I=[\varepsilon,H]`$, the profile spaces in the theorem have a uniform admissible multiplier $`1-(\varepsilon/H)^2/64`$. For discrete depths $`C,\ldots,H`$, an admissible multiplier is $`1-\lfloor C/2\rfloor^2/(16H^2)`$. In particular, a corner witness must use at least three real profiles on both signs and at least five on one sign. The result allows different profile spaces on the two signs.

## Corner transfer and sectional bound

For the continuous Toeplitz realization put $`L=2H`$. On the first half of the physical interval use coordinate $`u=Lx`$. On the second half use reversed coordinate $`v=L(1-y)`$. A negative offset between these positions has depth $`(u+v)/L`$. The corresponding raw Toeplitz kernel $`L f(L(1-|x-y|))`$ becomes $`f(u+v)`$ under the two unitary changes of coordinates. It vanishes within each same-half block because its offset magnitude must be at least $`1/2`$. The positive side gives the other Hankel block. For discrete order $`n`$, reverse the last $`\lfloor n/2\rfloor`$ matrix coordinates and keep the first $`\lfloor n/2\rfloor`$ in their original order. The two corner blocks then have Hankel entries $`f_{i+j+1}`$ with $`i,j`$ starting from zero. If $`n`$ is odd the unpaired middle position contributes a zero row and column.

Use opposite orientations for the two pure wedge spaces. The full Plücker transfer has mixed block $`B=I-U`$ and pure block
```math
\begin{pmatrix}I&K_{+-}\\ K_{-+}&I\end{pmatrix},
```
where $`K_{+-}`$ denotes the cross compression of a common kernel $`K`$. In the natural mixed Gram the two pairs of depths have the same signed difference, and its length is the minimum of their four depths. On an edge joining $`(p,q)`$ to $`(p+h,q+h)`$, the Plücker identity replaces the ordinary product of mixed coordinates by the product between $`(p,q+h)`$ and $`(p+h,q)`$ plus a product of pure coordinates with opposite sign in the chosen orientations. The new mixed pair has a fixed sum, while the two pure coordinates have a common positive gap $`h`$. All four depths in the kernel and the fibre Jacobian are preserved. In the deficit the pure cross block consequently has sign $`+K_{+-}`$. In the discrete case leave the mixed diagonal terms on the diagonal. [Corner Gram and normal form](../threshold-location/selection-explicit-corner.md)

The mixed operator is the compression of a fixed-sum kernel with raw length $`\min(x,s-x,y,s-y)`$. Its integral in $`y`$ over $`0 \lt y \lt s`$ is $`x(s-x)`$, as is seen by writing the length as $`\int_0^{\min(x,s-x)}{\bf1}_{[r,s-r]}(y)\,dr`$. This is the squared wedge weight on the fixed-sum row. The inequality $`2u(x)u(y)\le u(x)^2+u(y)^2`$ and symmetry give $`U\preceq I`$. The layer representation also gives $`U\succeq0`$. Both inequalities persist after clipping and compression.

The bilinear form $`K`$ on real pure wedges $`\xi`$ is given by
```math
K[\xi,\xi]=\int_0^\infty\!\int_0^\infty\!\int_0^\infty
 \min(x,y)\,\xi(x,x+g)\xi(y,y+g)\,dx\,dy\,dg .
```
Using $`\min(x,y)=\int_0^\infty{\bf1}_{r \lt x}{\bf1}_{r \lt y}\,dr`$ gives $`K\succeq0`$. For $`\xi=f\wedge g_0`$ the physical commutator kernel on an upper diagonal is
```math
[H_f,H_{g_0}](u,u+h)=\int_u^\infty \xi(x,x+h)\,dx .
```
The lower diagonal is its negative transpose. Hence
```math
K[f\wedge g_0,f\wedge g_0]
=\tfrac12\|[H_f,H_{g_0}]\|_{\rm HS}^2
\le \|f\wedge g_0\|^2 .
```
For the inequality, subtract the projection of $`g_0`$ onto $`f`$. For self-adjoint $`H_f`$, in an orthonormal eigenbasis of eigenvalues $`\lambda_i`$, each squared commutator entry is $`(\lambda_i-\lambda_j)^2`$ times the corresponding squared entry of $`H_{g_0}`$. Use $`(\lambda_i-\lambda_j)^2\le2\sum_k\lambda_k^2`$ and $`\|H_f\|_{\rm HS}=\|f\|_{\mathcal H}`$. The formulas first hold for bounded compactly supported profiles and extend by density. On a fixed gap the normalized kernel is at most $`1/\max(x,y)`$, giving the Schur bound four by the weight $`x^{-1/2}`$. In the discrete case the raw row sum is $`\sum_{r=1}^{\min(x,s-x)}(s-2r+1)=x(s-x)`$. The physical Hankel kernel is $`H_f(i,j)=f_{i+j+1}`$ for $`i,j\ge0`$. On an upper diagonal its commutator sums $`\xi(x,x+h)`$ over $`x\ge u+1`$, producing the same minimum kernel.

## The two dimension bounds

Assume $`\dim E_+=2`$. Choose a unit generator $`\xi`$ of its pure wedge and let $`k`$ be the two-form on $`E_-`$ with $`k(w)=K[\xi,w]`$. Positivity of $`K`$ and the sectional bound give
```math
|k(f\wedge g)|^2\le K[\xi,\xi]K[f\wedge g,f\wedge g]\le \|f\wedge g\|^2 .
```
Writing $`k(f\wedge g)=\langle Jf,g\rangle`$ defines a real skew map $`J`$ of operator norm at most one. In fact, for unit $`f`$, $`Jf`$ is orthogonal to $`f`$, so a unit $`g`$ parallel to $`Jf`$ tests $`\|Jf\|`$. On $`\bigwedge^2 E_-`$ let $`E`$ be the Gram relation associated with the alternating four-form $`\frac12 k\wedge k`$. For basis wedges and hence by bilinearity,
```math
(k\otimes k-\bigwedge^2 J)[a\wedge b,c\wedge d]
=k(a,b)k(c,d)-k(a,c)k(b,d)+k(a,d)k(b,c)
=E[a\wedge b,c\wedge d].
```
The pure block with diagonal $`1,I+E`$ and cross row $`k`$ is positive semidefinite by its Schur complement $`I+E-k\otimes k=I-\bigwedge^2 J\succeq0`$. The last operator is positive because $`\bigwedge^2J`$ is self-adjoint and has norm at most $`\|J\|^2\le1`$. If one side has dimension less than two, there is no pure cross row. Exchanging the signs gives the same argument when the small side is the other one.

Now suppose both profile dimensions are at most four. On either side $`E_\bullet`$, the form $`A=I-K_{\bullet\bullet}`$ is nonnegative on simple wedges by the sectional bound. In dimensions at most three every two-vector is simple. In dimension four choose an orientation and let $`J_*=*`$ be the Hodge star on two-vectors. The real skew canonical form writes a two-vector as $`r e_1\wedge e_2+s e_3\wedge e_4`$ in an orthonormal basis. It is simple exactly when $`\langle J_* w,w\rangle=0`$. There is a real number $`\tau`$ with $`A+\tau J_*\succeq0`$. To see this, take $`J_*[x,x]=1`$, $`J_*[y,y]=-1`$. Their two-by-two matrix for $`J_*`$ has trace zero. A real rotation of the two displayed vectors gives vectors $`x',y'`$ which are both $`J_*`$-null. Their $`A`$-values sum to $`A[x,x]+A[y,y]`$, and both are nonnegative. Therefore $`-A[x,x]\le A[y,y]`$ for all such normalized pairs. The supremum of the lower bounds $`-A[x,x]`$ and infimum of the upper bounds $`A[y,y]`$ are finite and correctly ordered, so any $`\tau`$ between them works on positive, negative and null vectors. The pairing for $`J_*`$ is the oriented four-volume, which is an allowed pure Gram relation.

Use this argument to obtain an alternating four-form correction $`E_\bullet`$ on each side with $`I+E_\bullet-K_{\bullet\bullet}\succeq0`$. The corrected pure block is
```math
\begin{pmatrix} I+E_+-K_{++}&0\\0&I+E_--K_{--}\end{pmatrix}
 +\begin{pmatrix} K_{++}&K_{+-}\\K_{-+}&K_{--}\end{pmatrix}.
```
The second summand is positive semidefinite even when the profile spaces are different. Its quadratic form is $`K[\xi_++\xi_-,\xi_++\xi_-]`$ after identifying each pure coordinate space with increasingly oriented two-vectors in the common depth space. The opposite orientation on the second signed copy was already incorporated in the cross block. The sum is positive semidefinite. These corrections leave $`B`$ intact. Real Gram factorization proves Theorem 1 in both cases.

## Uniform gain for clipped depths

Let $`I=[\varepsilon,H]`$ with $`\varepsilon \gt 0`$. For $`x,s-x\in I`$, the clipped fixed-sum row of $`U`$ omits $`0 \lt y \lt \varepsilon`$ and $`s-\varepsilon \lt y \lt s`$. These disjoint end intervals have total raw mass $`\varepsilon^2`$. Thus the row quotient is at most $`1-\varepsilon^2/[x(s-x)]\le1-(\varepsilon/H)^2`$.

For the pure sectional bound, take orthonormal raw profiles $`f,g`$ and write $`A=H_f,B_1=H_g`$. Both physical operators are self-adjoint with unit Hilbert–Schmidt norm. Let $`P`$ be the projection onto $`L^2(0,\varepsilon/2)`$. Then $`PAP=PB_1P=0`$, because the sum of the two physical coordinates is below the clipped depth. Moreover
```math
\|PA\|_{\rm HS}^2=\frac{\varepsilon}{2}\int_\varepsilon^H |f(t)|^2\,dt
\ge \rho:=\frac{\varepsilon}{2H}.
```

Let $`\delta=1-\frac12\|[A,B_1]\|_{\rm HS}^2`$. We show $`\delta\ge\rho^2/16`$. It suffices to treat $`\delta \lt 1/64`$ since $`\rho\le1/2`$. The eigenbasis estimate for $`A`$ yields extreme eigenvalues $`a \gt 0,-b \lt 0`$, with unit eigenvectors $`u,v`$, such that $`(a+b)^2\ge2(1-\delta)`$. Both signs are required because the largest squared difference exceeds one. Since $`(a+b)^2\le2(a^2+b^2)`$, the sum of squares of all remaining eigenvalues is at most $`\delta`$. Put $`A_0=(uu^T-vv^T)/\sqrt2`$. Then $`\|A-A_0\|_{\rm HS}^2=2-\sqrt2(a+b)\le2\delta`$.

Except for the two ordered positions between $`u,v`$, each squared eigenvalue difference divided by two is at most $`(1+\sqrt\delta)^2/2 \lt 3/4`$. With $`h=\langle u,B_1v\rangle`$, this gives
```math
1-\delta\le2|h|^2+\tfrac34(1-2|h|^2).
```
If $`B_0=\operatorname{sgn}(h)(uv^T+vu^T)/\sqrt2`$, then $`\|B_1-B_0\|_{\rm HS}^2=2-2\sqrt2|h|\le8\delta`$. The vanishing compressions of $`A,B_1`$ imply
```math
\tfrac12(\|Pu\|^2+\|Pv\|^2)^2
=\|PA_0P\|_{\rm HS}^2+\|PB_0P\|_{\rm HS}^2\le 10\delta .
```
Here the terms involving $`\langle Pu,Pv\rangle^2`$ cancel upon expansion. Orthogonality of $`u,v`$ gives $`\|PA_0\|_{\rm HS}^2=(\|Pu\|^2+\|Pv\|^2)/2`$. Hence
```math
\|PA\|_{\rm HS}\le5^{1/4}\delta^{1/4}+\sqrt{2\delta}\le2\delta^{1/4},
```
using $`\delta \lt 1/64`$. Together with the projected row energy this proves $`\delta\ge\rho^2/16`$. Thus $`K[f\wedge g,f\wedge g]\le1-(\varepsilon/H)^2/64`$ for all orthonormal pairs.

Set $`\lambda=1-(\varepsilon/H)^2/64`$, so $`\lambda I-U\succeq0`$. The four-dimensional argument works with $`\lambda I-K_{\bullet\bullet}`$ on each side. In the one-row argument the comass of $`k`$ is at most $`\lambda`$, so apply the construction to $`k/\lambda`$ and multiply the resulting block by $`\lambda`$. This proves the stated uniform continuous bound.

For discrete depths $`C,\ldots,H`$, use the projection onto the first $`k=\lfloor C/2\rfloor`$ physical coordinates, numbered from zero. Both initial compressions vanish since $`i+j+1\le2k-1 \lt C`$ for these coordinates. The formula for the row energy gives $`\|PA\|_{\rm HS}^2=k\sum_{t=C}^H|f_t|^2\ge k/H`$. The same proof yields a sectional gap of at least $`k^2/(16H^2)`$, including $`k=0`$. The mixed fixed-sum row omits $`y=1,\ldots,C-1`$ and their reflections, whose total raw mass is $`C(C-1)`$. Thus the same multiplier $`1-k^2/(16H^2)`$ also bounds $`U`$.

## Mixed and pure kernels with a central fold

Let $`N`$ be the physical interval length in the continuous model or the order of the finite matrix. On an admissible fixed-sum fiber, the raw mixed folded kernel is $`\min(p,s-p,q,s-q)-(s-N)_+`$. The smallest complementary depth is $`N-s+\min(p,s-p,q,s-q)`$, giving the stated subtraction from the half-line kernel. The subtracted constant gives a positive semidefinite rank-at-most-one form on that fiber.

For pure coordinates $`(p,p+g),(q,q+g)`$ at gap $`g \gt 0`$, the raw folded kernel is $`\min(p,q,N-p-g,N-q-g)`$. Its difference from the half-line kernel, taken as half-line minus folded, is $`(p+q+g-N)_+`$. Here $`(x)_+=\max(x,0)`$. [Application to actual Toeplitz bands](README.md)
