# Exact tests on rational step profiles

**English** · [简体中文](step-fem.zh-CN.md) · [Threshold bounds](toeplitz-threshold-location.md) · [Interval search](threshold-bracketing.md)

Fix a rational band radius $`0\lt r\lt 1`$. On an ordered family of disjoint rational intervals $`I_i=[a_i,b_i]\subset[-r,r]`$, use the raw Toeplitz operators with kernels $`T_i(x,y)=\mathbf1_{I_i}(x-y)`$ on $`[0,1]^2`$. Endpoints do not affect the operators. Their Hilbert–Schmidt metric is diagonal with entries $`m_i=\int_{I_i}(1-|t|)\,dt`$. In the ordered wedge basis $`i\lt j`$, the metric $`D`$ has entries $`m_im_j`$ on the diagonal. To use another set of step profiles on these cells, pull back both Gram matrices along the exterior square of the coefficient map.

Write $`P_{ij}(x,y)`$ for the length of the intersection of $`[0,1]`$, $`[x-b_i,x-a_i]`$, and $`[y+a_j,y+b_j]`$. This gives the product kernel $`T_iT_j`$. Put $`V_{ij}=P_{ij}-P_{ji}`$ and define

```math
C_{ij,kl}=\frac12\int_{[0,1]^2}V_{ij}(x,y)V_{kl}(x,y)\,dx\,dy .
```

Let $`Q`$ be a common denominator of all endpoints. The comparisons of the six affine endpoints in $`P_{ij}`$ can change only on lines $`Qx\in\mathbb Z`$, $`Qy\in\mathbb Z`$, or $`Q(x-y)\in\mathbb Z`$. Cut each mesh square along its increasing diagonal. Each $`V_{ij}`$ is affine on both resulting triangles. Same-sign intervals supported on one side of zero commute, since their product is a one-sided convolution on the integration path between $`x`$ and $`y`$. Other pairs are kept, including intervals crossing zero.

On a triangle of area $`A=1/(2Q^2)`$, the integral of two affine functions with vertex vectors $`u,v`$ equals $`A((\sum u)(\sum v)+u\cdot v)/12`$, by the degree-two barycentric moments. Their vertex values have denominator $`Q`$. It follows that $`48Q^4 C`$ and $`48Q^4 D`$ are integer matrices. The verifier builds them from interval intersections. [Exact Gram and dual verifier](../../code/step_fem_certificate.py)

For any proposed rational symmetric matrix $`B`$ the test is

```math
B\succeq0,\qquad B_{ij,kl}-B_{ik,jl}+B_{il,jk}=0\quad(i\lt j\lt k\lt l),
\qquad \operatorname{tr}\bigl(B(C-D)\bigr)\gt 0 .
```

The first two conditions make the pairing invariant under every allowed Gram correction and nonnegative on every positive Gram. The third proves that the original coefficient has no SOS representation on these profiles. With respect to the wedge metric, the test has positive trace $`\operatorname{tr}(BD)`$, so every feasible multiplier on this space is at least $`\operatorname{tr}(BC)/\operatorname{tr}(BD)\gt 1`$. Thus $`\gamma(r)\gt 1`$ and $`a_-\lt r`$.

The search is complete for every rational $`r`$ with $`\gamma(r)\gt 1`$. By the definition of the continuum multiplier some finite coefficient restriction has a strict separating test. Approximate its profiles by their projections onto successive dyadic refinements of $`[-r,r]`$ in the raw weighted $`L^2`$ metric. The norm of this coefficient error equals the Hilbert–Schmidt error of the corresponding operators. Products converge by the Hilbert–Schmidt product inequality, so the strictly negative pairing of the original finite test with $`D-C`$ persists under this substitution. Push the test to the full cell space by the exterior square. Feasibility survives because pulling back a Plücker relation gives another vanishing wedge quadric. On this finite space mix the resulting test with a sufficiently small positive multiple of the identity, which obeys every four-label equation. Rational matrices are dense in the rational linear solution space, so positive definiteness and the strict sign persist under a rational approximation. Dovetail enumeration of grids and rational matrices to obtain termination under the stated strict inequality. The proof does not give a stopping test for $`\gamma(r)=1`$.

Running the verifier without arguments checks an exact Volterra commutator and an unequal refinement of its partition. A separate four-profile computation at $`r=127/128`$ uses the cells with endpoints $`-127/128,-15/16,-1/2`$ and their reflections. A coordinate wedge gives $`154/243`$, and exact Schur elimination gives $`(4/5)D-C\succeq0`$. Thus the multiplier on this restriction is in $`[154/243,4/5]`$. This experiment certifies the four-profile restriction only.

For another test, pass a JSON file with an ordered list of rational interval pairs under the key "intervals". The program writes the scaled Gram matrices. Add "dual" with a matrix in lexicographic wedge order to verify its exact margin. Write noninteger rational numbers as strings.
