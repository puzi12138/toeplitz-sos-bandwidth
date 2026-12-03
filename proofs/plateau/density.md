# Simultaneous concentration and perfect correlations in the Toeplitz dual cone

**English** · [简体中文](density.zh-CN.md) · [Plateau theorems](README.md) · [Finite-rank rigidity](rank.md) · [Opposite-sign correlations](correlations.md)

## A density theorem at each fixed bandwidth

Fix $`0\lt a\lt 1`$ and $`V=L^2([-a,a];\mathbb R)=V_+\oplus V_-`$, split by physical sign. Use the unit antisymmetric embedding of $`\bigwedge^2V`$ into $`V\otimes V`$. A feasible dual is a positive trace-class operator annihilating all bounded Plücker Gram relations. For trace-one $`B`$ put $`R=\mathrm{Tr}_2 B`$, $`r(x)=\langle Rx,x\rangle`$, and $`J(x,y)=\langle B(x\otimes y),x\otimes y\rangle`$, extending $`B`$ by zero on symmetric tensors. The two marginals are equal. The true continuous SOS multiplier $`\gamma(a)`$ is the supremum of $`\mathrm{tr}(C_aB)`$, where the natural Gram $`C_a`$ has quadratic form equal to half the squared commutator norm on a simple wedge. [Continuum multiplier](../toeplitz-sos-threshold-selection.md)

**Theorem.** In the trace-norm space of feasible trace-one duals at this fixed bandwidth, the following three properties hold simultaneously on a dense subset.

1. The range of $`B^{1/2}`$ contains no nonzero bivector lying in $`\bigwedge^2 U`$ for any finite-dimensional coefficient subspace $`U`$. In particular $`B`$ dominates no nonzero finite-rank feasible dual.
2. For every finite $`U`$ and $`P=\bigwedge^2 P_U`$, the closed span of $`B^{1/2}\ker P`$ contains the whole image $`B^{1/2}\mathrm{ran}P`$. Every nonzero direction in the latter image is a limit of images of exterior vectors.
3. For $`x\in V_+`$ and $`y\in V_-`$ with positive marginal masses, the supremum of $`J(x,y)/(r(x)r(y))`$ is infinite. It remains infinite on $`W_+\times W_-`$ for every pair of closed finite-codimensional physical subspaces $`W_\pm\subset V_\pm`$.

The approximants preserve any prescribed finite seed on its original coefficient space up to a positive scalar. In particular, the three conditions are compatible with objectives arbitrarily close to $`\gamma(a)`$ at every fixed $`a`$. Where a strict non-SOS dual exists, all three conditions are also compatible with strict separation. The argument uses the actual feasible cone throughout.

## Isometries on the sign spaces

Approximate a given feasible $`B`$ in trace norm by compressing and normalizing on increasing finite sign-split coefficient subspaces. These compressions preserve feasibility, their traces tend to one, and their exterior projections tend strongly to the identity. Call a resulting finite trace-one seed $`B_0`$ with coefficient space $`U`$. Arrange that $`J_0(e_i,e_k)\gt 0`$ for some signed basis vectors $`e_i\in V_+`$ and $`e_k\in V_-`$. If no such pair exists, mix in an arbitrarily small simple-wedge projector on two fresh signed vectors orthogonal to $`U`$. Enlarge $`U`$ accordingly. The original seed still compresses back out of this enlarged seed up to its mixing weight.

Extend the signed orthonormal basis $`e_i=e_{i,0}`$ by mutually orthonormal vectors $`e_{i,j}`$, $`j\ge1`$, of the same sign as $`e_i`$. Both sign spaces are infinite dimensional. For $`0\lt d\lt 1`$ let $`\eta`$ be uniform probability measure on $`[0,d]`$ and set

```math
L_t e_i=\sqrt{1-t^2}\sum_{j\ge0}t^j e_{i,j},\quad
 H_t=\bigwedge^2L_t,\quad
 B_d=\int H_t B_0 H_t^{\ast}\,d\eta(t).
```

Each $`L_t`$ is an isometry. Exterior-square pushforward preserves feasibility and trace. The integral exists in trace norm by continuity. With $`L_0`$ the initial inclusion, $`\|L_t-L_0\|=\sqrt{2-2\sqrt{1-t^2}}`$. Tensor telescoping bounds $`\|H_t-H_0\|`$ by twice this quantity. Hence

```math
\|B_d-H_0B_0H_0^{\ast}\|_1\le4\sqrt{2-2\sqrt{1-d^2}} .
```

Compression onto $`\bigwedge^2 U`$ gives exactly $`\int(1-t^2)^2\,d\eta(t)`$ times $`B_0`$. The scalar is $`c_d=1-2d^2/3+d^4/5`$, since $`P_U L_t=\sqrt{1-t^2}L_0`$. The individual compression is $`(1-t^2)^2 B_0`$, which is strictly decreasing in scalar weight on $`[0,d]`$. Thus the resulting probability measure on finite-rank feasible duals has no atoms. Sending $`d`$ to zero after the preliminary compression gives the asserted approximation. The energy is continuous for this topology because the natural Gram is bounded at each fixed $`a\lt 1`$.

## Finite-rank Hankel matrices and the operator range

Write $`B_0=\sum_{\nu=1}^s z_\nu z_\nu^{\ast}`$. The bounded map from $`L^2(\eta;\mathbb R^s)`$ to $`\bigwedge^2 V`$ given by

```math
C h=\int H_t\sum_{\nu=1}^s h_\nu(t)z_\nu\,d\eta(t)
```

satisfies $`CC^{\ast}=B_d`$. Polar decomposition gives the equality of actual ranges $`\mathrm{ran}C=\mathrm{ran}B_d^{1/2}`$. Identify $`Ch`$ with its antisymmetric Hilbert–Schmidt matrix. Between chains indexed by $`i`$ and $`k`$ its entries have the Hankel form $`m_{j+\ell}`$, where

```math
m_n=\int t^n(1-t^2)\sum_\nu h_\nu(t)
                \langle z_\nu,e_i\otimes e_k\rangle\,d\eta(t).
```

If $`Ch`$ lies in a finite coefficient wedge, its matrix has finite rank, so each of these Hankel matrices has finite rank. Linear dependence of finitely many columns gives a nonzero polynomial $`p`$ such that all moments of $`p`$ times the density in this formula vanish. Polynomials are uniformly dense in $`C([0,d])`$, and the density defines a finite signed measure. Thus its product with $`p`$ is zero almost everywhere. The finitely many real roots of $`p`$ have $`\eta`$-measure zero. All the moments $`m_n`$ vanish. This works on every chain pair, and the vector has no component off the chains. Hence $`Ch=0`$.

For $`0\le D\le B_d`$ one has $`\mathrm{ran}D^{1/2}\subset\mathrm{ran}B_d^{1/2}`$ by square-root factorization of the inequality. Each finite-rank feasible $`D`$ is supported on a finite coefficient wedge by the $`2\mathrm{rank}D`$ support theorem. This proves property 1. [Algebraic coefficient-support theorem](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-unit-level-duals.md)

For property 2, put $`G=\overline{B_d^{1/2}\ker P}`$. A vector $`v`$ lies in $`G^\perp`$ exactly when $`B_d^{1/2}v\in\mathrm{ran}P`$. By property 1 this is equivalent to $`v\in\ker B_d`$. Therefore $`G=(\ker B_d)^\perp`$ and contains the whole image claimed.

## Opposite-sign tests in the marginal tails

For the seed pair $`e_i,e_k`$ with $`J_0(e_i,e_k)\gt 0`$, test $`e_{i,j}`$ and $`e_{k,j}`$ at the same chain degree $`j`$. The isometry transports the seed marginal to $`L_t R_0 L_t^{\ast}`$. The new ratio equals the old ratio times

```math
\frac{\int(1-t^2)^2t^{4j}\,d\eta(t)}
     {\left(\int(1-t^2)t^{2j}\,d\eta(t)\right)^2}
\ \ge\ (1-d^2)^2\,\frac{(2j+1)^2}{4j+1}.
```

The right side diverges even when $`d`$ is arbitrarily small and fixed. To remove finite marginal spectral heads, write $`P_+,P_-`$ here for their respective projections, commuting with the corresponding sign-restricted marginals. The elementary inequalities

```math
\|B_d^{1/2}(x\otimes y)\|\le\|x\|\sqrt{r(y)},\qquad
\|B_d^{1/2}(x\otimes y)\|\le\sqrt{r(x)}\|y\|
```

bound the normalized ratio whenever either test belongs to its finite head, using the smallest retained eigenvalue. Decompose $`x\otimes y`$ into $`P_+x\otimes y`$, $`(I-P_+)x\otimes P_-y`$ and $`(I-P_+)x\otimes(I-P_-)y`$. Each piece has marginal factors bounded by the original ones. A finite upper bound for the double tail, together with the finite-head bounds and the triangle inequality, would bound the full ratio. This proves the spectral case of property 3.

For arbitrary finite-codimensional sections the projections need not commute with $`R`$. The following argument gives property 3 in full generality and applies to every positive trace-one operator with equal marginals. Put $`T(x,y)=B^{1/2}(x\otimes y)`$. In each sign, factor out the zero vectors of the marginal seminorm $`\sqrt{r}`$ and complete to a Hilbert space $`\mathcal H_\pm`$. The closure $`S_\pm`$ of the image of $`W_\pm`$ has finite codimension. The image of the physical space is dense, hence maps onto the finite-dimensional quotient by $`S_\pm`$. Choose finitely many physical representatives spanning a complement $`F_\pm`$ to $`S_\pm`$ there, lifting them linearly back to physical vectors. The projections in $`\mathcal H_\pm=S_\pm\oplus F_\pm`$ are bounded. On each fixed lift of $`F_\pm`$ the physical norm is bounded by a constant times the marginal norm.

If the product ratio were bounded on $`W_+\times W_-`$, expansion along $`W_\pm+F_\pm`$ and the two elementary marginal inequalities would bound $`T`$ bilinearly in marginal norms on this pair of dense spaces. For fixed physical $`y`$, $`T(\cdot,y)`$ is continuous in the marginal norm by the second inequality, and likewise for the second input. Extend the uniform bound to actual physical inputs one slot at a time, first approximating $`x`$ with $`y`$ in the dense space, then approximating $`y`$ with $`x`$ fixed. This contradicts the unbounded full ratio. The proof permits arbitrary marginal kernels.

## Implication for the threshold question

Perfect correlation at every finite compression and unbounded opposite-sign concentration on every marginal tail can therefore occur together at any fixed radius, and even on arbitrarily accurate approximations to any chosen feasible dual. This rules out a uniform energy gap derived just by imposing these simultaneous conditions. The approximants are probability mixtures of finite-rank feasible duals. On the narrow side of two bands of the same positive value, each finite-rank component has strictly smaller energy. Integrating the positive deficit shows that each approximant has strictly smaller energy as well. Exact attainment at the unit level retains content beyond all three conditions. [Finite-rank rigidity and the optimal face](rank.md)

## Allowing finitely many exceptional directions

**Uniform necessary condition.** Assume $`a_-\lt a_+`$. Fix a compact $`K\subset[a_-,a_+)`$, an integer $`m\ge0`$ and a constant $`0\le M\lt \infty`$. There exist $`\varepsilon\gt 0`$ and an order $`N`$ with the following property. Suppose a trace-one feasible dual at a continuum radius in $`K`$, or at $`n\ge N`$ and $`b/n\in K`$, admits physical subspaces $`W_\pm`$ of codimensions at most $`m`$ in their sign spaces with

```math
J(x,y)\le M r(x)r(y)\qquad(x\in W_+,\ y\in W_-).
```

Then its energy is at most $`1-\varepsilon`$. Both subspaces may be chosen anew for every dual. In particular, arbitrarily many exceptional directions are needed to keep the residual product ratio bounded along any sequence with energy tending to one there.

We use the companion theorem that at a narrow optimizer attaining the same unit value on a wider band the full opposite-sign product ratio is unbounded. Briefly, boundedness would make the rescaled mixed coefficient array $`c_{ij}/\sqrt{\alpha_i^+\alpha_j^-}`$ a bounded bilinear map, using positive eigenvalues of the sign marginals. Contracting two copies gives the bounded trilinear map in the signed raw row equations. Its inner convolution is valued in the projective tensor product. The factorial derivative bound and continuation across the old endpoint force zero trace. The finite-codimension argument above extends this unboundedness to all the indicated sections. [Marginal product rigidity](correlations.md)

For the continuum uniform assertion, pass to a contrary sequence of radii approaching a point of $`K`$ and use moving-band trace compactness. Work in a common band, extending each test subspace by the outside directions. Choose orthonormal normals in each sign and extract weak limits for each of the at most $`m`$ vectors, on a subsequence of constant counts. Every fixed test orthogonal to the limiting normals changes by $`o(1)`$ in norm on projecting off the current normals. Trace-norm convergence of the dual and its marginal passes the product inequality to a pair of finite-codimensional sections for an exact optimizer. This is impossible.

For the finite orders use the parity isometry $`J_n`$ of the zero-extended integer coefficient vector into two copies of a common continuum band. Its components on the cell $`[2j/n,(2j+2)/n)`$ are $`\sqrt n\,(u_{2j}\pm u_{2j+1})/2`$. Cells meeting an edge can be kept whole in a fixed wider ambient interval. The joint pushforwards converge in trace norm on a subsequence to $`B_0\oplus0\oplus B_1`$ in the low, mixed and alternating exterior sectors. Here $`\sum_\nu\mathrm{tr}B_\nu=1`$ and each positive-trace $`B_\nu`$ normalizes to a continuum optimizer at the limiting radius. For clarity, on a fixed smooth coefficient test the two component adjoints differ from the real Fourier-window adjoints by $`O(n^{-1})`$ in discrete norm. Both approximate the signed or unsigned samples by Taylor's theorem, since each window has centered integral one and finite absolute first moment. Finite-rank tests then identify the limits of the two pure diagonal blocks. Their limiting traces sum to one by the two-window theorem. Finite-dimensional projections inside these blocks capture arbitrarily close to the full trace, giving joint trace compactness. Positivity kills the mixed row and column. The Plücker equation on two vectors from each channel then kills the entries between the two pure blocks. [Two-channel trace-norm reconstruction](reconstruction.md)

Embed the chosen discrete normals by $`J_n`$ and extract weak limits. Choose a channel $`\nu`$ with $`t_\nu=\mathrm{tr}B_\nu\gt 0`$ and write $`\iota_\nu`$ for its inclusion. Test each physical sign on the orthogonal complement of its at most $`m`$ limiting channel normals. For fixed $`x`$ there, $`J_n^{\ast}\iota_\nu x`$ changes by $`o(1)`$ on projection to that sign and off the current normals. The wrong-sign or zero label is bounded by the $`L^2`$ mass of $`x`$ within $`2/n`$ of zero. The normal coefficients tend to zero by weak convergence. The product bound therefore passes to $`B_\nu`$ by the joint trace limit and trace-norm continuity of the partial trace under this isometric embedding. After normalization its constant is $`t_\nu M`$. This contradicts the exact optimizer obstruction on a finite-codimensional pair. No effective values of $`\varepsilon`$ or $`N`$ follow.
