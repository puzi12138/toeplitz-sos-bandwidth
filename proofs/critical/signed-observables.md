# A correlation gap for opposite-sign Toeplitz coefficient observables

**English** · [简体中文](signed-observables.zh-CN.md) · [Critical bandwidths and optimizers](README.md)

Let $`0\lt a\lt 1`$ be the continuous Toeplitz half-bandwidth ratio. Write $`H=H_+\oplus H_-`$ for the two real normalized coefficient spaces, $`C`$ for the natural Gram of half the squared commutator, and $`\gamma(a)`$ for the supremum of $`\mathrm{tr}(CB)`$ over all positive trace-one duals satisfying every quadratic Plücker relation. We identify $`x\wedge y`$ with $`(x\otimes y-y\otimes x)/\sqrt2`$. For such $`B`$, let $`B_m`$ be its mixed compression in $`H_+\otimes H_-`$, using $`x\otimes y\mapsto x\wedge y`$, and $`R_\pm`$ the signed compressions of the one-particle marginal $`R=\mathrm{Tr}_2 B`$.

Consider bounded real self-adjoint observables $`X`$ on $`H_+`$, $`Y`$ on $`H_-`$. Define their maximal normalized **uncentered** correlation by

**(1)**

```math
\rho(B)=\sup_{X,Y}
 \frac{|\mathrm{tr}(B_m(X\otimes Y))|}
      {2\sqrt{\mathrm{tr}(R_+X^2)\mathrm{tr}(R_-Y^2)}} .
```

The supremum uses positive denominators and equals zero if the index set is empty. The denominator includes both same-sign sectors. Cauchy–Schwarz gives $`\rho(B)\le1`$.

**Theorem.** Let $`D=C|_{H_+\otimes H_-}`$, let $`U`$ be its fixed-sum transfer described below, and put $`u=\|U\|`$, $`L=\|D\|`$. If $`B`$ attains $`\lambda=\gamma(a)\gt u`$, then

**(2)**

```math
\rho(B)\le\frac{3\lambda+L}{4\lambda+L-u}\lt 1 .
```

In particular every exact optimizer at a unit radius satisfies

**(3)**

```math
\rho(B)\le\frac7{7+(1-a)^2}\lt 1 .
```

This holds at singleton unit levels and at both endpoints of any unit interval. It has no rank restriction.

## The two rearrangements of the folded kernel

In the common physical depth $`p=1-|s|\in[1-a,1]`$, $`D(p,q;r,t)`$ integrates on $`p-q=r-t`$ with kernel $`\min_{x\in\{p,q,r,t\}}(x,1-x)/\sqrt{pqrt}`$. In arbitrary real orthonormal signed bases $`e_i,f_\alpha`$, denote its entries by $`D_{i\alpha,j\beta}`$. Both rearrangements

**(4)**

```math
U_{i\beta,j\alpha}=D_{i\alpha,j\beta},
 \qquad \mathcal D_{ij,\alpha\beta}=D_{i\alpha,j\beta}
```

are bounded. The first integrates on $`p+t=r+q`$. The second maps $`H_-\otimes H_-`$ to $`H_+\otimes H_+`$. Its constraint $`p-r=q-t`$, the symmetry in the four depths, and the unit Jacobian make it unitarily equivalent to $`D`$. The identities in arbitrary bases follow by the associated four-linear pairing.

On a fixed gap of magnitude $`h`$, with smaller depths $`x,y`$, the kernel of $`D`$ is bounded by $`\min(x,y)/\sqrt{x(x+h)y(y+h)}\le1/\max(x,y)`$. The Schur weight $`x^{-1/2}`$, integrated separately above and below $`x`$, gives $`L\le4`$. On the physical fiber of sum $`z`$, put $`g_z(p)=\min(p,z-p,1-p,1-z+p)`$. The raw fixed-sum kernel is $`\min(g_z(p),g_z(r))`$. Writing this minimum as the integral of the product of two level indicators proves positivity of $`U`$, including the congruence by inverse square-root depth weights. At sum $`z`$ its raw kernel is at most $`\min(p,z-p,r,z-r)`$. With Schur weight $`\sqrt{p(z-p)}`$, the integral of this upper kernel over $`0\lt r\lt z`$ is $`p(z-p)`$. For $`c=1-a`$ and $`p,z-p\ge c`$, clipping removes at least $`(0,c)`$ and $`(z-c,z)`$. The sum of their integrals is $`c^2`$. Since $`p(z-p)\le1`$, this proves $`u\le1-c^2`$. A stronger clipped spectral bound may be used in (2). [Fixed-sum transfer and clipped depths](../corner-criteria/background.md)

## Proof of the correlation estimate

Factor $`B`$ by column-valued wedge coordinates $`z_{ij}, z_{\alpha\beta}, z_{i\alpha}`$, with pure coordinates alternating and mixed coordinates positive-first. Let $`Z`$ be the full column factor and $`Z_m`$ its mixed part. The Plücker relation for four signed labels is

**(5)**

```math
\langle z_{i\alpha},z_{j\beta}\rangle
 =\langle z_{i\beta},z_{j\alpha}\rangle+\langle z_{ij},z_{\alpha\beta}\rangle .
```

First take observables with finite spectra, allowing infinite-dimensional eigenspaces. Write their eigenvalues as $`x_i,y_\alpha`$ in their respective orthonormal bases. Put $`b=\mathrm{tr}(B_m(X\otimes Y))=\sum_{i,\alpha} x_i y_\alpha\|z_{i\alpha}\|^2`$, and write

**(6)**

```math
\begin{aligned}
 m_+&=\sum_{i,\alpha}x_i^2\|z_{i\alpha}\|^2,&
 m_-&=\sum_{i,\alpha}y_\alpha^2\|z_{i\alpha}\|^2,& m_0&=m_++m_-,\\  p_+&=\sum_{i,j}x_i^2\|z_{ij}\|^2,&
 p_-&=\sum_{\alpha,\beta}y_\alpha^2\|z_{\alpha\beta}\|^2,& p&=p_++p_-,\\  r&=\sum_{i,\alpha}(x_i-y_\alpha)^2\|z_{i\alpha}\|^2=m_0-2b .
\end{aligned}
```

Both orders appear in each pure sum. Thus $`m_++p_+=2\mathrm{tr}(R_+X^2)`$ and $`m_-+p_-=2\mathrm{tr}(R_-Y^2)`$. Also $`|b|\le\sqrt{m_+m_-}`$.

Summing (5) against $`D_{i\alpha,j\beta}x_i y_\alpha`$ gives

**(7)**

```math
\langle D Z_m,(X\otimes Y)Z_m\rangle
 =\langle (X\otimes I)Z_m,U(I\otimes Y)Z_m\rangle
     +\langle A_X,\mathcal D A_Y\rangle
 \le u\sqrt{m_+m_-}+L\sqrt{p_+p_-}.
```

Here $`(A_X)_{ij}=x_i z_{ij}`$ and $`(A_Y)_{\alpha\beta}=y_\alpha z_{\alpha\beta}`$ are full ordered tensors. For the first term $`x_i`$ stays on $`(i,\beta)`$ and $`y_\alpha`$ stays on $`(j,\alpha)`$ after the exchange. Finite signed coefficient compressions give (7) by finite sums. They converge on the factors in Hilbert norm, and (4) gives bounded operators for passage to the limit.

Let $`G=\lambda I-C`$, $`d=\langle GZ,Z\rangle`$, $`T=X\oplus(-Y)`$. The coefficient map $`I+sT`$ gives precisely $`Z+sY_1+s^2V`$, where $`V=(\Lambda^2T)Z`$. Set $`T_4=\|V\|^2`$, the fourth moment

```math
T_4=\sum_{i,\alpha}x_i^2y_\alpha^2\|z_{i\alpha}\|^2+
 \sum_{i\lt j}x_i^2x_j^2\|z_{ij}\|^2+
 \sum_{\alpha\lt \beta}y_\alpha^2y_\beta^2\|z_{\alpha\beta}\|^2.
```

Each exterior image satisfies all Plücker equations. Indeed, composing a quadratic relation with an exterior-square map preserves its vanishing on simple wedges. Averaging its nonnegative deficit at $`s,-s`$ gives $`d+b_2s^2+b_4s^4`$, with $`b_2=\langle GY_1,Y_1\rangle+2\langle GZ,V\rangle`$. The leading coefficient $`b_4=\langle GV,V\rangle`$ is nonnegative by feasibility of the exterior image under $`T`$ and is at most $`\lambda T_4`$ since $`C\ge0`$. Nonnegativity for all $`s^2\ge0`$ gives $`b_2\ge-2\sqrt{d\lambda T_4}`$, including vanishing constant or leading coefficients.

The coordinates of $`Y_1`$ are multiplied by $`x_i-y_\alpha,\ x_i+x_j,\ -(y_\alpha+y_\beta)`$ in the mixed, positive pure and negative pure sectors. Therefore $`\|Y_1\|^2\le r+2p`$. The pure contribution to $`\langle GZ,V\rangle`$ is at most $`\lambda p/2`$, since $`C`$ kills both pure sectors and $`2xy\le x^2+y^2`$. Its mixed contribution is $`-\lambda b+\langle D Z_m,(X\otimes Y)Z_m\rangle`$. Thus (7) gives

```math
-2\sqrt{d\lambda T_4}\le \lambda(r+3p)-2\lambda b+2u\sqrt{m_+m_-}+2L\sqrt{p_+p_-}.
```

Using $`2b=m_0-r`$ and the arithmetic-geometric mean inequality yields

**(8)**

```math
(\lambda-u)m_0\le 2\lambda r+(3\lambda+L)p+2\sqrt{d\lambda T_4}.
```

Every term is continuous in the operator norms of $`X,Y`$ for fixed $`Z`$. Approximating a bounded self-adjoint operator by finite-spectrum functions of itself proves (7)–(8) without any spectral restriction.

For $`d=0`$, add $`(\lambda-u)p`$ to both sides of (8). Since $`2\lambda\le4\lambda+L-u`$, the result is

```math
(\lambda-u)(m_0+p)\le(4\lambda+L-u)(r+p),
 \qquad r+p=m_0+p-2b .
```

Change the sign of $`Y`$ if needed and scale $`X,Y`$ independently to $`m_++p_+=m_-+p_-=1`$. This proves (2), and the kernel bounds prove (3).

## Occupation of a pair of signed subspaces

Let $`P\subset H_+`$ and $`Q\subset H_-`$ be arbitrary closed subspaces and take $`X,Y`$ to be their orthogonal projections. Let $`\mu`$ be the mass on $`P\wedge Q`$, and let $`\eta`$ be the sum of the masses on $`\Lambda^2P`$ and $`\Lambda^2Q`$. Write $`t_m,t_p`$ for the mixed-sign and same-sign masses, respectively, with exactly one coefficient in $`P\oplus Q`$. There are no dimension restrictions.

In the mixed sector two interior coefficients contribute two to the sum of the endpoint squares in $`m_0`$, one to $`b`$, and zero to the squared difference $`r`$. Exactly one interior coefficient contributes one to $`m_0`$ and $`r`$, and zero to $`b`$. The count in the pure sectors gives two for each doubly occupied pure wedge and one for single occupation. The square of the product of the two endpoint indicators is one exactly when both are inside. Thus $`m_0=2\mu+t_m,\ r=t_m,\ p=2\eta+t_p,\ T_4=\mu+\eta`$. Substitution in (8) yields, including for a nonzero deficit,

**(8a)**

```math
2(\lambda-u)\mu\le(\lambda+u)t_m+(3\lambda+L)(2\eta+t_p)
                     +2\sqrt{d\lambda(\mu+\eta)}.
```

At $`\gamma(a)=1`$ every exact optimizer therefore has $`\eta+t_m+t_p\ge(1-a)^2\mu/7`$. Indeed $`u\le1-(1-a)^2`$, $`L\le4`$, and the first two terms on the right of (8a) are at most $`14(\eta+t_m+t_p)`$. At a fixed $`\lambda\gt u`$, suppose $`\mu_j\gt 0`$, $`(\eta_j+t_{m,j}+t_{p,j})/\mu_j\to0`$ and $`d_j=o(\mu_j)`$. Dividing (8a) by $`\mu_j`$ gives a contradiction even when $`\mu_j\to0`$.

## The sharp scale for near optimizers

At a fixed band with $`\lambda=\gamma(a)\gt u`$, suppose feasible trace-one states have $`d_j\to0`$ and their normalized probes have $`b_j\to1`$. By $`|b_j|\le\sqrt{m_+m_-}`$ and the preceding normalization, $`m_\pm\to1,\ p,r\to0`$. Consequently

**(9)**

```math
\liminf_j d_j T_{4,j}\ge(\lambda-u)^2/\lambda,\qquad
 T_{4,j}\le\max(\|X_j\|,\|Y_j\|)^2.
```

For the latter inequality put $`M=\max(\|X_j\|,\|Y_j\|)`$. Each coordinate of $`T_4`$ has an endpoint product $`x^2y^2\le M^2(x^2+y^2)/2`$. Summing gives $`T_4\le M^2(m_0+p)/2=M^2`$.

The resulting order $`d_j^{-1/2}`$ for the necessary probe norm is attained. Approximate the supremum by a trace-one dual of deficit $`o(\varepsilon)`$ in a finite signed coefficient space by using finite exterior compressions, which preserve feasibility and approximate in trace norm. Mix in mass $`\varepsilon`$ on $`h_+\wedge h_-`$ using fresh orthogonal signed unit labels. Equation (5) transfers the mixed energy of this simple projector to $`U`$, with zero pure term, giving energy in $`[0,u]`$. The new deficit lies between $`(\lambda-u)\varepsilon`$ and $`\lambda\varepsilon+o(\varepsilon)`$. Taking $`X,Y`$ to be $`\varepsilon^{-1/2}`$ times the respective fresh-axis projections gives $`b=1,\ T_4=1/\varepsilon`$ and $`M=1/\sqrt{\varepsilon}`$.

## Compatibility with unbounded pointwise correlations

Fix $`0\lt \kappa\lt 1`$, positive weights $`w_i\to0`$ summing to one, and orthonormal labels $`u_i,u_i'`$ on the positive side and $`v_i,v_i'`$ on the negative side. For each $`i`$, put mass $`\kappa w_i`$ on the simple projector for $`u_i\wedge v_i`$, and mass $`(1-\kappa)w_i`$ on each of the two simple projectors for $`u_i\wedge u_i'`$ and $`v_i\wedge v_i'`$. Divide by $`2-\kappa`$ to obtain a feasible density $`B`$.

Write $`x_i=\langle Xu_i,u_i\rangle,\ y_i=\langle Yv_i,v_i\rangle`$. The numerator before the absolute value in (1) is $`\kappa\sum_i w_i x_i y_i/(2-\kappa)`$. Each old-axis marginal is $`w_i/[2(2-\kappa)]`$, and $`\langle X^2u_i,u_i\rangle\ge x_i^2`$, with the analogous bound for $`Y`$. Thus (1) is at most $`\kappa`$ for all bounded probes. The two matching unprimed axis projections attain $`\kappa`$. Yet the joint tensor occupation $`J_B(u_i,v_i)=\kappa w_i/[2(2-\kappa)]`$ divided by $`\langle Ru_i,u_i\rangle\langle Rv_i,v_i\rangle`$ equals $`2\kappa(2-\kappa)/w_i\to\infty`$.

This example separates (2) from the stronger pointwise product domination that would force strict enlargement of the band. The gap constrains every exact unit-level optimizer. Whether the unit level has positive length remains open. [Product-domination rigidity](../plateau/correlations.md)
