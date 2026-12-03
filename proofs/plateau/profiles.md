# Signed row equations on a finite Toeplitz coefficient space

**English** · [简体中文](profiles.zh-CN.md) · [Plateau theorems](README.md) · [Finite-rank rigidity](rank.md) · [Opposite-sign correlations](correlations.md)

Fix $`0\lt a\le b\lt 1`$ and $`I_b=[-b,b]`$. The coefficient space is $`V_b=L^2(I_b;\mathbb R)`$. For $`f\in V_b`$, extend $`f`$ by zero and let $`T(f)`$ have kernel $`f(u-v)/\sqrt{1-|u-v|}`$ on $`(0,1)^2`$. The natural Gram $`C_b`$ acts on the exterior square in the isometric convention $`f\wedge g=(f\otimes g-g\otimes f)/\sqrt2`$. Its quadratic form on that wedge is $`\|[T(f),T(g)]\|_{\mathrm{HS}}^2/2`$. A feasible dual is a positive trace-class operator annihilating in trace pairing every bounded real symmetric form that vanishes on all simple wedges. Write $`\gamma(b)`$ for the supremum of $`\mathrm{tr}(C_b B)`$ over the trace-one feasible duals. [The continuum multiplier](../toeplitz-sos-threshold-selection.md)

Suppose that $`B`$ has trace one, is supported on $`\bigwedge^2 U`$ for a finite-dimensional $`U\subset V_a`$, and attains $`\lambda=\gamma(b)\gt 0`$ after zero extension. This includes an optimizer on the narrower band whenever $`\gamma(a)=\gamma(b)`$. A finite-rank feasible dual of rank $`r`$ has such a coefficient support of dimension at most $`2r`$. To pass from the finite-dimensional support theorem to a Hilbert coefficient space, any $`2r+1`$ independent contractions of its factor columns would survive compression onto a finite subspace containing both their inputs and outputs. This compression preserves feasibility and has rank at most $`r`$. [Algebraic coefficient-support theorem](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-unit-level-duals.md)

## Projection of the commutator row

Factor $`B=\sum_\nu z_\nu z_\nu^\ast`$ in isometric antisymmetric tensors, and put $`Z(s,t)=(z_\nu(s,t))_\nu`$. Use the minimal one-coordinate support for $`U`$, with orthonormal basis $`e_1,\ldots,e_d`$. In the column Hilbert space let $`c_{ij}=-c_{ji}`$ be the coefficients determined by

```math
Z(s,t)=\sum_{i,j}c_{ij}e_i(s)e_j(t),\qquad
G_i(t)=\sum_j c_{ij}e_j(t),\qquad A_{ij}=\langle G_i,G_j\rangle .
```

The space $`E=\mathrm{span}\{G_i\}`$ is the span of the integrated rows $`\int v(s)Z(s,\cdot)\,ds`$. A null vector of the Gram matrix $`A`$ would give a coefficient direction annihilating all of $`Z`$, contradicting minimality. Thus $`A`$ is positive definite.

Put $`W=C_bZ`$, with the operator acting on each column. For a bounded rank-one real coefficient map $`D`$, push $`B`$ forward by $`\bigwedge^2(I+\epsilon D)`$. The pushforward is feasible because every relation pulls back to a relation. Its energy minus $`\lambda`$ times its trace attains zero at $`\epsilon=0`$. The two terms obtained on differentiating are equal by antisymmetry. Taking $`Dg=\langle v,g\rangle u`$ for arbitrary $`u,v`$ shows that $`W(s,\cdot)-\lambda Z(s,\cdot)`$ is orthogonal to $`E`$ for almost every $`s`$. Since $`Z(s,\cdot)\in E`$,

**(1)**

```math
\lambda Z(s,\cdot)=P_E W(s,\cdot).
```

On a fiber $`s+t=u+v`$ the normalized tensor kernel is

```math
K(s,t,u,v)=\frac{\sigma(s,t)\sigma(u,v)}{2}\,
 \frac{\min_{x\in\{s,t,u,v\}}\{|x|,1-|x|\}}
 {\sqrt{(1-|s|)(1-|t|)(1-|u|)(1-|v|)}} .
```

Here $`\sigma(s,t)`$ equals $`1`$ for $`s\gt 0\gt t`$, $`-1`$ for $`t\gt 0\gt s`$, and zero otherwise. The numerator vanishes where the signs change and is bounded by $`|s|`$. Cauchy–Schwarz in the integration variable $`u`$, followed by the substitution $`v=s+t-u`$, gives $`\|W(s,\cdot)\|\le c(b)|s|\|Z\|_2`$ uniformly. Row continuity follows first for continuous input columns and then for $`L^2`$ columns by this bound and density. Thus each $`e_i`$ has a continuous representative with $`e_i(s)=O(|s|)`$ at zero, by (1) and invertibility of $`A`$. [Natural kernel and row variation](../toeplitz-bandwidth-shape.md)

## The signed raw profiles

For $`0\lt x\le a`$ write $`f_i^\pm(x)=e_i(\pm x)/\sqrt{1-x}`$, extended by zero to the rest of the real line. Pair (1) with $`G_i`$. Then for $`0\lt s\lt b`$ both sign sectors satisfy

**(2)**

```math
\lambda(1-s)\sum_j A_{ij} f_j^\pm(s)
 =\sum_{l,j,k}\langle c_{il},c_{jk}\rangle\,
   \mathcal T(f_l^\mp,f_j^\pm,f_k^\mp)(s).
```

For the positive output use the pair $`(s,-w)`$ and the input $`(p,-v)`$, with $`w,p,v\gt 0`$ and $`v=p+w-s`$. The reversed input contributes equally, since both $`Z`$ and $`\sigma`$ change sign. This cancels the $`1/2`$ in $`K`$. Substituting the three input profiles cancels the three interior square-root factors. Multiplying (1) by $`\sqrt{1-s}`$ gives $`1-s`$ on the left of (2). Reversing all physical signs gives the other equation with the same coefficient inner products.

The integrand of $`\mathcal T(F,G,H)(s)`$ in $`(w,p)`$ is $`F(w)G(p)H(v)\ell`$, where $`\ell`$ is the least of the four magnitudes $`s,w,p,v`$ and their four distances to one. Let $`m`$ and $`M`$ be their minimum and maximum. In fact the four magnitudes are the four sums $`s+\alpha+\beta`$ with $`\alpha\in\{0,p-s\}`$ and $`\beta\in\{0,w-s\}`$. Hence $`M-m=|p-s|+|w-s|`$ and $`M+m=p+w`$. Since $`\ell=\min(m,1-M)`$, this gives

```math
2\ell=1-|s-w|-|p-s|-|p+w-1| .
```

Write $`\check H(t)=H(-t)`$ and use ordinary convolution on the real line. Integrating first at fixed $`s-w=p-v`$, $`s-p=w-v`$, or $`p+w=s+v`$, respectively, has unit Jacobian in each case. The resulting equation for the trilinear map is

**(3)**

```math
\begin{aligned}
2\mathcal T(F,G,H)
 &=F*(G*\check H)-F*\bigl(|\cdot|\,(G*\check H)\bigr)\\ &\quad-G*\bigl(|\cdot|\,(F*\check H)\bigr)
       -\check H*\bigl(|\cdot-1|\,(F*G)\bigr).
\end{aligned}
```

The right side is defined on the line. Equality with the physical integral is needed only for $`0\lt s\lt b`$, where contributing magnitudes lie in $`(0,1)`$. For $`a\lt b`$ all of the old profiles vanish on $`(a,b)`$, where (2) still holds. The factorial derivative estimates use this open interval to exclude every finite-rank optimizer at a positive common multiplier. [Finite-rank rigidity](rank.md)
