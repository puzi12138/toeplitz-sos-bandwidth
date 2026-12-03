# Repeating Toeplitz diagonal coefficients in exact SOS dual optimizers

**English** · [简体中文](repetition.zh-CN.md) · [Sign reversal on smooth profiles](profiles.md) · [Toeplitz bandwidth results](../../README.md)

Suppose $`b_n/n\to a\in(0,1)`$. In the Frobenius-normalized coefficient basis, let $`C_{n,b_n}`$ be the natural Gram of the commutator energy $`\|XY-YX\|_F^2/2`$. Its largest pairing with a real positive trace-one exterior dual satisfying the Plücker equations is the true finite SOS multiplier $`\gamma_{n,b_n}`$. This tends to the continuous multiplier $`\lambda=\gamma(a)`$, with continuous natural Gram $`C_a`$. A dual with normalized energy above one proves failure of SOS for the original polynomial. Assume

```math
\lambda\gt u_*=\max\{4(1-\sqrt{3/5}),\log(5/2),3/4\}.
```

**Uniform repetition theorem.** At every sufficiently large order choose an exact maximizing dual $`B_n`$. It can be chosen so that the following holds for all repetition factors with the same $`B_n`$. Repeat every raw diagonal coefficient on $`m`$ consecutive labels at order $`mn`$. With the centered offset block $`D`$ chosen from the set $`\mathcal D_m`$ below, denote the resulting energy after trace normalization by $`E_{n,m,D}`$. Then

```math
\lim_{n\to\infty}\ \sup_{\substack{m\ge2\\m\in\mathbb N,\ D\in\mathcal D_m}}
 \left|E_{n,m,D}-\left(\frac23+\frac{1}{3m^2}\right)\gamma(a)\right|=0. \tag{1}
```

For fixed $`m`$ the energy therefore tends to $`(2/3+1/(3m^2))\lambda`$. Along any $`m_n\to\infty`$ it tends to $`2\lambda/3`$. Both choices of center at even $`m`$ are included in (1). The same result holds after applying the coarse lattice symmetry $`e_i\mapsto(-1)^i e_i`$. Whenever $`1\lt \lambda\lt 4/3`$, the selected exact coarse maximizers are strictly separating with a positive limiting margin, while all these copies eventually have normalized energy below one. Such radii occur immediately to the right of the continuous unit level by continuity. The unrestricted multipliers at the corresponding fine bandwidths still tend to $`\lambda`$.

## At the first non-SOS bandwidth

Let $`s_n`$ be the largest SOS half-bandwidth at order $`n`$ and take $`b_n=s_n+1`$. The established limit $`s_n/n\to a_-\lt 1`$ and $`\gamma(a_-)=1`$ put these bands under the theorem. At every sufficiently large order their exact optimal energy is strictly above one. Nevertheless both dyadic copies of the selected exact maximizer have normalized energy tending to $`3/4`$. The conclusion holds for a singleton unit level and for a unit interval of positive length. [Limit of the first failing bandwidth](../toeplitz-sos-threshold-selection.md)

## The coefficient map and its normalization

The commutator kills every wedge involving the scalar diagonal. Compressing a positive-energy maximizing dual to the exterior square of the other labels preserves its energy and its Plücker equations. Optimality forces its trace to remain one. Work on this scalar-free space and extend missing labels by zero. For odd $`m`$, the sole block in $`\mathcal D_m`$ is $`\{-(m-1)/2,\ldots,(m-1)/2\}`$. For even $`m`$, take either $`\{-m/2,\ldots,m/2-1\}`$ or $`\{1-m/2,\ldots,m/2\}`$.

An old raw diagonal value $`x_i`$ has normalized coordinate $`c_i=\sqrt{n-|i|}\,x_i`$. Actual unscaled repetition of $`x_i`$ gives the normalized fine coordinate $`\sqrt{mn-|mi+d|}\,x_i`$ on each label $`mi+d`$, $`d\in D`$. Divide this whole coefficient map by $`m`$ to write it as

```math
L_{n,m,D}e_i=\sum_{d\in D}\sqrt{\frac{mn-|mi+d|}{m^2(n-|i|)}}\,e_{mi+d}. \tag{2}
```

This scalar cancels in the ratio of fine energy to trace. Its blocks are disjoint, avoid zero, and fit inside half-bandwidth $`mb_n+\lfloor m/2\rfloor\lt mn`$. With $`\bar d=m^{-1}\sum_{d\in D}d`$, the column metric is exactly

```math
\|L_{n,m,D}e_i\|^2=1-\frac{\mathrm{sgn}(i)\bar d}{m(n-|i|)}.
```

Odd $`m`$ gives $`\bar d=0`$. At even $`m`$ its value is $`1/2`$ or $`-1/2`$. Thus every trace-one dual pushed forward by $`\Lambda^2 L_{n,m,D}`$ has trace $`1+O_a(n^{-1})`$, uniformly over the allowed blocks and all $`m`$. Feasibility follows from exterior pushforward by a real coefficient map. Repeating the *normalized* coordinates with equal amplitudes $`m^{-1/2}`$ is a different isometry. The coefficient norm of its difference from (2) is $`O((n-b_n)^{-1})`$, since on each entry the ratio is $`\sqrt{1-\mathrm{sgn}(i)d/[m(n-|i|)]}`$ and $`|d|\le m/2`$. It has the same limiting energy.

## The two frequency components

Pair the integer labels $`2j,2j+1`$. The coefficient isometry $`J_n`$ maps a sequence $`x`$ on their common interval $`[2j/n,(2j+2)/n)`$ to the two constants $`\sqrt n(x_{2j}+x_{2j+1})/2`$ and $`\sqrt n(x_{2j}-x_{2j+1})/2`$. Write $`H=L^2(\mathbb R;\mathbb R)`$. The reconstruction theorem shows that when $`\lambda\gt u_*`$, every trace-one near-maximizing sequence embedded by $`\Lambda^2 J_n`$ is relatively compact in trace norm. In the two pure wedge sectors and their mixed sector each limit has the form

```math
tB_0\oplus0\oplus(1-t)B_1 ,
```

where each nonzero summand is its trace times a continuum optimizer at $`a`$. The result permits arbitrary $`b_n/n\to a`$. [Two-frequency reconstruction, including moving bandwidths](../plateau/reconstruction.md)

Pull the fine energy back to $`\Lambda^2(H\oplus H)`$ by $`\Lambda^2(L_{n,m,D}J_n^*)`$. These observables are uniformly bounded because $`J_n^*`$ is contractive, (2) is uniformly bounded, and the fine natural Gram has uniformly bounded fiber row and column sums on any fixed ambient band $`A\in(a,1)`$. On the first pure sector of $`L^2([-a,a])`$ their matrix elements converge to those of $`C_a`$. On the second they converge to those of $`\kappa_m C_a`$, where

```math
\kappa_m=\frac{m^2+2}{3m^2}.             \tag{3}
```

Here are the details. For a smooth $`f`$ supported strictly inside the band and away from zero, the paired-cell adjoint on copy $`\nu=0,1`$ has value $`(-1)^{\nu i}n^{-1/2}f(i/n)+O_f(n^{-3/2})`$ at active label $`i`$. This follows by integrating over its paired cell. Missing labels, including zero, and incomplete paired cells at either endpoint do not meet a fixed test's support for large $`n`$. After (2), the coefficient at $`p=mi+d`$ differs from $`(mn)^{-1/2}(-1)^{\nu i}f(p/(mn))`$ by $`O_{a,f}((mn)^{-1/2}n^{-1})`$, giving an $`\ell^2`$ error of $`O(n^{-1})`$. Multilinearity gives the same convergence for fixed finite sums of simple wedges.

For $`\nu=0`$ the mixed energy is the ordinary three-variable Riemann sum. For $`\nu=1`$ the positive- and negative-magnitude slots each carry a periodic sign sequence of $`m`$ plus signs and $`m`$ minus signs, up to shift or reversal. Each sequence has autocorrelation $`r_m(k)=1-2k/m`$ for $`0\le k\le m`$, with even extension and period $`2m`$. Split the two magnitude indices $`p,j`$ and common increment $`g`$ into their residue classes modulo $`2m`$. On each fixed class the underlying smooth-profile summand, including the continuous folded length, has Riemann integral $`1/(2m)^3`$ times the unweighted integral. At residue $`g=k`$, independent sums over $`p`$ and $`j`$ give $`r_m(k)^2`$. Averaging over $`k`$ gives $`m^{-1}\sum_{k=0}^{m-1}(1-2k/m)^2=\kappa_m`$. This calculation also applies to bilinear matrix elements by polarization. Density and the uniform operator bound prove the claimed convergence on each pure sector. No convergence on the mixed sector is required because the limiting dual has zero rows and columns there.

## Choosing a maximizer

Let $`M_ne_i=(-1)^i e_i`$. It preserves the signed sum of the four labels in every nonzero Gram entry in the sense that its four sign factors multiply to one. Hence averaging any exact maximizer with its $`\Lambda^2M_n`$ image keeps it exactly optimal. Use this average as $`B_n`$. The identity $`J_nM_n=SJ_n`$, where $`S`$ interchanges the two copies of $`H`$, holds even on incomplete cells. Every trace-norm limit is therefore invariant under the channel swap, so $`t=1/2`$ and the two weighted pure blocks agree. Test the pulled-back observable against such a limit. The replacement of the moving density by its limit costs $`o(1)`$ by uniform boundedness. Finite-rank approximation of each trace-class block then uses precisely the matrix element limits above. This yields $`(1+\kappa_m)\lambda/2`$ along every convergent subsequence. Compactness and the trace estimate give (1) for the whole sequence.

For uniformity, the physical subgrid for every residue class modulo $`2m`$ has spacing $`2/n`$ in each of its three variables and origin offset at most $`2/n`$ per variable. For a fixed smooth profile test, the underlying Riemann summand has fixed compact support and a common modulus of continuity. Each subgrid error, with the fine grid weights, is at most $`(2m)^{-3}o(1)`$ uniformly over the residue and over $`m`$. The sign factors have modulus one. The coefficient approximation above, the trace estimate and the pulled-back operator norms are also uniform in $`m`$, since $`|d|/(mn)\le1/(2n)`$. Thus the pure-sector matrix element errors, and then the errors on each fixed trace-class pure block, tend uniformly to zero. A subsequence and trace-compactness argument applied to any choices $`m=m_n`$ gives the stated uniform result.

For any near-optimal source with low-frequency trace $`t`$ along a reconstructed subsequence, and any fixed $`m`$, the copied energy tends to $`[t+(1-t)\kappa_m]\lambda`$. Precomposing with $`M_n`$ interchanges $`t`$ and $`1-t`$. The better of the two choices therefore gives limiting energy at least $`(1+\kappa_m)\lambda/2`$, with equality for the exact maximizers constructed above. In particular, when $`\gamma(a)\gt 3m^2/(2m^2+1)`$, at least one choice eventually separates at the fine order for any near-optimal sequence. The finite sign at equality remains open.

## Repeating ordered pairs

There is also a rank-preserving isometry $`U_{n,m}`$ which repeats an entire ordered pair of normalized coefficients $`m`$ times. On zero-extended grids it is

```math
(U_{n,m}x)_{2mj+2k+\epsilon}=m^{-1/2}x_{2j+\epsilon},
 \qquad 0\le k\lt m,\quad \epsilon\in\{0,1\}.
```

Each original paired cell is partitioned into $`m`$ fine paired cells. The factor $`m^{-1/2}`$ cancels the change from $`\sqrt n`$ to $`\sqrt{mn}`$ in the two-component map, giving $`J_{mn}U_{n,m}=J_n`$ exactly. The fine labels have magnitude at most $`mb_n+2(m-1)`$, hence still have limiting bandwidth fraction $`a`$. The displacement in physical coordinates is at most $`2/n`$, and the fine label has the same parity as the old one. Thus smooth tests in the first pure sector give ordinary fine samples up to $`O_f(n^{-1})`$ in coefficient norm, and tests in the second sector give alternately signed fine samples with the same error. Each pure-sector energy therefore tends to $`\lambda`$ on the corresponding normalized optimizer. The same trace-norm approximation as above yields fine energy tending to $`\lambda`$ for any near-optimal source, including for varying $`m`$. The strict sign of this paired copy at the first non-SOS bandwidth and the length of the continuous unit level remain open.
