# Effective comparisons for the finite Toeplitz SOS multiplier

**English** · [简体中文](error.zh-CN.md) · [Full-width theorem](README.md) · [PDF](../../pdf/toeplitz-uniform-multiplier-error.pdf)

Let $`\gamma_{n,b}`$ be the minimum multiplier on the squared exterior norm that makes the real Toeplitz half-commutator deficit SOS at order $`n`$ and half-bandwidth $`b`$. Write $`\gamma(a)`$ for the continuous multiplier and $`\Gamma=\gamma(1)=\sup_{a\lt 1}\gamma(a)`$. Then

```math
\max_{0\le b\lt n}(\gamma_{n,b}-\gamma(b/n))_+
   =O((\log n)^{-2})
```

with an effective absolute constant. In addition, for any rational $`\epsilon\gt 0`$ one can compute an integer $`N`$ such that for every $`n\ge N`$ and every $`0\le b\lt n`$,

```math
\left|\max(23/25,\gamma_{n,b})-\max(23/25,\gamma(b/n))\right|\lt \epsilon .
```

In particular the second assertion applies to the actual multipliers wherever both exceed $`23/25`$. Neither assertion decides an exact equality to one.

## An upper error valid at every order

Put $`a=b/n`$, $`s=1-a`$. Fix $`0\lt h\le s/2`$ and write $`c=s-h`$. Multiply the continuous four-slot kernel $`K`$ by a coefficient cutoff in each slot. This cutoff equals one on $`[-a,a]`$, decreases linearly to zero at $`\pm(a+h)`$ and is zero outside. The signed numerator of $`2K`$ is 1-Lipschitz in each coordinate and its absolute value is at most the smallest depth. Consequently $`|K|\le1/(2c)`$ on the enlarged band, and varying a single coordinate has Lipschitz constant at most $`3/(4c^2)`$. Changes of sign pose no problem since the signed minimum vanishes at zero. The cutoff kernel, extended by zero, has Lipschitz constant at most $`3/(4c^2)+1/(2ch)`$ in the sum metric. On the fixed reference band $`[-1,1]`$, the kernel at radius $`u`$ is $`uK(u\,\cdot)`$. Summing its four coordinate variations and using that each integration fiber has length at most two gives

```math
\gamma(a+h)-\gamma(a)\le 7h/c^2 .
```

Here is a choice of windows for which the constants in the interior comparison can be calculated. Take the real even periodic functions

```math
\eta_j(\theta)=\frac{(1+(-1)^j\cos\theta)^2}
 {[(1+\cos\theta)^8+(1-\cos\theta)^8]^{1/4}},\qquad j=0,1 .
```

Their fourth powers add to one. After the second window is translated by $`\pi`$, both frequency profiles agree on $`[-\pi,\pi]`$ and vanish to fourth order at its ends. Their common inverse Fourier transform $`\phi`$, with measure $`d\theta/(2\pi)`$ and zero extension in frequency, satisfies $`|\phi(x)|\le D(1+|x|)^{-4}`$ for an effectively bounded $`D`$. Four integrations by parts give such a bound from the fourth derivative of the displayed smooth function. For each window define

```math
e_m=\int_{\mathbb R^3}(|x|+|y|+|z|+|v|)\,
 |\phi(x)\phi(y)\phi(z)\phi(v)|\,dx\,dy\,dz,\qquad v=x+y-z+m .
```

Write $`S`$ for the sum of these moments over both windows and all integer $`m`$. The rational majorant for $`\phi`$ bounds the integrals of $`|\phi|,|x\phi|`$ and their periodized sums, hence gives an effective finite bound on $`S`$.

The two real coefficient maps interpolate with $`\sqrt n\,\phi(nu-i)`$, using the sign $`(-1)^i`$ in the second map, and apply the cutoff. Their exterior squares have a joint squared norm budget at most one by the fourth-power identity. In a pullback Gram entry with $`m=i+j-k-l`$, replacing the four kernel arguments by their grid values costs at most $`e_m \mathrm{Lip}(K_{\rm cut})/n^2`$. The substituted terms add to the exact finite Gram entry by Fourier inversion. Each row has at most $`2b+1\le2n`$ entries at fixed $`m`$. This gives, by the absolute row bound and the feasible exterior pushforwards,

```math
\gamma_{n,b}-\gamma(a)
\le \frac{7h}{c^2}+\frac{2S}{n}
       \left(\frac{3}{4c^2}+\frac{1}{2ch}\right).
```

The argument applies also with the finitely differentiable zero extension above since only the displayed absolute moments and Fourier inversion are used. [Two-window proof and kernel](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-sos-bandwidth-limit.md)

For $`ns\ge4`$ take $`h=\sqrt{s/n}`$ to obtain the upper bound $`(28+5S)/(\sqrt n\,s^{3/2})`$. Set $`L=(\log n)/4`$, $`r=1-e^{-L}/2`$. If $`a\le r`$ this bound is at most $`R_n=2^{3/2}(28+5S)n^{-1/8}`$ for $`n\ge16`$. For $`a\gt r`$, the full-width localization theorem gives $`\gamma_{n,b}\le\max(\Gamma,\gamma_{n,\lfloor rn\rfloor})+164/L^2`$ and $`\Gamma-\gamma(r)\lt 16\pi^2/L^2`$. Monotonicity therefore gives the common bound $`R_n+(164+16\pi^2)/L^2`$ at every $`b`$. A single trace-one finite witness exceeding one by more than the corresponding upper error proves $`\gamma(b/n)\gt 1`$, hence $`a_-\lt b/n`$.

## A bound in terms of the number of missing diagonals

A sharper estimate is $`\gamma_{n,b}\le\gamma(b/n)+100(1+S)/\sqrt{n-b}`$. For $`a\le1/2`$ it follows from the previous interior bound, with the trivial bound four if $`ns\lt 4`$. For $`a\ge1/2`$ the kernel $`uK(u\,\cdot)`$ on a fixed sum has coordinate-independent orientation signs as $`u`$ varies. At nonzero entries its relative derivative in absolute value is at most $`4/c`$ on $`a\le u\le a+h`$. The factor $`u`$ contributes $`1/u`$, the minimum contributes at most $`\max(1/u,1/c)`$, and the denominator contributes at most $`2/c`$. The same estimate holds one-sided across switches of the minimum. Taking the entrywise absolute value corresponds to conjugation by the signs on the mixed pairs. The natural norm is at most four. Integration of the derivative thus improves the radius-enlargement cost to $`16h/c`$.

For the Fourier error fix $`m,x,y,z`$ and a fraction of the line segment joining the grid arguments to the shifted arguments. The entries with $`i+j-k-l=m`$ split into disjoint rectangular blocks from a fixed column sum to a fixed row sum. On the support of the differentiated cutoff kernel write $`p_i,p_j,p_k,p_l\ge c`$ for these four translated depths, $`W_{ij}=1/\sqrt{p_i p_j}`$ and $`m_{ij}=\min(p_i,p_j)`$. The absolute derivative in any one slot is bounded by

```math
\tfrac34 W_{ij}W_{kl}
+\frac{1}{2h\max(m_{ij},m_{kl})}.
```

Indeed the signed numerator is 1-Lipschitz and is bounded by each depth, including the one differentiated in the denominator. Off the support the derivative is zero almost everywhere. For the first nonnegative matrix use its rank-one factorization on each block. Cauchy–Schwarz and the row sum of $`p^{-2}`$ on both halves of any translated $`1/n`$ grid give $`\sum W_{ij}^2/n\le (2/c)(1+1/(nc))`$, for rows and columns. For the second matrix use the Schur weight $`m_{ij}^{-1/2}`$. Along each fiber the minima belong, with multiplicity, to at most four subsets of translated grids, distinguished by the slot attaining the minimum and the sign of that slot. For any $`p\ge c`$, $`v\mapsto\sqrt{p/v}/\max(p,v)`$ is decreasing, integrates to four on $`(0,\infty)`$, and is at most $`1/c`$ on $`v\ge c`$. Each grid contributes at most $`4+1/(nc)`$ after division by $`n`$. Consequently the window error is at most

```math
\frac Sn\left[\frac{3}{2c}\left(1+\frac1{nc}\right)
                  +\frac{8+2/(nc)}h\right].
```

This follows by integrating the block norm over the line segment and the window variables, then summing over the integer $`m`$. The moments in $`S`$ include the four slot displacements. Taking $`h=\sqrt{s/n}`$ when $`ns\ge4`$ and adding $`16h/c`$ proves the assertion. For $`ns\lt 4`$ the natural finite norm is at most four. In particular any finite trace-one witness with excess above $`100(1+S)/\sqrt{n-b}`$ certifies $`\gamma(b/n)\gt 1`$ at that same bandwidth ratio.

## A lower test valid for all subsequent orders

Let $`p\lt 1`$ be rational. Take interval-indicator raw profiles on a rational partition of $`[-p,p]`$, extended by zero. Their continuous physical kernels are $`1_I(x-y)`$. At order $`n`$ take the Toeplitz matrices $`n^{-1}1_I((j-k)/n)`$, which fit inside $`\lfloor np\rfloor`$. In their isometric realization on physical grid cells the kernels have values $`1_I((j-k)/n)`$. For every fixed physical row or column the two kernels differ on length at most $`4/n`$, from the two interval ends. All kernels have magnitude at most one. Each product kernel thus changes by at most $`8/n`$ pointwise, each commutator kernel by at most $`16/n`$, and the commutator kernels themselves have magnitude at most one. Each half-commutator Gram entry changes by at most $`16/n`$. For the exterior metric, each coefficient inner product changes by at most $`4/n`$ since the two indicators multiply to an interval indicator. Each two-by-two determinant consequently changes by at most $`16/n`$.

Let $`B`$ be a rational feasible dual in the abstract interval basis and $`t`$ a rational target. Write $`m=\mathrm{tr}B(C-tD)\gt 0`$, where $`C,D`$ are the exact continuous Gram and metric in that basis. The sampled exterior pushforward remains feasible. For every integer

```math
n\gt 16(1+|t|)\sum_{i,j}|B_{ij}|/m
```

its objective exceeds $`t`$ times its trace. It has positive trace since a zero-trace positive pushforward would have zero energy. This is a persistent lower certificate at radius $`p`$.

Put $`g(p)=\max(23/25,\gamma(p))`$. At every rational $`p\lt 1`$ the strict interior tests compute $`g(p)`$, and the full-width modulus computes $`g(1)`$. These values and monotonicity let one search for a finite rational mesh from zero to one on which the certified oscillation on every cell is less than $`\epsilon/3`$. The search terminates by continuity. At each left endpoint $`p`$ choose a rational $`t`$ with $`g(p)-\epsilon/3\lt t\lt g(p)`$. If $`t\le23/25`$, the clipped finite multiplier already exceeds or equals $`t`$. Otherwise enumerate rational step-profile duals until a strict lower certificate for $`t`$ is found. Density and strictness ensure termination. Apply the preceding bound at each such endpoint. For $`b/n`$ in its cell one has $`b\ge\lfloor np\rfloor`$, so the witness persists there by restriction. Taking the maximum of these finitely many orders and an order making the common upper error smaller than $`\epsilon`$ proves the two-sided assertion. This termination proof places no complexity bound on the searches and gives no horizontal inverse modulus at the unit level. [Effective interior tests](../threshold-location/threshold-bracketing.md)
