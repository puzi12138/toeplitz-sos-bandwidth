# A uniform lower bound for the second-order Toeplitz SOS bias

**English** · [简体中文](unit-lag-bias.zh-CN.md) · [Finite bandwidth thresholds](README.md) · [Exact verifier](../../code/verify_toeplitz_unit_lag_bias.py)

**Theorem.** On any proper band $`0\lt x\lt 1`$, let $`B`$ be a real positive trace-one dual satisfying all Plücker relations. Suppose its half-commutator energy is one and its ordered antisymmetric tensor factor $`Z`$ is continuous on the occupied signed square. This regularity holds for every unit optimizer at $`x`$ with $`\gamma(y)=1`$ at some $`y\gt x`$. The functional $`c(B)`$ defined below is the second-order quadrature coefficient for these optimizers. In the stated generality it satisfies

**(1)**

```math
c(B)\ge\frac{13\pi^2}{128}\gt 1.
```

Consequently the largest half-bandwidth passing the finite SOS test with coefficient $`1+n^{-2}`$ has the same limiting ratio $`a_-=\sup\{x:\gamma(x)\lt 1\}`$ as the coefficient-one test. [Second-order selection theorem](grid-selection.md)

## One-coordinate marginal and the first sine mode

Use $`f\wedge g=(f\otimes g-g\otimes f)/\sqrt2`$. For positive magnitudes put $`q(u,w)=\sqrt2 Z(u,-w)/\sqrt{(1-u)(1-w)}`$, extended by zero on the full unit square. Let $`Rq(u,w)=q(1-w,1-u)`$ and $`q_e=(q+Rq)/2`$. The signed quadrature formula gives $`12c(B)=2\|q_e\|_2^2+\|\int q(t,t)\,dt\|^2`$.

Write $`F=B^{1/2}`$ and $`R_B=\mathrm{Tr}_2B`$ in ordered coordinates. Take finite orthonormal families $`u_i,v_i`$ in the positive and negative coefficient spaces and real weights $`w_i`$. Define $`D`$ to have eigenvalue $`|w_i|`$ on $`u_i,v_i`$ and to vanish on their orthogonal complement. Then

**(2)**

```math
\left\|\sum_i w_iF(u_i\wedge v_i)\right\|^2
 \le \mathrm{tr}(B\,\Lambda^2D)\le\mathrm{tr}(R_B D^2).
```

For $`i\lt j`$, Plücker rewrites the covariance of the two matching wedges as a signed sum of the covariances of the pure pair $`(u_i\wedge u_j,v_i\wedge v_j)`$ and the crossed pair $`(u_i\wedge v_j,u_j\wedge v_i)`$. Twice either absolute covariance is bounded by the sum of its diagonal masses. Each resulting diagonal occurs once with weight $`|w_iw_j|`$, alongside the original diagonals with weights $`w_i^2`$. These are the entries of $`\Lambda^2D`$. Applying $`ab\le(a^2+b^2)/2`$ to its eigenvalues and using antisymmetry proves the second inequality.

On a lag $`d=u-w`$ write $`T=1-|d|`$ and $`y=\min(u,w)`$. The Jacobian is one on each sign of $`d`$. The physical lag kernel is $`\min(y,T-y,y',T-y')`$. It kills the reflection-odd part and on the even part has eigenvalues $`2T^2/((2j-1)\pi)^2`$, $`j\ge1`$, with normalized eigenfunctions $`\sqrt{2/T}\sin((2j-1)\pi y/T)`$. Indeed on $`[0,T/2]`$ it acts by twice the kernel $`\min(y,y')`$, whose differential boundary conditions are Dirichlet at zero and Neumann at $`T/2`$. Denote the first-mode and remaining energies by $`e_1(d),e_r(d)`$. They are nonnegative and $`\int(e_1+e_r)\,dd=1`$. Thus

**(3)**

```math
\frac{2}{\pi^2}\|q_e\|_2^2\ge\int_{-1}^{1}\frac{e_1(d)+9e_r(d)}{(1-|d|)^2}\,dd.
```

Fix $`k=25/16`$ and $`h=1/5`$, so $`k=(1-h)^{-2}\lt 9`$. The right side of (3) is at least $`k-\int_{-h}^h (k-T^{-2})e_1(d)\,dd`$. We bound this last integral using the *same* marginal $`R_B`$ for all $`d`$.

## Reduction to one depth parameter

At fixed lag partition its occupied interval in $`y`$ into cells. For each cell of length $`\ell`$ take the normalized indicators of its two translates in the signed coefficient spaces. Applying $`F`$ to their wedge gives $`\sqrt2/\ell`$ times the integral of $`Z(u,-w)`$ over the cell rectangle. In (2) choose $`w_i`$ as the midpoint value of the first normalized sine divided by $`\sqrt{(1-u)(1-w)}`$. The sum on the left converges to the first sine coefficient of $`q`$ by continuity. On each sign $`D^2`$ converges strongly to multiplication by the squared weight on the occupied interval, by cell averaging and boundedness on the proper band. The right side of (2) therefore integrates that squared weight against the original signed marginals, whose masses sum to one. Multiplication by $`2T^2/\pi^2`$ gives the bound for $`e_1(d)`$.

Fix the depth $`p=1-u`$ in the positive marginal and put $`t=|d|`$. The smaller of the paired depths is $`z=p`$ for $`d=t`$ and $`z=p-t`$ for $`d=-t`$. In the negative marginal the two signs exchange. In both cases $`y=T-z`$. Allow every physically possible pair in the full interval to obtain the nonnegative upper integrand

**(4)**

```math
G(z,t)=\frac4{1-t}\left[\frac{\sin(\pi z/(1-t))}{\pi z/(1-t)}\right]^2\frac{z}{z+t}
 \quad(0\lt z\lt 1-t),
```

and set $`G=0`$ elsewhere. Fubini's theorem and unit total marginal mass bound the subtracted integral in (3) by $`\sup_{0\le p\le1} I(p)`$, where

**(5)**

```math
I(p)=\int_0^{1/5}\bigl(25/16-(1-t)^{-2}\bigr)\,[G(p,t)+G(p-t,t)]\,dt.
```

## Exact enclosure and bandwidth consequence

Take $`M=400`$ and the closed cells $`Mp\in[i,i+1]`$, $`Mt\in[j,j+1]`$, with $`0\le i\lt M`$, $`0\le j\lt M/5`$. For the first summand in (5) use $`(L,H)=(i,i+1)`$ and for the second use $`(i-j-1,i-j+1)`$. Replace $`L`$ by $`\max(0,L)`$ and put $`D_0=M-j`$. If $`H\lt 0`$ or $`L\gt D_0`$ the physical cell contribution vanishes. Otherwise $`z/(1-t)\ge L/D_0`$ in its physical part. The sinc in (4) is nonnegative and decreasing through argument $`\pi`$. The sine Taylor bound and $`197/20\lt \pi^2\lt 10`$ give the nonnegative majorant $`P(r)=1-197r^2/120+5r^4/6`$ at $`r=L/D_0`$. The lag weight decreases in $`t`$, and the other two factors in (4) admit the respective upper bounds $`4M/(D_0-1)`$ and $`H/(H+j)`$. Use one for the latter if both numerator and denominator vanish. Including the cell width, each summand is bounded by

**(6)**

```math
\frac1M\left(\frac{25}{16}-\frac{M^2}{D_0^2}\right)
 \frac{4M}{D_0-1}P(L/D_0)^2\frac{H}{H+j}.
```

The verifier rounds (6) upward to a multiple of $`10^{-9}`$, adds both terms for all 80 lag cells and takes the maximum over the 400 physical cells. Run `python code/verify_toeplitz_unit_lag_bias.py` from the repository root with standard Python. The maximum occurs at $`i=90`$ and gives

**(7)**

```math
\sup_p I(p)\le\frac{343257002}{10^9}\lt \frac{11}{32}.
```

Equations (3) and (7) give $`(2/\pi^2)\|q_e\|^2\ge25/16-11/32=39/32`$. The diagonal term of $`12c(B)`$ is nonnegative, proving (1). The elementary bound $`\pi\gt 157/50`$ already gives the strict comparison with one.

At every fixed interior point of a positive-length unit interval the optimized finite multiplier equals $`1+n^{-2}\max_B c(B)+o(n^{-2})`$, so it exceeds $`1+n^{-2}`$ for all sufficiently large orders. Below $`a_-`$ the continuous value is strictly less than one and the finite test eventually passes. A singleton unit level has strict separation at every larger fixed radius by zeroth-order convergence. Monotonicity in bandwidth now gives the claimed limit in both cases. The precise value of $`a_-`$ and the length of the unit interval remain open.
