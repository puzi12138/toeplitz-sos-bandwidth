# An obstruction to Plücker transfers depending only on the gap

**English** · [简体中文](gap-only.zh-CN.md)

Let $`4947/5000\le a\lt 1`$ be the continuous Toeplitz band ratio. Consider the Gram construction that transfers a fraction $`\theta(g)\in[0,1]`$ of each fixed-difference term with positive gap $`g`$, by the four-label Plücker identity. The same fraction applies to all source depth pairs at that gap. Allow $`\theta`$ to be any measurable function. This construction fails at multiplier one. If all pure gap blocks satisfy the multiplier-one bound, the mixed block of the transferred half-commutator Gram operator has a Rayleigh quotient at least $`10005/10000=1.0005`$.

The certificate uses 200 intervals at minimum depth $`c_0=53/5000`$. A larger band preserves the mixed test supported on these depths and can only increase the pure-block norm. The SOS certificate at $`a=127/128`$ uses the two starting depths as well as the gap. The argument below concerns the transfer family defined above.

Write $`W`$ for the positive-negative wedges and $`U,V`$ for wedges within the two signed families, each ordered by increasing depth. The transfer uses

```math
W_{r,s}W_{r+g,s+g}=W_{r,s+g}W_{r+g,s}+U_{r,r+g}V_{s,s+g}.
```

The kernel coefficient depends symmetrically on the four depths, so both receiving terms use the same coefficient. The first gives the receiving fixed-sum block and the second gives the cross block between the pure wedges.

## Necessary pure-block bound

For partners with gap $`g\gt 0`$, the kernel in normalized wedge coordinates is

```math
\frac{m_g(r,s)}{\sqrt{r(r+g)s(s+g)}},
\qquad m_g(r,s)=\min(r,s,1-r-g,1-s-g).
```

Here $`r,s\in[c_0,1-g]`$ are the two lower depths. The diagonal blocks of the multiplier-one pure Gram are the identities on the two signed families. Its cross blocks are $`-\theta(g)H_g`$ and its transpose, where $`H_g`$ has this kernel on $`[c_0,1-g]`$. Positivity of that Gram requires $`\theta(g)\|H_g\|\le1`$ almost everywhere. This assertion also applies to a larger band by compressing each pure block to $`[c_0,1-g]`$.

Put $`h=(1-c_0)/200`$, $`x_i=c_0+ih`$, and $`I_i=[x_i,x_{i+1})`$. For $`jh\le g\le (j+1)h`$, the norm of $`H_g`$ on this baseline band is at least the norm at $`G=(j+1)h`$. As the gap increases, its domain shrinks, its numerator decreases, and its denominator increases. Extend by zero and apply the nonnegative kernels to the absolute value of an input to get the norm comparison. On $`[c_0,1-G]`$ a prescribed nonnegative integer step profile $`v_j`$ gives

```math
R_j=
\frac{\displaystyle\int\!\!\int m_G(r,s)v_j(r)v_j(s)\,dr\,ds}
{\displaystyle\int r(r+G)v_j(r)^2\,dr}
\le \|H_G\|.
```

Set $`R_j=0`$ for the empty interval. Thus $`\theta(g)\le u_j=1/\max(1,R_j)`$ on the gap interval. Fold $`v_j`$ on $`y=\min(r,1-G-r)`$, summing its values over the two possible preimages. The numerator of $`R_j`$ equals $`\int_0^\infty(\int_t^\infty F_j(y)\,dy)^2dt`$, where $`F_j`$ is the folded step profile. The inner integral is piecewise affine with rational data, so its square is integrated exactly using the two endpoint values on each segment. The denominator is an integral of $`r(r+G)`$ on each step multiplied by its squared value.

## A mixed test valid for every permitted transfer

Use a nonnegative step profile $`f(r,s)=f_{il}`$ on $`I_i\times I_l`$. In normalized wedge coordinates the test is $`w(r,s)=\sqrt{rs}f(r,s)`$. Its squared norm is $`\int rs f(r,s)^2\,dr\,ds`$. Omit values outside $`[c_0,1]^2`$. At a positive gap define

```math
\begin{aligned}
D_g&=\int_{[c_0,1-g]^2} m_g(r,s) f(r,s)f(r+g,s+g)\,dr\,ds,\\
S_g&=\int_{[c_0,1-g]^2} m_g(r,s) f(r,s+g)f(r+g,s)\,dr\,ds.
\end{aligned}
```

The mixed energy of the transferred commutator operator is $`2\int_0^{1-c_0}[(1-\theta(g))D_g+\theta(g)S_g]\,dg`$. The two row-column orientations of a nonzero gap give the factor two. At a fixed $`g=(j+z)h`$, $`0\lt z\lt 1`$, a depth in $`I_i`$ can land in one of two cells under translation by $`g`$. If its destination is $`I_{i+j+\sigma}`$, $`\sigma\in\{0,1\}`$, its portion of $`I_i`$ has length $`h(1-z)`$ for $`\sigma=0`$ and $`hz`$ for $`\sigma=1`$. Both endpoints are affine in $`z`$. Apply the same decomposition to $`s`$ with choice $`\tau`$. The contributing cells have both destinations inside $`[c_0,1]`$.

For fixed $`z`$, $`m_g(r,s)`$ is concave in $`(r,s)`$ as the minimum of four affine functions. Its integral over each rectangle is at least the area times the average over its four vertices. At each vertex the depths and $`g`$ are affine in $`z`$. The vertex value of $`m_g`$ is therefore concave in $`z`$, and interpolation between its values at $`z=0`$ and $`z=1`$ gives a further lower bound. Combine the rectangle areas and the interpolation weights to get

```math
D_g\ge \frac{h^2}{4}\sum_{k=0}^3 A_{jk}z^k(1-z)^{3-k},\qquad
S_g\ge \frac{h^2}{4}\sum_{k=0}^3 B_{jk}z^k(1-z)^{3-k}.
```

The coefficient for $`k=\sigma+\tau+e`$ uses endpoint $`z=e`$, $`e=0`$ or $`1`$. For each old cell pair, $`A`$ accumulates the sum of the four vertex values times $`f_{i,l}f_{i+j+\sigma,l+j+\tau}`$, and $`B`$ uses $`f_{i,l+j+\tau}f_{i+j+\sigma,l}`$. All basis functions are nonnegative. For every $`\theta(g)\in[0,u_j]`$, each coefficient is at least $`A_{jk}+u_j\min(0,B_{jk}-A_{jk})`$. As $`\int_0^1 z^k(1-z)^{3-k}dz`$ equals $`1/4,1/12,1/12,1/4`$, the mixed energy is bounded below by

```math
\frac{h^3}{24}\sum_{j=0}^{199}\sum_{k=0}^3
(3,1,1,3)_k
\left(A_{jk}+u_j\min(0,B_{jk}-A_{jk})\right).
```

Dividing by the exactly integrated norm of $`w`$ gives a single Rayleigh quotient lower bound valid for every feasible transfer. All coordinates are rational and the profiles $`v_j`$ and $`f`$ use nonnegative integers.

The verifier requires Python 3 and NumPy. From the certificate directory, run

```sh
python -B verify_gap_only.py band-0.9894.json.gz
python -B verify_gap_only.py band-0.9894.json.gz --multiplier 2501/2500
python -B verify_gap_only.py band-0.9900.json.gz
python -B verify_gap_only.py band-0.9920.json.gz
```

The verifier uses integer arithmetic and rational division. The vectorized 64-bit sums are nonnegative and bounded using $`2xy\le x^2+y^2`$, the coordinate scale, and the exact sum of squared weights. Each of the following 200-interval inputs gives the indicated lower bound, rounded downward to a multiple of $`10^{-4}`$. [Exact verifier](../../code/rational-bracket/gap-only/verify_gap_only.py)

| Baseline band ratio | Mixed lower bound under the pure-block condition | Integer profiles |
| --- | --- | --- |
| $`4947/5000=0.9894`$ | $`1.0005`$ | [Data](../../code/rational-bracket/gap-only/band-0.9894.json.gz) |
| $`99/100=0.99`$ | $`1.0037`$ | [Data](../../code/rational-bracket/gap-only/band-0.9900.json.gz) |
| $`124/125=0.992`$ | $`1.0172`$ | [Data](../../code/rational-bracket/gap-only/band-0.9920.json.gz) |

The same $`0.9894`$ data exclude the multiplier $`2501/2500`$. For a pure bound $`\lambda\ge1`$, use $`\min(1,\lambda u_j)`$ in the mixed estimate and compare the resulting quotient to $`\lambda`$. Append “--multiplier 2501/2500” to the verifier command to check the strict comparison before rounding the displayed quotient.
