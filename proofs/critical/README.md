# M002 · Rank bounds and exact optimizers at the bandwidth threshold

**English** · [简体中文](README.zh-CN.md) · [Repository overview](../../README.md)

For the real Toeplitz Böttcher–Wenzel polynomial, the largest SOS half-bandwidth divided by the matrix order converges to $`a_-`$. Write $`[a_-,a_+]=\{a:\gamma(a)=1\}`$ for the unit level of the continuous SOS multiplier. The exact value of $`a_-`$ and the equality $`a_-=a_+`$ remain open. The certified bounds are $`0.99218841\lt a_-\le a_+\lt1-2^{-(2^{320}+1300)}`$. [Limit theorem](../toeplitz-sos-threshold-selection.md) · [Threshold certificates](../corner-transfer/README.md)

## Approximation with a rank bound

Let $`g_{n,r}(b)`$ and $`g_r(a)`$ be the finite and continuous suprema over feasible trace-one Plücker duals of rank at most $`r`$. Taking $`r=\infty`$ gives the unrestricted SOS multipliers. With $`[x]=\max(x,23/25)`$, one effective absolute constant $`K`$ gives

```math
\left|[g_{n,r}(b)]-[g_r(b/n)]\right|\le\frac{K}{n-b},\qquad
0\le[\gamma(a)]-[g_r(a)]\le\frac{K}{(1-a)\sqrt r}.
```

The first inequality holds at every order $`n\ge2`$ and half-bandwidth $`0\le b\lt n`$, for every rank cap including infinity. The second holds at all $`0\le a\lt1`$ for finite positive caps. Each fixed-rank bandwidth threshold therefore has a computable order beyond which it stays within any prescribed tolerance of its limit. The first estimate on a fixed proper band is of order $`n^{-1}`$ and does not resolve the known order-$`n^{-2}`$ excess inside a putative plateau. [Same-band error theorem](same-band.md) · [The two endpoint limits](../endpoints/README.md)

## Testing whether the unit level is a single point

At a unit point the natural Gram has a bounded representative $`D`$ whose essential spectral upper edge is at most $`u_*=\log(5/2)\lt1`$. The infimum of $`\sup\sigma(D+R)`$ over compact four-form corrections $`R`$ equals the true multiplier. If $`a_-\lt a_+`$, then at every $`a\in[a_-,a_+)`$ and every fixed $`0\lt t\lt1-u_*`$, the number of eigenvalues of $`D+R`$ above $`1-t`$ tends to infinity along **every** minimizing sequence. Producing one sequence with a uniformly bounded count at $`a_-`$ would settle the question. A uniform Schatten bound on the positive parts of its corrections would suffice. [Proof of the spectral criterion](primal.md)

## Restrictions on exact and near-optimal duals

- In any eigenbasis of the one-slot marginal, nonzero covariance between two distinct occupied edges requires a common four-cycle. Overlapping four-cycles yield separately feasible blocks. At any point of a nondegenerate unit level before its right endpoint every occupied edge must belong to an infinite such class. The mass outside a comparison graph also gives quantitative energy bounds. [Occupation graphs](graph.md) · [Classes with at most four vertices](four-vertices.md)
- A feasible state whose occupied wedges all meet a fixed coefficient plane of dimension at most two is a mixture of simple wedges in the trace-norm closure. On every fixed proper band, near-unit duals must leave a uniformly positive mass on wedges with both slots outside every such plane. [Two coefficient directions](two-directions.md)
- At a unit optimizer the normalized correlation of opposite-sign self-adjoint coefficient observables is at most $`7/[7+(1-a)^2]`$. For every sequence of coefficient projections converging strongly to zero, the probabilities of double and single occupation satisfy $`t_2=o(\sqrt{t_1})`$. Both conclusions include singleton unit levels. [Signed observable gap](signed-observables.md) · [Escaping projections and the weighted enlargement test](occupation.md)
- Genuine near-optimizers can satisfy the same observable gap, unbounded pointwise joint-to-marginal ratios in all finite-codimensional signed sections, and stringent bounds on the double occupation of small subspaces simultaneously. The construction contains a simple component and has energy strictly below one at a unit point. [Approximation under the correlation bound](density.md)

## Repeating coefficients at higher order

At the first non-SOS half-bandwidth of each order, one can choose an exact maximizing dual whose normalized energy tends to $`3/4`$ when its raw diagonal coefficients are repeated at double order. Both centering conventions give this limit. There are also smooth profile spaces on which the order-$`n`$ polynomial is strictly non-SOS while the order-$`2n`$ multiplier is strictly below one. Each pair uses the same space, chosen separately for each $`n`$ in one fixed finite-dimensional ambient space. Comparing whole bands also requires accounting for the additional coefficient directions. [Repetition of exact optimizers](repetition.md) · [Sign reversal on smooth profiles](profiles.md)
