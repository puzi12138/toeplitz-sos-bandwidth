# M002 · Witness rank and the bandwidth endpoints

**English** · [简体中文](README.zh-CN.md) · [Unrestricted bandwidth theorem](../toeplitz-sos-threshold-selection.md)

At bandwidth ratio $`a`$, let $`\gamma(a)`$ be the real Toeplitz SOS multiplier, namely the supremum of the normalized half-commutator energy over all feasible trace-one Plücker duals. Its unit level is $`[a_-,a_+]`$. The largest SOS half-bandwidth at order $`n`$ is $`b_{\mathrm{SOS}}(n)`$, with $`b_{\mathrm{SOS}}(n)/n\to a_-`$.

## The integer band at the left endpoint

If $`a_-\lt a_+`$, there are $`C,\rho,\kappa\gt0`$ such that, at every sufficiently large order, a feasible dual of rank at most $`Cn^{4/3}`$ has energy at least $`1+\kappa/n^2`$ at half-bandwidth $`\lfloor a_-n-\rho\sqrt n\rfloor`$. The original polynomial at $`\lfloor a_-n\rfloor`$ is therefore non-SOS. A squared Fourier tail of order $`N^{-3}`$ and a bound on the derivative of the boundary rows control the loss under inward cropping. [Fourier and cropping proof](rank-rate.md)

Write $`s_n=b_{\mathrm{SOS}}(n)`$. For each fixed integer $`m\ge1`$ a positive-length unit level requires

```math
\limsup_{j\to\infty}\frac{s_{2^{j+1}m}-2s_{2^jm}}{\sqrt{2^jm}}\ \ge\ (2-\sqrt2)\rho .
```

Indeed $`a_-n-s_n=\lim_{k\to\infty}\sum_{i=0}^{k-1}2^{-i-1}(s_{2^{i+1}n}-2s_{2^in})`$ by telescoping. If the increments on a doubling sequence are eventually at most $`c\sqrt n`$, the right hand side is at most $`c\sqrt n/(2-\sqrt2)`$ there. The inward bound gives the displayed inequality. An upper bound of order $`o(\sqrt n)`$ on one such sequence would therefore exclude a positive-length level.

## How the rank restriction selects an endpoint

Let $`d_{n,r}`$ be the largest bandwidth admitting no strict witness of rank at most $`r`$. Then

```math
\lim_{r\to\infty}\lim_{n\to\infty}\frac{d_{n,r}}n=a_+,\qquad
\lim_{n\to\infty}\lim_{r\to\infty}\frac{d_{n,r}}n=a_- .
```

Each fixed-rank threshold is computable. In the strict interior of a positive-length unit level the minimum rank of a separating witness diverges. No matching lower power for the sufficient rank $`O(n^{4/3})`$ is known. [Rank limits and thresholds](rank-thresholds.md) · [Effective Fourier windows](finite-windows.md)

## Exact optimizers and the feasible dual cone

At fixed $`a\lt1`$ with $`\gamma(a)\ge1`$, suppose an optimizer gives mass $`\mu`$ to $`p\wedge q`$ for two orthonormal coefficients. The mass with exactly one slot in their span is at least $`c_a\mu`$ for a constant $`c_a\gt0`$ independent of the pair. This excludes every member of an explicit trace-norm dense family of infinite-rank exposed feasible points. Its members can match arbitrary finite principal coefficient blocks of trace below one. For every interior target energy they are dense on the corresponding exact energy slice. [Construction and occupation bound](exposed.md) · [Removing a feasible component](removal.md) · [Exact energy slices and finite blocks](slices.md)

On a synchronized Hankel support, every trace-one feasible dual has a unique integral representation by geometric coefficient profiles and feasible template states. A finite template gives a uniform gap below one on compact subsets of a positive-length unit level before its right endpoint. [Representation and rank formula](hankel.md)

The existence of a positive-length unit level and the integer endpoint sign in the singleton case remain open. The certified range is $`0.99218841\lt a_-\le a_+\lt1-2^{-(2^{320}+1300)}`$. [Numerical certificate](../corner-transfer/README.md)
