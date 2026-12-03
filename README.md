# Toeplitz bandwidth and sums of squares

**English** · [简体中文](README.zh-CN.md)

For real Toeplitz matrices of order $`n`$, let $`b_{\rm SOS}(n)`$ be the largest half-bandwidth for which the Böttcher–Wenzel polynomial is a sum of squares in the diagonal coefficients.

**The bandwidth limit is proved.** The ratio $`b_{\rm SOS}(n)/n`$ converges unconditionally to $`a_-`$, the first ratio at which the continuous variational multiplier $`\gamma(a)`$ reaches one. **The exact value of $`a_-`$ and whether the unit level has positive length remain open.** If there is a positive-length unit interval, a sampled Plücker dual proves failure of the sum-of-squares condition at each fixed interior ratio and all sufficiently large orders. Its normalized objective exceeds one by a term of order $`n^{-2}`$. [Proof of convergence](proofs/toeplitz-sos-threshold-selection.md)

Write $`[a_-,a_+]=\{a:\gamma(a)=1\}`$ for the unit level of the continuous multiplier. Its endpoints satisfy

```math
0.99218841 \lt a_- \le a_+ \lt U,\qquad U=1-2^{-(2^{320}+1300)} .
```

At half-bandwidth $`b`$ and continuous ratio $`b/n`$, the finite and continuous multipliers, each replaced by its maximum with $`23/25`$, differ by at most $`K/(n-b)`$ uniformly in the allowed dual rank. At $`a_-`$, a single sequence of near-optimal compact Gram corrections with a uniformly bounded number of eigenvalues near one would prove $`a_-=a_+`$. Establishing that bound for the actual corrections remains open. [Rank estimates and exact optimizer criteria](proofs/critical/README.md)

At $`U`$ the true multiplier exceeds $`1+d/6`$, where $`d=2^{-2^{321}}`$. Analytic estimates reduce the finite Hankel corner obstruction to an exact test on 52 Taylor coefficients. Translating an optimal dual cancels the first-order change in energy relative to trace and preserves a strict excess in the stated band. A separate rational construction guarantees normalized energy at least $`1+d/12`$ after transfer. [Upper-bound proof](proofs/corner-transfer/README.md) · [Finite seed and integer check](proofs/corner-transfer/seed.md) · [Rational certificate](proofs/corner-transfer/rational.md)

A common real window on the two signed depth axes can extract a narrower witness. For a trace-one finite-profile witness of excess at least $`d`$, the worst-case log-depth length required to retain positive excess is $`\Theta(d^{-1/2})`$ as $`d\downarrow0`$, even when the position and shape of the window are chosen for that witness. [Proof for individual windows](proofs/corner-transfer/window.md)

The simpler interval $`(127/128,1)`$ has width $`1/128`$. For every $`n\ge10^{12}`$ and $`b\le\lfloor127n/128\rfloor`$, the original polynomial is a sum of squares. [Lower bound and finite-order certificates](proofs/rational-bracket/README.md)

At any ratio $`x`$ with a unit interval to its right, the **full finite multiplier** at half-bandwidth $`\lfloor nx\rfloor`$ is $`1+c_{\ast}(x)/n^2+o(n^{-2})`$, with $`c_{\ast}(x)\ge13\pi^2/128\gt1`$. Two finite tests can therefore distinguish the endpoints in the limit. Use the same dual-rank bound $`\lceil n^{2/3}\log(n+1)\rceil`$ for both. With passing thresholds $`1+n^{-2}`$ and $`1+n^{-1}`$, their largest passing half-bandwidths divided by $`n`$ converge to $`a_-`$ and $`a_+`$, respectively. Their normalized difference converges to the plateau length. Its value is unknown, and no truncation error bound for recovering that length from a finite order is known. [Two finite thresholds](proofs/finite-thresholds/README.md) · [Second-order expansion](proofs/finite-thresholds/grid-selection.md) · [Proof of the constant](proofs/finite-thresholds/unit-lag-bias.md) · [Integer verifier](code/verify_toeplitz_unit_lag_bias.py)

If $`a_-\lt a_+`$, every sufficiently large order has a trace-one dual of rank $`O(n^{2/3})`$ with energy at least $`1+\kappa/n^2`$ at $`\lfloor a_-n-\rho n^{5/7}\rfloor`$, for fixed positive constants $`\rho,\kappa`$. A one-sided $`O(n^{2/3})`$ upper bound on $`b_{\rm SOS}(2n)-2b_{\rm SOS}(n)`$ along one entire doubling sequence would exclude a positive-length plateau. At the first failing bandwidth, interpolating even and odd nodes separately gives an exact test for the right endpoint from four finite orders. The sign of this test on an unbounded sequence is open. [Doubling and finite certificates](proofs/doubling/README.md) · [Earlier inward sampling proof](proofs/inward-sampling/README.md) · [Endpoint and witness-rank theorems](proofs/endpoints/README.md)

Suppose a trace-one dual has objective one. If the joint mass of any positive and negative coefficient directions is bounded by a fixed multiple of the product of their marginal masses, every wider band has multiplier strictly greater than one. Consequently, if the unit level has positive length, every optimizer before its right endpoint has infinite rank and violates this bound after any fixed finite number of directions are removed from either side. The paired-cell reconstruction identifies all limits of near-optimal finite-order witnesses there. [Separation criterion and proofs](proofs/plateau/README.md)

The minimum SOS multiplier converges uniformly over all half-bandwidths, including sequences with $`n-b`$ fixed. Its full-width limit $`\Gamma=\gamma(1)`$ can be enclosed to any prescribed accuracy. The largest overestimate by a finite-order multiplier is $`O((\log n)^{-2})`$. Near the critical multiplier one there is also a two-sided estimate with a computable starting order. [Full-width theorem](proofs/full-width/README.md) · [Finite-order error bounds](proofs/full-width/error.md)

Every nonoverlapping corner restriction with three real profiles on one side and five on the other is SOS at the original coefficient. Together with the earlier dimension bounds, this shows that a strict nonoverlapping corner witness needs at least nine profiles in total. When the two physical corners overlap, a strict witness must also satisfy a quantitative lower bound on its pure cross block. [Three-by-five theorem](proofs/corner-criteria/README.md) · [Positive mixed deficit](proofs/corner-criteria/deficit.md)

## Main proof

- [The limiting SOS bandwidth](proofs/toeplitz-sos-threshold-selection.md)
- [PDF](pdf/toeplitz-sos-threshold-selection.pdf)

## Supporting proofs

- [Boundary identities for optimal duals](proofs/toeplitz-optimizer-boundary-identities.md)
- [Adding two boundary diagonals](proofs/toeplitz-two-label-extension.md)
- [One-sided derivatives of the continuum multiplier](proofs/toeplitz-bandwidth-shape.md)
- [Earlier threshold bounds and terminating interval search](proofs/threshold-location/toeplitz-threshold-location.md)
- [Continuum variational theorem](https://github.com/puzi12138/math-research/blob/64275c996aa0649870a0267ac9521937899fa5cb/proofs/toeplitz-sos-bandwidth-limit.md)
- [Trace-norm compactness and attainment](https://github.com/puzi12138/math-research/blob/64275c996aa0649870a0267ac9521937899fa5cb/proofs/toeplitz-dual-compactness.md)
