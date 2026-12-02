# Toeplitz bandwidth and sums of squares

**English** · [简体中文](README.zh-CN.md)

For real Toeplitz matrices of order $`n`$, let $`b_{\rm SOS}(n)`$ be the largest half-bandwidth for which the Böttcher–Wenzel polynomial is a sum of squares in the diagonal coefficients.

The research manuscript proves that $`b_{\rm SOS}(n)/n`$ converges unconditionally. Its limit is the first ratio at which the continuous variational multiplier $`\gamma(a)`$ reaches one. If $`\gamma(a)`$ equals one on an interval of positive length, a sampled Plücker dual proves failure of the sum-of-squares condition at each fixed interior ratio and all sufficiently large orders. Its normalized objective exceeds one by a term of order $`n^{-2}`$.

The limit lies in the strict interval

```math
0.99218841 \lt a_- \lt 1-2^{-(2^{326}+335)} .
```

The simpler interval $`(127/128,1)`$ has width $`1/128`$. For every $`n\ge10^{12}`$ and $`b\le\lfloor127n/128\rfloor`$, the original polynomial is a sum of squares. The proof combines a depth-dependent Gram correction with a finite-dimensional obstruction at the upper endpoint. [Rational bracket and exact certificates](proofs/rational-bracket/README.md)

The manuscript also leaves the length of the unit level and the finite-order sign at the endpoint open.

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
- [Continuum variational theorem](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-sos-bandwidth-limit.md)
- [Trace-norm compactness and attainment](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-dual-compactness.md)
