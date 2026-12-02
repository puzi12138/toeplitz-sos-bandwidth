# Toeplitz bandwidth and sums of squares

**English** · [简体中文](README.zh-CN.md)

For real Toeplitz matrices of order $`n`$, let $`b_{\rm SOS}(n)`$ be the largest half-bandwidth for which the Böttcher–Wenzel polynomial is a sum of squares in the diagonal coefficients.

The research manuscript proves that $`b_{\rm SOS}(n)/n`$ converges unconditionally. Its limit is the first ratio at which the continuous variational multiplier $`\gamma(a)`$ reaches one. If $`\gamma(a)`$ equals one on an interval of positive length, a sampled Plücker dual proves failure of the sum-of-squares condition at each fixed interior ratio and all sufficiently large orders. Its normalized objective exceeds one by a term of order $`n^{-2}`$.

The limit is strictly greater than 0.960096. A finite corner restriction also gives an explicit strict upper bound below one. The proofs include exact integer certificates, and the value of the limit remains open. [Threshold bounds and certificates](proofs/threshold-location/toeplitz-threshold-location.md)

The manuscript also leaves the length of the unit level and the finite-order sign at the endpoint open.

## Main proof

- [The limiting SOS bandwidth](proofs/toeplitz-sos-threshold-selection.md)
- [PDF](pdf/toeplitz-sos-threshold-selection.pdf)

## Supporting proofs

- [Boundary identities for optimal duals](proofs/toeplitz-optimizer-boundary-identities.md)
- [Adding two boundary diagonals](proofs/toeplitz-two-label-extension.md)
- [One-sided derivatives of the continuum multiplier](proofs/toeplitz-bandwidth-shape.md)
- [Continuum variational theorem](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-sos-bandwidth-limit.md)
- [Trace-norm compactness and attainment](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-dual-compactness.md)
