# Strict location of the Toeplitz SOS bandwidth threshold

**English** · [简体中文](toeplitz-threshold-location.zh-CN.md)

Let $`b_{\rm SOS}(n)`$ be the largest half-bandwidth for which the real Toeplitz Böttcher–Wenzel polynomial is a sum of squares at order $`n`$. Its ratio to $`n`$ converges to $`a_-=\sup\{r:\gamma(r)\lt 1\}`$, where $`\gamma`$ is the continuous least SOS multiplier, with original coefficient one.

**Explicit enclosure.** With $`H=2^{8217}`$,

```math
0.960096\lt \frac{24}{24+\sqrt{199/200}}\ \le a_- \lt
1-\frac{2^{-H}}{2H}.
```

The algebraic lower endpoint is approximately $`0.9600961299`$. The upper endpoint is extremely close to one. Both ends come from estimates on the actual SOS multiplier.

## The finite-order certificate and transfer to other orders

For $`n\ge300000`$ and $`0\le b\le\lfloor 24n/25\rfloor`$, a gap-dependent Plücker transfer produces a Gram matrix with

```math
\gamma_{n,b}\le (1+600/n)\,199/200 \lt 997/1000.
```

All 83,232 comparison cells and 13 positive transfer jumps have been checked with integer arithmetic. The folded mixed block is entrywise nonnegative, and the pure block at each gap has the same-sign cross matrix and its transpose. Bounds on these matrices give the upper estimate for the original SOS multiplier. [Grid proof](original-sos-grid-proof.md) · [Integer certificate](../../code/verify_original_sos_grid.py)

Counting the lattice points in half-open cells strengthens the finite certificate. At every positive multiple of 600 the multiplier is at most $`199/200`$ up to bandwidth $`\lfloor24n/25\rfloor`$. That band is SOS at multiplier one for every $`n\ge118803`$. [Half-open cell count](original-sos-grid-proof.md#finite-orders-from-the-half-open-cells)

For any $`b\lt n`$ take $`N=\max(n,\lceil25b/24\rceil)`$ and use the fractions from the $`N`$-order certificate at both orders. With the signed diagonal labels fixed, a depth $`s=n-|i|`$ increases to $`s+N-n`$. This common addition preserves the equal-difference and equal-sum tests, the pairings, and every gap. The minimum in each kernel numerator increases or stays fixed: its depth arguments increase and its complementary arguments $`|i|`$ are unchanged. For any of the four denominator factors the ratio of the larger-order square root to the smaller-order one is at most $`\sqrt{(N-b)/(n-b)}`$. Each entry at order $`n`$ is thus bounded by $`((N-b)/(n-b))^2`$ times the corresponding entry at order $`N`$, for the mixed block and the absolute pure cross blocks. Nonnegative matrix comparison on the same labels yields

```math
\gamma_{n,b}\le
\left(\frac{N-b}{n-b}\right)^2(1+600/N)\frac{199}{200}
\qquad(N\ge300000).
```

The central normalized shift is $`I/\sqrt n`$ and has zero commutator, so its wedges add a separate scalar metric block. Taking $`b/n\to r\ge24/25,\ r\lt 1`$, gives

```math
\gamma(r)\le\frac{199}{200}\left(\frac{r}{24(1-r)}\right)^2 .
```

The right-hand side is strictly below one for $`r\lt 24/(24+\sqrt{199/200})`$ in this range. Taking a supremum gives the non-strict algebraic endpoint in the enclosure. At $`r=0.960096`$ the bound is $`19903980199/19904115200\lt 1`$.

## The finite upper certificate

Set $`\Omega=2^{8192},\ H=2^{25}\Omega,\ \varepsilon=2^{-H}`$. On each sign use a polynomial of degree less than $`128\Omega H`$ on the depth interval $`[\varepsilon,H]`$. Positivity of an SOS Gram at coefficient one would force positivity on a test of 128 projected exponentials. The rational fixed part of the test has value between $`-16265`$ and $`-16264`$ on an integer vector of one-norm 131648. The finite projection and half-disk continuation allow an error of at most $`2^{-27}\,131648^2`$. The resulting value is strictly negative. Hence $`\gamma(1-2^{-H}/(2H))\gt 1`$. [Fixed corner kernel](selection-explicit-corner.md) · [Exact node sum](../../code/verify_toeplitz_corner_nodes.py)

## A terminating interval search

Strict certificates on either side of multiplier one yield a terminating search for rational endpoints $`p\lt a_-\le a_+\lt q`$ with $`q-p\lt 0.00799`$. Here $`a_+`$ is the right endpoint of the unit level. The proof guarantees termination, and an actual pair of endpoints at this tolerance remains to be computed. The step-profile verifier computes the Gram matrices and tests finite rational duals used on the upper side. [Search theorem](threshold-bracketing.md) · [Rational step profiles](step-fem.md) · [Exact verifier](../../code/step_fem_certificate.py)

## Finite-order trimming at the left endpoint

Assume $`a_-\lt a_+`$ and fix $`0\lt \epsilon\lt 1`$. Then eventually $`b_{\rm SOS}(n)\lt \lfloor a_-n+n^\epsilon\rfloor`$. The discarded sampling nodes have distance greater than $`n^{\epsilon-1}`$ from the old band. Schwartz decay makes the coefficient map error $`O_M(n(1+n^\epsilon)^{-M})=o(n^{-2})`$ for $`M\gt 3/\epsilon`$. Exterior squaring and trace normalization preserve this error order, leaving the positive sampling bias intact. [Trimming proof](../toeplitz-sos-threshold-selection.md#finite-sign-and-selection-of-the-left-endpoint)

The exact value of the limit, the length of the unit level, and the finite-order sign at the endpoint remain open.
