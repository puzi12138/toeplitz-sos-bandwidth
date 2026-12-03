# Bandwidth doubling and finite tests for a Toeplitz SOS plateau

**English** · [简体中文](README.zh-CN.md) · [Repository overview](../../README.md)

Let $`s_n`$ be the largest half-bandwidth at which the real order-$`n`$ Toeplitz Böttcher–Wenzel form is a sum of squares. The limit $`s_n/n\to a_-`$ is known. Write $`[a_-,a_+]=\{a:\gamma(a)=1\}`$ for the unit level of the continuous multiplier. Its length and the exact numerical value of the limit remain open. [Proof of convergence](../toeplitz-sos-threshold-selection.md)

## What a positive-length plateau would force

If $`a_-\lt a_+`$, there are constants $`\rho,\kappa,C\gt0`$ such that, for every sufficiently large $`n`$, a trace-one dual of rank at most $`Cn^{2/3}`$ has energy at least $`1+\kappa/n^2`$ at half-bandwidth $`\lfloor a_-n-\rho n^{5/7}\rfloor`$. The proof removes two explicit singular profiles at the central diagonal. The remaining Fourier tail has norm of order at most $`N^{-3}`$ and the row norm at distance $`h`$ inside the band is $`O(h^3)`$. The sampler preserves both profiles. [Endpoint estimate](cubic-contact.md) · [Rank and sampling proof](two-cusp-rank.md)

Along every fixed ray $`n=2^jm`$, a positive-length plateau would therefore require

```math
\limsup_{j\to\infty}\frac{s_{2n}-2s_n}{n^{5/7}}
\ \ge\ (2-2^{5/7})\rho .
```

A one-sided $`O(n^{2/3})`$ upper bound on one entire ray would exclude a plateau. The size of the actual increment remains open.

## What can be certified at a finite order

At the first failing half-bandwidth $`b=s_n+1`$, some exact optimizing duals lose a fixed fraction of their energy under ordinary linear interpolation. For an optimizer made invariant under alternating modulation, the normalized energy at order $`2n`$ tends to $`9/10`$; the supremum over all integer refinement factors at least two tends to $`166/175`$. Other witnesses can be chosen at the finer order. [Ordinary interpolation](first-failure.md)

Interpolating the even and odd nodes separately preserves both limiting coefficient profiles. For $`b+2\lt n`$, the excess of energy over trace for the same witness at the four orders $`2n,4n,8n,16n`$ determines its continuous intercept exactly. A nonnegative intercept proves $`a_+\lt(b+2)/n`$. One can also test the two pure-channel energies separately. If either reaches its own positive trace, the same strict endpoint bound follows. At $`b=s_n+1`$, successes along an unbounded sequence of orders would prove $`a_-=a_+`$. The sign on such a sequence is unknown. [Four-order identity](parity-interpolation.md) · [Separate channel tests and sharp uniform trace correction](parity-margin.md)

The signed endpoint average for step functions uses just two orders. For ordinary nodal splines the excess is a polynomial of degree at most three in the inverse squared refinement factor. [Exact step and spline formulas](step-certificate.md)

Run `python code/verify_toeplitz_refinement.py` from the repository root with Python and NumPy. The program forms the original integer Toeplitz matrices, computes the commutator and metric Grams with exact arithmetic, and compares their entries at refinement factors omitted from the interpolation. [Verification program](../../code/verify_toeplitz_refinement.py)
