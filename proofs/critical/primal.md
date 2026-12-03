# Compact four-form corrections at the Toeplitz bandwidth threshold

**English** · [简体中文](primal.zh-CN.md) · [Critical bandwidth results](README.md) · [Rank rigidity of optimizers](../plateau/rank.md)

Let $`V_a=L^2((-a,a);\mathbb R)`$ for $`0\lt a\lt 1`$ and let $`X_a=\Lambda^2V_a`$ carry the Hilbert exterior norm. The positive bounded natural Gram $`C_a`$ represents half the squared Toeplitz commutator on simple wedges. The least continuous SOS multiplier $`\gamma(a)`$ is the supremum of $`\mathrm{tr}(C_aB)`$ over trace-one positive Plücker duals. These are the trace-class operators annihilating every bounded quadratic relation that vanishes on simple wedges. Equivalently, $`\gamma(a)`$ is the least multiplier giving an SOS on every finite-dimensional coefficient subspace. The unit level is the interval $`[a_-,a_+]`$, and the actual finite-order SOS bandwidth divided by the order converges to $`a_-`$. [Bandwidth endpoints](../toeplitz-sos-threshold-selection.md)

A bounded self-adjoint operator $`R`$ on $`X_a`$ is a **four-form correction** if $`\langle R(x\wedge y),u\wedge v\rangle`$ is alternating in all four vectors. Its quadratic value on every simple wedge is zero. Write $`\mathcal K_4`$ for the compact four-form corrections and $`\mathcal F_4`$ for those supported on a finite-dimensional coefficient subspace. Write $`s(M),s_{\rm ess}(M)`$ for the upper edges of the spectrum and the essential spectrum of a bounded self-adjoint operator. Define

```math
u_{\ast} =\max\{4(1-\sqrt{3/5}),\log(5/2),3/4\}\lt 1 .
```

**Theorem.** Each $`0\lt a\lt 1`$ has a bounded representative $`D_a`$ of the commutator polynomial satisfying $`s_{\rm ess}(D_a)\le u_{\ast}`$. Choose $`D_a`$ once by (2) below. If $`\gamma(a)\ge u_{\ast}`$, then

**(1)**

```math
\gamma(a)=\inf_{R\in\mathcal K_4}s(D_a+R) =\inf_{R\in\mathcal F_4}s(D_a+R).
```

Every multiplier strictly greater than $`\gamma(a)`$ in this range therefore has a bounded positive Gram on the whole Hilbert wedge. If $`a\lt b\lt 1`$ and $`\gamma(a)=\gamma(b)=1`$, the infimum (1) is unattained at $`a`$. Along every minimizing sequence $`R_j`$ at $`a`$, the number of positive eigenvalues of $`R_j`$ greater than any fixed $`0\lt h\lt 1-u_{\ast}`$ tends to infinity. In particular, finding at $`a_-`$ one minimizing sequence with uniformly bounded count at one such $`h`$ would prove $`a_-=a_+`$.

## Construction of the fixed representative

On complex coefficient profiles regarded as a real Hilbert space, the explicit Plücker transfer gives a bounded representative $`C'_{\mathbb C,A}`$ of the natural commutator polynomial with $`C'_{\mathbb C,A}/2\le u_{\ast} I`$ for every $`A\lt 1`$. Use the depth ratio $`5/3`$ in that construction, and write $`H_A=C'_{\mathbb C,A}-C_{\mathbb C,A}`$ for the difference from the natural complex Gram. This four-form is compatible with zero extension between nested bands. The transfer integrates the same depth kernel over the same ratio cut and permutes the same variables after restriction. The argument uses the bounded operator supplied by the transfer. [Complex transfer and Fourier window comparison](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-dual-compactness.md)

Fix $`a\lt A\lt 1`$, a coefficient circle of length $`L\gt 4A`$ and a real smooth $`0\le\zeta_{\ast}\le1`$ supported in $`(-A,A)`$ and equal to one near $`[-a,a]`$. Let $`\iota_a`$ extend functions by zero to the circle and let $`P_+`$ select the strictly positive Fourier frequencies. With real exterior squares set

**(2)**

```math
E_{\ast}=\sqrt2\,\zeta_{\ast}P_+\iota_a,\qquad R_{\ast}=\Lambda^2_{\mathbb R}E_{\ast},\qquad D_a=C_a+\tfrac12 R_{\ast}^{\ast}H_A R_{\ast} .
```

The target of $`E_{\ast}`$ is the realification of the complex coefficient band. Exterior pushforward takes simple wedges to simple wedges, so $`D_a`$ represents the same polynomial as $`C_a`$.

We first verify the compactness property of $`H_A`$ needed here. Each summand of its finite sign and real-color decomposition is a bounded scalar kernel on a hyperplane $`\pm s\pm t\pm u\pm v=c_0`$. Indeed, the natural depth kernel lives on a fixed-difference relation, and the transfer restricts this kernel and permutes its four indices. Conversion from depth to signed physical coordinates is affine within each sign. All normalizing depths are at least $`1-A`$. Contract any one variable against a fixed $`h\in L^2`$. The remaining three-variable kernel is a bounded function times $`h`$ evaluated at an affine expression with slopes $`\pm1`$. Its squared integral over the bounded domain is at most a constant times $`\|h\|_2^2`$ by integrating one variable first. This gives a Hilbert–Schmidt operator between the other single slot and the opposite pair of slots. Finite color sums and wedge antisymmetrization preserve compactness. In a four-slot pullback, putting a finite-rank coefficient change in one slot produces a finite sum of compositions of these compact operators with bounded maps. Norm approximation extends the conclusion to a compact coefficient change in one slot, with the other three maps merely bounded.

For $`a\lt a'\lt A`$, choose a smooth cutoff $`\zeta`$ supported in $`(-a',a')`$ and equal to one near $`[-a,a]`$. The two Fourier maps are $`R_{\nu,N}=\Lambda^2_{\mathbb R}E_{\nu,N}`$. The low map $`E_{0,N}`$ has finite rank. The high map is $`E_{1,N}=\sqrt2\,\zeta P_+L_{1,N}\iota_a`$, where the high-frequency multiplier $`L_{1,N}`$ equals the identity outside a finite set of frequencies. In particular $`E_{1,N}-E_{\ast}`$ is compact. The frequency change is finite rank. For the spatial change put $`d=\zeta-\zeta_{\ast}`$, which vanishes on the old band, so $`dP_+\iota_a=[d,P_+]\iota_a`$. The commutator for each Fourier monomial has finite rank. Uniform approximation by trigonometric polynomials gives compactness for continuous $`d`$. Realification preserves compactness. Expanding the difference of the four-slot pullbacks now gives

**(3)**

```math
R_{1,N}^{\ast}H_A R_{1,N}-R_{\ast}^{\ast}H_A R_{\ast}\in\mathcal K_4 .
```

The real/complex comparison supplies the exact residual $`J_N`$ in

**(4)**

```math
C_a=R_{0,N}^{\ast}C_{a'}R_{0,N}+\tfrac12 R_{1,N}^{\ast}C_{\mathbb C,a'}R_{1,N}+J_N, \qquad \|J_N\|\le e_N\longrightarrow0, \qquad \sum_{\nu=0}^1 R_{\nu,N}^{\ast}R_{\nu,N}\le I .
```

Here $`a'`$ and $`\zeta`$ stay fixed while $`N\to\infty`$. On the finite coefficient image of $`E_{0,N}`$, take a representative $`C'_{0,N}\le\gamma(a')I`$ of the natural polynomial, which exists by closedness of the finite SOS cone for this polynomial. Replace the low Gram in (4) by $`C'_{0,N}`$ and the high Gram by the restriction of $`C'_{\mathbb C,A}`$. Retain $`J_N`$ exactly. By (3) and the finite rank of the low correction, the resulting operator $`M_N`$ belongs to $`D_a+\mathcal K_4`$. The trace budget in (4) gives

**(5)**

```math
s(M_N)\le\max\{\gamma(a'),u_{\ast}\}+e_N,\qquad s_{\rm ess}(M_N)\le u_{\ast}+e_N .
```

For the second inequality discard the finite-rank low term and use $`R_{1,N}^{\ast}R_{1,N}\le I`$. Compact perturbations preserve the upper essential edge, by its variational formula as the infimum of the spectral upper edges on finite-codimensional orthogonal complements. Letting $`N\to\infty`$ proves $`s_{\rm ess}(D_a)\le u_{\ast}`$. In the first inequality take $`N\to\infty`$ and then $`a'\downarrow a`$. Continuity of $`\gamma`$ gives the upper bound in (1). Every correction annihilates feasible duals, which gives the opposite bound. If $`P_n=\Lambda^2P_{U_n}`$ for any increasing dense coefficient exhaustion, then $`P_n\to I`$ strongly and $`P_nRP_n\to R`$ in norm for compact $`R`$. Each $`P_nRP_n`$ is a finite-coefficient four-form. This proves the second equality in (1).

## What a positive-length unit level forces

Suppose $`\gamma(a)=\gamma(b)=1`$ with $`0\lt a\lt b\lt 1`$. Trace compactness gives a trace-one optimizer $`B`$ at $`a`$. The rank-rigidity theorem shows that every such $`B`$ has infinite rank. If $`s(D_a+R)=1`$ for a compact correction, the positive operator $`I-D_a-R`$ has trace pairing zero with $`B`$. Its kernel must contain the support of $`B`$. The kernel is finite dimensional since $`s_{\rm ess}(D_a+R)\le u_{\ast}\lt 1`$. This contradiction proves nonattainment, including when $`a=a_-`$ on a nondegenerate unit level. [Trace compactness](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-dual-compactness.md) · [Rank rigidity](../plateau/rank.md)

Let $`R\in\mathcal K_4`$ satisfy $`s(D_a+R)\le1+\varepsilon`$. Fix $`0\lt t\lt 1-u_{\ast}`$ and let $`P=\mathbf1_{(1-t,\infty)}(D_a+R)`$. This spectral projection has finite rank. Write $`\beta_1\ge\beta_2\ge\cdots`$ for the eigenvalues of a fixed optimizer $`B`$, with multiplicity. If $`\mathrm{rank}P\le r`$, positivity and the spectral theorem give

**(6)**

```math
\varepsilon=\mathrm{tr}(((1+\varepsilon)I-D_a-R)B) \ge(t+\varepsilon)\mathrm{tr}((I-P)B) \ge(t+\varepsilon)\sum_{j\gt r}\beta_j .
```

For the last inequality, $`r`$ units of diagonal weight of a projection can capture at most the sum of the $`r`$ largest eigenvalues. The tail on the right is positive for each fixed $`r`$. Along every minimizing sequence the number of eigenvalues of $`D_a+R_j`$ above $`1-t`$ thus tends to infinity.

Now fix $`0\lt h\lt 1-u_{\ast}`$ and take $`t\gt 0`$ so $`1-t-h\gt u_{\ast}`$. The number of eigenvalues of $`D_a+R_j`$ above $`1-t`$ is bounded by the number for $`D_a`$ above $`1-t-h`$ plus the number for $`R_j`$ above $`h`$. On the intersection of the two complementary spectral subspaces the sum has quadratic form at most $`1-t`$. The first count is fixed and finite, proving divergence of the second. A uniform Schatten $`p`$ bound on the positive parts $`(R_j)_+`$ for any fixed $`1\le p\lt \infty`$ would bound this second count by $`h^{-p}\|(R_j)_+\|_{S_p}^p`$ and would therefore exclude a plateau. This criterion allows the negative parts of the corrections to have unbounded norms.

The Fourier construction gives a finite count for each separate correction. Uniform control along one minimizing sequence at the actual endpoint, or attainment of (1) there, remains open. The certified numerical interval still applies, and the length of the unit level remains undetermined.
