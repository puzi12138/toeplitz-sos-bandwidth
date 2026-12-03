# Translating an optimal Hankel corner witness to a finite Toeplitz band

**English** · [简体中文](README.zh-CN.md) · [Finite Laguerre seed](seed.md) · [Rational witness](rational.md) · [Worst-case window length](window.md) · [Exact arithmetic check](verify.py)

Let $`b_{\mathrm{SOS}}(n)`$ be the largest half-bandwidth for which the Böttcher–Wenzel polynomial on pairs of real Toeplitz matrices of order $`n`$ is a sum of squares in their diagonal coefficients. At bandwidth ratio $`a`$, write $`\gamma(a)`$ for the least multiplier of the squared exterior norm that makes the continuous deficit a sum of squares on every finite-dimensional coefficient space. The commutator energy is half its squared Frobenius norm. The unit level is $`[a_-,a_+]=\{a:\gamma(a)=1\}`$, and $`b_{\mathrm{SOS}}(n)/n\to a_-`$. [Bandwidth limit](../toeplitz-sos-threshold-selection.md)

**Theorem.** With $`d=2^{-2^{321}}`$ and $`U=1-2^{-(2^{320}+1300)}`$,

```math
0.99218841\lt a_-\le a_+\lt U,\qquad \gamma(U)\gt 1+d/6.
```

For all sufficiently large $`n`$, the original polynomial at half-bandwidth $`\lfloor Un\rfloor`$ is therefore non-SOS. The certified lower bound on $`a_-`$ comes from a finite Gram correction. The previous strict upper bound was $`1-2^{-(2^{326}+335)}`$. The present estimate increases the certified distance from one, which remains extremely small. [Certified lower endpoint](../rational-bracket/README.md) · [Previous corner bound](../rational-bracket/corner-taylor.md)

The finite corner uses $`m=2^{644}`$ Hankel antidiagonals on each sign. The 52-coefficient test proves that its least multiplier exceeds $`1+d`$. Translating a dual attaining that multiplier gives the displayed $`d/6`$ excess in the band. A finite rational recurrence also specifies a particular trace-one seed with energy greater than $`1+2d/3`$. After centering and clipping this witness, the conservative guaranteed excess at $`U`$ is $`d/12`$. The recurrence defines the $`N`$-by-$`N`$ seed matrix, $`N=\binom{2m}{2}`$. The accompanying program evaluates the 52 integer weights and the transfer constants. The full seed matrix has not been tabulated. [Finite seed proof](seed.md) · [Rational construction and verification conditions](rational.md)

## Exact gain and loss under a common translation

Use raw depth profiles in $`\mathcal{H}=L^2((0,\infty),t\,dt)`$ on each of the two sign copies. The finite discrete Hankel corner with its first $`m`$ antidiagonals is isometric to the profile space

```math
V_m=e^{-t/2}\mathcal{P}_{m-1}(t),\qquad
f_j(t)=e^{-t/2}L_j^{(1)}(t)/\sqrt{j+1},\quad 0\le j\lt m .
```

Here $`\mathcal{P}_{m-1}`$ denotes the real polynomials of degree less than $`m`$. The displayed basis is orthonormal in $`\mathcal{H}`$. In the physical Laguerre basis the Hankel kernel $`f_j(u+v)`$ acts as the normalized $`j`$th antidiagonal, with the remaining entries zero. This preserves products, inner products and the commutator energy on both copies. [Laguerre identity](../full-width/README.md)

Let $`\lambda`$ be the exact multiplier of this finite seed, and let $`B`$ be a positive trace-one dual attaining it and annihilating the Plücker relations. Such a dual exists by finite-dimensional compactness and Gram duality. Its natural energy $`E`$ equals $`\lambda`$. On both copies translate each raw profile to $`f(t-c)\mathbf{1}_{t\ge c}`$, $`c\ge0`$, and push $`B`$ through the exterior square of this map. Let $`T_c,E_c`$ be the new trace and energy. There are constants $`L,J,R\ge0`$ depending on $`B`$ such that

```math
T_c=1+cL+c^2J,\qquad E_c=\lambda+cR,\qquad R=\lambda L .
```

In particular,

**(1)**

```math
E_c-T_c=(\lambda-1)(1+cL)-c^2J,\qquad 0\lt J\le m^2.
```

For the trace calculation let $`D_{ij}=\int_0^\infty f_i(t)f_j(t)\,dt`$. The translated one-slot metric is $`I+cD`$ on each sign copy. In the antisymmetric tensor realization $`L`$ and $`J`$ are the pairings with $`D\otimes I+I\otimes D`$ and $`D\otimes D`$, where $`D`$ acts separately on each copy. The identity $`L_j^{(1)}=\sum_{i=0}^j L_i`$ and ordinary Laguerre orthogonality give $`D_{jj}=1`$, hence $`0\lt D\preceq mI`$ on each copy.

For the energy calculation factor $`B`$ into real columns and let $`\xi(x,y)`$ be a column's mixed component in raw coordinates, with positive sign first. On a positive lag $`g`$ its contribution integrates the kernel $`\min(x,y)`$ against $`\xi(x,x+g)\xi(y,y+g)\,dx\,dy\,dg`$. The negative lag uses the transposed component. Translation leaves the lag unchanged and replaces the minimum by $`\min(x,y)+c`$. Thus $`R`$ is the sum of the integrals over $`g\gt 0`$ of the two squared line integrals for each column.

To get the last identity, compare the zero-filled translation with the uncut map $`A_c f(t)=f(t-c)`$ for $`t\gt 0`$, evaluating the exponential polynomial by its analytic extension. For every real $`c`$ this map acts in $`V_m`$. Its pushed dual is feasible, hence its energy minus $`\lambda`$ times its trace has a differentiable maximum zero at $`c=0`$. For $`c\downarrow0`$ its one-slot metric differs from the zero-filled metric by $`O(c^2)`$ since the strip $`0\lt t\lt c`$ carries weight $`t`$. In the energy, the changed terms have $`x\lt c`$ or $`y\lt c`$ in the lag integral, and the minimum is bounded respectively by $`x`$ or $`y`$. On bounded $`c`$ intervals the exponential polynomial factors admit an integrable polynomial-times-exponential majorant in the other depths and the lag. Integration gives $`O(c^2)`$ for this difference as well, for each of the finitely many columns. Comparing right derivatives proves $`R=\lambda L`$. This argument also works on finite-dimensional spaces of decaying exponential polynomials invariant under analytic translations.

There is a finite construction of a stationary witness starting with any trace-one feasible $`B_0`$ of positive energy. Maximize the energy-to-trace ratio along its analytic translation orbit. In a polynomial basis the common exponential scalar cancels in the ratio, leaving a rational function of the real translation parameter. The denominator is positive, since each finite translation is invertible. The normalized pushforwards have the same limit at both infinities. The unnormalized pushforward, after removing the scalar, is a positive matrix polynomial whose leading coefficient has positive trace. Translation by any fixed amount fixes that normalized limit by the group law. Hence the maximum on the compactified orbit occurs either at an ordinary stationary point or at a fixed point at infinity. In both cases the preceding differentiation gives $`R=\lambda L`$ with $`\lambda`$ the attained orbit ratio, at least the starting energy. For algebraic input the finite candidate values of the parameter follow from a polynomial derivative, with the constant-ratio case already stationary. Thus a single certified dual can be centered on its own orbit.

## Keeping the witness in a compact depth interval

Suppose $`m\ge2`$ and $`\lambda\ge1+d`$ with $`0\lt d\le1`$. Choose

```math
H=12m+96+12\lceil\log_2(1/d)\rceil,\qquad c=\sqrt d/(2m),\qquad
r=1-\frac{c}{2(H+c)} .
```

Then $`\gamma(r)\ge1+d/6`$. If the seed inequality is strict, so is the last inequality.

Formula (1) gives $`E_c-T_c\ge3d/4`$. The upper cutoff has a separate exponential estimate. The generating function of $`L_j^{(1)}`$ on the circle $`|w|=1/2`$ gives $`|e^{-t/2}L_j^{(1)}(t)|\le4\cdot2^j e^{-t/6}`$. Indeed $`\Re(w/(1-w))\ge-1/3`$. Put $`F=(f_0,\ldots,f_{m-1})`$. Then

```math
\int_H^\infty t\|F(t)\|^2\,dt
\le16\cdot4^m(3H+9)e^{-H/3}\le16\cdot4^m e^{-H/6}
\le d^2/4096 .
```

The middle bound holds for $`H\ge48`$ by the value and derivative of $`e^{H/6}`$ at 48. The last uses $`e\gt 2`$ and the specified $`H`$.

Write $`U_c`$ for the translated coefficient map and $`P`$ for the cutoff at $`H+c`$. Then $`\|U_c\|^2\le1+cm\le3/2`$ and $`\|(I-P)U_c\|^2\le(1+c/H)d^2/4096`$, with $`1+c/H\le4/3`$. For an original unit exterior vector $`z`$, put $`w=(\Lambda^2 U_c)z`$. The inequality $`I-P\otimes P\preceq (I-P)\otimes I+I\otimes(I-P)`$ gives

```math
\|w\|\le3/2,\qquad \|w-(\Lambda^2P)w\|\le 2d/64 .
```

The natural Gram is positive and has norm at most four by the Schur bound on each lag. Its energy loss under the last cutoff is therefore at most $`8(3/2)(2d/64)=3d/8`$ for a unit input. By summing the columns of $`B`$ the same bound holds for the trace-one input. The trace only decreases in this last cutoff. The final energy exceeds its trace by at least $`3d/8`$, and the final trace is positive and at most $`9/4`$. After normalization the excess is at least $`d/6`$. Dilate the raw interval $`[c,H+c]`$ to $`[c/(2(H+c)),1/2]`$ on both sign copies. The dilation $`f(t)\mapsto 2(H+c)f(2(H+c)t)`$ is unitary on the raw depth space and conjugates the Hankel operators by a physical unitary dilation. With both sign copies now supported at depths at most $`1/2`$, their Toeplitz corner blocks are disjoint. This preserves both the metric and the commutator. This proves the claimed fixed-band bound.

For the quantitative seed proved in the companion note, $`m=2^{644}`$ and $`d=2^{-2^{321}}`$. It gives $`H+c\lt 16m`$ and

```math
1-r\gt \frac{\sqrt d}{64m^2}=2^{-(2^{320}+1294)}.
```

Thus the ratio $`1-2^{-(2^{320}+1300)}`$ in the theorem is strictly larger than $`r`$. Monotonicity preserves the certified excess there. Continuity implies the strict upper bound on $`a_+`$. The 52-entry test supplies the finite integer sign calculation. The verifier also checks the powers of two used in the analytic error bounds. [Combined arithmetic check](verify.py) · [Original integer certificate](../../code/rational-bracket/verify_corner_jet.py)

## Which excess suffices

For a target distance $`h`$ from one, the common log-window estimate gives $`\gamma(1-h)\gt 1`$ whenever a full-width trace-one witness has excess $`d\gt C_{\ast}/\log^2(1/(2h))`$, where $`C_{\ast}=512\pi^2/(64-\sqrt{15})`$. At the previous explicit upper endpoint the right side is strictly between $`2^{-645}`$ and $`2^{-644}`$. Indeed, $`84\lt C_{\ast}\lt 85`$ and $`0.69\lt \log 2\lt 0.70`$. Thus $`d\ge2^{-644}`$ suffices to improve that bound by continuity. The smaller excess of the finite seed comes with a specified dimension and profile space. Its translation test pays the quadratic cost $`c^2J`$ of (1) and the controlled upper tail. [Full-width localization](../full-width/README.md)

For a uniform transfer on **all** seed tests which preserves the two sign copies, the quadratic power has an obstruction. The first discrete antidiagonal on the two copies gives a unit simple wedge with trace and energy both one. Its image under such a coefficient map is an opposite-sign product. On continuous depths $`[c,H']`$, $`0\lt c\lt H'`$, the energy of each such product is at most $`1-(c/H')^2`$ times its trace. Indeed the Plücker transfer on a product leaves only the fixed-sum mixed kernel. A row with depths $`p,s-p`$ omits the two disjoint end intervals of length $`c`$, of total raw mass $`c^2`$. Schur's inequality bounds the row ratio by $`1-c^2/[p(s-p)]\le1-(c/H')^2`$. The same bound survives positive averaging of the images. Consequently an energy comparison with total trace budget one on every input must lose at least $`(c/H')^2`$ on this test. This obstruction concerns uniform sign-preserving transfers. The exact value of $`a_-`$ and the length of its unit level remain open.

A common-window estimate that uses only the excess has a sharp worst-case length scale. For every sufficiently small $`d\gt 0`$, some trace-one finite-profile witness of excess $`d`$ loses its positive excess under every common bounded real log-depth window of length at most $`\sqrt{\alpha/d}`$, for a fixed $`\alpha\gt 0`$. The quadratic translation formula above uses the additional structure of the Laguerre profiles. [Worst-case common window length](window.md)

## Reproducing the integer checks

With Python 3, run the two commands below from the repository root. The first checks the margin and both placement estimates by exact arithmetic. The second also verifies that the fixed Taylor matrices of orders 1 through 51 are positive definite and the order-52 matrix is indefinite.

```sh
python proofs/corner-transfer/verify.py
python code/rational-bracket/verify_corner_jet.py
```
