# A rational trace-one witness and its placement in a Toeplitz band

**English** · [简体中文](rational.zh-CN.md) · [Translation theorem](README.md) · [Finite Laguerre seed](seed.md) · [Exact arithmetic check](verify.py)

## The certificate

Take the first $`m`$ Hankel antidiagonals on each of the two real sign copies. The metric in raw antidiagonal coordinates assigns weight $`w_i=j`$ to the label of depth $`j`$ on either copy. The coefficient common to the original Toeplitz SOS question is one when the commutator energy is half its squared Frobenius norm. Let $`\lambda_{\ast}`$ be the least SOS multiplier of the squared exterior norm on this finite corner. For

```math
m=2^{644},\qquad d=2^{-2^{321}},
```

the normalized Laguerre argument gives $`\lambda_{\ast}\gt 1+d`$. It follows that the full continuous Toeplitz multiplier exceeds $`1+d`$. The limit $`a_-`$ of the maximal SOS bandwidth ratios and the right endpoint $`a_+`$ of the unit level satisfy

```math
0.99218841\lt a_-\le a_+\lt 1-2^{-(2^{320}+1300)}.
```

The previous right bound was $`1-2^{-(2^{326}+335)}`$. The distance from one is still extremely small. The new bound uses the profile space of the witness as well as the size of its excess. Applying only the general log-window estimate to this excess would give a weaker right bound. [Normalized finite seed](seed.md) · [Translation to a finite band](README.md) · [General full-width estimate](../full-width/README.md)

The construction below specifies a particular rational finite witness by a finite arithmetic recurrence. At any $`m\ge2`$ and rational $`0\lt d\le1`$ for which $`\lambda_{\ast}\gt 1+d`$, it produces a positive semidefinite matrix $`B`$ satisfying every Plücker equation and

```math
\mathrm{tr}(DB)=1,\qquad
\mathrm{tr}(GB)\gt 1+2d/3,\qquad
bB\in\mathbb{Z}^{N\times N},\quad b\in\mathbb{Z},\quad 1\le b\le73m^6/d .
```

Here $`N=\binom{2m}{2}`$, $`D`$ is the diagonal matrix with entries $`w_iw_j`$ on $`i\lt j`$ and $`G`$ is the natural commutator Gram in these coordinates. In particular each entry of $`bB`$ has absolute value at most $`b`$. One can apply the translation estimate to this witness after solving a single univariate critical-point problem. The recurrence specifies every entry of the seed matrix. For the displayed parameters the executable calculation evaluates the 52-coefficient sign and the transfer constants. The full matrix has not been tabulated. [Exact arithmetic checks](verify.py)

## A rational approximation to the optimal dual

Let $`N=\binom{2m}{2}`$, $`W=D^{1/2}`$ and $`C=W^{-1}GW^{-1}`$. In raw coordinates orient a mixed wedge with the positive label first. The entries of $`G`$ vanish outside the mixed block. Between mixed pairs $`(p,q),(r,t)`$ of equal signed depth difference the entry is $`\min(p,q,r,t)`$, and it is zero at unequal differences. Distinct lag fibers are orthogonal. The normalized operator is positive and $`\|C\|\le4`$ by the Schur weight $`p^{-1/2}`$ in the smaller depth on each lag. The dual variational formula maximizes $`\mathrm{tr}(CS)`$ over $`S\succeq0`$ of trace one annihilating all exterior Gram relations. The finite Gram cone is closed since each diagonal of a positive Gram is fixed by a polynomial coefficient. [Kernel and dual formula](../full-width/README.md)

In real symmetric $`N`$ by $`N`$ matrices let $`P`$ be the Hilbert–Schmidt orthogonal projection onto the span of the Plücker relations. For each four distinct labels in increasing order the three coordinates on disjoint pairs have signed relation $`(1,-1,1)`$, with the corresponding transposed entries. Distinct quadruples use disjoint entries. On that triple $`P`$ is the projection onto the indicated vector, and $`P`$ is zero on the remaining coordinates. These relations exhaust the kernel in degree two. Monomials on pairs sharing a label have independent images. In each multidegree on four distinct labels the three monomials have two independent images by direct expansion. Thus $`PS=0`$ enforces every relation. In particular $`\mathrm{tr}(PX)=0`$.

Define the following rational parameters and start at $`A_1=0`$.

```math
R=4N,\quad q=\lceil64N/d\rceil,\quad T=q^2,\quad \eta=R/q,\quad
k=\lceil16N(9+2Rq)/d\rceil .
```

For $`t=1,\ldots,T`$ form

```math
H_t=(5+Rq)I+C-A_t,\qquad S_t=H_t^k/\mathrm{tr}(H_t^k),
\qquad g_t=PS_t,\qquad A_{t+1}=A_t+\eta g_t .
```

Each $`S_t`$ is positive of trace one. Indeed $`\|g_t\|_F\le1`$ implies by induction $`\|A_t\|\le\eta T=Rq`$, giving $`I\preceq H_t\preceq(9+2Rq)I`$. If $`H`$ is positive with largest eigenvalue $`h`$, then

```math
h-\frac{\mathrm{tr}(H^{k+1})}{\mathrm{tr}(H^k)}
\le Nh\max_{0\le x\le1}(1-x)x^k\le \frac{Nh}{k+1}.
```

This follows by dividing all eigenvalues by $`h`$ and keeping the largest term in the denominator. Since $`A_t`$ pairs to zero with each feasible dual, $`\lambda_{\max}(C-A_t)\ge\lambda_{\ast}`$. It follows that $`\langle C,S_t\rangle\ge\lambda_{\ast}-d/16+\langle A_t,g_t\rangle`$, with the Hilbert–Schmidt pairing.

Set $`\bar S=T^{-1}\sum_t S_t`$, $`r^2=\|P\bar S\|_F^2`$ and $`\rho=(qr^2+1/q)/2`$. The arithmetic-geometric mean inequality gives $`\rho\ge r`$. Telescoping the squared Frobenius norms of $`A_t`$ gives

```math
\frac1T\sum_t\langle A_t,g_t\rangle
=\frac{\eta T}{2}r^2-\frac{\eta}{2T}\sum_t\|g_t\|_F^2
\ge R\rho-R/q .
```

Consequently $`Z=(\bar S-P\bar S+\rho I)/(1+N\rho)`$ is feasible and has trace one. Its numerator dominates $`\bar S`$ in positive semidefinite order. Since $`C\succeq0`$, $`R\ge N\lambda_{\ast}`$ and $`R/q\le d/16`$, its objective is at least $`\lambda_{\ast}-d/8`$.

All computations through this point can be made over the rationals. Store $`X=W^{-1}\widehat X W^{-1}`$ as $`\widehat X`$. Then matrix multiplication inserts the rational diagonal $`D^{-1}`$ between stored arrays, and trace uses that same diagonal. The stored identity and objective are $`D,G`$. The three entries affected by each Plücker projection have the same product of four square-root weights, so the stored projection uses the same rational triple operation. In particular $`r^2`$ is rational. The raw dual is $`B_0=W^{-1}ZW^{-1}=D^{-1}\widehat ZD^{-1}`$.

## A denominator bound and direct verification

Let $`Q=\lceil16N\mathrm{tr}(D)/d\rceil`$. Round the independent entries of $`B_0`$ to the nearest multiple of $`1/Q`$, breaking ties toward the smaller integer after scaling. For each four-label triple round its first and third entries and impose the relation on its second entry. Use symmetry for all transposed entries. The result $`V`$ has entrywise error at most $`1/Q`$ and operator-norm error at most $`N/Q`$. Hence

```math
B_0\preceq H:=V+(N/Q)I\preceq B_0+(2N/Q)I .
```

The matrix $`H`$ annihilates all relations. Its weighted trace $`\mathrm{tr}(DH)`$ lies between one and $`1+d/8`$, and $`G\succeq0`$ implies that its energy is at least the energy of $`B_0`$. Normalize it by $`\mathrm{tr}(DH)`$. The resulting objective exceeds $`(1+7d/8)/(1+d/8)\ge1+2d/3`$. The common denominator $`b=Q\mathrm{tr}(DH)`$ is a positive integer at most $`Q+2N\mathrm{tr}(D)\le73m^6/d`$, using $`N\le2m^2`$ and $`\mathrm{tr}(D)\le Nm^2`$.

A proposed output can be verified using its integer numerator $`Z_0=bB`$. Check $`Z_0\succeq0`$ by exact symmetric elimination, the signed sum on each four-label triple, $`\mathrm{tr}(DZ_0)=b`$, and $`3\mathrm{tr}(GZ_0)\gt (3+2d)b`$. These tests do not involve the unknown value of $`\lambda_{\ast}`$. At $`m=2^{644}`$ the dimensions and the denominator bound make explicit enumeration impractical.

## Centering any witness by translation

Use the standard Laguerre realization $`V_m=e^{-x/2}\mathcal{P}_{m-1}(x)`$ on the raw half-line with measure $`x\,dx`$. The uncut translation $`A_hf(x)=f(x-h)`$ is an invertible map on $`V_m`$ for every real $`h`$, evaluating the exponential polynomial by its formula at negative arguments. Push any nonzero feasible dual through $`\Lambda^2 A_h`$ on both signs and divide by its trace, obtaining $`B(h)`$. In a polynomial basis the common exponential scalar cancels on normalization. Every matrix entry and the objective of $`B(h)`$ are rational functions of $`h`$ with no real poles. They are bounded since the trace is one in a fixed positive metric.

The objective attains its supremum either at a finite real $`h`$ or at infinity. In the first case choose a maximizer. In the second case take the entrywise limit of $`B(h)`$ there. Rationality and boundedness give this limit, which remains a trace-one feasible dual. For any fixed $`t`$ the normalized pushforward by $`A_t`$ sends $`B(h)`$ to $`B(h+t)`$, so it fixes the limiting matrix. In both cases the selected dual has an objective $`\ell`$ at least as large as the initial objective, and the derivative of its objective along the uncut translation vanishes. With rational or real algebraic input this selection uses the real roots of one polynomial and the limiting value. For a constant objective take $`h=0`$. This argument needs stationarity only along the translation group.

For the zero-filled translation $`f(x-c)\mathbf{1}_{x\ge c}`$ of this selected dual the trace and energy are exactly $`1+cL+c^2J`$ and $`\ell+cR_1`$. Here $`0\lt J\le m^2`$. In the one-slot metric translation adds $`c\int f_if_j\,dx`$, and in each natural lag fiber it adds $`c`$ to the minimum of the two smaller depths. Comparison with the uncut translation costs $`O(c^2)`$ in both quantities since the lost metric strip has weight $`x\,dx`$ and the depth kernel in the lost energy strip is bounded by the smaller depth. Polynomial times exponential decay justifies integration over the remaining variables. The vanishing derivative gives $`R_1=\ell L`$. This recovers the quadratic translation estimate for the witness specified by the recurrence.

For the rational output above one may use excess $`d'=d/2`$. Put $`c=\sqrt{d'}/(2m)`$, $`H=12m+96+12\lceil\log_2(1/d')\rceil`$. The Laguerre tail bound after translation and clipping to $`[c,H+c]`$ gives excess at least $`d'/6`$ after normalization. At the displayed values $`H+c\lt 16m`$ and $`c/[2(H+c)]\gt 2^{-(2^{320}+1295)}`$. The support dilation placing $`H+c`$ at physical depth $`1/2`$ therefore fits the reported bandwidth. Using the exact optimal dual gives the stronger excess $`d/6`$ proved in the companion note. The rational recurrence therefore guarantees excess at least $`d/12`$ in the same band after centering and clipping. The rationality statement concerns the seed before the translation and cutoff. The value of $`a_-`$ and the length of the unit level stay open. [Clipping estimate](README.md)
