# A strict SOS multiplier bound at bandwidth ratio $`24/25`$

**English** · [简体中文](original-sos-grid-proof.zh-CN.md) · [Threshold bounds](toeplitz-threshold-location.md)

Let $`\gamma_{n,b}`$ be the least multiplier $`\lambda`$ for which
$`\lambda\|x\wedge y\|^2-\frac12\|[X(x),Y(y)]\|_F^2`$ is SOS
in the normalized Toeplitz coefficients. For all $`n\ge300000`$ and
$`0\le b\le\lfloor24n/25\rfloor`$ we show that

```math
\gamma_{n,b}\le (1+600/n)\frac{199}{200}\lt \frac{997}{1000}.
```

Consequently the established continuum multiplier satisfies
$`\gamma(24/25)\le199/200`$, and the finite SOS bandwidth is at least
$`\lfloor24n/25\rfloor`$ for all such orders.

## Gram matrices from the Plücker identity

Write $`r=n-|i|`$ for the depth of a diagonal label of nonzero magnitude
$`|i|`$. Both signed families have the same available depths
$`[n-b,n-1]\cap\mathbb Z`$. We can bound the matrices on the larger interval
$`[\lceil n/25\rceil,n-1]\cap\mathbb Z`$. Put $`t(r,s)=\min(r,s,n-r,n-s)`$.
In normalized mixed wedges $`W_{rs}`$, the commutator Gram entries are as follows. See the kernel calculation in the [limiting bandwidth proof](../toeplitz-sos-threshold-selection.md).

```math
H_{(r,s),(p,q)}
=\frac{\min(t(r,s),t(p,q))}{\sqrt{rspq}}\,
\mathbf1_{\{r-s=p-q\}}.
```

For nonnegative integer gaps $`\ell`$, choose fractions $`\theta_\ell\in[0,1]`$.
In the off-diagonal terms on fixed differences with positive gap $`\ell`$, use

```math
\theta_\ell W_{rs}W_{r+\ell,s+\ell}
=\theta_\ell\bigl(W_{r,s+\ell}W_{r+\ell,s}
                    +U_{r,r+\ell}V_{s,s+\ell}\bigr).
```

Here $`U,V`$ are the wedges within the positive and negative families, ordered
by increasing depth. The mixed matrix subtracted from the identity becomes
the sum of two nonnegative matrices with the kernel $`\min(t(r,s),t(p,q))/\sqrt{rspq}`$.
The first is restricted to equal differences with coefficient
$`1-\theta_{|r-p|}`$. The second is restricted to equal sums with coefficient
$`\theta_{|r-p|}`$. Re-pairing the four depths preserves the minimum in the
kernel and its denominator. Splitting each diagonal with $`\theta_0`$ keeps
their total equal to its original entry.

The same-sign subtraction at gap $`\ell\gt 0`$ is the block operator
$`(u,v)\longmapsto(\theta_\ell H_\ell v,\theta_\ell H_\ell u)`$,
where $`H_\ell`$ is the original mixed difference block
of gap $`\ell`$, indexed by the smaller depth. Its kernel on depths $`r,s`$
is

```math
\frac{\min(r,s,n-r-\ell,n-s-\ell)}
     {\sqrt{r(r+\ell)s(s+\ell)}} .
```

The upper eigenvalue of $`H_\ell`$ is nonincreasing in $`\ell`$. At the
larger gap the index interval shrinks, each denominator increases and
each numerator decreases. Absolute values in the Rayleigh quotient
justify the comparison for these nonnegative symmetric matrices. The
same argument bounds the operator norm by the upper eigenvalue for each
of these matrices. Hence the same-sign subtraction has norm
$`\theta_\ell\|H_\ell\|`$.

## Integer grid estimates

Use $`H=300`$, $`P=24`$, $`J=288`$, $`K=576`$ and $`R=10^{10}`$.
For each mixed label define its cell by

```math
j=\left\lfloor H|r-s|/n\right\rfloor,\qquad
k=\left\lfloor H(r+s)/n\right\rfloor-P .
```

We have $`0\le j\lt J`$ and $`j\le k\lt K-j`$, since
$`r+s\ge2n/25+|r-s|`$ and $`r+s+|r-s|=2\max(r,s)\lt 2n`$.
For every valid cell set

```math
T_{jk}=\min(P+k+1,\,2H-P-k)-j,\qquad
a_{jk}=\left\lceil\frac{R}{(P+k)^2-(j+1)^2}\right\rceil .
```

Writing $`d=|r-s|/n`$ and $`\sigma=(r+s)/n`$ gives
$`t(r,s)/n=(\min(\sigma,2-\sigma)-d)/2`$ and
$`rs/n^2=(\sigma^2-d^2)/4`$.
The grid bounds $`t(r,s)`$ above by $`nT_{jk}/(2H)`$ and $`rs`$ below by
$`n^2((P+k)^2-(j+1)^2)/(4H^2)`$. All lower bounds are positive on the valid
cells.

Take a positive array $`w_{jk}`$ on the valid cells and zero elsewhere.
For the original mixed coordinates use the vector
$`v_{rs}=w_{jk}/\sqrt{rs}`$. A matrix term at target cell $`(j',k')`$,
applied to this vector and divided by $`1/\sqrt{rs}`$, is at most

```math
\frac{2H}{nR}\min(T_{jk},T_{j'k'})a_{j'k'}w_{j'k'}
```

times its transfer coefficient. For fixed signed difference, raw sums
increase by two, so at most $`n/(2H)+1`$ targets fall in each sum cell.
For fixed sum, absolute differences increase by two within each choice
of sign, yielding the same bound on each branch. Counting zero once on
each branch is an upper bound. Thus after summation the common lattice
factor is $`1+2H/n`$.

In particular, for the unmodified difference block in a gap cell $`j`$,
the row envelope, before multiplying by $`1+2H/n`$, is

```math
(D_jw)_k=\frac1R\sum_{i=j}^{K-1-j}
\min(T_{jk},T_{ji})a_{ji}w_i .
```

The program computes a rational upper bound $`B_j`$ for the Schur quotient
using twelve integer iterations on this one-dimensional row envelope.
Each iteration rounds $`D_jw`$ upward in each coordinate. The last update
divided by the previous positive vector bounds the row quotients and
therefore $`\|H_\ell\|/(1+2H/n)`$ for every $`\ell`$ in cell $`j`$.

The transfer fractions are a nondecreasing step function of $`\ell/n`$.
The first breakpoint index is $`q=0`$ and each next one is
$`q+\lceil(q+P)/9\rceil`$. Use transfer denominator $`M=10^4`$. At each
breakpoint $`q`$, the program chooses the level at most one by rounding
$`(74/100)/B_q`$ downward to a multiple of $`1/M`$ and capping at one. It
checks the resulting nondecreasing level $`\theta`$ against
$`\theta B_q\le74/100`$.
Take any gap $`\ell/n\ge q/H`$ at that level. For $`n\ge H`$,
$`\ell_0=\lceil qn/H\rceil`$ lies in cell $`q`$, and monotonicity gives
$`\|H_\ell\|\le\|H_{\ell_0}\|`$. Thus the same-sign subtraction has norm
at most $`(1+2H/n)(74/100)`$.

## Mixed row comparison

Write $`\theta_{\max}`$ for the last level and $`\Delta_q`$ for the
upward jump at any positive breakpoint. In the fixed-difference class,
the scaled gap $`|r-p|/n`$ is half the distance between the two scaled
sums. If their cells $`k,i`$ satisfy $`|i-k|\ge2q+1`$, the gap exceeds
$`q/H`$. The envelope for the row applied to the vector $`w`$, before
multiplying by the common factor, is therefore

```math
(Aw)_{jk}
=\frac1R\sum_{i=j}^{K-1-j}
\min(T_{jk},T_{ji})a_{ji}w_{ji}
\left(1-\theta_{\max}+
\sum_q\Delta_q\mathbf1_{\{|i-k|\le2q\}}\right).
```

For equal sums the scaled gap is half the distance between the signed
scaled differences. Relative to the source, the same-sign branch uses
half the distance between the absolute differences and the opposite-sign
branch uses half their sum. A cell $`i`$ in the same-sign branch with
$`|i-j|\le2q-1`$ forces the gap below $`q/H`$. A cell $`i`$ on the
opposite-sign branch with $`i+j\le2q-2`$ also forces it below $`q/H`$.
Using each test to subtract a jump in the maximum allowed transfer
gives the envelope for the fixed-sum contribution

```math
(Bw)_{jk}
=\frac1R\sum_{i=0}^{\min(k+1,K-k)-1}
\min(T_{jk},T_{ik})a_{ik}w_{ik}
\left(2\theta_{\max}
-\sum_q\Delta_q\left[
\mathbf1_{\{|i-j|\le2q-1\}}+\mathbf1_{\{i+j\le2q-2\}}
\right]\right).
```

The companion program starts with $`10^{15}`$ in every valid cell and
applies the update $`w\mapsto\lceil Aw\rceil+\lceil Bw\rceil`$ nine times.
On its tenth update it checks in exact integers that

```math
\lceil Aw\rceil+\lceil Bw\rceil\le(199/200)w
```

on all 83232 valid cells of a strictly positive array. The 13 positive
breakpoints, rounded reciprocals and transfer levels are all computed
with integers or rational arithmetic. Prefix sums evaluate the finite
formulas using $`\min(T_{jk},T_{ji})=T_{jk}`$ on the central interval
$`\min(P+i+1,2H-P-i)\ge\min(P+k+1,2H-P-k)`$.
In the fixed-sum formula the corresponding interval is $`i\le j`$.

It follows that the mixed subtraction matrix $`N`$ satisfies
$`Nv\le(1+2H/n)(199/200)v`$ with $`v\gt 0`$.
For a nonnegative symmetric matrix the Schur bound follows by applying
$`2|x_i x_j|\le (v_j/v_i)x_i^2+(v_i/v_j)x_j^2`$ term by term.
Combining the mixed and same-sign bounds with the identity on wedges
involving the central Toeplitz coefficient proves the asserted multiplier
bound by Gram factorization.

The central coefficient represents (I/sqrt n). Its commutator with
every shift is zero, so all rows and columns of the commutator that
involve its wedge label vanish. The corrections above use only noncentral
labels. The full multiplier Gram is thus the direct sum of the corrected
noncentral Gram and (lambda I) on wedges with the central label.
At (lambda=1), this represents the original SOS inequality.

[Integer grid verifier](../../code/verify_original_sos_grid.py).

## Finite orders from the half-open cells

Each cell in a row count is half-open. A half-open interval of length $`n/H`$ contains at most $`\lceil n/(2H)\rceil`$ points of a lattice with spacing two. Apply this to the sums in each fixed-difference row and to each sign branch of the differences in a fixed-sum row. For the pure cross blocks the argument still uses $`n\ge H`$, so that $`\ell_0=\lceil qn/H\rceil`$ lies in gap cell $`q`$. Every other comparison stays fixed, including the integer certificate with 83,232 cells. Thus the lattice factor in both blocks is at most $`600\lceil n/600\rceil/n`$, and

**(1)**

```math
\gamma_{n,b}\le
\frac{600\lceil n/600\rceil}{n}\,\frac{199}{200}
\qquad
(n\ge 300,\ 0\le b\le\lfloor24n/25\rfloor).
```

In particular, every positive multiple of 600 gives a multiplier at most $`199/200`$. For $`n=600k+t`$ with $`1\le t\le599`$, the right side of (1) is at most one exactly when $`t\ge597-3k`$. For $`k=198`$, this requires $`t\ge3`$, and for $`k\ge199`$ all these residues satisfy the inequality. Hence $`b_{\mathrm{SOS}}(n)\ge\lfloor24n/25\rfloor`$ for every integer $`n\ge118803`$.

## Comparison at a fixed set of diagonal labels

Put $`a_0=24/25`$.

Fix $`a_0\le r\lt 1`$ and $`b/n\to r`$. Choose $`N=\max(n,\lceil b/a_0\rceil)`$. Reuse the transfer fractions at this order for the same signed labels at order $`n`$. Each depth $`t=n-|i|`$ becomes $`t+N-n`$, while $`|i|`$ stays fixed. Equality of two sums or two differences and every pairing gap are preserved. The minimum of the four depths and their four magnitudes can only increase at order $`N`$. On the same labels the ratio of a new depth to its old value is at most $`(N-b)/(n-b)`$. Thus each corrected matrix entry at order $`n`$ is bounded by its counterpart at order $`N`$ times $`((N-b)/(n-b))^2`$. The four square roots in its denominator account for the power two. The comparison applies to both entrywise nonnegative parts of the mixed block and to the pure cross blocks. Taking absolute values in the Rayleigh quotient gives the same spectral comparison. This argument uses the explicit transfer representation.

Since $`N/n\to r/a_0`$, multiplier convergence gives

```math
\gamma(r)\le\frac{199}{200}\left(\frac{r}{24(1-r)}\right)^2 .
```

The right side is strictly less than one throughout $`[a_0,24/(24+\sqrt{199/200}))`$. For smaller widths use monotonicity and $`\gamma(a_0)\le199/200`$. The [limit theorem](../toeplitz-sos-threshold-selection.md) now gives the bounds

```math
0.960096\lt
\frac{24}{24+\sqrt{199/200}}
\ \le\ \lim_{n\to\infty}\frac{b_{\rm SOS}(n)}n=a_-
\ \lt \ 1-2^{-(2^{8217}+8218)}.
```

The comparison at $`r=0.960096`$ gives the exact upper multiplier $`19903980199/19904115200\lt 1`$. At the radical lower bound it gives one. The location of the limit within this interval, equality at its lower bound and the length of the continuum unit level remain open.
