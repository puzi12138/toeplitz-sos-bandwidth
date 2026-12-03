# A strict rational interval for the real Toeplitz SOS bandwidth limit

**English** · [简体中文](README.zh-CN.md)

Let $`b_{\rm SOS}(n)`$ be the largest half-bandwidth for which the real order-$`n`$ Toeplitz Böttcher–Wenzel polynomial with its original coefficients is a sum of squares. Write $`\gamma(r)`$ for the least continuous SOS multiplier at band ratio $`r`$, with the original coefficients corresponding to one. The selection theorem gives $`b_{\rm SOS}(n)/n\to a_-=\sup\{r:\gamma(r)\lt 1\}`$. We obtain the explicit strict rational bracket

```math
0.99218841\lt a_-\lt U,\qquad U=1-2^{-(2^{326}+335)} .
```

In particular, the decimal interval $`(0.99218841,1)`$ has width $`0.00781159`$. A simpler interval is $`(127/128,1)`$, of width $`1/128=0.0078125`$. The certified upper endpoint lies extremely close to one. The exact limit and the possibility of a positive-length unit level remain open. [Selection theorem](../toeplitz-sos-threshold-selection.md)

## Testing the original multiplier at $`127/128`$

The companion proof gives the depth-dependent transfer and its weight data at this band. We use its complete certificate and extract a quantitative margin from the same data for the wider-band comparison. [Full depth-transfer proof](depth-transfer.md)

Put $`c=1/128,\ a=1-c`$. A signed coefficient label $`x`$ has depth $`p=1-|x|\in[c,1]`$. On an edge from $`(p,q)`$ to $`(p+g,q+g)`$, retain the fraction $`f=\min(1,\max(p,q)^2/D_g^2)`$, taking $`f=0`$ when $`D_g=\infty`$. The cutoff is constant on each of 29 gap intervals. Apply the four-label Plücker relation to the remaining fraction. The resulting fixed-sum mixed term and the same-sign cross term agree with the old term on all decomposable wedges. [Transfer profile](../../code/rational-bracket/depth127/profile-127-128-coarse.json)

For the same-sign cross kernel, increasing $`g`$ in a single interval decreases the numerator, increases the denominator, and shrinks the integration domain. Integer Schur comparisons at the 29 left endpoints bound every such block by $`255/256`$. For the mixed kernel, use $`s=p+q,\ d=|p-q|`$ and the Schur weight $`\sqrt{pq}\,z(s,d)`$ defined by bilinear interpolation. Six negative grid values outside the physical triangle influence its boundary interpolation. A separate check gives $`z\ge124943`$ on the physical domain. [Same-sign verifier](../../code/rational-bracket/depth127/verify_pure.py) · [Weight data](../../code/rational-bracket/depth127/weights-127-128.json) · [Independent geometry and weight audit](../../code/rational-bracket/check_mixed_rows.py)

Let $`\mathcal I(s,d)`$ be the sum of the two mixed row integrals and put

```math
P(s,d)=\frac{9999}{10000}(s^2-d^2)z(s,d)-\mathcal I(s,d).
```

Once the integration cuts have fixed order, the length kernel has degree one, the transfer factor degree at most two, and the weight degree at most two. Integration between affine endpoints gives a polynomial of total degree at most six on each source triangle. All order changes lie on triangle edges. Exact values enclosed at 28 rational barycentric nodes give intervals for the Bernstein coefficients by a signed inverse transform with outward rounding. The full test on 129,032 triangles gives the uniform coefficient lower bound $`\mu=10420266960/629145600`$. The Bernstein basis is nonnegative and sums to one, so $`P\ge\mu`$ everywhere. [Row integrals](../../code/rational-bracket/depth127/row-evaluation.en.md) · [Polynomial chambers](depth-transfer.md) · [Full-domain verifier](../../code/rational-bracket/depth127/verify_triangles.py)

In the same basis compute the exact coefficients of the metric polynomial $`W=(s^2-d^2)z`$. All $`129032\cdot28=3612896`$ coefficients $`W_i`$ are positive. The least ratio of the outward lower bound on $`P_i`$ to its corresponding $`W_i`$ is $`\delta=2968061191/160186779234560`$. Coefficientwise comparison gives $`P\ge\delta W`$. The mixed quotient is at most $`9999/10000-\delta`$, exceeding the same-sign bound $`255/256`$. This corrected Gram therefore gives

```math
\gamma(a)\le\beta=\frac{20020974061930693}{20023347404320000}\lt 1 .
```

One can also cross-check the improvement without dividing individual coefficients. On each coarse cell $`(i,j)`$ meeting the physical domain, multiply $`((i+1)^2-j^2)/128^2`$ by the largest corner weight. This gives $`W\le59844097137/1024`$. Using $`P\ge\mu`$ already gives a common bound of $`6382730215169747/6383370361280000`$. [Coefficientwise verification](depth-transfer.md) · [Integer implementation](../../code/rational-bracket/depth127/VerifyNormalizedTriangles.cs)

## Transporting the Gram to a wider band

For $`r\gt a`$, put $`t=r/a,\ \alpha=1-1/t\lt \min(c,1/4)`$. An old depth $`x`$ maps to $`t(x-\alpha)`$, with complementary depth $`t(1-x)`$. Use the same transfer fraction at the corresponding old edge, mapping its gap and both starting depths together. Fiber integration supplies a factor $`t`$, the minimum length a factor $`t`$, and the four depth square roots a denominator $`t^2`$. This applies to the difference, sum and pure gap fibers.

Write $`m,L`$ for the extreme depths among $`p,q,p+g,q+g`$, and $`h(x)=x/(x-\alpha)`$. The intermediate depths sum to $`m+L`$. Convexity of $`\log h`$ therefore bounds the square root of the product of all four $`h`$-values by $`h(m)h(L)`$. The new nonnegative kernel relative to the old kernel is bounded by

```math
\frac{\min(m-\alpha,1-L)}{\min(m,1-L)}h(m)h(L)
\ \le\ h(c)h(a+\alpha)
=1+\frac{\alpha}{a(c-\alpha)} .
```

For $`L\le1-m`$ the first expression equals $`h(L)`$. For $`1-m\lt L\lt 1-m+\alpha`$ it equals $`m h(L)/(1-L)`$, increasing in $`L`$ since $`L\ge1/2`$ and $`L^2\gt \alpha`$. Above $`1-m+\alpha`$ it equals $`h(m)h(L)`$, decreasing in $`L`$. For $`m\le(1+\alpha)/2`$, the product at the transition is $`1+\alpha/[(m-\alpha)(1-m)]`$, bounded on this range by its value at $`m=c`$. Larger $`m`$ gives at most $`h((1+\alpha)/2)^2`$, with the same bound. Both lengths vanish at $`L=1`$. Pointwise comparison of the positive kernels and their norms now gives $`\gamma(r)\le\beta(1+\alpha/[a(c-\alpha)])`$.

Solving for the band at which this upper bound reaches one gives

```math
a_-\ \ge\ \frac{a(a+\beta c)}{a^2+\beta(1-a^2)}
=\frac{325499233990142478011}{328061918670069606715}
=0.99218841159523\ldots .
```

At the rational point $`r=0.99218841`$ the multiplier bound is $`50456075830603144451127463/50456086297339151153504000\lt 1`$, so continuity gives $`r\lt a_-`$. [Exact endpoint arithmetic](../../code/rational-bracket/depth127/verify_dilation.py) · [Dilation audit](depth-transfer.md)

## Finite orders

For every $`n\ge10^{12}`$ and $`0\le b\le\lfloor127n/128\rfloor`$, the original polynomial is SOS, with finite multiplier $`\gamma_{n,b}\le9999/10000`$. The discrete kernel equals the continuous fiber kernel times $`1/n`$. The zero-extended integrands on the two mixed fibers each have total variation at most $`415\cdot1012824566`$. Replacing integrals by lattice sums costs less than 4 in the unnormalized row numerator, absorbed by $`\mu\gt 16`$. Each half-open same-sign cell of length $`1/16384`$ contains at most $`\lceil n/16384\rceil`$ grid points, giving the same finite multiplier bound. [Finite-order proof](depth-transfer.md)

## Strict upper endpoint and scope

On each sign copy restrict the coefficients to a finite-dimensional space of real polynomial profiles. If a positive Gram at multiplier one existed at $`U`$, 52 Taylor coefficients of the actual Cayley-transformed kernel would give a positive semidefinite Hermitian Gram. An integer test vector gives $`-160853`$ on the fixed kernel. The combined projection, truncation and analytic continuation error is less than $`131072`$, leaving a strict negative value. This finite restriction gives $`\gamma(U)\gt 1`$ and, by continuity, $`a_-\lt U`$. The number 52 counts coefficients in the test. [Upper bound proof](corner-taylor.md) · [Integer test](../../code/rational-bracket/verify_corner_jet.py)

When $`a\ge0.9894`$, every transfer fraction depending solely on the gap and satisfying all multiplier-one same-sign bounds gives a fixed mixed test a Rayleigh quotient of at least $`1.0005`$. The successful $`127/128`$ construction also uses the starting depths. [Gap-only obstruction](gap-only.md)

## Reproduction

Run these commands from the repository root. The triangle test uses the Windows 64-bit .NET Framework C# compiler. These Python commands use the standard library. The second command verifies both the full mixed row bound and the normalized surplus.

The certificate guide lists the input file hashes and the expected output of the triangle test. [Certificate guide](../../code/rational-bracket/depth127/README.md)

~~~powershell
python -B code/rational-bracket/depth127/verify_pure.py code/rational-bracket/depth127/profile-127-128-coarse.json
python -B code/rational-bracket/depth127/verify_triangles.py code/rational-bracket/depth127/profile-127-128-coarse.json code/rational-bracket/depth127/weights-127-128.json --normalized --jobs 6
python -B code/rational-bracket/depth127/verify_dilation.py code/rational-bracket/depth127/weights-127-128.json
python -B code/rational-bracket/verify_corner_jet.py
~~~
