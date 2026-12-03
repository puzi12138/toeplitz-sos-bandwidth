# Fixed-rank dual tests for the Toeplitz SOS bandwidth

**English** · [简体中文](rank-thresholds.zh-CN.md) · [Endpoint results](README.md) · [Finite witness ranks](rank-rate.md)

The order of two limits selects the two ends of the unit level of the Toeplitz sum-of-squares multiplier. Keeping the dual rank fixed while the matrix order grows selects the right endpoint after the rank bound is relaxed. Removing the rank bound at each finite order selects the left endpoint. Each fixed-rank threshold can be enclosed to arbitrary rational accuracy.

## The two thresholds

For real Toeplitz matrices of order $`n`$ and half-bandwidth $`b`$, let $`S_i`$ be the shift at signed diagonal $`i`$ and $`A(x)=\sum_{|i|\le b}x_i S_i/\sqrt{n-|i|}`$. The coefficient space $`V_{n,b}=\mathbb R^{2b+1}`$ is Euclidean. In the continuum let $`V_a=L^2([-a,a];\mathbb R)`$ for $`0\lt a\lt 1`$ and let $`T(f)`$ be the operator on $`L^2(0,1)`$ with kernel $`f(s-t)/\sqrt{1-|s-t|}`$, with $`f`$ zero outside its band. Write $`C_{n,b}`$ and $`C_a`$ for the natural wedge Grams representing one half of the squared Hilbert–Schmidt norm of the associated commutator.

The original polynomial in diagonal coefficient vectors $`x,y`$ is $`2\|x\wedge y\|^2-\|[A(x),A(y)]\|_F^2`$, with $`\|x\wedge y\|^2=\|x\|^2\|y\|^2-\langle x,y\rangle^2`$.

A trace-one Plücker dual on $`\bigwedge^2 V`$ is a positive trace-class operator $`B`$ that pairs to zero with every bounded symmetric form vanishing on all simple wedges $`x\wedge y`$. Write $`\mathcal B_r(V)`$ for such duals of operator rank at most the positive integer $`r`$. Define

```math
\begin{aligned} g_{n,r}(b)&=\sup_{B\in\mathcal B_r(V_{n,b})}\operatorname{tr}(C_{n,b}B), \\ g_r(a)&=\sup_{B\in\mathcal B_r(V_a)}\operatorname{tr}(C_aB), \\ d_{n,r}&=\max\{0\le b\lt n:g_{n,r}(b)\le1\}, \\ a_r&=\inf\bigl(\{0\lt a\lt 1:g_r(a)\gt 1\}\cup\{1\}\bigr). \end{aligned} \tag{1}
```

The value on a zero wedge space is zero. Write $`\gamma`$ for the unrestricted continuum multiplier and $`[a_-,a_+]=\{a:\gamma(a)=1\}`$, where $`0\lt a_-\le a_+\lt 1`$. The largest grid bandwidth passing **all** ranks is $`b_{\rm SOS}(n)`$, precisely the threshold for the original polynomial to be a sum of squares. The unrestricted selection theorem gives $`b_{\rm SOS}(n)/n\to a_-`$. [Continuum normalization and duality](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-sos-bandwidth-limit.md) · [Unrestricted selection theorem](../toeplitz-sos-threshold-selection.md)

**Theorem.** For every fixed $`r`$, one has $`d_{n,r}/n\to a_r`$ and $`a_r\downarrow a_+`$ as $`r\to\infty`$. In particular

```math
\lim_{r\to\infty}\lim_{n\to\infty}\frac{d_{n,r}}{n}=a_+,\qquad \lim_{n\to\infty}\lim_{r\to\infty}\frac{d_{n,r}}{n}=a_-. \tag{2}
```

The limits agree exactly when the unit level of $`\gamma`$ is a single point. A proper threshold $`a_r\lt 1`$ is the unique radius with $`g_r=1`$. If $`a_r=1`$, all proper radii have $`g_r\lt 1`$. Both cases occur among the rank bounds. The strict gap for rank one and two gives $`a_1=a_2=1`$, and a strict finite-dimensional continuum witness above $`a_+`$ gives $`a_r\lt 1`$ for all sufficiently large fixed $`r`$. [Low-rank gap and coefficient support](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-unit-level-duals.md)

## Attainment and strict crossing at fixed rank

For every bounded real coefficient map $`E`$, pushing $`B`$ forward by $`R=\bigwedge^2E`$ preserves positivity and the homogeneous Plücker constraints. Indeed, every relation pulls back to a relation since $`R(x\wedge y)=Ex\wedge Ey`$. The image $`RBR^*`$ has rank at most $`r`$, even for a real-linear map into a realified complex space. A nonzero image can be normalized by its trace. Coefficient inclusion gives monotonicity in the bandwidth. Unitary dilation to $`[-1,1]`$ fixes the test class, and the operator-norm bound for the dilated natural Gram gives, with $`g_r(0)=0`$,

```math
|g_r(x)-g_r(y)|\le 12(1-A)^{-3}|x-y|,\qquad 0\le x,y\le A\lt 1. \tag{3}
```

Put

```math
u_*=\max\{4(1-\sqrt{3/5}),\,\log(5/2),\,3/4\}\lt 23/25\lt 1.
```

If $`a_j\to a\lt 1`$ and $`B_j\in\mathcal B_r(V_{a_j})`$ have objectives tending to $`\lambda=g_r(a)\gt u_*`$, their zero extensions are relatively compact in trace norm. To prove it, fix $`a\lt a'\lt 1`$ and a cutoff equal to one on a neighborhood of $`[-a,a]`$, supported in $`(-a',a')`$. The low Fourier window has finite-rank exterior map $`R_{0,N}`$ and trace $`t_{j,N}=\operatorname{tr}(R_{0,N}B_jR_{0,N}^*)`$. Its energy is at most $`g_r(a')t_{j,N}`$. The complex high window costs at most $`u_*`$ per unit of trace after the realification factor $`1/2`$. Their traces sum to at most one. The fixed-cutoff operator error $`e_N`$ tends to zero. Take a finite-rank orthogonal projection $`P_N\succeq R_{0,N}^*R_{0,N}`$. Then

```math
\limsup_{j\to\infty}\operatorname{tr}((I-P_N)B_j) \le\frac{g_r(a')-\lambda+e_N}{g_r(a')-u_*}. \tag{4}
```

The denominator is at least $`\lambda-u_*\gt 0`$. Choose $`a'`$ close to $`a`$ using (3), then take $`N`$ large. For positive trace-one $`B`$ one has $`\|B-P_NBP_N\|_1\le2\sqrt{\operatorname{tr}((I-P_N)B)}`$. The finite-dimensional compressions are relatively compact, which gives trace-norm precompactness of the sequence. A limit is positive, has trace one and rank at most $`r`$, and satisfies all the Plücker constraints. It is supported in $`V_a`$ by first cutting outside every $`V_{a+\eta}`$. Its energy is obtained by pairing with the same bounded Gram on a larger band. In particular $`g_r(a)`$ is attained. [Real and complex Fourier windows](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-dual-compactness.md)

A rank-constrained optimizer $`B`$ is stationary under the old-band coefficient maps $`I+tD`$ for rank-one $`D`$ within either sign, since both signs of $`t`$ are allowed and normalization preserves the cap. Its one-coordinate support has dimension at most $`2r`$. Thus its signed marginals have finite rank and satisfy the opposite-sign product bound in the stationary contact theorem. For $`\lambda=g_r(a)\gt u_*`$ that theorem gives a finite integer $`m\ge0`$ and $`A_B\gt 0`$ with

```math
g_r(a+h)\ \ge\ \lambda+A_Bh^{2m+1}+o(h^{2m+1}) \qquad(h\downarrow0). \tag{5}
```

Indeed, the improving exterior maps are coefficient graphs whose projection back to the old band is the identity, so the resulting tests obey the cap. The best sign-preserving graph gains $`A_Bh^{2m+1}+o(h^{2m+1})`$, and cropping this same optimizer loses that leading amount. Inclusion now gives $`g_r(b)\gt g_r(a)`$ for every $`a\lt b\lt 1`$. Taking $`\lambda=1`$ and using continuity proves the strict sign assertions for $`a_r`$. [Stationary contact theorem](../plateau/contact.md) · [Independent finite-rank rigidity proof](../plateau/rank.md)

## Convergence of the finite-order rank tests

Extend $`g_r`$ by $`g_r(1)=\sup_{a\lt 1}g_r(a)`$. For every fixed rank bound $`r`$,

```math
\lim_{n\to\infty}\max_{0\le b\lt n}|g_{n,r}(b)-g_r(b/n)|=0 . \tag{6}
```

For the interior upper bound take $`b_n/n\to a\lt 1`$ and $`a\lt a'\lt 1`$. The two real Fourier interpolation maps into $`V_{a'}`$ have exterior squares satisfying

```math
\sum_{\nu=0}^1 R_{\nu,n}^*R_{\nu,n}\preceq I,\qquad \left\|C_{n,b_n}-\sum_{\nu=0}^1R_{\nu,n}^*C_{a'}R_{\nu,n}\right\|=o(1). \tag{7}
```

Apply this estimate to a grid test. Each of its two images has energy at most $`g_r(a')`$ times its own trace. Adding the two scalar inequalities proves $`\limsup_n g_{n,r}(b_n)\le g_r(a')`$. Equation (3) permits $`a'\downarrow a`$.

For the lower bound take a fixed rank-capped continuum test on a finite coefficient space $`U\subset V_a`$. The averaging map $`J_nf=(\sqrt n\int_{(i-1/2)/n}^{(i+1/2)/n}f(s)\,ds)_{|i|\le b_n}`$ recovers the coefficient metric and the commutator Gram in norm on that fixed space. Pushing the test forward by $`\bigwedge^2J_n`$ and normalizing recovers its limiting energy with the same rank bound. Finite coefficient compressions approximate any trace-class test in trace norm and preserve the cap. This gives the lower bound, including the trivial case $`a=0`$. [Interpolation and sampling estimates](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-sos-bandwidth-limit.md)

At $`b_n/n\to1`$ apply the full-width log-depth windows separately to a given test. Their integrated exterior trace is at most the input trace. A window of highest occupied integer depth exceeding $`n/2`$ belongs to the proper band $`\lfloor a_L n\rfloor`$ below. The other windows are disjoint Hankel corners. The finite Laguerre coefficient embedding preserves the physical Gram and coefficient inner product there. Clipping the finite list of embedded profiles and dilating to half depth gives energies tending to the original one on proper continuum bands. These coefficient operations preserve the rank cap. The corner quotient is therefore at most $`g_r(1)`$. The published integer localization error now gives, for $`L\gt 0`$,

```math
g_{n,r}(n-1)\le \max\{g_r(1),\,g_{n,r}(\lfloor a_Ln\rfloor)\}+164/L^2, \qquad a_L=1-e^{-L}/2 . \tag{8}
```

Take $`n\to\infty`$ using the interior result and then $`L\to\infty`$. Monotonicity supplies the lower bound from every fixed proper band. Thus $`g_{n,r}(b_n)\to g_r(a)`$ for every convergent sequence of radii in $`[0,1]`$, proving (6) by compactness. [Full-width localization and exact Laguerre embedding](../full-width/README.md)

For fixed $`r`$ every radius below $`a_r`$ passes the finite rank tests eventually by (6), and every proper radius above $`a_r`$ eventually has a strict witness. Comparing bandwidths gives $`d_{n,r}/n\to a_r`$, including $`a_r=1`$. Also $`g_r\le g_{r+1}\le\gamma`$, so $`a_r\ge a_{r+1}\ge a_+`$. At any $`x\gt a_+`$ below one, some finite coefficient space has a strict continuum witness. Its rank is finite, which implies $`a_r\lt x`$ for all sufficiently large $`r`$. Thus $`a_r\downarrow a_+`$. In the other order of limits, every rank test at order $`n`$ is included when $`r\ge\binom{2n-1}{2}`$. Then $`d_{n,r}=b_{\rm SOS}(n)`$, giving (2).

## Computing a fixed-rank threshold

On input an integer $`r\ge1`$ and a rational $`\epsilon\gt 0`$, a single algorithm returns rationals $`0\le p\lt q\le1`$ with $`q-p\lt \epsilon`$ and $`p\le a_r\le q`$. Here is an explicit procedure. For rational $`0\lt a\lt a'\le A\lt 1`$, let $`U_N\subset V_{a'}`$ be the cutoff trigonometric space of the real low window, and put $`\beta=23/25`$. Its high window has cost at most $`\beta`$. From (3) and the effective window estimate,

```math
\max(m_r,\beta)-12(1-A)^{-3}(a'-a) \ \le\ \max(g_r(a),\beta)\ \le\ \max(m_r,\beta)+e, \qquad m_r=g_r(U_N). \tag{9}
```

After choosing $`a'`$ close to $`a`$, the kernel approximation and then the window size can be chosen effectively to make $`e`$ arbitrarily small. Explicitly a uniform kernel error $`\eta`$ from a trigonometric polynomial of degree $`d`$ and sup bound $`M`$ on a circle of length $`L=5`$ gives $`e=2L\eta+120LM(4d+1)^2d/N`$ for $`N\gt 2d`$. The estimate applies to individual images, so no rank constraint is lost. [Effective window parameters and error bounds](../threshold-location/threshold-bracketing.md)

Compute the metric and commutator on $`U_N`$ by certified quadrature and orthonormalization. Approximate the resulting wedge Gram by a rational symmetric $`Q`$ with operator error at most $`\xi`$. If the wedge dimension is $`D`$, optimize $`\langle Q,XX^*\rangle`$ over real $`D\times\min(D,r)`$ matrices $`X`$ with $`\operatorname{tr}(XX^*)=1`$ and the standard linear Plücker equations on $`XX^*`$. Real quantifier elimination encloses this compact semialgebraic optimum to any precision. The matrix approximation changes every tested objective by at most $`\xi`$. This keeps the rank equations exact throughout.

Equation (9) computes $`\max(g_r(a),\beta)`$ to any tolerance. Run the strict tests $`g_r(p)\lt 1`$ and $`g_r(q)\gt 1`$ concurrently over rational pairs of width less than $`\epsilon`$. Always accept $`q=1`$ as a closed upper bound, and accept $`p=0`$ from $`g_r(0)=0`$. If $`a_r\lt 1`$, some pair lies strictly on its two sides. If $`a_r=1`$, any rational $`p\gt 1-\epsilon`$ below one succeeds. This proves termination uniformly in the two inputs without deciding equality. A computable rate for the decreasing sequence $`a_r\downarrow a_+`$ would compute $`a_+`$. Conversely, given the value of $`a_+`$ to arbitrary accuracy, searching for $`a_r\lt a_++\epsilon`$ produces such a rate. A rate for this last horizontal limit remains open.

The full function value $`g_r(a)`$ is also uniformly computable. For $`a\lt a'\lt a''\lt 1`$ keep the complex high-window value on $`a'`$ in place of $`\beta`$ and enclose it by a finite complex coefficient space in $`a''`$, with real operator rank capped at $`r`$ throughout. In the complex window calculation, use translates of a compact Lipschitz frequency window whose fourth powers sum to one. Demodulation by each window's center preserves the complex commutator energy on fixed-sum fibers and places every image in the same finite space. For a degree-$`d`$ cutoff kernel, the four participating frequencies differ by at most $`2d`$. The summed four-window coefficient therefore differs from one by $`O(d/N)`$, with the constant bounded by the window Lipschitz constant and overlap count. The finite row count in (9) gives an effective operator error. Conversely, a fixed complex test can be sent to the real band by $`f\mapsto\sqrt2\operatorname{Re}(e^{iKs}f)`$. Its metric tends to the original real metric and its energy to half the complex energy. The two same-sign carriers each contribute one quarter, their cross term oscillates in the fiber sum, and the mixed carriers oscillate along the fiber. Riemann–Lebesgue on fixed fibers and dominated convergence on each finite test space give these limits. This single coefficient map preserves the rank bound. Thus the maximum of the finite real optimum and half the finite complex optimum gives both an upper bound up to the two window errors and a lower bound up to the enlargement cost in (3). [Full real and complex window estimates](finite-windows.md)

For the final endpoint use the continuous version of the individual log-depth windows in (8). Each nonempty localized test can be placed in $`a_L`$ isometrically by coefficient dilation if necessary. The integrated trace budget and the continuous localization error give $`0\le g_r(1)-g_r(a_L)\le16\pi^2/L^2`$. To compute $`g_r(a)`$ uniformly for $`0\le a\le1`$, take $`L=j\log2`$ large enough for the desired error and compute at the clipped radius $`\min(a,1-2^{-j-1})`$. All enlargement, frequency and localization errors are independent of the rank cap. [Continuous log-depth estimate](../full-width/README.md)

## The rank of a separating witness

At any $`a\lt 1`$ with $`\gamma(a)\gt u_*`$, the equality $`g_r(a)=\gamma(a)`$ holds precisely when some unrestricted optimizer there has rank at most $`r`$. This follows from the rank-capped attainment above. In particular $`a_r=a_+`$ holds precisely when at least one unrestricted optimizer at $`a_+`$ has rank at most $`r`$. For the reverse implication apply (5) to the unit optimizer. If $`a_-\lt a_+`$, extending a strictly earlier unit optimizer by zero supplies an infinite-rank optimizer at $`a_+`$ as well, since (5) excludes a finite-rank optimizer at the earlier radius.

For $`a_+\lt x\lt 1`$ let $`R(x)`$ be the least rank of a strictly superunit continuum test, and let $`\mathcal O_+`$ be the set of unrestricted trace-one optimizers at $`a_+`$. Then

```math
R(x)=\min\{r:a_r\lt x\},\qquad \lim_{x\downarrow a_+}R(x)=\min_{B\in\mathcal O_+}\operatorname{rank}B . \tag{10}
```

where the minimum on the right is $`+\infty`$ if all optimizing duals have infinite rank. Indeed, $`R(x)`$ increases weakly as $`x`$ decreases. If a finite cap first saturates at rank $`r_*`$, all smaller thresholds exceed $`a_+`$ and $`R(x)=r_*`$ for $`x`$ sufficiently close to $`a_+`$. If no cap saturates, every fixed cap is eventually insufficient as $`x\downarrow a_+`$. The finite-order consequence inside a positive-length plateau is different. For $`b_n/n\to x`$ with $`a_-\lt x\lt a_+`$, strict grid witnesses exist for all sufficiently large $`n`$ since $`b_{\rm SOS}(n)/n\to a_-`$. Their least possible rank tends to infinity, since (6) gives a strict subunit bound at each fixed rank. At a superunit $`x`$ which is not a threshold $`a_r`$, the least grid rank equals $`R(x)`$ for all sufficiently large orders by the same strict comparisons.

## Increasing the cap with the order

For **every** sequence of integers $`r(n)\to\infty`$,

```math
a_-\le\liminf_{n\to\infty}\frac{d_{n,r(n)}}n \le\limsup_{n\to\infty}\frac{d_{n,r(n)}}n\le a_+. \tag{11}
```

The lower bound uses $`d_{n,r(n)}\ge b_{\rm SOS}(n)`$. For each fixed $`j`$, eventually $`r(n)\ge j`$ and hence $`d_{n,r(n)}\le d_{n,j}`$. Taking $`n\to\infty`$ and then $`j\to\infty`$ gives the upper bound.

For **each prescribed** function $`v(n)\to\infty`$, there **exists** a nondecreasing integer sequence $`r(n)\to\infty`$ with $`r(n)\le v(n)`$ eventually and $`d_{n,r(n)}/n\to a_+`$. Choose increasing integers $`N_j`$ so that for all $`n\ge N_j`$ both $`v(n)\ge j`$ and $`|d_{n,j}/n-a_j|\lt 1/j`$. Set $`r(n)=j`$ for $`N_j\le n\lt N_{j+1}`$ and set the initial terms to one. This selection works for arbitrarily slow prescribed envelopes. Formula (11) is the unconditional conclusion for the thresholds on an independently prescribed path. The maximal cap $`\binom{2n-1}{2}`$ gives an explicit path selecting $`a_-`$.

The multiplier values themselves satisfy, for every $`r(n)\to\infty`$,

```math
\lim_{n\to\infty}\max_{0\le b\lt n}|g_{n,r(n)}(b)-\gamma(b/n)|=0 . \tag{12}
```

At each proper band finite coefficient compression gives $`g_j\uparrow\gamma`$. At full width the two suprema over proper bands and finite ranks commute, giving the same identity. All functions are continuous on $`[0,1]`$, so Dini's theorem gives uniform convergence of $`g_j`$ to $`\gamma`$. For every fixed $`j`$, the grid objective is eventually between $`g_{n,j}(b)`$ and the unrestricted $`\gamma_{n,b}`$ at every bandwidth. Apply (6) and unrestricted full-width uniform convergence, then let $`j\to\infty`$ to obtain (12). Thus the function values converge along every path whose cap tends to infinity, even when the two orders of limits select different unit thresholds. [Unrestricted uniform convergence](../full-width/README.md)
