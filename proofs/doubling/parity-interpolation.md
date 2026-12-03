# Parity-preserving interpolation of a finite Toeplitz SOS witness

**English** · [简体中文](parity-interpolation.zh-CN.md) · [Doubling and endpoint tests](README.md)

Let $`s_n`$ be the largest half-bandwidth for which the real order-$`n`$ Toeplitz Böttcher–Wenzel form is SOS at coefficient one. Write $`\gamma(a)`$ for the continuous multiplier and $`[a_-,a_+]\subset(0,1)`$ for its unit level. The known limit is $`s_n/n\to a_-`$. All duals below are positive and satisfy every four-label Plücker equation. Energies use half the squared commutator norm. [Bandwidth limit and normalization](../toeplitz-sos-threshold-selection.md)

## Four finite evaluations of the same witness

Fix $`0\lt b`$ and $`b+2\lt n`$. Store the old raw nodal data as $`x=(x_i)_{|i|\le b}`$, so the old matrix has entry $`x_{u-v}/n`$, with zero extension. For $`c=0,1`$ define

```math
f_c^x(s)=\sum_{\substack{|i|\le b\\i\equiv c\pmod 2}}
                 x_i(1-|ns-i|/2)_+,\qquad q=(b+2)/n .
```

Each profile interpolates its own parity on a mesh of width $`2/n`$ and vanishes at $`\pm q`$. At order $`N=kn`$ use the actual real Toeplitz matrix

```math
X_{k,x}(u,v)=N^{-1} f_{(u-v)\bmod 2}^x((u-v)/N),\qquad 0\le u,v\lt N .
```

This recovers $`X_{1,x}`$ exactly, including the center diagonal. Its half-bandwidth is at most $`k(b+2)-1`$. Pushforward by the exterior square of this linear coefficient map preserves all Plücker equations and does not increase dual rank. Let $`C_k,D_k`$ denote its energy Gram and exterior metric pulled back to the original nodal coordinates. In particular $`D_k`$ is formed from the Frobenius inner products of the interpolated matrices.

**Theorem.** There are real symmetric matrix polynomials $`\mathcal C,\mathcal D`$ of degree at most three such that

```math
C_k=\mathcal C(k^{-2}),\qquad D_k=\mathcal D(k^{-2})
                 \quad(k=2,4,6,\ldots).
```

For a fixed nonzero feasible old dual $`B`$, set $`F_k=\mathrm{tr}[(C_k-D_k)B]`$ and $`p(z)=\mathrm{tr}[(\mathcal C(z)-\mathcal D(z))B]`$. Orders $`2n,4n,8n,16n`$ determine $`p`$ exactly, and

**(1)**

```math
p(0)=\frac{-F_2+84F_4-1344F_8+4096F_{16}}{2835}.
```

If $`p(k^{-2})\gt 0`$ at any even $`k`$, the original order-$`kn`$ problem fails to be SOS at half-bandwidth $`k(b+2)-1`$. If $`p(0)\ge0`$, then $`a_+\lt q`$, including in the equality case. The evaluations in (1) use the same $`B`$. Their Grams have rational entries in the raw nodal basis. The exact coarse value $`F_1`$ refers to the original order and is not needed in the interpolation on even $`k`$.

### Counting the four physical indices

Put $`k=2m`$. A bilinear entry of $`C_k`$ is a signed sum of terms on four physical indices $`(u,v,w,y)`$, with profile differences along edges $`u\to v,\ v\to w,\ u\to y,\ y\to w`$. For $`D_k`$ the graph has two disjoint doubled edges. Each term includes $`N^{-4}`$. Split every physical index into

```math
2mI+2r+\alpha,\qquad 0\le I\lt n,\quad 0\le r\lt m,\quad
                     \alpha\in\{0,1\}.
```

Fix all four coarse indices and parities. On an edge $`a\to b`$ the profile is $`f_c`$, $`c=(\alpha_a-\alpha_b)\bmod2`$. Its argument is

```math
\frac{I_a-I_b}{n}+
        \frac{r_a-r_b+(\alpha_a-\alpha_b)/2}{mn}.
```

The perturbation has magnitude $`\lt 1/n`$. Sorting by increasing $`r`$, then $`\alpha`$, then a generic fixed index priority chooses a single affine piece on each edge. At exact equality either piece gives the nodal value. On a fixed sorted permutation $`\pi`$, multiply each of the four sampled values by $`m`$. Their product $`P_\alpha`$ has total degree at most four in $`m`$ and the three consecutive residue differences $`w_i`$. Each factor is linear homogeneous in $`m`$ and its edge difference including the indicated half-parity shift. In particular

**(2)**

```math
P_\alpha(-m,-w)=P_{\mathbf 1-\alpha}(m,w).
```

Indeed complementation preserves $`c`$, the chosen affine side on the same $`\pi`$, and all coarse nodal values, while reversing every half-parity shift.

Let $`\epsilon_i`$ be the three descents of the lexicographic tie priorities $`(\alpha,\text{generic priority})`$ along $`\pi`$, expressed as zero-one indicators. Write $`d=\sum\epsilon_i`$. The gaps $`g_0=r_1`$, $`g_i=w_i-\epsilon_i`$ for $`1\le i\le3`$, and $`g_4=m-1-r_4`$ are nonnegative and sum to $`m-1-d`$. Expand the summand $`P_\alpha(m,g_{1:3}+\epsilon)`$ in terms $`m^h\prod_{i=0}^4\binom{g_i}{j_i}`$, with $`h+J\le4,\ J=\sum j_i`$. The simplex sum of the binomial product is $`\binom{m+3-d}{J+4}`$. This follows by taking the coefficient of degree $`m-1-d`$ in $`z^J/(1-z)^{J+5}`$. It also gives zero at positive $`m`$ for an empty simplex. Hence the sum has degree at most eight and vanishes at $`m=0`$.

At $`-m`$ the same binomial equals $`(-1)^J\binom{m+d+J}{J+4}`$, the sum of $`\prod_i\binom{-1-g_i}{j_i}`$ on $`\sum g_i=m-4+d`$. Thus the polynomial at $`-m`$ sums $`P_\alpha(-m,-\mathbf 1-g_{1:3}+\epsilon)`$ on the complementary simplex. Equation (2) turns it into $`P_{\mathbf1-\alpha}(m,g_{1:3}+\mathbf1-\epsilon)`$. Complementing the four parities and reversing the generic priorities reverses the entire tie order. Its descent indicators on this same permutation are exactly $`\mathbf1-\epsilon`$. Sum over all parities and permutations. Reversing the generic priorities redistributes only ties of identical physical residues $`2r+\alpha`$, where all profile values agree. The total polynomial is consequently even. Its degree is at most eight and its constant is zero. Dividing by $`(2n)^4m^8`$ leaves only $`1,m^{-2},m^{-4},m^{-6}`$, as claimed. Lagrange interpolation gives (1). [Related counting identity for ordinary nodal splines](step-certificate.md)

### Identifying the value at zero and testing equality

Let $`H_q`$ be the real coefficient space on $`(-q,q)`$ with metric $`\int(1-|s|)fg`$, and set

```math
U_0x=(f_0^x+f_1^x)/2,\qquad U_1x=(f_0^x-f_1^x)/2,
        \qquad Jx=(U_0x,U_1x).
```

On each fine edge the sampled profile is $`U_0x+(-1)^{u-v}U_1x`$. For fixed old $`n,b`$, let even $`k\to\infty`$ and split the four physical indices by parity. Each parity class gives the same four-dimensional limiting integral of the selected profiles. Averaging the four independent parities kills a term unless each vertex meets an even number of modulated edges. On the commutator four-cycle this allows just the empty set and the whole cycle. On the metric graph the two copies of each edge must receive the same choice, independently on the two pairs. Hence, with $`C_q`$ the continuous energy Gram on $`\Lambda^2H_q`$,

**(3)**

```math
\mathcal C(0)=\sum_{\nu=0}^1(\Lambda^2U_\nu)^{\ast}C_q(\Lambda^2U_\nu),
 \qquad \mathcal D(0)=(\Lambda^2J)^{\ast}(\Lambda^2J).
```

Each scalar parity Riemann sum converges since the profiles are continuous and the physical domain is compact. The map $`J`$ is injective, since $`f_0^x,f_1^x`$ together recover all old nodal values. Thus $`\mathrm{tr}[\mathcal D(0)B]\gt 0`$ for $`B\ne0`$.

Write $`B_\nu`$ for the pushforward by $`\Lambda^2 U_\nu`$. The metric trace in (3) is $`\mathrm{tr}B_0+\mathrm{tr}B_1`$ plus the nonnegative mixed-sector trace of the pushforward by $`\Lambda^2J`$. Only the two pure sectors contribute energy. If $`\gamma(q)\le1`$, each nonzero $`B_\nu`$ has energy strictly below its trace. For $`\gamma(q)=1`$ the strictness follows from the same-band stationarity argument for finite nodal splines. Briefly, equality gives $`Z(s,\cdot)=P_E(C_qZ)(s,\cdot)`$ for the normalized column rows and their closed span $`E`$, by varying one coefficient map in arbitrary rank-one directions. The physical kernel is Lipschitz on this proper band, vanishes at $`s=0`$, and has no active vertical derivative jump at nonzero $`s`$ on a set of positive $`(t,u)`$-measure. The normalized splines are Lipschitz, so differentiation under the two free variables gives a strongly $`C^1`$ row on each open half-band. The raw row is piecewise affine there and hence affine on the entire half-band. It vanishes at zero by the row equation and at the outer end by the profile construction, so it vanishes identically. This contradicts positive trace. A complete verification of the moving faces and nodal regularity is in the [same-band equality proof](step-certificate.md#finite-endpoint-and-doubling-criteria).

If both $`B_\nu`$ vanish, (3) has zero energy and strictly positive metric trace. Thus $`\gamma(q)\le1`$ always implies $`p(0)\lt 0`$. This proves the stated endpoint certificate.

## Testing the two pure channels separately

For a fixed nonzero source $`B`$, write $`E_\nu=\mathrm{tr}(C_qB_\nu)`$, $`T_\nu=\mathrm{tr}B_\nu`$, and $`T_{\rm mix}=\mathrm{tr}[\mathcal D(0)B]-T_0-T_1`$. Then

```math
\max_{\nu=0,1}(E_\nu-T_\nu)\ge0\quad\Longrightarrow\quad a_+\lt q .
```

In particular $`p(0)+T_{\rm mix}\ge0`$ suffices, since this expression is the sum of the two tested differences. The equality case uses the strict same-band spline inequality above. Both $`B_\nu`$ have positive trace. Indeed, the knots of the two parity spline spaces are disjoint. A function in their intersection has no derivative jumps and is affine on the line. Compact support forces it to vanish. Thus $`U_0,U_1`$ are both injective, as are their exterior squares.

These tests can be evaluated with the ordinary nodal Grams. Put $`\phi(x)=(1-|x|)_+`$. The exact identity $`\phi(x/2)=\phi(x)+[\phi(x-1)+\phi(x+1)]/2`$ gives the ordinary nodal values of $`U_\nu x`$ as

```math
y_j=\tfrac12 z_j+\tfrac14(z_{j-1}+z_{j+1}),\qquad z_j=(-1)^{\nu j}x_j ,
```

with the source extended by zero. Both maps have the same image among the ordinary fine knots $`-b-1\le j\le b+1`$. It consists precisely of those $`y`$ satisfying

```math
\sum_j(-1)^jy_j=0,\qquad \sum_j j(-1)^jy_j=0 .
```

The convolution annihilates both alternating moments by direct summation. The two moments are independent, and the target has two more coordinates than the injective source. This proves the image identity. For a selected source, apply each coefficient map to its exterior dual and use the ordinary four-order formula to recover each $`E_\nu-T_\nu`$ exactly. This allows a strict certificate even when the two-channel sum is negative. Whether this sign test succeeds along unboundedly many first failures is open.

## Preserving both limiting coefficient profiles

Let $`b_n/n\to a\in(0,1)`$ with $`\lambda=\gamma(a)\gt u_{\ast}`$, where $`u_{\ast}\lt 23/25`$ is the known high-frequency bound. Let $`B_n`$ be any normalized feasible duals whose energies tend to $`\lambda`$. For any choice of integers $`k_n\ge1`$, parity interpolation has unnormalized trace tending to one and energy tending to $`\lambda`$. The same limits hold at the polynomial intercept (3). No modulation symmetry or averaging of $`B_n`$ is required.

Indeed $`\omega(s)=1-|s|`$. In orthonormal shift coordinates the coefficient map at $`k`$ is

```math
(L_{n,k}u)_j=k^{-1/2}\!\sum_{\substack{|i|\le b_n\\ i\equiv j\ (2)}}
       (1-|j/k-i|/2)_+
       \sqrt{\omega(j/(kn))/\omega(i/n)}\,u_i .
```

On the infinite lattice the nonnegative hat coefficients in each row sum to one. In each fixed column their sum over $`j`$ is $`k`$: on the parity lattice the two weights at offsets separated by $`2k`$ add to one on each of the $`k`$ residue classes. Restricting to the old active labels can only decrease these sums. The square-root depth ratio differs from one by $`O_a(n^{-1})`$ on every nonzero coefficient. Jensen's inequality gives a uniform operator norm bound $`1+O_a(n^{-1})`$, including varying $`k`$.

On smooth normalized samples $`n^{-1/2}(-1)^{\nu i}\phi(i/n)`$ with compact support in the band interior, the output differs by $`O_\phi(n^{-1})`$ in $`\ell^2`$ from $`(kn)^{-1/2}(-1)^{\nu j}\phi(j/(kn))`$. The hats move the argument by at most $`2/n`$, and $`i,j`$ have the same parity. Thus the low and alternating profiles are both reproduced on the fine grid. For smooth exterior tests in either pure channel, the output is the usual fine-grid realization, with the original or alternating signs. Its metric and energy tend to the continuous ones. In the energy all four alternating signs cancel by exact conservation of the sum of the two shift labels. Fine Grams are uniformly bounded on any fixed larger proper band since their bounded normalized entries are $`O(1/(kn))`$ with $`O(kn)`$ entries in each row.

By two-channel reconstruction, the paired-cell isometric images of $`B_n`$ are relatively compact in trace norm. Every limit is $`tB_0^{\ast}\oplus0\oplus(1-t)B_1^{\ast}`$, with every nonzero component normalized to an optimizer at $`a`$. The paired-cell adjoints on smooth functions agree in $`\ell^2`$, up to $`O_\phi(n^{-1})`$, with the sampled profiles just used. Approximate the limit by finite sums of smooth pure-channel exterior tests, using the uniform operator bounds. The copied trace tends to $`t+(1-t)=1`$, and its energy to $`t\lambda+(1-t)\lambda=\lambda`$, uniformly along the chosen sequence of refinement factors. For the intercept use the same four fixed even evaluations and (1), for energy and trace separately. [Two-channel reconstruction, including a single unit point](../plateau/reconstruction.md)

In particular take $`b=s_n+1`$, the first nonsquare-sum bandwidth, and an exact maximizing dual at that bandwidth. Its actual coarse excess $`F_1`$ is positive. If $`p(1/4)\gt 0`$, then $`s_{2n}\le2s_n+4`$. If $`p(0)\ge0`$, then $`a_+\lt (s_n+3)/n`$. An unbounded sequence realizing this second condition would imply $`a_-=a_+`$. The trace and energy limits above apply to every such maximizing sequence since $`b/n\to a_-`$ and the coarse optimal energy tends to one. They determine the leading term only. Whether either finite excess has the required sign at the first failure remains open.
