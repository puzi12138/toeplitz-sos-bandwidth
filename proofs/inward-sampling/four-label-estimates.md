# Finite-order displacement forced by a Toeplitz unit plateau

**English** · [简体中文](four-label-estimates.zh-CN.md) · [Inward sampling theorem](README.md) · [Summed estimates and sampling](aggregate-sampling.md) · [Central derivative jump](central-cusp.md)

Let $`s_n`$ be the largest integer half-bandwidth at which the original coefficient-one Toeplitz Böttcher–Wenzel form is a real sum of squares. Let $`\gamma(a)`$ be the optimal continuous multiplier, with unit level $`[a_-,a_+]`$. Its dual uses positive trace-one operators on the real exterior square satisfying every Plücker relation. Write $`\gamma_r(a)`$ for the supremum over these operators of rank at most $`r`$.

## Statement

If the unit level has positive length, its left endpoint $`a_-`$ satisfies $`s_n\lt \lfloor a_- n-\rho n^{11/19}\rfloor`$ for all sufficiently large $`n`$. The last section proves this estimate using the physical four-label identity on a moving face. A separating dual at that very bandwidth needs rank at most $`C n^{16/15}`$. We first derive the estimates that require only the Fourier behavior of the central cusp.

**Theorem.** Suppose $`1/2\lt a\lt a'\lt 1`$ and $`\gamma(a)=\gamma(a')=1`$. There are $`\rho,\kappa,C\gt 0`$ such that, for every sufficiently large integer $`n`$, the half-bandwidth

```math
b_n=\lfloor an-\rho n^{5/9}\rfloor
```

admits a trace-one feasible dual of rank at most $`C n^{8/7}`$ and energy at least $`1+\kappa n^{-2}`$. In particular $`s_n\lt b_n`$. The continuous estimates are

```math
0\le 1-\gamma(a-h)\le C h^{9/2}\quad(0\lt h\ll1),\qquad
 0\le 1-\gamma_r(a)\le C r^{-7/4}\quad(r\ge1).
```

The constants may depend on the chosen optimal dual and the two radii. A nontrivial unit level satisfies the hypotheses at $`a=a_-`$, since the known lower bound on $`a_-`$ exceeds $`1/2`$. No uniformity as $`a'\downarrow a`$ is required. [Certified lower bound](../rational-bracket/README.md)

## The input characters and the projected high frequencies

Take a trace-one optimizer at $`a`$, with real antisymmetric Hilbert-valued column factor $`Z`$, and extend it by zero to the coefficient circle of length $`L\gt 4`$. The bounded cutoff Gram $`C`$ integrates $`H(s,t,u)`$ against $`Z(u,s+t-u)`$. Its signed length is the minimum of $`|x|`$ and $`1-|x|`$ over the four labels, times the sign factors, smooth cutoff and depth normalization. Let $`P_N`$ denote the coefficient projection through frequency $`N`$, $`Q_N=I-P_N`$. We use the established tail bound $`\|(I-P_N^{\otimes2})Z\|=O(N^{-3/2})`$ and the projected row equation on the wider band. Here are the two estimates sharpening the [aggregate and sampling proof](aggregate-sampling.md).

First consider the scalar input $`e_i(u)e_j(v)`$, where $`e_k`$ is the normalized character of frequency $`k`$. Pair the second output slot with $`e_m`$. Up to fixed normalization, the first row equals $`e_j(s)H_{\beta,\xi}(s)`$, where

```math
H_{\beta,\xi}(s)=\int H(s,t,u)e_\beta(t)e_\xi(u)\,dt\,du,\qquad
 \beta=j-m,\quad \xi=i-j.
```

Differentiate the physical kernel twice in $`s`$ before this integration. In each fixed chamber its second derivative is a bounded smooth density. The jumps of its first derivative are bounded densities on finitely many affine faces. Only $`s=0`$ can give a nonzero atom after projection to $`s`$. At $`|s|=1/2`$ a switch of the minimizing branches of this label would require every other folded length to equal $`1/2`$, a null set on the face. On each remaining face choose a constant tangent vector $`V`$ with $`ds(V)=1`$. Integration by parts along $`V`$ bounds the variation of the pushed-forward face density by its first derivatives and its boundary integral. Only this one derivative can hit the character $`e_\beta(t)e_\xi(u)`$. In the chamber interiors use $`\partial_s`$, which leaves the character fixed. Thus

```math
H_{\beta,\xi}''=A_{\beta,\xi}\delta_0+f_{\beta,\xi}\,ds,\qquad
 |A_{\beta,\xi}|\le C,\qquad \|f_{\beta,\xi}\|_{BV}\le C(1+|\beta|+|\xi|).
```

Let $`\psi(s)=|s|\chi(s)`$ for an even smooth cutoff equal to one near zero. After restoring $`e_j(s)`$, the atomic Fourier term at $`k`$ is proportional to $`(k-j)^{-2}`$. For $`|i|,|j|\le M\le N/2`$, $`|m|\le J`$, $`|k|\gt N`$, its difference from the corresponding multiple of $`\widehat\psi(k)`$ is $`O(M|k|^{-3})`$. The remaining coefficient is $`O((1+M+J)|k|^{-3})`$. This bound sums over all input modes with no dependence on their number: the dyadic square annulus of radius $`d`$ contributes $`O(d\cdot d^{-3/2})`$ to the sum of the column coefficient norms, and these contributions are summable.

For the second estimate let $`h=h_N`$ be the smooth high multiplier vanishing through $`N`$ and equal to one from $`2N`$ onwards. Put $`v=h^2\psi/\|h^2\psi\|`$, $`S=vv^{\ast}`$, $`D=h^2(I-S)h^2`$, and $`s=\|(I-S_1)h_1^2Z\|^2`$. The low input is $`Z_l=P_{\lfloor N/2\rfloor}^{\otimes2}Z`$. The aggregate proof gives, with the testing norm retained,

```math
|\langle C Z_l,D_1Z\rangle|
 \le C N^{-3/2}\sqrt{s}\,
 \big[M^{-1}+\sqrt M\,J^{-3/2}+N^{-1}\sqrt J(1+M+J)\big].
```

Indeed the input outside the $`M`$-square has mixed Fourier norm $`\sum_j\|Z_j(\cdot)\|_2=O(M^{-1})`$ after projection onto that outside part. The line Fourier bound costs $`O(N^{-3/2})`$. For the high second output the squared four-label contraction summed over both input indices is bounded by $`4\|Q_{J,1}Z\|^2`$ times the squared testing norm. Parseval in $`u`$ bounds the squared first-output tail summed over $`i`$ by $`CN^{-3}`$ for each $`j`$, producing the factor $`\sqrt M`$. In both terms $`\|D_1Z\|\le\sqrt{s}`$. For the low second output use $`\langle g,DZ\rangle=\langle(I-S)h^2g,(I-S)h^2Z\rangle`$ in the first slot. This annihilates $`\psi`$, retains $`\sqrt{s}`$, and costs $`O(N^{-5/2}\sqrt J(1+M+J))`$ by the preceding variation estimate. Take $`M=J=\lfloor N^{1/4}\rfloor`$. The three bracketed terms are $`O(N^{-1/4}),O(N^{-1/4}),O(N^{-5/8})`$.

## Absorbing the squared remainder

Write $`x=h_1^2Z`$, $`y=h_2^2Z`$, $`x_0=S_1x`$, $`y_0=S_2y`$. Then $`\|x-x_0\|=\|y-y_0\|=\sqrt{s}`$. The central row calculation gives a vector $`d`$ equal to half the derivative jump of $`Z(s,\cdot)`$ at zero, and

```math
x_0=v\otimes(\|h^2\psi\|d+O(N^{-2})),\qquad
 \|Q_Nd\|=O(N^{-3/8}).
```

Here $`\|h^2\psi\|\asymp N^{-3/2}`$. These estimates follow by averaging $`Z(s,\cdot)=s c_\pm+O(|s|^{3/2})`$ on the two intervals with $`|s|\in[N^{-3/4},2N^{-3/4}]`$ and testing the central cusp by the localized high multiplier. Hence $`\|Q_{N,2}x_0\|,\|Q_{N,1}y_0\|\le b_N=O(N^{-15/8})`$. In the expansion of $`\langle x,y\rangle`$, the two single projections each cost at most $`b_N\sqrt{s}`$; the pair $`x_0,y_0`$ may be projected to high frequencies in both slots and costs at most $`b_N^2`$. It follows that

```math
\|h_1h_2 Z\|^2=\langle x,y\rangle\le(\sqrt{s}+b_N)^2 .
```

Stationarity gives $`s=\langle CZ,D_1Z\rangle`$. For the input $`Z-Z_l`$ the high-window comparison in the [central cusp proof](central-cusp.md) gives an upper bound $`\mu\|h_1h_2Z\|^2+O(N^{-7/2})`$, with $`\mu=\gamma_{\mathbb C}(a')/2\lt 1`$. In detail, moving the high multipliers between slots costs $`O(N^{-1})\|Z-Z_l\|^2`$. Omitting the central rank-one term costs $`O(N^{-1/2})\|Z-Z_l\|^2`$ because its normalized first-coordinate packet has $`L^1`$ norm $`O(N^{-1/2})`$, and Young's inequality applies on the sum fiber. The real/complex high comparison costs another $`O(N^{-1})\|h_1h_2Z\|^2`$. Combining with the low estimate yields

```math
(1-\mu)s\le C N^{-7/4}\sqrt{s}+C N^{-7/2}.
```

Completing the square gives $`s=O(N^{-7/2})`$. Adding the $`O(N^{-2})`$ central-row error back and using $`h=1`$ beyond $`2N`$ proves

```math
\|Q_{N,1}(Z-\psi\otimes d)\|=O(N^{-7/4}).
```

Antisymmetry gives the transposed second-slot statement. Projection onto the first $`O(N)`$ restricted Fourier modes and the one extra profile $`\psi`$ loses marginal mass $`O(N^{-7/2})`$. The physical projection bound controls its normalized energy deficit by that mass and its exterior rank by $`O(N^2)`$. This gives the claimed $`r^{-7/4}`$ bound.

## Boundary mass, signed sampling and the dyadic criterion

At either old endpoint the derivative of the projected row has modulus $`O(h^{3/4})`$ under displacements of size $`h`$. The projected moving faces already have this bound by the aggregate strip estimate. The differentiated cusp has translation cost $`O(h)`$ after integration, by the $`L^1`$ translation bound for its derivative and Young's inequality. For the differentiated remainder the shell estimate just proved gives squared modulus bounded by

```math
C\sum_{j\ge0}2^{-3j/2}\min(1,2^{2j}h^2)\le C'h^{3/2}.
```

The other differentiated terms cost $`O(h)`$. The zero extension is zero with zero derivative on the exterior side, so the row norm at inward distance $`h`$ is $`O(h^{7/4})`$. The marginal mass on the two removed strips is $`O(h^{9/2})`$; physical compression proves the continuous assertion.

For the integer result apply the cusp-preserving coefficient map in the [sampling proof](aggregate-sampling.md) with $`K=\lfloor n/40\rfloor`$, $`M=\lceil D n^{4/7}\rceil`$. It is a real positive contraction fixing the $`M`$ low modes and the $`K`$-filtered cusp, with rank at most $`4M+2`$. The squared residual, and hence the continuous excess lost, is $`O(M^{-7/2}+K^{-3})`$. The signed grid correction has coefficient at least $`\pi^2/12`$. Choose $`D`$ sufficiently large to retain a fixed positive multiple of $`n^{-2}`$. Put $`h=a-b_n/n=\rho n^{-4/9}+O(n^{-1})`$. Since $`M^{-1}=o(h)`$, the leading crop cost is $`(C\rho^{9/2}+o(1))n^{-2}`$.

In the row comparison use $`\sigma=7/5`$: the kernel line coefficients $`O(|k|^{-2})`$ give a uniform $`H^\sigma`$ bound for every $`\sigma\lt 3/2`$, and the input and the cusp-preserving map satisfy the same bound. The other crop error is

```math
O\big((M^{-7/5}+n^{-1})(h+M^{-1})^{11/4}\big)=O(n^{-91/45})=o(n^{-2}).
```

The residual row error is also $`O(n^{-1})`$ for the chosen $`M`$. Take $`\rho\gt 0`$ sufficiently small. The retained trace tends to one and the normalized excess is at least $`\kappa n^{-2}`$, at exterior rank $`O(M^2)`$. These operations preserve all Plücker relations.

The deterministic cap $`\lceil n^{8/7}\log(n+1)\rceil`$ therefore selects $`a_-`$ without a plateau assumption. On a positive-length level use the preceding test at $`a_-`$; in the singleton case a finite strictly separating test at any fixed larger radius transfers with bounded rank. Below $`a_-`$ unrestricted tests eventually pass. On a positive-length plateau telescoping $`s_n/n\to a_-`$ on any fixed ray $`n=2^j m`$ also gives

```math
\limsup_{j\to\infty}\frac{s_{2n}-2s_n}{n^{5/9}}\ge(2-2^{5/9})\rho .
```

Indeed $`a_-n-s_n=\sum_{i\ge0}2^{-i-1}(s_{2^{i+1}n}-2s_{2^in})`$, and an eventual upper bound on all the increments can be summed. A one-sided $`o(n^{5/9})`$ bound on even one such ray would force $`a_-=a_+`$. Establishing it for the actual Toeplitz thresholds remains open.

## The physical four-label bound on a moving face

The fixed Toeplitz kernel gives a further joint conclusion. Under the hypotheses of the theorem, the exponents $`9/2,7/4,5/9,8/7`$ for contact, rank deficit, inward displacement and witness rank respectively can be replaced by

```math
19/4,\qquad 15/8,\qquad 11/19,\qquad 16/15 .
```

All four bounds hold with the same quantifiers, including the $`1+\kappa n^{-2}`$ normalized objective at the inward bandwidth. We give the two physical estimates that produce these exponents.

First the kernel obeys $`|H(s,t,u)|\le C\,\mathrm{dist}(u,0)`$ on its cutoff support. With $`w_N=h^2 v`$, the packet estimate gives $`\int\mathrm{dist}(u,0)|w_N(u)|\,du=O(N^{-3/2})`$ and $`\|w_N\|_2\le1`$. Apply Young's inequality to the weighted packet on each sum fiber to obtain $`\|C(w_Nw_N^{\ast}\otimes I)\|=O(N^{-3/2})`$. Its contribution against the tail input is $`O(N^{-9/2})`$. The other high-window errors remain $`O(N^{-4})`$. Taking $`M=J=\lfloor N^{3/8}\rfloor`$ in the low-input bound gives powers $`3/8,3/8,7/16`$. With $`b_N=O(N^{-15/8})`$, absorption gives $`s=O(N^{-15/4})`$. Since the central-row approximation error is $`O(N^{-2})`$, the one-slot norm after subtracting the cusp is $`O(N^{-15/8})`$.

Second, the projected moving-face term in the endpoint derivative is $`O(h)`$. Write $`s_0=\pm a`$, $`v_0=s_0+t-u`$, $`G(t,u)=\partial_sH(s_0+h,t,u)-\partial_sH(s_0,t,u)`$. Test its integrated output against a unit row $`e`$ in the closed row span. Off the crossed strips $`G=O(h)`$, and everywhere it is bounded. Any strip with nonzero $`u`$-normal has $`u`$-length $`O(h)`$ at each $`t`$, so boundedness of $`Z`$ gives the claim on that strip by integrating $`\|e(t)\|`$. All remaining strips restrict $`t`$ to a finite union of intervals of total length $`O(h)`$. For these use the identity

```math
\langle e(t),Z(u,v_0)\rangle
  =\langle e(u),Z(t,v_0)\rangle-\langle e(v_0),Z(t,u)\rangle .
```

It holds first for $`e(t)=\int f(x)Z(x,t)\,dx`$ by the full Plücker equations. The continuous representative of $`Z`$ permits pointwise testing in the other labels, by approximating point evaluations of these continuous expressions with smooth integrals. For fixed $`t`$, the right side has $`u`$-integral in absolute value at most $`2\|Z\|_\infty\sqrt L\,\|e\|_2`$, using invariance of measure under $`u\mapsto v_0`$. Integrating in the $`t`$-strip proves $`O(h)`$ uniformly on the dense set of rows, hence on its closure. A finite strip partition handles intersections with the same bounds. No point-evaluation operator on the entire closed row span is required.

The differentiated remainder now has squared modulus $`O(h^{7/4})`$ by the same dyadic sum, so the endpoint row is $`O(h^{15/8})`$. Its lost mass is $`O(h^{19/4})`$. In the final sampling argument choose $`M=\lceil D n^{8/15}\rceil`$, $`h=\rho n^{-8/19}+O(n^{-1})`$, and $`\sigma=149/100\lt 3/2`$. The squared filter error is $`O(M^{-15/4}+K^{-3})`$; the row comparison is $`o(n^{-2})`$ since

```math
\frac8{15}\frac{149}{100}+\frac{23}{19}
                  =2+\frac{37}{7125}\gt 2 .
```

The order of the choices $`D,\rho,n`$ is unchanged. This proves all four improved bounds. In particular $`\lceil n^{16/15}\log(n+1)\rceil`$ selects $`a_-`$ unconditionally, and an eventual one-sided $`o(n^{11/19})`$ upper bound for $`s_{2n}-2s_n`$ on one dyadic ray suffices to exclude positive plateau length. The hypotheses alone give neither that upper bound nor a numerical displacement of either limiting endpoint.
