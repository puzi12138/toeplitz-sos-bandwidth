# The rank needed to separate finite Toeplitz bands on a unit plateau

**English** · [简体中文](rank-rate.zh-CN.md) · [Endpoint results](README.md) · [Fixed-rank thresholds](rank-thresholds.md)

At a positive-length unit level of the continuous Toeplitz sum-of-squares multiplier, a finite dual of rank $`O(n^{4/3})`$ detects the strict discrete violation near the left endpoint. The proof gives a positive energy margin of order $`n^{-2}`$. It uses the decay of individual Fourier columns of the folded commutator kernel to reduce the dimension needed to retain that margin.

## The finite-order theorem

For real Toeplitz matrices of order $`n`$ and half-bandwidth $`b`$ let $`C_{n,b}`$ denote the Gram operator for half of the squared commutator norm in orthonormal diagonal coefficient coordinates. At continuum bandwidth $`a`$, use the coefficient space $`V_a=L^2([-a,a];\mathbb R)`$ and the operator with kernel $`f(s-t)/\sqrt{1-|s-t|}`$ on $`L^2(0,1)`$. Write $`C_a`$ for the corresponding Gram. A feasible dual $`D`$ on the coefficient exterior square is positive trace class and annihilates all Plücker Gram relations under the trace pairing. At trace one its energy is $`\operatorname{tr}(CD)`$. For coefficient vectors $`x,y`$ the original polynomial is $`2\|x\wedge y\|^2-\|[A(x),A(y)]\|_F^2`$, where $`A(x)`$ is the Toeplitz matrix with diagonal $`i`$ equal to $`x_i/\sqrt{n-|i|}`$. A finite dual of energy strictly above one separates this polynomial from the cone of sums of squares.

Let $`\gamma(a)`$ be the supremum of these continuous energies, $`[a_-,a_+]=\{a:\gamma(a)=1\}`$, and $`g_r(a)`$ the supremum restricted to rank at most $`r`$. For the grid let $`m_n(b)`$ be the smallest rank of a trace-one feasible dual of energy strictly above one, with value $`+\infty`$ if there is none. The unrestricted SOS bandwidth ratio converges to $`a_-`$. [Unrestricted selection theorem](../toeplitz-sos-threshold-selection.md) · [Fixed-rank thresholds](rank-thresholds.md)

**Theorem.** Suppose $`a_-\lt a_+`$. Fix a trace-one optimizer $`B`$ at $`a_-`$. There is $`K\lt \infty`$ such that for every fixed $`1/3\lt \epsilon\lt 1`$ and all sufficiently large $`n`$, the bandwidth $`b=\lfloor a_-n+n^\epsilon\rfloor`$ admits a feasible dual $`D_n`$ satisfying

```math
\operatorname{tr}D_n=1,\qquad \operatorname{rank}D_n\le K n^{4/3},\qquad \operatorname{tr}(C_{n,b}D_n)\ge 1+\frac{c_B}{2n^2} \ge 1+\frac{\pi^2}{24n^2}. \tag{1}
```

Here $`c_B`$ is the coefficient of the signed grid error for $`B`$. The constant $`K`$ is fixed before $`\epsilon`$ is chosen. For every sequence $`b_n/n\to x`$ with $`a_-\lt x\lt a_+`$, one therefore has $`m_n(b_n)\to\infty`$ and $`m_n(b_n)\le K n^{4/3}`$ for all sufficiently large $`n`$. On the continuum band, for every $`x\in[a_-,a_+)`$ there is $`C_x\lt \infty`$ with

```math
0\lt 1-g_r(x)\le C_x r^{-3/2} \qquad (r\ge r_x). \tag{2}
```

There is also a test inside the old bandwidth. For $`1/2\lt a\lt a'\lt 1`$ with $`\gamma(a)=\gamma(a')=1`$, there are $`\rho,\kappa,K'\gt 0`$ such that, for all sufficiently large $`n`$, bandwidth $`\lfloor an-\rho\sqrt n\rfloor`$ has a trace-one feasible dual of rank at most $`K'n^{4/3}`$ and energy at least $`1+\kappa n^{-2}`$. In particular on a positive-length unit level one can take $`a=a_-`$ (the established lower bound gives $`a_-\gt 1/2`$). The original polynomial then fails to be SOS even at $`b=\lfloor a_-n\rfloor`$ for all sufficiently large orders. The sign at this integer in the singleton case is open.

## The window comparison

For the proof first fix $`0\lt a\lt a'\lt 1`$ with $`\gamma(a)=\gamma(a')=1`$ and a trace-one optimizer $`B`$ on $`I_a=[-a,a]`$. Extend it by zero to the coefficient circle $`\mathbb T_\ell`$ of integer length $`\ell\gt 4`$. Regard $`Z=B^{1/2}`$ as a Hilbert-valued antisymmetric tensor using $`f\wedge g\mapsto(f\otimes g-g\otimes f)/\sqrt2`$. The $`L^2`$ norm of its columns is one. Let $`0\le\zeta\le1`$ be smooth, supported in $`(-a',a')`$ and equal to one near $`I_a`$. With $`\omega(s)=1-|s|`$ and $`\sigma(s,t)=\mathbf1_{s\gt 0\gt t}-\mathbf1_{t\gt 0\gt s}`$ the cutoff Gram integrates $`H(s,t,u)Z(u,s+t-u)`$ in $`u`$, where

```math
\begin{aligned} H(s,t,u)&=K_\zeta(s,t,u,s+t-u), \\ K_\zeta(s,t,u,v)&= \frac{\zeta(s)\zeta(t)\zeta(u)\zeta(v)\,\sigma(s,t)\sigma(u,v)} {2\sqrt{\omega(s)\omega(t)\omega(u)\omega(v)}} \min_{y\in\{s,t,u,v\}}\min\{|y|,1-|y|\}. \end{aligned} \tag{3}
```

The expression is zero outside the cutoff support and then periodized. Denote this operator by $`C_\zeta`$. Let $`\Pi_N`$ project onto tensor modes $`\max(|i|,|j|)\le N`$, and put $`h_N=\|(I-\Pi_N)Z\|_2^2`$. Choose smooth nonnegative even frequency windows $`l,h`$ with $`l^4+h^4=1`$, $`l=1`$ on $`[-1,1]`$, $`l=0`$ outside $`(-2,2)`$. Write $`L_N`$ for the coefficient Fourier multiplier $`l(k/N)`$. Let $`p_N,\tau_N`$ be the energy and trace of the pushforward of $`B`$ by $`\bigwedge^2(\zeta L_N)`$. This pushforward satisfies the Plücker constraints because each relation pulls back to one under a coefficient exterior square.

The real/complex comparison of the selection theorem splits $`C_\zeta`$ into the low-window Gram, half the Gram of its complex high-frequency window and a self-adjoint error $`\mathcal E_N`$. The high map is the real exterior square of $`\sqrt2\,\zeta P_+h(D/N)`$, where $`P_+`$ retains strictly positive modes. Its half energy is bounded by $`\mu=\gamma_{\mathbb C}(a')/2\lt 1`$ times the high trace. The low and high exterior traces sum to at most one. The comparison gives

```math
\|\mathcal E_N\|\le C/N,\qquad \Pi_N\mathcal E_N\Pi_N=0,\qquad \mathcal E_N\Pi_N=(I-L_N^{\otimes2})C_\zeta\Pi_N. \tag{4}
```

The identity follows since the high input vanishes on $`\Pi_N`$ and the low input weight is one there. Write $`e_N=\langle Z,\mathcal E_N Z\rangle`$ and $`t_N=\|L_N^{\otimes2}Z\|_2^2`$. The uncut high trace is at most $`1-t_N`$, the old energy is one, and $`p_N\le\tau_N\le t_N`$. Thus

```math
e_N\ge(1-\mu)(1-t_N)+(t_N-\tau_N)+(\tau_N-p_N), \qquad h_{2N}\le1-t_N. \tag{5}
```

The same Fourier comparison initially gives $`h_N=O(N^{-2})`$ and $`Z\in H^{3/4}(\mathbb T_\ell^2)`$. For example, (4) bounds $`e_N`$ by $`2CN^{-1}\sqrt{h_N}`$, and (5) gives the dyadic recurrence for the first bound. The dyadic shell sum then gives $`Z\in H^s`$ for every $`s\lt 1`$. [Fourier comparison and normalization](../toeplitz-sos-threshold-selection.md)

## Decay of the folded kernel and of the optimizer

On the coefficient three-torus, $`H`$ is Lipschitz and has bounded classical derivatives through order two inside each piece of a finite affine plane arrangement. In (3) the minimum changes its affine expression on finitely many such planes, the sign changes meet a zero of the numerator, and the cutoff keeps the denominator positive. For a coordinate unit vector $`e_j`$ and small $`|\eta|`$ this gives

```math
\|\nabla H(\,\cdot+\eta e_j)-\nabla H\|_2^2\le C|\eta|. \tag{6}
```

Segments crossing a face start in strips of total volume $`O(|\eta|)`$, on which the weak gradient is bounded. On the complement its change is $`O(|\eta|)`$. Periodic boundary faces can be included in the arrangement. Apply Parseval to $`\partial_s H`$ and average (6) over $`0\le\eta\le\ell/M`$. For $`|k_s|\ge M`$ the average of $`|e^{2\pi i k_s\eta/\ell}-1|^2`$ is at least $`2-1/\pi`$. Apply the same argument to $`\partial_t H`$. The two estimates give

```math
\sum_{\substack{\max(|k_s|,|k_t|)\ge M\\ k_u\in\mathbb Z}} |\widehat H(k_s,k_t,k_u)|^2\le C M^{-3}. \tag{7}
```

The matrix entry of $`C_\zeta`$ from the ordered Fourier mode $`(i,j)`$ to $`(\alpha,\beta)`$ is a fixed circle-length factor times $`\widehat H(\alpha-j,\beta-j,j-i)`$. This follows by inserting the phase $`j(s+t)+(i-j)u`$ of the input at $`(u,s+t-u)`$. For $`\max(|i|,|j|)\le N/4`$ each mode left by $`I-L_N^{\otimes2}`$ has $`\max(|\alpha-j|,|\beta-j|)\gt 3N/4`$. Equation (7) bounds the output norm of each such input column by $`CN^{-3/2}`$ uniformly in $`(i,j)`$. Apply the last identity in (4) to the entire antisymmetric input and then expand the scalar operator $`C_\zeta`$ in the ordered basis.

Put $`M=\lfloor N/4\rfloor`$. Cauchy–Schwarz in dimension two, using $`Z\in H^{3/4}`$, gives $`\sum_{\max(|i|,|j|)\le M}\|\widehat Z(i,j)\|\le C N^{1/4}`$. Apply the column estimate to $`\Pi_MZ`$. For $`(\Pi_N-\Pi_M)Z`$ the norm of its image under $`\mathcal E_N`$ is at most $`(C/N)\sqrt{h_M}=O(N^{-2})`$. Hence $`\|\mathcal E_N\Pi_NZ\|_2=O(N^{-5/4})`$. By the zero diagonal compression in (4),

```math
e_N\le 2\|\mathcal E_N\Pi_NZ\|_2\sqrt{h_N}+(C/N)h_N. \tag{8}
```

The initial bound $`h_N=O(N^{-2})`$ and (5), (8) now give $`h_N=O(N^{-9/4})`$. Summing dyadic shells yields $`Z\in H^{17/16}`$ because $`2(17/16)\lt 9/4`$. Since $`17/16\gt 1`$, the sum of the norms of **all** its Fourier coefficients is finite, by weighted Cauchy–Schwarz in dimension two. Repeating the column estimate with this full sum yields $`\|\mathcal E_N\Pi_NZ\|_2=O(N^{-3/2})`$. Thus

```math
h_{2N}\le C N^{-3/2}\sqrt{h_N}+C N^{-3}. \tag{9}
```

For $`v_j=2^{3j}h_{2^j}`$ this gives $`v_{j+1}\le 8C(\sqrt{v_j}+1)`$, so $`v_j`$ is bounded. Monotonicity of $`h_N`$ passes the estimate to every $`N`$. Substituting in (5) and (8) proves

```math
h_N+e_N+(1-\tau_N)+(\tau_N-p_N)=O(N^{-3}),\qquad Z\in H^s(\mathbb T_\ell^2)\quad(s\lt 3/2). \tag{10}
```

The Sobolev assertion follows by summing the final tail bound in dyadic shells. To obtain (2) at a fixed $`a_-\lt x\lt a_+`$, take $`a=a_-`$ and $`a'=x`$. The low-window test is supported in $`I_x`$. The range of $`\zeta L_N`$ has real dimension at most $`4N+1`$ and the pushed dual has rank at most $`\binom{4N+1}{2}`$. Normalize by its trace $`\tau_N\to1`$. Choosing $`N`$ comparable to $`\sqrt r`$ with $`\binom{4N+1}{2}\le r`$ bounds $`1-g_r(x)`$ by $`C_xr^{-3/2}`$. At every such $`x`$ the fixed-rank theorem gives $`g_r(x)\lt 1`$. [Strict crossing for finite rank](rank-thresholds.md)

## Compression on the original band

Fix $`C=C_a`$ and let $`K`$ be the kernel in (3) with all four cutoffs equal to one on $`I_a`$. Consider a finite-rank physical coefficient projection $`P`$ on $`L^2(I_a)`$. Put $`Q=I-P`$, $`s=\|(Q\otimes I)Z\|^2`$, $`W=(P\otimes Q)Z`$. Let $`Z_j`$ consist of the tensor sectors with exactly $`j`$ slots in $`Q`$, so $`Z_0=(P\otimes P)Z`$. Orthogonality and antisymmetry give $`\|Z_1\|^2=2\|W\|^2`$, $`s=\|W\|^2+\|Z_2\|^2`$ and $`\|Z_0\|^2\ge1-2s`$. Write $`\lambda=\langle CZ,Z\rangle=1`$. Stationarity under the feasible coefficient maps $`I+tQ`$, for both signs of $`t`$, yields

```math
\langle CZ,Z_1+2Z_2\rangle =\lambda(\|Z_1\|^2+2\|Z_2\|^2)=2\lambda s . \tag{10a}
```

The old–old to new–new term $`A=\langle CZ_0,Z_2\rangle`$ obeys $`|A|\le 2M\|W\|^2`$, where $`M=2a\|K\|_{\infty,I_a^4}`$. To verify this, first take a simple wedge $`z`$. Its projected coordinates satisfy

```math
z_0(s,t)z_2(u,v)=w(s,u)w(t,v)-w(s,v)w(t,u),\qquad w=(P\otimes Q)z .
```

Multiply by (3) on $`s+t=u+v`$. Interchanging $`u,v`$ in the second term makes the two integrals equal. In the first integral the mixed pairs $`(s,u),(t,v)`$ have respective differences $`d,-d`$. On these paired sections the row and column lengths are at most $`2a`$, so the reshuffled operator has norm at most $`M`$ by Schur's inequality and the isometry $`d\mapsto-d`$. For arbitrary square-integrable factors the one-slot coordinates $`s,t,u,s+t-u`$ pull null sets back to null sets in three variables, so the pointwise identity holds almost everywhere there. The fiber bounds make its integrals finite. Both sides define bounded wedge quadrics. Their difference vanishes on all simple wedges and pairs to zero with the feasible $`B`$. This proves the estimate for general $`Z`$. In particular

```math
|\langle CZ,Z_2\rangle|\le(2M+\sqrt2\|C\|)s .
```

Indeed the remaining pairing uses $`Z_1+Z_2`$, of norm at most $`\sqrt{2s}`$, and $`\|Z_2\|\le\sqrt{s}`$. Put $`Y=Z_1+Z_2`$. By $`C\succeq0`$, expansion of the energy of $`Z_0=Z-Y`$ and (10a) give, if $`2s\lt 1`$,

```math
0\le\lambda-\frac{\langle CZ_0,Z_0\rangle}{\|Z_0\|^2} \le\frac{(4\lambda+4M+2\sqrt2\|C\|)s}{1-2s}. \tag{10b}
```

Take $`P`$ to be the physical orthogonal projection onto the restrictions to $`I_a`$ of the real Fourier modes $`|k|\le N`$. This space has dimension at most $`2N+1`$. For each first-slot profile, the restriction of its circle Fourier projection is an admissible approximant there. The best-approximation property gives $`s\le h_N`$ after integration over the other variables. The normalized exterior pushforward has rank at most $`\binom{2N+1}{2}`$. For sufficiently large $`r`$, take the largest such $`N`$ within the budget $`r`$. Equations (10) and (10b) give $`0\le 1-g_r(a)\le C_Br^{-3/2}`$ on the old band itself. Increasing $`C_B`$ covers the remaining finite ranks. Since $`a\lt a'`$, strict crossing at finite rank gives $`g_r(a)\lt 1`$. Alternatively $`P`$ may select the first $`m`$ eigenvectors of $`\operatorname{Tr}_2 B`$. In that case (10b) uses exactly the tail sum of its marginal eigenvalues and costs rank at most $`\binom m2`$.

## The finite sampled dual

Keep $`B,a,a'`$ fixed. Take $`N=\lceil k n^{2/3}\rceil`$ for a fixed $`k\gt 0`$ so that eventually $`N\le n/20`$. Write $`Z_N=L_N^{\otimes2}Z`$. The grid coefficients of the factor at half-bandwidth $`\lfloor a'n\rfloor`$ are

```math
s_i=i/n,\qquad z_{ij}=n^{-1}\zeta(s_i)\zeta(s_j)Z_N(s_i,s_j). \tag{11}
```

This is an exterior-square pushforward, so $`zz^*`$ satisfies all Plücker equations. The mesh trace is $`\|z\|^2=\tau_N+O_m(n^{-m})`$ for each fixed $`m`$. Indeed, the coefficient degree differences are at most $`4N\le n/5`$ and the alias terms of the smooth multiplier $`\zeta^2`$ decay to every order on the $`\ell n`$-point grid. The signed quadrature identity in the selection theorem gives

```math
\langle C_{n,\lfloor a'n\rfloor}z,z\rangle=p_N+c_B n^{-2}+o(n^{-2}), \qquad c_B\ge\pi^2/12. \tag{12}
```

The coefficient is the same for every $`N(n)\to\infty`$ with $`N(n)\le n/20`$. The grid identity only uses the upper Fourier degree bound. The bilinear forms for the grid error after multiplication by $`n^2`$ are uniformly bounded on $`H^{21/40}\times H^{21/40}`$, and $`Z_N\to Z`$ in $`H^{21/40}`$. Thus the limit is the same as for $`N=\lfloor n/20\rfloor`$. More explicitly, writing $`q(u,v)=\sqrt2 Z(u,-v)/\sqrt{(1-u)(1-v)}`$ for positive magnitudes with zero extension and $`(\mathcal Rq)(u,v)=q(1-v,1-u)`$, the three grid-aligned creases give

```math
12c_B=\|q\|_2^2+ \left\|\int q(w,w)\,dw\right\|^2+ \langle q,\mathcal Rq\rangle. \tag{13}
```

The lower bound in (12) follows from the positive sine eigenfunction of the reflected kernel on each lag. Choose $`k`$ large enough that the upper bound for $`\tau_N-p_N`$ in (10) is at most $`c_B/(8n^2)`$. The uncropped energy exceeds trace by at least $`(7c_B/8+o(1))/n^2`$. The sampling map in (11) has coefficient rank at most $`4N+1`$, hence wedge rank at most $`\binom{4N+1}{2}\le K n^{4/3}`$. [Signed quadrature and its positive coefficient](../toeplitz-sos-threshold-selection.md)

For the exterior cut at $`\lfloor an+n^\epsilon\rfloor`$, the periodized kernel of $`L_N`$ satisfies $`|\Lambda_N(y)|\le C_m N(1+N\,\operatorname{dist}_{\mathbb T_\ell}(y,0))^{-m}`$. Every deleted row is at distance at least $`n^{\epsilon-1}`$ from the old support. The Hilbert–Schmidt norm of the deleted coefficient map is at most $`C_m N(1+Nn^{\epsilon-1})^{-m}`$ by summing the $`O(n)`$ rows with the sampling weight $`n^{-1/2}`$. For $`\epsilon\gt 1/3`$ this is $`o(n^{-2})`$ at sufficiently large fixed $`m`$. Exact integration of low Fourier squares on the grid and the bound on $`\zeta`$ make the coefficient maps contractions. The exterior square then changes by $`o(n^{-2})`$ in operator norm. Both trace and energy change by $`o(n^{-2})`$ since the finite Grams are bounded at this fixed proportional bandwidth. The final trace tends to one. Taking $`a=a_-`$ proves (1).

## Moving the cut inside the old band

Suppose $`1/2\lt a\lt a'\lt 1`$ with $`\gamma(a)=\gamma(a')=1`$. Put $`U(s)=Z(s,\cdot)`$ and $`W(s)=(C_\zeta Z)(s,\cdot)`$ in row $`L^2`$. Let $`E`$ be the closed linear span of the vectors $`\int f(s)U(s)\,ds`$. Stationarity of the extended optimizer under rank-one coefficient variations on $`I_{a'}`$ gives $`P_E W(s)=U(s)`$ on the entire circle. In this pairing the second output coordinate and both occupied input coordinates already lie in $`I_a`$. The remaining factor $`\zeta(s)`$ satisfies $`\zeta U=U`$, and both terms vanish off the larger band. [Stationary row equation](../toeplitz-bandwidth-shape.md)

Near $`s=\pm a`$ the row $`U`$ is $`C^{1,1/2}`$ in its $`L^2`$ norm. Indeed set $`A_s(u,t)=Z(u,s+t-u)`$. By (10) this is differentiable in $`s`$ as an $`L^2_{u,t}`$ vector. Its differentiated dyadic shell has squared mass $`O(2^{-j})`$, so translating its derivative by $`\eta`$ costs squared norm at most $`C\sum_{j\ge0}2^{-j}\min(1,2^{2j}|\eta|^2)\le C'|\eta|`$. For (3), the transverse $`(t,u)`$ linear parts of the four slots $`s,t,u,s+t-u`$ are respectively $`(0,0),(1,0),(0,1),(1,-1)`$. Distinct slots have different parts even up to sign. The possible walls depending only on $`s`$ lie at $`0,\pm1/2`$ or outside the cutoff, hence away from the two endpoints here. Each remaining wall sweeps transverse area $`O(|\eta|)`$. The difference of $`\partial_sH`$ is $`O(|\eta|)`$ off these strips and bounded on them. Since $`Z`$ is bounded by (10), the product derivative $`(\partial_s H)A_s+H\partial_s A_s`$ is $`1/2`$-Hölder in $`L^2_{t,u}`$. The derivative exists by bounded difference quotients away from the transverse null walls and strong differentiation of $`A_s`$. Integration in $`u`$ and projection onto $`E`$ preserve this regularity. The zero extension vanishes on the exterior side together with its first derivative. Thus

```math
\|U(s)\|_2\le C(a-|s|)^{3/2},\qquad |s|\le a. \tag{14}
```

Use (11) and remove the grid nodes $`S=\{i:|s_i|\gt b/n\}`$, with $`w=a-b/n\gt 0`$. Put $`g_i=(L_{N,1}Z)(s_i,\cdot)\in E`$ and $`d(x)=a-|x|`$ on $`I_a`$. The periodized low kernel satisfies

```math
n^{-1}\sum_{i\in S}|\Lambda_N(s_i-x)| \le C_m(1+N(d(x)-w)_+)^{-m},\qquad n^{-1}\sum_{i\in S}\|g_i\|^j \le C(w+N^{-1})^{3j/2+1}\quad(j=1,2). \tag{15}
```

For the first estimate, each annulus of width $`1/N`$ contains at most $`2(n/N+1)`$ grid points. Sum the Schwartz kernel bound from distance $`(d(x)-w)_+`$ onward. For the second, use Jensen's inequality for the absolute kernel, its bounded $`L^1`$ norm, and integrate $`d(x)^{3j/2}`$ against the first bound, splitting at $`d=w`$. The same squared-row bound for the exact $`U(s_i)`$ follows directly from (14), with $`n^{-1}`$ in place of $`N^{-1}`$. Exact sampling of the low Fourier square in the second slot bounds the factor mass deleted in either slot by $`C(w+N^{-1})^4`$.

Write $`C_n=C_{n,\lfloor a'n\rfloor}`$. The row energy obeys the following estimate uniformly in $`i`$

```math
n\sum_j\langle(C_nz)_{ij},z_{ij}\rangle =\langle U(s_i),g_i\rangle+O(N^{-5/4}+n^{-1})\|g_i\|. \tag{16}
```

To verify it, on each coordinate line the continuous piecewise $`C^2`$ kernel (3) has a uniformly bounded number of breakpoints and bounded total variation of its first derivative. Its one-variable Fourier coefficients are uniformly $`O((1+|k|)^{-2})`$, by two distributional differentiations. This gives a uniform $`H^{5/4}`$ bound in $`t`$. Multiplication by this scalar row is bounded on Hilbert-valued $`H^{5/4}`$, by the Fourier convolution estimate. Translation in the second input slot and Cauchy–Schwarz in $`u`$ give $`\sup_s\|(C_\zeta Y)(s,\cdot)\|_{H^{5/4}}\le C\|Y\|_{L^2_u H^{5/4}_v}`$, along with the corresponding $`L^2`$ bound. The mesh norm of an $`H^{5/4}`$ row $`f`$ is at most $`C(\|f\|_2+n^{-5/4}\|f\|_{H^{5/4}})`$ by grouping aliased frequencies.

Truncate $`H`$ in $`u`$ at degree $`\lfloor n/10\rfloor`$. Its uniform remainder is $`O(n^{-1})`$ by the line coefficient bound. The remaining fiber integrand with $`Z_N(u,s_i+s_j-u)`$ is integrated exactly on the $`\ell n`$ nodes because the tensor contributes degree at most $`4N`$. Since $`Z_N`$ is uniformly bounded, the difference between $`n\zeta(s_i)\zeta(s_j)(C_nz)_{ij}`$ and $`(C_\zeta Z_N)(s_i,s_j)`$ is $`O(n^{-1})`$. Replacing $`Z_N`$ by $`Z`$ in that row costs $`O(N^{-3/2}+n^{-5/4})`$ in mesh norm by (10) and the two row bounds. Pair $`W(s_i)`$ with $`L_Ng_i`$ on the mesh. Truncating $`W(s_i)`$ at degree $`\lfloor\ell n/4\rfloor`$ and using the mesh estimate bounds the difference from the integral by $`O(n^{-5/4})\|g_i\|`$. Moving $`L_N`$ to $`W(s_i)`$ then costs $`O(N^{-5/4})\|g_i\|`$. Since $`g_i\in E`$, stationarity gives (16).

Sum (16) over the removed $`i`$ with weight $`1/n`$. Estimate the main term by Cauchy–Schwarz and (14)–(15). Antisymmetry gives the identical estimate in the second slot. To count their intersection, decompose $`z=z_0+z_1+z_2`$ by the number of removed slots and put $`m=\|z_1+z_2\|^2`$. If $`i,j`$ are retained and $`k,l`$ removed, the Plücker relation rewrites $`\langle z_{ij},z_{kl}\rangle`$ as $`\langle z_{ik},z_{jl}\rangle-\langle z_{il},z_{jk}\rangle`$. Both reorganized matrices have $`O(n^{-1})`$ entries and $`O(n)`$ entries per row and column because $`i+j=k+l`$ fixes the last partner. Schur's bound therefore gives $`|\langle C_n z_0,z_2\rangle|\le C\|z_1\|^2`$. The other pairings with $`z_2`$ and the deleted self-energy are $`O(m)`$ by boundedness of $`C_n`$. The absolute change in energy minus trace at this cut is consequently at most

```math
C(w+N^{-1})^4+ C'(N^{-5/4}+n^{-1})(w+N^{-1})^{5/2}. \tag{17}
```

For $`b=\lfloor an-\rho\sqrt n\rfloor`$, one has $`\rho n^{-1/2}\le w\lt \rho n^{-1/2}+n^{-1}`$. The first term of (17) is at most $`(C\rho^4+o(1))n^{-2}`$, the second is $`O(n^{-25/12})`$. With $`k`$ already fixed as above, choose $`\rho\gt 0`$ so that $`C\rho^4\lt c_B/4`$. The retained trace tends to one. Normalizing gives a strictly positive excess $`\kappa n^{-2}`$ for all sufficiently large orders. Deleting rows in both slots is an exterior-square coefficient projection, so rank and feasibility have the required bounds.

## Rank growth and threshold selection

For $`a_-\lt x\lt a_+`$ and $`b_n/n\to x`$, either constructed witness at $`a=a_-`$ fits inside the grid band eventually. This proves the upper bound on $`m_n(b_n)`$. Each fixed rank $`r`$ has $`g_r(x)\lt 1`$ and its finite multiplier at $`b_n`$ tends to $`g_r(x)`$ by the fixed-rank theorem. Thus $`m_n(b_n)\to\infty`$. Its rate of divergence has no quantitative lower estimate here. On a positive-length plateau, a rank cap $`r(n)\ge K'n^{4/3}`$ suffices for the largest grid bandwidth passing the capped tests to have limiting ratio $`a_-`$, since it is at least the unrestricted threshold and below $`\lfloor a_-n-\rho\sqrt n\rfloor`$ for large $`n`$. On a singleton unit level every divergent rank cap selects that point. Thus a finite constant $`K_*`$ for this Toeplitz family suffices unconditionally whenever $`r(n)\ge K_*n^{4/3}`$ eventually. In the singleton case any $`K_*\gt 0`$ works. The argument gives no numerical value of $`K_*`$ in the positive-length case. In particular $`r(n)/n^{4/3}\to\infty`$ suffices. The numerical value of $`a_-`$ and the length of the unit level remain undetermined. [Fixed-rank limit theorem](rank-thresholds.md)
