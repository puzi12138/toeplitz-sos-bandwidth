# Inward motion of the Toeplitz SOS bandwidth on a unit interval

**English** · [简体中文](central-cusp.zh-CN.md) · [Inward sampling theorem](README.md) · [Summed estimates and sampling](aggregate-sampling.md)

## Statement

Let $`\gamma(a)`$ be the continuous real Toeplitz SOS multiplier at half-bandwidth ratio $`a`$. Its definition allows all Plücker Gram relations. Write $`\gamma_r(a)`$ for the dual supremum over positive trace-one feasible operators of rank at most $`r`$, and $`b_{\rm SOS}(n)`$ for the greatest half-bandwidth at which the original order-$`n`$ Böttcher–Wenzel polynomial is SOS.

**Theorem.** Suppose $`1/2\lt a\lt a'\lt 1`$ and $`\gamma(a)=\gamma(a')=1`$. Fix a trace-one optimizer $`B`$ at $`a`$. There are constants $`C,\rho,\kappa\gt 0`$, depending on the fixed bands and optimizer, such that

**(1)**

```math
\begin{aligned}
 0\le 1-\gamma(a-h)&\le C h^{49/12}\qquad(h\downarrow0),
\\  0\le 1-\gamma_r(a)&\le C r^{-37/24}\qquad(r\ge1).
 \end{aligned}
```

At every sufficiently large order $`n`$ there is a feasible dual of trace one, rank at most $`Cn^{4/3}`$, and energy at least $`1+\kappa n^{-2}`$ on the band

**(2)**

```math
b=\lfloor an-\rho n^{25/49}\rfloor .
```

Consequently $`b_{\rm SOS}(n)\lt b`$. The theorem applies to $`a=a_-`$ if the unit level $`[a_-,a_+]`$ has positive length. In this case $`(a_-n-b_{\rm SOS}(n))/\sqrt n\to+\infty`$.

The proof identifies the leading high-frequency contribution of a plateau optimizer in either coefficient variable. It is a jump in the first derivative at the central offset. After this term is removed, the squared Fourier tail is $`O_B(N^{-37/12})`$. Control of its pairing against the remaining moving folds uses the four-label Plücker equations at arbitrary dual rank.

## Rows and their column contractions

Use a coefficient circle of integer length $`L\gt \max(4,4a')`$ and extend the optimizer by zero. Its factor is an antisymmetric tensor $`Z(s,t)`$ with values in a real Hilbert space $`G`$ of columns. The convention $`(x\otimes y-y\otimes x)/\sqrt2`$ gives $`\|Z\|_2=1`$. Let $`F(x,y)\in G`$ be its bilinear contraction with coefficient vectors $`x,y`$, and $`E`$ the closed span of its rows $`F(x,\cdot)`$ in $`L^2(\mathbb T_L;G)`$. For $`v\in G`$ let $`T_v e`$ be the scalar row obtained by contracting $`e\in E`$ against $`v`$. Write $`P_M`$ for the coefficient projection to Fourier indices $`|k|\le M`$ and $`Q_M=I-P_M`$. Subscripts 1 and 2 on operators specify their tensor slot.

Every $`T_v:E\to L^2(\mathbb T_L)`$ is compact. Indeed for $`v=F(x,y)`$, on a dense row $`e=F(f,\cdot)`$ the four-label equation gives

**(3)**

```math
(T_v e)(g)=\langle e(x),F(g,y)\rangle-\langle e(y),F(g,x)\rangle .
```

Here $`e(x)`$ means contraction against the vector $`x`$. Each map $`g\mapsto F(g,y)`$ is Hilbert–Schmidt; $`e\mapsto e(x)`$ is bounded with norm at most $`\|x\|`$. Thus $`T_v`$ is Hilbert–Schmidt on the linear span of such $`v`$. This span is dense in the occupied column space and $`\|T_v-T_w\|\le\|v-w\|`$. In particular for unit $`x,y`$,

**(4)**

```math
\|Q_J T_{F(x,y)}\|_{E\to L^2}\le 2\|Q_{J,1}Z\|.
```

To see the quantitative bound, apply (3) to the high first-coordinate projection of $`g\mapsto F(g,y)`$; its Hilbert–Schmidt norm is at most $`\|Q_{J,1}Z\|\|y\|`$. The other term has the same estimate. The real argument extends to Fourier calculations by complexification, or by splitting into sine and cosine modes, with fixed absolute factors.

Choose a real smooth cutoff $`\zeta`$, one near $`[-a,a]`$ and supported in $`(-a',a')`$. The natural Gram $`C=C_\zeta`$ includes one cutoff in each of its four slots. Its row integrates $`H(s,t,u)Z(u,s+t-u)`$ in $`u`$, where $`v=s+t-u`$ and

```math
H(s,t,u)=\frac{\sigma(s,t)\sigma(u,v)\min_{x\in\{s,t,u,v\}}\{|x|,1-|x|\}}
 {2\sqrt{(1-|s|)(1-|t|)(1-|u|)(1-|v|)}}\,
 \zeta(s)\zeta(t)\zeta(u)\zeta(v).
```

Here $`\sigma(s,t)`$ is $`1`$ for $`s\gt 0\gt t`$, $`-1`$ for $`t\gt 0\gt s`$, and zero otherwise. The cutoff removes singular denominators and periodization does not change the physical sum constraint. The earlier row and Fourier estimates give

**(5)**

```math
U(s):=Z(s,\cdot)=P_E(CZ)(s,\cdot),\qquad
 \|(I-P_N^{\otimes2})Z\|^2=O_B(N^{-3}),\qquad
 Z\in H^\sigma\quad(\sigma\lt 3/2).
```

The row equation on the whole circle uses optimality on the larger band. The continuous two-variable representative of $`Z`$ is bounded. For every bounded real self-adjoint coefficient map $`D`$, (5) gives $`\langle CZ,D_1Z\rangle=\langle Z,D_1 Z\rangle`$, because the rows of $`D_1Z`$ still belong to $`E`$. [Fourier estimates, projection and sampling](../endpoints/rank-rate.md) · [Detailed inward estimates](../endpoints/rank-rate.md#moving-the-cut-inside-the-old-band)

## The central derivative jump

Let $`H_N`$ be the established smooth even real high Fourier window, zero at $`|k|\le N`$ and one at $`|k|\ge 2N`$. In this section write $`h=H_N`$. Take $`\psi(s)=|s|\chi(s)`$ with an even smooth cutoff $`\chi`$ supported in a chart centered at zero and equal to one near zero. Set

**(6)**

```math
v_N=h^2\psi/\|h^2\psi\|,\qquad S_N=v_Nv_N^{\ast},\qquad
 w_N=h^2v_N,\qquad D_N=h^2(I-S_N)h^2 .
```

There is a $`c_L\ne0`$ such that $`\widehat\psi(k)=c_L k^{-2}+O_m(|k|^{-m})`$ for every $`m`$ and $`k\ne0`$, by differentiating twice. Thus $`\|h^2\psi\|\asymp N^{-3/2}`$. For $`z_N=v_N,w_N`$ and $`\alpha\ge0`$,

**(7)**

```math
\int \mathrm{dist}(s,0)^\alpha|z_N(s)|\,ds=O_\alpha(N^{-\alpha-1/2}).
```

The leading Fourier coefficients are a bounded constant times $`N^{-1/2}m(k/N)`$, with $`m(x)=h_1(x)^j/x^2,\ j=2,4`$, where $`h_1`$ is the fixed window symbol. All its derivatives are integrable. The rapidly decaying inverse transform and periodization prove (7); the remaining Fourier coefficients give arbitrarily high inverse powers of $`N`$ in sup norm.

In strong row norm,

**(8)**

```math
U(s)=s c_\pm+O_B(|s|^{3/2})\quad(s\to0^\pm),\qquad
 d=(c_+-c_-)/2,\qquad \|Q_N d\|=O_B(N^{-3/8}).
```

Indeed $`H(s,t,u)/s`$ is bounded and has a one-sided limit for almost all $`(t,u)`$. On the cutoff support the depths $`1-|x|`$ are bounded below. Exclude strips where another slot at $`s=0`$ has magnitude at most $`2|s|`$; their total area is $`O(|s|)`$. Off the strips the minimizing length is $`|s|`$, signs stay constant, and the normalized kernel differs from its one-sided limit by $`O(|s|)`$. On the strips use boundedness of $`Z`$, and for translating the input use its $`L^2`$ first derivative from (5). Integration in $`u`$ and projection give the first estimate. Average that estimate for $`s\in[\ell,2\ell]`$ or its reflection. From $`\|Q_{N,2}Z\|=O(N^{-3/2})`$ one gets $`\|Q_N c_\pm\|\le C(\ell^{1/2}+N^{-3/2}\ell^{-3/2})`$; choose $`\ell=N^{-3/4}`$.

Combining (7)–(8), and testing the linear smooth local term against the high window, yields

**(9)**

```math
z_N^0:=\int w_N(s)U(s)\,ds
          =\|h^2\psi\|d+O_B(N^{-2}),\qquad
          \|Q_N z_N^0\|=O_B(N^{-3/2-3/8}).
```

The coefficient of $`d`$ here is exactly $`\langle w_N,\psi\rangle=\|h^2\psi\|`$.

## The low input paired with a high output

Put $`Z_\ell=P_{\lfloor N/2\rfloor}^{\otimes2}Z`$, $`Z_t=Z-Z_\ell`$. We prove

**(10)**

```math
|\langle CZ_\ell,D_{N,1}Z\rangle|=O_B(N^{-3-1/12}).
```

Let $`M=\lfloor N^{1/8}\rfloor,\ J=\lfloor N^{2/9}\rfloor,\ Y=P_M^{\otimes2}Z`$. Three estimates suffice.

First, $`\|Q_{N,1}C(Z_\ell-Y)\|\le C N^{-3/2}\|Z_\ell-Y\|_{H^{3/4}}`$. For every fixed pair of other coordinates the cutoff chamber kernel has Fourier coefficients in the remaining variable bounded by $`C(1+|k|)^{-2}`$: its second distributional derivative on a line has uniformly bounded variation as a measure. Write the input as $`\sum_m F_m(u)e_m(v)`$, $`|m|\le N/2`$. An output first-coordinate frequency above $`N`$ requires a kernel frequency above $`N/2`$. The squared coefficient tail is $`O(N^{-3})`$, and Fourier Cauchy–Schwarz gives $`\sum_m\|F_m\|_2\le C\|Z_\ell-Y\|_{H^{3/4}}`$. Equation (5) bounds the latter by $`CM^{-3/4}`$ by dyadic summation. Since $`D_{N,1}Z`$ has only first high frequencies and norm $`O(N^{-3/2})`$, the error multiplied by $`N^3`$ is $`O(M^{-3/4})`$.

Second, expand $`Y`$ in its $`O(M^2)`$ scalar tensor Fourier modes. Their column coefficients are $`F(e_i,e_j)`$, with conjugations according to the Fourier convention. For each scalar mode the same first-coordinate leakage is $`O(N^{-3/2})`$ uniformly for its two indices up to $`M`$. The rows of $`D_{N,1}Z`$ belong to $`E`$, so (4) and (5) show that the contribution with second output frequencies above $`J`$, multiplied by $`N^3`$, is $`O(M^2J^{-3/2})`$.

Third, for $`|m|\le J`$ let $`g_m(s)=\int(CY)(s,t)\overline{e_m(t)}\,dt`$. We claim

**(11)**

```math
g_m''=A_m\delta_0+f_m(s)\,ds,\qquad
    \|A_m\|+\|f_m\|_{BV}\le C(1+M)(1+M+J)^3 .
```

The integrand before integration in $`u,t`$ is continuous, smooth on finitely many fixed affine chambers, and its derivatives through order three there satisfy the right side. This uses $`\|\partial^jY\|_\infty\le C_j(1+M)^{j+1}`$ by Cauchy–Schwarz over its two mode indices. The second $`s`$-derivative consists of bulk terms and face measures from jumps of the first derivative. A bulk term has pushed-forward derivative of bounded total variation by integration by parts along $`\partial_s`$ in its polytope. For a face whose normal has a nonzero $`(t,u)`$ part, pick a constant tangent vector on that face with $`s`$-component one. Integration by parts in the face bounds the derivative of the pushed-forward density by an area term and a boundary-length term. There are finitely many such faces and the same derivative bound controls all terms. The transverse linear parts of $`s,t,u,s+t-u`$ are distinct even up to sign. A face contained in a single $`s`$-level can therefore arise only from $`s=0`$ or $`|s|=1/2`$. At $`|s|=1/2`$ the switch between magnitude and depth can be minimizing only when the other three magnitudes are also $`1/2`$, a set of zero area on that face. Thus only $`s=0`$ can produce an atom. This proves (11), including for column-valued integrands.

The $`k`$-th Fourier coefficient of $`g_m`$ consequently equals $`a_m k^{-2}+O((1+M)(1+M+J)^3|k|^{-3})`$ for $`k\ne0`$. Subtract the corresponding multiple of $`\psi`$; $`D_N\psi=0`$. The $`\ell^2`$ tail of $`k^{-3}`$ gives the norm bound $`C(1+M)(1+M+J)^3N^{-5/2}`$ after applying $`D_N`$. Pair against the first high tail of $`Z`$, of norm $`O(N^{-3/2})`$, and combine the $`O(J)`$ second frequencies by Cauchy–Schwarz. This third contribution, multiplied by $`N^3`$, is $`O(\sqrt J(1+M)(1+M+J)^3/N)`$. The three savings are $`N^{-3/32}`$, $`N^{-1/12}`$, and $`N^{-7/72}`$, proving (10).

## The Fourier remainder after the central term

Set $`s_N=\langle Z,D_{N,1}Z\rangle=\|(I-S_{N,1})h_1^2Z\|^2`$, now writing $`h_i`$ for $`h=H_N`$ in slot $`i`$. The established window commutation estimate is

```math
\|C h_1^4-(h_1h_2)C(h_1h_2)\|=O(N^{-1}).
```

Applied in quadratic pairing to $`Z_t`$, whose squared norm is $`O(N^{-3})`$, the cost is $`O(N^{-4})`$. Replacing $`h_1^4`$ by $`D_{N,1}`$ there costs $`O(N^{-7/2})`$. Indeed $`h^4-D_N=w_N w_N^{\ast}`$, and $`\|C(w_N w_N^{\ast}\otimes I)\|\le C'\|w_N\|_1\|w_N\|_2=O(N^{-1/2})`$. For the latter inequality, the image of $`w_N(u)g(v)`$ is pointwise bounded by a constant times $`(|w_N|*\|g\|)(s+t)`$; use Young's inequality. Both $`D_{N,1}`$ and $`h_1h_2`$ kill $`Z_\ell`$. Thus (5) and (10) give

**(12)**

```math
s_N=\langle C(h_1h_2 Z),h_1h_2 Z\rangle+O_B(N^{-3-1/12})
          \le \mu\|h_1h_2 Z\|^2+O_B(N^{-3-1/12}),
```

where $`\mu=\gamma_{\mathbb C}(a')/2\lt 1`$. For the inequality, use the established positive/negative high-frequency split: the degree-$`N`$ kernel approximation costs $`O(N^{-1})\|h_1h_2 Z\|^2=O(N^{-4})`$. The isometry $`\sqrt2P_+`$ on real zero-mean inputs and the contractive physical cutoff bound the realified-complex exterior trace by $`\|h_1h_2 Z\|^2`$. [Real and complex window identities](../toeplitz-sos-threshold-selection.md)

Write $`x=h_1^2Z,\ y=h_2^2Z`$, both of norm $`O(N^{-3/2})`$. Their inner product is $`\|h_1h_2 Z\|^2`$. The first-slot projection $`S_{N,1}x=v_N\otimes z_N^0`$ has second high part $`O(N^{-3/2-3/8})`$ by (9), whereas $`y`$ is high in the second slot. Their pairing therefore costs $`O(N^{-3-3/8})`$. By antisymmetry the same holds for the term with $`S_{N,2}y`$, and likewise for the term with both projections because $`S_{N,2}y`$ is high in its second slot. The remaining pairing is at most $`s_N`$ by Cauchy–Schwarz and symmetry. Hence (12) implies $`s_N=O_B(N^{-3-1/12})`$. Formula (9) now recovers the removed component, giving the partial tail bound

**(13)**

```math
\|Q_{N,1}(Z-\psi\otimes d)\|=O_B(N^{-3/2-1/24}).
```

Here $`h=1`$ past $`2N`$, and a fixed factor two in the cutoff is immaterial. In the second slot antisymmetry yields the same bound after subtracting $`-d(s)\psi(t)`$.

For the rank conclusion in (1), project physical coefficients on $`[-a,a]`$ onto the restrictions of all modes up to $`N`$ together with the single function $`\psi`$. By (13) and best approximation, its missed one-slot squared mass is $`O_B(N^{-37/12})`$. The previously proved physical projection estimate bounds its normalized energy deficit by a constant times that mass at an exact optimizer. The exterior rank is at most $`\binom{2N+2}{2}`$. Choosing the largest allowed $`N`$ proves the stated rank rate. [Projection estimate](../endpoints/rank-rate.md)

## Moving folds at the boundary

Fix $`s_0=a`$ or $`-a`$, put $`\eta=|s-s_0|`$, and write $`A_s(u,t)=Z(u,s+t-u)`$, $`K_s(u,t)=H(s,t,u)`$. The established row differentiation at these endpoints gives that $`(CZ)'(s,\cdot)`$ integrates $`K_s'A_s+K_s A_s'`$ in $`u`$. Terms containing $`K_s-K_{s_0}`$ or $`A_s-A_{s_0}`$ cost $`O(\eta)`$ in $`L^2_{u,t}`$ using the Lipschitz kernel and (5). We bound the other terms after row projection.

For $`(K_s'-K_{s_0}')A_{s_0}`$, the changing jumps lie on transverse strips of area $`O(\eta)`$, and the change off those strips is $`O(\eta)`$. Indeed the only potentially fixed $`s`$-levels are $`0,\pm1/2`$, away from the chosen endpoint. The dyadic two-variable Fourier sup bound from (5) gives $`\|Z-P_M^{\otimes2}Z\|_\infty\le C_B M^{-1/2}`$: a square shell at scale $`2^j`$ has sup norm at most $`C2^j`$ times its $`L^2`$ norm. The replacement therefore costs $`O_B(M^{-1/2}\sqrt\eta)`$. For each of the $`O(M^2)`$ remaining modes, the scalar row $`k(t)`$ after integration in $`u`$ satisfies $`\|k\|_1\le C\eta,\ \|k\|_2\le C\sqrt\eta`$. Thus $`\|P_J k\|_2\le C\sqrt J\,\eta`$. In pairing the higher part with any unit vector of $`E`$, use (4) for its column $`F(e_i,e_j)`$. The full projected term is bounded by

```math
C_B\sqrt\eta\,\big[M^{-1/2}+M^2J^{-3/2}+M^2\sqrt{J\eta}\big]
       =O_B(\eta^{1/2+1/20}),
```

on taking $`M=\lfloor\eta^{-1/10}\rfloor,\ J=\lfloor\eta^{-1/5}\rfloor`$.

For $`K_{s_0}(A_s'-A_{s_0}')`$, use the second-slot version of (13). Its remainder has derivative with squared mass $`O_B(2^{-(1+1/12)j})`$ on each dyadic shell in that slot. Multiply by $`O(\min(1,2^{2j}\eta^2))`$ and sum. The translated difference has norm $`O_B(\eta^{1/2+1/24})`$. The central contribution has the form $`-d(u)(\tau_{s-s_0}\psi'-\psi')(v)`$, $`v=s_0+t-u`$. Away from the jump swept through zero the scalar difference is $`O(\eta)`$; on the swept interval $`|v|\le\eta`$ the kernel itself is bounded by $`C|v|`$. Thus the central contribution costs $`O_B(\eta)`$ even before integration and projection. Applying (5) and then integrating the derivative from the endpoint gives

**(14)**

```math
\|U'(s)-U'(s_0)\|\le C_B\eta^{1/2+1/24},\qquad
        \|U(s)\|\le C_B\eta^{37/24}.
```

Both $`U`$ and its first derivative vanish on the exterior side by (5) and zero extension.

## Consequences for the true multiplier and finite orders

Set $`p=37/24`$. The missed one-slot squared mass when deleting both boundary strips of width $`h`$ is $`O_B(h^{2p+1})=O_B(h^{49/12})`$ by (14). The physical projection estimate gives the first inequality of (1).

For the grid use the established cutoff $`N=\lceil D n^{2/3}\rceil`$ with $`D`$ fixed sufficiently large. Before the bandwidth crop, positive signed quadrature gives energy minus trace at least $`c_B n^{-2}`$; the trace tends to one and the rank is $`O_B(n^{4/3})`$. A boundary row bound $`C_B\,\mathrm{dist}(s,\partial I_a)^p`$ gives a crop cost at most

**(15)**

```math
C_B(h+N^{-1})^{2p+1}
        +C'_B(N^{-5/4}+n^{-1})(h+N^{-1})^{p+1},
```

where $`h=a-b/n`$. For clarity, the smooth Fourier kernel summed over deleted rows has a rapid tail past their distance to the old support. Integrating against the first and second powers of the boundary row bound gives the respective powers $`p+1`$ and $`2p+1`$ in (15). The row-energy quadrature differs from its stationary continuum pairing by $`O_B(N^{-5/4}+n^{-1})`$ times the singly filtered row norm. On the intersection of the two deleted strips the four-label transfer bounds the old-to-double-deleted pairing by a constant times the lost single-coordinate squared mass. These estimates hold at every fixed $`p`$ used here. Both sampling and cropping are exterior squares of real coefficient maps and preserve all Plücker constraints. [Complete grid estimates](../endpoints/rank-rate.md#moving-the-cut-inside-the-old-band)

For the integer in (2), $`h=\rho n^{-24/49}+O(n^{-1})`$. The first term of (15) is at most $`(C_B\rho^{49/12}+o(1))n^{-2}`$. The second is $`O_B(n^{-5/6-61/49})=o(n^{-2})`$. Choose $`\rho`$ sufficiently small to retain a strictly positive fraction of the sampling excess. The cropped trace tends to one, proving (2).

Finally let $`s_n=b_{\rm SOS}(n)`$. If the unit interval has positive length, then along each fixed dyadic sequence $`n=2^j m`$,

```math
\limsup_{j\to\infty}\frac{s_{2n}-2s_n}{n^{25/49}}
       \ \ge\ (2-2^{25/49})\rho .
```

The identity $`a_-n-s_n=\sum_{i\ge0}2^{-i-1}(s_{2^{i+1}n}-2s_{2^in})`$ follows by telescoping and the known limit $`s_n/n\to a_-`$. This identity and (2) give the claim. A one-sided $`o(n^{25/49})`$ bound for these increments along any one such sequence would rule out a unit interval of positive length. Whether the unit level has positive length and the exact value of $`a_-`$ remain open.
