# Simultaneous approximation under the signed correlation bound

**English** · [简体中文](density.zh-CN.md) · [Critical-band criteria](README.md) · [Occupation criteria](occupation.md)

Let the real coefficient space of a proper positive Toeplitz band be the sum of its infinite-dimensional sign spaces. A feasible state is a positive trace-one operator on their exterior square satisfying all Plücker equations. Use unit wedges, let $`R`$ be its one-slot reduced density, and put $`R_\pm=P_\pm R P_\pm`$. Write $`B_m`$ for the mixed block, identified with the positive-by-negative tensor product. For bounded real self-adjoint probes define

```math
\rho(B)=\sup_{X,Y}\frac{|\mathrm{tr}(B_m(X\otimes Y))|}{2\sqrt{\mathrm{tr}(R_+X^2)\mathrm{tr}(R_-Y^2)}} .
```

Omit zero denominators. For signed unit vectors $`x,y`$ put $`J_B(x,y)=\langle B(x\wedge y),x\wedge y\rangle/2`$, the occupation in ordered tensor coordinates. For a coefficient projection $`Q`$, $`t_j(Q)`$ is the probability that exactly $`j`$ slots are in its image. Every exact unit optimizer at a proper band $`a\lt 1`$ satisfies $`\rho(B)\le 7/(7+(1-a)^2)`$. [Signed-observable gap](signed-observables.md)

**Theorem.** In every trace-norm neighborhood of each feasible $`B_{\ast}`$ with $`\rho(B_{\ast})\le q`$, $`0\lt q\lt 1`$, there is a feasible $`B`$ with the same upper bound and all the following properties.

- Its quadratic form is strictly positive on each nonzero exterior vector. Every coefficient basis consequently has a complete occupation graph.
- For any two finite-dimensional signed spaces $`F_+,F_-`$, the quotient $`J_B(x,y)/(\langle Rx,x\rangle\langle Ry,y\rangle)`$ is unbounded for unit $`x\perp F_+`$ and $`y\perp F_-`$ in their respective sign spaces.
- There exist a faithful trace-class coefficient operator $`D`$ and constants $`s_0,c\gt 0`$ for this state such that $`t_1(Q)\ge c\,t_2(Q)`$ whenever $`\mathrm{tr}(QD)\le s_0`$. This applies eventually to every sequence $`Q\to0`$ strongly, including projections of infinite rank mixing the two signs.

The final construction gives $`t_2(Q)=o(t_1(Q))`$ uniformly as $`\mathrm{tr}(QD)\downarrow0`$ and achieves $`\rho(B)\lt q`$ for the same approximating state. [Uniform small-projection estimate](#vanishing-double-occupation-on-small-projections)

### Choice of a dominating sequence

Choose eigenbases $`p_i,q_i`$ for the two signed marginals of $`B_{\ast}`$. Each eigenvalue list can be dominated entrywise by a summable nonincreasing list, including all zero modes. In detail list positive modes in decreasing order and interleave kernel modes, consuming a kernel mode at most once before each positive mode until one list ends. The entry at index $`i`$ is bounded by the positive list at $`\max(1,\lfloor i/2\rfloor)`$ with zeros appended after its end. If the positive list is empty take the bound zero. Add the two majorants and a strictly positive summable decreasing sequence to get $`v_i`$. On $`I_h=\{2^h,\ldots,2^{h+1}-1\}`$ replace $`v_i`$ by $`v_{2^h}`$. The resulting list is summable since $`2^h v_{2^h}`$ is at most twice the sum on the preceding block for $`h\ge1`$. Normalize it to weights $`w_i`$ of sum one. Each block has one common weight $`w_I`$, and $`|I|w_I\to0`$.

Let $`D_+,D_-`$ be the diagonal operators with weights $`w_i`$ in the chosen bases and set $`D=D_+\oplus D_-`$. The original signed marginals are bounded above by constant multiples of $`D_\pm`$. Positivity of the full marginal gives $`R_{\ast}\le2(R_{*,+}\oplus R_{*,-})\le C D`$, even with cross-sign entries. Also $`\mathrm{tr}D=2`$ and $`\|D\|\lt 1`$.

### Perturbation inside the true cone

Let $`M`$ put mass $`w_i`$ on each projection onto $`p_i\wedge q_i`$. Regarding $`D_\pm`$ as zero on the opposite sign, set

```math
H=M+\Lambda^2D+k(\Lambda^2D_++\Lambda^2D_-),\qquad B_0=H/Z,\quad Z=\mathrm{tr}H.
```

Each term is a summable positive sum of projections onto simple wedges. The term $`\Lambda^2D`$ has trivial kernel. The mixed marginal of $`H_m`$ in either sign is $`2D_\pm`$, one copy from $`M`$ and one from $`D_+\otimes D_-`$. The complete marginal satisfies

```math
2R_{H,\pm}=2D_\pm+(1+k)(D_\pm-D_\pm^2).
```

Cauchy–Schwarz in the mixed state bounds the numerator by the geometric mean of the two mixed second moments. Thus $`\rho(B_0)\le2/[2+(1+k)(1-\|D\|)]`$. Choose $`k\ge0`$ large enough to make this at most $`q`$. For $`0\lt \epsilon\lt 1`$ define $`B=(1-\epsilon)B_{\ast}+\epsilon B_0`$. Applying Cauchy–Schwarz once more to the two summands gives $`\rho(B)\le q`$. Its trace distance from $`B_{\ast}`$ is at most $`2\epsilon`$, its kernel is trivial, and its marginal satisfies $`R\le C'D`$.

Take a block $`I`$ of dimension larger than $`\dim F_++\dim F_-`$. There is a unit real vector $`(u_i)_{i\in I}`$ for which $`x=\sum u_i p_i`$ and $`y=\sum u_i q_i`$ satisfy all the imposed orthogonality conditions. Each marginal is at most $`C'w_I`$ on these vectors. The $`M`$ term gives $`J_B(x,y)\ge\epsilon w_I\sum u_i^4/(2Z)\ge\epsilon w_I/(2Z|I|)`$. The resulting quotient is unbounded as $`|I|w_I\to0`$.

Finally put $`s=\mathrm{tr}(QD)`$. Summing the diagonal of $`\Lambda^2D`$ on the wedges crossing $`Q`$ in an adapted basis gives the single-occupation mass

```math
s(2-s)-\|(I-Q)DQ\|_{\mathrm{HS}}^2\ge s(2-s-\|D\|).
```

The inequality follows from $`D^2\le\|D\|D`$. Thus $`t_1(Q)\ge(\epsilon/Z)s(2-s-\|D\|)`$, while $`t_2(Q)\le\mathrm{tr}(QR)\le C's`$. One can take $`s_0=(2-\|D\|)/2`$. For strongly vanishing projections $`s\to0`$ by trace-class approximation. The constant in this comparison may deteriorate as $`B`$ approaches $`B_{\ast}`$.

### Scope at the threshold

Take $`B_{\ast}`$ to be an actual unit optimizer and $`q=7/(7+(1-a)^2)`$. The constructed states approach its energy and obey the exact same signed-observable bound. They also have unbounded joint-to-product ratios after finite-dimensional exclusions, satisfy the infinite four-cycle condition in every marginal eigenbasis, and obey the stronger single-occupation inequality above on escaping projections. Their energy is strictly below one because $`B_0`$ is a mixture of simple projections and the simple-wedge supremum on this proper band is strictly below one. These tests are therefore compatible with arbitrarily accurate approximation to a true optimizer. Exact optimality, including the exclusion of a finite-rank feasible summand on a nondegenerate plateau, remains a separate restriction. [Product correlation criterion](../plateau/correlations.md) · [Occupation on escaping projections](occupation.md)

### Vanishing double occupation on small projections

The state in the theorem can satisfy the stronger uniform limit

```math
\lim_{\delta\downarrow0}\ \sup_{0\lt \mathrm{tr}(QD)\le\delta} \frac{t_2(Q)}{t_1(Q)}=0 .
```

Here the supremum is over all orthogonal coefficient projections, including those that mix the signs. The denominator is positive for every sufficiently small positive $`\mathrm{tr}(QD)`$. The modulus may depend on the approximating state.

Start with the dyadic block masses $`b_h=|I_h|v_{2^h}`$ from the first construction. Choose $`u_h\uparrow\infty`$ slowly enough that $`\sum_h u_h b_h\lt \infty`$. For example, start level $`j`$ of a step sequence only once the remaining mass is at most $`2^{-2j}`$. Use the block-constant weights $`w_i=u_h v_{2^h}/\sum_\ell u_\ell b_\ell`$ on $`I_h`$ to define $`D_\pm,D`$. If $`F_m`$ projects onto both signs of the first $`m`$ blocks, then $`R_{\ast}\le C D`$ and $`F_m^\perp R_{\ast} F_m^\perp\le\eta_mD`$ with $`\eta_m\to0`$. This follows from the entrywise majorants on each sign and positivity of $`R_{\ast}`$ across the two signs. Put $`\alpha_h=\sqrt{|I_h|w_{I_h}}`$. Then $`0\lt \alpha_h\le1`$, $`\alpha_h\to0`$ and $`\alpha_h/(|I_h|w_{I_h})\to\infty`$.

Replace $`M`$ in $`H`$ by $`M_\alpha`$, with mass $`\alpha_h w_i`$ on each unit projection onto $`p_i\wedge q_i`$ for $`i\in I_h`$. Keep $`Z=\mathrm{tr}\,H`$, $`B_0=H/Z`$ and $`B=(1-\epsilon)B_{\ast}+\epsilon B_0`$. On each sign let $`A_\pm`$ act as $`\alpha_h I`$ on its $`h`$-th block. The mixed marginal $`U_\pm`$ and the contribution $`V_\pm`$ from pure wedges to the full doubled marginal are

```math
U_\pm=(I+A_\pm)D_\pm,\qquad V_\pm=(1+k)(D_\pm-D_\pm^2),\qquad 2R_{H,\pm}=U_\pm+V_\pm .
```

Indeed the matched wedges give $`A_\pm D_\pm`$ to the mixed marginal and the mixed part of $`\Lambda^2D`$ gives $`D_\pm`$. The pure contribution satisfies $`V_\pm\ge(1+k)(1-\|D\|)D_\pm\ge (1+k)(1-\|D\|)U_\pm/2`$. For each probe the mixed second moment divided by its total second moment is therefore at most $`\theta=2/[2+(1+k)(1-\|D\|)]`$. Mixed Cauchy–Schwarz gives $`\rho(B_0)\le\theta`$ and then $`\rho(B)\le q`$ upon choosing $`\theta\le q`$. The other two conclusions persist. The term $`\Lambda^2D`$ gives full support, while on the unit vector pair chosen in block $`I_h`$ the joint-to-product quotient is at least $`\epsilon\alpha_h/(2Z(C')^2|I_h|w_{I_h})`$, which tends to infinity. Here $`R_B\le C'D`$ as before.

For the double occupation estimate, let $`S`$ be any positive wedge operator with marginal $`R_S\le C D`$ and $`F_m^\perp R_SF_m^\perp\le\eta_m D`$. Write $`Y`$ for its Hilbert-valued antisymmetric square-root factor and $`s=\mathrm{tr}(QD)`$. Insert $`F_m+F_m^\perp`$ in the first slot of $`(Q\otimes Q)Y`$. The first term has norm at most $`\|QF_m\|\,\|(I\otimes Q)Y\|`$. The squared norm of the second is bounded by $`\mathrm{tr}(QF_m^\perp R_S F_m^\perp)`$. If $`d_m\gt 0`$ is the least eigenvalue of $`D`$ on $`F_m`$, then $`\|QF_m\|^2\le\mathrm{tr}(QF_m)\le s/d_m`$. Thus

```math
\sqrt{t_2(S,Q)/s}\ \le\sqrt C\,\|QF_m\|+\sqrt{\eta_m} \ \le\sqrt{Cs/d_m}+\sqrt{\eta_m}.
```

Taking first a sufficiently large $`m`$ and then sufficiently small $`s`$ proves $`t_2(S,Q)=o(s)`$ uniformly in $`Q`$. This applies both to $`S=B_{\ast}`$ and to $`S=M_\alpha`$. The full marginal of $`M_\alpha`$ is $`(A_+D_+\oplus A_-D_-)/2`$.

For each $`E\in\{D,D_+,D_-\}`$, exterior-square compression gives

```math
t_2(\Lambda^2E,Q) =\tfrac12\big[(\mathrm{tr}(QE))^2-\mathrm{tr}((QEQ)^2)\big] \le\tfrac12(\mathrm{tr}(QE))^2 .
```

In particular the contribution of the three exterior-square terms to $`t_2(H,Q)`$ is at most $`(1+k)s^2/2`$, since $`\mathrm{tr}(QD_+)+\mathrm{tr}(QD_-)=s`$. Meanwhile the unchanged $`\Lambda^2D`$ term still gives $`t_1(B,Q)\ge(\epsilon/Z)s(2-s-\|D\|)`$. These estimates prove the uniform limit and hence its assertion along every strongly vanishing sequence.

One may also require $`\rho(B)\lt q`$. Choose $`k`$ so that $`\theta\lt q`$. The inequalities $`R_{B_0,\pm}\ge D_\pm/(2Z)`$ and $`R_{B,\pm}\le C'D_\pm`$ show that each second moment for $`B_0`$ is at least $`1/(2ZC')`$ times the corresponding one for $`B`$. In the two-component Cauchy–Schwarz bound, the contribution of $`B_0`$ thus improves the upper bound $`q`$ by at least $`\epsilon(q-\theta)/(2ZC')`$.
