# Positive mixed deficit in three-by-five Toeplitz restrictions

**English** · [简体中文](deficit.zh-CN.md) · [Three-by-five theorem](README.md)

Let $`E,F`$ be real profile spaces of dimensions three and five in the Toeplitz depth metric. The three-by-five theorem excludes strict separators in every nonoverlapping corner. When a central fold is present, a strict separator still requires a pure cross block $`Y:\Lambda^2F\to\Lambda^2E`$ of full row rank and a least singular value large enough to pay for the mixed deficit. The bounds below apply to continuous and finite-order real profile compressions.

## Bounds on a separator

After the full Plücker transfer, the mixed Gram is $`I-U`$, and the pure Gram has identity diagonals and cross block $`K`$. Write $`S`$ for the mixed covariance of a positive feasible dual, $`P,Q`$ for its two pure diagonals, and $`-Y`$ for its pure cross block in opposite pure orientations. Set

```math
t=\operatorname{tr}S,\quad \tau=\operatorname{tr}P+\operatorname{tr}Q,\quad
 \delta=\operatorname{tr}((I-U)S).
```

The half-deficit pairing is $`\delta+\tau-2\langle K,Y\rangle`$. Let $`\kappa`$ bound $`|K[x,y]|`$ on pairs of unit simple bivectors. One may use $`\kappa=\|U\|\le1`$. Define the mass of a bivector to be the sum of the absolute plane coefficients in its skew normal form, and put $`d(Y)=\min_{\|e\|=1}\mathrm{mass}(Y^Te)`$. Strict separation requires both

```math
\delta+(1-\kappa)\tau \lt  2\kappa d(Y)
 \le 2\sqrt2\,\kappa\,\sigma_3(Y),\qquad
 \delta\lt (\sqrt{3/2}\,\kappa-1)\tau .
 \tag{1}
```

When $`Y`$ has rank at most two, the pairing is at least $`\delta+(1-\kappa)\tau`$. There is no restriction on the rank of $`S`$.

There is also a sufficient SOS condition on the spaces themselves. Write $`\rho=\|\Pi_E\Pi_F\|`$ for the cosine of their smallest principal angle in the common depth space, and let $`v\le1`$ bound the norm of the transferred operator on the common depth domain. The entire three-by-five restriction is SOS at coefficient one whenever

```math
v(1+\rho^2)\le 1+\sqrt{2/3}.
 \tag{2}
```

In particular, $`\rho\le(2/3)^{1/4}`$ suffices. The real profiles may change sign.

## The real kernel and the cost of the two pure diagonals

In real orthonormal product bases, the Plücker equations give $`Y_{ij,ab}=S_{ia,jb}-S_{ib,ja}`$. Write $`S^\Gamma_{ia,jb}=S_{ib,ja}`$. The natural mixed Gram $`D`$ couples equal differences, and $`U`$ couples equal sums. Exchanging the two indices of the second slot preserves the four-depth length and every normalization factor, so $`D=U^\Gamma`$. A discrete diagonal is counted once. In the folded model of order $`n`$, the raw fixed-sum kernel on the physical domain is

```math
\min(p,s-p,r,s-r)-(s-n)_+ .
```

For continuous unit length replace $`n`$ by one. This kernel is an integral of positive layers. The full half-line row has mass $`p(s-p)`$ and clipping and folding decrease that mass, giving $`0\preceq U\preceq I`$. For orthonormal vectors $`i,j`$ on one side and $`a,b`$ on the other, $`K[ij,ab]`$ is, up to orientation, the difference of $`U_{ib,ja}`$ and $`U_{ia,jb}`$. Each off-diagonal entry has absolute value at most $`\|U\|/2`$ by subtracting $`\|U\|I/2`$. This proves the asserted sectional bound.

Define $`\operatorname{Alt}(\sum_j b_j b_j^T)=\sum_j b_j\wedge b_j`$. Write $`\mathcal P_Y(x,y)=(Px+Yy,Y^Tx+Qy)`$ for the pure block on the direct sum of the exterior spaces. The minimum trace of a positive pure completion at prescribed $`Y`$ is

```math
\mu(Y)=\min\left\{\operatorname{tr}P+\operatorname{tr}Q:
 \mathcal P_Y\succeq0,\quad
 \operatorname{Alt}P=\operatorname{Alt}Q=0\right\}.
```

Large scalar diagonals give feasibility, and bounded trace gives compactness. Reversing the sign of $`Y`$ gives the same value. For fixed $`S`$, the minimum total pairing is exactly $`\mu(Y)+t-\operatorname{tr}(US^\Gamma)`$. Pure alternation, the displayed two-plus two-minus equation, and zero mixed-to-pure blocks together satisfy every Plücker equation.

## Optimal decomposable completion at rank at most two

In a minimizing pure completion, positivity gives $`\operatorname{im}Y\subseteq\operatorname{im}P`$ and $`Q\succeq Q_0=Y^TP^\dagger Y`$. If $`\operatorname{rank}Y\le2`$, write $`Q_0=\sum_{i\le2} b_i b_i^T`$ and $`d=\operatorname{Alt}Q_0`$. In five dimensions $`\|b\wedge b\|\le\|b\|^2`$ by the two-plane skew normal form. Thus a positive correction to zero alternation costs at least $`\|d\|`$ in trace.

Suppose $`d\ne0`$. Orient $`H=v_0^\perp`$ for $`v_0=*d/\|d\|`$ so that $`d=\|d\|\operatorname{vol}_H`$. Every anti-self-dual $`e\in\Lambda^2_-H`$ with $`\|e\|^2=\|d\|`$ gives the optimal correction $`Q'=Q_0+ee^T`$. To arrange a decomposition into simple bivectors, first suppose some $`b_i=c+v_0\wedge w`$ has $`w\ne0`$. Restriction from $`\Lambda^2_-H`$ to $`\Lambda^2(H\cap w^\perp)`$ is an isomorphism. Both spaces have dimension three, and a form in the kernel would have the factor $`w`$, whereas a nonzero anti-self-dual form has nonzero wedge square. Choose $`e_0`$ so that $`c+e_0`$ has factor $`w`$. Then $`z=b_i+e_0`$ is nonzero and simple. Choose $`e`$ parallel to $`e_0`$, or arbitrary with the prescribed norm if $`e_0=0`$. This puts $`z`$ in the range of $`Q'`$. Subtracting $`(z^T(Q')^\dagger z)^{-1}zz^T`$ preserves positivity and zero alternation and lowers the rank to at most two.

Every positive zero-alternation covariance of rank at most two in dimension five decomposes into simple bivectors. If the two factors have nonzero wedge squares, those squares are opposite and determine the same supporting four-plane. Within a four-plane the wedge square is scalar-valued. A factor rotation can choose a null direction for a quadratic form whose diagonal sums to zero. Induction on the remaining factor directions gives individual simple factors. This argument also treats $`d=0`$ and the case in which every $`b_i`$ belongs to $`\Lambda^2H`$.

Factor $`Q'=BB^T`$ with simple columns $`b_j'`$. The matrix $`A=Y(Q')^\dagger B`$ satisfies $`AB^T=Y`$ and $`AA^T\preceq P`$. All its columns $`a_j`$ are simple in a three-dimensional space. Consequently

```math
2\sum_j\|a_j\|\|b_j'\|\le\operatorname{tr}P+\operatorname{tr}Q'=\mu(Y),
 \qquad 2|\langle K,Y\rangle|\le\kappa\mu(Y).
 \tag{3}
```

## Full row rank and principal angles

For any unit $`e\in\Lambda^2 E`$, project the left side of $`Y`$ to get $`Y_0=(I-ee^T)Y`$. Compressing the left diagonal preserves feasibility because the left four-form constraint is vacuous in dimension three, hence $`\mu(Y_0)\le\mu(Y)`$. Apply (3) to $`Y_0`$. The residual $`e(Y^Te)^T`$ costs at most $`2\kappa\,\mathrm{mass}(Y^Te)`$ in the cross pairing by the skew normal form on the right. Choosing a least left singular direction bounds $`d(Y)`$ by $`\sqrt2\,\sigma_3(Y)`$. This proves the first inequality in (1).

Let $`P_i`$ delete the $`i`$-th vector in an orthonormal basis of $`\Lambda^2E`$, so $`\sum_iP_i=2I`$. Reciprocal scaling of the two diagonals of a minimizing completion gives $`\operatorname{tr}P=\operatorname{tr}Q=\mu(Y)/2`$ for $`Y\ne0`$. The same scaling on each projected completion gives $`\mu(P_iY)\le2\sqrt{\operatorname{tr}(P_iP)\operatorname{tr}Q}`$. Cauchy–Schwarz now yields

```math
\tfrac12\sum_i\mu(P_iY)\le\sqrt{3/2}\,\mu(Y).
 \tag{4}
```

Apply (3) to the three projections and use $`Y=\tfrac12\sum_iP_iY`$ to obtain the second bound in (1).

Write $`N=\operatorname{tr}((S^\Gamma)_-)`$ for the sum of the absolute negative eigenvalues. For a rank-one covariance, the partial transpose has the squared Schmidt coefficients and the positive and negative pairwise products as its eigenvalues. At most three coefficients occur, hence $`N\le t`$ by convexity. [Vidal and Werner](https://doi.org/10.1103/PhysRevA.65.032314)

The skew matrix $`J_a`$ associated with a unit simple bivector has trace norm two. The coefficient identity $`W(Y)=S-S^\Gamma`$ gives $`W(Y)=\sum_j J_{a_j}\otimes J_{b_j}`$ whenever $`Y=\sum_j a_jb_j^T`$. Positivity of $`S`$ gives $`N\le\operatorname{tr}W(Y)_+=\|W(Y)\|_1/2`$. For rank at most two, (3) gives $`\|W(Y)\|_1/2\le\mu(Y)`$. The triangle inequality and (4) now give $`N\le\sqrt{3/2}\,\mu(Y)`$ for every $`Y`$. Writing $`u`$ for the norm of the compression of $`U`$ to $`E\otimes F`$, strict separation requires

```math
uN\gt (1-u)t+\mu(Y),\qquad N\le\min(t,\sqrt{3/2}\,\mu(Y)).
```

The two bounds are incompatible when $`u\le(1+\sqrt{2/3})/2`$. The full kernel has range symmetric under swapping the two depths, hence $`U\preceq v(I+\mathrm{Flip})/2`$. The norm of the compressed swap is at most $`\rho^2`$, since each slot passes through one cross projection. This proves (2). On a finite profile space the SOS Gram cone is closed: evaluation on the simple coordinate wedges bounds each positive Gram diagonal. Nonnegativity against every feasible dual therefore gives an SOS representation.

## Both depth intervals crossing the midpoint

In the continuous unit-length model let both depth intervals lie in $`[1/4,51/100]`$. The sum of the upper depths may exceed one by $`h=1/50`$. For $`B=(49/100)^2`$, the perturbation estimate in the main theorem gives $`\eta\le h^2/(\sqrt{12}B)`$. The half-line clipped multiplier is $`\sqrt q`$ with $`q=1-(25/51)^2/64`$. The inequalities

```math
\eta \lt  \frac{4}{3\cdot2401}
 \lt  \frac{625}{128\cdot2601}\le 1-\sqrt q
```

give $`\sqrt q+\eta\lt 1`$. Thus the actual folded restriction retains a strict SOS multiplier even though both supported depth intervals can extend past the midpoint. [Folded kernel estimate](README.md)
