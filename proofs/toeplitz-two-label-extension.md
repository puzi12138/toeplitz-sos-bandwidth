# The cost of adding two boundary diagonals to a Toeplitz SOS problem

**English** · [简体中文](toeplitz-two-label-extension.zh-CN.md)

> This earlier note gives supporting results. The later proof establishes unconditional convergence of the bandwidth ratio. [Limiting bandwidth theorem](toeplitz-sos-threshold-selection.md)

Increasing the half-bandwidth of a real Toeplitz matrix from $`b`$ to $`b+1`$ adds two coefficient directions. For the Böttcher–Wenzel sum-of-squares (SOS) problem we compute the contribution of their joint Plücker constraint to the optimal extension of every fixed old dual block. A single scalar obtained from this formula approximates the true gain with relative error $`O_A(1/n)`$ for $`(b+1)/n\le A\lt 1`$ at fixed positive coefficient. A family of rank-three old blocks exhibits a nonzero leading cost at every fixed proportional bandwidth.

## Finite-order conventions and the old deficit

Write $`k=b+1\lt n`$. Let $`e_s`$ denote the $`s`$-th diagonal shift of order $`n`$, divided by $`\sqrt{n-|s|}`$, and let $`U`$ be the coefficient space with orthonormal basis $`(e_s)_{|s|\le b}`$. Set $`W=\operatorname{span}(e_+,e_-)`$ with $`e_\pm=e_{\pm k}`$. The exterior norm gives $`\|x\wedge y\|^2=\|X\|_F^2\|Y\|_F^2-\langle X,Y\rangle_F^2`$ for the Toeplitz matrices with normalized coefficients $`x,y`$. The natural Gram $`C`$ is the Gram of $`e_s\wedge e_t\mapsto[e_s,e_t]/\sqrt2`$. Thus the original quartic is twice the simple-wedge form of $`I-C`$.

Only mixed wedges $`e_i\wedge e_{-j}`$, $`i,j\gt 0`$, have nonzero commutator. In this orientation the Gram entry against $`e_p\wedge e_{-q}`$ vanishes unless $`i-j=p-q`$, and on that lag equals

```math
\frac{\min(i,j,p,q,n-i,n-j,n-p,n-q)}
{\sqrt{(n-i)(n-j)(n-p)(n-q)}} .
```

Indeed on lag $`d=i-j`$ the unnormalized commutator is the difference of indicators of opposite end intervals on a diagonal of length $`n-|d|`$. For $`d\ge0`$ the products occupy the last and first $`n-i`$ positions, so after canceling overlap the signed end intervals have length $`\min(j,n-i)`$. Transposition gives the length $`\min(i,n-j)`$ for $`d\lt 0`$. For two pairs with the same lag the two signed overlaps therefore give twice the smaller of the two lengths.

Write $`M_{xy,zt}=\langle x\wedge y,M(z\wedge t)\rangle`$. A feasible dual is a positive semidefinite real operator $`M`$ satisfying

```math
M_{xy,zt}-M_{xz,yt}+M_{xt,yz}=0 .
```

These equations test the actual SOS cone. Indeed any polynomial SOS for the quartic has bilinear summands by homogeneity and by vanishing with either variable zero. Vanishing when $`y=x`$ makes the bilinear forms alternating. Quadratic relations among simple-wedge coordinates are spanned by the displayed four-label identities. To see this, separate multidegrees under diagonal coefficient scaling. With repeated indices there is at most one nonzero monomial and it does not vanish identically. For four distinct indices there are three pairings with the displayed relation, and two independent patterns of values occur, by pairing the first and third basis vectors in one factor and then the first and second in one factor. Finally the image of the positive Gram cone modulo relations is closed: the identity is a sum of simple-wedge projectors and hence annihilates all relations, so convergent Gram classes bound the traces of their positive representatives. Finite-dimensional separation gives the dual test.

Decompose the enlarged wedge into $`X_0=\bigwedge^2U`$, the two copies $`J_\pm U`$ with $`J_\pm x=x\wedge e_\pm`$, and the line spanned by $`w=e_+\wedge e_-`$. Let $`P_0`$ be the old projection and $`Q=I-P_0`$. Write $`C_{00}=P_0 C|_{X_0}`$. For a feasible old block $`B`$ and $`\lambda\gt 0`$ set

```math
\delta_B=\operatorname{tr}((\lambda I-C_{00})B),\qquad
G_\lambda(B)=\delta_B-\inf_{M_{00}=B}\operatorname{tr}((\lambda I-C)M),
```

where all extensions are feasible. Their total trace is free. A strictly negative extended pairing exists exactly when $`G_\lambda(B)\gt \delta_B`$. Both quantities scale linearly under positive rescaling of $`B`$.

## Exact joint completion

Put $`F=B^{1/2}`$, $`V=\operatorname{ran}B`$. Define $`\mathcal K_B`$ as the space of maps $`T:U\to V`$ satisfying, for all $`x,y,z\in U`$,

```math
\langle x\wedge y,FTz\rangle-\langle x\wedge z,FTy\rangle+
\langle y\wedge z,FTx\rangle=0.
```

Use the Hilbert–Schmidt inner product on such maps, and let $`f_\pm`$ be the orthogonal projections of $`FP_0CJ_\pm`$ onto $`\mathcal K_B`$. Write $`\mathcal P_B e_\pm=f_\pm`$ and extend linearly on $`W`$. Define $`g=FP_0Cw`$ and

```math
H_\pm=\lambda I-J_\pm^*CJ_\pm,\qquad h=\lambda-\langle w,Cw\rangle .
```

The restriction $`QCQ`$ is diagonal in the signed-wedge basis. The active pairs involving only $`e_+`$ among the new labels have distinct positive lags $`k-i`$. Those involving only $`e_-`$ have distinct negative lags $`i-k`$, and $`w`$ has lag zero.

For $`v\in V`$ let $`\langle x,\Omega(v)y\rangle=\langle x\wedge y,Fv\rangle`$. Given $`T_\pm\in\mathcal K_B`$, set $`K=T_+^*T_- -T_-^*T_+`$. Both $`\Omega(v)`$ and $`K`$ are skew. For a skew matrix $`E`$ put

```math
\Psi(E)=2\min_{D-D^*=E}\|H_+^{1/2}D H_-^{1/2}\|_* ,
```

where $`\|\cdot\|_*`$ is the sum of singular values.

**Theorem 1.** If $`H_\pm`$ are positive definite and $`h\gt 0`$, the exact gain is

```math
\begin{aligned} G_\lambda(B)=\sup_{T_\pm\in\mathcal K_B,\ v\in V}\bigg\{& 2\sum_\pm\langle f_\pm,T_\pm\rangle -\sum_\pm\|T_\pm H_\pm^{1/2}\|_{\rm HS}^2\\ &+2\langle g,v\rangle-h\|v\|^2-\Psi\big(\Omega(v)-K\big)\bigg\}. \end{aligned}
```

**Proof.** Represent an extension by Gram vectors. Up to an isometry its old columns are $`F`$ in $`V`$. The columns indexed by $`J_\pm x`$ have the form $`T_\pm x\oplus S_\pm x`$ in $`V\oplus V'`$, and the column for $`w`$ is $`v\oplus z'`$. The equations on three old labels require $`T_\pm\in\mathcal K_B`$. Evaluating the remaining equations on $`x,y,e_+,e_-`$ gives

```math
\Omega(v)-K=S_+^*S_- -S_-^*S_+ .
```

There are only two new labels, so these and the old equations exhaust all constraints by alternation. The vector $`z'`$ only incurs $`h\|z'\|^2`$ and may be zero. If $`D=S_+^*S_-`$ is prescribed, the minimum of $`\sum_\pm\|S_\pm H_\pm^{1/2}\|_{\rm HS}^2`$ is twice the nuclear norm of $`H_+^{1/2}D H_-^{1/2}`$. Indeed this matrix is the product of the two weighted Gram factors, giving the lower bound by the Hilbert–Schmidt product inequality and arithmetic-geometric mean. Splitting its singular values into square roots realizes equality. Minimizing over $`D`$ gives the formula, including singular $`B`$.

## A common quantity for the two sides of the transition

Put $`p(M)=\operatorname{tr}(QMQ)`$ and $`L(M)=2\sum_\pm\langle f_\pm,T_\pm\rangle`$. For $`\alpha\gt 0`$ define $`D_\alpha(B)=\sup_{M_{00}=B}\{L(M)-\alpha p(M)\}`$ over feasible extensions. Zero extension and the bound $`|L(M)|\le 2(\sum_\pm\|f_\pm\|_{\rm HS}^2)^{1/2}\sqrt{p(M)}`$ show this lies in $`[0,\infty)`$. The Gram factorization in Theorem 1 gives the following formula using only old-space variables.

```math
\begin{aligned} D_\alpha(B)=\sup_{T_\pm\in\mathcal K_B,\ v\in V}\bigg\{& 2\sum_\pm\langle f_\pm,T_\pm\rangle\\ &-\alpha\Big(\sum_\pm\|T_\pm\|_{\rm HS}^2+ \|v\|^2+\|\Omega(v)-K\|_*\Big)\bigg\}. \end{aligned}
```

Indeed $`2\min_{D-D^*=E}\|D\|_*=\|E\|_*`$, by the triangle inequality and the choice $`D=E/2`$.

Set $`d=\|QCQ\|_{\rm op}`$ and $`\ell=\max_{1\le i\le b}|\langle e_i\wedge e_{-i},Cw\rangle|`$, taking the empty maximum as zero. The entry formula gives $`d\le1/(n-k)`$ and $`\ell\le1/(n-k+1)`$.

**Theorem 2.** For every feasible $`B`$, if $`\lambda\gt d+\ell`$ then

```math
\frac{\lambda}{\lambda+\ell}\,D_\lambda(B)\ \le\
G_\lambda(B)\ \le\
\frac{\lambda}{\lambda-d-\ell}\,D_\lambda(B).
```

In particular the relative error is $`O_{A,\lambda}(1/n)`$ uniformly in $`B`$ when $`k/n\le A\lt 1`$ and $`\lambda\gt 0`$ is fixed. When $`D_\lambda(B)=0`$ the true gain is zero exactly.

**Proof.** Only old zero-lag mixed wedges couple with $`w`$, with entries $`c_i=\min(i,n-k)/[(n-i)(n-k)]`$. The four-label relation for $`e_i,e_{-i},e_+,e_-`$ transfers the pairing with $`w`$ to the difference of two off-diagonal entries on the one-new wedges. All receiving coordinate pairs, including those for different $`i`$, are disjoint. Applying $`2|M_{rs}|\le M_{rr}+M_{ss}`$ gives

```math
|2\langle P_0 Cw,P_0 Mw\rangle|\le\ell\,p(M).
```

The remaining new energy $`\operatorname{tr}(QCQ\,QMQ)`$ lies in $`[0,d\,p(M)]`$. Subtraction in the objective therefore sandwiches the gain between $`D_{\lambda+\ell}(B)`$ and $`D_{\lambda-d-\ell}(B)`$.

If $`0\lt \alpha\le\beta`$, scale both new coefficient directions by $`t=\alpha/\beta`$, fixing $`U`$. The exterior square preserves feasibility and the old compression. The linear pairing becomes $`tL`$, and the new trace becomes $`t^2p_1+t^4p_2`$ if $`p_1,p_2`$ were the traces on one- and two-new wedges. Since $`\beta t^2=t\alpha`$ and $`\beta t^4\le t\alpha`$, this gives $`(\alpha/\beta)D_\alpha\le D_\beta\le D_\alpha`$. Applying the comparison on either side of $`\lambda`$ proves the theorem.

At coefficient one assume the old band is SOS and $`d+\ell\lt 1`$. Some trace-one $`B`$ with $`D_1(B)\gt (1+\ell)\delta_B`$ suffices for failure at the new band. Failure there requires some trace-one $`B`$ with $`D_1(B)\gt (1-d-\ell)\delta_B`$. Indeed the old block of a strict separator must be nonzero by Theorem 2, and rescaling preserves strict separation. The tests also apply when $`\delta_B=0`$.

**Absolute error and localization by the old deficit.** If the old band is SOS at coefficient $`\lambda`$, then for every trace-one feasible $`B`$ and $`\lambda\gt d+\ell`$,

```math
|G_\lambda(B)-D_\lambda(B)|\le
\frac{d(d+\ell)}{\lambda-d-\ell},\qquad
G_\lambda(B)\gt \delta_B\ \Longrightarrow\
\delta_B\lt \frac{\lambda d}{\lambda-\ell}.
```

In fact $`C`$ is a Gram matrix. Factor its old and one-new columns as $`A_0,A_1`$ and put $`C_{01}=A_0^*A_1`$. Since $`\|A_1\|^2\le d`$, one has $`C_{01}C_{01}^*\preceq d C_{00}`$. Projection decreases norm, hence $`S=\sum_\pm\|f_\pm\|_{\rm HS}^2\le d\,\operatorname{tr}(C_{00}B)=d(\lambda-\delta_B)`$. Dropping the two-new and residual costs gives $`D_\lambda\le S/\lambda\le d`$, using $`\delta_B\ge0`$. Theorem 2 gives the absolute error, and $`G_\lambda\gt \delta_B`$ implies $`(\lambda-d-\ell)\delta_B\lt d(\lambda-\delta_B)`$, as asserted. In particular $`\sup_B(D_\lambda(B)-\delta_B)`$ differs from $`\sup_B(G_\lambda(B)-\delta_B)`$ by $`O_{A,\lambda}(n^{-2})`$, with both suprema over trace-one feasible old blocks. A sign separated from zero by more than the displayed absolute error decides the one-step transition.

## What separate projections can determine

Let $`S=\|f_+\|_{\rm HS}^2+\|f_-\|_{\rm HS}^2`$ and $`K_f=f_+^*f_- -f_-^*f_+`$. Dropping nonnegative costs gives $`D_\lambda(B)\le S/\lambda`$. The trial $`T_\pm=t f_\pm,\ v=0`$ yields $`2tS-\lambda t^2(S+\|K_f\|_*)`$. For $`S\gt 0`$ this gives

```math
\frac{S^2}{\lambda(S+\|K_f\|_*)}\le D_\lambda(B)\le\frac{S}{\lambda}.
```

In particular $`K_f=0`$ recovers the full leading gain $`S/\lambda`$. Conversely equality in the upper bound requires $`K_f=0`$: the distance of $`T_\pm`$ from $`f_\pm/\lambda`$, the squared norm of $`v`$, and the residual nuclear norm must all tend to zero along a maximizing sequence. At fixed finite order continuity then gives $`K_f=0`$. When $`K_f`$ lies in the range of $`\Omega`$, taking $`\Omega(v)=K_f/\lambda^2`$ gives the upper bound minus at most $`\lambda\|v\|^2`$ as a trial gain.

Reflection $`R:e_i\mapsto e_{-i}`$ and sign change $`P:e_i\mapsto-e_i`$ for $`i\lt 0`$, with the other signs fixed, preserve $`C`$ and feasibility. Averaging over the finite group they generate preserves any negative pairing. For an invariant old block $`B`$ the map $`\mathcal P_B`$ intertwines the actions on $`W`$ and on $`\mathcal K_B`$: for either generator $`g_0`$, the action on maps is $`T\mapsto(\bigwedge^2g_0)Tg_0^*`$ on the old spaces, preserving the defining alternating equation and the Hilbert–Schmidt projection. Thus $`\mathcal P_B^*\mathcal P_B`$ commutes with a diagonal sign change on $`W`$ and the interchange of its two basis vectors. It is a scalar matrix, so $`S=2\|\mathcal P_B\|_{\rm op}^2`$. In particular sign and reflection symmetry alone cannot reduce the former factor two in the norm comparison. The nuclear norm above measures why realizing that sum as a gain can cost extra.

**Uniform criterion for attaining the sum.** Suppose $`S\gt 0`$ and put

```math
\theta=1-\lambda D_\lambda(B)/S,\qquad
j_B=\frac{1}{S}\inf_{w_0\in V}
\left(\|w_0\|^2+\|\lambda\Omega(w_0)-K_f\|_*\right).
```

Then

```math
(\sqrt{1+j_B}-1)^2\le\theta\le j_B .
```

Along any sequence with $`n\to\infty`$, $`k/n\le A\lt 1`$ and fixed $`\lambda\gt 0`$, the true gain divided by $`S/\lambda`$ tends to one if and only if $`j_B`$ tends to zero.

Indeed, completing squares and substituting $`u_\pm=\lambda T_\pm`$, $`w_0=\lambda v`$ gives

```math
\theta S=\inf_{u_\pm\in\mathcal K_B,\ w_0\in V}
\left(q^2+\|w_0\|^2+\|\lambda\Omega(w_0)-K(u)\|_*\right),
```

where $`q^2=\sum_\pm\|u_\pm-f_\pm\|_{\rm HS}^2`$ and $`K(u)=u_+^*u_- -u_-^*u_+`$. The trial $`u=f`$ gives $`\theta\le j_B`$. Expanding $`K(u)-K_f`$ and applying the Hilbert–Schmidt product inequality gives $`\|K(u)-K_f\|_*\le2\sqrt S\,q+q^2`$. At a minimizing pair, which exists by coercivity in finite dimensions, $`q\le\sqrt{\theta S}`$. The triangle inequality therefore yields $`j_B\le\theta+2\sqrt{\theta}`$. The sequential assertion follows from Theorem 2. This test involves only the two projected maps, a vector in the old range, and its quadratic cost. It requires no lower bound on the nonzero eigenvalues of $`B`$.

## A rank-three family realizing the full range of leading gain ratios

Let $`2\le b\le n-2`$. Choose $`1\le j\lt u\lt k=b+1`$ with $`j=2u-k`$, for example $`u=b`$, $`j=b-1`$. Write $`u_1=e_j`$, $`u_2=e_u`$, $`v_1=e_{-j}`$, $`v_2=e_{-u}`$. Give the three orthonormal wedges

```math
z_1=u_2\wedge v_1,\qquad z_2=u_1\wedge v_2,\qquad z_3=u_2\wedge v_2
```

weights $`w,w,w_0\gt 0`$ with $`2w+w_0=1`$. The resulting $`B=\sum_i w_i z_i z_i^*`$ is a trace-one feasible dual, invariant under both symmetries. Define

```math
\rho=\frac{w}{w_0},\qquad c=\frac{\sqrt w\min(j,n-k)}{\sqrt{(n-k)(n-u)^2(n-j)}} .
```

Let $`g_1`$ be the greatest true gain with old block $`B`$ on a single added unit direction in $`W`$, and $`g_2=G_\lambda(B)`$ the gain on all of $`W`$. For fixed $`\lambda\gt 0`$, $`k/n\le A\lt 1`$ and $`n\to\infty`$,

```math
D_\lambda(B)=\frac{2c^2}{\lambda(1+2\rho)},\qquad
\frac{g_2}{g_1}=\frac{2(1+\rho)}{1+2\rho}\big(1+O_{A,\lambda}(1/n)\big).
```

The error is uniform over the positive weights. Equal weights give a limiting ratio of $`4/3`$. Choosing $`\rho_n=n`$ gives limit one, choosing $`\rho_n=1/n`$ gives limit two, and positive constant $`\rho`$ realizes every intermediate limit. In particular no fixed multiplicative improvement on the single-direction gain holds for all feasible symmetric old blocks.

**Proof.** The three old rows have lags $`k-u,-(k-u),0`$. The only entries of $`FP_0CJ_\pm`$ are $`-c`$ at $`(z_1,v_2)`$ for $`e_+`$ and $`c`$ at $`(z_2,u_2)`$ for $`e_-`$. For each map the relevant alternating equation ties the forced entry to another with multiplier $`\sqrt\rho`$. For instance $`(T_+)_{z_3,v_1}=\sqrt\rho\,(T_+)_{z_1,v_2}`$. Projecting onto this line gives $`\|f_+\|^2=\|f_-\|^2=c^2/(1+\rho)`$, with disjoint matrix supports. Each unit direction has this same squared projected norm. With just one new direction the only constraints are the three-old equations, and the compressed natural Gram lies between $`0`$ and $`d I`$. Completing squares bounds $`g_1`$ between $`c^2/[\lambda(1+\rho)]`$ and $`c^2/[(\lambda-d)(1+\rho)]`$ when $`\lambda\gt d`$.

For the joint auxiliary problem average the extension over the two symmetries. The maps $`T_\pm`$ vanish on the orthogonal complement of the four profile directions: testing the three-old equation on two vectors in their span and one in its complement kills all coordinates of the latter's image. Sign invariance leaves only negative columns for $`T_+`$ and only positive ones for $`T_-`$. In the row basis $`(z_1,z_2,z_3)`$ the alternating equations and reflection give

```math
T_+\big|_{(v_1,v_2)}= \begin{pmatrix}a_0&x\\0&y\\\sqrt\rho\,x&a_1\end{pmatrix},\qquad T_-\big|_{(u_1,u_2)}= \begin{pmatrix}0&-y\\-a_0&-x\\-\sqrt\rho\,x&-a_1\end{pmatrix}.
```

In particular, the equation on $`u_1,v_1,v_2,e_+`$ gives the zero in row two, and reflection sends $`(z_1,z_2,z_3)`$ to $`(-z_2,-z_1,-z_3)`$. The linear gain is $`-4cx`$. Put $`T=(T_+,T_-)`$ on the two one-new copies and write their joint Gram as $`T^*T+E`$ with $`E\succeq0`$. The graph trace is at least $`2(1+\rho)x^2`$. Since $`u_1\wedge v_1\in\ker B`$, its entire row in a positive extension vanishes. The two-old two-new identity then requires

```math
M_{J_+u_1,J_-v_1}=M_{J_-u_1,J_+v_1}.
```

The corresponding entries of $`T^*T`$ are $`0`$ and $`-\rho x^2`$. The two coordinate pairs are disjoint, so $`2|E_{rs}|\le E_{rr}+E_{ss}`$ on both pairs yields $`\operatorname{tr}E\ge2\rho x^2`$.

The total new trace bound $`p\ge2(1+2\rho)x^2`$ is attained for every $`x`$. Set $`a_0=a_1=y=0`$, take $`E=\rho x^2 \xi\xi^*`$ for $`\xi=J_+v_1+J_-u_1`$, and set the column for the double-new wedge to zero. This is positive by its Gram factorization. The rank-one residual cancels the sole cross entry of $`T^*T`$ between the two new copies, so all remaining Plücker equations hold. Maximizing $`-4cx-2\lambda(1+2\rho)x^2`$ gives $`D_\lambda`$. Theorem 2 and the displayed bounds for $`g_1`$ prove the uniform ratio. For the three coordinate wedges $`\operatorname{tr}(C_{00}B)\le1/(n-k)`$ uniformly in the weights. At coefficient one their old deficits tend to one.

## Interval-supported examples at the one-step scale

Fix $`a\in(0,1)`$ and a sequence $`b/n\to a`$. Set $`k=b+1`$, choose $`u_*\in(a/2,a)`$, and let $`j_*=2u_*-a\gt 0`$. Choose integers $`u=u_n`$ with $`u/n\to u_*`$, and put $`j=2u-k`$. Choose a fixed $`A\in(a,1)`$. Take a sufficiently small fixed $`r\gt 0`$, put $`L=\lfloor rn\rfloor`$, and define the two label intervals

```math
I_1=\{j-L,\ldots,j+L\},\qquad I_2=\{u-L,\ldots,u+L\}.
```

Choose $`r`$ so that both intervals are contained in $`\{1,\ldots,b\}`$ for all large $`n`$, and so that $`u-j=k-u\gt 3L`$. All label magnitudes in these intervals are then at least $`\eta n`$ for some $`\eta\gt 0`$. The same holds for $`k`$, and all involved depths are at least $`(1-A)n`$ for sufficiently large $`n`$.

In the preceding rank-three example take equal weights. Replace $`u_i`$ by the normalized constant profile on $`I_i`$ and $`v_i`$ by its reflection on $`-I_i`$. The four profiles are orthonormal. Keep $`e_\pm=e_{\pm k}`$ as single new labels, and define $`B`$ using the same three wedges $`z_1,z_2,z_3`$. The three-old-and-one-new Plücker relations force the maps in $`\mathcal K_B`$ to vanish on the orthogonal complement of the four profile directions, by the same argument as above. The natural old-to-new commutator map can have entries outside those columns, but they have zero pairing with $`\mathcal K_B`$. We may therefore first restrict the columns to the four profile directions and then compute their projections.

Put $`g=k-u=u-j`$. The lags of $`z_1,z_2,z_3`$ are supported in the intervals with centers $`g,-g,0`$, respectively, each of radius $`2L`$. The new mixed columns $`J_+v_1,J_+v_2`$ have corresponding lag centers $`2g,g`$, each of radius $`L`$. Since $`g\gt 3L`$, the only mixed entry for $`e_+`$ that survives the restriction of columns is $`(z_1,J_+v_2)`$, with negative sign because the old label comes first. Reflection gives the only surviving entry for $`e_-`$, with positive sign in $`(z_2,J_-u_2)`$. Thus all the matrix calculations of the previous example hold with $`c`$ replaced by the magnitude $`c_n`$ of this entry after multiplication by $`B^{1/2}`$.

Let $`N=2L+1`$. Each supporting term in $`c_n`$ is multiplied by $`1/(\sqrt3N^{3/2})`$, from the three constant profiles and the old square root $`B^{1/2}`$. For positive old label $`i\in I_2`$, negative old magnitude $`j'\in I_1`$, and opposite old magnitude $`t\in I_2`$ in the new wedge, the lag constraint is $`i-j'=k-t`$. For each $`i,j'`$ there is at most one $`t`$. If $`|i-u|,|j'-j|\le\lfloor L/2\rfloor`$, then $`t=k-i+j'`$ is in $`I_2`$, because $`k-u+j=u`$. Each normalized mixed Gram entry on such a triple lies between $`\min(\eta,1-A)/n`$ and $`1/[(1-A)^2n]`$. The lower bound follows from the minimum of the four magnitudes and depths and the upper bound $`n^2`$ on the denominator. The upper bound uses the lower bound $`(1-A)^2n^2`$ on the denominator. The entries have the same sign, so

```math
\frac{\min(\eta,1-A)}{\sqrt3 n}\,
\frac{(2\lfloor L/2\rfloor+1)^2}{N^{3/2}}
\ \le\ c_n\ \le\
\frac{\sqrt N}{\sqrt3(1-A)^2n}.
```

In particular $`c_n^2`$ is of order $`1/n`$ for fixed $`r`$. The exact auxiliary joint gain is $`2c_n^2/(3\lambda)`$. The true joint gain is asymptotic to this auxiliary value, so the completion cost changes the leading term even at the scale $`1/n`$.

For any fixed positive weight ratio $`\rho`$, the same proof multiplies $`c_n`$ by $`\sqrt{3w}`$. Thus each interior limiting gain ratio above is attained with both gains of order $`1/n`$.

Each old wedge $`z_i`$ has a product support in the positive and negative magnitudes. At any fixed lag its support contains at most $`N`$ pairs. The absolute row and column sums of the normalized Gram restricted to that product support are at most $`N/[(1-A)^2n]`$. Since each $`z_i`$ has norm one, averaging their objectives bounds $`\operatorname{tr}(C_{00}B)`$ by the same quantity. For example, take $`r\lt (1-A)^2/12`$ in addition to the preceding restrictions. Then for large $`n`$ the old objective is below $`1/4`$. Thus the obstruction occurs uniformly at proportional bandwidths but the exhibited blocks stay away from unit optimality.

If $`a\gt 1/2`$, we can also require $`j_*\gt 1/2`$ and $`r\lt j_*-1/2`$. Then every contributing old mixed pair has both magnitudes bounded away from $`n/2`$ on its upper side. In each common-lag interaction the old sum $`i+t`$ is strictly greater than $`n`$ by a fixed fraction of $`n`$. The part of the reflected correlation at and immediately below the fold therefore vanishes, while the completion cost still affects the term of order $`1/n`$.

## What determines the sign at coefficient one

The unresolved comparison is now between two old-block quantities, the deficit $`\delta_B`$ and the joint gain $`D_1(B)`$. If the old band is SOS, then for $`k/n\le A\lt 1`$ only trace-one old blocks with $`\delta_B=O_A(1/n)`$ can separate, and a uniform additive error of order $`n^{-2}`$ suffices to pass from the auxiliary sign test to the exact one. The packet examples have deficits bounded below, even when the reflected correlation vanishes near the change of kernel branch. They show why estimates for all symmetric blocks, or a vanishing reflection term alone, do not remove the joint cost. The sign of the optimized test for near-unit blocks within a putative plateau, and hence unconditional convergence of $`b_{\rm SOS}(n)/n`$, remain open.
