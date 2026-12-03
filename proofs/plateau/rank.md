# Finite-rank rigidity for the Toeplitz SOS multiplier

**English** · [简体中文](rank.zh-CN.md) · [Plateau theorems](README.md) · [Finite-profile equations](profiles.md) · [Concentration and density](density.md)

## Equal multipliers on nested bands

Write $`I_a=[-a,a]`$, $`V_a=L^2(I_a;\mathbb R)`$ and $`\omega(s)=1-|s|`$. Extend $`f\in V_a`$ by zero and let $`T(f)`$ have kernel $`f(x-y)/\sqrt{\omega(x-y)}`$ on $`(0,1)^2`$. In the isometric convention $`f\wedge g=(f\otimes g-g\otimes f)/\sqrt2`$, the natural Gram $`C_a`$ has quadratic form $`\|[T(f),T(g)]\|_{\rm HS}^2/2`$ on this wedge. A feasible dual is a positive trace-class operator on $`\bigwedge^2 V_a`$ annihilating all Plücker Gram relations under trace pairing. The supremum of $`\mathrm{tr}(C_a B)`$ for feasible $`B`$ of trace one is $`\gamma(a)`$. This is the continuum multiplier for the real Toeplitz SOS problem. At the original coefficient, the SOS condition is $`\gamma(a)\le1`$. Let $`[a_-,a_+]`$ be its unit level set. The finite-order multiplier $`\gamma_{n,k}`$ is the smallest $`\lambda`$ for which $`\lambda(\|X\|_F^2\|Y\|_F^2-\langle X,Y\rangle_F^2)-\|[X,Y]\|_F^2/2`$ is a sum of squares in the diagonal coefficients of two real Toeplitz matrices of order $`n`$ and half-bandwidth $`k`$. It tends to $`\gamma(a)`$ whenever $`n\to\infty`$ and $`k/n\to a\lt 1`$. [Continuum variational theorem](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-sos-bandwidth-limit.md)

**Theorem.** Suppose $`0\lt a\lt b\lt 1`$ and $`\gamma(a)=\gamma(b)=\lambda\gt 0`$. No finite-rank feasible dual at $`a`$ attains $`\lambda`$. Consequently, a finite-rank maximizer at $`a_-`$ implies $`a_-=a_+`$. On a nontrivial unit interval every optimizer at each $`a\in[a_-,a_+)`$ has infinite rank. The compactness theorem at level one guarantees attainment there. [Trace-norm compactness and attainment](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-dual-compactness.md)

The proof bounds the $`n`$th derivative of each coefficient profile by a constant times $`D^n n!`$. The resulting analytic continuation uses the physical folded kernel for both signs.

## The row equation and an initial derivative

Suppose an optimizer $`B`$ has rank $`r\lt \infty`$. Extend it by zero to $`I_b`$. It stays optimal because the natural Gram restricts to $`C_a`$ and coefficient inclusion preserves feasibility. Factor $`B`$ into columns $`Z=(z_\nu)`$ in the isometric antisymmetric tensor convention. Its minimal one-coordinate support $`S`$ has dimension at most $`2r`$ by the algebraic support theorem for positive Plücker duals. The finite-dimensional statement suffices here. If more than $`2r`$ contractions of columns were independent, compress both slots to a finite coefficient space containing their inputs and outputs. These contractions survive, while rank does not increase and the Plücker equations persist. [Algebraic coefficient-support theorem](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-unit-level-duals.md)

For an orthonormal basis $`e_i`$ of $`S`$, write $`Z(s,t)=\sum_{ij}c_{ij}e_i(s)e_j(t)`$, where $`c_{ij}=-c_{ji}`$ are vectors. Put $`G_i=\sum_j c_{ij}e_j`$, $`A_{ij}=\langle G_i,G_j\rangle`$, and $`E=\mathrm{span}\{G_i\}`$. Minimality makes $`A`$ positive definite. The coefficient variation by $`I+\epsilon D`$ on both slots preserves feasibility. Differentiating energy minus $`\lambda`$ times trace for every rank-one $`D`$ yields $`\lambda Z(s,\cdot)=P_E(C_bZ)(s,\cdot)`$, where $`P_E`$ is orthogonal projection. The row on the right is continuous and has norm $`O(|s|)`$ at zero by the folded kernel row bound. Pairing with the $`G_i`$ gives the same properties for every $`e_i`$. The raw profiles $`f_i^\pm(x)=e_i(\pm x)/\sqrt{1-x}`$ on $`0\lt x\le a`$, zero elsewhere, are compactly supported continuous functions, including at $`a`$ by the wider-band equation.

In these coordinates the row equation on $`0\lt x\lt b`$ is

```math
\lambda(1-x)\sum_j A_{ij} f_j^\pm(x)=
\sum_{\ell,j,k}\langle c_{i\ell},c_{jk}\rangle\,
\mathcal T(f_\ell^\mp,f_j^\pm,f_k^\mp)(x).
```

With $`\check H(t)=H(-t)`$ and convolution on the line,

```math
\begin{aligned}
2\mathcal T(F,G,H)={}&F*(G*\check H)-F*\bigl(|\cdot|(G*\check H)\bigr)\\ &-G*\bigl(|\cdot|(F*\check H)\bigr)
 -\check H*\bigl(|\cdot-1|(F*G)\bigr).
\end{aligned}
```

Indeed the integral pairs $`F(w)G(p)H(v)`$ at $`v=p+w-x`$ with the folded length $`\ell`$. On the contributing band $`2\ell=1-|x-w|-|p-x|-|p+w-1|`$. Fixing successively $`x-w`$, $`x-p`$, and $`p+w`$ gives the three weighted convolutions. The two antisymmetric orientations cancel the factor $`1/2`$ in the normalized row kernel. This gives the stated identity also with both signs reversed. [Derivation of the signed row equation](profiles.md)

To obtain a first derivative at every positive common level, fix all the profiles in this equation. Each summand is $`f*k`$ with a fixed $`k=w(g*h)\in L^1(\mathbb R)`$, where $`w`$ is $`1`$, $`|x|`$, or $`|x-1|`$. For $`\Delta_h f(x)=f(x+h)-f(x)`$, Plancherel and decay of $`\widehat k`$ at infinity give, for every $`\varepsilon\gt 0`$,

```math
\|\Delta_h(f*k)\|_2\le C_\varepsilon h+\varepsilon\|\Delta_h f\|_2,\qquad h\gt 0.
```

On bounded frequencies use $`|e^{ih\xi}-1|\le h|\xi|`$. The number of summands is finite. Subtract the row equation at $`x+h`$ and $`x`$ for $`0\lt x\lt b-h`$, invert $`A`$, and use $`1-x-h\ge1-b`$. Differencing the linear prefactor costs $`O(h)`$. For $`0\lt h\lt b-a`$ the only remaining contribution to the global difference is on $`(-h,0)`$, of norm $`O(h^{3/2})`$ since $`f(x)=O(x)`$. Taking the maximum $`X_h`$ of all profile difference norms, including reflections, gives $`X_h\le C_\varepsilon' h+C_0\varepsilon X_h`$. Take $`C_0\varepsilon\lt 1/2`$. Fatou's lemma in Fourier variables now gives $`f_i^\pm\in H^1(\mathbb R)`$.

For any two such profiles, $`\int(1+|\xi|)|\widehat g(\xi)\widehat h(\xi)|\,d\xi\lt \infty`$ by Cauchy–Schwarz, so $`g*h`$ is $`C^1`$ with bounded derivative. The weighted convolution $`w(g*h)`$ belongs to $`W^{1,1}`$ by compact support. Convolving its derivative with the continuous outer profile gives a continuous derivative. Inverting the row equation yields $`C^1`$ profiles on $`(0,b)`$ with bounded one-sided derivatives at zero. The profiles vanish on $`(a,1)`$ and the equation holds across $`a`$. Their only possible derivative jumps on the whole line are now at integer cell boundaries.

## Factorial bounds and analytic continuation

For a compactly supported function $`h`$ that is smooth to the indicated order on each open integer cell with finite one-sided traces, write $`M_j(h)`$ for the largest cell supremum of its $`j`$th ordinary derivative. All supports below lie in a fixed bounded set. If $`f,g`$ have cell derivatives through order $`n-1`$, $`n\ge2`$, then $`f*g`$ has cell derivatives through order $`n`$ and

```math
M_n(f*g)\le C\left[(M_1(f)+M_0(f))M_{n-1}(g)
  +\sum_{i=0}^{n-2}M_i(g)M_{n-1-i}(f)\right].
```

To see this, use $`D^n(f*g)=Df*D^{n-1}g`$. Away from integers the ordinary derivative terms convolve to $`f'_{\rm reg}*g^{(n-1)}_{\rm reg}`$. Jumps of $`f`$ multiply translates of $`g^{(n-1)}_{\rm reg}`$. Each jump of $`g^{(i)}`$ multiplies a translate of $`f^{(n-1-i)}_{\rm reg}`$. All remaining distributions are supported at sums of integer knots. The first convolution is continuous by translation in $`L^1`$. The other functions have one-sided traces. The same expansion at lower orders gives the asserted classical derivatives on every open cell. The constant counts a bounded number of knots and support lengths, independently of $`n`$.

Choose $`B_0\ge1`$ bounding the actual profile norms $`M_0,M_1`$. Suppose $`M_j(f)\le B_0 D^j j!`$ for all profiles and reflections through $`j=n-1`$, with $`D\ge1`$. For an inner convolution the preceding inequality gives

```math
M_j(g*h)\le C_1 D^{j-1}(j-1)!,\qquad 1\le j\le n-1.
```

For $`j=1`$ use $`Dg*h`$ directly. For $`j\ge2`$ keep the actual $`M_1(g)`$ in the first term. The sum is bounded using $`\sum_{i=0}^m i!(m-i)!\le3m!`$ (each interior reciprocal binomial coefficient is at most $`1/m`$). On each open integer cell $`w`$ is affine. For $`Q=w(g*h)`$ the product rule therefore yields $`M_j(Q)\le C_2 D^j j!`$ through $`n-1`$, with $`M_0(Q)`$ also uniformly bounded. Apply the convolution inequality again, this time to $`f*Q`$, keeping $`M_1(f)`$ fixed. It gives

```math
M_n(f*Q)\le C_3 D^{n-1}(n-1)! .
```

Here $`C_1,C_2,C_3`$ depend on the fixed profiles and supports, independently of $`n,D`$. Differentiate the equation after inverting $`\lambda A`$. The derivative of $`1-x`$ contributes $`n f^{(n-1)}`$, so on $`(0,b)`$ the bound is $`M_n(f)\le C_4 D^{n-1}n!`$, using $`1-x\ge1-b`$. Outside the old support the profiles vanish. The one-sided limits follow from the same formula. Choosing $`D\ge\max(1,C_4/B_0)`$ closes the induction with one constant for every order.

Taylor's remainder estimate gives real analyticity throughout $`(0,b)`$ for every sign profile. Each vanishes on $`(a,b)`$. The identity theorem makes all profiles zero on $`(0,b)`$, contradicting trace one.

## Spectral tails for near optimizers

Suppose $`a_-\lt a_+`$ and let $`K\subset[a_-,a_+)`$ be nonempty and compact. For each fixed positive integer $`r`$ there are $`\varepsilon,\tau\gt 0`$ and an order $`N`$ with the following property. For a trace-one feasible dual with energy at least $`1-\varepsilon`$, its eigenvalues in descending order satisfy

```math
t_r(B):=\sum_{j\gt r}\lambda_j(B)\ge\tau .
```

This holds both at continuum radii in $`K`$ and in the original finite Toeplitz problems for $`n\ge N`$ with $`b/n\in K`$. The constants may depend on $`K,r`$. To prove the continuum assertion by contradiction, take a sequence with energies at least $`1-o(1)`$ and tails tending to zero. Pass to a limit radius in $`K`$. The multiplier is one there. Moving-band trace compactness gives a trace-one optimizer in the limit. Keeping the first $`r`$ spectral terms gives trace-norm approximation error exactly $`t_r`$. Rank at most $`r`$ is closed in this topology, contradicting the theorem.

For the finite orders, the two real Fourier windows yield, along a subsequence, trace-norm limits of two contractive pushforwards. Their traces sum to one and each nonzero limit normalizes to a continuum optimizer at the limiting radius. Pushforward of the top $`r`$ eigenspaces gives a rank-at-most-$`r`$ approximation in each window with trace error at most the original $`t_r`$. At least one limit is therefore a nonzero optimizer up to normalization with rank at most $`r`$, the same contradiction. The finite multipliers tend to one along this sequence by the continuum variational theorem. [Moving-band compactness](../toeplitz-bandwidth-shape.md) · [Two-channel compactness for finite duals](reconstruction.md)

## Positive parts of an exact optimizer

Let $`B`$ be an optimizer in the theorem. There is no nonzero finite-rank feasible $`D`$ with $`0\le D\le B`$. Indeed both $`D`$ and $`B-D`$ satisfy the homogeneous constraints and have nonnegative deficit $`\lambda\mathrm{tr}D-\mathrm{tr}(C_aD)`$ and its counterpart for $`B-D`$. Their deficits add to zero. Hence $`D/\mathrm{tr}D`$ would attain $`\lambda`$. In particular a probability mixture of trace-one feasible duals attaining $`\lambda`$ gives zero mass to the finite-rank ones, since almost every component must attain $`\lambda`$.

For every nonzero finite-dimensional $`L\subset\mathrm{ran} B^{1/2}`$ in the wedge space, the orthogonal projection satisfies $`P_L\le c_L B`$. To see this choose an orthonormal basis $`u_i=B^{1/2}h_i`$ of $`L`$ and take $`c_L=\sum_i\|h_i\|^2`$. Thus no feasible nonzero positive operator can be supported on $`L`$. In particular the actual range of $`B^{1/2}`$ contains no nonzero simple bivector.

There is a finite coefficient four-form whose Gram relation $`R`$ satisfies $`P_L R P_L\ge P_L`$. Indeed the restrictions of finite coefficient four-forms span a linear subspace of the real symmetric operators on $`L`$. Its orthogonal complement contains no positive trace-one matrix. Vanishing on these tests implies feasibility since finite coefficient compressions of any bounded Gram relation are four-form relations and tend weakly to it with uniformly bounded norms. Their pairings against a trace-class operator converge. Project the compact convex set of density matrices on $`L`$ orthogonally onto the subspace of restricted relations. Its nearest point to zero separates it strictly from zero by the projection inequality. Rescaling the corresponding finite linear combination gives $`R`$.

If $`L`$ is spanned by the first $`r`$ eigenvectors of $`B`$, pairing $`R`$ with $`B`$ gives $`0\ge (1-t_r)-t_r\|R_-\|`$, where $`R_-`$ denotes the negative part. Thus every such certificate satisfies

```math
\|R_-\|\ge (1-t_r)/t_r .
```

The lower bound diverges as $`r\to\infty`$. The proof supplies no uniform control of the analytic constants as the coefficient dimension increases. Whether the unit interval can have positive length and what ranks occur at its right endpoint remain open.

## Coupling to the complement of every finite coefficient space

Let $`U`$ be any finite coefficient subspace, $`P=\bigwedge^2 P_U`$, and $`D=PBP`$ with $`q=\mathrm{tr}D\gt 0`$. In the wedge Hilbert space form the two subspaces

```math
A=B^{1/2}\mathrm{ran}P,\qquad
 G=\overline{B^{1/2}\ker P},\qquad
 \rho=\|P_G|_A\| .
```

Then $`\rho=1`$ for every exact optimizer covered by the theorem. In particular $`A\cap G`$ contains a unit vector. Thus each such finite coefficient compression has a direction whose image under $`B^{1/2}`$ can be approximated arbitrarily closely by images of vectors orthogonal to $`\bigwedge^2 U`$.

Indeed the largest $`\kappa`$ for which $`\kappa D\le B`$ is exactly $`1-\rho^2`$. For $`x\in\mathrm{ran}P`$ and $`y\in\ker P`$, minimize $`\|B^{1/2}(x+y)\|^2`$ over $`y`$ by taking the squared distance of $`B^{1/2}x`$ to $`G`$. Then take the infimum over $`x`$ with $`\|B^{1/2}x\|=1`$. This yields the formula, with infima allowed even when the image of $`\ker P`$ is not closed. The compression $`D`$ is a finite-rank feasible dual by exterior-square functoriality. The previous section excludes $`\kappa\gt 0`$. Since $`A`$ is finite dimensional, the projection norm one is attained.

There is a quantitative form. For a trace-one feasible $`B`$ in either model write $`\Lambda`$ for the full multiplier at its bandwidth and $`E(C)`$ for the linear energy of a dual $`C`$. Positivity and feasibility of $`B-(1-\rho^2)D`$ give

```math
\Lambda-E(B)\ \ge\ (1-\rho^2)\,q\,\bigl(\Lambda-E(D)/q\bigr).
```

Fix a compact $`K\subset[a_-,a_+)`$ on a nontrivial unit interval and $`\dim U\le m`$ for fixed $`m\ge2`$. The spectral-tail result bounds $`E(D)/q`$ below one by a uniform positive gap, because $`\mathrm{rank}D\le\binom m2`$. The finite multipliers tend uniformly to one on these radii by compactness and sequential convergence. Thus the factor in parentheses is at least some $`\eta_{K,m}\gt 0`$ in the continuum and at all sufficiently large finite orders. For any near-optimal sequence with $`q`$ bounded away from zero, $`\rho`$ must tend to one, even for adaptively chosen $`U`$. This conclusion concerns correlation measured in the $`B`$-quadratic form.
