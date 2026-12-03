# Plücker duals supported on synchronized Hankel coefficient arrays

**English** · [简体中文](hankel.zh-CN.md) · [Endpoint tests](README.md) · [Finite-rank rigidity](../plateau/rank.md) · [Original Hankel mixtures](../plateau/density.md)

## The face and its representation

Let $`U`$ be a real Hilbert space with an orthonormal basis $`(e_i)`$, either of finite dimension $`d\ge2`$ or countably infinite. Put $`V=U\otimes\ell^2(\mathbb N_0)`$, $`e_{i,\alpha}=e_i\otimes e_\alpha`$, $`W=\bigwedge^2 V`$, and $`W_0=\bigwedge^2 U`$. Distinct orthonormal coefficient vectors have a unit wedge. A positive trace-class operator is *feasible* if it annihilates, in trace pairing, every bounded real symmetric quadratic relation vanishing on decomposable wedges. Equivalently it satisfies the four-index Plücker equations on all finite coefficient spaces. The equivalence follows by compressing a trace-class operator to an increasing sequence of finite coefficient spaces and taking the trace-norm limit.

Define the closed subspace $`S\subset W`$ by the following coordinate conditions on $`z`$. For $`i\lt j`$,

```math
\langle z,e_{i,\alpha}\wedge e_{j,\beta}\rangle=z_{ij,\alpha+\beta} \qquad(\alpha,\beta\ge0).
```

All coordinates within a single chain $`i=j`$ are zero. Coordinates in the opposite order are obtained by antisymmetry. In particular

```math
\|z\|^2=\sum_{i\lt j}\sum_{s\ge0}(s+1)|z_{ij,s}|^2,\qquad z\in S .
```

For a fixed $`i\lt j`$, all ordered pairs $`(\alpha,\beta)`$ occur, including those with $`\alpha\gt \beta`$. Each resulting unit wedge is counted once.

For $`-1\lt t\lt 1`$ define the coefficient isometry $`J_t:U\to V`$ and its exterior square $`L_t`$ by

```math
J_t e_i=\sqrt{1-t^2}\sum_{\alpha\ge0}t^\alpha e_{i,\alpha}, \qquad L_t=\bigwedge\nolimits^2 J_t.
```

**Representation theorem.** A trace-one feasible $`B`$ is supported on $`S`$ if and only if there are a probability measure $`\eta`$ on $`(-1,1)`$ and a trace-norm measurable family $`K(t)`$ of trace-one feasible operators on $`W_0`$ such that

**(1)**

```math
B=\int_{(-1,1)} L_tK(t)L_t^*\,d\eta(t).
```

The integral converges in trace norm. The measure $`\eta`$ is unique, and $`K(t)`$ is unique up to $`\eta`$-null sets. In the finite-template case every integrand is a feasible state of rank at most $`\binom d2`$.

The supported states form an exposed face of the full trace-one feasible set. The exposing observable is the orthogonal projection $`P_S`$, since $`\mathrm{tr}(P_SB)=1`$ precisely when $`B`$ is supported on $`S`$. The extreme states of this face are exactly the lifts $`L_t K L_t^*`$ of single extreme trace-one feasible states $`K`$ on $`W_0`$ at a single parameter $`t`$. The conclusions concern this specified support. In particular, the theorem does not require a general Toeplitz optimizer to have Hankel coefficient arrays.

## Four-index equations force matrix moments

Factor $`B=F^*F`$ with $`F`$ Hilbert–Schmidt, taking its output space to be $`\overline{\mathrm{ran}F}`$. Support in $`S`$ gives

```math
F(e_{i,\alpha}\wedge e_{j,\beta})=w_{ij,\alpha+\beta}, \qquad w_{ji,s}=-w_{ij,s},\qquad w_{ii,s}=0 .
```

Indeed the difference of any two coefficient wedges giving the same specified coordinate is perpendicular to $`S`$ and is killed by $`F`$. Thus

**(2)**

```math
\sum_{i\lt j}\sum_{s\ge0}(s+1)\|w_{ij,s}\|^2=\mathrm{tr}B .
```

Fix four base labels $`i,j,k,l`$ and an integer $`N\ge1`$. For $`0\le h\le N`$ set

```math
\begin{aligned} f(h)&=\langle w_{ij,h},w_{kl,N-h}\rangle,\\ g(h)&=\langle w_{ik,h},w_{jl,N-h}\rangle,\\ p(h)&=\langle w_{il,h},w_{jk,N-h}\rangle . \end{aligned}
```

The four-index relation for the full labels $`(i,\alpha),(j,\beta),(k,\chi),(l,\delta)`$ gives

**(3)**

```math
f(\alpha+\beta)-g(\alpha+\chi)+p(\alpha+\delta)=0,\qquad \alpha+\beta+\chi+\delta=N .
```

These relations also hold for repeated base labels. Start with any four nonnegative indices of sum $`N-1`$. Write $`E_\alpha,E_\beta,E_\chi,E_\delta`$ for the left sides of (3) obtained by adding one to the indicated index. All four expressions vanish. Pairwise cancellation of the $`g`$ and $`p`$ terms gives

```math
0=E_\alpha+E_\beta-E_\chi-E_\delta =2\bigl[f(\alpha+\beta+1)-f(\alpha+\beta)\bigr].
```

Taking $`(\alpha,\beta,\chi,\delta)=(0,h,N-1-h,0)`$ covers every $`h=0,\ldots,N-1`$, so $`f`$ is constant along the entire antidiagonal. At $`N=0`$ there is just one entry. It follows that for every pair of base wedges $`I,J`$ and all $`m,n\ge0`$,

**(4)**

```math
\langle w_{I,m},w_{J,n}\rangle=A_{IJ,m+n}.
```

Thus the Plücker equations make each entire matrix entry depend only on the total degree. Separate Hankel dependence of the input columns alone would only give dependence on the ordered pair $`(m,n)`$.

## The common shift and the representing measure

For any finite family of real scalars $`c_{I,m}`$ put $`b_h=\sum_{I,m}c_{I,m}w_{I,m+h}`$ and $`a_h=\|b_h\|`$. Equation (2) bounds $`a_h`$ uniformly in $`h`$ for this fixed family. Equation (4) gives $`a_{h+1}^2=\langle b_h,b_{h+2}\rangle\le a_h a_{h+2}`$. If $`a_0=0`$, this forces $`a_1=0`$. If $`a_1\gt a_0\gt 0`$, all subsequent ratios $`a_{h+1}/a_h`$ are at least $`a_1/a_0\gt 1`$, contradicting boundedness. Therefore $`a_1\le a_0`$ in all cases. The simultaneous shift $`Tw_{I,m}=w_{I,m+1}`$ is well defined and contractive. Equation (4) makes it symmetric on a dense domain, so it extends to a bounded self-adjoint contraction on the output space.

Define $`\Gamma:W_0\to\overline{\mathrm{ran}F}`$ by $`\Gamma(e_i\wedge e_j)=w_{ij,0}`$ for $`i\lt j`$. It is Hilbert–Schmidt by (2). If $`P_T`$ is the spectral resolution of $`T`$, then

```math
\Sigma(E)=\Gamma^*P_T(E)\Gamma,\qquad \mu(E)=\mathrm{tr}\Sigma(E), \qquad A_{IJ,N}=\int_{[-1,1]}t^N\,d\Sigma_{IJ}(t).
```

$`\Sigma`$ is a finite positive trace-class-operator-valued measure. Countable additivity in trace norm follows from positivity and countable additivity of its trace. All scalar entries are absolutely continuous with respect to $`\mu`$. For any four base labels, (3) and (4) give every moment, including the zeroth, of the signed measure

```math
\Sigma_{ij,kl}-\Sigma_{ik,jl}+\Sigma_{il,jk}
```

equal to zero. Polynomials are uniformly dense on $`[-1,1]`$, so each such signed measure vanishes identically. The same moment uniqueness determines every entry of $`\Sigma`$ from $`B`$.

Here is the density construction, also for an infinite template. Take the scalar Radon–Nikodym derivatives $`k_{IJ}=d\Sigma_{IJ}/d\mu`$. Positivity on finitely supported rational vectors holds off one null set, since there are only countably many such tests. Moreover $`k_{II}\ge0`$ and $`\sum_I k_{II}=1`$ almost everywhere by monotone convergence. Thus every finite principal submatrix is positive with norm at most one. These submatrices define a positive operator $`K(t)`$ on $`W_0`$ of trace one. Its finite matrix compressions are measurable and converge pointwise in trace norm, so $`K(t)`$ is trace-norm measurable. There are only countably many four-index equations. Their measure identities give all their scalar density identities on one set of full measure. Hence $`K(t)`$ is feasible there, including against every bounded relation by finite coefficient compression. This construction gives $`d\Sigma(t)=K(t)\,d\mu(t)`$.

By (2), Tonelli's theorem and the geometric series,

**(5)**

```math
\mathrm{tr}B =\int_{[-1,1]}\sum_{s\ge0}(s+1)t^{2s}\,d\mu(t) =\int_{[-1,1]}(1-t^2)^{-2}\,d\mu(t),
```

where the integrand is $`+\infty`$ at the endpoints. The finite trace excludes either endpoint atom. Set $`d\eta(t)=(1-t^2)^{-2}d\mu(t)`$ on $`(-1,1)`$. Its mass is one. The $`(i,\alpha;j,\beta)`$ vs. $`(k,\chi;l,\delta)`$ entry of the proposed integral (1) is

```math
\int_{(-1,1)}(1-t^2)^2t^{\alpha+\beta+\chi+\delta} k_{ij,kl}(t)\,d\eta(t).
```

This is the entry of $`B`$ by (4). The same-chain entries vanish on both sides. Norm continuity of $`J_t`$ on $`(-1,1)`$ and trace-norm measurability of $`K(t)`$ give a measurable integrand of trace norm one. These observations prove (1). Conversely each integrand is feasible by exterior-square pushforward, supported on $`S`$, positive and of trace one. Integration preserves these properties. Finally, any such representation reconstructs the same $`\Sigma`$ by its moments; (5) then specifies $`\eta`$ and its density $`K`$ uniquely.

## Extreme points and the Toeplitz consequence

For states in this face the measure $`K(t)\,d\eta(t)`$ is unique and depends affinely on the state, as follows from $`\Sigma`$ and (5). If $`\eta`$ is not a point mass, split it over a Borel set of mass strictly between zero and one. The normalized restrictions give different feasible states by uniqueness. If it is a point mass, a nontrivial splitting of the template state gives a splitting of its lift. Conversely, a decomposition of a supported state into two positive states leaves both supported on $`S`$. Uniqueness forces both to have the original parameter when the measure is a point mass. Extremality of the single template state forces both components to agree. This proves the asserted classification of extreme points, also in the full feasible set for states belonging to this face.

**Exact rank.** The state $`B`$ has finite rank if and only if $`\eta`$ consists entirely of finitely many distinct atoms $`t_1,\ldots,t_m`$ and every $`K(t_j)`$ has finite rank. In that case

```math
\mathrm{rank}B=\sum_{j=1}^m\mathrm{rank}K(t_j).
```

In fact, if $`B`$ has rank $`r\lt \infty`$, the output space of its factor $`F`$ has dimension $`r`$. The spectral resolution of $`T`$ on that space has at most $`r`$ points, so (5) makes $`\eta`$ purely finitely atomic. Each positively weighted summand of (1) is dominated by $`B`$ and consequently has finite rank. In the other direction the ranges of the distinct lifted fibers form a direct sum for any finite set of parameters. To see this, suppose $`\sum_{j=1}^m L_{t_j}v_j=0`$ with $`v_j\in W_0`$. Taking coordinates with copy indices $`(s,0)`$ on two distinct chains yields the $`W_0`$-valued equations $`\sum_j t_j^s(1-t_j^2)v_j=0`$, $`0\le s\lt m`$. The Vandermonde matrix is invertible, and $`1-t_j^2\gt 0`$, so each $`v_j=0`$. The range of a finite sum of positive finite-rank operators is the sum of their ranges, proving the formula.

The same description applies if each vector $`(z_{ij,s})_{i\lt j}`$ is required to belong to a fixed closed subspace $`D\subset W_0`$. The dense-span description of this smaller coefficient support is obtained from $`L_t D`$ for $`t`$ in any subinterval of $`(-1,1)`$ of positive length. In fact, for fixed $`v\in D`$ the pairing of a supported $`z`$ with $`L_t v`$, after division by $`1-t^2`$, is the power series $`\sum_s(s+1)\langle z_s,v\rangle t^s`$. It is analytic for $`|t|\lt 1`$ by the norm formula in the first section. Vanishing on the subinterval forces all coefficients to vanish. On a state supported in the smaller space, $`\Gamma`$ kills $`D^\perp`$ by testing the two chain indices both equal to zero. Consequently $`\Sigma`$, and hence $`K(t)`$ almost everywhere, is supported in $`D`$. The converse follows directly from (1). This also explains why an interval used to generate the closed coefficient support does not itself restrict the spectral parameter to that interval.

Now place $`V`$ isometrically in the real coefficient band $`L^2([-a,a])`$ of the Toeplitz SOS problem. The commutator objective is $`\mathrm{tr}(C_aB)`$ with the half-squared-commutator normalization, and its supremum is $`\gamma(a)`$. If $`0\lt a\lt b\lt 1`$ and $`\gamma(a)=\gamma(b)\gt 0`$, finite-rank rigidity excludes attainment by any finite-rank feasible state at $`a`$. For finite $`d`$, each state under the integral in (1) is such a test. Its objective is strictly below $`\gamma(a)`$, so the integral is strictly below $`\gamma(a)`$ as well. More uniformly, let $`K_0`$ be a compact subset of $`[a_-,a_+)`$ inside a positive-length unit level. At coefficient dimension $`d`$ the uniform near-optimizer rank bound gives a constant $`\delta(K_0,d)\gt 0`$ such that every state supported on such a face has objective at most $`1-\delta(K_0,d)`$ throughout $`K_0`$. Apply the bounded-rank gap to each integrand before integration. The coefficient-space embeddings and the chains can vary with the bandwidth and the test. [Finite-rank rigidity for the Toeplitz SOS multiplier](../plateau/rank.md)

For a separable infinite template the point-mass conclusion for extreme states still holds. The template state at that parameter can itself have infinite rank, so the finite-template exclusion and the uniform rank bound do not follow in that case. The theorem leaves open the length of the unit level for unrestricted physical optimizers.
