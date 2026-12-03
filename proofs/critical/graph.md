# Occupation graphs of real Plücker duals

**English** · [简体中文](graph.zh-CN.md) · [Stability on four vertices](four-vertices.md) · [Two-direction covers](two-directions.md)

## Decomposition at cut vertices

Let $`V`$ be a real separable Hilbert space. A feasible dual is a positive trace-class operator $`B`$ on $`\Lambda^2V`$ satisfying all linear Plücker equations. Writing $`B(xy,zt)=\langle B(x\wedge y),z\wedge t\rangle`$, the equation is

**(1)**

```math
B(xy,zt)-B(xz,yt)+B(xt,yz)=0 .
```

It suffices to check (1) on four distinct basis vectors. Fix any orthonormal coefficient basis $`(e_i)`$. The **occupation graph** $`G`$ has the edge $`ij`$ when $`\mu_{ij}=B(e_i e_j,e_i e_j)\gt 0`$. An unoccupied wedge lies in $`\ker B`$. A block is a maximal vertex-biconnected subgraph, with each bridge counted as a two-vertex block. Isolated vertices play no role. Write $`W_D`$ for the closed linear span of the edge wedges of a block $`D`$, and $`S_o`$ for the closed span of the occupied edges incident to $`o`$.

**Theorem 1.** There is a decomposition

**(2)**

```math
B=\sum_{D\ {\rm block}} B_D+\sum_{o\ {\rm cut\ vertex}} T_o
```

into positive feasible duals. The sums converge in trace norm, $`B_D`$ is supported on $`W_D`$, and $`T_o`$ is supported on $`S_o`$. Each $`T_o`$ is a trace-norm sum of positive multiples of projections onto unit simple bivectors $`e_o\wedge v`$. Formula (2) holds for finite or countably infinite graphs.

First consider a connected graph with a cut vertex $`o`$. Index the components of $`G-\{o\}`$ by $`\alpha`$. Let $`N_\alpha`$ be the span, with closure, of edges internal to $`\alpha`$, and $`S_\alpha`$ the span of the edges from $`o`$ to $`\alpha`$. For $`\alpha\ne\beta`$,

**(3)**

```math
B(N_\alpha,N_\beta)=0,\qquad B(N_\alpha,S_\beta)=0.
```

For an internal edge $`ij`$ and an edge $`k\ell`$ in a different component, each of the other two pairings in (1) uses an absent edge. The same argument with $`k=o`$ proves the second equality. Distinct components of an initially disconnected graph similarly have zero covariance between their edges.

Put $`Z=B^{1/2}`$ and let $`P_\alpha`$ be the orthogonal projection onto $`\overline{Z N_\alpha}`$. These projections have pairwise orthogonal ranges by (3). The positive dual $`B_\alpha=Z^{\ast}P_\alpha Z`$ is supported on $`N_\alpha\oplus S_\alpha`$. All pairings involving $`N_\alpha`$ agree there with those of $`B`$. Thus within this component only pairings of two star edges can change. Such edges both contain $`o`$, and no term of (1) on four distinct vertices pairs two of them. All other four-vertex tests are zero by support. This proves feasibility of $`B_\alpha`$.

The residual $`Z^{\ast}(I-\sum_\alpha P_\alpha)Z`$ is positive and supported on the star of $`o`$. Every vector there has the form $`e_o\wedge v`$, so its spectral decomposition gives simple feasible rank-one summands. The projection sum converges strongly when there are infinitely many components. Positivity and summability of the traces give trace-norm convergence of the associated duals.

In a finite graph repeat this split in each piece using the original induced graph as an upper bound for its support. All summands are dominated by the original positive dual, so every originally absent edge still has zero row. Each recursive piece at a genuine cut has fewer vertices. Blocks remaining within the pieces are the original blocks, and all stars can be assigned to their cut vertices. This proves (2) in finite dimension. One can equivalently assign a terminal piece supported on a single edge to the unique original block containing that edge.

For the countable case compress both coefficient slots to increasing finite sets $`F_m`$ exhausting the basis. The compressed duals $`B_m`$ remain feasible and converge to $`B`$ in trace norm. Apply the finite result and assign its summands to the countable collection of blocks and cut-vertex stars of the full graph. A finite biconnected subgraph lies in a unique full block. An edge alone is assigned to its unique full block. A star at a cut of the finite graph can be assigned to the same cut in the full graph, if it is a genuine cut there. Otherwise all its incident edges lie in one full block. These assertions also follow from the elementary block description by chains of finite cycles sharing an edge, with bridges treated separately.

Write $`X_{m,t}`$ for the resulting sum at each full block or star $`t`$. Take a single subsequence on which every $`X_{m,t}`$ has a weak operator limit $`X_t`$, using the uniform trace bound and separability. Positivity, support, and (1) pass to the limit. Every finite sum of the $`X_t`$ is dominated by $`B`$. For a fixed edge $`ij`$, at most three of the subspaces in this collection contain $`e_i\wedge e_j`$, namely its full block and the possible cut stars at $`i,j`$. Thus passing to the limit loses none of its diagonal mass. The positive difference $`B-\sum_t X_t`$ has zero diagonal and vanishes. The traces of all summands add to $`\mathrm{tr}B`$, which gives the claimed trace-norm series.

## Extreme rays and strict finite witnesses

A nonsimple extreme ray has a connected occupation graph with no cut vertex in every orthonormal coefficient basis, after isolated vertices are deleted. Indeed any nonzero summand of (2) must be proportional to the original ray. A star-supported extreme ray is a single simple projection. A summand supported on one block can be proportional to $`B`$ only if the block contains all occupied edges. This is a necessary condition for extremality.

Let $`C`$ be a bounded energy operator for which every unit simple bivector $`u`$ satisfies $`\langle Cu,u\rangle\le1`$. The natural real Toeplitz half-commutator Gram has this property. It follows in finite dimension from the Böttcher–Wenzel inequality applied to the orthonormal matrix coefficients of the bivector. In the continuum, approximate two coefficient profiles by smooth profiles and then by the usual finite Toeplitz sampling on a fixed band $`a\lt 1`$. The norm and half-commutator quadratic form converge under these approximations.

If $`\mathrm{tr}(CB)\gt \mathrm{tr}B`$, every chosen coefficient basis admits a finite vertex set $`F`$ and a positive feasible $`D\le B_F`$, with

**(4)**

```math
\mathrm{tr}(CD)\gt \mathrm{tr}D ,
```

whose own occupation graph is vertex-biconnected and has at least five vertices. Here $`B_F=(\Lambda^2P_F)B(\Lambda^2P_F)`$. Indeed the strict inequality survives a sufficiently large finite compression. In (2) at least one block summand still has positive excess. If its own graph is disconnected or has a cut vertex, split again and select a positive-excess component. Each such selection reduces the number of active vertices. A star summand has nonpositive excess.

In at most three coefficient dimensions every bivector is simple. In four dimensions choose an orientation and the Hodge star $`*`$ on $`\Lambda^2\mathbb R^4`$. The sole Plücker constraint is $`\mathrm{tr}(*D)=0`$. The self-adjoint matrix $`D^{1/2}*D^{1/2}`$ has a zero-diagonal orthonormal basis. To construct one, select a unit vector of zero quadratic value from a trace-zero compression and iterate on its orthogonal complement. The resulting columns $`w_j=D^{1/2}e_j`$ satisfy $`w_j\wedge w_j=0`$ and $`D=\sum_j w_jw_j^{\ast}`$. They are simple or zero. This proves the lower limit of five vertices in (4). The conclusion supplies a feasible summand of a finite compression. The proof makes no identification of this summand with a principal compression to one block.

## Energy and the two ends of the unit level

At any fixed band let $`\gamma`$ be the full trace-one feasible supremum and $`g_R`$ the supremum restricted to rank at most $`R`$. Write $`E(B)=\mathrm{tr}(CB)`$ and assume $`\mathrm{tr}B=1`$. For $`m\ge2`$ put $`R=\max(1,\binom m2)`$. The directly observable quantity

```math
M_m(B)=\sum_{\substack{ij\ {\rm an\ occupied\ edge}
\\                   \text{its block has more than }m\text{ vertices}}}\mu_{ij}
```

obeys

**(5)**

```math
E(B)\ \le\ g_R(1-M_m(B))+\gamma M_m(B).
```

All block terms on at most $`m`$ vertices have rank at most $`R`$, and the star terms are sums of rank-one feasible terms. The large-block terms have total trace $`t\le M_m(B)`$. In fact all their diagonals lie on those edges and the remaining diagonal contributions are nonnegative. Add the energy bounds on (2) and use $`g_R\le\gamma`$ to obtain (5).

For the continuous Toeplitz multiplier write its unit level as $`[a_-,a_+]`$. Suppose it has positive length. For every $`a\in[a_-,a_+)`$, any trace-one optimizer in **every** orthonormal coefficient basis has all its occupied edges in infinite vertex-biconnected blocks. No bridge and no finite block can carry positive occupation. To prove this, the established finite-rank rigidity theorem excludes every nonzero finite-rank feasible dual dominated by an optimizer at $`a`$. All finite-block terms and all simple summands of the star terms in (2) consequently vanish. Distinct blocks share no edges. This also treats graphs with arbitrarily large finite blocks.

On a fixed compact subset $`K\subset[a_-,a_+)`$, for each $`R`$ the established moving-band compactness and finite-rank rigidity give a uniform gap $`\gamma-g_R\ge\eta_{K,R}\gt 0`$ in the continuum and in all sufficiently large discrete orders with $`b/n\in K`$. For the finite orders the full multiplier tends uniformly to one on these radii. Formula (5) then gives

**(6)**

```math
1-M_m(B)\le\frac{\gamma-E(B)}{\eta_{K,R}} .
```

The basis can change with the dual, the order, and the band. The occupation graph here is defined by exact positive diagonals. In particular, feasible duals with every block of size at most $`m`$ have a uniform energy gap.

## Two-vertex separators and cycle blocks

Two-vertex separators can occur in true extreme rays of arbitrarily high rank. Let $`m\ge5`$ be odd, index cyclically, and put $`f_i=e_i\wedge e_{i+1}`$. On the orthonormal family $`(f_i)_{i=0}^{m-1}`$ take

**(7)**

```math
B_m=2\cos(\pi/m)I+A(C_m),
```

where $`A(C_m)`$ is the adjacency matrix of the cycle. Extend by zero to the remaining wedges. Its eigenvalues on the cycle are $`2\cos(\pi/m)+2\cos(2\pi j/m)`$. Exactly two vanish and all others are positive. All disjoint edge pairings vanish, so $`B_m`$ satisfies the Plücker equations. The occupation graph is precisely the cycle.

For a feasible $`0\le D\le B_m`$, every missing edge is in $`\ker D`$. No four vertices of $`C_m`$ support two distinct perfect matchings, since that would produce a four-cycle. Equation (1) therefore forces zero covariance between disjoint cycle edges. In the $`f_i`$ basis, write $`d_i`$ for the diagonal and $`c_i`$ for the entry between $`f_i,f_{i+1}`$. The complex vector with entries $`e^{\mathrm i\theta j}`$, $`\theta=\pi-\pi/m`$, belongs to $`\ker B_m`$ and hence to $`\ker D`$ after complexification. Each row gives

```math
c_{i-1}e^{-\mathrm i\theta}+d_i+c_i e^{\mathrm i\theta}=0.
```

Thus $`c_i=c_{i-1}`$ and $`d_i=2\cos(\pi/m)c_i`$. This proves extremality of (7) in the full feasible cone. Its rank is $`m-2`$. Cycles have treewidth two and can be disconnected by removing two vertices. The example establishes the limit of the one-cut splitting as a general statement about feasible rays. It supplies no strict Toeplitz energy test by itself.

There is a stronger energy estimate specific to cycle support. Suppose $`C\ge0`$ and the supremum on unit simple bivectors is $`s`$. For any trace-one feasible dual supported on the edges of a single cycle of length $`m\ge5`$,

**(8)**

```math
E(B)\le s\,\sec(\pi/m).
```

As above, (1) leaves only the diagonal and nearest-neighbor entries of $`B`$ on the cycle of edges. Write $`w_j=(2/m)^{1/2}\sin(\pi j/m)`$ for $`0\le j\lt m`$. For each cyclic translate, multiply the occupied edge coordinates by that translate of $`w`$ and apply the same weights to both sides of $`B`$. Each resulting matrix is positive. Its disjoint-edge pairings are zero, so it remains feasible, and the omitted edge leaves a forest. Theorem 1 decomposes it into simple terms. The translates have squared sum one at each edge and nearest-neighbor product sum $`t=\cos(\pi/m)`$. The latter equality follows from the sine recurrence on the path with zero endpoints. The sum of all filtered matrices is $`tB+(1-t)\mathrm{diag}B`$, of trace one. Its energy is at most $`s`$, and the diagonal energy is nonnegative. This proves (8).

Consequently (6) has an energy-gap counterpart for graphs whose blocks are bridges or cycles of arbitrary length. On the compact set $`K`$ above, choose a length $`m_0`$ so large that $`g_1\sec(\pi/m_0)`$ is bounded below the full multiplier by a uniform positive amount. Such a choice follows from the rank-one gap and boundedness of the multipliers, also in the large finite orders. All shorter cycles have bounded coefficient dimension and share a finite-rank gap. Summing over (2) yields a uniform energy gap for the entire class. For cycles on three or four vertices one can also use the simple decomposition proved above. None of these conclusions asserts whether the unit level has positive length.

The Toeplitz results used for (5)–(8) are the [finite-rank rigidity and uniform spectral-gap theorem](../plateau/rank.md), [compactness of dual optimizers](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-dual-compactness.md), and the [unconditional limiting bandwidth theorem](../toeplitz-sos-threshold-selection.md).

## Four-cycle components in a marginal eigenbasis

Use the coefficient marginal $`R=\mathrm{tr}_2(\iota B\iota^{\ast})`$, where $`\iota(u\wedge v)=(u\otimes v-v\otimes u)/\sqrt2`$. Choose any real orthonormal eigenbasis of $`R`$, including its kernel. Write $`ij=e_i\wedge e_j`$ with its indicated sign, so $`ji=-ij`$. In this basis

**(9)**

```math
2R_{ik}=\sum_j B(ij,kj).
```

The sum converges absolutely by positivity and Cauchy–Schwarz, using the two summable diagonal rows of wedge occupations.

Make an equivalence relation on the occupied edges by declaring the four edges of every four-cycle equivalent and taking the transitive closure. An edge on no four-cycle is a singleton class. Thus each two distinct edges in a class are connected by a finite chain of four-cycles, consecutive cycles sharing an edge.

**Theorem 2.** In any marginal eigenbasis, the covariance of two different occupied edges vanishes unless both lie on a common four-cycle. The principal compressions of $`B`$ to the individual four-cycle classes are positive feasible duals. They add to $`B`$ in trace norm and each compressed marginal remains diagonal in the same basis.

For disjoint edges with nonzero covariance, (1) forces a second nonzero matching of the four vertices. The two matchings form a four-cycle. For edges $`ij,kj`$ with nonzero covariance, $`i\ne k`$ and (9) has zero left-hand side. There is another nonzero summand at some $`\ell\notin\{i,j,k\}`$. The cycle $`i,j,k,\ell,i`$ contains both original edges. This proves the covariance assertion and block diagonality.

On any four distinct vertices, if one pairing in (1) is nonzero there is at least one other. The four edges in any two such matchings form a single four-cycle, so all nonzero terms of that equation belong to the same class. Each principal block therefore satisfies (1) separately. For $`i\ne k`$, any two nonzero summands of (9) similarly have their edges in a single four-cycle. Hence all nonzero terms for this pair $`i,k`$ occur in the same class, and (9) vanishes on each compression. Positivity and summability of the diagonal occupations give trace-norm convergence.

Every trace-one extreme dual has all its occupied edges in a single such class in any marginal eigenbasis. The singleton case gives a coordinate simple projection. On a nontrivial unit interval every occupied edge of every optimizer, at every $`a\in[a_-,a_+)`$, belongs to an infinite four-cycle class in each marginal eigenbasis. Otherwise a finite class would be a nonzero finite-rank feasible summand. In particular, every occupied edge is linked by finite overlapping chains of four-cycles to arbitrarily many vertices. This is stronger than the existence of arbitrarily large finite classes elsewhere in the graph. The theorem allows infinite classes and imposes no bound on the length of a required chain. A four-cycle-free occupation graph in a marginal eigenbasis gives a sum of coordinate simple projections, regardless of its degrees or the sizes of its biconnected blocks.

The same decomposition gives (5) with $`M_m`$ replaced by the total occupation of four-cycle classes having more than $`m`$ vertices. Here the mass of the large compressions is exactly the observed mass because the whole decomposition is block diagonal.

### Approximate graph tests in a marginal eigenbasis

Fix a compact set $`K\subset[a_-,a_+)`$ in a nontrivial unit interval and $`m\ge2`$. There are $`\varepsilon,\tau\gt 0`$ and $`N`$ such that every trace-one feasible dual of energy $`\ge1-\varepsilon`$ leaves trace at least $`\tau`$ outside **every** graph all of whose four-cycle classes have at most $`m`$ vertices, in **every** marginal eigenbasis. This holds at continuous radii in $`K`$ and at finite orders $`n\ge N`$ with $`b/n\in K`$. The comparison graph may include edges of zero occupation.

To prove this, assume that the omitted trace tends to zero along near-optimizers and pass to a limiting radius in $`K`$. Moving-band compactness puts the continuous duals in a common coefficient space with trace-norm limit $`B`$. For finite orders use the two-channel coefficient isometries to obtain a trace-norm limit with positive-weight channels equal, after normalization, to continuum optimizers. The isometries preserve the graph mass and the marginal eigenbasis on their image. Add isolated zero directions outside this image. [Two-channel reconstruction](../plateau/reconstruction.md)

The coefficient marginals converge in trace norm to $`R`$. For each positive eigenvalue of $`R`$, the associated cluster of spectral projections converges in operator norm and has eventually constant finite rank. Order the arbitrary marginal eigenbases by eigenvalue. Inside each positive cluster take a subsequence along which the chosen finite orthonormal lists converge in norm, and diagonalize over the clusters. The limits form an eigenbasis of $`(\ker R)^\perp`$, which contains the entire one-coordinate support of $`B`$. Extract once more so adjacency of each pair of these indices is constant eventually. In this limiting graph the omitted-mass hypothesis forces all missing edges to have zero occupation for $`B`$. A class with more than $`m`$ vertices is witnessed by finitely many four-cycles joined in finite chains, so every class in the limiting graph still has at most $`m`$ vertices. Passage to the occupied subgraph can only split such classes. Theorem 2 now decomposes $`B`$ into finite-rank feasible duals. In the continuous case this contradicts rank rigidity. For the doubled coefficient space compress the resulting summands to either positive-weight channel, obtaining the same contradiction in that channel.

A finite estimate for four-cycle-free graphs also follows directly. Let $`P`$ project to the wedge edges of any such comparison graph in a marginal eigenbasis, put $`S=PBP`$, let $`\epsilon=\mathrm{tr}((I-P)B)`$, and write $`D=\mathrm{diag}B`$ in the full wedge basis. For trace-one $`B`$,

**(10)**

```math
\|B-D\|_{\rm HS}^2\le22\epsilon .
```

Indeed $`B^2\le B`$, so the sum of $`|B_{ef}|^2`$ over ordered pairs with at least one omitted edge is at most $`2\epsilon`$. On four distinct vertices at most one perfect matching can consist entirely of graph edges. Its covariance squared is at most twice the sum of those for the other two matchings by (1). Summing this inequality over all four-sets, with each unordered pair and its transpose counted, bounds the squared sum for included disjoint-edge pairs by $`4\epsilon`$.

For included pairs sharing a vertex, two distinct outer indices $`i,k`$ have at most one common neighbor. Thus each such matrix entry, with its wedge-orientation sign, occurs alone in the $`ik`$ entry of $`2\mathrm{tr}_2(\iota S\iota^{\ast})`$. The corresponding marginal entry for $`B`$ is zero. Partial trace contracts the trace norm on self-adjoint operators, and $`\|B-S\|_1\le2\sqrt\epsilon`$ by factoring $`B=B^{1/2}B^{1/2}`$ and using Hilbert–Schmidt Cauchy–Schwarz on $`(I-P)B+PB(I-P)`$. Hence the squared sum for distinct included pairs sharing a vertex is at most $`16\epsilon`$. The three bounds give (10).

For $`C\ge0`$ let $`s`$ again be its trace-one simple supremum and $`t_r(B)`$ the eigenvalue mass of $`B`$ after its largest $`r`$ eigenvalues. Formula (10) yields

**(11)**

```math
E(B)\le s+\|C\|\bigl(t_r(B)+\sqrt{22r\epsilon}\bigr).
```

The diagonal $`D`$ is a true simple mixture. For the spectral truncation $`B_r`$, the positive part of $`B_r-D`$ has rank at most $`r`$. Since $`B_r-D\le B-D`$, the min–max principle bounds its positive eigenvalues by those of $`B-D`$. Therefore $`\mathrm{tr}(B-D)_+\le t_r(B)+\sqrt r\,\|B-D\|_{\rm HS}`$. Using $`0\le C\le\|C\|I`$ proves (11). This estimate holds at each finite order and in the continuum without a platform assumption.

### An unconditional short-band gap without a rank or spectral-tail assumption

Fix $`0\lt A\lt A_0\lt A'\lt 1`$. Let $`s(A')`$ be the continuous simple supremum on $`I_{A'}`$, and let $`u_{\ast}\lt 23/25`$ be the established bound for the realified complex high-frequency contribution. The [simple-wedge theorem](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-unit-level-duals.md) gives $`s(A')\le1-d(A',2)^2\lt 1`$. Set $`c_A=\max(s(A'),u_{\ast})\lt 1`$, choosing the intermediate radii once for this $`A`$. There is a finite constant $`K_A`$ for which every trace-one feasible dual and every four-cycle-free comparison graph in a marginal eigenbasis satisfy

**(12)**

```math
\begin{aligned}
 E_a(B)&\le c_A+K_A\epsilon^{1/4} &&(a\le A),
\\  E_{n,b}(B)&\le c_A+K_A\bigl(\epsilon^{1/4}+n^{-1}\bigr)
                                      &&(b/n\le A).
\end{aligned}
```

Here $`\epsilon`$ is the trace outside the comparison graph in the original coefficient space. In particular on any fixed proper band, true witnesses approaching or exceeding one must leave a uniformly positive trace outside **every** four-cycle-free graph in every marginal eigenbasis, in the continuum and at all sufficiently large finite orders. This conclusion does not require equality of the multipliers at two radii.

For the continuous estimate use the real low-frequency coefficient window with cutoff at $`2N`$ and spatial cutoff supported on $`I_{A'}`$, equal to one on $`I_{A_0}`$. Let $`L`$ be its exterior square, $`t=\mathrm{tr}(LBL^{\ast})`$, and $`d_N=\binom{4N+1}{2}`$. Then $`L`$ is a contraction and $`\mathrm{rank}L\le d_N`$. The low/complex-high comparison on these fixed bands gives

**(13)**

```math
E(B)\le\mathrm{tr}(C_{A'}LBL^{\ast})+u_{\ast}(1-t)+O_A(N^{-1}).
```

The operator error holds for every input. The trace budget for the high term can first use the uncut low trace, which is at least $`t`$. Its proof moves translation by one smooth Fourier window between slots at first-moment cost $`O(N^{-1})`$, and uses a Jackson approximation of the fixed Lipschitz kernel with the same error to separate the two conjugate high-frequency parts. [Real and complex window comparison](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-dual-compactness.md) · [Quantitative window estimate, equation (5)](same-band.md)

The image $`LDL^{\ast}`$ of the diagonal is still a sum of simple positive projectors, since $`L`$ is the exterior square of a coefficient map. Write $`s=s(A')`$. Using (10), the rank of the low window and the trace–Hilbert–Schmidt norm inequality gives

```math
\begin{aligned}
 \mathrm{tr}\big((C_{A'}-sI)LBL^{\ast}\big)
 &\le \big|\mathrm{tr}\big((C_{A'}-sI)L(B-D)L^{\ast}\big)\big|
\\  &\le \|C_{A'}-sI\|\sqrt{d_N}\,\|B-D\|_{\rm HS}
 \le K_A N\sqrt\epsilon .
\end{aligned}
```

Since $`st+u_{\ast}(1-t)\le c_A`$, (13) is bounded by $`c_A+K_A(N^{-1}+N\sqrt\epsilon)`$.

For finite orders first apply the two real interpolation coefficient maps into $`I_{A_0}`$, with a cutoff equal to one on $`I_A`$. Before any further restriction the sum of their energies differs from the original grid energy by $`O_A(n^{-1})`$ in operator norm, and their exterior-square traces have sum at most one. Apply (13) separately to these two positive feasible outputs, using its homogeneous form. For each new low map use the same comparison of $`B-D`$ in the **original** wedge space, now preceded by the corresponding real interpolation contraction. Each composite still sends every simple bivector to a simple bivector or zero and has rank at most $`d_N`$. The two trace budgets sum to at most one, and the two Hilbert–Schmidt error estimates cost at most $`2K_A N\sqrt\epsilon`$. The interpolation error bound is independent of $`N`$. [Grid interpolation before clipping](same-band.md)

For $`0\lt \epsilon\le1`$, take $`N=\lceil\epsilon^{-1/4}\rceil`$. For $`\epsilon=0`$, let $`N`$ tend to infinity. Absorbing fixed factors in $`K_A`$ proves (12).

If each four-cycle class of the comparison graph uses at most four vertices, the same quarter-power energy estimate holds, including the finite-order error above. The proof repairs the full Plücker equations inside each class. At most $`2\sqrt\epsilon`$ of trace is added when the omitted occupation is $`\epsilon`$. [Four-vertex stability](four-vertices.md)
