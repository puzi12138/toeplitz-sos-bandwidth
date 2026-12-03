# A necessary trace-norm inequality for exact Toeplitz optimizers

**English** · [简体中文](removal.zh-CN.md) · [Endpoint tests](README.md) · [Exposed-point construction](exposed.md) · [Exact energy slices](slices.md)

## Removing a small feasible component

Write $`X=\Lambda^2 V`$ for the real normalized coefficient wedge. Let $`\mathcal K`$ be the cone of positive trace-class operators on $`X`$ satisfying every Plücker identity. For a bounded self-adjoint observable $`C`$, suppose $`\lambda`$ bounds its energy on all trace-one elements of $`\mathcal K`$. Put $`S=\lambda I-C`$ and $`d(B)=\mathrm{tr}(SB)`$ for $`B\in\mathcal K`$. Then $`d(B)\ge0`$, even when the Gram $`S`$ itself is indefinite.

**Theorem.** For $`B,H,D\in\mathcal K`$ with $`\mathrm{tr}D=1`$ and $`\mu\gt 0`$,

```math
\|S\|\;\|B-H-\mu D\|_1 \ \ge\ \bigl(\mu\,d(D)-d(B)\bigr)_+ .
```

Indeed $`d(B)=d(H)+\mu d(D)+\mathrm{tr}(S(B-H-\mu D))`$. Positivity of $`d(H)`$ and trace duality give the claim. No domination by $`B`$ is required. At an exact optimizer, a sequence of decompositions with residual norm $`o(\mu)`$ has normalized component energies tending to the optimal value. The assertion is informative even as $`\mu\downarrow0`$.

For an orthonormal physical pair $`p,q`$, take $`e=p\wedge q`$, $`D=ee^*`$, $`\mu=\langle Be,e\rangle\gt 0`$, $`P=\Lambda^2 P_{\{p,q\}^{\perp}}`$, and $`H=PBP`$. Exterior compression preserves every Plücker relation. On any fixed real Toeplitz band $`0\lt a\le A\lt 1`$, the uniform simple-wedge estimate gives $`\langle C_a e,e\rangle\le1-\eta_A`$ with $`\eta_A\gt 0`$. Hence at an exact trace-one optimizer of $`\lambda=\gamma(a)\ge1`$ we have

```math
\|B-PBP-\mu ee^*\|_1 \ \ge\ \mu\,\frac{\lambda-1+\eta_A}{\|\lambda I-C_a\|}.
```

The same argument works for normalized finite-rank feasible components whenever an upper bound strictly below $`\lambda`$ is available at their rank. If $`a\in[a_-,a_+)`$ on a positive-length unit level, this holds at each fixed rank by the spectral-tail theorem. [Simple-wedge gap](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-unit-level-duals.md) · [Finite-rank gap](../plateau/rank.md)

## The exposed-point construction

The previously constructed dense family uses a Hilbert–Schmidt map $`F:X\to K_0`$ with output columns indexed by unordered pairs of physical labels. An unnormalized feasible dual is $`B=F^*F`$. At successive finite stages one adjoins labels so that $`B/\mathrm{tr}B`$ is the unique feasible density on its closed support. The orthogonal projection onto that support exposes it. The following estimates need just three specifications of that construction. [Exposed-point construction](exposed.md)

1. At stage $`\ell`$ a new positive and a new negative unit label $`p,q`$ give $`Fe=\sqrt\mu\,k`$ for a fresh unit output $`k`$, and every column with one of these labels and a previous label is zero.
2. A column through one of these two labels and a later label belongs to the new mixed output space at that later stage. This space is orthogonal to all previous outputs and to the pure outputs of that stage.
3. The total squared column norm added after this pair is $`\delta\le2^{-\ell}\mu`$. This follows from the stage budgets: each later addition at step $`j`$ costs at most $`2^{-j}\mu`$.

Split the retained wedge $`\mathrm{ran}P`$ into the old wedge $`P_0`$ at the time before the pair was added and its orthogonal complement $`P_1`$ there. Split the deleted wedge as $`\mathbb Re\oplus Q_1`$. We use the same symbols for subspaces and their projections. The columns in $`FQ_1`$ are orthogonal to $`Fe`$ and $`FP_0`$, and $`Fe`$ is orthogonal to $`FP_0`$. Put $`t=\|FQ_1\|_{\rm HS}^2`$ and $`u=\|FP_1\|_{\rm HS}^2`$. Then $`t+u=\delta`$. The deleted diagonal block of $`B-PBP-\mu ee^*`$ is positive of trace $`t`$. Its retained diagonal is zero, and one off-diagonal block has trace norm at most $`\sqrt{\mu u}+\sqrt{tu}`$ by Hilbert–Schmidt factorization. Consequently

```math
\|B-PBP-\mu ee^*\|_1\le t+2\sqrt{\mu u}+2\sqrt{tu} \le2\sqrt{\mu\delta}+2\delta .
```

The ratio of this error to $`\mu`$ tends to zero along the marked pairs, also after normalizing $`B`$. Thus **none of these exposed infinite-rank states attains the Toeplitz multiplier at a short band with $`\gamma(a)\ge1`$**. For each individual state the first inequality gives a positive lower bound for its deficit by choosing any sufficiently late pair. Its marked mass can be arbitrarily small across the family. This is consistent with approximation arbitrarily close to the optimum and with strict separation by such a state when $`\gamma(a)\gt 1`$.

The conclusion persists after any bounded invertible coefficient map $`L`$, followed by normalization. Apply $`T=\Lambda^2L`$ to the two summands and the error. Feasibility is preserved, the error grows by at most $`\|T\|^2`$, and the unnormalized weight of the transported unit simple projector is at least $`\mu/\|T^{-1}\|^2`$. The transported remainder is feasible even when it is no longer the orthogonal compression in the displayed decomposition. This covers the invertible changes of coefficients used to match finite observables.

## A dense set missed by every exact unit optimizer

Take an increasing sequence of finite sign-split coefficient spaces with dense union. For each integer $`j\ge1`$ ask that there exist opposite-sign unit vectors $`p_j,q_j`$ orthogonal to the $`j`$th space such that $`\mu_j\gt 0`$ and

```math
\|B-P_j B P_j-\mu_j e_j e_j^*\|_1\lt \mu_j/j,\qquad e_j=p_j\wedge q_j,\quad P_j=\Lambda^2P_{\{p_j,q_j\}^\perp}.
```

This is an open condition in the trace-norm space of feasible densities: take the union of the strict conditions for fixed pairs. It is dense. Approximate a given density by a normalized finite coefficient compression, then mix in an arbitrarily small simple projector on two fresh orthogonal axes outside both finite spaces. The residual of this mixture is exactly zero. The countable intersection is therefore a dense $`G_\delta`$ in the complete space of feasible densities.

For a state in this intersection, every bounded self-adjoint observable attaining its maximum at that state has a maximizing sequence of simple wedges converging weakly to zero. Indeed $`e_j\rightharpoonup0`$, as seen by testing on a dense union of finite coefficient wedges. The removal inequality gives $`0\le\lambda-\langle Ce_j,e_j\rangle\le\|S\|/j`$. These conclusions are compatible with infinite rank and extremality: the marked exposed states themselves furnish a dense family with the relative removal property, and extremality is also a dense $`G_\delta`$ by the midpoint criterion in the companion proof. For the stated $`G_\delta`$ the pairs must be exactly orthogonal to the chosen heads. A marked state has a weakly escaping sequence of marked pairs by construction, which is all the exclusion proof uses.

The argument separates an exact face condition from geometric properties that hold densely. It does not exclude an infinite-rank optimizer whose small feasible components always have errors comparable to their masses. The length of the unit level and its numerical endpoints receive no new determination here.
