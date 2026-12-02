# Exact evaluation of a continuous mixed Schur row

Let depths $`p,q`$ lie in $`[c,1]`$. By symmetry write $`s=p+q`$ and $`d=p-q\ge0`$. Use a positive mixed Schur weight $`\sqrt{pq}\,z(s,d)`$, where $`z`$ is continuous and bilinear on the cells of a rectangular mesh. Write $`\phi(s)=\min(s,2-s)`$. Let the natural residual fraction for a positive gap $`g`$ and maximum starting depth $`m`$ be $`f(g,m)=\min(1,(m/D(g))^k)`$, with a piecewise constant cutoff $`D`$. A missing cutoff means $`f=0`$. We use $`1\le k\le3`$.

## The row formula and all integration breakpoints

The two original labels have partners on the signed depth difference $`d`$. Write $`t`$ for the sum of the partner depths. They range over $`t\in[d+2c,2-d]`$, the natural gap is $`|s-t|/2`$, and the maximum starting depth is $`(\min(s,t)+d)/2`$. The four-depth length kernel is $`(\min(\phi(s),t,2-t)-d)/2`$. Using the first partner depth as integration variable contributes another factor $`1/2`$ under the change to $`t`$.

For the transferred term the partners have fixed sum $`s`$. Write their signed difference as $`\epsilon e`$, $`\epsilon\in\{-1,1\}`$, $`0\le e\le E=\min(s-2c,2-s)`$. The original pair of lower depths consists of the respective minima between the two coordinate pairs. The maximum of these minima is $`(s+\epsilon\min(d,e))/2`$. The gap is $`|d-\epsilon e|/2`$. The length kernel is $`(\phi(s)-\max(d,e))/2`$, and the first partner depth again gives the change-of-variables factor $`1/2`$.

The exact row quotient equals $`\mathcal I(s,d)/((s^2-d^2)z(s,d))`$, where

```math
\begin{aligned}
\mathcal I(s,d)
={}&\int_{d+2c}^{2-d}(\min(\phi(s),t,2-t)-d)
f\!\left(\frac{|s-t|}{2},\frac{\min(s,t)+d}{2}\right)z(t,d)\,dt
\\ &+\sum_{\epsilon=\pm1}\int_0^E(\phi(s)-\max(d,e))
\left[1-f\!\left(\frac{|d-\epsilon e|}{2},\frac{s+\epsilon\min(d,e)}{2}\right)\right]z(s,e)\,de .
\end{aligned}
```

Thus a uniform row certificate at multiplier $`\lambda`$ follows from $`\mathcal I(s,d)\le\lambda(s^2-d^2)z(s,d)`$ throughout the physical triangle.

For the first integral, the complete breakpoint list before adding the interpolation grid contains $`\phi(s),2-\phi(s),s`$, every $`s\pm 2g_j`$ for a gap interval starting at $`g_j`$, and every $`2D_j-d`$ at a finite cutoff $`D_j`$. For the $`\epsilon=1`$ integral it contains $`d`$, all $`d\pm 2g_j`$ and all $`2D_j-s`$. For the $`\epsilon=-1`$ integral it contains $`d`$, all $`2g_j-d`$ and all $`s-2D_j`$. Points outside the integration interval can be dropped. Each open segment between consecutive breakpoints has one length polynomial of degree at most one, one transfer polynomial of degree at most $`k`$ and, after splitting at interpolation grid points, a linear weight. The values at individual endpoints do not affect the integrals. The reference evaluator applies the degree-five rational rule with nodes $`(1,3,5,7,9)/10`$ and weights $`(275,100,402,100,275)/1152`$ on each segment. [Python reference](row_reference.py)

## Integer moment evaluation

Use fine coordinate denominator $`Q`$ divisible by the weight mesh $`M`$, and put $`h=Q/M`$. Set $`X=Qt`$ for the fixed-difference term and $`X=Qe`$ for the fixed-sum term. The argument $`s,d`$ and every geometric breakpoint has an integer fine coordinate. For a fixed outer grid vertex and adjacent weights $`v_i,v_{i+1}`$ on the inner interval $`[ih,(i+1)h]`$, write $`\Delta=v_{i+1}-v_i`$. The linear weight in fine units is

```math
z(X)=\frac{hv_i-ih\Delta+\Delta X}{h}.
```

Hence $`(j+1)(j+2)h\int_0^X u^j z(u)\,du`$ is integral at every integer $`X`$. Compute the primitive at a coarse vertex by a prefix sum and then integrate the last fractional cell using the displayed linear expression. Linear interpolation in the outer grid multiplies the clearing factor by $`h`$. The selector samples only the midpoint of a shape segment to identify its already-fixed polynomial, so even when the fine midpoint is a half-integer no arithmetic rounding is needed.

On each shape segment the integrand in the fine coordinate has polynomial factor of degree at most $`k+1`$ multiplying the weight. Its coefficients have the common denominator $`(2QD_j)^k`$ in an unsaturated interval and denominator one at a saturated or inactive fraction. Common integral factors $`(j+1)(j+2)`$ clear into 12 for $`k=1`$ or 60 for $`k=2,3`$. The fallback adds outward integer lower and upper roundings after each segment. It reports an interval for $`Q^2 S_{\rm row}\mathcal I(s,d)`$ with supplied integer $`S_{\rm row}`$. The exact bilinear weight times $`h^2`$ is also available for the right side.

## Optional fixed-point primitive table

The accelerated evaluator stores integers

```math
P_j(X,y)=\left\lfloor S\int_0^{X/Q} x^jz(x,y)\,dx\right\rfloor
```

for every integer fine coordinate $`X`$ and each coarse outer vertex $`y`$. The floor is computed by exact integer division with negative remainders rounded downward. For any segment and one outer vertex the difference of the two stored primitives differs from $`S`$ times its true value by at most one. With outer interpolation numerator $`r`$ and denominator $`h`$, the combination with coefficients $`h-r,r`$ differs from the true moment multiplied by $`hS`$ by at most $`h`$. For a polynomial with integer numerator coefficients $`C_j`$, the weighted sum of those integer differences is therefore within $`h\sum_j |C_j|`$ of its scaled exact value. This bound covers cancellation between signed coefficients or signed weights. Finally divide by the exact positive normalization and round outward. The choice $`S\le\text{Int64.MaxValue}/(16h\max(1,\max |v_i|))`$ keeps the stored values in range, since $`\int_0^2 x^j\,dx\lt 7`$ for $`j\le4`$. Differences and their integer linear interpolation use checked arithmetic. The Schur certificate separately verifies positivity of the weight on the physical triangle.

The compiled evaluator's exact and accelerated modes were each compared against the rational reference on 75 rows with positive nodal weights and 150 with signed nodal weights. These checks exercise both receiving branches and all three powers. The comparisons check interval inclusion and the exact bilinear weight. The rational rule was verified for degrees zero through five, with a separate geometric check performed in the original depth coordinates. [C# evaluator](ExactMixedRows.cs)
