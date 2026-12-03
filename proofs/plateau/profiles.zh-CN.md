# 有限维 Toeplitz 系数空间上的分符号行方程

[English](profiles.md) · **简体中文** · [平台定理](README.zh-CN.md) · [有限秩刚性](rank.zh-CN.md) · [异号系数相关](correlations.zh-CN.md)

取 $`0\lt a\le b\lt 1`$，记 $`I_b=[-b,b]`$、$`V_b=L^2(I_b;\mathbb R)`$。对 $`f\in V_b`$ 作零延拓，以 $`f(u-v)/\sqrt{1-|u-v|}`$ 为 $`(0,1)^2`$ 上的核定义算子 $`T(f)`$。外平方采用等距约定 $`f\wedge g=(f\otimes g-g\otimes f)/\sqrt2`$，自然 Gram 算子 $`C_b`$ 在该楔上的二次型值为 $`\|[T(f),T(g)]\|_{\mathrm{HS}}^2/2`$。可行对偶是正迹类算子，其迹配对消去每个在所有可分解楔上为零的有界实对称二次型。记 $`\gamma(b)`$ 为 $`\mathrm{tr}(C_b B)`$ 对迹一可行对偶的上确界。[连续平方和乘子](../toeplitz-sos-threshold-selection.zh-CN.md)

设 $`B`$ 为迹一对偶，支撑在 $`\bigwedge^2 U`$ 上，其中 $`U\subset V_a`$ 有限维，并设 $`B`$ 在 $`V_b`$ 中延零后达到 $`\lambda=\gamma(b)\gt 0`$。当 $`\gamma(a)=\gamma(b)`$ 时，窄带的最优对偶向宽带延零就保持最优。秩为 $`r`$ 的可行对偶一定具有维数至多 $`2r`$ 的系数支撑。有限维支撑定理可推广至 Hilbert 系数空间。如果列因子有 $`2r+1`$ 个线性无关的单槽缩并，就把两槽都压缩到一个包含这些缩并输入和输出的有限维系数空间。这些缩并保持不变，压缩对偶仍可行且秩至多为 $`r`$，与有限维定理矛盾。[系数支撑定理](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-unit-level-duals.zh-CN.md)

## 交换子行的正交投影

在等距反对称张量约定下取分解 $`B=\sum_\nu z_\nu z_\nu^\ast`$，记 $`Z(s,t)=(z_\nu(s,t))_\nu`$。取 $`U`$ 为最小单槽系数支撑，以 $`e_1,\ldots,e_d`$ 为其标准正交基，取列空间中的向量 $`c_{ij}=-c_{ji}`$，使

```math
Z(s,t)=\sum_{i,j}c_{ij}e_i(s)e_j(t),\qquad
G_i(t)=\sum_j c_{ij}e_j(t),\qquad A_{ij}=\langle G_i,G_j\rangle .
```

$`E=\mathrm{span}\{G_i\}`$ 正是积分行 $`\int v(s)Z(s,\cdot)\,ds`$ 的线性包。如果 Gram 矩阵 $`A`$ 有非零零向量，它所给的系数方向会消去整个 $`Z`$，与支撑的最小性矛盾。因此 $`A`$ 正定。

令 $`W=C_bZ`$，即对每个列因子施加 $`C_b`$。对任意有界实秩一系数映射 $`D`$，用 $`\bigwedge^2(I+\epsilon D)`$ 推前 $`B`$。消失二次型的拉回仍是消失二次型，故此推前保持可行。其目标减去 $`\lambda`$ 倍的迹在 $`\epsilon=0`$ 取最大值零。求导所得的两项由反对称性相等。取 $`Dg=\langle v,g\rangle u`$ 并让 $`u,v`$ 任意变化，得到 $`W(s,\cdot)-\lambda Z(s,\cdot)`$ 几乎处处垂直于 $`E`$。又有 $`Z(s,\cdot)\in E`$，因此

**(1)**

```math
\lambda Z(s,\cdot)=P_E W(s,\cdot).
```

在固定和纤维 $`s+t=u+v`$ 上，归一化张量核为

```math
K(s,t,u,v)=\frac{\sigma(s,t)\sigma(u,v)}{2}\,
 \frac{\min_{x\in\{s,t,u,v\}}\{|x|,1-|x|\}}
 {\sqrt{(1-|s|)(1-|t|)(1-|u|)(1-|v|)}} .
```

当 $`s\gt 0\gt t`$ 时 $`\sigma(s,t)=1`$，当 $`t\gt 0\gt s`$ 时 $`\sigma(s,t)=-1`$，其余情形为零。符号交界处分子为零，且分子处处至多为 $`|s|`$。在积分变量 $`u`$ 上用 Cauchy–Schwarz 不等式，再代入 $`v=s+t-u`$，得到一致行界 $`\|W(s,\cdot)\|\le c(b)|s|\|Z\|_2`$。先对连续输入验证行连续性，再用此界和稠密性推广到 $`L^2`$ 输入。由式 (1) 及 $`A`$ 可逆，每个 $`e_i`$ 有连续代表，且在原点满足 $`e_i(s)=O(|s|)`$。[自然折叠核与行变分](../toeplitz-bandwidth-shape.zh-CN.md)

## 原始剖面的正负两侧

在 $`0\lt x\le a`$ 置 $`f_i^\pm(x)=e_i(\pm x)/\sqrt{1-x}`$，在实直线上其余部分延零。以 $`G_i`$ 与式 (1) 配对后，两侧在 $`0\lt s\lt b`$ 上均满足

**(2)**

```math
\lambda(1-s)\sum_j A_{ij} f_j^\pm(s)
 =\sum_{l,j,k}\langle c_{il},c_{jk}\rangle\,
   \mathcal T(f_l^\mp,f_j^\pm,f_k^\mp)(s).
```

正侧输出取 $`(s,-w)`$，输入取 $`(p,-v)`$，其中 $`w,p,v\gt 0`$，且 $`v=p+w-s`$。交换两输入的次序时，$`Z`$ 和 $`\sigma`$ 同时变号，两种次序的贡献相等，抵消了 $`K`$ 中的因子 $`1/2`$。代入原始剖面后，三个内部槽的深度平方根约去。将式 (1) 乘以 $`\sqrt{1-s}`$，其左侧得到式 (2) 的 $`1-s`$。同时反转全部物理符号即得另一侧方程，系数内积相同。

$`\mathcal T(F,G,H)(s)`$ 关于 $`(w,p)`$ 的双重积分以 $`F(w)G(p)H(v)\ell`$ 为被积函数。$`\ell`$ 等于四个幅值 $`s,w,p,v`$ 以及它们到一的四个距离的最小值。记四个幅值的最小值与最大值分别为 $`m,M`$。这四个数恰为 $`s+\alpha+\beta`$ 的四种取值，其中 $`\alpha\in\{0,p-s\}`$、$`\beta\in\{0,w-s\}`$。故 $`M-m=|p-s|+|w-s|`$，$`M+m=p+w`$。代入 $`\ell=\min(m,1-M)`$ 得

```math
2\ell=1-|s-w|-|p-s|-|p+w-1| .
```

令 $`\check H(t)=H(-t)`$，以星号表示实直线上的卷积。对三项绝对值分别固定 $`s-w=p-v`$、$`s-p=w-v`$、$`p+w=s+v`$ 先积分，各换元的 Jacobian 绝对值均为一。于是

**(3)**

```math
\begin{aligned}
2\mathcal T(F,G,H)
 &=F*(G*\check H)-F*\bigl(|\cdot|\,(G*\check H)\bigr)\\ &\quad-G*\bigl(|\cdot|\,(F*\check H)\bigr)
       -\check H*\bigl(|\cdot-1|\,(F*G)\bigr).
\end{aligned}
```

右端在整条实线上有定义。这里只在 $`0\lt s\lt b`$ 时使用它与物理积分的等价性，此时各有贡献的幅值均落在 $`(0,1)`$。当 $`a\lt b`$ 时，旧带全部剖面在 $`(a,b)`$ 为零，而式 (2) 在这段上仍然成立。结合导数的阶乘界，就可在同一正乘子的窄带上排除所有有限秩最优对偶。[有限秩刚性证明](rank.zh-CN.md)
