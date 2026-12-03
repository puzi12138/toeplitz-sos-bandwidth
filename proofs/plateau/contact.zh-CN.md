# 驻定 Toeplitz 见证在带宽边界的接触阶数

[English](contact.md) · **简体中文** · [平台定理](README.zh-CN.md) · [异号相关判据](correlations.zh-CN.md)

设 $`0\lt a\lt 1`$。固定一个平方和对偶见证，假设其系数一阶变分为零，而且任一正系数与任一负系数的联合质量受两者边缘质量的乘积控制。对偶可以有无限秩。我们证明存在正奇数 $`2m+1`$ 和正数 $`A_B`$，使最优保号系数扩张在带宽增加 $`h`$ 时取得 $`A_Bh^{2m+1}+o(h^{2m+1})`$ 的增益。直接向内裁去 $`h`$ 时，原见证损失同样的首项。两侧各用一个新增方向就能达到上确界的首项，只用其中一个方向也能严格增加目标。

## 定理

记 $`I_s=[-s,s]`$，固定 $`a\lt A\lt 1`$。由 $`x\wedge y\mapsto(x\otimes y-y\otimes x)/\sqrt2`$，把 $`L^2(I_a)`$ 的实外平方等距嵌入 $`L^2(I_A^2)`$ 的反对称张量。$`C_A`$ 表示交换子平方范数的一半所对应的自然 Gram 算子。可行对偶是在外平方上的正迹类算子，与所有二次 Plücker 关系的迹配对均为零。$`\gamma(s)`$ 是 $`I_s`$ 上所有迹一可行对偶的自然目标上确界。写 $`B=\sum_\nu z_\nu z_\nu^*`$、$`Z=(z_\nu)_\nu`$、$`\|Z\|_2^2=\mathrm{tr}\,B=1`$，并记 $`W=(C_A\otimes I)Z`$。按上述张量嵌入作零延拓后，第一坐标边缘为 $`R=\mathrm{Tr}_2 B`$。对非零因子 $`L`$ 写 $`\mathcal Q(L)=\langle C_A L,L\rangle/\|L\|^2`$。

记旧正负半带的系数空间为 $`X_+,X_-`$。设 $`\lambda=\mathcal Q(Z)\gt 0`$，且对系数变换 $`I+t\,k\langle g,\cdot\rangle`$，当 $`g,k`$ 同在旧正半带或同在旧负半带时，商的一阶变分为零。系数变换通过外平方作用于因子。所有准确达到最优值的对偶都满足此驻定条件。另假设有有限常数 $`M`$ 使得

```math
\langle B(x\otimes y),x\otimes y\rangle
 \le M\langle Rx,x\rangle\langle Ry,y\rangle
 \qquad(x\in X_+,\ y\in X_-).
```

在有限系数支撑上，两边缘限制到各自正谱支撑后都有正的最小特征值，因此上述乘积界成立。特别地，秩为 $`r\lt \infty`$ 的可行对偶至多使用 $`2r`$ 个系数方向，也满足该界。乘积假设只涉及异号系数对。[对偶的系数支撑定理](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-unit-level-duals.zh-CN.md)

对 $`\sigma\in\{+,-\}`$，在行 Hilbert 空间 $`L^2(I_A;\ell^2_\nu)`$ 中，令 $`E_\sigma`$ 为所有旧同号收缩 $`Z_g=\int g(s)Z(s,\cdot)\,ds`$ 的闭包，其中 $`g`$ 支撑在符号 $`\sigma`$ 的旧半带。对正幅度变量 $`s`$ 记 $`H_\sigma(s)=P_{E_\sigma}W(\sigma s,\cdot)`$。存在最小的整数 $`m\ge0`$，使得以下两个从旧带内取的导数并非都为零，

**(1)**

```math
v_\sigma=\lambda \left.\frac{d^m}{ds^m} Z(\sigma s,\cdot)\right|_{s=a-},
\qquad
A_B=\frac{2(\|v_+\|^2+\|v_-\|^2)}
           {\lambda(2m+1)(m!)^2}\gt 0 .
```

在两端，所有低于 $`m`$ 阶的单侧导数都存在且为零。两侧均沿正幅度 $`s`$ 递增的方向求导。设 $`S_h=I_{a+h}\setminus I_a`$。保号外带系数映射 $`D`$ 是从旧系数空间到 $`L^2(S_h)`$ 的有界线性映射，把每一侧的旧系数送入新增同号半带。$`I+D`$ 中的 $`I`$ 表示旧系数的自然嵌入，$`P_{a-h}`$ 表示把旧系数限制到 $`I_{a-h}`$。则

**(2)**

```math
\begin{aligned} \sup_D\mathcal Q\big((I+D)^{\otimes2}Z\big) &=\lambda+A_Bh^{2m+1}+o(h^{2m+1}),\\ \mathcal Q\big(P_{a-h}^{\otimes2}Z\big) &=\lambda-A_Bh^{2m+1}+o(h^{2m+1}) \end{aligned} \qquad(h\downarrow0).
```

第一式即使每侧最多只许一个新增方向，首项仍相同。所有这样的扩张都保持对偶可行性和秩，因为把系数变换投影回旧带就得到恒等映射。若 $`B`$ 达到 $`\gamma(a)`$，第一式给出 $`\gamma(a+h)`$ 的下界，并排除从 $`a`$ 向右的常值区间。式 (2) 的两项等式针对固定见证及指定系数变换。整体系数乘子 $`\gamma`$ 的增益还可来自其他见证和变换，且 $`m,A_B`$ 均可依赖于 $`B`$。

## 分符号投影行

在 $`s+t`$ 固定的纤维内，$`C_A`$ 对输入值 $`(p,s+t-p)`$ 积分。对 $`s,t,p,r\in I_A`$，其实核为

```math
K(s,t,p,r)=\frac{\eta(s,t)\eta(p,r)
\min_{\xi\in\{s,t,p,r\}}\min\{|\xi|,1-|\xi|\}}
{2\sqrt{(1-|s|)(1-|t|)(1-|p|)(1-|r|)}} ,
```

其中 $`\eta`$ 在正负对上为 $`1`$、负正对上为 $`-1`$、同号对上为零。因此 $`W`$ 只有异号分量。一阶变分和反对称性给出 $`H_\sigma(s)=\lambda Z(\sigma s,\cdot)`$，$`0\lt s\lt a`$。只需用同一旧半带上的 $`Z_g`$ 测试，再任取该侧的目标系数函数。沿纤维用 Cauchy–Schwarz 不等式还得到 $`\|W(s,\cdot)\|\le C_A'|s|\,\|Z\|_2`$。对系数轴上的条带 $`S`$，用 $`Q_S`$ 表示至少一个坐标落在 $`S`$ 的外平方投影。每条定和纤维保留的参数长度不超过 $`2|S|`$，于是 Schur 估计给出 $`\|Q_S C_A Q_S\|\le 2|S|\|K\|_\infty`$。[连续 Gram 算子与投影行变分](../toeplitz-bandwidth-shape.zh-CN.md)

把 $`R`$ 在两侧的压缩 $`R_\sigma`$ 分别对角化，记正特征值为 $`\alpha_i^\sigma`$，相应的正交归一特征向量为 $`e_i^\sigma`$。边缘核空间中的系数方向带有零张量质量。对每个固定的符号，$`g_i^\sigma=Z_{e_i^\sigma}/\sqrt{\alpha_i^\sigma}`$ 是 $`E_\sigma`$ 的正交归一基。用 $`U_\sigma`$ 表示从其坐标空间 $`\ell^2_\sigma`$ 到 $`E_\sigma`$ 的等距同构。在 $`0\lt s\lt a`$ 定义 $`F_\sigma(s)=(\sqrt{\alpha_i^\sigma}e_i^\sigma(\sigma s))_i/\sqrt{1-s}`$，其余点作零延拓。旧半带的行等于 $`U_\sigma\sqrt{1-s}\,F_\sigma(s)`$。

在上述两侧系数基中展开 $`Z`$，记向量系数为 $`c_{i\sigma,j\tau}\in\ell^2_\nu`$，其中 $`\nu`$ 是因子的列指标。数组 $`c_{i+,j-}/\sqrt{\alpha_i^+\alpha_j^-}`$ 在两坐标空间上定义范数至多为 $`\sqrt M`$ 的双线性映射 $`P_{+-}`$。在乘积界中取有限坐标线性组合，并把各系数除以相应特征值的平方根，即得有限支撑上的有界性，再由稠密性延拓。令 $`P_{-+}(v,u)=-P_{+-}(u,v)`$。由

```math
\langle d,\mathcal T_\sigma(u,v,w)\rangle
=\langle P_{\sigma,-\sigma}(d,u),P_{\sigma,-\sigma}(v,w)\rangle
```

定义三线性映射 $`\mathcal T_\sigma`$，其范数至多为 $`M`$。这里 $`d,v`$ 属于符号 $`\sigma`$ 的坐标空间，$`u,w`$ 属于相反一侧。设 $`0\lt s\lt A`$，$`r=w+p-s`$。同号投影场满足

**(3)**

```math
V_\sigma(s):=\sqrt{1-s}\,U_\sigma^*H_\sigma(s)
=\iint \ell(s,w,p,r)\,
\mathcal T_\sigma(F_{-\sigma}(w),F_\sigma(p),F_{-\sigma}(r))\,dw\,dp .
```

积分只涉及支撑内的正幅度，折叠长度 $`\ell`$ 是四个幅度及其四个互补深度的最小值。为验证式 (3)，旧异号张量在 $`(\sigma p,-\sigma r)`$ 的值为 $`\sqrt{(1-p)(1-r)}P_{\sigma,-\sigma}(F_\sigma(p),F_{-\sigma}(r))`$，$`g_i^\sigma`$ 在相反一侧的对应值为 $`\sqrt{1-w}P_{\sigma,-\sigma}(\epsilon_i,F_{-\sigma}(w))`$。在有限系数坐标中展开并取 $`L^2`$ 极限即得这两个恒等式。反对称性使核的两种输入定向贡献相等，抵去 $`1/2`$，三个内部深度权也约掉。旧带的驻定方程因此写成 $`\lambda(1-s)F_\sigma(s)=V_\sigma(s)`$。

## 首个非零边界导数

由 $`p+w=s+r`$ 可得两倍折叠长度为 $`1-|s-w|-|s-p|-|p+w-1|`$。事实上，$`|s-w|+|s-p|`$ 是四个幅度的最大值与最小值之差，最大值与最小值之和是 $`p+w`$。由此得到四个幅度和四个互补深度中最小值的表达式。分别按 $`s-w=p-r`$、$`s-p=w-r`$ 和 $`s+r=p+w`$ 分组三个绝对值项，式 (3) 右侧即为四个普通三重卷积之和。每项含一次输入反射，形式上是对 $`F*[\phi(G*H)]`$ 做有界三线性求值，权函数为 $`1`$、$`|x|`$ 或 $`|x-1|`$。内卷积可在射影张量积中进行，简单张量满足 $`\|u\otimes v\|_\pi=\|u\|\|v\|`$。三线性求值在所需的每种输入顺序下都有界。这些卷积把右侧表达式延拓到整条实线，核恒等式只用在 $`0\lt s\lt A`$。

两个初始剖面具有紧支撑且属于 $`L^2`$。用 $`L^2`$ Cauchy–Schwarz 不等式及平移连续性，每个内卷积均有界连续，每个加权内核 $`K_0=\phi(G*H)`$ 都有界可积。再与外层的 $`L^1`$ 输入卷积，得到连续有界的 $`V_\sigma`$。旧带方程说明 $`F_\sigma`$ 有界，并在两端有从内侧取的极限。定义标量乘子 $`\theta=\mathbf1_{(0,a)}/[\lambda(1-s)]`$，区间外取零，它有有界变差，且整线上 $`F_\sigma=\theta V_\sigma`$。对每个固定的 $`K_0`$，用一阶导数可积的光滑核把其 Bochner $`L^1`$ 误差逼近到 $`\varepsilon`$，直接用标量光滑核磨光即可。记 $`D_1(t)=\max_\sigma\|\tau_t F_\sigma-F_\sigma\|_1`$，则由乘积差与卷积分解有

```math
D_1(t)\le C_\varepsilon |t|+C\varepsilon D_1(t).
```

其中跳跃项至多为 $`\mathrm{Var}(\theta)|t|\max\|V_\sigma\|_\infty`$。光滑部分把平移移至核上，余项移至外层的输入上，反射不改变差分范数。取 $`C\varepsilon\lt 1/2`$ 得 $`D_1(t)=O(|t|)`$。于是由 $`\|\tau_tG-G\|_1\|H\|_\infty`$ 可直接看出，$`G*H`$ 在射影张量范数下 Lipschitz 连续。在紧支撑上乘以 $`\phi`$ 后仍有此性质，式 (3) 遂使 $`F_\sigma`$ 从旧半带内侧直至端点都是 Lipschitz 连续的。Hilbert 值 Lipschitz 函数几乎处处有有界 Bochner 导数，零延拓后，其分布导数是在旧半带上的这个密度加上端点跳跃原子。将密度和原子分别与有界的另一个输入卷积，得到内张量卷积的本质有界 Bochner 导数。加权内卷积连续且弱导数有界，再与外层的 $`L^1`$ 输入卷积，平移连续性给出连续的一阶导数。因此两侧外带表达式 $`H_\sigma`$ 在 $`a`$ 的邻域都是 $`C^1`$，此步允许旧端点值非零。

若某侧旧端点值非零，取 $`m=0`$。否则两个零延拓在整线上连续，其中原点的连续性由行核估计给出。检查两个旧端点一阶导数。若它们也均为零，零延拓在各整数之间的开区间内为 $`C^1`$，且在原点具有有界的单侧一阶导数。归纳地，若所有到 $`n-1`$ 阶的旧边界导数都消失，则剖面在这些单位区间上是 $`C^{n-1}`$，直到该阶的各导数都有有界单侧极限。对 $`n\ge2`$，由分布恒等式 $`D^n(F*G)=DF*D^{n-1}G`$，在开单位区间上得到

**(4)**

```math
(F*G)^{(n)}
=F'_{\rm pw}*G^{(n-1)}_{\rm pw}
 +\sum_{k\in\mathbb Z}\sum_{j=0}^{n-2}
 F^{(n-1-j)}_{\rm pw}(\,\cdot-k)\otimes[G^{(j)}_{\rm pw}]_k .
```

其中导数是各开区间上的普通导数，方括号表示右极限减左极限，外因子 $`F`$ 在整线上连续。把 $`D^{n-1}G`$ 展开为分段普通导数及跳跃原子的各阶导数，就得到式 (4)。只支撑在整数结点之和的分布在开区间上为零。第一卷积项连续，因为 $`F'_{\rm pw}`$ 在 $`L^1`$ 中平移连续，其他项也都有所需的单侧极限。内层权函数在每个开区间上仿射。先对内卷积、再对外卷积使用式 (4)，即可得到 $`H_\sigma`$ 在含 $`a`$ 的整个开整数区间内的 $`C^n`$ 表达式（在实际带上用式 (3)）。这也给出旧行在 $`a`$ 的下一阶单侧导数。因 $`\sqrt{1-s}`$ 及其倒数在 $`a`$ 附近光滑且非零，行与原始剖面到某阶为止同时消失是等价的。

若上述检查永不停止，记 $`m_j(f)`$ 为各开整数区间上普通 $`j`$ 阶导数的上确界范数。固定 $`B_0\ge1`$ 控制两个剖面的实际零阶与一阶范数。假定截至 $`n-1`$ 阶有 $`m_j(F_\sigma)\le B_0 L^j j!`$，其中 $`L\ge1`$。式 (4) 中的第一系数 $`\|F'_{\rm pw}\|_1`$ 在选取 $`L`$ 之前就已固定。所有支撑内的整数结点数有固定上界，每个跳跃乘积两项的导数总阶是 $`n-1`$，且 $`\sum_{j=0}^t j!(t-j)!\le3t!`$。故内卷积的 $`k`$ 阶导数在 $`2\le k\le n-1`$ 时至多为 $`C L^{k-1}(k-1)!`$。乘以 $`\phi`$ 时，除了有界倍数的原导数外，至多再加 $`k`$ 倍的前一阶导数。因此加权内卷积的 $`j`$ 阶导数在 $`j\le n-1`$ 时至多为 $`C'L^j j!`$。再用式 (4) 得 $`m_n(V_\sigma)\le C''L^{n-1}(n-1)!`$，常数与 $`L,n`$ 无关。在旧带内微分 $`\lambda(1-s)F_\sigma=V_\sigma`$，因 $`1-s\ge1-a`$，推出 $`m_n(F_\sigma)`$ 至多为 $`(nB_0+C''/\lambda)L^{n-1}(n-1)!/(1-a)`$。按永不停止的假设，$`a`$ 两侧所有导数都与零接合，故同一估计覆盖整个 $`(0,1)`$。选定足够大的 $`L`$ 即闭合归纳。由 Taylor 定理，剖面在 $`(0,1)`$ 上实解析，而它们在 $`(a,1)`$ 上恒零，只能具有零迹，矛盾。

故最小阶数 $`m`$ 有限。此阶的外部投影场在 $`a`$ 的两侧为 $`C^m`$。结合旧带驻定等式，可在行 Hilbert 范数中写出

**(5)**

```math
H_\sigma(a+t)=\frac{t^m}{m!}v_\sigma+o(t^m),\qquad
Z(\sigma(a-t),\cdot)=\frac{(-t)^m}{\lambda m!}v_\sigma+o(t^m).
```

## 指定一个新增方向

选 $`v_\sigma\ne0`$ 的一侧，并固定其旧系数 $`g`$，使 $`u=Z_g`$ 与 $`v_\sigma`$ 不正交。这样的收缩在 $`E_\sigma`$ 中稠密。在该侧新半带上选取单位函数

```math
e_h(\sigma(a+t))=\sqrt{2m+1}\,h^{-m-1/2}t^m,\qquad 0\lt t\lt h ,
```

其余位置取零。秩一剪切 $`I+\epsilon e_h\langle g,\cdot\rangle`$ 的新因子恰为 $`Z+\epsilon Y`$。这两项正交，$`\|Y\|^2=2\|u\|^2`$，而 $`\langle W,Y\rangle=2\langle\int e_h(\sigma s) H_\sigma(s)\,ds,u\rangle`$。积分值为 $`h^{m+1/2}v_\sigma/[m!\sqrt{2m+1}]+o(h^{m+1/2})`$。由条带压缩界，$`Y/\|Y\|`$ 的对角能量为 $`O(h)`$。取首个对角元为 $`\lambda`$ 的实二阶压缩的最大特征值，得到对 $`\epsilon`$ 优化的实际商增益

**(6)**

```math
\sup_\epsilon \mathcal Q(Z+\epsilon Y)-\lambda
=\frac{2|\langle v_\sigma,u\rangle|^2}
{\lambda(2m+1)(m!)^2\|u\|^2}\,h^{2m+1}+o(h^{2m+1}).
```

式 (6) 的正首项只需一个固定的旧系数方向。逼近式 (1) 中的完整系数时可以改变旧方向。

## 所有保号系数扩张

写 $`T=(D\otimes I)Z`$、$`Y=(D\otimes I+I\otimes D)Z`$、$`V=(D\otimes D)Z`$。扩张因子为 $`Z+Y+V`$，依次对应旧双槽、单外槽和双外槽，三者正交。设 $`D_\sigma`$ 是 $`D`$ 在旧符号 $`\sigma`$ 上的部分，在另一侧取零。令 $`y_\sigma=\|(D_\sigma\otimes I)Z\|`$、$`y^2=\sum_\sigma y_\sigma^2`$，则 $`\|Y\|^2=2y^2`$。由张量逼近，$`T`$ 在新增符号 $`\sigma`$ 的各行属于 $`E_\sigma`$，因而 $`\langle W,Y\rangle=2\sum_\sigma\langle H_\sigma,T_\sigma\rangle`$，内积在新增条带上积分。这里 $`T_\sigma`$ 表示 $`T`$ 在该条带的限制。

对 $`V`$ 的异号部分有

**(7)**

```math
\|V_{\rm mix}\|^2\le 2M y_+^2 y_-^2\le (M/2)y^4 .
```

取两侧外带的正交归一基 $`(e_i),(d_j)`$，在乘积界中代入 $`x=D_+^*e_i`$、$`y'=D_-^*d_j`$ 并求和。由 Parseval 恒等式，两组边缘质量之和分别为 $`y_+^2,y_-^2`$，反对称性给出反向的相同贡献。此证明适用于所有有界 $`D`$。$`V`$ 的同号部分与 $`W`$ 的配对为零，故 $`|\langle W,V\rangle|\le\|\mathbf1_{S_h^2}W\|\sqrt{M/2}\,y^2=o(1)y^2`$，其中误差对 $`D`$ 一致。记 $`k_h^2=\sum_\sigma\int_0^h\|H_\sigma(a+t)\|^2dt`$。未归一化的新目标减去新迹的 $`\lambda`$ 倍，其上界为

**(8)**

```math
4 k_h y-(2\lambda-o(1))y^2-(\lambda-O(h))\|V\|^2 .
```

条带压缩将 $`Y+V`$ 上的全部二次余项控制为 $`O(h)(2y^2+\|V\|^2)`$。因此即便外侧同号部分很大，其总系数在小 $`h`$ 时仍为非正。只有正的增益分子会增大商，此时新因子的平方范数至少是一。对式 (8) 的 $`y`$ 二次式取上界，商的增益至多为 $`(2/\lambda+o(1))k_h^2`$。

为证下界，各自在旧符号的收缩值域内选取 $`\tilde v_\sigma`$，以任意指定的固定精度逼近 $`v_\sigma`$。在新条带上取 $`D`$ 使 $`T(\sigma(a+t),\cdot)=t^m\tilde v_\sigma/(\lambda m!)`$。固定 $`\tilde v_\sigma`$ 的一个原像，即可在该侧定义秩一映射。此时 $`\|D\|=O(h^{m+1/2})`$、$`\|V\|=O(h^{2m+1})`$，新迹趋于一。由式 (7)，$`\langle W,V\rangle`$ 只贡献 $`o(h^{2m+1})`$。剩下的首项分子为 $`4\sum_\sigma\langle H_\sigma,T_\sigma\rangle-2\lambda y^2`$。由式 (5)，其 $`h^{2m+1}`$ 的系数为

```math
\frac{2}{\lambda(2m+1)(m!)^2}
\sum_\sigma\big(\|v_\sigma\|^2-\|v_\sigma-\tilde v_\sigma\|^2\big).
```

先在误差固定时令 $`h\downarrow0`$ 取下极限，再让两侧逼近误差趋于零。另一方面，式 (5) 给出 $`k_h^2/h^{2m+1}\to\sum_\sigma\|v_\sigma\|^2/[(2m+1)(m!)^2]`$。式 (2) 的第一项及其两个新增方向的结论均得证。两侧的行空间可以彼此不正交。

## 向内裁剪旧带

令 $`S=I_a\setminus I_{a-h}`$，并记 $`p_\sigma`$ 为其符号 $`\sigma`$ 上的边缘质量，$`p=p_++p_-`$。由式 (5)，

```math
p=\frac{h^{2m+1}(\|v_+\|^2+\|v_-\|^2)}
{\lambda^2(2m+1)(m!)^2}+o(h^{2m+1}).
```

记 $`Z_{SS}`$ 为两坐标均在 $`S`$ 的部分，则 $`\|Z_{SS}\|^2=o(h^{2m+1})`$。事实上，$`t^{-m}Z(\sigma(a-t),\cdot)`$ 收敛到一个固定的 Hilbert 向量，把该固定向量限制到不断缩小的第二条带，其范数趋于零。重复式 (7) 的正交基求和可得 $`\|(Z_{SS})_{\rm mix}\|\le\sqrt{2M p_+p_-}=O(h^{2m+1})`$，再用 $`\|\mathbf1_{S^2}W\|\to0`$ 得 $`\langle W,Z_{SS}\rangle=o(h^{2m+1})`$。

删去的正交投影 $`Y=Z-P_{a-h}^{\otimes2}Z`$ 满足 $`\|Y\|^2=2p-\|Z_{SS}\|^2`$。两旧半带上的驻定性给出 $`\langle W,Y\rangle=2\lambda p-\langle W,Z_{SS}\rangle`$。由条带压缩，$`0\le\langle C_A Y,Y\rangle\le O(h)\|Y\|^2`$。保留部分的目标分子为 $`\lambda-4\lambda p+o(h^{2m+1})`$，平方范数为 $`1-2p+o(h^{2m+1})`$。两者相除即得式 (2) 的第二项。
