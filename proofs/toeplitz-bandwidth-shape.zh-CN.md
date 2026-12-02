# Toeplitz 平方和乘子的带宽单侧导数与外带耦合

[English](toeplitz-bandwidth-shape.md) · **简体中文**

> 这份先前的研究笔记给出了主稿使用的局部结论。带宽比的无条件收敛现已证明。[极限定理](toeplitz-sos-threshold-selection.zh-CN.md)

设 $`\gamma(a)`$ 是带宽比例为 $`a\in(0,1)`$ 时的连续 Toeplitz 平方和乘子。本文证明，当 $`\gamma(a)`$ 超过一个统一的严格小于一的常数时，左右导数都存在，分别等于连续最优 Plücker 对偶两端密度之和的最小值和最大值乘以 $`2\gamma(a)`$。单方向的系数扰动还给出一个显式扩带增益。若有一个最优对偶，其混合剖面在几乎每一对非零位置之间都有严格正的协方差，则任何扩带都使乘子严格增加。这些结论适用于任意秩。我们还对每个有限正整数秩构造了外带耦合完全消失的可行对偶，其目标值严格介于零和一之间。

## 连续乘子和交换子 Gram 算子

写 $`I_a=[-a,a]`$，$`V_a=L^2(I_a;\mathbb R)`$，$`\omega(s)=1-|s|`$。系数 $`x\in V_a`$ 按零延拓后定义 $`L^2(0,1)`$ 上的 Hilbert–Schmidt 算子

```math
(T_x f)(r)=\int_0^1\frac{x(r-t)}{\sqrt{\omega(r-t)}}f(t)\,dt.
```

变量替换给出 $`\|T_x\|_{\rm HS}=\|x\|_2`$。令 $`\gamma(a)`$ 为使下式在 $`V_a`$ 的每个有限维实系数子空间上均为实多项式平方和的最小 $`\lambda`$。

```math
\lambda\|x\wedge y\|^2-\tfrac12\|[T_x,T_y]\|_{\rm HS}^2.
```

在有限维中，平方和的每个平方项均可取为交替双线性形式。事实上，四次多项式的平方项至多为二次，分别代入 $`x=0`$、$`y=0`$ 和 $`x=y`$ 即得这一结论。因此平方和等价于楔 Gram 矩阵可通过 Plücker 关系改为半正定矩阵。相应的 Gram 像是闭锥，因为每个楔 Gram 矩阵的对角元由一个孤立的单项式系数确定，半正定性再给出非对角元的界。

令 $`C_a`$ 为 $`\tfrac12\|[T_x,T_y]\|_{\rm HS}^2`$ 的自然楔 Gram 算子。下面的表示同时给出其有界性。把实楔等距嵌入反对称张量空间，使 $`x\wedge y`$ 对应到 $`(x(s)y(t)-y(s)x(t))/\sqrt2`$。令 $`\sigma(s,t)`$ 在 $`s\gt 0\gt t`$ 时等于 $`1`$，在 $`t\gt 0\gt s`$ 时等于 $`-1`$，在其余情形等于零。在任意固定的带宽 $`A\lt 1`$ 内，算子沿 $`s+t=u+v`$ 的纤维作用，其核为

```math
K(s,t,u,v)=
\frac{\sigma(s,t)\sigma(u,v)\min_{r\in\{s,t,u,v\}}\{|r|,1-|r|\}}
{2\sqrt{\omega(s)\omega(t)\omega(u)\omega(v)}}.
\tag{1}
```

为核对归一化，写 $`S_s f(r)=\mathbf 1_{(0,1)}(r-s)f(r-s)`$。同号位移交换。对 $`p,q\gt 0`$，$`[S_p,S_{-q}]`$ 的总位移为 $`d=p-q`$。在 $`r\in[\max(0,d),\min(1,1+d)]`$ 上，两个乘积的指示函数分别为 $`\mathbf 1_{r\ge p}`$ 和 $`\mathbf 1_{r\le1-q}`$。其差在两端的符号相反，两个端区间各长 $`\min(p,q,1-p,1-q)`$。两个总位移相同的交换子核相乘积分时，所得重叠长度为这两个长度的较小者的两倍。半平方范数抵消该倍数。换到反对称张量坐标后，四种正负取向和两个 $`1/\sqrt2`$ 因子给出 (1) 的分母 $`2`$。由此先在可分解楔及其有限线性组合上得到该算子，再由纤维 Schur 界连续延拓。该表示还表明 $`C_a\succeq0`$，并且 $`C_a`$ 是任意更大带宽交换子 Gram 算子的压缩。

正迹类算子 $`B`$ 若与每个在可分解楔上恒为零的有界自伴 Gram 关系迹配对为零，就称为 Plücker 对偶。这个条件等价于其每个有限系数压缩均满足有限维 Plücker 关系。证明时，可将有限维关系按零延拓。反向则把任意有界关系压缩到一列递增且并集稠密的有限系数空间，再用相应的楔压缩在迹范数下逼近 $`B`$。由有限维锥对偶性和这一压缩逼近，$`\gamma(a)`$ 也等于迹为一的 Plücker 对偶的 $`\operatorname{tr}(C_aB)`$ 的上确界。任意有界实系数映射的外平方保持对偶可行性，因为把消失的二次型拉回后仍在每个可分解楔上为零。

已证的连续变分定理给出 $`\gamma`$ 的连续性、单调性和有限阶乘子的收敛。迹范数紧性证明还给出复系数实化乘子 $`\gamma_{\mathbb C}`$ 的统一界

```math
\frac{\gamma_{\mathbb C}(a)}2\le
u_*:=\max\{4(1-\sqrt{3/5}),\log(5/2),3/4\}\lt 1.
```

其中 $`\gamma_{\mathbb C}`$ 用相同的半平方范数和复系数的实外积定义。下文使用这两项结果。 [连续变分定理](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-sos-bandwidth-limit.zh-CN.md) · [统一复系数界和 Fourier 分解](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-dual-compactness.zh-CN.md)

## 变动带宽下最优对偶的紧性

**引理 1。** 设 $`a_j\to a\in(0,1)`$，$`\lambda=\gamma(a)\gt u_*`$。若 $`B_j`$ 是 $`V_{a_j}`$ 上迹为一的 Plücker 对偶，且 $`\operatorname{tr}(C_{a_j} B_j)\to\lambda`$，则把它们延拓到任一固定的共同较大带宽后，序列在迹范数下相对紧。每个极限都支撑在 $`\bigwedge^2 V_a`$ 上，并达到 $`\lambda`$。特别地，每个满足 $`\gamma(a)\gt u_*`$ 的带宽都存在最优对偶。

**证明。** 固定 $`a\lt a_0\lt a'\lt 1`$。在长度 $`L\gt 4a'`$ 的系数圆周上取实偶截断，令其在 $`I_{a_0}`$ 上等于一，支撑在 $`(-a',a')`$ 内。已证的 Fourier 分解在输入支撑于 $`I_{a_0}`$ 时给出两个系数映射的实外平方 $`R_{0,N},R_{1,N}`$。低频映射 $`R_{0,N}`$ 有限秩，目标系数空间为 $`V_{a'}`$。高频映射 $`R_{1,N}`$ 的目标为复系数实化空间。它们满足

```math
\sum_{\nu=0}^1R_{\nu,N}^*R_{\nu,N}\preceq I,\qquad
\left\|C_{a_0}-R_{0,N}^*C_{a'}R_{0,N}-
\tfrac12 R_{1,N}^*C_{a',\mathbb C}R_{1,N}\right\|\le e_N,
\qquad e_N\to0.
```

这里截断和 $`a_0,a'`$ 在 $`N\to\infty`$ 时固定。取 $`j`$ 充分大使 $`a_j\le a_0`$，令 $`t_{j,N}=\operatorname{tr}(B_jR_{0,N}^*R_{0,N})`$。外平方保持对偶可行性。把实与复目标空间的上界分别作用于两个像对偶，便有

```math
\operatorname{tr}(C_{a_j}B_j)\le
\gamma(a')t_{j,N}+u_*(1-t_{j,N})+e_N.
```

该式对迹类对偶也成立，因为有限系数压缩保持可行性，并且有界算子的配对在迹范数下连续。若有限秩投影 $`P_N`$ 包含 $`R_{0,N}^*`$ 的值域，则 $`R_{0,N}^*R_{0,N}\preceq P_N`$，从而

```math
\limsup_{j\to\infty}\operatorname{tr}((I-P_N)B_j)
\le\frac{\gamma(a')-\lambda+e_N}{\gamma(a')-u_*}.
```

先用连续性选择 $`a'\downarrow a`$，再在固定 $`a_0,a'`$ 和截断的条件下令 $`N`$ 足够大。分母始终至少为 $`\lambda-u_*\gt 0`$，故有限秩投影之外的迹质量可以任意小。由迹类与 Hilbert–Schmidt 范数的乘积不等式，

```math
\|B_j-P_N B_jP_N\|_1\le2\sqrt{\operatorname{tr}((I-P_N)B_j)}.
```

有限秩压缩在迹范数下相对紧，以上尾界继而给出原序列的相对紧性。系数投影 $`\mathbf 1_{I_{a_j}}`$ 及其外平方强收敛到 $`a`$ 的相应投影，把这一点和迹范数收敛结合即可得极限的支撑。迹、正性、可行性和目标值都在这个极限下保持。固定 $`a`$ 并取一列逼近上确界的对偶即得最优值可达。 $`\square`$

## 最优对偶的连续边界密度

在固定的较大带宽 $`A\lt 1`$ 内，选 $`A\lt A'\lt 1`$，取光滑截断 $`\zeta`$ 等于一于 $`I_A`$，支撑于 $`(-A',A')`$。在长度 $`L\gt 4A'`$ 的圆周上，把 (1) 乘以四个截断因子后延拓为周期核。令 $`H(s,t,u)`$ 为该核在 $`v=s+t-u`$ 上的取值。它有界且 Lipschitz。其分母在截断支撑上有正下界，而分子在符号切换处为零。核的圆周和在有效支撑上与通常的和一致。

在公共楔空间 $`\mathcal G=\bigwedge^2 V_A`$ 中把 $`B`$ 按零延拓，写 $`Z=B^{1/2}`$。我们把 $`Z`$ 的输出看作反对称张量，因而把这个 Hilbert–Schmidt 算子等距识别为 $`L^2(\mathbb T_L^2;\mathcal G)`$ 中的向量值函数 $`Z(s,t)`$。具体地，在任意正交基 $`(g_k)`$ 中它的第 $`k`$ 个分量是 $`B^{1/2}g_k`$ 的张量表示。迹一归一化即 $`\|Z\|_2^2=1`$。以 $`Z(s)`$ 表示 $`t\mapsto Z(s,t)`$，其行空间为 $`\mathcal H=L^2(\mathbb T_L;\mathcal G)`$。令 $`\mathcal C`$ 为截断后的交换子 Gram，按输出变量作用于 $`Z`$，并写

```math
F_Z(s)(t)=(\mathcal C Z)(s,t)=\int_{\mathbb T_L}H(s,t,u)Z(u,s+t-u)\,du.
```

对任意平方可积的 $`Z`$，Cauchy–Schwarz 和换元 $`v=s+t-u`$ 给出

```math
\sup_s\|F_Z(s)\|_{\mathcal H}\le\sqrt L\|H\|_\infty\|Z\|_2.
```

把 $`s`$ 移动 $`h`$ 时，先比较核，再比较 $`Z`$ 的第二变量平移。于是

```math
\|F_Z(s+h)-F_Z(s)\|_{\mathcal H}
\le\sqrt L\sup_{t,u}|H(s+h,t,u)-H(s,t,u)|\,\|Z\|_2
+\sqrt L\|H\|_\infty\|\tau_h^{(2)}Z-Z\|_2,
\tag{2}
```

其中 $`\tau_h^{(2)}`$ 为第二变量的圆周平移。由 $`L^2`$ 平移的强连续性，$`F_Z`$ 是连续的 $`\mathcal H`$ 值函数，且 $`Z\mapsto F_Z`$ 连续地映入一致范数空间。

设 $`B`$ 在带宽 $`a`$ 达到 $`\lambda=\gamma(a)\gt u_*`$。令 $`E\subset\mathcal H`$ 为所有 $`Z_f=\int_{I_a}f(s)Z(s)\,ds`$ 的闭线性张成，其中 $`f\in V_a`$。由这个定义，$`Z(s)\in E`$ 对几乎处处的 $`s`$ 成立。例如，可取 $`E^\perp`$ 的可数正交基，分别检验每个分量。对任意有界实系数映射 $`D:V_a\to V_a`$，变换 $`\bigwedge^2(I+\varepsilon D)`$ 保持正迹类对偶可行性。把 $`Z_\varepsilon=\bigwedge^2(I+\varepsilon D)Z`$ 代入 $`\langle\mathcal C Z_\varepsilon,Z_\varepsilon\rangle\le\lambda\|Z_\varepsilon\|_2^2`$。等式在 $`\varepsilon=0`$ 成立，故一阶导数为零。两项 $`D\otimes I`$ 与 $`I\otimes D`$ 配对相等，因为 $`\mathcal C Z`$ 和 $`Z`$ 都是反对称张量。因此

```math
\langle\lambda Z-\mathcal C Z,(D\otimes I)Z\rangle=0.
```

取 $`D:f_0\mapsto f\langle g,f_0\rangle`$，再让 $`f,g`$ 遍历 $`V_a`$，便得到

```math
\lambda Z(s)=P_E F_Z(s)\quad\text{对几乎处处的 }s\in I_a.
\tag{3}
```

$`E`$ 的元素已支撑在 $`t\in I_a`$，故投影前无需再对 $`F_Z(s)`$ 限制第二变量。(2) 和 (3) 给出 $`Z(s)`$ 在闭区间 $`I_a`$ 上的唯一连续代表。记其密度为 $`d_B(s)=\|Z(s)\|_{\mathcal H}^2`$。对可测集 $`J\subset I_a`$，有

```math
2\int_J d_B(s)\,ds=\operatorname{tr}\bigl(B[\mathbf 1_J\otimes I+I\otimes\mathbf 1_J]|_{\mathcal G}\bigr).
\tag{4}
```

这里用到两变量的反对称性。等式右侧只依赖 $`B`$，所以 $`d_B`$ 的连续代表以及端点值均与正交基无关。

还需控制带宽改变时的端点。设 $`B_j`$ 是 $`a_j\to a`$ 的最优对偶，并在迹范数下收敛至 $`B`$。则 $`Z_j=B_j^{1/2}`$ 在 Hilbert–Schmidt 范数下收敛至 $`Z`$。一项直接证明是从 $`B_j\to B`$ 的算子范数收敛和正平方根的连续性得到 $`Z_j\to Z`$ 的算子范数收敛。结合一致有界的 Hilbert–Schmidt 范数，先在有限秩算子上测试，再用稠密性，得到弱 Hilbert–Schmidt 收敛。又因为这些 Hilbert–Schmidt 范数均为一，收敛于是为强收敛。由 (2)，$`F_{Z_j}`$ 一致收敛至 $`F_Z`$ 且具有共同连续模。由 (3) 和 $`\gamma(a_j)\to\lambda\gt 0`$，$`Z_j(s)`$ 在各自闭带内亦有共同连续模。对任意固定的内部闭区间，强 $`L^2`$ 收敛和共同连续模给出行函数一致收敛。用内部点逼近端点可进一步得到

```math
Z_j(s_j)\longrightarrow Z(s),\qquad s_j\in I_{a_j},\quad s_j\to s\in I_a.
\tag{5}
```

具体而言，先固定距 $`s`$ 任意近的内部点，对比两边函数在该点的值，再用共同连续模控制与 $`s_j`$、$`s`$ 对应的误差。由引理 1，每列变动带宽的最优对偶均可抽出满足上述收敛的子列。因此 (5) 给出的端点密度在这样的子列上连续，也给出以下比较中所需的一致控制。

## 边界删减和复制

用 $`S`$ 表示在两端宽度为 $`h`$ 的内侧或外侧条带，$`Q`$ 为乘以 $`\mathbf 1_S`$ 的投影，$`V=I-(I-Q)\otimes(I-Q)`$ 为至少一个坐标落在 $`S`$ 内的张量投影。在固定圆周总和 $`\xi=s+t`$ 的纤维上，$`V`$ 限制的变量 $`s`$ 属于 $`S\cup(\xi-S)`$，故可用长度至多 $`2|S|`$。在纤维上同时压缩输入和输出后，绝对行积分和列积分均至多 $`2|S|\|H\|_\infty`$。由 Schur 界和对纤维积分，

```math
\|V\mathcal C V\|\le 2|S|\|H\|_\infty=O(h).
\tag{6}
```

对内侧条带，$`\|(Q\otimes Q)Z\|_2^2=o(h)`$。事实上，$`Z(s)`$ 在两端邻域内可用相应端点行一致逼近。固定的端点行在 $`t\in S`$ 上的 $`L^2`$ 质量随 $`h\to0`$ 而消失。因此先对 $`t`$ 积分，再对长度为 $`h`$ 的两端各自积分，有所需的估计。同一论证给出内、外条带上 $`\|(Q\otimes Q)\mathcal C Z\|_2^2=o(h)`$。这些估计沿任何带宽收敛且最优对偶在迹范数下收敛的序列同时成立。确实，(2)、(5) 给出所用行函数的一致模和端点强收敛，强收敛的一列端点行在测度趋零的 $`t`$ 集上具有一致的 $`L^2`$ 绝对连续性。两条带的端点随带宽移动也不影响这一点。

**内侧删减。** 对 $`B`$ 的平方根张量应用 $`I-V=(I-Q)\otimes(I-Q)`$。得到的是压缩对偶的一个因子。令

```math
\tau=\|VZ\|_2^2=2\int_S d_B(s)\,ds-\|(Q\otimes Q)Z\|_2^2
=2h[d_B(-a)+d_B(a)]+o(h).
```

由 (3) 对 $`s\in S`$ 积分，$`\langle\mathcal C Z,(Q\otimes I)Z\rangle=\lambda\|(Q\otimes I)Z\|_2^2`$。结合双条带估计，$`\langle\mathcal C Z,VZ\rangle=\lambda\tau+o(h)`$。由 (6)，$`|\langle\mathcal C VZ,VZ\rangle|=O(h)\tau=O(h^2)`$。将删减后的对偶除以其迹 $`1-\tau`$，它在带宽 $`a-h`$ 的目标值为

```math
\frac{\lambda-2\lambda\tau+o(h)}{1-\tau}
=\lambda-2\lambda h[d_B(-a)+d_B(a)]+o(h).
\tag{7}
```

**外侧复制。** 令 $`D_h`$ 把两段宽度 $`h`$ 的内侧条带分别平移到相邻的外侧条带，其他系数送到零。用 $`I+D_h`$ 的外平方把 $`Z`$ 送到 $`Z+W+U`$，其中 $`W=(D_h\otimes I+I\otimes D_h)Z`$ 和 $`U=(D_h\otimes D_h)Z`$。三个张量分别具有零个、一个和两个外带坐标，彼此正交。由反对称性与平移等距，新增平方范数为

```math
\|W+U\|_2^2=2\int_{S_{\rm in}}d_B(s)\,ds+o(h)
=2h[d_B(-a)+d_B(a)]+o(h),
```

其中 $`\|U\|_2^2=o(h)`$ 来自内侧的双条带估计。每段外侧条带上的 $`F_Z(s)`$ 和复制到该处的 $`Z`$ 行分别一致趋于相应的端点行。由反对称性及 (3) 在端点的连续代表，

```math
\langle\mathcal C Z,W\rangle
=2h\sum_{s\in\{-a,a\}}\langle F_Z(s), Z(s)\rangle+o(h)
=2\lambda h[d_B(-a)+d_B(a)]+o(h).
```

外侧双条带估计给出 $`\langle\mathcal C Z,U\rangle=o(h)`$，而 (6) 给出 $`\langle\mathcal C(W+U),W+U\rangle=O(h^2)`$。除以新增后的迹，带宽 $`a+h`$ 上的目标值为

```math
\lambda+2\lambda h[d_B(-a)+d_B(a)]+o(h).
\tag{8}
```

式 (7) 和 (8) 对固定最优对偶成立，也沿任一列在迹范数下收敛的最优对偶成立，此时带宽和 $`h`$ 可同时变化。理由是这些式子的误差只使用闭带内的一致连续模、强收敛的端点行和 (6) 的共同核界。

## 左右导数

**定理。** 若 $`0\lt a\lt 1`$ 且 $`\gamma(a)\gt u_*`$，以 $`\mathcal O(a)`$ 记带宽 $`a`$ 上迹为一的全部最优 Plücker 对偶，则普通的左右导数存在。左差商用 $`[\gamma(a)-\gamma(a-h)]/h`$，右差商用 $`[\gamma(a+h)-\gamma(a)]/h`$，其中 $`h\downarrow0`$。其极限为

```math
\begin{aligned} \gamma'_-(a)&=2\gamma(a)\min_{B\in\mathcal O(a)}[d_B(-a)+d_B(a)],\\ \gamma'_+(a)&=2\gamma(a)\max_{B\in\mathcal O(a)}[d_B(-a)+d_B(a)]. \end{aligned} \tag{9}
```

**证明。** 引理 1 和 (5) 保证最小、最大值都能达到。把任意 $`B\in\mathcal O(a)`$ 代入 (7)，得到左差商的上极限至多为最小值所对应的斜率。把同一个 $`B`$ 代入 (8)，得到右差商的下极限至少为最大值所对应的斜率。

对左差商的另一方向，取趋于该差商下极限的 $`h_j\downarrow0`$。由 $`\gamma`$ 的连续性，$`a-h_j`$ 处均有最优对偶 $`B_j`$，其中可略去有限项。引理 1 给出迹范数收敛的子列，极限属于 $`\mathcal O(a)`$。将每个 $`B_j`$ 由 $`a-h_j`$ 复制到 $`a`$，用 (8) 和 (5) 即得左差商的下极限至少为最小值所对应的斜率。对右差商，取趋于其上极限的 $`h_j\downarrow0`$，把 $`a+h_j`$ 的最优对偶压缩回 $`a`$，再使用 (7) 和 (5)。右差商的上极限至多为最大值所对应的斜率。这证明两式。 $`\square`$

若 $`\gamma(a)=\gamma(b)=1`$ 且 $`a\lt b`$，右导数在 $`a`$ 为零。因此 $`\mathcal O(a)`$ 的每个最优对偶都满足 $`d_B(-a)=d_B(a)=0`$，并且 $`\gamma'_-(a)=0`$。特别地，这是任一非平凡单位水平区间左端点的必要条件。

## 单方向的外带耦合和显式增益

固定 $`0\lt a\lt b\lt 1`$ 和 $`B\in\mathcal O(a)`$，其中 $`\lambda=\gamma(a)\gt u_*`$。取共同较大带宽至少为 $`b`$，将 $`Z`$ 支撑在旧带上。用 $`P_E`$ 如 (3) 投影，再定义外带系数空间到 $`E`$ 的算子

```math
Re=\int_{I_b\setminus I_a}e(s)P_E(C_bZ)(s)\,ds.
```

$`P_E`$ 已把第二变量限制在旧带，故可使用此前的连续行代表计算该积分。取单位外带方向 $`e`$ 及 $`f\in V_a`$。令 $`D`$ 把旧带向量 $`g`$ 映到 $`e\langle f,g\rangle`$。由于 $`D`$ 的秩为一，$`D\otimes D`$ 在反对称张量上为零。系数映射 $`I+tD`$ 的外平方因此把 $`Z`$ 变为 $`Z+tV_f`$，其中 $`V_f=(D\otimes I+I\otimes D)Z`$。两个张量正交。直接计算给出

```math
\|V_f\|_2^2=2\|Z_f\|_{\mathcal H}^2,\qquad
\langle C_bZ,V_f\rangle=2\langle Re,Z_f\rangle_{\mathcal H}.
```

当 $`Z_f\ne0`$ 时，在归一基 $`Z,V_f/\|V_f\|_2`$ 上计算二维 Rayleigh 商。由外平方的可行性，这些商都不超过 $`\gamma(b)`$，端点 $`V_f/\|V_f\|_2`$ 可由 $`|t|\to\infty`$ 得到。压缩 Gram 的第一个对角元为 $`\lambda`$，第二个对角元非负，非对角元为 $`\sqrt2\langle Re,Z_f\rangle/\|Z_f\|`$。将第二个对角元降为零给出其最大特征值的下界。$`\{Z_f:f\in V_a\}`$ 是在 $`E`$ 稠密的线性空间，故对 $`f`$ 及单位方向 $`e`$ 取上确界，得到

```math
\gamma(b)\ge\frac{\lambda+\sqrt{\lambda^2+8\|R\|_{\rm op}^2}}{2}.
\tag{10}
```

若 $`R\ne0`$，某个变换后的可行迹类对偶在乘子 $`\lambda`$ 处具有严格负的平方和形式配对。有限系数压缩在迹范数下逼近该对偶，故存在有限维的非平方和见证。若 $`\gamma(b)=\gamma(a)`$，则每个旧带最优对偶都必须有 $`R=0`$。这个必要条件等价于 $`P_E(C_bZ)(s)=0`$ 在整个开外带成立，因为投影后的行函数连续。

## 严格正混合协方差排除平台

**定理。** 设 $`0\lt a\lt b\lt 1`$，并且 $`\lambda=\gamma(a)\gt 0`$ 由迹为一的 Plücker 对偶 $`B`$ 达到。写 $`q(u,v)=Z(u,-v)`$，其中 $`u,v\in(0,a)`$，并取 $`S=\{(u,v):\|q(u,v)\|\gt 0\}`$。若以自然取向把正位移写在前面后，混合协方差满足

```math
\langle q(u,v),q(r,t)\rangle\gt 0
\quad\text{对 }S\times S\text{ 中几乎处处的 }((u,v),(r,t))\text{ 成立},
\tag{11}
```

则 $`\gamma(b)\gt \gamma(a)`$。定理只要求最优值可达，证明对任意秩成立。

**证明。** 假设 $`\gamma(b)=\lambda`$。此时 $`B`$ 按零延拓后也是带宽 $`b`$ 上的最优对偶，故 (3) 在 $`I_b`$ 上成立。导出 (3) 只需 $`B`$ 达到正的最优值。令 $`P,T,D`$ 分别为将 $`\mathbf 1_S\,du\,dv`$ 按 $`u,v,u-v`$ 推前后得到的有限测度的闭支撑。它们是非空紧集，且 $`P,T\subset[0,a]`$，$`D\subset[-a,a]`$。非空性是因为若混合张量为零，$`B`$ 的交换子目标值也为零。

正、负两侧的完整行在取绝对位移后分别支撑在 $`P`$ 和 $`T`$。例如，对几乎处处的正 $`s`$，由 (3) 有 $`\lambda\|Z(s)\|^2=\langle (C_bZ)(s),Z(s)\rangle`$。交换子行只含异号第二坐标。若 $`s\notin P`$，则对几乎处处的这类 $`s`$，$`q(s,\cdot)`$ 为零，因而右式为零。负侧的论证相同，使用张量的反对称性。特别地，对任意 $`f\in V_b`$，函数 $`s\mapsto\langle (C_bZ)(s),Z_f\rangle`$ 在正半轴的本质支撑包含于 $`P`$。

现在取 $`f=\mathbf 1_{(0,a)}`$。将 $`\langle(C_bZ)(s),Z_f\rangle`$ 乘以支撑于 $`(0,b)`$ 的非负连续函数 $`\psi(s)`$ 后积分。在 (1) 中令输出标签为 $`(s,-t)`$，输入标签先取 $`(u,-v)`$。两种输入取向作出相同贡献，因为核和 $`Z`$ 在交换输入标签时都变号。固定总位移关系变成 $`s=t+u-v`$，换元的 Jacobian 绝对值为一。因此积分等于

```math
\int_{S\times S}\mathbf 1_{\{0\lt t+u-v\lt b\}}\,\psi(t+u-v)\,
k(t+u-v,t,u,v)\langle q(u,v),q(r,t)\rangle\,dr\,dt\,du\,dv,
\tag{12}
```

其中 $`k(s,t,u,v)`$ 是 (1) 的正取向权重的两倍。它在四个绝对位移都属于 $`(0,b)`$ 时严格正，且因 $`b\lt 1`$ 而有界。Fubini 换序可由 $`q\in L^2((0,a)^2;\mathcal G)\subset L^1((0,a)^2;\mathcal G)`$ 和 $`|\langle q(u,v),q(r,t)\rangle|\le\|q(u,v)\|\|q(r,t)\|`$ 提供的可积上界证明。

设 $`s_0\in(T+D)\cap(0,b)`$。在 $`s_0`$ 的任意开邻域内，可取非负连续的 $`\psi`$ 在更小的邻域中严格正。由闭支撑的定义，测度 $`\mathbf 1_S,dr\,dt`$ 推前到 $`t`$ 后与测度 $`\mathbf 1_S,du\,dv`$ 推前到 $`u-v`$ 后的乘积，给 $`t+u-v`$ 落入小邻域的集合正质量。由 (11) 和 (12)，积分严格正。结合积分左侧的支撑结论，得到第一个包含式。反射所有位移会交换 $`P,T`$ 并把 $`D`$ 改为 $`-D`$，交换子 Gram 保持不变，且混合向量只整体变号并交换两变量，故 (11) 仍成立。对反射后的对偶使用同一论证，得到第二个包含式。

```math
(T+D)\cap(0,b)\subset P,\qquad
(P-D)\cap(0,b)\subset T.
\tag{13}
```

取 $`\alpha=\max P\le a`$ 和 $`0\lt \varepsilon\lt b-a`$。$`S`$ 中满足 $`\alpha-\varepsilon\lt u\le\alpha`$ 的部分有正测度。其滞后 $`d=u-v`$ 的推前测度绝对连续，因为该推前可在坐标 $`(d,v)`$ 下用 Fubini 按 $`v`$ 积分计算。此测度的质量正，且几乎处处满足 $`d\in D`$、$`0\lt \alpha-d=\alpha-u+v\lt b`$。故可以在满足这些条件的 $`D`$ 中选取两个不同的 $`d_1\lt d_2`$，使 $`d_2-d_1\lt b-\alpha`$。先用 (13) 得 $`\alpha-d_1\in T`$，再得 $`\alpha-d_1+d_2\in P`$。后者严格大于 $`\alpha`$，矛盾。 $`\square`$

在可能的平台上，因而每个最优对偶的混合协方差都必须在 $`S\times S`$ 的某个正测度子集上为零或负值。此结论允许混合支撑有空洞，也不需要对偶在位移反射下不变。

## 可行对偶的精确外带抵消

固定 $`1/2\lt c\lt d\lt a\lt b\lt 1`$，取 $`J=(c,d)`$，令 $`U_J=L^2(J\cup(-J);\mathbb R)`$。选取非零实函数 $`f\in C_c^\infty(J)`$，并在 $`J`$ 外按零延拓。在正位移绝对值为 $`u`$ 和负位移绝对值为 $`v`$ 的混合楔上，定义原始剖面及相应归一化混合楔

```math
w_{\rm raw}(u,v)=(\partial_u+\partial_v)[f(u)f(v)],\qquad
w(u,v)=\sqrt{(1-u)(1-v)}\,w_{\rm raw}(u,v)
\quad ((u,v)\in J^2).
```

$`w`$ 在 $`J^2`$ 外取零，这里采用正位移在前的等距混合块坐标 $`V_+\otimes V_-`$。对于任意实滞后 $`\delta`$，微积分基本定理给出

```math
\int_{\mathbb R}w_{\rm raw}(u,u-\delta)\,du
=\int_{\mathbb R}\frac{d}{du}[f(u)f(u-\delta)]\,du=0.
\tag{14}
```

取一个混合输出，其一个绝对位移为 $`s\in(a,b)`$，另一个为 $`t\in J`$。交换子核中与 $`w`$ 相遇的四个绝对位移都大于 $`1/2`$，且 $`s`$ 最大，所以四个深度和四个绝对位移的最小值为 $`1-s`$。在等距混合坐标下，$`(C_b w)`$ 的相应输出等于 $`\sqrt{(1-s)/(1-t)}`$ 乘以 (14) 的全滞后积分。滞后为 $`s-t`$ 或 $`t-s`$，由两坐标的正负决定。因此外带与旧系数支撑配对的所有输出均为零。只要 $`t\in(1/2,a)`$，相同计算仍然成立。

旧带目标值严格为正。在 $`J^2`$ 上，滞后 $`\delta`$ 的混合对深度为 $`1-\max(u,u-\delta)`$。把两个深度的最小值写成两个水平集指示函数乘积的积分，得到

```math
\langle C_a w,w\rangle=
\int_{\mathbb R}\int_0^\infty
\left|\int_{\mathbb R}
\mathbf 1_{\{r\lt 1-\max(u,u-\delta)\}}
w_{\rm raw}(u,u-\delta)\,du\right|^2dr\,d\delta .
\tag{15}
```

对任一使原始剖面非零的滞后，其关于 $`u`$ 的不定积分在某个阈值区间上非零。由于支撑上 $`\max(u,u-\delta)\lt 1`$，让 $`r`$ 取正值，指示函数的阈值便可扫过整个支撑。因此 (15) 的内层平方积分在这些滞后上严格为正。因 $`f`$ 非零且紧支撑，存在 $`u`$ 使 $`f(u)f'(u)\ne0`$。在相应的对角点 $`w_{\rm raw}(u,u)\ne0`$，由连续性及 Fubini，所需的滞后集合具有正测度。

为了补成 Plücker 对偶，记 $`p(u)=\sqrt{1-u}f(u)`$，$`q(u)=\sqrt{1-u}f'(u)`$。两函数线性无关。归一化混合楔在两符号副本中为 $`p\otimes q+q\otimes p`$，故 Schmidt 秩恰为二。取其 Schmidt 分解 $`w=s_1x_1\wedge y_1+s_2x_2\wedge y_2`$，其中 $`(x_i)`$ 和 $`(y_i)`$ 分别是两符号副本中支撑于 $`J`$ 相应副本的正交归一族。可分解楔

```math
z=(x_1+y_2)\wedge(s_1y_1-s_2x_2)
```

的混合部分恰为 $`w`$，其余项都是同号楔。故 $`B=zz^*/\|z\|^2`$ 是迹一可行对偶。交换子 Gram 算子消去同号项，因此 $`B`$ 的目标值严格为正，而且 $`C_b(\operatorname{ran}B)`$ 在外带与 $`U_J`$ 的配对上消失。

完整的单方向 Plücker 扩张检验也给出零耦合。固定单位 $`e\in V_b\ominus V_a`$。若某个正的可行扩张以 $`B`$ 为旧块，则由正性，从 $`V_a\wedge e`$ 到旧楔空间的非对角块 $`L:V_a\to\bigwedge^2V_a`$ 的值域包含于 $`\operatorname{ran}B\subset\bigwedge^2U_J`$。对 $`u,v\in U_J`$ 及 $`r\perp U_J`$，四个系数 $`u,v,r,e`$ 的 Plücker 关系给出 $`\langle u\wedge v,Lr\rangle=0`$。另两项均把含一个 $`U_J^\perp`$ 系数的楔与 $`\bigwedge^2U_J`$ 中的向量配对，故为零。由此 $`Lr=0`$。而在 $`U_J`$ 上，$`L`$ 与交换子非对角块的配对由上述计算为零。这对所有 $`e`$ 和所有可行的 $`L`$ 成立。

给定任意整数 $`k\ge1`$，在 $`(1/2,a)`$ 中取 $`k`$ 个两两不交的区间，对相应的迹一秩一对偶取平均。系数支撑正交，因此平均对偶的秩恰为 $`k`$。它仍具有正目标值，且对每个 $`a\lt b\lt 1`$ 均有零外带耦合，因为上述计算可将 $`U_J`$ 替换为各带符号区间的并集所对应的系数空间。这些对偶是可分解楔测试的凸组合，固定带宽上的严格可分解楔界保证它们的目标值低于一。 [严格可分解楔界](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-unit-level-duals.zh-CN.md)

## 剩余问题

若单位水平区间有正长度，其左端所有最优对偶的连续边界密度都必须消失，且它们的投影交换子行在相邻外带恒为零。严格正混合协方差已经排除。精确抵消例表明，可行性、正目标值和任意高的秩允许零外带耦合。这种抵消能否发生在单位最优值上，或平台内的有限阶符号能否选出唯一极限，仍待证明。因此实际平方和临界带宽 $`b_{\rm SOS}(n)/n`$ 的无条件收敛依然是开放问题。
