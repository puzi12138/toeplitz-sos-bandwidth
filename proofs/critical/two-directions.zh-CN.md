# 两个系数方向不能承载接近单位能量的 Toeplitz 对偶

[English](two-directions.md) · **简体中文** · [占据图](graph.zh-CN.md)

设 $`B`$ 为实系数 Hilbert 空间外平方上的迹一正算子，满足全部 Plücker 对偶方程。给定一个系数平面 $`U`$，定义两个系数方向均在其正交补中的质量

```math
h_U(B)=\mathrm{tr}\bigl[(\Lambda^2 P_{U^\perp})B\bigr].
```

在任意固定的带宽比范围 $`a\le A\lt 1`$，只要真实对偶的能量达到一或从下方充分接近一，就对每个二维系数平面都有统一的 $`h_U(B)\gt 0`$ 下界。此结论覆盖连续模型以及所有充分大的有限阶。平面允许随对偶、带宽和阶数变化。

## 两个方向覆盖的对偶

**定理 1。** 若 $`\dim U\le2`$ 且 $`h_U(B)=0`$，则 $`B`$ 属于简单单位楔投影的迹范数闭凸包。在有限维只需有限凸组合。

**证明。** 由正性，零质量使 $`B`$ 的像包含在 $`U\wedge H`$ 中。若 $`\dim U=1`$，这个子空间中的每个向量都是简单楔。有限维情形下，取 $`U`$ 的规范正交基 $`p,q`$，置 $`W=U^\perp`$。按 $`p\wedge q`$、$`p\wedge W`$ 和 $`q\wedge W`$ 排列所有可占据的槽。后两组的正半定主块为

```math
M=\begin{pmatrix}A&T\\T^{\ast}&D\end{pmatrix}.
```

对 $`i,j\in W`$ 取 $`p,q,i,j`$ 的 Plücker 方程，其中 $`i\wedge j`$ 的列为零，得到 $`T=T^{\ast}`$。由正性，$`\mathrm{ran}T\subset\mathrm{ran}A`$，且 $`D-TA^\dagger T\ge0`$，这里 $`A^\dagger`$ 是逆在像空间上的延拓。在 $`\mathrm{ran}A`$ 上将 $`(A^\dagger)^{1/2}T(A^\dagger)^{1/2}`$ 正交对角化，记其特征向量和特征值为 $`u_j,t_j`$。置 $`v_j=A^{1/2}u_j`$，即有

```math
M=\sum_j(v_j,t_jv_j)(v_j,t_jv_j)^{\ast}
+\begin{pmatrix}0&0\\0&D-TA^\dagger T\end{pmatrix}.
```

前面的各列对应 $`(p+t_jq)\wedge v_j`$，最后一块的正平方根给出 $`q\wedge v`$ 型的列。把所有列合写为 $`L`$，故 $`M=LL^{\ast}`$。若 $`p\wedge q`$ 的方差是 $`d`$，与后两组的协方差列是 $`c`$，正性给出 $`c\in\mathrm{ran}M`$ 及 $`c^{\ast}M^\dagger c\le d`$。取 $`Lh=c`$ 的最小范数解便有 $`\|h\|^2\le d`$。给第 $`j`$ 列补上 $`h_jp\wedge q`$ 后仍为简单楔：第一类是 $`(p+t_jq)\wedge(v_j+h_jq)`$，第二类是 $`q\wedge(v-h_jp)`$。余下中心方差 $`d-\|h\|^2`$ 也由一个简单楔承担。将这些列规范化即得结论。对于可分无限维空间，以包含 $`U`$ 的递增有限维系数空间作外平方压缩。压缩保持全部方程和零质量条件，按迹范数趋于 $`B`$，且其迹趋于一。

## 三个方向的反例

取五维空间 $`H`$ 为实三阶无迹对称矩阵，令 $`W`$ 为其中二维的对角子空间，$`U=W^\perp`$ 为三维非对角子空间。对 $`w\in\mathbb R^3`$ 令 $`J_wx=w\times x`$，将 $`Q\mapsto[J_w,Q]`$ 这个斜对称算子对应到二向量 $`z_w`$。每个 $`w\ne0`$ 时，$`z_w`$ 的斜秩为四：旋转使 $`w`$ 平行第三轴后，与 $`J_w`$ 交换的无迹对称矩阵只有一维。任意两个对角矩阵均交换，由迹的循环性，所有 $`z_w`$ 在 $`\Lambda^2W`$ 上的系数均为零。

正算子 $`\sum_i z_{e_i}z_{e_i}^{\ast}`$ 满足全部方程。其四向量 $`\sum_i z_{e_i}\wedge z_{e_i}`$ 旋转不变，Hodge 对偶为一个旋转不变的无迹对称矩阵，因而为零。算子的像中每个非零元素均有斜秩四，其中没有非零简单楔。有限维简单单位楔投影的凸包是紧的，故规范化后这一秩三对偶在闭凸包之外。这说明定理 1 中的二维条件在抽象可行锥上已达到界限。[原始秩三构造](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-unit-level-duals.zh-CN.md)

## 短带上统一的正质量

取交换子 Gram $`C`$ 的规范，使简单楔 $`x\wedge y`$ 的能量为 $`\frac12\|[T(x),T(y)]\|_{\rm HS}^2`$，其中 $`T`$ 是正交规范化的 Toeplitz 系数映射。写 $`E(B)=\mathrm{tr}(CB)`$。

**定理 2。** 给定 $`0\lt A\lt 1`$，存在 $`\varepsilon_A,\tau_A\gt 0`$ 和整数 $`n_A`$，使得 $`E(B)\ge1-\varepsilon_A`$ 蕴含对每个维数至多为二的 $`U`$ 都有 $`h_U(B)\ge\tau_A`$。这同时适用于 $`a\le A`$ 的连续带，以及 $`n\ge n_A,\ b/n\le A`$ 的整数阶。定理无需对单位水平集的长度加假设。

**证明。** 先列出两个已证输入。对每个 $`A'\lt 1`$，连续带上的简单单位楔能量上确界 $`s(A')\lt 1`$。取 $`A\lt A'\lt 1`$ 及支撑在 $`(-A',A')`$ 的截断函数，连续双窗分解有实有限秩系数收缩 $`L_N`$ 和一个高频通道。在 $`B`$ 输入上，记 $`B^0=(\Lambda^2 L_N)B(\Lambda^2 L_N)^{\ast}`$，$`t_0=\mathrm{tr}B^0`$。能量及迹估计给出

```math
E(B)\le E_{A'}(B^0)+u(A')(1-t_0)+e_N,\qquad u(A')\lt 1,\qquad e_N\longrightarrow0 .
```

$`u(A')`$ 已计入复高频转为实对偶时的系数。误差对支撑在 $`[-A,A]`$ 的所有迹一输入一致。[简单楔缺口](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-unit-level-duals.zh-CN.md) · [双窗比较和迹估计](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-dual-compactness.zh-CN.md)

任一系数收缩 $`L`$ 都满足（$`V=LU`$）

```math
h_V\bigl[(\Lambda^2 L)B(\Lambda^2 L)^{\ast}\bigr]\le h_U(B).
```

事实上 $`P_{V^\perp}L=P_{V^\perp}LP_{U^\perp}`$。取其外平方，与 $`B^{1/2}`$ 复合，并比较 Hilbert–Schmidt 范数即可。$`h`$ 的迹公式也适用于未归一的正对偶。

考虑 $`h_{U_j}(B_j)\to0`$ 的任意序列，在达到能量上极限的子列中固定 $`N`$。在 $`L_N`$ 的固定有限维像内，可再令低频正块以及各个 $`L_N U_j`$ 的正交投影同时收敛。像空间的维数可小于二。极限低频块在极限平面的双正交补槽上质量为零。由定理 1，其能量至多为自身迹乘 $`s(A')`$，零迹亦然。得到

```math
\limsup_j E(B_j)\le\max\{s(A'),u(A')\}+e_N .
```

再令 $`N\to\infty`$ 便得到严格小于一的上界。这排除了双正交补质量趋于零且能量下极限至少为一的连续序列。

对整数阶取 $`A\lt A_0\lt A'\lt 1`$。由离散到连续的双实窗比较，两路系数收缩把输入送到同一连续带 $`A_0`$，两路外平方的总迹至多为一，两路连续能量和与离散能量之差在 $`n\to\infty`$ 时对 $`b/n\le A`$ 一致趋于零。若原质量趋于零，两路输出在各自平面像的双正交补槽上的质量也趋于零。抽子列令两路的迹收敛。极限迹为正的通道归一后适用刚证明的连续估计（以 $`A_0,A'`$ 为两带）；极限迹为零时，$`C_{A_0}`$ 有界给出能量趋于零。因此离散能量上极限也严格小于一。若定理中的常数不存在，可对每个 $`j`$ 取 $`h_U\lt 1/j`$、$`E\ge1-1/j`$ 的连续反例或阶数 $`n\ge j`$ 的离散反例，总有一类出现无穷多次，与相应估计矛盾。[离散与连续的双实窗公式](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-sos-bandwidth-limit.zh-CN.md)

本结论排除了任意高秩近单位对偶集中于两个系数方向所覆盖的槽。$`\tau_A`$ 的数值和单位水平集两个端点是否相等仍未确定。
