# 三乘五 Toeplitz 限制的正混合亏损

[English](deficit.md) · **简体中文** · [三乘五主定理](README.zh-CN.md)

设 $`E,F`$ 是原始 Toeplitz 深度内积下维数分别为三和五的实剖面空间。三乘五主定理排除了全部非重叠角部的严格分离见证。出现中央折叠时，每个严格见证仍需具有满行秩的纯交叉块 $`Y:\Lambda^2F\to\Lambda^2E`$，且其最小奇异值足以支付混合亏损。以下结论适用于连续与有限阶的实剖面压缩。

## 定量结论

全 Plücker 转移后，混合 Gram 为 $`I-U`$，纯 Gram 的对角为恒等、交叉为 $`K`$。把可行正对偶的混合块记作 $`S`$，两个纯对角记作 $`P,Q`$，选取纯外平方的定向使纯交叉为 $`-Y`$。令

```math
t=\operatorname{tr}S,\qquad \tau=\operatorname{tr}P+\operatorname{tr}Q,\qquad
 \delta=\operatorname{tr}((I-U)S).
```

原半亏损对偶配对为 $`\delta+\tau-2\langle K,Y\rangle`$。令 $`\kappa`$ 为 $`|K[x,y]|`$ 在两侧单位简单二向量上的任一上界。可取 $`\kappa=\|U\|\le1`$。写 $`\mathrm{mass}(y)`$ 为 $`y`$ 在反对称标准形中各平面系数的绝对值之和，并令 $`d(Y)=\min_{\|e\|=1}\mathrm{mass}(Y^Te)`$。每个严格负配对同时满足

```math
\delta+(1-\kappa)\tau \lt 2\kappa d(Y)
 \le 2\sqrt2\,\kappa\,\sigma_3(Y),\qquad
 \delta\lt (\sqrt{3/2}\,\kappa-1)\tau.
 \tag{1}
```

特别地，$`\operatorname{rank}Y\le2`$ 时原配对至少为 $`\delta+(1-\kappa)\tau`$。$`Y`$ 的秩与 $`S`$ 的秩是两个不同的量，整个结论允许 $`S`$ 有任意秩。

还有一个仅用剖面空间的平方和充分条件。在共同的深度 Hilbert 空间中设 $`\rho=\|\Pi_E\Pi_F\|`$ 为最小主角的余弦，$`v\le1`$ 是共同深度域上完整转移核的范数上界。若

```math
v(1+\rho^2)\le1+\sqrt{2/3},
 \tag{2}
```

则这个三乘五限制在原系数下是平方和。尤其 $`\rho\le(2/3)^{1/4}`$ 时可直接使用。没有关于剖面函数符号的假设。

## 两正两负的方程及最小纯迹

在实正交积基中，$`Y_{ij,ab}=S_{ia,jb}-S_{ib,ja}`$。记 $`S^\Gamma_{ia,jb}=S_{ib,ja}`$。自然混合核 $`D`$ 保持深度差，全转移核 $`U`$ 保持深度和。交换第二个槽的两指标保持同一个四深度长度与所有归一化权重，所以 $`D=U^\Gamma`$。整数格点的对角保持一次。真实折叠时，定和 $`s`$ 的原始长度在物理域内为

```math
\min(p,s-p,r,s-r)-(s-n)_+ .
```

连续长度一时将 $`n`$ 换成一。它是非负层积分。定和半线的原始行和是 $`p(s-p)`$，裁剪与折叠均减小行和，因此 $`0\preceq U\preceq I`$。在两组相互正交的单位向量 $`i,j`$ 和 $`a,b`$ 上，$`K[ij,ab]`$ 等于 $`U_{ib,ja}`$ 与 $`U_{ia,jb}`$ 之差，定向只影响整体符号。两个非对角元均以 $`\|U\|/2`$ 为上界（从 $`U`$ 减去 $`\|U\|I/2`$），故前述 $`\kappa`$ 选择成立。

定义 $`\operatorname{Alt}(\sum_j b_jb_j^T)=\sum_j b_j\wedge b_j`$。在两侧外平方的直和空间上，记纯块算子为 $`\mathcal P_Y(x,y)=(Px+Yy,Y^Tx+Qy)`$。 固定 $`Y`$ 时，最小纯迹为

```math
\mu(Y)=\min\left\{\operatorname{tr}P+\operatorname{tr}Q:
 \mathcal P_Y\succeq0,\quad
 \operatorname{Alt}P=\operatorname{Alt}Q=0\right\}.
```

大标量恒等矩阵提供可行对角，迹有界时可行集紧。改变纯交叉的整体符号保持成本。对固定 $`S`$，最小总配对恰为 $`\mu(Y)+t-\operatorname{tr}(US^\Gamma)`$。事实上上述约束给出两侧各自的四指标方程和两正两负方程，其余奇数个同号指标的混合与纯交叉项可全取零。

## 秩二时，最小成本可由简单楔实现

从任一最小纯完成出发。右对角满足 $`Q\succeq Q_0=Y^TP^\dagger Y`$，这里 $`P^\dagger`$ 是伪逆，块正性同时保证 $`\operatorname{im}Y\subseteq\operatorname{im}P`$。若 $`\operatorname{rank}Y\le2`$，可写 $`Q_0=\sum_{i\le2}b_ib_i^T`$。令 $`d=\operatorname{Alt}Q_0`$。五维中 $`\|b\wedge b\|\le\|b\|^2`$，所以修正 $`Q_0`$ 至正的零交替对角至少要补 $` \|d\|`$ 的迹。

当 $`d\ne0`$，用 Hodge 星置 $`v_0=*d/\|d\|`$，并把 $`H=v_0^\perp`$ 定向为 $`d=\|d\|\operatorname{vol}_H`$。任意反自对偶 $`e\in\Lambda^2_- H`$，只要 $`\|e\|^2=\|d\|`$，都使 $`Q'=Q_0+ee^T`$ 达到该最小迹。为了让 $`Q'`$ 成为简单楔投影之和，考虑有非零横向分量的某个 $`b_i=c+v_0\wedge w`$。限制映射 $`\Lambda^2_-H\to\Lambda^2(H\cap w^\perp)`$ 是同构。两边维数都是三，核中元素有因子 $`w`$ 而外平方为零，非零反自对偶形式的外平方却非零。于是有 $`e_0`$ 使 $`c+e_0`$ 含因子 $`w`$。$`z=b_i+e_0`$ 是非零简单楔。选择 $`e`$ 平行于 $`e_0`$（$`e_0=0`$ 时任选），便有 $`z\in\operatorname{im}Q'`$。从 $`Q'`$ 减去 $`(z^T(Q')^\dagger z)^{-1}zz^T`$ 后余项半正定、交替为零、秩至多二。

在五维，任一秩至多二的正零交替块皆是简单楔投影之和。若两因子的外平方非零，它们互为相反数，从而确定同一个四维支撑。在四维，外平方只有一个标量分量，可正交旋转因子，使每个因子的这一分量都为零。具体地，分量的和为零时，可以先在因子空间找到一个零方向，再在其正交补归纳。此论证也处理 $`d=0`$ 以及所有 $`b_i`$ 都在 $`\Lambda^2H`$ 的情况。

写 $`Q'=BB^T`$，列 $`b_j'`$ 皆简单。令 $`A=Y(Q')^\dagger B`$，则 $`AB^T=Y`$、$`AA^T\preceq P`$。三维正侧的所有列 $`a_j`$ 均简单。因而

```math
2\sum_j\|a_j\|\|b_j'\|\le\operatorname{tr}P+\operatorname{tr}Q'=\mu(Y),
 \qquad |2\langle K,Y\rangle|\le\kappa\mu(Y).
 \tag{3}
```

## 满行秩与剖面主角

对任意单位 $`e\in\Lambda^2E`$，左投影 $`Y_0=(I-ee^T)Y`$ 的成本至多为 $`\mu(Y)`$，因为可直接压缩左对角，而三维正侧的纯四指标方程自动满足。(3) 控制 $`Y_0`$。残差 $`e(Y^Te)^T`$ 在右侧的反对称标准形下贡献至多 $`2\kappa\,\mathrm{mass}(Y^Te)`$。在最小左奇异方向上，五维二向量的质量至多是欧氏范数的 $`\sqrt2`$ 倍，这就给出 (1) 的第一式。

再取 $`\Lambda^2E`$ 的三个正交坐标方向，令 $`P_i`$ 为删去第 $`i`$ 个方向的投影。它们之和为 $`2I`$。给最小纯完成的两侧作倒数比例缩放，得到 $`\operatorname{tr}P=\operatorname{tr}Q=\mu(Y)/2`$（$`Y=0`$ 单独显然）。同样缩放压缩后的完成，给出 $`\mu(P_iY)\le2\sqrt{\operatorname{tr}(P_iP)\operatorname{tr}Q}`$。求和并用 Cauchy–Schwarz，

```math
\tfrac12\sum_i\mu(P_iY)\le\sqrt{3/2}\,\mu(Y).
 \tag{4}
```

结合 $`Y=\tfrac12\sum_iP_iY`$ 与 (3) 证明 (1) 的第二式。

记 $`N=\operatorname{tr}((S^\Gamma)_-)`$ 为负特征值绝对值之和。对秩一混合因子，其部分转置的特征值为 Schmidt 系数的平方及成对的正负乘积。三维一侧和凸性给出 $`N\le t`$。[Vidal 与 Werner](https://doi.org/10.1103/PhysRevA.65.032314)

对单位简单楔 $`a`$，相应反对称矩阵 $`J_a`$ 的迹范数为二。由指标恒等式 $`W(Y)=S-S^\Gamma`$，在一般分解 $`Y=\sum_j a_j b_j^T`$ 下有 $`W(Y)=\sum_j J_{a_j}\otimes J_{b_j}`$。$`S\succeq0`$ 给出 $`N\le\operatorname{tr}W(Y)_+=\|W(Y)\|_1/2`$。秩二情形用 (3) 得 $`\|W(Y)\|_1/2\le\mu(Y)`$，对一般 $`Y`$ 用 (4) 可得 $`N\le\sqrt{3/2}\,\mu(Y)`$。因此 $`u=\|U|_{E\otimes F}\|`$（取压缩）的严格负见证需要

```math
uN\gt (1-u)t+\mu(Y),\qquad N\le\min(t,\sqrt{3/2}\,\mu(Y)).
```

若 $`u\le (1+\sqrt{2/3})/2`$，这两式互斥。最后，由定和核在反射下的对称性，完整算子满足 $`U\preceq v(I+\mathrm{Flip})/2`$。交换算子压缩到 $`E\otimes F`$ 后范数不超过 $`\rho^2`$，因两槽各经历一次交叉投影。由此推出 (2)。有限剖面上的平方和 Gram 锥是闭的，取简单坐标楔上的值即控制每个正 Gram 对角，故所有可行对偶均非负就足以推出平方和。

## 两侧深度都跨过中点的算例

在连续单位长度模型中，令两侧深度区间都包含在 $`[1/4,51/100]`$ 中。两侧深度上限之和至多超出物理长度 $`h=1/50`$。取 $`B=(49/100)^2`$，主定理的扰动估计给出 $`\eta\le h^2/(\sqrt{12}B)`$。半线裁剪乘子为 $`\sqrt q`$，其中 $`q=1-(25/51)^2/64`$。由

```math
\eta \lt  \frac{4}{3\cdot2401}
 \lt  \frac{625}{128\cdot2601}\le 1-\sqrt q
```

得到 $`\sqrt q+\eta\lt 1`$。因此即使两个支撑区间都跨过中点，真实折叠限制仍有严格的平方和乘子。[折叠核扰动估计](README.zh-CN.md)
