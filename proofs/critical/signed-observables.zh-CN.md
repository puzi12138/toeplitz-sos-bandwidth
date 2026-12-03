# Toeplitz 平方和最优对偶的异号观测关联上界

[English](signed-observables.md) · **简体中文** · [临界带宽与最优对偶](README.zh-CN.md)

设 $`0\lt a\lt 1`$ 为连续 Toeplitz 问题的半带宽比。正负偏移的归一化实系数空间分别为 $`H_+,H_-`$，记 $`H=H_+\oplus H_-`$。设 $`C`$ 是交换子范数平方的一半所对应的自然 Gram 算子。在满足全部二次 Plücker 关系的正、迹一对偶 $`B`$ 上求 $`\mathrm{tr}(CB)`$ 的上确界，得到实际平方和乘子 $`\gamma(a)`$。外积的等距嵌入为 $`x\wedge y\mapsto(x\otimes y-y\otimes x)/\sqrt2`$。令 $`R=\mathrm{Tr}_2 B`$，其在两符号空间上的压缩为 $`R_\pm`$。另由 $`x\otimes y\mapsto x\wedge y`$ 将混合扇区等距识别为 $`H_+\otimes H_-`$，记 $`B_m`$ 为该扇区的对角块。

在 $`H_+,H_-`$ 上分别取有界实自伴观测 $`X,Y`$，定义未中心化的最大归一化关联

**(1)**

```math
\rho(B)=\sup_{X,Y}
 \frac{|\mathrm{tr}(B_m(X\otimes Y))|}
      {2\sqrt{\mathrm{tr}(R_+X^2)\mathrm{tr}(R_-Y^2)}} .
```

只取分母为正的观测，空上确界在此定义为零。分母使用完整的单槽边缘质量，包含两侧同号纯块的贡献。Cauchy–Schwarz 不等式给出 $`\rho(B)\le1`$。

**定理。** 设 $`D=C|_{H_+\otimes H_-}`$，$`U`$ 为下文的定和转移核，记 $`u=\|U\|`$，$`L=\|D\|`$。若可行对偶 $`B`$ 达到 $`\lambda=\gamma(a)\gt u`$，则

**(2)**

```math
\rho(B)\le\frac{3\lambda+L}{4\lambda+L-u}\lt 1 .
```

特别地，在每个 $`\gamma(a)=1`$ 的带宽处，所有精确最优解都满足

**(3)**

```math
\rho(B)\le\frac7{7+(1-a)^2}\lt 1 .
```

结论覆盖单点单位水平、正长度单位水平的两个端点及其内部，对偶秩不受限制。

## 折叠核的两种重排

在共同的物理深度 $`p=1-|s|\in[1-a,1]`$ 坐标中，$`D(p,q;r,t)`$ 沿 $`p-q=r-t`$ 积分，核为 $`\min_{x\in\{p,q,r,t\}}(x,1-x)/\sqrt{pqrt}`$。在正负实正交基 $`e_i,f_\alpha`$ 中记其矩阵元为 $`D_{i\alpha,j\beta}`$。考虑两个重排

**(4)**

```math
U_{i\beta,j\alpha}=D_{i\alpha,j\beta},
 \qquad \mathcal D_{ij,\alpha\beta}=D_{i\alpha,j\beta}.
```

第一项的积分约束为 $`p+t=r+q`$。第二项从 $`H_-\otimes H_-`$ 映到 $`H_+\otimes H_+`$，约束为 $`p-r=q-t`$。四深度的对称长度、归一化分母和积分雅可比都保持，所以第二项与 $`D`$ 酉等价。对四个基向量取原核的四线性配对，即得一般基中的公式。

在间隙绝对值 $`h`$ 固定的纤维上，取两对中较浅的深度 $`x,y`$，则 $`D`$ 的核至多为 $`\min(x,y)/\sqrt{x(x+h)y(y+h)}\le1/\max(x,y)`$。用 Schur 权 $`x^{-1/2}`$，分别对 $`y`$ 在 $`x`$ 两侧积分，得到 $`L\le4`$。在和为 $`z`$ 的物理纤维上，记 $`g_z(p)=\min(p,z-p,1-p,1-z+p)`$。定和算子的原始长度为 $`\min(g_z(p),g_z(r))`$，可写成两个超水平集示性函数乘积的积分。由此得出正性，再对两边乘深度平方根的倒数，仍有 $`U`$ 半正定。和为 $`z`$ 时，原始长度至多为 $`\min(p,z-p,r,z-r)`$。取 Schur 权 $`\sqrt{p(z-p)}`$，这个长度上界在 $`0\lt r\lt z`$ 的积分恰为 $`p(z-p)`$。设 $`c=1-a`$，当 $`p,z-p\ge c`$ 时，裁剪至少删去 $`(0,c)`$ 与 $`(z-c,z)`$，两段积分之和为 $`c^2`$。由 $`p(z-p)\le1`$ 得 $`u\le1-c^2`$。(2) 中也可以代入更强的裁剪谱界。[定和转移与截断深度](../corner-criteria/background.zh-CN.md)

## 关联不等式的证明

对 $`B`$ 取列因子，记各楔坐标的列向量为 $`z_{ij},z_{\alpha\beta},z_{i\alpha}`$。同号坐标反对称，混合坐标按正号在前定向。令 $`Z`$ 为整个列因子，$`Z_m`$ 为其混合扇区部分。四个带符号标签满足

**(5)**

```math
\langle z_{i\alpha},z_{j\beta}\rangle
 =\langle z_{i\beta},z_{j\alpha}\rangle+\langle z_{ij},z_{\alpha\beta}\rangle .
```

先设 $`X,Y`$ 的谱有限，各特征子空间允许无限维。在各自的正交基中记本征值为 $`x_i,y_\alpha`$。设 $`b=\mathrm{tr}(B_m(X\otimes Y))=\sum_{i,\alpha} x_i y_\alpha\|z_{i\alpha}\|^2`$，并记

**(6)**

```math
\begin{aligned}
 m_+&=\sum_{i,\alpha}x_i^2\|z_{i\alpha}\|^2,&
 m_-&=\sum_{i,\alpha}y_\alpha^2\|z_{i\alpha}\|^2,& m_0&=m_++m_-,\\  p_+&=\sum_{i,j}x_i^2\|z_{ij}\|^2,&
 p_-&=\sum_{\alpha,\beta}y_\alpha^2\|z_{\alpha\beta}\|^2,& p&=p_++p_-,\\  r&=\sum_{i,\alpha}(x_i-y_\alpha)^2\|z_{i\alpha}\|^2=m_0-2b .
\end{aligned}
```

两个纯块的和均计入两种次序。于是 $`m_++p_+=2\mathrm{tr}(R_+X^2)`$，$`m_-+p_-=2\mathrm{tr}(R_-Y^2)`$，并且 $`|b|\le\sqrt{m_+m_-}`$。

将 (5) 乘以 $`D_{i\alpha,j\beta}x_i y_\alpha`$ 后求和，得到

**(7)**

```math
\langle D Z_m,(X\otimes Y)Z_m\rangle
 =\langle (X\otimes I)Z_m,U(I\otimes Y)Z_m\rangle
     +\langle A_X,\mathcal D A_Y\rangle
 \le u\sqrt{m_+m_-}+L\sqrt{p_+p_-}.
```

这里 $`(A_X)_{ij}=x_i z_{ij}`$、$`(A_Y)_{\alpha\beta}=y_\alpha z_{\alpha\beta}`$ 均按全部有序指标排列。换位后，第一项的 $`x_i`$ 落在 $`(i,\beta)`$，$`y_\alpha`$ 落在 $`(j,\alpha)`$。先把两符号系数压到有限个本征基向量上，(7) 只含有限和。这些压缩在列因子上按 Hilbert 范数收敛，结合 (4) 的有界性即得极限等式。

令 $`G=\lambda I-C`$，$`d=\langle GZ,Z\rangle`$，$`T=X\oplus(-Y)`$。系数变换 $`I+sT`$ 产生的列因子恰为 $`Z+sY_1+s^2V`$，其中 $`V=(\Lambda^2T)Z`$，其四阶矩 $`T_4=\|V\|^2`$ 为

```math
T_4=\sum_{i,\alpha}x_i^2y_\alpha^2\|z_{i\alpha}\|^2+
 \sum_{i\lt j}x_i^2x_j^2\|z_{ij}\|^2+
 \sum_{\alpha\lt \beta}y_\alpha^2y_\beta^2\|z_{\alpha\beta}\|^2.
```

由于二次关系与系数外平方映射的复合仍在所有简单楔上消失，各个像均满足全部 Plücker 方程。在 $`s,-s`$ 处将非负亏损取平均，得到 $`d+b_2s^2+b_4s^4`$，其中 $`b_2=\langle GY_1,Y_1\rangle+2\langle GZ,V\rangle`$。最高次系数 $`b_4=\langle GV,V\rangle`$ 的非负性来自 $`T`$ 的外平方像可行，其上界 $`\lambda T_4`$ 来自 $`C\ge0`$。多项式对所有 $`s^2\ge0`$ 非负，故 $`b_2\ge-2\sqrt{d\lambda T_4}`$，常数项或最高次项为零时也成立。

在混合、正纯、负纯扇区，$`Y_1`$ 的坐标乘数依次为 $`x_i-y_\alpha,\ x_i+x_j,\ -(y_\alpha+y_\beta)`$，从而 $`\|Y_1\|^2\le r+2p`$。由于 $`C`$ 消去同号纯槽，且 $`2xy\le x^2+y^2`$，$`\langle GZ,V\rangle`$ 的纯块贡献至多为 $`\lambda p/2`$。其混合贡献为 $`-\lambda b+\langle D Z_m,(X\otimes Y)Z_m\rangle`$。由 (7) 得

```math
-2\sqrt{d\lambda T_4}\le \lambda(r+3p)-2\lambda b+2u\sqrt{m_+m_-}+2L\sqrt{p_+p_-}.
```

再用 $`2b=m_0-r`$ 以及算术–几何平均不等式，得到

**(8)**

```math
(\lambda-u)m_0\le2\lambda r+(3\lambda+L)p+2\sqrt{d\lambda T_4}.
```

固定 $`Z`$ 时，每一项对 $`X,Y`$ 的算子范数都连续。用观测自身的有限谱阶梯函数作算子范数逼近，即得到任意有界自伴观测的 (7)–(8)。

若 $`d=0`$，在 (8) 两侧加上 $`(\lambda-u)p`$。利用 $`2\lambda\le4\lambda+L-u`$，得

```math
(\lambda-u)(m_0+p)\le(4\lambda+L-u)(r+p),\qquad r+p=m_0+p-2b.
```

必要时将 $`Y`$ 换号，再分别缩放两个观测使 $`m_++p_+=m_-+p_-=1`$，即得 (2)。代入核界便得到 (3)。

## 一对符号子空间的占据量

任取闭子空间 $`P\subset H_+`$、$`Q\subset H_-`$，令 $`X,Y`$ 为相应的正交投影。设 $`\mu`$ 为 $`P\wedge Q`$ 上的质量，$`\eta`$ 为 $`\Lambda^2P`$ 与 $`\Lambda^2Q`$ 上的质量之和。对于恰有一个系数落入 $`P\oplus Q`$ 的部分，用 $`t_m,t_p`$ 分别记异号和同号质量。各子空间的维数可以任意。

在混合扇区，若两槽都在所取子空间内，该坐标对端点平方和 $`m_0`$ 的计数为二，对 $`b`$ 为一，对平方差 $`r`$ 为零。若仅一槽在内，对 $`m_0`$ 与 $`r`$ 的计数均为一，对 $`b`$ 为零。纯扇区中，内侧双槽各计二，内侧单槽各计一。两端指示函数乘积的平方，恰在双槽均在内时取一。因此 $`m_0=2\mu+t_m,\ r=t_m,\ p=2\eta+t_p,\ T_4=\mu+\eta`$。代入 (8) 得到包含非零亏损的估计

**(8a)**

```math
2(\lambda-u)\mu\le(\lambda+u)t_m+(3\lambda+L)(2\eta+t_p)
                     +2\sqrt{d\lambda(\mu+\eta)}.
```

当 $`\gamma(a)=1`$ 时，每个精确最优对偶均有 $`\eta+t_m+t_p\ge(1-a)^2\mu/7`$。事实上 $`u\le1-(1-a)^2`$、$`L\le4`$，而 (8a) 右边前两项之和至多为 $`14(\eta+t_m+t_p)`$。在固定的 $`\lambda\gt u`$ 处，若 $`\mu_j\gt 0`$、$`(\eta_j+t_{m,j}+t_{p,j})/\mu_j\to0`$ 且 $`d_j=o(\mu_j)`$，则 (8a) 两侧除以 $`\mu_j`$ 即给出矛盾。这里允许 $`\mu_j\to0`$。

## 近最优解所需的观测尺度

固定 $`\lambda=\gamma(a)\gt u`$ 的带宽。假设一列迹一可行对偶的亏损 $`d_j\to0`$，上述归一化下有 $`b_j\to1`$。由 $`|b_j|\le\sqrt{m_+m_-}`$，必有 $`m_\pm\to1,\ p,r\to0`$。因此

**(9)**

```math
\liminf_j d_j T_{4,j}\ge(\lambda-u)^2/\lambda,\qquad
 T_{4,j}\le\max(\|X_j\|,\|Y_j\|)^2 .
```

为核对后式，令 $`M=\max(\|X_j\|,\|Y_j\|)`$。$`T_4`$ 中每个坐标的端点权重满足 $`x^2y^2\le M^2(x^2+y^2)/2`$，相加得到 $`T_4\le M^2(m_0+p)/2=M^2`$。

由此得出的必要观测范数阶 $`d_j^{-1/2}`$ 可以达到。在有限带符号系数空间内选取亏损 $`o(\varepsilon)`$ 的迹一对偶。这样的对偶可由上确界的定义与有限系数外幂压缩取得，压缩保持可行，且在迹范数下逼近。在这个有限空间的正、负正交补中各取一个单位方向 $`h_+,h_-`$，混入质量 $`\varepsilon`$ 的简单楔 $`h_+\wedge h_-`$ 投影。由 (5) 其混合能量经转移为 $`U`$ 的配对，纯块为零，故能量在 $`[0,u]`$。新亏损介于 $`(\lambda-u)\varepsilon`$ 和 $`\lambda\varepsilon+o(\varepsilon)`$ 之间。在两根新轴上分别取其投影的 $`\varepsilon^{-1/2}`$ 倍，恰得 $`b=1,\ T_4=1/\varepsilon,\ M=1/\sqrt{\varepsilon}`$。

## 与点态相关无界的相容性

固定 $`0\lt \kappa\lt 1`$，取正权 $`w_i\to0,\ \sum_iw_i=1`$，并在正、负侧分别取正交归一的 $`u_i,u_i'`$ 与 $`v_i,v_i'`$。对每个 $`i`$，在简单楔 $`u_i\wedge v_i`$ 的投影上放置质量 $`\kappa w_i`$，在 $`u_i\wedge u_i'`$、$`v_i\wedge v_i'`$ 的两个投影上各放置质量 $`(1-\kappa)w_i`$。总和除以 $`2-\kappa`$ 后得到可行密度 $`B`$。

令 $`x_i=\langle Xu_i,u_i\rangle,\ y_i=\langle Yv_i,v_i\rangle`$。(1) 的未取绝对值分子为 $`\kappa\sum_i w_i x_i y_i/(2-\kappa)`$。每根不带撇号的轴，其边缘质量是 $`w_i/[2(2-\kappa)]`$。由于 $`\langle X^2u_i,u_i\rangle\ge x_i^2`$，负侧亦然，Cauchy–Schwarz 给出全部有界观测的 (1) 上界 $`\kappa`$。取同一组内两根不带撇号的轴投影，恰好达到 $`\kappa`$。另一方面，联合张量占据量 $`J_B(u_i,v_i)=\kappa w_i/[2(2-\kappa)]`$ 与边缘乘积 $`\langle Ru_i,u_i\rangle\langle Rv_i,v_i\rangle`$ 之比为 $`2\kappa(2-\kappa)/w_i\to\infty`$。

这个可行例子区分了 (2) 和能推出严格扩带增益的点态乘积支配条件。(2) 给出所有精确单位最优解的一个必要条件，单位水平区间能否具有正长度仍未判断。[点态乘积支配与严格增带](../plateau/correlations.zh-CN.md)
