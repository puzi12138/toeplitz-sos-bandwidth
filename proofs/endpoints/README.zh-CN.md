# M002 · 见证秩与带宽端点

[English](README.md) · **简体中文** · [无条件带宽极限定理](../toeplitz-sos-threshold-selection.zh-CN.md)

令 $`\gamma(a)`$ 为带宽比 $`a`$ 的实 Toeplitz 平方和乘子，即在所有迹一可行 Plücker 对偶上，对归一化的半交换子能量取上确界。其单位水平集记为 $`[a_-,a_+]`$。阶数 $`n`$ 下的最大平方和半带宽 $`b_{\mathrm{SOS}}(n)`$ 满足 $`b_{\mathrm{SOS}}(n)/n\to a_-`$。

## 左端点的整数带宽

若 $`a_-\lt a_+`$，则存在 $`C,\rho,\kappa\gt0`$，对所有充分大的阶数，在半带宽 $`\lfloor a_-n-\rho\sqrt n\rfloor`$ 处就有秩至多 $`Cn^{4/3}`$、能量至少为 $`1+\kappa/n^2`$ 的可行对偶。因此原多项式在 $`\lfloor a_-n\rfloor`$ 已经非平方和。证明使用 $`O(N^{-3})`$ 的 Fourier 平方尾界和边界行导数的正则性，控制向内裁剪的损失。[Fourier 尾界与裁剪证明](rank-rate.zh-CN.md)

写 $`s_n=b_{\mathrm{SOS}}(n)`$。对每个固定整数 $`m\ge1`$，正长度单位水平集要求

```math
\limsup_{j\to\infty}\frac{s_{2^{j+1}m}-2s_{2^jm}}{\sqrt{2^jm}}\ \ge\ (2-\sqrt2)\rho .
```

由望远镜求和，$`a_-n-s_n=\lim_{k\to\infty}\sum_{i=0}^{k-1}2^{-i-1}(s_{2^{i+1}n}-2s_{2^in})`$。若在一条倍增序列上，所有充分大阶数的增量都至多 $`c\sqrt n`$，则右侧在同一序列上至多为 $`c\sqrt n/(2-\sqrt2)`$。向内裁剪界给出所列必要条件。因此，只要在一条这样的序列上证明增量的上界为 $`o(\sqrt n)`$，即可排除正长度单位水平集。

## 秩限制如何选定端点

记 $`d_{n,r}`$ 为不存在秩至多 $`r`$ 的严格分离见证的最大半带宽。则

```math
\lim_{r\to\infty}\lim_{n\to\infty}\frac{d_{n,r}}n=a_+,\qquad
\lim_{n\to\infty}\lim_{r\to\infty}\frac{d_{n,r}}n=a_- .
```

每个固定秩阈值都可计算。在正长度单位水平集的严格内部，有限阶所需的最小分离秩趋于无穷。对于充分的秩上界 $`O(n^{4/3})`$，尚无匹配的幂次下界。[秩与阶数的两种极限](rank-thresholds.zh-CN.md) · [有效 Fourier 窗估计](finite-windows.zh-CN.md)

## 精确最优对偶与可行锥

在固定 $`a\lt1`$ 且 $`\gamma(a)\ge1`$ 时，设一个最优对偶给正交单位系数对的 $`p\wedge q`$ 质量 $`\mu`$，则恰有一个系数坐标落在两者张成空间里的质量至少为 $`c_a\mu`$，其中 $`c_a\gt0`$ 与系数对无关。这排除了一族在迹范数下稠密的无限秩暴露点。该族仍可精确匹配任一迹小于一的有限系数主块，并且在任一内部目标能量对应的精确切片中稠密。[暴露点构造与占据界](exposed.zh-CN.md) · [可行分量的移除](removal.zh-CN.md) · [精确能量与有限主块](slices.zh-CN.md)

在同步 Hankel 支撑上，每个迹一可行对偶都有唯一的积分表示，其中使用等比系数剖面和可行模板对偶。若模板有限维，则在正长度单位水平集右端之前的每个紧子集上，整张支撑面都与单位能量有一致正间隔。[表示定理与秩公式](hankel.zh-CN.md)

单位水平集是否有正长度，以及单点情形的整数端点符号，仍待确定。已认证区间为 $`0.99218841\lt a_-\le a_+\lt1-2^{-(2^{320}+1300)}`$。[区间证书](../corner-transfer/README.zh-CN.md)
