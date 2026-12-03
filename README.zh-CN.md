# Toeplitz 带宽与平方和

[English](README.md) · **简体中文**

对实 $`n`$ 阶 Toeplitz 矩阵，记 $`b_{\rm SOS}(n)`$ 为使 Böttcher–Wenzel 多项式能表示成对角线系数的实多项式平方和的最大半带宽。

**带宽比的极限已证明存在。** $`b_{\rm SOS}(n)/n`$ 无条件收敛到 $`a_-`$，即连续变分乘子 $`\gamma(a)`$ 首次达到一的带宽比。**$`a_-`$ 的精确值，以及单位水平集是否有正长度，仍未确定。** 若乘子在某个正长度区间上恒为一，则在每个固定的区间内部比例上，采样构造的 Plücker 对偶都会在所有充分大的整数阶排除平方和表示。其归一化目标值高于一，差值为 $`n^{-2}`$ 阶。[无条件收敛证明](proofs/toeplitz-sos-threshold-selection.zh-CN.md)

记 $`[a_-,a_+]=\{a:\gamma(a)=1\}`$ 为连续乘子的单位水平集。其端点满足

```math
0.99218841 \lt a_- \le a_+ \lt U,\qquad U=1-2^{-(2^{320}+1300)} .
```

取有限阶半带宽 $`b`$ 和连续带宽比 $`b/n`$。将两个乘子分别与 $`23/25`$ 取较大值后，两者之差的绝对值至多为 $`K/(n-b)`$，对所有对偶秩上限一致。在 $`a_-`$ 处，如果有一列趋优的紧 Gram 修正，使接近一的特征值个数一致有界，就能证明 $`a_-=a_+`$。实际修正是否满足该条件仍待确定。[秩估计与精确取等判据](proofs/critical/README.zh-CN.md)

在带宽比 $`U`$ 上，真实乘子严格大于 $`1+d/6`$，其中 $`d=2^{-2^{321}}`$。解析估计把有限 Hankel 角部的分离证明归结为 52 项 Taylor 系数的整数检验。平移最优对偶时，能量相对于迹的一阶变化抵消，转移到所列带宽后仍有严格余量。另一个有理构造在转移后保证归一化能量至少为 $`1+d/12`$。[上界证明](proofs/corner-transfer/README.zh-CN.md) · [有限种子与整数检验](proofs/corner-transfer/seed.zh-CN.md) · [有理证书](proofs/corner-transfer/rational.zh-CN.md)

在正负两侧深度轴上乘同一个实窗，可以从给定见证中提取支撑更窄的见证。对迹为一、余量至少为 $`d`$ 的有限剖面见证，即使针对它选择窗的位置和形状，保证保留正余量所需的最坏对数窗长在 $`d\downarrow0`$ 时仍为 $`\Theta(d^{-1/2})`$。[对每一个窗成立的证明](proofs/corner-transfer/window.zh-CN.md)

较简的区间 $`(127/128,1)`$ 宽为 $`1/128`$。对所有 $`n\ge10^{12}`$ 及 $`b\le\lfloor127n/128\rfloor`$，原多项式均为平方和。[下界与有限阶证书](proofs/rational-bracket/README.zh-CN.md)

若单位水平集有正长度，则存在常数 $`\rho\gt0`$，在所有充分大的阶数，带宽 $`\lfloor a_-n-\rho\sqrt n\rfloor`$ 处就已经非平方和。一个秩为 $`O(n^{4/3})`$ 的真实对偶给出严格分离。若先固定允许的对偶秩，让阶数趋于无穷后再放开秩，所得端点为 $`a_+`$。单位水平集的长度，以及单点情形的整数端点符号，仍待确定。[端点与见证秩定理](proofs/endpoints/README.zh-CN.md)

设某个迹一对偶的目标值为一。如果任意一对正、负系数方向的联合质量都不超过其两侧边缘质量乘积的固定倍数，则在每个更宽带上，真实乘子都严格大于一。因此，若单位水平集有正长度，右端点之前的每个最优对偶都必须有无限秩。即使从两侧各删去任意固定数目的方向，联合质量与边缘乘积之比仍然无界。相邻格点的和、差重构给出了对应有限阶近优见证的全部极限。[严格分离判据与证明](proofs/plateau/README.zh-CN.md)

最小平方和乘子在全部半带宽上一致收敛，包括 $`n-b`$ 固定的序列。全带宽乘子 $`\Gamma=\gamma(1)`$ 可计算到任意指定精度。有限阶乘子相对连续乘子的最大高估量为 $`O((\log n)^{-2})`$。在临界乘子一附近，双侧误差也有可计算的生效阶数。[全带宽定理](proofs/full-width/README.zh-CN.md) · [有限阶误差补篇](proofs/full-width/error.zh-CN.md)

在原系数下，一侧三个、另一侧五个实剖面张成的非重叠角部都是平方和。结合此前的维数界，非重叠角部的严格见证至少需要九个剖面。对有中央重叠的剖面，补篇给出了严格见证所需的纯交叉块定量下界。[三乘五主定理](proofs/corner-criteria/README.zh-CN.md) · [正混合亏损](proofs/corner-criteria/deficit.zh-CN.md)

## 主证明

- [平方和带宽比的极限](proofs/toeplitz-sos-threshold-selection.zh-CN.md)
- [PDF](pdf/toeplitz-sos-threshold-selection.zh-CN.pdf)

## 配套证明

- [最优对偶的边界恒等式](proofs/toeplitz-optimizer-boundary-identities.zh-CN.md)
- [增加两条边界对角线](proofs/toeplitz-two-label-extension.zh-CN.md)
- [连续乘子的带宽单侧导数](proofs/toeplitz-bandwidth-shape.zh-CN.md)
- [此前的阈值界与可终止区间搜索](proofs/threshold-location/toeplitz-threshold-location.zh-CN.md)
- [连续变分定理](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-sos-bandwidth-limit.zh-CN.md)
- [迹范数紧性与最优值可达性](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-dual-compactness.zh-CN.md)
