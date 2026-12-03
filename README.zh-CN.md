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

若从比例 $`x`$ 向右有一段单位水平区间，半带宽 $`\lfloor nx\rfloor`$ 处的**全秩有限阶乘子**为 $`1+c_{\ast}(x)/n^2+o(n^{-2})`$，其中 $`c_{\ast}(x)\ge13\pi^2/128\gt1`$。因此可用两项有限阶检验分别读取端点。两项都将对偶的秩限制在 $`\lceil n^{2/3}\log(n+1)\rceil`$ 以内，通过门槛分别取 $`1+n^{-2}`$ 和 $`1+n^{-1}`$。各自的最大可过半带宽除以 $`n`$ 后分别趋于 $`a_-`$ 和 $`a_+`$，两者之差趋于平台长度。平台长度仍未知，目前没有从有限阶读出该长度的截断误差界。[两项有限阈值](proofs/finite-thresholds/README.zh-CN.md) · [全秩二阶展开](proofs/finite-thresholds/grid-selection.zh-CN.md) · [常数证明](proofs/finite-thresholds/unit-lag-bias.zh-CN.md) · [整数验证程序](code/verify_toeplitz_unit_lag_bias.py)

若 $`a_-\lt a_+`$，存在固定的 $`\rho,\kappa\gt0`$，使每个充分大阶数在 $`\lfloor a_-n-\rho n^{5/7}\rfloor`$ 处都有秩 $`O(n^{2/3})`$、能量至少 $`1+\kappa/n^2`$ 的迹一对偶。若能沿一条完整倍增列证明 $`b_{\rm SOS}(2n)-2b_{\rm SOS}(n)`$ 有单侧 $`O(n^{2/3})`$ 上界，就能排除正长平台。在首个失败带宽处，把奇偶节点分别插值，可用四个有限阶的读数精确检验平台右端。该检验能否在无界阶数列上取得所需符号仍未知。[倍阶增量与有限证书](proofs/doubling/README.zh-CN.md) · [此前的内裁采样证明](proofs/inward-sampling/README.zh-CN.md) · [端点与见证秩定理](proofs/endpoints/README.zh-CN.md)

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
- [连续变分定理](https://github.com/puzi12138/math-research/blob/64275c996aa0649870a0267ac9521937899fa5cb/proofs/toeplitz-sos-bandwidth-limit.zh-CN.md)
- [迹范数紧性与最优值可达性](https://github.com/puzi12138/math-research/blob/64275c996aa0649870a0267ac9521937899fa5cb/proofs/toeplitz-dual-compactness.zh-CN.md)
