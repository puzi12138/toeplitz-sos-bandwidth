# Toeplitz 带宽与平方和

[English](README.md) · **简体中文**

对实 $`n`$ 阶 Toeplitz 矩阵，记 $`b_{\rm SOS}(n)`$ 为使 Böttcher–Wenzel 多项式能表示成对角线系数的实多项式平方和的最大半带宽。

研究稿证明 $`b_{\rm SOS}(n)/n`$ 无条件收敛。极限是连续变分乘子 $`\gamma(a)`$ 首次达到一的带宽比。若乘子在某个正长度区间上恒为一，则在每个固定的区间内部比例上，采样构造的 Plücker 对偶都会在所有充分大的整数阶排除平方和表示。其归一化目标值高于一，差值为 $`n^{-2}`$ 阶。

极限严格大于 0.960096。一个有限维角部限制给出了另一个严格小于 1 的显式上界。两项推导均附精确整数证书，极限的精确值仍待确定。[阈值上下界与证书](proofs/threshold-location/toeplitz-threshold-location.zh-CN.md)

单位水平集的长度及其端点处的有限阶符号仍待确定。

## 主证明

- [平方和带宽比的极限](proofs/toeplitz-sos-threshold-selection.zh-CN.md)
- [PDF](pdf/toeplitz-sos-threshold-selection.zh-CN.pdf)

## 配套证明

- [最优对偶的边界恒等式](proofs/toeplitz-optimizer-boundary-identities.zh-CN.md)
- [增加两条边界对角线](proofs/toeplitz-two-label-extension.zh-CN.md)
- [连续乘子的带宽单侧导数](proofs/toeplitz-bandwidth-shape.zh-CN.md)
- [连续变分定理](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-sos-bandwidth-limit.zh-CN.md)
- [迹范数紧性与最优值可达性](https://github.com/puzi12138/math-research/blob/fe8c9095741569eaac181cf0b435b663b1ca1d0f/proofs/toeplitz-dual-compactness.zh-CN.md)
