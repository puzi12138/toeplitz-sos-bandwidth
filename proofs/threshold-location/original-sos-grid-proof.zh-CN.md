# $`24/25`$ 带宽比例处的严格平方和乘数上界

[English](original-sos-grid-proof.md) · **简体中文** · [阈值上下界](toeplitz-threshold-location.zh-CN.md)

设 $`\gamma_{n,b}`$ 是归一化 Toeplitz 系数下使
$`\lambda\|x\wedge y\|^2-\frac12\|[X(x),Y(y)]\|_F^2`$ 成为平方和的最小乘数。
当 $`n\ge300000`$ 且 $`0\le b\le\lfloor24n/25\rfloor`$ 时，有

```math
\gamma_{n,b}\le (1+600/n)\frac{199}{200}\lt \frac{997}{1000}.
```

由已证的连续乘数极限定理可知 $`\gamma(24/25)\le199/200`$。因此上述各阶至少允许
$`\lfloor24n/25\rfloor`$ 的平方和带宽。

## 用 Plücker 关系改写 Gram 矩阵

非零偏移 $`|i|`$ 对应深度 $`r=n-|i|`$。正、负两族的深度均在
$`[n-b,n-1]\cap\mathbb Z`$，可以在较大区间 $`[\lceil n/25\rceil,n-1]\cap\mathbb Z`$
上统一估计。设 $`t(r,s)=\min(r,s,n-r,n-s)`$，记归一化异号楔为 $`W_{rs}`$。
交换子的 Gram 元素如下。核的推导见[平方和带宽的极限定理](../toeplitz-sos-threshold-selection.zh-CN.md)。

```math
H_{(r,s),(p,q)}
=\frac{\min(t(r,s),t(p,q))}{\sqrt{rspq}}\,
\mathbf1_{\{r-s=p-q\}}.
```

对每个整数间隔 $`\ell\ge0`$ 取 $`0\le\theta_\ell\le1`$。
对定差块中的非对角项，用 $`\ell\gt 0`$ 的 Plücker 关系

```math
\theta_\ell W_{rs}W_{r+\ell,s+\ell}
=\theta_\ell\bigl(W_{r,s+\ell}W_{r+\ell,s}
                    +U_{r,r+\ell}V_{s,s+\ell}\bigr).
```

$`U,V`$ 分别是正、负两族内部按深度递增排列的同号楔。此时异号部分从单位矩阵减去的矩阵是两个逐项非负的对称矩阵之和，二者的核均为
$`\min(t(r,s),t(p,q))/\sqrt{rspq}`$。一项限于定差类，并乘
$`1-\theta_{|r-p|}`$。另一项限于定和类，并乘 $`\theta_{|r-p|}`$。
重新配对四个深度保持核的最小值和分母。对角项用 $`\theta_0`$ 拆分，两项仍合回原系数。

间隔为 $`\ell\gt 0`$ 的同号部分减去块算子
$`(u,v)\longmapsto(\theta_\ell H_\ell v,\theta_\ell H_\ell u)`$，其中 $`H_\ell`$ 就是间隔为
$`\ell`$ 的原定差块，以两个深度中较小的一个作下标。其核为

```math
\frac{\min(r,s,n-r-\ell,n-s-\ell)}
{\sqrt{r(r+\ell)s(s+\ell)}}.
```

随着 $`\ell`$ 增大，下标范围缩小，分母逐项增大，分子逐项减小。
对逐项非负的对称矩阵，可以把 Rayleigh 商中的向量坐标取绝对值。
这说明 $`\|H_\ell\|`$ 随 $`\ell`$ 非增，也表明该范数等于最大特征值。
于是对应同号块的范数为 $`\theta_\ell\|H_\ell\|`$。

## 整数网格上的行上界

取 $`H=300,\ P=24,\ J=288,\ K=576,\ R=10^{10}`$。给每个异号楔标记半开网格

```math
j=\left\lfloor H|r-s|/n\right\rfloor,\qquad
k=\left\lfloor H(r+s)/n\right\rfloor-P .
```

由 $`r+s\ge 2n/25+|r-s|`$ 和 $`r+s+|r-s|=2\max(r,s)\lt 2n`$ 可知
$`0\le j\lt J,\ j\le k\lt K-j`$。在每个有效格定义

```math
T_{jk}=\min(P+k+1,2H-P-k)-j,\qquad
a_{jk}=\left\lceil\frac R{(P+k)^2-(j+1)^2}\right\rceil.
```

写 $`d=|r-s|/n,\ \sigma=(r+s)/n`$，则
$`t(r,s)/n=(\min(\sigma,2-\sigma)-d)/2`$ 且 $`rs/n^2=(\sigma^2-d^2)/4`$。
因此 $`t(r,s)\le nT_{jk}/(2H)`$，而
$`rs\ge n^2((P+k)^2-(j+1)^2)/(4H^2)\gt 0`$。

取在有效格严格为正、其余为零的数组 $`w_{jk}`$，并设 $`v_{rs}=w_{jk}/\sqrt{rs}`$。
矩阵中来自目标格 $`(j',k')`$ 的一项作用在 $`v`$ 上，再除以 $`(rs)^{-1/2}`$，至多是其转移系数乘

```math
\frac{2H}{nR}\min(T_{jk},T_{j'k'})a_{j'k'}w_{j'k'}.
```

在定差类，原始深度和以步长二变化，每个和格至多容纳 $`n/(2H)+1`$ 项。
在定和类，分别按定差的正负拆成两支。在每支上，绝对差也以步长二变化，因此同一计数界适用。
把零差同时计入两支给出上界。于是求和共同带来的阶数因子为 $`1+2H/n`$。

特别地，格 $`j`$ 中任一实际间隔的未修改定差块，其行包络为

```math
(D_jw)_k=\frac1R\sum_{i=j}^{K-1-j}\min(T_{jk},T_{ji})a_{ji}w_i,
```

外乘 $`1+2H/n`$。程序在这一维数组上做十二次整数迭代，每步逐项向上取整
$`D_jw`$。将最后一步除以前一步的正向量，取最大行商 $`B_j`$。
Schur 不等式给出 $`\|H_\ell\|\le(1+2H/n)B_j`$，其中整数间隔 $`\ell`$
的格为 $`j`$。

将 $`\theta_\ell`$ 定为 $`\ell/n`$ 的非减阶梯函数。首个变化点下标为 $`q=0`$，后续取
$`q+\lceil(q+P)/9\rceil`$。在 $`q/H`$ 起，将 $`(74/100)/B_q`$ 向下取到
$`1/M`$ 的整数倍，$`M=10^4`$，并以 1 截断。程序对得到的非减水平 $`\theta`$
精确核对 $`\theta B_q\le74/100`$。若 $`\ell/n\ge q/H`$，则在 $`n\ge H`$ 时，
$`\ell_0=\lceil qn/H\rceil`$ 落在第 $`q`$ 格。由间隔单调性
$`\|H_\ell\|\le\|H_{\ell_0}\|`$，因此各同号块范数至多为
$`(1+2H/n)(74/100)`$。

## 异号部分的精确检验

记最后一个水平为 $`\theta_{\max}`$，正变化点 $`q`$ 处的跳高为 $`\Delta_q`$。
在定差类，标准化的间隔 $`|r-p|/n`$ 等于标准化深度和的距离的一半。
如果和格 $`k,i`$ 满足 $`|i-k|\ge2q+1`$，该间隔超过 $`q/H`$。
所以定差部分作用于 $`w`$ 的行包络在外乘阶数因子前为

```math
(Aw)_{jk}=\frac1R\sum_{i=j}^{K-1-j}
\min(T_{jk},T_{ji})a_{ji}w_{ji}
\left(1-\theta_{\max}
+\sum_q\Delta_q\mathbf1_{\{|i-k|\le2q\}}\right).
```

在定和类，标准化间隔等于标准化带符号深度差的距离的一半。
相对源格，符号相同的分支用两个绝对差之差的绝对值，符号相反的分支用它们的和。
同符号分支在 $`|i-j|\le 2q-1`$ 时，异符号分支在 $`i+j\le 2q-2`$ 时，
间隔都严格小于 $`q/H`$。每当其中一个条件成立，就可从相应分支的最大转移系数取掉这个跳高。
定和部分的行包络于是为

```math
(Bw)_{jk}=\frac1R\sum_{i=0}^{\min(k+1,K-k)-1}
\min(T_{jk},T_{ik})a_{ik}w_{ik}
\left(2\theta_{\max}
-\sum_q\Delta_q\left[
\mathbf1_{\{|i-j|\le2q-1\}}+\mathbf1_{\{i+j\le2q-2\}}
\right]\right).
```

程序从各有效格的 $`10^{15}`$ 出发，做九次迭代
$`w\mapsto\lceil Aw\rceil+\lceil Bw\rceil`$，在第十次精确核对

```math
\lceil Aw\rceil+\lceil Bw\rceil\le(199/200)w
```

在正数组的全部 83232 个有效格上成立。程序用整数和有理数计算 13 个正跳点及各项系数。
定差行用中央区间
$`\min(P+i+1,2H-P-i)\ge\min(P+k+1,2H-P-k)`$ 的前缀和计算核中最小值，
定和行则沿着 $`i\le j`$ 分段。

由此，异号部分减去的非负对称矩阵 $`N`$ 满足
$`Nv\le(1+2H/n)(199/200)v`$，其中 $`v\gt 0`$。将
$`2|x_i x_j|\le(v_j/v_i)x_i^2+(v_i/v_j)x_j^2`$ 逐项用于二次型即得 Schur 范数界。
把异号与同号界合起来，零偏移相关的楔保持单位块，因而得到所需的正半定 Gram 矩阵。

中心系数对应 (I/sqrt n)，它与每个移位矩阵的交换子为零。半交换子 Gram
中涉及中心标签的楔行与楔列因而全为零。上述修正只用非中心标签，故完整乘数
Gram 等于非中心修正块与中心楔上的 (lambda I) 的直和。取 (lambda=1)
即得原系数下的平方和。

[整数网格核验程序](../../code/verify_original_sos_grid.py)。

## 半开网格的有限阶改进

行计数中的每格都是半开区间。长度为 $`n/H`$ 的半开区间在步长为二的格点上至多含 $`\lceil n/(2H)\rceil`$ 个点。对每个定差行的和以及每个定和行的两个差的符号分支应用该计数。纯交叉块的比较仍使用 $`n\ge H`$，从而 $`\ell_0=\lceil qn/H\rceil`$ 落在第 $`q`$ 个间隔格。其余比较及 83,232 格的整数证书均保持原式。因此两种块的格点因子至多为 $`600\lceil n/600\rceil/n`$，有

**(1)**

```math
\gamma_{n,b}\le
\frac{600\lceil n/600\rceil}{n}\,\frac{199}{200}
\qquad
(n\ge 300,\ 0\le b\le\lfloor24n/25\rfloor).
```

特别地，对每个正的 600 倍数，乘子至多为 $`199/200`$。若 $`n=600k+t`$ 且 $`1\le t\le599`$，式 (1) 的右端至多为一，当且仅当 $`t\ge597-3k`$。在 $`k=198`$ 时需 $`t\ge3`$，在 $`k\ge199`$ 时所有这些余数均满足不等式。因此每个整数 $`n\ge118803`$ 都有 $`b_{\mathrm{SOS}}(n)\ge\lfloor24n/25\rfloor`$。

## 保留对角标签的换阶比较

取 $`a_0=24/25`$。固定 $`a_0\le r\lt 1`$ 并取 $`b/n\to r`$。令 $`N=\max(n,\lceil b/a_0\rceil)`$，在原阶数 $`n`$ 上对同一组带符号的对角标签沿用阶数 $`N`$ 的转移比例。每个深度 $`t=n-|i|`$ 变为 $`t+N-n`$，而 $`|i|`$ 不变。相等的深度和、深度差以及配对间隔均保留。阶数 $`N`$ 下四个深度与四个偏移绝对值的最小值只能增加。同一标签的新旧深度之比至多为 $`(N-b)/(n-b)`$。

所以阶数 $`n`$ 下的每个改写后的矩阵元素至多为阶数 $`N`$ 下对应元素乘 $`((N-b)/(n-b))^2`$，二次幂来自分母中的四个平方根。定差与定和两部分异号块均逐项非负，同号交叉块也是如此。对 Rayleigh 商取绝对值即可得到同样的范数比较。这里使用了上文显式构造的转移表示。

由于 $`N/n\to r/a_0`$，通过乘数的连续极限得到

```math
\gamma(r)\le\frac{199}{200}\left(\frac{r}{24(1-r)}\right)^2 .
```

右侧在 $`[a_0,24/(24+\sqrt{199/200}))`$ 上严格小于一。更小的带宽比例可直接用单调性及 $`\gamma(a_0)\le199/200`$ 处理。结合[极限定理](../toeplitz-sos-threshold-selection.zh-CN.md)及[显式角部上界](selection-explicit-corner.zh-CN.md)，得到

```math
0.960096\lt
\frac{24}{24+\sqrt{199/200}}
\ \le\ \lim_{n\to\infty}\frac{b_{\rm SOS}(n)}n=a_-
\ \lt \ 1-2^{-(2^{8217}+8218)}.
```

在 $`r=0.960096`$ 处，该比较给出的乘数上界恰为 $`19903980199/19904115200\lt 1`$。代入根式下界时，所得乘数上界等于一。极限在上述区间的具体位置、根式下界是否取等、以及连续乘子等于一的区间长度均未确定。
