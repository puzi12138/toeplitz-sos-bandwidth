# 实 Toeplitz 平方和带宽极限的严格有理区间

[English](README.md) · **简体中文**

设 $`b_{\rm SOS}(n)`$ 为 $`n`$ 阶实 Toeplitz Böttcher–Wenzel 多项式在原系数下仍是平方和的最大半带宽。记 $`\gamma(r)`$ 为带宽比例 $`r`$ 的连续最小平方和乘子，乘数一对应原系数。已证 $`b_{\rm SOS}(n)/n\to a_-=\sup\{r:\gamma(r)\lt 1\}`$。下面直接给出一对已算出的严格有理端点。

```math
0.99218841\lt a_-\lt U,\qquad U=1-2^{-(2^{326}+335)} .
```

因此 $`a_-`$ 属于宽 $`0.00781159`$ 的十进制区间 $`(0.99218841,1)`$。更容易记的区间为 $`(127/128,1)`$，宽 $`1/128=0.0078125`$。严格上端 $`U`$ 与一的距离极小。极限的精确值和正长度单位水平区间是否存在仍未确定。[原极限定理](../toeplitz-sos-threshold-selection.zh-CN.md)

## 在 $`127/128`$ 处检验原乘子

该比例的深度转移由一张分段表和一个有理权重函数确定。混合块的严格余量可用于扩张带宽。[深度转移完整证明](depth-transfer.zh-CN.md)

令 $`c=1/128,\ a=1-c`$，以 $`p=1-|x|\in[c,1]`$ 为标签 $`x`$ 的深度。对从 $`(p,q)`$ 到 $`(p+g,q+g)`$ 的边，保留原项的比例为 $`f=\min(1,\max(p,q)^2/D_g^2)`$，其中 $`D_g`$ 在 29 个间隙区段上取给定值，$`D_g=\infty`$ 时取 $`f=0`$。其余部分用四标签 Plücker 恒等式改写为一个定和混合项和一个同号交叉项。这个恒等式保证修正 Gram 在所有可分解楔上仍等于原多项式。[转移参数](../../code/rational-bracket/depth127/profile-127-128-coarse.json)

固定 $`g`$ 的同号交叉核非负。在 $`D_g`$ 恒定的区段内增大 $`g`$，积分域收缩，分子不增，分母不减。各段左端的整数 Schur 检验给出共同范数上界 $`255/256`$。混合块以 $`s=p+q,\ d=|p-q|`$ 为坐标，选择正的 Schur 权 $`\sqrt{pq}\,z(s,d)`$。双线性函数 $`z`$ 来自有符号的矩形网格数据。六个域外负节点会影响边界插值，物理三角形上已另证 $`z\ge124943`$。[整数纯块检验](../../code/rational-bracket/depth127/verify_pure.py) · [原始权重表](../../code/rational-bracket/depth127/weights-127-128.json) · [几何与正权复核](../../code/rational-bracket/check_mixed_rows.py)

记两项精确行积分之和为 $`\mathcal I(s,d)`$，取

```math
P(s,d)=\frac{9999}{10000}(s^2-d^2)z(s,d)-\mathcal I(s,d).
```

一旦各积分断点的顺序固定，长度核是一次式，转移比例至多二次，插值权至多二次。按仿射端点积分后，$`P`$ 在每个源三角形上总次数至多六。全部换序直线均落在三角边上。用 28 个有理重心节点的数据还原六次 Bernstein 系数，以有符号整数区间算术向外取整。129,032 个三角形的复算给出每个系数均至少为 $`\mu=10420266960/629145600`$。Bernstein 基函数非负且和为一，故处处 $`P\ge\mu`$。[行积分证明](../../code/rational-bracket/depth127/row-evaluation.en.md) · [分片证明](depth-transfer.zh-CN.md) · [全域检验](../../code/rational-bracket/depth127/verify_triangles.py)

还可用同一基底精确计算度量多项式 $`W=(s^2-d^2)z`$ 的系数。全部 $`129032\cdot28=3612896`$ 个 $`W_i`$ 均为正。将每个 $`P_i`$ 的外取整下界除以对应的 $`W_i`$，最小商为 $`\delta=2968061191/160186779234560`$。逐系数比较给出 $`P\ge\delta W`$。因此混合块的行商至多为 $`9999/10000-\delta`$，比同号块的 $`255/256`$ 略大。这份修正 Gram 的共同上界为

```math
\gamma(a)\le\beta=\frac{20020974061930693}{20023347404320000}\lt 1.
```

不作逐系数除法也有一个独立的较粗核对。对每个与物理域相交的粗格 $`(i,j)`$，用 $`((i+1)^2-j^2)/128^2`$ 乘其四角权重最大值，可得 $`W\le59844097137/1024`$。结合 $`P\ge\mu`$ 即给出共同上界 $`6382730215169747/6383370361280000`$。[逐系数认证](depth-transfer.zh-CN.md) · [整数实现](../../code/rational-bracket/depth127/VerifyNormalizedTriangles.cs)

## 将同一修正移到较宽的带上

取 $`r\gt a`$，置 $`t=r/a,\ \alpha=1-1/t\lt \min(c,1/4)`$。每个旧深度 $`x`$ 对应新深度 $`t(x-\alpha)`$，其互补深度为 $`t(1-x)`$。每条新边沿用旧边对应的转移比例，间隙和两个起始深度同时作此换元。在一维纤维中，积分测度贡献 $`t`$，长度分子贡献 $`t`$，四个深度的平方根分母共贡献 $`t^2`$。三类核的这一归一化相同。

记 $`m,L`$ 为四深度 $`p,q,p+g,q+g`$ 的最小值和最大值，令 $`h(x)=x/(x-\alpha)`$。其余两个深度之和为 $`m+L`$。由 $`\log h`$ 的凸性，四个 $`h`$ 值乘积的平方根至多为 $`h(m)h(L)`$。所以新旧非负核的比值至多为

```math
\frac{\min(m-\alpha,1-L)}{\min(m,1-L)}h(m)h(L)
\ \le\ h(c)h(a+\alpha)
=1+\frac{\alpha}{a(c-\alpha)} .
```

当 $`L\le1-m`$ 时首式等于 $`h(L)`$。当 $`1-m\lt L\lt 1-m+\alpha`$ 时，它等于 $`m h(L)/(1-L)`$，随 $`L`$ 递增，因为 $`L\ge1/2`$ 且 $`L^2\gt \alpha`$。越过 $`1-m+\alpha`$ 后它等于 $`h(m)h(L)`$，随 $`L`$ 递减。对 $`m\le(1+\alpha)/2`$，过渡点的乘积为 $`1+\alpha/[(m-\alpha)(1-m)]`$，在 $`m\ge c`$ 的这段上至多取 $`m=c`$ 时的值。其余的 $`m`$ 给出至多 $`h((1+\alpha)/2)^2`$，也满足同一上界。$`L=1`$ 处新旧长度都为零。对非负核逐点比较再取范数，得到 $`\gamma(r)\le\beta(1+\alpha/[a(c-\alpha)])`$。

解这个上界等于一的方程，可得

```math
a_-\ \ge\ \frac{a(a+\beta c)}{a^2+\beta(1-a^2)}
=\frac{325499233990142478011}{328061918670069606715}
=0.99218841159523\ldots .
```

在开头采用的有理点 $`r=0.99218841`$ 处，乘子上界为 $`50456075830603144451127463/50456086297339151153504000\lt 1`$。连续性使 $`a_-\gt r`$。[端点有理复算](../../code/rational-bracket/depth127/verify_dilation.py) · [拉伸复核](depth-transfer.zh-CN.md)

## 有限阶平方和

对每个 $`n\ge10^{12}`$ 和 $`0\le b\le\lfloor127n/128\rfloor`$，原多项式均为平方和，且有限阶乘子满足 $`\gamma_{n,b}\le9999/10000`$。离散核是相应连续纤维核的 $`1/n`$ 倍。两条混合纤维沿深度方向的零延拓函数总变差分别不超过 $`415\cdot1012824566`$。用格点和代替积分，未归一化行分子的总误差小于 4，由 $`\mu\gt 16`$ 吸收。同号块中每个长度 $`1/16384`$ 的半开格至多含 $`\lceil n/16384\rceil`$ 个格点。这给出同一有限阶乘子上界。[有限阶证明](depth-transfer.zh-CN.md)

## 严格上端及适用范围

在正、负两侧分别限制到有限维实多项式剖面。若 $`U`$ 处存在乘数一的正 Gram，Cayley 变换后的真实核给出的 52 个 Taylor 系数必组成半正定 Hermitian Gram。显式整数向量对固定核的二次型值为 $`-160853`$，投影、截断和解析延拓产生的合计误差小于 $`131072`$。严格负值排除该有限限制上的正 Gram，得到 $`\gamma(U)\gt 1`$。连续性便给出 $`a_-\lt U`$。52 是测试系数的个数。[上界证明](corner-taylor.zh-CN.md) · [整数检验](../../code/rational-bracket/verify_corner_jet.py)

在 $`a\ge0.9894`$ 时，若转移比例只取决于间隙，且所有同号块都受乘数一控制，则一个固定的混合测试值至少为 $`1.0005`$。上述 $`127/128`$ 的证书使用了两个起始深度。这个障碍刻画了转移方式的限制。[间隙转移障碍](gap-only.zh-CN.md)

## 复算

从仓库根目录运行以下命令。三角形检验使用 Windows 自带的 64 位 .NET Framework C# 编译器，Python 部分只需标准库。第二条命令同时检验全域混合行和归一化余量。

三角形检验的余量下界，以及用该下界推导有限阶带宽界的计算，见[中文复核记录](../../code/rational-bracket/depth127/verification.zh-CN.md)。

~~~powershell
python -B code/rational-bracket/depth127/verify_pure.py code/rational-bracket/depth127/profile-127-128-coarse.json
python -B code/rational-bracket/depth127/verify_triangles.py code/rational-bracket/depth127/profile-127-128-coarse.json code/rational-bracket/depth127/weights-127-128.json --normalized --jobs 6
python -B code/rational-bracket/depth127/verify_dilation.py code/rational-bracket/depth127/weights-127-128.json
python -B code/rational-bracket/verify_corner_jet.py
~~~
