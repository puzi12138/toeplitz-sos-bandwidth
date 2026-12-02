# 由 52 个 Taylor 系数给出的 Toeplitz 平方和阈值上界

[English](corner-taylor.md) · **简体中文** · [严格有理区间](README.zh-CN.md)

设 $`\gamma(a)`$ 是半带宽 $`a`$ 的实连续 Toeplitz 平方和乘数。本复核得到

```math
\gamma\!\left(1-2^{-(2^{326}+335)}\right)\gt 1 .
```

取 $`\Omega=2^{304}`$、$`H=2^{30}\Omega=2^{334}`$、$`\varepsilon=2^{-H/256}`$ 及 $`m=128\Omega H`$。使用两个符号副本上深度区间 $`I=[\varepsilon,H]`$ 的实多项式剖面，次数均小于 $`m`$。角部换元 $`t=2H(1-|s|)`$ 把这组剖面放在带宽 $`a=1-\varepsilon/(2H)`$ 内，原始核系数为 $`2Hf(t)`$，归一化系数为 $`\sqrt{2Ht}f(t)`$。使用原角部证明的固定纯块 $`D,K`$、混合块 $`B`$ 与正 Gram 分解。[角部固定块与归一化](../threshold-location/selection-explicit-corner.zh-CN.md)

## 统一的共轭楔估计

令 $`f_z(t)=e^{-zt}`$，将 $`f_z\mathbf 1_I`$ 在 $`L^2(t\,dt)`$ 中投到上述多项式空间得到 $`p_z`$，在 $`I`$ 外仍取零。若 $`\Re z\ge1/128`$，则 $`\|p_z\|\le\|f_z\|\le64`$。截掉的平方范数小于

```math
\varepsilon^2/2+(64H+4096)e^{-H/64}
\le 2\cdot2^{-H/128}.
```

当 $`|z|\le6\Omega`$，前 $`m`$ 项 Taylor 多项式在 $`I`$ 上的误差至多 $`2\cdot4^{-m}`$，因为 $`6e\Omega H/m\lt 1/4`$，其后相邻项之比至多 $`6/128`$。合并后有 $`\|p_z-f_z\|\le2^{-H/512}`$。

假定存在乘数一正 Gram，其纯块因子记为 $`\Gamma_\pm`$，混合因子记为 $`\Gamma_M`$。对实 $`z`$，混合同一系数张量 $`p_z\otimes p_z`$ 的 Plücker 修正为零。因 $`B(f_z\otimes f_z)=0`$ 且 $`0\preceq B\preceq I`$，有

```math
\|\Gamma_M(p_z\otimes p_z)\|
\le 128\|p_z-f_z\|\le 2^{-H/1024}.
```

这个界可用于以 $`[1/128,1/128+4\Omega]`$ 为底边、高 $`4\Omega`$ 的上半矩形。其余边上取 $`2\cdot64^2=2^{13}`$。正弦与双曲正弦的底边屏障在 $`1/64\le\Re z\le2^{12}`$、$`0\le\Im z\le2\Omega`$ 上至少为 $`1/(2048\Omega)`$。正弦因子至少为 $`1/(256\Omega)`$，双曲正弦比大于 $`1/8`$。用共轭得到负虚部情形。于是此区域的混合因子范数至多

```math
2^{13-H/(2^{21}\Omega)}=2^{-499}\lt 1/\Omega.
```

置 $`w=p_z\wedge\bar p_z`$。按四槽复双线性记号，$`(M-B)[\bar p_z\otimes\bar p_z,p_z\otimes p_z]=-E_1[\bar w,w]`$，全交替四形式在 $`[\bar w,w]`$ 消失。因此

```math
\|\Gamma_-(w)\|^2\le
(D-K)[\bar w,w]+\|\Gamma_M(p_z\otimes p_z)\|^2 .
```

当 $`1/64\le\Re z\le2^{12}`$、$`\bigl||\Im z|-\Omega\bigr|\le2^{12}`$，未截剖面的纯固定项至多 $`1/(16(\Re z)^2(\Im z)^2)\le1024/\Omega^2`$。这里四槽替换误差至多 $`20\cdot32^3\,2^{-H/512}\lt 1/\Omega^2`$。故 $`\|\Gamma_-(w)\|\le64/\Omega`$。

## 半圆盘将共轭二元组延拓到独立变量

设 $`Z(u)=(1+u)/(1-u)`$，$`c=1/64`$。对 $`|u|\le1/2`$，有 $`1/3\le\Re Z(u)`$ 和 $`|Z(u)|\le3`$。令 $`v_u=Z(u)-c`$。在右半平面以 $`1-c`$ 为基点，其 Cayley 模为

```math
\left|\frac{v_u-(1-c)}{v_u+(1-c)}\right|
=\left|\frac{u}{1-c+cu}\right|\le64/125=:\beta .
```

对任意两个这样的点 $`v_u,v_v`$，由双曲三角不等式有 $`\rho=\tanh(d(v_u,v_v)/4)\le\beta`$。存在圆盘到右半平面的双全纯等距映射 $`F`$，使 $`F(\rho)=v_u,F(-\rho)=v_v`$。取 $`R=63/64`$。对 $`|\tau|\le R`$，

```math
e^{d(v_u,F(\tau))}
\le\frac{1+\beta}{1-\beta}\frac{1+R}{1-R}
=\frac{189}{61}\,127\lt 394 .
```

右半平面中双曲球的欧氏圆心为 $`x\cosh D+iy`$，半径为 $`x\sinh D`$，其中 $`x+iy`$ 为球心，$`D`$ 为双曲半径。故 $`|F(\tau)|\lt 3+3\cdot394\lt 2^{11}`$。

在右半圆盘 $`|\tau|\lt R,\ \Re \tau\gt 0`$ 上取全纯向量函数

```math
G(\tau)=\Gamma_-\!\left(
p_{c+F(\tau)-i\Omega}\wedge p_{c+\overline{F(-\bar\tau)}+i\Omega}
\right).
```

直径上两参数共轭，故上界为 $`64/\Omega`$。半圆弧上两参数实部至少为 $`c`$，所以用 $`2\sqrt2\,32^2\lt 2^{12}`$ 控制楔因子。直径在 $`\rho`$ 处的调和测度为 $`1-(4/\pi)\arctan(\rho/R)`$。由于 $`\tan(\pi/8)\gt 414/1000`$、$`\tan(\pi/32)\gt 3/32`$，

```math
\rho/R\le4096/7875\lt 8124/15379\lt \tan(5\pi/32) .
```

故调和测度大于 $`3/8`$。两常数原理给 $`\|G(\rho)\|\lt 2^{12}(2^{-6}/\Omega)^{3/8}`$。$`\rho=0`$ 时直径界更强。由于第二个圆盘参数可任取其共轭，此估计覆盖 $`\Gamma_-(p_{Z(u)-i\Omega}\wedge p_{Z(v)+i\Omega})`$ 的每对独立圆盘参数。

## 四变量极化及系数 Gram

记 $`A(u)=p_{Z(u)-i\Omega}`$、$`B_1(u)=p_{Z(u)+i\Omega}`$，并定义 $`\mathcal V(u,v)`$ 为两条 $`\Gamma_\pm(A(u)\wedge B_1(v))/\sqrt2`$ 和 $`\Gamma_M(A(u)\otimes B_1(v))`$ 的直和。令 $`\widetilde{\mathcal V}(s,t)=\overline{\mathcal V(\bar s,\bar t)}`$。双线性极化的四槽顺序为

```math
(P_1,P_2,P_3,P_4)=(B_1(s),A(t),A(u),B_1(v)).
```

由 Plücker 关系，$`E_0`$ 在实对角先出现于纯块，在混合重排时交换中间两槽，以反号精确消去。这个四槽恒等式适用于独立的复圆盘变量。固定项为 $`D+B+\mathbf R(D-K)`$，剩余量为

```math
-\Gamma_-(P_1\wedge P_3)\cdot\Gamma_-(P_2\wedge P_4),
```

其中内积用复双线性延拓。两楔都是异载频，上一节直接使乘积小于 $`2^{24}(2^{-6}/\Omega)^{3/4}=2^{-208.5}`$。

在四个圆周 $`|s|=|t|=|u|=|v|=1/2`$ 上，各未截剖面及其投影的范数至多 $`3/2`$。固定项的四槽替换误差小于 $`128\,2^{-H/512}`$，用到块范数 $`1,1,5`$。未截式中的 $`-2\Delta^{-2}`$ 逐项绝对值至多 $`2\Omega^{-4}`$，因为 $`\Delta`$ 的两因子由同载频配对，模长均至少为 $`\Omega`$。三个误差合计小于 $`2^{-208}`$。

将 $`\mathcal V(u,v)`$ 乘以 $`4/[(1-u)^2(1-v)^2]`$。极化后总倍率的模至多 $`2^{12}`$，规范四圆面误差小于 $`2^{-196}`$。固定主项用 $`Z(s)+Z(u)=2(1-su)/[(1-s)(1-u)]`$ 化为

```math
\frac2{(1-su)^2(1-tv)^2}
+\frac1{(1-st)^2(1-uv)^2}
-\frac1{(1-su)(1-tv)(1-st)(1-uv)} .
```

取 $`s^i t^{i-1}u^jv^{j-1}`$，$`1\le i,j\le52`$。第一项取 $`2i(i+1)\mathbf 1_{i=j}`$，第二项取零，第三项由 $`\min(i,j)`$ 个配法给出 $`-\min(i,j)`$。实际系数矩阵是规范向量函数的这些二元 Taylor 系数的 Hermitian Gram。Cauchy 估计使与固定矩阵的差逐项至多 $`2^{-196}2^{2i-1}2^{2j-1}`$。

以下整数计算给出严格负号，无需数值特征值计算。

```python
w = [1024, 608, 411, 301, 231, 184, 151, 126, 108, 93, 81, 71,
     63, 57, 51, 46, 42, 38, 35, 32, 30, 28, 26, 24, 22, 21,
     20, 18, 17, 16, 15, 15, 14, 13, 12, 12, 11, 11, 10, 10,
     9, 9, 8, 8, 8, 7, 7, 7, 7, 6, 6, 6]
weighted = list(enumerate(w, 1))
value = sum(x*y*(2*i*(i+1)*(i == j)-min(i, j))
            for i, x in weighted for j, y in weighted)
cauchy_weight = sum(x * 2**(2*i-1) for i, x in weighted)
assert value == -160853
assert cauchy_weight**2 < 2**213
assert value + 2**17 < 0
```

从而原正 Gram 的系数矩阵在 $`w`$ 上取严格负值，矛盾。有限维平方和锥闭性令受限乘数严格超过一。所用带宽为 $`1-2^{-H/256}/(2H)=1-2^{-(2^{326}+335)}`$。52 是被检验的 Taylor 系数个数，有限多项式系数空间本身的实维数是 $`2m`$。所用角部 Gram 的有限维形式可见 [Zhu 与 Nie 的第 2.2 节](https://arxiv.org/pdf/2610.08980)。

对于固定主项的连续前若干个一阶角谐波系数，52 正好是首个出现负方向的阶数。写 $`D_{ii}=2i(i+1)`$、$`K_{ij}=\min(i,j)`$，两阵均正定。$`D-K`$ 与 $`K^{-1}-D^{-1}`$ 的正、负及零特征值个数相同，可用 $`K^{-1/2}DK^{-1/2}`$ 的正特征值和各自的倒数验证。$`K^{-1}`$ 的次对角元为 $`-1`$，对角元为 $`2,\ldots,2,1`$。逐阶有理消元验证 1 至 51 阶正定，52 阶有负特征值。此处的首个阶数仅指上述有序测试族。[整数向量与有理消元复算](../../code/rational-bracket/verify_corner_jet.py)
