# Toeplitz 角部核与低维平方和定理

[English](background.md) · **简体中文** · [三乘五定理](README.zh-CN.md)

本文节选自《Toeplitz 平方和带宽问题的角部见证》，保留三乘五定理所用的角部模型、此前的维数界和截断截面估计。

对实带状 Toeplitz 矩阵考察四次型
```math
2(\|X\|_F^2\|Y\|_F^2-\langle X,Y\rangle_F^2)-\|[X,Y]\|_F^2 .
```
角部限制将矩阵写为两个互不重叠的反对角 Hankel 块。正负两侧可各选一个实剖面空间，每个剖面可同时指定多条对角线的系数。在指定截断带的有限维限制上，严格非平方和见证能从上方约束允许带宽。本文的可行对偶是外平方上的半正定迹类算子，它与所有在简单楔上恒为零的有界 Gram 关系的迹配对均为零。若与原系数差式的迹配对为负，便排除了半正定 Gram 表示。

带宽极限的已证严格界包含 $`0.99218841 \lt a_- \lt 1`$。[带宽区间](../rational-bracket/README.zh-CN.md) · [Zhu 与 Nie 的全宽结果](https://arxiv.org/abs/2610.08980v3)

## 角部模型与低维定理

设 $`I`$ 是正半轴内的一个紧区间。取实原始深度空间 $`\mathcal H=L^2(I,t\,dt)`$ 的正负两份，并将剖面在区间外补零。角部算子以 $`H_f(u,v)=f(u+v)`$ 为两个反对角 Hankel 块。角部 Böttcher–Wenzel 差式的一半是外积范数平方减半个交换子 Hilbert–Schmidt 范数平方。保留偏移量的绝对值均至少为 $`1/2`$ 时，深度缩放将连续 Toeplitz 限制化为这个模型。离散角部深度 $`1,\ldots,\lfloor n/2\rfloor`$ 也有同一组公式，原始核取计数测度，系数范数平方为 $`\sum_j j f_j^2`$。

**定理一。** 在正负两侧分别取任意有限维实剖面空间 $`E_+,E_-\subset\mathcal H`$。若满足下列任一条件，则 $`E_+\oplus E_-`$ 上原系数的角部差式是实多项式平方和。

- 某一侧的剖面维数至多为二。
- 两侧的剖面维数都至多为四。

离散角部也满足该定理。若连续深度在 $`I=[\varepsilon,H]`$，定理所覆盖的剖面空间都容许同一个乘子 $`1-(\varepsilon/H)^2/64`$。对离散深度 $`C,\ldots,H`$，可取乘子 $`1-\lfloor C/2\rfloor^2/(16H^2)`$。因而角部非平方和见证在两侧都至少需要三个实剖面，并且某一侧至少需要五个。两侧剖面空间可以不同。

## 角部转移和截面估计

在连续 Toeplitz 模型中置 $`L=2H`$。物理区间的前半段用 $`u=Lx`$ 作坐标，后半段用反向坐标 $`v=L(1-y)`$。两处之间负偏移的深度为 $`(u+v)/L`$。将核 $`L f(L(1-|x-y|))`$ 经过两段的等距变量替换，得到角部 Hankel 元 $`f(u+v)`$。同一半区间中的偏移绝对值小于 $`1/2`$，相应块为零。正偏移同理给出另外一个 Hankel 块。离散 $`n`$ 阶模型中，保持前 $`\lfloor n/2\rfloor`$ 个矩阵坐标的顺序，并反转最后 $`\lfloor n/2\rfloor`$ 个。两个角块即具有 Hankel 元 $`f_{i+j+1}`$，其中 $`i,j`$ 从零编号。若 $`n`$ 为奇数，中间未配对的位置给出零行、零列。

两侧纯楔采用相反定向。完成全部 Plücker 转移后，混合块为 $`B=I-U`$，纯块为
```math
\begin{pmatrix}I&K_{+-}\\K_{-+}&I\end{pmatrix},
```
其中 $`K_{+-}`$ 来自公共深度空间上的同一个核 $`K`$。在混合自然 Gram 中，两对深度具有相同的有符号差，核长等于四深度的最小值。一条连接 $`(p,q)`$ 和 $`(p+h,q+h)`$ 的边，按 Plücker 关系变为连接 $`(p,q+h)`$ 和 $`(p+h,q)`$ 的混合乘积，再加上一个在所选定向下带负号的纯乘积。新的混合配对定和，两个纯配对则有共同间隙 $`h \gt 0`$。核的四个深度和变换的纤维 Jacobian 均保持，因此差式的纯交叉块为 $`+K_{+-}`$。离散情形的混合对角项保留在原处。[角部 Gram 与正规形](../threshold-location/selection-explicit-corner.zh-CN.md)

混合算子 $`U`$ 是定和核的压缩。和为 $`s`$ 时，未归一化的核长为 $`\min(x,s-x,y,s-y)`$。对 $`0 \lt y \lt s`$ 积分，利用层表示 $`\int_0^{\min(x,s-x)}{\bf1}_{[r,s-r]}(y)\,dr`$，得到 $`x(s-x)`$，即定和行上的密度。由 $`2u(x)u(y)\le u(x)^2+u(y)^2`$ 及对称性得 $`U\preceq I`$，层表示也给出 $`U\succeq0`$。截断再压缩仍保留这两个界。

实纯楔 $`\xi`$ 对应的公共二次型为
```math
K[\xi,\xi]=\int_0^\infty\!\int_0^\infty\!\int_0^\infty
 \min(x,y)\,\xi(x,x+g)\xi(y,y+g)\,dx\,dy\,dg .
```
由 $`\min(x,y)=\int_0^\infty{\bf1}_{r \lt x}{\bf1}_{r \lt y}\,dr`$ 可见 $`K\succeq0`$。对于 $`\xi=f\wedge g_0`$，物理交换子在上对角线上的核是
```math
[H_f,H_{g_0}](u,u+h)=\int_u^\infty \xi(x,x+h)\,dx .
```
下对角线的核是它的负转置。代入 Hilbert–Schmidt 范数得到
```math
K[f\wedge g_0,f\wedge g_0]
=\tfrac12\|[H_f,H_{g_0}]\|_{\rm HS}^2
\le \|f\wedge g_0\|^2 .
```
为证明不等式，先减去 $`g_0`$ 在 $`f`$ 方向的投影。在自伴 $`H_f`$ 的正交特征基上，交换子逐项乘以 $`\lambda_i-\lambda_j`$。使用 $`(\lambda_i-\lambda_j)^2\le2\sum_k\lambda_k^2`$ 及 $`\|H_f\|_{\rm HS}=\|f\|_{\mathcal H}`$ 即可。上述积分公式先对有界剖面成立，再由有界性与稠密性延伸。在固定间隙上，归一化核至多为 $`1/\max(x,y)`$，取权 $`x^{-1/2}`$ 得 Schur 界四。对离散角部，定和行的层计数为 $`\sum_{r=1}^{\min(x,s-x)}(s-2r+1)=x(s-x)`$。物理 Hankel 核是 $`H_f(i,j)=f_{i+j+1}`$，$`i,j\ge0`$，交换子上对角线对 $`x\ge u+1`$ 的 $`\xi(x,x+h)`$ 求和，由此得到同一个最小值核。

## 两个维数条件

设 $`\dim E_+=2`$，取该侧纯楔空间的单位生成元 $`\xi`$。令另一侧的二形式为 $`k(w)=K[\xi,w]`$。由 $`K`$ 的正半定性及简单楔的截面界，
```math
|k(f\wedge g)|^2\le K[\xi,\xi]K[f\wedge g,f\wedge g]\le\|f\wedge g\|^2.
```
定义实斜对称映射 $`J`$ 使 $`k(f\wedge g)=\langle Jf,g\rangle`$。取单位 $`f`$ 时 $`Jf\perp f`$，以平行于 $`Jf`$ 的单位 $`g`$ 检验，得 $`\|J\|\le1`$。把交替四形式 $`\frac12 k\wedge k`$ 所对应的 Gram 关系记为 $`E`$，则对生成楔有
```math
(k\otimes k-\bigwedge^2J)[a\wedge b,c\wedge d]
=k(a,b)k(c,d)-k(a,c)k(b,d)+k(a,d)k(b,c)
=E[a\wedge b,c\wedge d].
```
因此在另一侧纯对角块加上 $`E`$ 后，对角块为 $`1,I+E`$ 且交叉行为 $`k`$ 的矩阵，其 Schur 补是 $`I+E-k\otimes k=I-\bigwedge^2J`$。由于 $`\bigwedge^2J`$ 自伴且范数至多 $`\|J\|^2\le1`$，所得纯块正半定。若小侧的维数小于二，纯交叉块自然消失。小侧在负侧时同理。

设两侧的维数至多为四。在任一侧，$`A=I-K_{\bullet\bullet}`$ 在简单楔上非负。维数至多三时所有二向量都是简单楔。维数四时选取一个定向，在二向量上用 Hodge 星 $`J_*=*`$。实斜对称矩阵的正交标准形把二向量写为 $`r e_1\wedge e_2+s e_3\wedge e_4`$，因而简单楔恰是满足 $`\langle J_*w,w\rangle=0`$ 的二向量。

取 $`J_*[x,x]=1`$、$`J_*[y,y]=-1`$，这两个向量的 $`J_*`$ 配对矩阵迹为零。对 $`x,y`$ 作二维实旋转，可使旋转所得的 $`x',y'`$ 同时满足 $`J_*[x',x']=J_*[y',y']=0`$。旋转保持二次型值的和，且 $`A[x',x'],A[y',y']\ge0`$，故对所有归一化的 $`x,y`$ 有 $`-A[x,x]\le A[y,y]`$。因此左侧下界的上确界不超过右侧上界的下确界，两者均有限。取其间的任意 $`\tau`$，便有 $`A+\tau J_*\succeq0`$。$`J_*`$ 的配对等于定向四维体积，故 $`\tau J_*`$ 给出允许的纯 Gram 修正。

两侧分别选得交替四形式修正 $`E_\bullet`$，使 $`I+E_\bullet-K_{\bullet\bullet}\succeq0`$。此时的纯块为
```math
\begin{pmatrix}I+E_+-K_{++}&0\\0&I+E_--K_{--}\end{pmatrix}
 +\begin{pmatrix}K_{++}&K_{+-}\\K_{-+}&K_{--}\end{pmatrix}.
```
第二项对应公共深度空间上的 $`K[\xi_++\xi_-,\xi_++\xi_-]`$，其中将两侧纯楔坐标识别为共同深度空间中按递增顺序定向的二向量，原负侧的相反定向已计入交叉块。因此即使两个剖面空间不同，第二项也正半定。两项之和正半定，混合块仍为 $`B\succeq0`$。作实 Gram 分解即得定理一。

## 截断深度的统一余量

取 $`I=[\varepsilon,H]`$，其中 $`\varepsilon \gt 0`$。若 $`x,s-x\in I`$，截断后的定和行至少删去 $`0 \lt y \lt \varepsilon`$ 和 $`s-\varepsilon \lt y \lt s`$ 两端。两端不相交，合计删去的原始核质量为 $`\varepsilon^2`$。加权行商至多为 $`1-\varepsilon^2/[x(s-x)]\le1-(\varepsilon/H)^2`$。

为估计纯块截面，取原始深度空间中的正交归一剖面 $`f,g`$，令 $`A=H_f,B_1=H_g`$。两个物理算子均自伴，Hilbert–Schmidt 范数均为一。取到 $`L^2(0,\varepsilon/2)`$ 的投影 $`P`$。两个物理坐标之和小于最浅允许深度，故 $`PAP=PB_1P=0`$。另一方面，
```math
\|PA\|_{\rm HS}^2=\frac{\varepsilon}{2}\int_\varepsilon^H |f(t)|^2\,dt
\ge \rho:=\frac{\varepsilon}{2H}.
```

令 $`\delta=1-\frac12\|[A,B_1]\|_{\rm HS}^2`$。以下证明 $`\delta\ge\rho^2/16`$。因 $`\rho\le1/2`$，只需考虑 $`\delta \lt 1/64`$。特征基估计给出 $`A`$ 的最大和最小特征值 $`a \gt 0,-b \lt 0`$，及对应单位特征向量 $`u,v`$，满足 $`(a+b)^2\ge2(1-\delta)`$。平方差大于一，要求两个特征值符号相反。由 $`(a+b)^2\le2(a^2+b^2)`$，其余特征值平方和至多为 $`\delta`$。令 $`A_0=(uu^T-vv^T)/\sqrt2`$，则 $`\|A-A_0\|_{\rm HS}^2=2-\sqrt2(a+b)\le2\delta`$。

除 $`u,v`$ 之间的两个有序位置以外，所有特征值平方差除以二均至多为 $`(1+\sqrt\delta)^2/2 \lt 3/4`$。记 $`h=\langle u,B_1 v\rangle`$，有
```math
1-\delta\le2|h|^2+\tfrac34(1-2|h|^2).
```
令 $`B_0=\operatorname{sgn}(h)(uv^T+vu^T)/\sqrt2`$，则 $`\|B_1-B_0\|_{\rm HS}^2=2-2\sqrt2|h|\le8\delta`$。利用 $`A,B_1`$ 的压缩为零，得到
```math
\tfrac12(\|Pu\|^2+\|Pv\|^2)^2
=\|PA_0P\|_{\rm HS}^2+\|PB_0P\|_{\rm HS}^2\le10\delta .
```
其中涉及 $`\langle Pu,Pv\rangle^2`$ 的项展开后相消。由 $`u,v`$ 正交，$`\|PA_0\|_{\rm HS}^2=(\|Pu\|^2+\|Pv\|^2)/2`$。从而
```math
\|PA\|_{\rm HS}\le5^{1/4}\delta^{1/4}+\sqrt{2\delta}\le2\delta^{1/4}.
```
最后一步使用 $`\delta \lt 1/64`$。结合前面的行能量下界即得 $`\delta\ge\rho^2/16`$，故对所有正交归一剖面有 $`K[f\wedge g,f\wedge g]\le1-(\varepsilon/H)^2/64`$。

令 $`\lambda=1-(\varepsilon/H)^2/64`$。此时 $`\lambda I-U\succeq0`$。四维证明中在两侧均用 $`\lambda I-K_{\bullet\bullet}`$。单行证明的 $`k`$ 在单位简单楔上的模至多为 $`\lambda`$，对 $`k/\lambda`$ 作同一构造，再将所得矩阵乘以 $`\lambda`$。得到所述连续模型的统一上界。

对离散深度 $`C,\ldots,H`$，令 $`P`$ 投影到从零开始编号的前 $`k=\lfloor C/2\rfloor`$ 个物理位置。因 $`i+j+1\le2k-1 \lt C`$，两个初始块仍为零。逐行能量公式给出 $`\|PA\|_{\rm HS}^2=k\sum_{t=C}^H|f_t|^2\ge k/H`$。同一证明得到截面余量至少为 $`k^2/(16H^2)`$，包含 $`k=0`$ 时的非严格界。混合定和行删去了 $`y=1,\ldots,C-1`$ 及其反射，合计损失核质量 $`C(C-1)`$。因此 $`1-k^2/(16H^2)`$ 也控制 $`U`$。

## 中央折叠下的混合核与纯核

连续模型中以 $`N`$ 记物理区间长度，有限矩阵中以 $`N`$ 记阶数。在允许的定和纤维上，混合折叠核的原始长度是 $`\min(p,s-p,q,s-q)-(s-N)_+`$。最小的补深度是 $`N-s+\min(p,s-p,q,s-q)`$，故折叠在半线核上减去上述常数。被减去的项在该纤维上给出一个秩至多为一的半正定形式。

在共同间隙 $`g \gt 0`$ 上，纯坐标 $`(p,p+g),(q,q+g)`$ 的原始折叠核是 $`\min(p,q,N-p-g,N-q-g)`$。半线核减去折叠核恰为 $`(p+q+g-N)_+`$。这里 $`(x)_+=\max(x,0)`$。[实际 Toeplitz 带上的应用](README.zh-CN.md)
