# 无零点目录的完整标量有理区间求值

给定精确有理数 $X>1$ 和精确有理精度 $\varepsilon>0$，本实验用有限整数与有理数运算包围完整积分 Mangoldt 余项 $U(X)$，以及完整显式公式给出的归一化标量。对数、欧拉常数、$\pi$、平方根和全部平凡零点修正均有可逐步收紧的有理界；程序不读取零点表，也不依赖某个外部谱尾质量过程最终结束。

本文给出这些界、区间组合及点态停止的完整书面证明。Python 参考实现只用标准库的整数、Fraction 和 isqrt。这是标量算法与精确有理复放材料，不是新的 Lean 分析定理、原生解析证书、内核重放、相位态制备或完整统一理论。直接算术 $U$ 及其区间求值不用 RH；把归一化标量认作临界线谱迹时，才使用下文明确的既有 RH 输入。

## 1. 文件、输入与复放

所有命令从实验仓根目录运行，Python 版本至少为 3.10，无第三方依赖。

| 文件 | 实际用途 |
| --- | --- |
| scalar_intervals.py | 有限有理区间库；下述数学算法的有上限参考实现。 |
| verify_scalar_contract.py | 对实际库及保留参考值的八项合同测试。 |
| write_witnesses.py | 用固定四个输入生成一次新的数学输出；以 exclusive create 创建 witnesses.json。 |
| independent_replay_scalar_witnesses.py | 不导入求值库，独立重算有理界、各阶段与停止条件。 |
| reference.json | 独立参考区间及其来源说明，不是实现的固定精度常数源。 |
| witnesses.json | 保留的历史四例输出，含原时刻、程序摘要、参数与精确端点。 |

### 只读检查保留实例

~~~sh
python3 -I experiments/ch39-omega-research/replay/catalogue-free-scalar/verify_scalar_contract.py
python3 -I experiments/ch39-omega-research/replay/catalogue-free-scalar/independent_replay_scalar_witnesses.py
~~~

保留的四例是 $X=3/2,2,9/4,4$，精度为 $1/100$，调用上限为 max_stage=6、max_floor=64；四例均在第 5 阶段满足两个输出区间的宽度条件。它们是已保存的历史见证，不是读者当前宿主的新执行记录。原始程序及数据的 SHA-256 为：

| 文件 | SHA-256 |
| --- | --- |
| scalar_intervals.py | 057a08dbbd461cce633b804ab9845ec1012fad496c2be251685b20e4f60cbda5 |
| verify_scalar_contract.py | a7f015552edafbab046c7247d4cd7435628b7520b6cfe8141817005aeb574d86 |
| write_witnesses.py | 536f759f5f6f79bee29b94095d23797af6055a8be18dd72dd2bea0fbc9b2f4b4 |
| witnesses.json | ff77be4781607cafe43e72ba191323557211ea7c1c4f439b830393cddf2ce1d2 |

便携独立回放只重建公开数学输入所支持的结论，不验证原宿主的进程、资源控制或运行日志。历史 writer 摘要与时刻保留其原义；不能把它们改称为移植后的新运行。

### 另行生成四例

不要在已有 witnesses.json 的公开目录运行 writer：它有意拒绝覆盖。需要一次新的执行时，把两个原程序和便携回放所需文件复制到一个新空目录，不复制历史 witnesses.json。例如在支持 sh 和 mktemp 的终端中：

~~~sh
scalar_package=experiments/ch39-omega-research/replay/catalogue-free-scalar
fresh_scalar_dir="$(mktemp -d)"
cp "$scalar_package/scalar_intervals.py" \
   "$scalar_package/write_witnesses.py" \
   "$scalar_package/independent_replay_scalar_witnesses.py" \
   "$scalar_package/reference.json" "$fresh_scalar_dir/"
python3 -I "$fresh_scalar_dir/write_witnesses.py"
python3 -I "$fresh_scalar_dir/independent_replay_scalar_witnesses.py"
~~~

新输出带有自己的执行时刻及摘要，应作为新证据核对，不替换上面的历史文件。上述命令不安装依赖，不执行原生模型或形式化编译器。

### 有上限的程序合同

库入口 evaluate(x, epsilon, max_stage=..., max_floor=...) 接收 Fraction 或相应受支持的精确整数输入。max_floor 在素数幂预处理之前限制 $\lfloor X\rfloor$，超限或非法输入抛出 ValueError。阶段上限耗尽时，函数返回最后一对可靠区间，converged=False；只有两个区间的最大宽度都不超过 epsilon 才返回 converged=True。

书面算法允许继续增加阶段并具有下文的点态停止证明；一次受资源上限约束的调用不承诺一定达到该阶段。区间可靠性、阶段上限与数学停止性是三个不同的合同。

<a id="source-contracts"></a>

## 2. 固定来源与完整数学对象

下列 D5 源码固定在 trureturing 提交 ed9ac2374e25366ad8f2b57799c6f05492a96e5e，Mathlib 固定在 56a005855ea17e0b0958f73ec801ae140b0a1679。链接中的定义、量词和端点约定是本实验使用的语义合同；非可计算实数定义不会因此自动变成现有求值器。

| 来源与定位 | 使用的合同 | Git blob |
| --- | --- | --- |
| [CompleteMertensPeak.lean，第 53–55 行](https://github.com/the-omega-institute/trureturing/blob/ed9ac2374e25366ad8f2b57799c6f05492a96e5e/D5/S3/Arith/Robin/CompleteMertensPeak.lean#L53) | $U(X)=X\sum_{1\le n\le\lfloor X\rfloor}\Lambda(n)/n-\psi(X)-X\log X+X(1+\gamma_{\rm EM})$。 | 496a5e30833dc8ad11a4303204b8eb8c06cecb67 |
| [Mathlib Chebyshev.lean，第 69–71 行](https://github.com/leanprover-community/mathlib4/blob/56a005855ea17e0b0958f73ec801ae140b0a1679/Mathlib/NumberTheory/Chebyshev.lean#L69) | $\psi(X)$ 使用同一个 $1\le n\le\lfloor X\rfloor$ 有限集，包含整数上端点。 | ce7ba96acd239c3e1255305c68aef5c3fde8fae3 |
| [Mathlib VonMangoldt.lean，第 66–91 行](https://github.com/leanprover-community/mathlib4/blob/56a005855ea17e0b0958f73ec801ae140b0a1679/Mathlib/NumberTheory/ArithmeticFunction/VonMangoldt.lean#L66) | $\Lambda(1)=0$，非素数幂取零；素数 $p$、整数 $a\ge1$ 满足 $\Lambda(p^a)=\log p$。 | cffb337fb9a98988f177b77da0be9c55b85b287d |
| [RobinRationalBasis.lean，第 412–416 行](https://github.com/the-omega-institute/trureturing/blob/ed9ac2374e25366ad8f2b57799c6f05492a96e5e/D5/S3/Arith/GoldenResource/RobinRationalBasis.lean#L412) | 每个整数 $n\ge1$ 有 $1/[2(n+1)]<H_n-\log n-\gamma_{\rm EM}<1/(2n)$。 | 1128741e51550bd0f50f5f11c801e891f6ef0df1 |
| [WholeFormula.lean，第 280–282 行](https://github.com/the-omega-institute/trureturing/blob/ed9ac2374e25366ad8f2b57799c6f05492a96e5e/D5/S3/Weil/Mertens/IntegratedExplicit/WholeFormula.lean#L280) | 对 $y>0$，无条件有 $\operatorname{actualH}(y)=U(e^y)-\log(2\pi)+\operatorname{trivialT}(y)$。 | 72647a241fdaeb4f4464c0555e8fe5e57129b5c4 |
| [TrivialZeroLaplace.lean，第 23–28、73–75 行](https://github.com/the-omega-institute/trureturing/blob/ed9ac2374e25366ad8f2b57799c6f05492a96e5e/D5/S3/Weil/Mertens/IntegratedExplicit/TrivialZeroLaplace.lean#L23) | $\operatorname{trivialT}(y)=\sum_{j\ge1}e^{-2jy}/[2j(2j+1)]$，并给出 $y\ge0$ 时的可和性。 | 16be5cedc202446fb25f8d5edad3f69c27da3f01 |

这里 $H_n=\sum_{j=1}^{n}1/j$，$\gamma_{\rm EM}$ 是欧拉常数。下文的有限几何积分、区间组合与停止证明是书面数学论证。它们不附带新的 Frozen、公理测量或内核证书。临界线解释使用的既有输入是 [D5/S3/Zeros/GRH.riemannHypothesis](https://github.com/the-omega-institute/trureturing/blob/ed9ac2374e25366ad8f2b57799c6f05492a96e5e/D5/S3/Zeros/GRH.lean)。

## 3. 精确截点与有限素数幂和

写输入为 $X=A/B>1$，其中正整数 $A>B>0$；精度为 $\varepsilon=C/D>0$，其中 $C,D$ 为正整数。是否约成最简分数不影响论证。用整数除法计算 $K=A\mathbin{\rm div}B$，恰好得到 $\lfloor X\rfloor$，也与源定义的自然数下取整一致。对 $1\le n\le K$，分母 $n$ 非零。

把 $\psi$ 的同一有限和代入 $U$，逐项合并得

$$
U(X)=\sum_{1\le n\le K}\Lambda(n)(X/n-1)
      -X\log X+X(1+\gamma_{\rm EM}). \tag{1}
$$

素数幂可由确定终止的整数运算识别。对每个 $n=2,\ldots,K$，在有限范围试除，取最小的约数 $p\ge2$。若 $p$ 合数，其更小的因子也整除 $n$，与最小性矛盾，所以 $p$ 为素数。反复除去 $p$，每次严格减小正整数。余数为 $1$ 恰好表示 $n=p^a$；若余数大于 $1$，它不可能是其他素数的幂，因为素数幂的最小素因子必为那个素数。无需概率素性检验或分解预言机。

令 $\mathcal P_X$ 为所有得到的 $(n,p)$，其中 $n=p^a\le K$、$a\ge1$，并设 $c_n=X/n-1$。由 $n\le K\le X$，这些系数都是非负有理数。于是

$$
U(X)=\sum_{(n,p)\in\mathcal P_X}c_n\log p
      -X\log X+X(1+\gamma_{\rm EM}). \tag{2}
$$

当 $1<X<2$ 时列表为空。同一个素数的不同幂各有自己的权重，也可先按素数合并权重；每个整数 $n$ 只出现一次。$\Lambda(1)=0$ 被省略，不引入虚构的素数幂或零分母。

在整数截点 $X=m>1$，新加入项为 $\Lambda(m)(X/m-1)$，恰好等于零；其右极限为零，左侧尚未出现。其余各项连续，故两个原有限和的跳跃在这个组合中相消，没有遗漏的半权。其余项也连续，所以 $U$ 在这些截点连续。这里不声称导数连续，也不移除素数幂处的导数跳跃。

## 4. 任意项数的有理对数界

对整数 $M\ge1$ 和有理数 $1\le y\le2$，定义

$$
\begin{aligned}
z&=(y-1)/(y+1),\\
b^-_M(y)&=2\sum_{j=0}^{M-1}\frac{z^{2j+1}}{2j+1},\\
e_M(y)&=\frac{2z^{2M+1}}{(2M+1)(1-z^2)},\\
b^+_M(y)&=b^-_M(y)+e_M(y).
\end{aligned}
$$

这些是分母为正的有限有理式。$y=1$ 时 $z=0$，两端都为零。有限几何恒等式积分给出

$$
\log y-b^-_M(y)=2\int_0^z\frac{u^{2M}}{1-u^2}\,du,
\qquad
0\le\log y-b^-_M(y)\le e_M(y).
$$

右侧界直接来自 $0\le u\le z\le1/3$，不需要计算一个无穷级数。令

$$
e_M=e_M(2)=\frac{2\,3^{-(2M+1)}}{(2M+1)(1-1/9)}.
$$

分子及 $1/(1-z^2)$ 的单调性给 $e_M(y)\le e_M$。所以单位区间上的对数宽度至多为 $e_M$，几何趋零。此书面推导明确包括 $y=2$，不借用一个只声明 $y<2$ 的形式化接口。

对任意正有理数 $v$，用精确比较和倍增、减半，找到整数 $m$ 与有理数 $y$，使 $v=2^m y$、$1\le y<2$。$v<1$ 时反复倍增并记录负 $m$；$v\ge1$ 时除以二的幂并记录非负 $m$。正有理输入使这两个搜索均有限终止，无需近似对数。

写 $[\ell_2,u_2]=[b^-_M(2),b^+_M(2)]$，定义

$$
\operatorname{Log}_M(v)=
\begin{cases}
[m\ell_2+b^-_M(y),\,mu_2+b^+_M(y)],&m\ge0,\\
[mu_2+b^-_M(y),\,m\ell_2+b^+_M(y)],&m<0.
\end{cases} \tag{3}
$$

负指数分支必须反转 $\log2$ 区间的两个端点。两种情形都包围 $\log v$，宽度至多为 $(|m|+1)e_M$。固定 $v$ 后，$m$ 不随 $M$ 改变；$v=1$ 可取 $m=0,y=1$，返回精确区间 $[0,0]$。

本算法实际使用的对数输入 $p,X,r$ 及下文的两个 $\pi$ 端点除以二，均至少为 $1$。对它们可写 $k=m\ge0$，使用 $(k+1)e_M$ 的简化宽度界。负系数仍按区间乘法反转端点，不能由输入为正省略这一步。

## 5. 欧拉常数与逐步收紧的圆周率界

由源合同，对每个整数 $n\ge1$，若 $[\ell_n,u_n]$ 包围 $\log n$，则

$$
\Gamma(n)=
\left[H_n-u_n-\frac1{2n},\;
      H_n-\ell_n-\frac1{2(n+1)}\right] \tag{4}
$$

包围 $\gamma_{\rm EM}$。闭区间已经足够；其宽度为
$(u_n-\ell_n)+1/[2n(n+1)]$。这里的 $H_n$ 是有限有理调和和，不是数值库的欧拉常数。

对任意整数 $h\ge1$，取有限交错和

$$
\Pi^-_h=4\sum_{j=0}^{2h-1}\frac{(-1)^j}{2j+1},
\qquad
\Pi^+_h=\Pi^-_h+\frac4{4h+1}. \tag{5}
$$

有限几何恒等式积分给

$$
\pi-\Pi^-_h=4\int_0^1\frac{x^{4h}}{1+x^2}\,dx,
\qquad
0<\pi-\Pi^-_h<\frac4{4h+1}.
$$

因此 $\Pi^-_h<\pi<\Pi^+_h$，有理宽度趋零。把下界和的相邻两项配对，得 $\Pi^-_h\ge8/3$。上界和是
$4\sum_{j=0}^{2h}(-1)^j/(2j+1)$，相邻上界之差为
$-4/(4h+3)+4/(4h+5)<0$，故
$\Pi^+_h\le\Pi^+_1=52/15<4$。两个端点除以二始终在 $(1,2)$ 内，并且

$$
\log\frac{\Pi^+_h}{\Pi^-_h}
\le\frac{\Pi^+_h-\Pi^-_h}{\Pi^-_h}
\le\frac3{2(4h+1)}. \tag{6}
$$

这里没有给任意精度计算设置固定二十位的 $\pi$ 精度下限。每个选定 $h$ 的构造都是有限有理运算，余项由上式证明。

用 $M$ 项对数界和 $\pi$ 指标 $h$，设

$$
\begin{aligned}
J^-_{M,h}&=2b^-_M(2)+b^-_M(\Pi^-_h/2),\\
J^+_{M,h}&=2b^+_M(2)+b^+_M(\Pi^+_h/2).
\end{aligned} \tag{7}
$$

由 $\log(2\pi)=2\log2+\log(\pi/2)$ 和单调性，
$[J^-,J^+]$ 包围 $\log(2\pi)$，宽度至多为

$$
4e_M+\frac3{2(4h+1)}. \tag{8}
$$

这个预算包含两倍的 $\log2$ 宽度、两个端点对数误差以及 $\pi$ 区间本身的变化。

## 6. 完整平凡零点修正

令 $q=X^{-2}\in(0,1)$。源合同在 $\log X>0$ 给出可和性，且
$e^{-2j\log X}=q^j$，所以全部修正是

$$
T_0(X)=\sum_{j\ge1}\frac{q^j}{2j(2j+1)}.
$$

对 $N\ge1$，计算有限有理数

$$
t_N=\sum_{j=1}^{N}\frac{q^j}{2j(2j+1)},
\qquad
\kappa_N(X)=
\frac{q^{N+1}}{(1-q)\,2(N+1)(2N+3)}. \tag{9}
$$

每个省略项的分母至少为 $2(N+1)(2N+3)$，正项几何尾和给出

$$
T_0(X)\in[t_N,t_N+\kappa_N(X)]. \tag{10}
$$

对每个固定 $X>1$，$q<1$，故 $\kappa_N(X)\to0$。靠近 $X=1$ 时可以收敛很慢，但界显式、有理且确实趋零。所有平凡零点项都计入，求和没有 $j=0$ 项。

## 7. 完整阶段与有理宽度判停

预先计算 $\mathcal P_X$、非负系数 $c_n$ 和式 (3) 中的固定指数 $k_p,k_X$。对阶段 $s=1,2,\ldots$，令

$$
r=2^s,\qquad n=M=h=N=G=r.
$$

这里 $n$ 是欧拉指标，$M$ 是对数项数，$h$ 是 $\pi$ 指标，$N$ 是平凡项截点，$G$ 是平方根网格。每阶段只做以下有限有理运算。

1. 计算 $r$ 项的 $\log2$ 区间 $[\ell_2,u_2]$、有限多个素数的区间 $[\ell_p^-,\ell_p^+]=\operatorname{Log}_r(p)$，以及 $[\ell_X^-,\ell_X^+]=\operatorname{Log}_r(X)$。因为 $\log r=s\log2$，欧拉界可写为

   $$
   g^-_s=H_r-su_2-\frac1{2r},
   \qquad
   g^+_s=H_r-s\ell_2-\frac1{2(r+1)}. \tag{11}
   $$

2. 直接包围 $U(X)$，负的 $\log X$ 项反转上下界：

   $$
   \begin{aligned}
   U^-_s&=\sum c_n\ell_p^- -X\ell_X^+ +X(1+g^-_s),\\
   U^+_s&=\sum c_n\ell_p^+ -X\ell_X^- +X(1+g^+_s).
   \end{aligned} \tag{12}
   $$

   由于 $c_n$ 与 $X$ 非负，这个包围不用 RH。

3. 计算式 (5)–(7) 及 (9)，并设

   $$
   \begin{aligned}
   C^-_s&=J^-_{r,r}-(t_r+\kappa_r),&
   C^+_s&=J^+_{r,r}-t_r,\\
   V^-_s&=U^-_s-C^+_s,&
   V^+_s&=U^+_s-C^-_s.
   \end{aligned} \tag{13}
   $$

   于是 $C_s$ 包围 $C_U(X)=\log(2\pi)-T_0(X)$，$V_s$ 包围 $V(X)=U(X)-C_U(X)$。完整修正及其符号均保留。

4. 不用浮点平方根，计算

   $$
   F_s=(Ar^2)\mathbin{\rm div}B,\qquad
   z_s=\operatorname{isqrt}(F_s),\qquad
   R^-_s=z_s/r,\quad R^+_s=(z_s+1)/r. \tag{14}
   $$

   整数关系 $z_s^2\le F_s<(z_s+1)^2$ 与
   $F_s\le Xr^2<F_s+1$ 给出

   $$
   1\le R^-_s\le\sqrt X<R^+_s,\qquad
   R^+_s-R^-_s=1/r.
   $$

   下界可等于 $\sqrt X$，无需严格性。它适用于正有理平方与非平方，不只适用于 $X=2$。

5. 形成四个有理商

   $$
   V^-_s/R^-_s,\quad V^-_s/R^+_s,\quad
   V^+_s/R^-_s,\quad V^+_s/R^+_s.
   $$

   令最小值为 $T^-_s$、最大值为 $T^+_s$。平方根区间严格为正，乘以其倒数区间
   $[1/R^+_s,1/R^-_s]$ 的四角界证明

   $$
   V(X)/\sqrt X\in[T^-_s,T^+_s]. \tag{15}
   $$

   四角规则同时处理正分子、负分子和跨零分子，不能把一个特定负分子的端点顺序推广到所有 $X$。

6. 检查完全有理的条件

   $$
   \max(U^+_s-U^-_s,\;T^+_s-T^-_s)\le\varepsilon. \tag{16}
   $$

   成立时返回两个闭区间；各自中点的误差至多为 $\varepsilon/2$。否则增加 $s$。此判停只比较有理宽度，不判定未表示的实数等号，也不查询零点目录。

<a id="rational-interval-termination"></a>

## 8. 可靠性与点态有限停止的证明

预处理和每阶段都终止。试除及剥离幂次只遍历有限整数；范围约化只需有限比较；调和和、交错和、对数部分和与平凡修正部分和都有限。整数幂、除法、isqrt 和端点比较也都是有限精确运算。有限不意味着高效：这里不给很大的 $\lfloor X\rfloor$ 或很小的 $\varepsilon$ 实用时间、位复杂度保证。

写 $e_r=e_r(2)$，定义固定的有限有理数

$$
A_X=\sum_{(n,p)\in\mathcal P_X}c_n(k_p+1)+X(k_X+1).
$$

由式 (3)、(11)、(12)，

$$
\operatorname{width}(U_s)
\le(A_X+Xs)e_r+\frac{X}{2r(r+1)}. \tag{17}
$$

欧拉区间的宽度恰为 $se_r+1/[2r(r+1)]$。因 $s\le r=2^s$，

$$
se_r\le\frac98\,3^{-(2r+1)}\longrightarrow0.
$$

式 (8) 和完整平凡尾界给出
$\operatorname{width}(C_s)\le4e_r+3/[2(4r+1)]+\kappa_r(X)$。因此

$$
\begin{aligned}
\operatorname{width}(V_s)&\le\Theta_s,\\
\Theta_s&=(A_X+Xs+4)e_r+\frac{X}{2r(r+1)}
          +\frac3{2(4r+1)}+\kappa_r(X)\longrightarrow0.
\end{aligned} \tag{18}
$$

每一项都是可计算有理数，没有固定 $\pi$ 或对数精度下限。

从第一阶段计算有限有理数
$B_1=\max(|V^-_1|,|V^+_1|)$。第一阶段和每个后续区间都含同一个 $V(X)$。后续区间中任一端点与 $V(X)$ 的距离不超过该区间宽度，故

$$
B_s:=\max(|V^-_s|,|V^+_s|)
\le B_1+\operatorname{width}(V_s)\le B_1+\Theta_s.
$$

若分子区间宽度为 $w$、端点绝对值至多为 $B$，与正倒数平方根区间相乘的宽度至多为

$$
\frac{w}{R^-}
+\frac{B(R^+-R^-)}{R^-R^+}.
$$

检查同号及跨零的四个端点即可得到这个界。因 $R^-\ge1$ 且 $R^+-R^-=1/r$，式 (15) 满足

$$
\operatorname{width}(T_s)
\le\Theta_s+\frac{B_1+\Theta_s}{r}\longrightarrow0. \tag{19}
$$

这还是一个可计算的充分进度界。对给定 $\varepsilon>0$，最终式 (19) 不超过 $\varepsilon$；式 (17) 的上界不大于 $\Theta_s$，也不超过 $\varepsilon$。因此实际宽度比较 (16) 必在有限阶段成功。它不需要非可计算的遗漏质量收敛见证，也不需要外部阶段生产者最终返回的承诺。

各阶段区间不必嵌套。每个区间可靠地包含同一个固定分子，加上宽度趋零，已经足以证明 $B_1$ 的端点控制和停止性。以上收敛对每个精确有理 $X>1$ 点态成立，不给靠近 $1$ 或无界 $\lfloor X\rfloor$ 上的一致效率。精确有理输入允许精确取整；本算法没有解决区间输入或任意实数输入的截点判定。

<a id="complete-critical-line-scalar"></a>

## 9. 与完整临界线标量迹的对应

在既有 RH 输入下，对 $t=\log X$ 定义完整条目迹

$$
\mathcal T_{1/2}(t)
=\operatorname{Re}\sum_{\text{全部解析条目 }o}
\frac{e^{i\gamma_ot}}{1/4+\gamma_o^2}.
$$

正负纵标均保留，解析重数已作为条目出现。既有绝对可和性和 RH 下的系数恒等式，允许取实部，并从 actualH 中提出 $e^{t/2}=\sqrt X$。完整显式公式于是给

$$
\mathcal T_{1/2}(\log X)
=\frac{U(X)-\log(2\pi)+\operatorname{trivialT}(\log X)}{\sqrt X}
=\frac{V(X)}{\sqrt X}. \tag{20}
$$

这是完整的双侧条目和，没有额外的因子 $2$。右端的算术包围无需任何依赖 RH 的数值操作；RH 用在它作为临界线系数与相位迹的解释。即使不加 RH，$U$、$C_U$ 以及由无条件恒等式定义的缩放 actualH 标量，仍可用同一算术路线求值。

式 (15)–(16) 因而给出任意精度的完整标量区间，无需零点数值或目录。这不加载单个谱模，不给零点规范编号，不数值认证根带或重数，不产生 Cayley 模态分解，不构造门字、状态或物理读出。需要这些对象的消费者仍须提供相应生产者与证明。算出完整显式公式的一个标量值，不是制备其背后的谱态。

## 10. 证据的使用范围

完整有理界和无上限阶段循环的停止性由本文书面论证负责。标准库实现与独立复放提供有限输入上的可重现计算证据；它们不把对数余项、欧拉界、圆周率积分、完整修正或最终实数包围自动升级为新的 Lean 解析证书。

有理高度代理、参数化微环、校准硬币、带共同参考的完整水平载体及联合读出，都保留各自已声明的输入和制备合同。固定未加相位 Hurwitz 矩阵词的有限闭包，仅约束相应的固定矩阵及与条目无关重置；本文既不把该约束扩大到那些另行给定的接口，也不由一个标量值供应这些接口。本实验不证明新的 RH、实际制备、全部观测的标量还原或完整的统一模型。
