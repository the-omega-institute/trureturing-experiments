# 原方环作用下，实际零点磁净三的 Gibbs 概率

固定原单位荷、$13^4$ 周期格、闭合第五步和 Wilson 质量 $139/40$。以 $x$ 表示两钟的周数，$\mu$ 是归一化 Haar 面积。沿用每站十类无向方环各计一次的等权总作用
\[
 S(x)=\sum_a m_a\bigl(1-\cos(2\pi a\cdot x)\bigr).
\]
记 $H(x)$ 为完整 Wilson 核，$A=\{x:H(x)\text{ 可逆，}I(x)=+3\}$，其中 $I=-\operatorname{Tr}\operatorname{sgn}H/2$。对每个固定 $\beta\ge0$，按实际正零点编号的加权净三比例趋于 $P_\beta=\int_A e^{-\beta S}\,d\mu/\int e^{-\beta S}\,d\mu$。低温指数 $s_*=\inf_A S$ 满足 $80.231643\le s_*<1361.7530$。$\beta$ 是该有限模型的无量纲加权参数。第 39 章原四问仍开放。[原作用和密度证书](ch39-magnetic-action-low-energy-density.md) · [原四问](https://github.com/the-omega-institute/trureturing-books/blob/main/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#sec-ch39-11-4) · [《Ω 统一论》第 15 章](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)

## 真实零点编号的加权极限

令 $\gamma_n$ 按全部正非平凡零点的纵坐标与解析重数排列，$x_n=\omega\gamma_n/(2\pi)\bmod 1$，其中 $\omega=(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})$、$\theta_d=\arccos(1-d/1734)$。每个非零整数对 $h$ 都有 $h\cdot\omega\ne0$。这一点由三个二次域的 Galois 符号字符正交性及三个圆周代数数各自为无限阶得到。固定非零频率的 Landau 公式、零点密度估计和函数方程的同高反射给出归一 Weyl 和趋零。整段高度计数改到恰好前 $N$ 个编号至多影响一个同高组的 $O(\log\gamma_N)$ 项。因而 $x_n$ 按编号无条件 Haar 等分布。[频率算术、逐字符平均和同高截断](ch39-six-magnetic-box-frequency.md#逐字符的零点平均)

完整核的边字符都是 Laurent 单项式，故 $\det H$ 是 Laurent 多项式在环面上的限制。在零角，核的 Fourier 纤维平方含非负动能项和 $(61/40-\sum_{j=1}^5\Re z_j)^2$。五个 $z_j$ 都是 13 次单位根。若后一项为零，则代数整数 $\sum_j(z_j+z_j^{-1})$ 等于有理非整数 $61/20$，矛盾。故零角核可逆，行列式非恒零。乘适当单项式后，逐坐标用多项式根数界及 Fubini 得到其环面零集 $\mathcal D$ 面积为零。惯性在可逆域局部恒定，于是 $A$ 开且 $\partial A\subset\mathcal D$。固定 $\beta$ 时，分子中的 $e^{-\beta S}\mathbf1_A$ 有界且只可能在 $\mathcal D$ 不连续，分母中的 $e^{-\beta S}$ 连续。由等分布及分母均值的正极限，
\[
 \lim_{N\to\infty}
 \frac{\sum_{n\le N}e^{-\beta S(x_n)}\mathbf1_A(x_n)}
      {\sum_{n\le N}e^{-\beta S(x_n)}}=P_\beta .
\]
奇异编号仍计入分母，其权重和除以 $N$ 后趋于零。以下先取编号极限，再令 $\beta$ 增大。[Laurent 零集及磁指数](ch39-magnetic-area-union.md#自然密度与整数荷)

## 配分函数的有理余量

设 $d(t)=\mu\{S\le t\}$。低能密度证书在 $0\le t\le1$ 给出
\[
 \begin{aligned}
 |d(t)-c_1t-c_2t^2|&\le c_1 Kt^3,
 & c_1&=\frac{1}{2\pi\sqrt{9562668}},\\
 c_2&=c_1\frac{3605173637}{15240769879704},
 & K&=\frac{19}{45}\left(\frac{6381}{1593778}\right)^2
      =\frac{85958451}{12700641566420}.
 \end{aligned}
\]
本次从原边字符重新枚举方环地址及计重，重算 Hessian、四阶项和 $K$。[显式小作用面积展开](ch39-magnetic-action-low-energy-density.md#小作用的自然密度)

对 $\beta>0$，交换非负积分得 $Z(\beta)=\beta\int_0^\infty e^{-\beta t}d(t)\,dt$。在 $t=1$ 截断，用 $0\le d(t)\le1$ 控制真实尾，再精确积分两项多项式的尾，得到
\[
 \left|Z(\beta)-\frac{c_1}{\beta}-\frac{2c_2}{\beta^2}\right|
 \le\frac{6c_1K}{\beta^3}
 +e^{-\beta}\left[1+c_1(1+\beta^{-1})+
            c_2(1+2\beta^{-1}+2\beta^{-2})\right].
\]
取 $c_-=514672/10^{10}<c_1<514673/10^{10}$。当 $\beta\ge36$ 时，方括号小于 $2$，$\beta^3e^{-\beta}$ 递减，且指数级数的前 101 项给出 $e^{36}>4\cdot10^{15}$。逐项作有理比较即得
\[
 \boxed{\ \left|Z(\beta)-\frac{c_1}{\beta}-\frac{2c_2}{\beta^2}\right|
 <\frac{11}{5000000000\,\beta^3}\quad(\beta\ge36).\ }
\]

令 $W_T(\beta)=\int_0^T e^{-\beta t}\,dt$。以 $1/(375\beta)=+\infty$ 解释 $\beta=0$，对所有 $\beta\ge0$ 有
\[
 Z_-=\max\{e^{-1390\beta},c_-W_{2780}(\beta)\}
 \ \le Z(\beta)\le\
 Z_+=\min\{(1+e^{-2780\beta})/2,1/(375\beta)\}.
\]
原 1390 个非零地址方环给出 $0\le S\le2780$、$\int S\,d\mu=1390$。指数函数的凸性和 $[0,2780]$ 上的割线分别给出第一项下、上界。在弧度 $u$ 的主值方块中，轴单位面给出 $S\ge2(185u_1^2+119u_2^2)/\pi^2$，故 $d(t)\le\pi t/(8\sqrt{185\cdot119})<t/375$（$t>0$）。沿用原 Hessian $M$，逐项用 $1-\cos v\le v^2/2$ 得 $S\le w=u^\mathsf T M u/2$。椭圆 $w\le2780$ 全在主值方块内，其归一面积按 $w$ 积分为 $c_1\,dw$，给出 $c_-W_{2780}$。当 $\beta\ge36$ 时，可用二阶展开进一步收紧 $Z_\pm$。

## 势垒的闭域证书

已知 $S\le1/5$ 时核可逆且净零。本次重建 297 个已证净零代表盒及其反号在 $512^2$ 网格上的闭并集，共 14,400 格，面积 $m_0=225/4096$。另从固定磁覆盖读取 21 个原方盒及其反号，使用裁剪前的完整盒。净零和净二盒均排除净三。[旧净零证书](ch39-free-torus-root-index-zero.md#净零区域的精确身份) · [完整方盒及其谱隙](ch39-free-torus-magnetic-cover.md) · [原盒与裁剪区域](ch39-magnetic-area-union.md#闭盒并集和已有下界)

从 $[0,1]^2$ 开始递归闭四分。若当前盒全落在旧净零格并或任一完整净零、净二盒，则直接排除。其余盒以中心 $c$ 和两个半宽 $r_x,r_y$ 计算
\[
 |S(c+\delta)-S(c)-\nabla S(c)\cdot\delta|
 \le 2\pi^2\sum_{a=(p,q)}m_a(|p|r_x+|q|r_y)^2 .
\]
若作用下界严格大于 80，则停止细分。全部 208 个闭叶中，12 个由旧格排除，12 个由完整罩排除，184 个以作用下界排除。最后一组的最小作用下界严格超过 $80.231643$。闭分割覆盖共享边、顶点及环面接缝，所以 $S\le80.231643$ 的点全在已认证的可逆且非净三域内。

六个固定净三闭盒给出两两不交的三组反号见证。下列作用上界覆盖每对反号盒的全部闭点。[六盒坐标与净三证据](ch39-six-magnetic-box-frequency.md#闭盒与频率的算术条件)

| 代表中心（单位 $1/32768$ 周） | 每盒半宽（格） | 反号两盒合计面积 | $S$ 有理上界 |
| --- | ---: | ---: | ---: |
| $(8800,24224)$ | 4 | $1/8388608$ | $1982.33980$ |
| $(7680,7168)$ | 3 | $9/134217728$ | $2098.61965$ |
| $(9056,24864)$ | 3 | $9/134217728$ | $1940.58004$ |

在周数坐标 $x_*=(44/125,-1841/12500)$ 验得 Schur 块的负、正惯性为 $(521,515)$。程序以浮点本征向量提名固定子空间，以 128 位 Arb 对两个移位合同型作严格行对角占优检验。自由逆的 $10^{-9}$ 误差从中心隙下界 $1/50000$ 中扣除。半宽 $r_*=10^{-7}$ 周的闭盒上，逐站入射地址和给出扰动上界 $36(355/113)r_*$，扣除后 Schur 隙严格超过 $981887/113000000000$。该闭盒及反号均为可逆净三，两盒合计面积 $8r_*^2$。中心的 $\partial_y S<-5000$，故该点在净三开集内沿 $y$ 轴有严格下降方向。直接计算得 $S(x_*)<1361.7528531$，在半宽 $r_*$ 的盒内有 $S<1361.753484$。任意更小的半宽 $0<r\le r_*$ 也可用 $S\le S(x_*)+L_S r$，其中 $L_S=2(355/113)\sum_{a=(p,q)} m_a(|p|+|q|)=2067520/113$。[Schur 惯性、扰动与反号对称](ch39-free-torus-magnetic-cover.md#完整核schur-块与闭盒证书)

实际零点第 $20659$ 枚来自公开磁审计的净三名单。本次用相邻 $2^{-32}$ 有理高度端点 $79739021132817/2^{32}$、$79739021132818/2^{32}$，重算零点计数 $20658$、$20659$ 并认证 Hardy $Z$ 异号。在整个高度护栏上重放两钟，再认证包含相位的闭盒的 Schur 惯性 $(521,515)$。该零点的作用落在 $(1822.782303,1822.782306)$。[实际编号的公开磁审计](ch39-full-candidate-magnetic-audit.md)

## 对所有权重参数的概率界与精确低温率

设 $\alpha=1-m_0=3871/4096$。净三分子 $N_\beta=\int_A e^{-\beta S}\,d\mu$ 至多 $\alpha e^{-80\beta}$。椭圆 $w\le80$ 属于 $A$ 的补集，且 $e^{-\beta S}\ge e^{-\beta w}$，因而 $Z-N_\beta\ge c_-W_{80}(\beta)$。由此
\[
 P_\beta\le \min\left\{
 \frac{\alpha e^{-80\beta}}{Z_-},
 \frac{\alpha e^{-80\beta}}{\alpha e^{-80\beta}+c_-W_{80}(\beta)},
 1-\frac{m_0e^{-2780\beta}}{Z_+}
 \right\}<\frac{249}{250}.
\]
第二项给出统一常数，因为 $e^{80\beta}W_{80}(\beta)\ge80$ 且 $249c_-\cdot80>\alpha$。

设表中三对反号盒的面积和作用上界分别为 $(m_j,U_j)$，取 $U_*=1361.7530$。对每个 $\beta\ge0$ 和 $0<r\le r_*$，
\[
 P_\beta\ge\frac{1}{Z_+}\max\left\{
   \sum_{j=1}^3m_je^{-\beta U_j},
   8r^2e^{-\beta(U_*+L_Sr)}
 \right\}>0 .
\]
公开的 Newton 净三区和六盒并集证书还允许在大括号中加入 $(21843/67108864)e^{-2780\beta}$。其 Newton 部分沿用原重放的 binary64 误差模型。在低温端取 $r=\min(r_*,1/(\beta L_S))$，盒宽带来的指数损失至多一单位。在 $\beta=0$ 取 $r=r_*$。[公开面积下界及其舍入条件](ch39-magnetic-area-union.md#离线复算和输入摘要)

对任意 $\eta>0$，由下确界定义可选一个可逆净三点使 $S<s_*+\eta$。开性和连续性给出正 Haar 面积 $m_\eta$ 的邻域仍满足两条件。于是
\[
 m_\eta e^{-\beta(s_*+\eta)}\le N_\beta\le \mu(A)e^{-\beta s_*}.
\]
配分函数展开给出 $\log Z(\beta)/\beta\to0$。令 $\beta\to\infty$ 再令 $\eta\downarrow0$，得到
\[
 \lim_{\beta\to\infty}-\frac{\log P_\beta}{\beta}=s_* .
\]
每个这样的开邻域也有正的实际编号密度，所以实际零点中可逆净三编号的作用下确界同样等于 $s_*$。 势垒的数值仍由上述区间夹住。

## 重放

使用 Python、NumPy 和 python-flint。磁覆盖 JSONL 的固定 SHA-256 为 **538e2d384765cac0486428b6950e0cd8961d8cbf616a11baff6d5c4bb11409be**。复算重建原方环和旧闭盒，核对固定磁覆盖与有理余量，并计算严格点和实际编号附近的惯性。公开磁覆盖可由上游命令生成，然后传其路径给新脚本。[上游 JSONL 生成命令](ch39-free-torus-magnetic-cover.md#重放) · [本次复算程序](ch39-magnetic-action-index-gibbs-barrier.py)

~~~sh
replay=.cache/ch39-experiments-public/experiments/ch39-omega-research/replay
python3 -B "$replay/ch39-magnetic-action-index-gibbs-barrier.py" \
  .cache/ch39-free-torus-magnetic-cover-output.jsonl
~~~
