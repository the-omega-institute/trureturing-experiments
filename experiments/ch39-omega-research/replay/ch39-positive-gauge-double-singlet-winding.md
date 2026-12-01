# 规范交点与两个弱夸克单态净三的共同绕数

令原双钟相位为 $\theta\in(\mathbb R/\mathbb Z)^2$，规范塔读取 $\theta$，磁链读取 $x=h\theta\bmod1$。固定第 35 枚实际正零点作参考。对于已公示的规范目标盒 $X$ 和两磁盒 $B,-B$，**首个产生正面积的正整数绕数恰为 $882$**，源角面积及实际编号自然密度同为 $1/92809948299264$。其中每个目标对每个轻汤川反馈强度 $t\in[0,1]$ 均在原闭窗有规范共同根，三个弱单态的逐线净指数为 $(3,3,0)$。[规范闭域证书](ch39-all-strength-gauge-root-neighborhood.md) · [两磁盒证书](ch39-simultaneous-double-index-torus.md)

## 固定输入和根的量词

所有角以整周为 $1$。规范端的两个固定角域为
$$
X=\frac{[130586,130589]\times[133998,134001]}{262144},\qquad
Y=\frac{[22133,22136]\times[21566,21569]}{65536}.
$$
十三座连续弧谱塔中的十二座取共同目标角 $\theta\in X$。第十三座固定为第 35 枚的角 $\theta_{35}\in Y$。原证书对每个 $(\theta,y,t)\in X\times Y\times[0,1]$ 在 $[-9/20,-2/5]\times[12\log 10,13\log 10]$ 内给出至少一个 $(w,L)$ 使三支逆规范耦合相等，$Q=1000e^L\,\mathrm{GeV}$。根可以随角与强度变化。原证书在较小参数盒上得到四个严格内含余量 $895163711,268143136,69775529752,76748279890$，单位为 $10^{-12}$。[全强度的闭盒内含](ch39-all-strength-gauge-root-neighborhood.md#内含能标与磁指数) · [fcb5c88f]

磁端取 $13^4$ 周期格、闭合五链、单位颜色链和 Wilson 质量 $139/40$。取 $D=196608$，
$$
B=\frac{[72183,72201]\times[166135,166153]}{D},\qquad
-B=\frac{[124407,124425]\times[30455,30473]}{D}.
$$
设 $C=B\cup(-B)$。对每个 $x\in C$，完整 Wilson 核在 $x,2x,3x$ 均可逆。任一与 $h$ 同奇偶的弱幂 $s$ 下，$(d^c,u^c,e^c)$ 逐色或无色读取 $(F(x),F(-2x),F(3x))=(3,3,0)$，其中 $F(-2x)=F(2x)$ 来自反幺正等谱。两个见证的 $h$ 均可直接采用 $s$ 与 $h$ 同奇偶的最小非负值。[逐线公式](ch39-color-preserving-singlet-dilation.md#单态排除及实际编号) · [三项惯性与完整核隙](ch39-simultaneous-double-index-torus.md#正例和谱隙) · [46dde7e2]

## 显式源盒和实际编号

当 $h=882$ 时，唯一的正面积原像分支是
$$
R=\frac{B+(439,450)}{882}
 =\frac{[28794365,28794371]}{57802752}
  \times\frac{[88639735,88639753]}{173408256}
 \subset\operatorname{int}X.
$$
它的中心为 $(56239/112896,346249/677376)$。整个闭盒由乘 $882$ 并减去 $(439,450)$ 映到 $B$，源盒面积为
$$
\mu(R)=\frac{(18/D)^2}{882^2}=\frac{1}{92809948299264}.
$$

还可直接固定目标为**第 36 枚**、参考为第 35 枚，取 **$h=19934717$**。用公开的按编号高度码 $q_n$ 将 $\gamma_n$ 包在 $[(2q_n-1)/2^{81},(2q_n+1)/2^{81}]$。复用整数半角和叉积检验，将两个周数斜率分别包在以 $2^{96}$ 为分母、相邻格点为端点的区间内。先在实线上相乘，再减整周，复算严格验证 $\theta_{36}\in X$、$\theta_{35}\in Y$ 和
$$
h\theta_{36}\bmod1\in
\frac{[632809992,632809993]\times[154964573,154964574]}{10^9}
\subset\operatorname{int}(-B).
$$
这里沿用已知规范正例第 36 枚作为目标，用其相位的有理近似按 $h$ 递增提名，再以整个高度及斜率区间核验选中的 $h$。第 36 枚的最小合格绕数未在此认证。此固定 $h$ 的两盒事件密度是 $29241/13334294445259854184448$。[冻结高度与整系数周数证书](ch39-magnetic-area-union.md#前-77152-枚实际正零点)

## 整数枚举与取等范围

对 $h>0$，定义 $E_h=X\cap[h]^{-1}C$。若源轴为 $[a,b]$、磁轴为 $[c,d]$，以同一个整数分母 $D_0$ 表示这四个端点的分子，则满足正交长的提升整数 $k$ 恰为
$$
\left\lfloor\frac{ha-d}{D_0}\right\rfloor+1
\ \le k\le\
\left\lceil\frac{hb-c}{D_0}\right\rceil-1 .
$$
每支在分母 $D_0h$ 上的交区间为 $[\max(ha,c+kD_0),\min(hb,d+kD_0)]$。两轴分别枚举后将交长相乘，并把互不重叠的正面积分支相加。端点恰好相接贡献零面积。另一套复算把每个磁轴周期延拓，用其累计长度 $P_{c,d}(q)$ 算 $[ha,hb]$ 内的交长，其中
$$
P_{c,d}(q)=(d-c)\lfloor q/D_0\rfloor+
 \min\{d-c,\max(0,(q\bmod D_0)-c)\}.
$$
两法逐项核对 $1\le h\le882$，两盒仅在末项出现正面积。因 $C=-C$，有 $E_{-h}=E_h$。最小值 $|h|=882$ 的取等按固定 $X$ 和两盒 $C$ 界定。其他规范正域或磁正域需要各自的最小绕数证据。

还按同一规则把磁端扩大到公开的 **24 盒**。使用六个有理中心盒、六个编号锚点盒及各自反号。编号中心以冻结高度区间乘两钟斜率，逐轴唯一最近取整到分母 $2^{20}$。按正整数 $h$ 递增，判据固定为与同一个 $X$ 有正面积交。两套整数算法仍在 $882$ 首次命中，而且恰是原来那一支。24 盒均给 $(3,3,0)$。任一同奇偶弱幂下，各见证的 $e^c$ 仍为净零。全环面三种弱单态能否同时净三、再加上两个弱双重态能否同取逐权净三，仍是开放问题。原书要求从同一主联络无事后拟合地推出的四问仍为 $0/4$。[24 盒和第三倍角](ch39-simultaneous-three-singlets-torus.md) · [原四问](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#153-四座精炼的开放问题路标)

## 所有充分大绕数的密度界

按解析重数排列的实际正零点双钟相位无条件 Haar 等分布。每个固定非零 $h$ 的 $E_h$ 是有限闭矩形并，边界零测。因此实际目标编号中事件 $\theta_n\in E_h$ 的精确自然密度为 $d_h=\mu(E_h)$，也是完整模型同时有上述规范根和磁标签的编号集合的下自然密度下界。这一结论逐个固定 $h$ 取编号极限。[原双钟的计重等分布](ch39-six-magnetic-box-frequency.md#逐字符的零点平均)

记 $m=|h|$、$\ell=3/262144$。对磁像点的任一坐标 $u$，源轴取值等价于 $u+k$ 落在长 $m\ell$ 的闭区间内。除去零测端点，整数提升数介于 $\lfloor m\ell\rfloor$ 和 $\lceil m\ell\rceil$。两个方向分别计数。每支逆映射的面积缩放为 $m^{-2}$，对 $C$ 积分得到
$$
\frac{9}{2^{29}}\frac{\lfloor m\ell\rfloor^2}{m^2}
\le d_h\le
\frac{9}{2^{29}}\frac{\lceil m\ell\rceil^2}{m^2}.
$$
于是所有 $m\ge87382$ 都有
$$
d_h\ge\frac{\mu(X)\mu(C)}4=\frac{81}{147573952589676412928}>0,
\qquad
\lim_{m\to\infty}d_h=\mu(X)\mu(C)=\frac{81}{36893488147419103232}.
$$
下界使用 $m\ell\ge1$ 时 $\lfloor m\ell\rfloor\ge m\ell/2$。周期累计长度法还遍历了 $1\le m<87382$，最后一次零面积发生在 $85143$，故从 $85144$ 起每个绕数均有正面积。对任一固定且 $d_h>0$ 的绕数，充分大的 $N$ 的前 $N$ 枚至少有 $\lceil Nd_h/2\rceil$ 个见证，有限起点未定。

## 离线复算

在含 24 盒来源脚本的公开实验 ZIP 解压目录，加入同名的这两份文件后运行。默认模式只用 Python 标准库和包内已冻结数据。程序核对四份上游源码摘要，复用固定高度码和整数斜率例程，按公开证书的标记复算几何及密度。第二条命令用 NumPy 2.5.4 与 python-flint 0.9.0 在同一解压目录重新运行规范参数证书和 12 个磁代表盒的 36 项 Arb 带隙合同，反号恢复 24 盒。磁端复用原正盒阶段，所需文件都在 ZIP 中。

~~~sh
python3 -B ch39-positive-gauge-double-singlet-winding.py
python3 -B ch39-positive-gauge-double-singlet-winding.py --recheck-certificates
~~~

两种模式均从公开 ZIP 的独立解压目录重放，退出码均为 0。完整标准输出的摘要包含末尾换行。

| 复算对象 | SHA-256 |
| --- | --- |
| 使用的公开 ZIP | `05be60b2ef1d18bda685c4433a0678dffd0a13629d33b996e5bcc927249e0230` |
| 整数复算标准输出 | `6f20415e26ba9e5b71d10f9798492aa31cb4f01539ca21d3bec09e33b11a5296` |
| 含 Arb 重放的标准输出 | `0aaf507ded6618b556c8a2a9df87cfc905ef9c3d9f58770f4a44e55898c82256` |

[复算程序](ch39-positive-gauge-double-singlet-winding.py)

[fcb5c88f]: https://github.com/the-omega-institute/trureturing-experiments/commit/fcb5c88f840f89138ca3ed7ab9a12858fc331fbd
[46dde7e2]: https://github.com/the-omega-institute/trureturing-experiments/commit/46dde7e20ca8a3460bea01cb59ec347b5f16b655
