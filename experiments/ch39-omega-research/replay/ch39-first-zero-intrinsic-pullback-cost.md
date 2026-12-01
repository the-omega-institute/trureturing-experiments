# 第一枚零点上整数拉回的 Hilbert–Schmidt 代价

固定原五步四环面度量、标记和第一枚正非平凡黎曼零点。在整词族 \(P(p)=3d\otimes\ell+p\otimes\sigma\) 中，以到最近整数的距离筛选两条闭残差带。两个带内的最小 Hilbert–Schmidt 代价平方都是 **\(25909098492804/5\)**，全部最小字为 \(\pm(698486,963390)\)。最大绕数成本的最小值都是 **\(905759\)**，全部最小字为 \(\pm(905759,-726773)\)。完备性来自 63 个整数格系数向量的穷举。

## 拉回与固定几何

设 \(\Lambda=\mathbb Z^4\)，\(E_i,e^i\) 为原标记的基与对偶基，\(G_0=I_4-\mathbf1\mathbf1^{\mathsf T}/5\)。原短磁线的曲率形式为 \(u=e^{12}\)，零平面 \(N=\ker u=\langle E_3,E_4\rangle_{\mathbb R}\)。写

\[
d=E_3-E_4,\qquad \ell=e^3-e^4,\qquad
\sigma=e^3+e^4,\qquad p=aE_3+bE_4,\quad (a,b)\in\mathbb Z^2.
\]

\((z\otimes m)(h)=m(h)z\)。\(P\) 把周期格送入 \(N\cap\Lambda\)，所以它定义环面自映射且 \(P^*u=0\)。原短线在 \(N\) 周期上的和乐与基点无关，因为连接两个基点的柱面曲率积分含一个 \(N\) 切向。其按周计的周期角为 \(x,y\)，所以 \(P^*L_u\) 的完整平坦角色为 \(3(x-y)\ell+(ax+by)\sigma\) 模 \(\Lambda^*\)。预注册后计分将同一拉回送给曲率相反的两条新增短线，原满秩线补偿总平坦角色。该补偿可由满秩磁形式的平移实现，保持原度量上的满秩线谱。[279102972 首零点联络](https://github.com/the-omega-institute/trureturing-experiments/blob/27910297215c74dc243528c5c6d6a79da0f8caeb/experiments/ch39-omega-research/replay/ch39-first-zero-traceless-flat-completion.md#联络行列式与作用) · [279102972 固定计分与正谱](https://github.com/the-omega-institute/trureturing-experiments/blob/27910297215c74dc243528c5c6d6a79da0f8caeb/experiments/ch39-omega-research/replay/ch39-first-zero-winding-holdout-score.md#正谱覆盖) · [固定复算](https://github.com/the-omega-institute/trureturing-experiments/blob/27910297215c74dc243528c5c6d6a79da0f8caeb/experiments/ch39-omega-research/replay/ch39-first-zero-winding-holdout-score.py)

源与靶都用 \(G_0\)，所以 \(P^\dagger=G_0^{-1}P^{\mathsf T}G_0\)。秩一算子的 Hilbert–Schmidt 内积满足
\(\langle z\otimes m,w\otimes n\rangle_{\rm HS}=\langle z,w\rangle_{G_0}\langle m,n\rangle_{G_0^{-1}}\)，这由在任一 \(G_0\)-正交归一基上对像的内积求和得到。由 \(G_0^{-1}=I_4+\mathbf1\mathbf1^{\mathsf T}\) 得

\[
\begin{aligned}
\|d\|_{G_0}^2&=2,&
\|\ell\|_{G_0^{-1}}^2&=2,&
\|\sigma\|_{G_0^{-1}}^2&=6,&
\langle\ell,\sigma\rangle_{G_0^{-1}}&=0,\\
\|p\|_{G_0}^2&=a^2+b^2-(a+b)^2/5=Q(a,b)/5,&
Q(a,b)&=4a^2-2ab+4b^2.
\end{aligned}
\]

交叉项为零，故 \(\|P\|_{\rm HS}^2=9\cdot2\cdot2+6Q/5=36+6Q/5\)。\(\operatorname{tr}(G_0^{-1}P^{\mathsf T}G_0P)\) 在换基 \(G_0\mapsto B^{\mathsf T}G_0B,\ P\mapsto B^{-1}PB\) 下保持，因为乘积仅取共轭。以格等距 \(R\) 搬运背景、标记和字时，代价、和乐及枚举结论也一同保持。最大绕数 \(w(p)=\max(|a|,|b|)\) 读取原标记。若按同一标记取整个 \(P\) 的最大条目绝对值，则非零块的列为 \(p+3d,p-3d\)，其最大条目绝对值为 \(w(p)+3\)，最小字相同。

## 两条闭带的有限证书

定义 \(\eta(p)=\min_{k\in\mathbb Z}|ax+by-k|\)。采用首零点算术证书的两个精确有理输入

\[
I_{\rm in}=[3.33173,7.48944]\,10^{-13},\qquad
I_{\rm out}=[2.49648,7.48945]\,10^{-13}.
\]

这两组端点在原生超荷、两条新增线具有相同平坦角色的模型中，分别给出了两种阈值处方的共同充分带和有限固有时的必要带。下列枚举可直接把它们作为有理区间输入。[原生路由的阈值证明](ch39-first-zero-native-minimum-winding.md) · [整格复算源](ch39-first-zero-native-minimum-winding.py)

用未化模的实提升 \((x,y)=\gamma_1(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})/(2\pi)\)，其中 \(\theta_c=\arccos(1-c/1734)\)。Arb 认证按重数计 \(N(14)=0,N(15)=1\)，第一枚在临界线上且 \(14<\gamma_1<15\)。再认证 \(x,y\) 严格落在各自的 \([n,n+1]/2^{192}\) 中，两个 \(n\) 依次为

~~~text
5819393227391831216458556860007800896569578676974108058895
6605604786719268526394023241856065801779993068466799463116
~~~

此后的覆盖、分类和极小值比较只用有理数。记 \(p_H=(698486,963390)\)，\(p_W=(905759,-726773)\)。在两个带里各有这两个见证，所以只要能覆盖 \(Q\le Q(p_W)=6710955809854\) 或 \(w\le w(p_H)=963390\)，就覆盖一般情形及下表各类限制的所有可能并列者和改进者。配方 \(Q=\tfrac{15}{4}a^2+4(b-a/4)^2\)，以及交换 \(a,b\) 后的等式，说明两种候选都满足 \(w\le W=1337754\)。

令 \(D=2^{168},\,S=2^{106}\)，取 \(X=\operatorname{round}(Dx),Y=\operatorname{round}(Dy)\)。二进区间给出唯一的

~~~text
X = 346862866127004099873218349218833499942396800337679
Y = 393724726839021952533365681282047379122972075251746
~~~

以行向量右乘的约定取

\[
M=\begin{pmatrix} S&0&X\\0&S&Y\\0&0&-D \end{pmatrix},\qquad
U=\begin{pmatrix}
349243&481695&830681\\
-207273&1690163&1586456\\
-2192857&-246590&-2292455
\end{pmatrix}.
\]

\(\det U=1\)。设 \(R_0=7.48945\,10^{-13}\)。任一待查 \((a,b,k)\) 的格向量 \(v=(a,b,k)M\) 满足逐坐标包围 \(|v_i|\le d_i\)，其中 \(d=(SW,SW,DR_0+W)\)。第三坐标用原残差乘 \(D\)，再加两次半单位舍入误差的和 \((|a|+|b|)/2\le W\)。因此 \(c=v(UM)^{-1}\) 为整数，各分量绝对值不超过 \(\lfloor\sum_i d_i|((UM)^{-1})_{ij}|\rfloor=(3,1,1)_j\)。穷举 \(7\cdot3\cdot3=63\) 个 \(c\)，以 \((a,b,k)=cU\) 还原，再用 \(d_i\) 复筛。采用 \((a,b)\) 字典序为正的代表。零字的余量为零，两个闭带均将其排除。每行的有号残差盒都严格位于 \((-1/2,1/2)\)，故 \(k\) 确为唯一最近整数。下表的 \(\eta\) 盒端点是 \([t,t+1]/10^{26}\)。

| \((a,b,k)\) | \(t\) | \(Q(a,b)\) | \(w\) | \(\gcd(a,b)\) | \(\gcd(a,b,k)\) | \(P\) 条目公因子 | 带内 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| \((349243,481695,830681)\) | 19640793584143 | 1079545770526 | 481695 | 1 | 1 | 2 | 两带外 |
| \((905759,-726773,74906)\) | 51625116649870 | 6710955809854 | 905759 | 1 | 1 | 2 | 两带内 |
| \((698486,963390,1661362)\) | 39281587168287 | 4318183082104 | 963390 | 2 | 2 | 1 | 两带内 |
| \((556516,-1208468,-755775)\) | 31984323065727 | 8425483416096 | 1208468 | 4 | 1 | 1 | 外带 |
| \((1255002,-245078,905587)\) | 71265910234014 | 7155519744664 | 1255002 | 2 | 1 | 1 | 两带内 |
| \((1287098,973363,2217549)\) | 72239553438446 | 7910600024344 | 1287098 | 1 | 1 | 1 | 两带内 |

## 本原条件与符号

下表对两个带均成立。每个最优字代表都对应恰好两枚实际带符号的字 \(p,-p\)。变号时 \(k\) 同时变号，绝对残差和两项代价保持，\(P(p)\) 与 \(P(-p)\) 是不同拉回。更换钟角的整提升只更改 \(k\) 一个 \(a,b\) 的整组合，因此 \(\gcd(a,b,k)\) 保持。

| 对一枚共用字或拉回的限制 | HS 最优代表 | 最大绕数最优代表 |
| --- | --- | --- |
| 任意整字 | \(p_H\) | \(p_W\) |
| 本原字 \(\gcd(a,b)=1\)，或本原三元组 \(\gcd(a,b,k)=1\) | \(p_W\) | \(p_W\) |
| 非本原字，或非本原三元组 | \(p_H\) | \(p_H\) |
| 矩阵条目公因子为 1 | \(p_H\) | \(p_H\) |
| 矩阵条目公因子大于 1 | \(p_W\) | \(p_W\) |

两代表的 HS 平方分别为 \(\|P(p_H)\|_{\rm HS}^2=25909098492804/5\)、\(\|P(p_W)\|_{\rm HS}^2=40265734859304/5\)。\(p_H\) 使用一个共用拉回，且字恰是 \((349243,481695)\) 的二倍。半字的余量严格低于外带下界。若只允许使用一只钟，证书盒中没有任一分量为零的可行字，故该限制下两项代价都严格高于对应的无约束最小值。条目公因子为 1 是乘法意义下的矩阵本原性。若要求像格饱和，则任一秩二 \(P(p)\) 的像格在 \(N\cap\Lambda\) 中的指数为 \(6|a+b|\)，由其两列的行列式直接得到。

## 固定零平面和乐允许其他延拓

取 \(\widetilde P=P-p\otimes(e^1+e^2)\)。它仍是整拉回，像在 \(N\)，且 \(\widetilde P|_N=P|_N\)，所以保留原短线在两条零平面周期上的实际和乐。新共向量 \(\sigma-e^1-e^2\) 的对偶平方范数为 \(4\)，仍与 \(\ell\) 正交，故

\[
\|\widetilde P\|_{\rm HS}^2=36+4Q/5<36+6Q/5
\quad (p\ne0).
\]

两个带内它在横向两周期的角色各改变 \(-(ax+by)\) 周，模 1 非零。因此这给出在同一零平面和乐下严格降低全空间 HS 代价的整延拓。固定线性限制 \(A_N=P|_N\) 时，实延拓 \(A_N\Pi_N\) 在 \(N^{\perp_{G_0}}\) 上为零，并把全空间 HS 平方最小化为 \(\|A_N\|_{\rm HS}^2=36+2Q/3\)，其中 \(\Pi_N\) 为 \(G_0\) 正交投影。这里 \(N\) 内 \(\sigma|_N\) 的对偶平方范数为 \(10/3\)。要求整延拓，或仅固定实际零平面字符时，允许的矩阵集合需由各自约束确定。上述两带的最优性量化到指定 \(P(p)\) 族。

## 光谱和物理范围

在 279102972 的实际路由中，令 \(\delta=x-y\)，\(r=ax+by-k\) 是有号余量。保留原短线读出的超荷角色 \(\delta\ell\)。对超荷整数 \(q=6Y\)、味符号 \(\epsilon=\pm1\)，两条新增线的零平面角色都是

\[
(\,(3\epsilon+q)\delta+\epsilon r,\; -(3\epsilon+q)\delta+\epsilon r\,)
\pmod{\mathbb Z^2}.
\]

沿用周期自旋，\(L\) 的 \((q,\epsilon)=(-3,1)\)，其两个有效角均为 \(r\)。短平面的倒 Gram 是 \(G_u=\tfrac13\bigl(\begin{smallmatrix}4&1\\1&4\end{smallmatrix}\bigr)\)，代入中心动量得到每条线 \(m_L^2/M_{\rm KK}^2=(10/3)r^2\)。改用 \(-p\) 时两角经交换并同时变号，保持短平面谱。该变换同时适用于表中各带荷表示，虽然两份拉回角色有区别。[固定路由和表示权](https://github.com/the-omega-institute/trureturing-experiments/blob/27910297215c74dc243528c5c6d6a79da0f8caeb/experiments/ch39-omega-research/replay/ch39-first-zero-traceless-flat-completion.md#磁边界手征和全谱隙)

对 \(|r|\le R_0\)，复算逐权验证带荷重谱的近带间隙。新增非 \(L\) 的 \(c=3\epsilon+q\in\{4,-7,-1,3\}\)，每个分量到整数的距离至少是 \(\|c\delta\|-R_0\)。由 \(G_u\succeq I\) 和有理相位盒得两距离平方之和大于 \(3/100\)。原短线对 \((\epsilon x+q\delta,\epsilon y-q\delta)\) 用同一个下界。原长线把 \((x,y+1/2)\) 居中为 \((h,j)\) 后，中心平方质量 \(2(h-j/2)^2+j^2/6>3/100\)。其余格点因 \(G_v\succeq I/8\) 给平方质量至少 \(1/32\)。新增 \(L\) 的非中心格点有一分量至少 \(1-R_0\)。在原磁谱单位中，正磁激发的平方质量至少为 \(\sqrt3/\pi>1/2\)，并沿用满秩线上已计入低能基线的手征核。由此可在指定残差带附近把两份轻模同全带荷重谱区分开。[固定磁谱与秩五阈值 b4268aef](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md) · [b4268aef 复算](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.py) · [c93ba236 的另一减除核和低能边界](https://github.com/the-omega-institute/trureturing-experiments/blob/c93ba23686a3890d7ccfe5c81ff18b636f90c038/experiments/ch39-omega-research/replay/ch39-spacelike-vacuum-polarization-dirac-thresholds.md)

HS 代价只用于本文的几何比较。公开经典作用用十个可缩 Wilson 方格的过滤器 \(C\) 与味动能 \(17I+C^2\)。两带算术最小值的量化域是固定第一零点、实际 \(P(p)\) 族和给定的 \(\eta\) 区间。对于原生超荷的上述实际路由，任何固有时交汇标记都在外包带。达到最小几何代价的字同时位于共同充分带，因此在此标尺窗要求下也取到同一最小值。按原书要求从同一主联络无事后拟合推出，规范及电弱标度、相互作用手征三代、统一味与质子算符、洛伦兹引力及暗能量四问仍开放。[公开经典作用](https://github.com/the-omega-institute/trureturing-experiments/blob/b4268aef0620204f39eb346a5c4f4520d944cd6e/experiments/ch39-omega-research/replay/ch39-three-chiral-vectorlike-resonance-extension.md#经典作用与适用范围) · [原 §33.9](https://github.com/the-omega-institute/trureturing-books/blob/19b800373421b28780bf33457a2c5287b80a2628/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability) · [四问账本](https://github.com/the-omega-institute/trureturing-books/blob/main/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)

## 复算

在本目录以 Python 和 python-flint 0.9.0 运行。程序核对输入来源的 SHA-256，复用单线程 256 位 Arb 的零点计数与相位包围，再以整数和有理数核对 63 个系数向量、6 行候选、两带及各项本原限制。矩阵迹另外核对两个延拓的代价与整基变化下的数值。实际运行退出值为 0。[复算程序](ch39-first-zero-intrinsic-pullback-cost.py)

~~~sh
python3 -B ch39-first-zero-intrinsic-pullback-cost.py
~~~
