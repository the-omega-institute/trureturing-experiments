# 上端点合流的全窗口局部放大率严格比较

固定首帖的 $k=1$、形状律 $T=-1,2$（概率 $2/3,1/3$）、六个平移 $b_j=(j-1/(2j))^2-2$、补偿速率域 $[15/8,5]$。令 $A_5(\beta)$ 为三枚互异速率从内部合流于 5、严格正概率权（例如等权）时，$u=\beta^3$ 对六点读数无穷范数的局部放大率极限。对全部 $0<|\beta|\le10^{-3}$，有
$$
0.159\beta^2 < 1-\frac{A_5(\beta)}{A_5(0)} < 0.160\beta^2,
\qquad
3811441.155351 < A_5(0)<3811441.155352.
$$
故合流到 5 的极限在窗口中于零耦合严格最大。这个量化余量包含任意小的非零耦合，补足此前仅有端点值与整窗粗界的比较。证据为手工推导（ARGUED）和 Python 3 标准库精确有理区间证书。

### 射流与实积分的桥接

使用《OMEGA 数学》§8.1 的 $J_N(\mathbb Q)$、指数加法和截断乘积微分，先计算 $K(s)=e^{-s^2}(2e^{-s}+e^{2s})/3=\sum_{n\ge0}c_ns^n$。形式变量映到 $s=\beta\sqrt v$。归一化给 $c_0=1$，零均值和方差补偿给 $c_1=c_2=0$，接着 $c_3=1/3,c_4=c_5=-1/4$。权重与速率变分同样通过乘积和正配分函数的倒数求归一化读数。当前钉版 08c4ab6859286ebbfd9c7da5ae2a860fbf4b0b36，官方冻结状态片中 OmegaJetCalculus.exp_add 与 OmegaJetCalculus.deriv_mul_equivAt 均为 theorem，官方公理为 propext，strict_omega.axioms=[]。实积分、有限差商极限、余子式及下面的区间界另作手工论证。 [源章 §8.1](https://github.com/the-omega-institute/trureturing-books/blob/b0a22a8bfe4517c58a91aae98f7f38208adb1f4a/books/omega-math/zh/ch08-dfinite-jets-and-cayley-unification.md#sec-ch08-dfinite-jet-ring) · [冻结状态片](https://raw.githubusercontent.com/the-omega-institute/trureturing/08c4ab6859286ebbfd9c7da5ae2a860fbf4b0b36/Golden/Frozen/state/D5/S3/Quantum/AURICOmega/OmegaJetCalculus.lean.json)

记 $t_j=b_j+5\ge13/4$，$H_p=\int_0^\infty v^p e^{-t_jv}K(\beta\sqrt v)\,dv$。三个取值列、三个速率导数列的 Hermite–Newton 差商在速率合并时趋于 $(-1)^n H_n/n!$，$n=0,\ldots,5$。令 $\mathcal L F=-\partial_b(F/Z)$，$Z=H_0$，则零阶列被消去，余下五个 $\mathcal L H_n$ 给出混合切向。差商连续性可由单纯形积分得到，所有有限阶积分由固定正速率下的多项式乘衰减指数支配。取每个互异内点基点的微扰再取合流极限。正配分函数保证归一化合法。非零耦合端点也按窗口内部趋近解释。

令 $G_p=\partial_u H_p+(\beta/3)H_{p+2}$。所加列属于五个混合切向的张成空间，因此消去混合变分后曲率信号保持原值。令 $h=1000\beta$，$\delta=10^{-3}$，则它们关于 $h$ 的第 $n$ 阶系数是
$$
[ h^n ]H_p=c_n\delta^n\frac{\Gamma(p+1+n/2)}{t_j^{p+1+n/2}},
$$
$$
[ h^n ]G_p=\left(\frac{n+3}{3}c_{n+3}+\frac{c_{n-1}}{3}\right)\delta^n\frac{\Gamma(p+1+(n+3)/2)}{t_j^{p+1+(n+3)/2}},
$$
约定 $c_{-1}=0$。因此 $G_p$ 的一次系数精确为零，此式也给出 $u=0$ 的连续导数。归一化余子式矩阵可以取
$$
D_{jn}=\frac{t_j^4}{n\,n!}(H_0H_{n+1}-H_1H_n),\quad
C_j=t_j^4(H_0G_1-H_1G_0),\quad P_j=t_j^4H_0^2.
$$
记 $w_j=(-1)^{j-1}\det D_{\widehat j}$，$N=\sum_j|w_j|P_j$，$S=|\sum_jw_j C_j|$。原始读数的左零向量是 $(w_jP_j)$。在五列满秩时，曲率方向加混合空间是一个超平面，最小的无穷范数由左零向量的符号向量达到，故 $A_5=N/S$。下面的全窗证书逐项验证每个余子式及总信号符号恒定且非零。这也保证极限附近的满秩性。

### 系数级证书

对任一幂级数 $F$，记 $\|F\|_R=\sum_n|[h^n]F|R^n$。取 $R=100$，于是 $z=0.1\sqrt v$。由指数卷积 $|c_n|\le[z^n]e^{z^2+2z}$，且 $z^2+2z\le v/2+0.04$，后者的指数至多 $2e^{v/2}$。记 $B_p=2p!/(t_j-1/2)^{p+1}$，则
$$
\|H_p\|_{100}\le B_p,\quad
\|G_p\|_{100}\le \frac{100}{3}(B_p+\tfrac65 B_{p+1})+\frac{B_{p+2}}{30}.
$$
第二式对导数用 $(100/3)(2\sqrt v+v/5)e^{z^2+2z}$，再用 $2\sqrt v\le1+v$，修正列使用 $v^2/30$。这些绝对可积的界也证明逐项积分及级数乘积的合法性。

乘积的系数范数次乘性及行列式 Leibniz 公式给出余子式的范数界（5! 乘各行最大界的乘积）。$N,S$ 的范数用有限和控制。截断到 20 阶后，整个 $|h|\le1$ 上的尾部绝对值不超过 $\|F\|_{100}|h|^{21}/100^{21}$。程序仅在系数层做 Cauchy 卷积，使用 Gamma 矩的有理数或夹逼平方根，所有区间端点外舍入到 $10^{-70}$。同号余子式的符号通过常数项严格超过余项绝对值总和来确定。由于 $H$ 无一次、二次项，$G$ 无一次项，$N$ 的一次和二次项及 $S$ 的一次项精确为零。不把两个常数项的区间差带入比较，直接用恒等式消去它们：
$$
1-\frac{A_5(\beta)}{A_5(0)}=\frac{S(h)/S(0)-N(h)/N(0)}{S(h)/S(0)}.
$$
将分子除以 $h^2$ 后，证书得到二阶系数 1.5936760057937152e-7（显示近似值），绝对高阶损失小于 1.388e-10，得到严格包络 (1.59228e-7, 1.59507e-7)，且 $|S(h)/S(0)-1|<10^{-6}$。尾部相对于常数项的界分别小于 4.759e-24、5.239e-17。这些数值显示仅供阅读，程序断言使用有理数。换回 $h=1000\beta$ 即得首式。

独立复算直接用 $v=y^2$，$J_n(a,t)=\int_0^\infty y^n e^{-(t+\beta^2)y^2+ay}dy$。完成平方求 $J_0$，分部积分得 $J_1=(1+aJ_0)/(2(t+\beta^2))$、$J_n=((n-1)J_{n-2}+aJ_{n-1})/(2(t+\beta^2))$。取 $a=-\beta,2\beta$ 按形状概率平均，原始矩阵直接求余子式，无截断行列式射流。85 位 Decimal 计算得到（此表独立数值核对，严格区间由上面证书提供）

| β | A₅(β) | (1−A₅(β)/A₅(0))/β² |
|---:|---:|---:|
| 0 | 3811441.155351040381600 | — |
| −0.001 | 3811440.548459859322341 | 0.159228794653 |
| −0.0005 | 3811441.003562084483196 | 0.159298228373 |
| 0.0005 | 3811441.003429939257886 | 0.159436911060 |
| 0.001 | 3811440.547402699152550 | 0.159506159599 |


目前的严格结论覆盖全速率在 5 合流的极限。一般互异速率的局部比较尚需控制耦合与速率缺量的交叉余项。可用关于速率的 Hermite–Newton 列构造对缺量 $d=\max_i(5-x_i)$ 连续的归一化信噪比，比较其在 $\beta$ 与零处的差减去共同合流值后的 $O(|\beta|d)$ 项，检验是否在全窗口小于此前 $d/2000$ 的零耦合余量。两组独立混合有限差商最优常数仍开放。

## 复算

在仓库根目录用 Python 3.9 以上版本运行。两个程序仅用标准库。第一份程序以有理区间检验整个耦合窗口，第二份用 85 位十进制精度独立复算五个测试点。后者用于交叉核对数值。

```sh
python3 -B experiments/ch39-omega-research/replay/upper-endpoint-coalescence/interval-certificate.py
python3 -B experiments/ch39-omega-research/replay/upper-endpoint-coalescence/gaussian-recurrence.py
```

程序保留[原证书](https://github.com/the-omega-institute/trureturing-books/issues/2020#issuecomment-7242521262)中的字节。严格区间程序的 SHA-256 为 `5615bb23b982aeb986ab9484fc1e2cffacaa7f86e5f7e5af6c17ec99a0a43be8`，Gaussian 递推程序为 `6e6ef814c2c84c171e83ad96260e397bc95554a880763e91ad7e46121ff70108`。
