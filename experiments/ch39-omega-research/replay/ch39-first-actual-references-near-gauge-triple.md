# 哪一枚实际零点最先靠近规范三元组的双钟相位？

固定靶点 #99596、#4194321、第一参考 #132 和第一强度 $0.77845$。令 $(u_*,v_*)$ 为两组共用阈值、能标和逆耦合的已定位连续解所需的第二参考相位，坐标以原双钟周数计。输运读取双倍周数。按正虚部排序，对每枚实际零点 $\gamma_n$ 计算它在两只钟上离该解各有多远。两项误差同时严格小于给定容差的首个编号如下。[固定模型与相位根](https://github.com/the-omega-institute/trureturing-experiments/blob/6389f53789bf6c134d7a56dc4dbccfd5ea3fc121/experiments/ch39-omega-research/replay/ch39-two-target-full-gauge-triple-reference-domain.md)

| 双倍周数容差 | 首个编号 | 纵坐标，约 | 第一钟有号误差，约 | 第二钟有号误差，约 | 此前排空的候选高度段 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| $10^{-3}$ | 657,482 | 409,621.047478 | $-4.989\times10^{-4}$ | $-7.8\times10^{-6}$ | 227 |
| $10^{-4}$ | 8,950,460 | 4,505,169.104989 | $-8.78\times10^{-5}$ | $-9.47\times10^{-5}$ | 250 |
| $10^{-5}$ | 191,716,669 | 78,521,043.977385 | $-3.07\times10^{-6}$ | $+3.0\times10^{-7}$ | 437 |

每行都以全临界带计数排除了全部更早的编号，并将命中者定位在临界线上。这里的容差按两只钟的相位定义。将这些实际参考带回九味流后，物理阈值和逆耦合的误差还须按该流求解。另有证书给出精确能标下物理误差的局部密度，并排除了高度十亿以内的精确相位命中。[物理量的局部密度](ch39-local-density-exact-energy-triple.md) · [精确命中的有限高度排除](ch39-billion-height-actual-reference-exclusion.md)

## 把所有更早的零点纳入检验

写 $\theta_d=\arccos(1-d/1734)$，$\nu_1=(\theta_{724}-\theta_{244})/\pi$，$\nu_2=(\theta_{804}-\theta_{244})/\pi$，$r=\nu_2/\nu_1$。令 $U=2u_*,V=2v_*$。误差按模一距离度量，故在容差 $\varepsilon$ 内当且仅当存在整数 $k,\ell$ 使

$$
|\nu_1\gamma-k-U|<\varepsilon,\qquad
|\nu_2\gamma-\ell-V|<\varepsilon .
$$

这涵盖原双钟环面上的四个半周平移。给定正高度上界 $H$，只需检查 $0\le k\le\lceil\nu_1H\rceil$。由上式有

$$
|\ell-rk-(rU-V)| < (1+r)\varepsilon .
$$

取 $D=2^{100}$、$p=\lfloor Dr\rfloor$。将 $D(rU-V\pm(1+r)\varepsilon)$ 用已认证根角向外包围，并计入 $0\le k(Dr-p)<k$ 的误差，即可写出整数余数的必要条件。对试探上界以下的每个前缀，用两个整数地板和的差计数，再用二分定位每个候选 $k$。同一 $k$ 至多留一个 $\ell$。独立复核逐个绕行累加整数余数，所得三组首个编号、绕行数及排空段数一致。[地板和与直接余数扫描](ch39-billion-height-actual-reference-exclusion.py)

对每个候选 $(k,\ell)$，在高度轴上取两段

$$
\left(\frac{k+U-\varepsilon}{\nu_1},\frac{k+U+\varepsilon}{\nu_1}\right)
\quad\text{和}\quad
\left(\frac{\ell+V-\varepsilon}{\nu_2},\frac{\ell+V+\varepsilon}{\nu_2}\right)
$$

的交集。脚本对相位根包围内的所有 $U,V$ 取外包，两端再分别向外移到严格分隔的二进制有理数。若左右 $N(T)$ 相等，则整段排空。不同 $k$ 的第一钟高度窗依次分离，因为 $2\varepsilon$ 加上 $U$ 包围宽度远小于一周。首个非空外包内的两个计数恰为 $n-1,n$。随后对同一对绕行取**对全部根角都成立的内区间**，向内舍入端点后计数仍为 $n-1,n$。带编号的区间零点计算再核对其实部为 $1/2$、整段纵坐标严格落在内区间。这同时认证模一的严格不等式、单重性和首个命中。三行首个绕行对依次为 $(53733,60992)$、$(590979,670821)$、$(10300237,11691819)$。原第 39 章四问仍开放。

## 复算

在公开实验仓库根目录使用 Python 3.12 和 python-flint 0.9.0。程序先核对相位证书源码的 SHA-256，再用 160 位 Arb 算术求两个钟频。输出含三行的精确端点、绕行对、计数和有号相位误差外包，标准输出 SHA-256 为 `69792d9208e46bbf1d9ab5a11968ccd9259fa733712eaa56d102388b7cfe8fa4`。[复算源码](ch39-first-actual-references-near-gauge-triple.py)

~~~sh
python3 -B experiments/ch39-omega-research/replay/ch39-first-actual-references-near-gauge-triple.py
~~~
