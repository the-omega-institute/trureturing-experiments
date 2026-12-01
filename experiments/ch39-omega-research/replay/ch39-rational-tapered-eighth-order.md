# 同编号高度位移的八阶纯有理重放

固定公开实验 `63eb2367` 的窗 $T=32768$、$W(u)=30u^2(1-u)^2$ 和频率 $m=2,\ldots,64$。把实际与平滑高度各保留 **24 位二进制小数**后，八阶接收器在两列全部高度闭格上读对 **63/63**。七阶读对 **60/63**，在 $53,59,61$ 分别读出 $54,60,62$。八阶的最小对数取整余量大于 $0.006622227496$，出现在 $m=61$。24 位是一个充分精度。 [原 Arb 实验](ch39-tapered-residual-taylor-order.md) · [程序](ch39-rational-tapered-eighth-order.py)

| 通道 $m$ | 目标跳比 | 七阶 $L_7$ 闭区间 | 七阶取整 | 八阶 $L_8$ 闭区间 | 八阶取整 |
| ---: | ---: | --- | ---: | --- | ---: |
| 53 | 53 | [3.980432795868, 3.980714803679] | 54 | [3.968908747855, 3.969191174876] | 53 |
| 59 | 59 | [4.090544966476, 4.090860934667] | 60 | [4.075848397631, 4.076164914726] | 59 |
| 61 | 61 | [4.124197311457, 4.124524618557] | 62 | [4.109265592534, 4.109593495830] | 61 |

## 目录与复算

输入是按同一编号排列的两列 80 位定点高度。每份完整目录均为 72,152 个 12 字节大端无符号整数，整数 $c$ 表示闭格 $[(2c-1)/2^{81},(2c+1)/2^{81}]$。

| 目录 | 完整文件 SHA-256 |
| --- | --- |
| [实际纵坐标](ch39-prime-two-zero-heights.u96be) | `73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef` |
| [平滑计数中点](ch39-catalog-smooth-gauge-comparison-results.md) | `188d2ef22545068bf946fdf5d1ac937e7901913a241235c0de4fb78e4c6aa201` |

目录生成入口需要 Python 3.10 或以上和 `python-flint==0.9.0`，用 192 位 Arb 单线程重建平滑计数的上升支中点 $1+\vartheta(g_n)/\pi=n-\tfrac12$。它调用已发布的端点变号、导数和舍入认证，核对完整平滑目录摘要及 $N(32768)=39\,424$ 后写出整数文件。实际纵坐标由公开证书认证。 [平滑中点](ch39-smooth-midpoints-global-shell.py) · [平滑取整](ch39-catalog-smooth-gauge-comparison-count.py) · [实际高度认证](ch39-prime-two-integer-input.py)

从公开实验的 replay 目录执行下面两条 Python 命令。已有摘要一致的平滑整数文件可直接用于第二条。接收入口在 `-S` 下只使用 Python 标准库及本目录的有理接收器和它调用的有理区间代码。JSON 逐通道列出两阶的取整数、乘 $10^{12}$ 后向外取整的对数区间，以及到所读整数格边界的对数余量下界。 [有理接收器](ch39-rational-lcm-jump-receiver.py) · [有理区间代码](ch39-integer-wilson-prime-bands.py)

~~~sh
scratch="$(mktemp -d)"
python3 -B ch39-rational-tapered-eighth-order.py generate-smooth "$scratch/smooth.u96be"
python3 -B -S ch39-rational-tapered-eighth-order.py receive "$scratch/smooth.u96be"
~~~

接收器校验两份完整文件的长度和摘要，再把各列前 39,425 个代码换到 24 位格。若原 80 位码为 $c$，新码为 $C$，程序逐项验证 $2|c-2^{56} C|+1\le 2^{56}$，因此原闭格全在新闭格内。两列都严格递增，前 39,424 格全在 $(0,T)$，第 39,425 格全在 $T$ 之上。用于求和的每个同编号配对都在窗内。

## 整数求和与误差界

设 $\Delta=\gamma-g$，$\lambda=\log m$，$u=g/T$，$v=\Delta/T$，且 $a_j=W^{(j)}(u)v^j/j!$。从

$$
W(u+sv)e^{i\lambda(g+s\Delta)}
=e^{i\lambda g}\left(\sum_{j=0}^4 a_js^j\right)
 \left(\sum_{k\ge0}\frac{(i\lambda\Delta)^ks^k}{k!}\right)
$$

取总次数 $1\le j+k\le d$，对所有配对求和，再乘 $-2\pi\sqrt m/T$ 取实部，得到 $L_d$。在定点中心上，以 $G$ 和 $D$ 表示 $g$ 和 $\Delta$ 的 24 位整数码。每个 $a_j$ 都有分母 $(T2^{24})^4$，因为窗是四次多项式。按 $k$ 分组的整数和只乘表中的正弦或余弦整数，最后乘 $\lambda^k/k!$ 的有理区间和归一化区间。七阶整数和从八阶整数和中扣除总次数恰为八的项。

沿用每圈 4096 格、值尺度 $S=2^{48}$ 的余弦表，正弦移四分之一圈读取。用周频 $\log(m)/(2\pi)$ 的有理区间中点乘 $S$ 后取最近整数，程序认证所得周频近似的每单位高度误差不超过 $1/S$ 圈。相位取整再增加至多 $1/S$ 圈。令 $\tau_+$ 为 $2\pi$ 的有理上界，表值和插值取整共计 $4/S$，线性插值余项至多 $(\tau_+/4096)^2/8$。每个中心相位的正弦或余弦误差均被

$$
\eta=\frac{(\tau_+/4096)^2}{8}+\frac4S+\frac{\tau_+(T+1)}S
$$

包住。$\pi$ 用有理反正切区间，$\sqrt m$ 用整数平方根夹逼，位移幂中的 $\lambda$ 用原有对数区间向外扩到二进制格。 [有理表、相位规约与对数区间](ch39-rational-lcm-jump-receiver.py)

令 $\epsilon=2^{-25}$ 为单个高度半格宽，帽号表示定点中心。精确整数位移矩给出 $M_r=\sum_n(|\widehat\Delta_n|+2\epsilon)^r$。窗内 $|W^{(j)}(u)|/j!$ 的上界 $w_j$ 依次为 $15/8,15,30,60,30,0$，最后一项对应 $j=5$。设 $\lambda_+$ 为对数上界，$b_{jk}=w_j\lambda_+^k/(T^jk!)$。对每个 $(j,k)$，未归一化的取表及高度误差总和至多

$$
(\eta+\lambda_+\epsilon)b_{jk}M_{j+k}
+\epsilon\frac{(j+1)w_{j+1}\lambda_+^k}{T^{j+1}k!}M_{j+k}
+2\epsilon(j+k)b_{jk}M_{j+k-1}.
$$

第一项来自表值误差与起点相位移动。沿从中心到闭格内任意点的线段，$g$ 的移动至多 $\epsilon$，因此对 $W^{(j)}(g/T)/j!$ 求导给出第二项。位移移动至多 $2\epsilon$，对 $\Delta^{j+k}$ 求导给出第三项。程序把各界相加，扩大对数区间，再乘正归一化区间。高度在各自闭格内可独立移动。

若整个 $L_d$ 区间严格夹在 $\log(J-\tfrac12)$ 的上界与 $\log(J+\tfrac12)$ 的下界之间，便确定 $\exp(L_d)$ 的最近整数为 $J$。程序先完成两阶全部取整，再用逐项累积的整数最小公倍数计算目标跳比。这项有限结果依赖给定的同编号两列高度。第 39 章原四问仍开放。 [原书 §33.9](https://github.com/the-omega-institute/trureturing-books/blob/main/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)
