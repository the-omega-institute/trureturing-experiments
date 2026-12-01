# 三枚近相位实际参考在精确同能标时的规范误差

固定第一靶点 #99596、第一参考 #132 和第一反馈强度 \(s=0.77845\)。原始镜像 \(12+1\) 塔、两圈规范及九味汤川流的首根记为 \((w_*,L_*,A_*)\)，其中 \(A_*=\alpha_*^{-1}\)。第二靶点为 #4194321。给定一枚实际参考，只解 \((w,t)\) 两个未知量，使第二组在**同一个精确的 \(L_*\)** 处满足 \(F_2=G_2=0\)。第二组的共同逆耦合取末端弱支 \(A_2=\alpha_2^{-1}\)。每个指定参考在原闭窗与 \(0\le t\le1\) 内都有唯一这样的解。[原模型及连续参考的精确三元组](https://github.com/the-omega-institute/trureturing-experiments/blob/6389f53789bf6c134d7a56dc4dbccfd5ea3fc121/experiments/ch39-omega-research/replay/ch39-two-target-full-gauge-triple-reference-domain.md)

首根的 \(w_*\in[-0.40540081880325,-0.40540081880324]\)，\(L_*\in[28.33692493244579,28.33692493244593]\)，\(A_*\in[7.76184761053630,7.76184761053643]\)。能标 \(1000e^{L_*}\in[2025676697857938.72,2025676697858194.47]\) GeV。以下区间端点均向外舍入。

| 第二参考 | 第二强度 \(t\) | \(w-w_*\) | \(A_2-A_*\) |
| ---: | --- | --- | --- |
| #181 | \([0.087292590508,0.087292590538]\) | \([-0.000000000000157,-0.000000000000138]\) | \([-0.0068994979844,-0.0068994979833]\) |
| #657482 | \([0.510928310597,0.510928310623]\) | \([-0.0000146389758,-0.0000146389756]\) | \([0.0009765589684,0.0009765589694]\) |
| #8950460 | \([0.468610175837,0.468610175863]\) | \([-0.0000015251683,-0.0000015251682]\) | \([0.0001249371572,0.0001249371582]\) |
| #191716669 | \([0.462615461274,0.462615461301]\) | \([-0.0000000937153,-0.0000000937152]\) | \([0.0000061640545,0.0000061640555]\) |

由 #657482 到 #8950460，阈值与逆耦合的绝对误差分别缩小 \([9.5982,9.5983]\) 倍和 \([7.8164,7.8165]\) 倍。再到 #191716669 分别缩小 \([16.2744,16.2745]\) 倍和 \([20.2686,20.2687]\) 倍。#191716669 的逆耦合绝对误差比 #181 小 \([1119.31,1119.32]\) 倍。四者中 #181 的阈值绝对误差最小，其逆耦合偏差约为 \(-0.006899498\)。公版在阈值和能标接近时给出的浮点比较约为 \(0.00696\)。本表的比较全部使用精确能标 \(L_*\)。[公版 #181 附近的试探](https://github.com/the-omega-institute/trureturing-experiments/blob/6389f53789bf6c134d7a56dc4dbccfd5ea3fc121/experiments/ch39-omega-research/replay/ch39-two-target-full-gauge-triple-reference-domain.md)

## 实际序号、双倍角与独立谱

记 \(u,v\) 为原钟周数，实际输入为 \(\gamma_n(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})/(2\pi)\pmod1\)，其中 \(\theta_d=\arccos(1-d/1734)\)。比较的是 \((2u,2v)\bmod1\) 两坐标各自的最短圆周差，以最大的绝对分量作距离。连续精确解的角源自固定公版。三枚序号由上游按双倍角接近程度给出，本复算逐枚核对其容差和实际序号。[连续参考的角区间](https://github.com/the-omega-institute/trureturing-experiments/blob/6389f53789bf6c134d7a56dc4dbccfd5ea3fc121/experiments/ch39-omega-research/replay/ch39-two-target-full-gauge-triple-reference-domain.md)

| 第二参考 | 给定容差（周） | 双倍角最大差（周） | 高度切口的分子（分母为 \(2^{24}\)） |
| ---: | ---: | --- | --- |
| #181 | 对照 | \([0.030990733454,0.030990803071]\) | \((6173907702,6173907703)\) |
| #657482 | \(10^{-3}\) | \([0.000498863494,0.000498883351]\) | \((6872300791677,6872300791678)\) |
| #8950460 | \(10^{-4}\) | \([0.000094662056,0.000094731673]\) | \((75584195190927,75584195190928)\) |
| #191716669 | \(10^{-5}\) | \([0.000003059700,0.000003079557]\) | \((1317364515354079,1317364515354080)\) |

对各输入用两个有理高度切口夹住纵坐标。全临界带累计零点数在两端为 \(n-1,n\)，Hardy \(Z\) 严格异号。故切口内恰有一枚按重数计的零点，位于临界线上，编号为 \(n\)。另核对 192 位 Arb 纵坐标球严格位于切口内。七枚输入分别把各自的高度球代入原镜像铅笔，五荷依次取 \((1,-4,6,2,-3)\)。每荷在平方能量 \(0,20000\) 验证负惯性为 \(0,9\)。首个弧极点在其上，极点以下的铅笔随能量严格递减。各轻层的两侧负惯性从 \(j-1\) 增至 \(j\)，二分使两探针间距不超过 \(2^{-72}\)。分开的九层分别化成质量对数 \(\tfrac12\log E-\log32\)。[原始镜像谱和单调性](https://github.com/the-omega-institute/trureturing-experiments/blob/6389f53789bf6c134d7a56dc4dbccfd5ea3fc121/experiments/ch39-omega-research/replay/ch39-raw-mirror-amplitude-gauge-meetings.md)

四枚实际参考均在公版五维试探盒的双倍角投影之外。本次流和伴随只使用每枚实际参考各自的质量对数外包，并为每枚参考新建参数步管。连续角的导数证书只用于说明公版解与密度结果的适用范围。[公版五维试探盒](https://github.com/the-omega-institute/trureturing-experiments/blob/6389f53789bf6c134d7a56dc4dbccfd5ea3fc121/experiments/ch39-omega-research/replay/ch39-two-target-full-gauge-triple-reference-domain.md)

## 共用首根的区间证明

设 \(R=P\boldsymbol A\)，其中 \(\boldsymbol A\) 为末端三支逆耦合向量，\(P\) 的两行为 \((115,-333,218)/128\) 和 \((0,-1,1)\)。第一组以固定反馈求 \((w,L)\) 的根。第二组记 \(x=(w,t)\)，用含首根的长度区间 \(I_*\) 作参数，对每个 \(L\in I_*\) 验证同一个二维试探盒上的收缩映射。具体地，令 \(C\) 为固定可逆近似逆矩阵，\(x_0,L_0\) 为试探中心。映射 \(x-CR(x,L)\) 的像包含在
\[
x_0-CR(x_0,L_0)+(I-CD_xR)(x-x_0)-CD_LR\,(L-L_0)
\]
中，偏导都取同一实际参考的盒上区间。区间像严格向内，\(I-CD_xR\) 的加权范数小于一。首组同理，此时 \((w,L)\) 都是求根变量。闭交后在已认证包围的中心再作一次点积分，收紧根与弱支值的区间。[规范伴随与点流](https://github.com/the-omega-institute/trureturing-experiments/blob/6389f53789bf6c134d7a56dc4dbccfd5ea3fc121/experiments/ch39-omega-research/replay/ch39-two-target-full-gauge-triple-reference-domain.py)

在各狭盒上逐一确认 90 个分组事件时刻严格分开。每个靶点事件的 12 个副本合成一个带重数的跳跃。锚点用 24 阶区间 Taylor 与 Picard 步管封住完整矩阵流。伴随到事件时给出推迟开启的响应。按同样的均值公式包围末端弱支，再做区间减法。因为次组证明对 \(I_*\) 中的每一个长度成立，代入真正的首根 \(L_*\) 得到精确同标。差值区间允许首根的全部不确定度，并包含对应于同一个 \(L_*\) 的差。无需假定两组的长度误差独立。

另外对每枚参考，取覆盖 \(t\in[0,1]\) 的较宽 \((w,L)\) 盒。固定谱的全强度参数像严格向内，把每个强度的唯一规范根收入该盒。公版的按强度逐一全窗唯一性适用。使用允许阈值换序的均值偏导，对任意两个强度的根连线积分，Cramer 公式给出负的 \(\Delta L/\Delta t\)。所以各参考在物理强度窗内至多一次达到 \(L_*\)。[全窗唯一性](https://github.com/the-omega-institute/trureturing-experiments/blob/5240f2851e412d145dff68f21e427484bfe703b9/experiments/ch39-omega-research/replay/ch39-two-target-reference-existence-domain.md) · [允许阈值换序的平均导数](https://github.com/the-omega-institute/trureturing-experiments/blob/7511086aaf2db418ccf998c791ad5291fda261c8/experiments/ch39-omega-research/replay/ch39-fixed-actual-references-exact-common-scale.md)

五个狭盒的最小事件间距大于 \(9.35\times10^{-6}\) 个对数单位，加权收缩率均小于 \(0.222\)。四个全强度盒的收缩率均小于 \(0.067\)，根尺度的割线斜率均落在 \([-0.013237,-0.009217]\)。

## 与公版结果的关系

两靶点若共用实际参考 #35，即使两侧强度独立，两规范根的对数能标仍至少相差 \(0.026966278633\)，逆耦合至少相差 \(0.010015325100\)。公版随后证明独立参考的共同能区，并给出实际参考 #161、#92 在 \(L\in[28.330,28.340]\) 的精确同标。本次固定第一组参考与强度，对四枚实际第二参考给出精确同标处两项观测量的符号和大小。[共用 #35](https://github.com/the-omega-institute/trureturing-experiments/blob/05efcc1ac314b775c3d8934820d139cfbca8266a/experiments/ch39-omega-research/replay/ch39-two-positive-zeros-common-gauge-scale.md) · [独立参考的共同能区](https://github.com/the-omega-institute/trureturing-experiments/blob/5240f2851e412d145dff68f21e427484bfe703b9/experiments/ch39-omega-research/replay/ch39-two-independent-reference-energy-overlap.md) · [固定 #161、#92](https://github.com/the-omega-institute/trureturing-experiments/blob/7511086aaf2db418ccf998c791ad5291fda261c8/experiments/ch39-omega-research/replay/ch39-fixed-actual-references-exact-common-scale.md)

连续参考的精确三元组位于公版认证的小盒。全临界带计数已排除高度 \(10^9\) 以内的实际零点命中那个连续根。局部密度 \(d(a,b)=Cab+o(ab)\)（原周数单邻域 \(111.84<C<172.16\)）描述在精确同标下两项误差进入矩形的比例。四份有限序号证书均在精确同标处给出两项严格非零的误差，逐枚排除固定首组下的精确三元组。其他实际序号是否能在公版根邻域之外精确匹配，以及原第 39 章四问，仍开放。[高度十亿排除](https://github.com/the-omega-institute/trureturing-experiments/blob/5ec2d3b6afc1d8da2a30e368f89b8cf4df960e37/experiments/ch39-omega-research/replay/ch39-billion-height-actual-reference-exclusion.md) · [局部矩形的自然密度](https://github.com/the-omega-institute/trureturing-experiments/blob/75cb57af384203e6bb8d91156af9b110bfa74736/experiments/ch39-omega-research/replay/ch39-local-density-exact-energy-triple.md)

## 复算

在包含所钉公开源的实验仓库根目录执行。Python 3.12.13、NumPy 2.5.4、python-flint 0.9.0、FLINT 3.6.0。谱、流和伴随用 160 位 Arb，零点切口用 192 位，FLINT 单线程。程序在加载前检查公版三元组源码及公版结论的 SHA-256，复用上游清单核验其传递依赖。也可用 `--sources` 指向按公版说明提取的只读源码快照，快照另需包含本页引用的两份公版结论文档和三元组源码。输出为一行 JSON，`e15` 与 `e21` 分别表示乘 \(10^{-15}\) 与 \(10^{-21}\) 的向外取整整数，`Q_GeV_e2` 用 \(10^{-2}\) GeV 刻度。[复算源码](ch39-first-phase-hit-actual-gauge-observables.py)

~~~sh
python3 -B experiments/ch39-omega-research/replay/ch39-first-phase-hit-actual-gauge-observables.py
~~~

工作树与从固定 Git 对象提取的 66 文件源码快照各复算一次，均退出 0，标准输出逐字节相同。源码 SHA-256 为 `28bed6a2b3f8b18fed1abb84a99531d9dab5949cf09dd80b5d2e8d9816493b38`，标准输出（含末尾换行）SHA-256 为 `8a707a9b6bb0c8294a18cc56f6a96cf494e8c01bdf3e32840de39e30b76e49f2`。
