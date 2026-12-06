# 同一球面和乐能否成为复射线上的局域量子信道？

[书库第39章统一路线 #8453](https://github.com/the-omega-institute/trureturing-books/issues/8453) 的曲率问题 [#8448](https://github.com/the-omega-institute/trureturing-books/issues/8448) 与合成问题 [#8449](https://github.com/the-omega-institute/trureturing-books/issues/8449) 有一个共享的验收条件。母模型的三元迁移应先在单原胞上产生输运，再确定它能否作用于 Hopf 商并与任意其他原胞合成。上游已经定义相位盲射线核 [QuaternionRayKernel](https://github.com/the-omega-institute/trureturing/blob/799b63b092787ff253bb053fbae2446e90554bdd/D5/S3/Quantum/AURICOmega/QuaternionRayKernel.lean)。

## 固定相位轴下的精确判据

单位四元数 $q$ 的 Hopf 读数为 $h(q)=qiq^{-1}$。记两个单位旋子给出的等距变换为 $T(q)=LqR^{-1}$，写 $R^{-1}iR=ci+w$，其中 $w\perp i$、$c^2+|w|^2=1$。沿同一输入纤维 $q e^{it}$，输出是

$$h(T(qe^{it}))=Lq(ci+e^{it}we^{-it})q^{-1}L^{-1}.$$

横向矢量 $w$ 随 $2t$ 转动。故输出构成半径 $\sqrt{1-c^2}$ 的纬度圆，直径恰为 $2\sqrt{1-c^2}$，用相位 $1,i$ 即可取到。固定轴的确定性下降成立当且仅当 $c=\pm1$。$c=1$ 时得到 Bloch 球旋转，$c=-1$ 时得到旋转与反足映射的复合。

书库 [§38.18.1 的相位轴协变式](https://github.com/the-omega-institute/trureturing-books/blob/13365cbf39b8addd8c4df85a919c85579d68f9a6/books/quantum-geometry/zh/ch38-s18-taiji-clifford-hopf-and-sixty-four-hexagram-fractran-gates.md#L63-L102) 已采用把相位轴纳入端点数据的办法。以 $i'=RiR^{-1}$ 为终点标记，则 $h_{i'}(Tq)=Lh_i(q)L^{-1}$，沿任何边成立。闭路回到固定原胞时仍需解释右和乐对标记轴的作用。

## 复合后的完全正性

另一候选模型是在每次输运前，给定 Hopf 射线后按均匀相位制备其代表元。对上一公式取条件平均，得到 $\mathbf r\mapsto c\operatorname{Ad}_L\mathbf r$，即旋转与单比特去极化映射的复合。两点相位 $1,i$ 按相同权重平均便给出相同的 Bloch 均值。它诱导线性的保迹映射

$$D_c(X)=cX+(1-c)\operatorname{Tr}(X)I_2/2.$$

规范化 Choi 矩阵为 $c|\Phi^+\rangle\langle\Phi^+|+(1-c)I_4/4$，因此沿 Bell 态的特征值为 $(1+3c)/4$，在三维正交补上为 $(1-c)/4$。在 $-1\le c\le1$ 下，这个模型可以施加于任意复合态的一侧当且仅当 $c\ge-1/3$。这给出独立于固定轴确定性下降的判据。均匀条件制备是新增模型假设，且每次重新制备会丢失纤维记忆。一般多拍过程需另行验证这项假设。

## 三个可复算的输入

使用仓库已有的 [最短弧输运](ch39-finite-shortest-arc-holonomy.py) 构造 $S^3$ 的球面 Levi–Civita 闭路。三角形的三个点分别为下表的整数四元数组，同一行按共同模长归一化。闭路起点为 $1$。

| 三角形后两点 | 和乐角余弦 | $c$ | 输出纤维直径平方 | Choi 特征值（1 重，3 重） |
| --- | --- | --- | --- | --- |
| $(3,4,0,0),(3,0,4,0)$，共同模长 5 | $15/17$ | $15/17$ | $256/289$ | $31/34,1/34$ |
| $(3,0,4,0),(3,0,0,4)$，共同模长 5 | $15/17$ | $1$ | $0$ | $1,0$ |
| $(9,12,0,0),(-10,-10,5,0)$，共同模长 15 | $-1$ | $-1$ | $0$ | $-1/2,1/2$ |

第一行是书中原来的三角形。同一输入射线的两个代表元 $1,i$ 经闭路分别给出 $i$ 与 $(161i+240j)/289$。第二行只旋转三角形，并保留原相位轴。几何和乐角相同，但平均信道由去极化系数 $15/17$ 变为无退相干旋转。因此即使采用均匀相位模型，和乐角的标量也不足以决定退相干或纯度。

第三行各边均非反足，三点 Gram 行列式为 $16/225$，而 $1+g_{01}+g_{12}+g_{20}=0$。应使用在此点有效的余弦式，半角正切式需要非零分母。它同时给出平均映射违反完全正性的 Bell 见证。

这三项都是数学模型内部的精确有理复算。要将第一行的 $1-c=2/17$ 视为物理去极化率，需要独立制备均匀相位的操作条件及可检验的测量协议。它也只描述一颗比特上的局域信道。三个原胞上的全局白噪声混合是另一项合成选择。

## 复算

从本仓根目录执行

~~~sh
python3 -B experiments/ch39-omega-research/replay/ch39-hopf-holonomy-channel.py
~~~

程序仅使用 Python 标准库和现有最短弧输运模块。用精确有理数检验三角形和乐、相位代表元的读数分离、相位平均及上述三个 Choi 谱。
