# 原始镜像两枚目标对每个共同参考均有唯一规范根

在原始镜像透射的十三塔模型中，固定目标为第 99596 与第 4194321 枚黎曼正零点。每个目标各有十二座同谱塔，两者共用一座参考塔。对整个参考双角环面上的每一点，以及每个九味汤川反馈强度 \(s\in[0,1]\)，两个目标分别在原闭窗内恰有一个三支规范交汇。结论也允许每个目标独立选取区间内的反馈强度。原闭窗为
\[
D=[-9/20,-2/5]\times[12\log 10,13\log 10],
\qquad Q=1000e^L\,\mathrm{GeV}.
\]
两根都落在 \([-.425,-.40015]\times[28.06,28.72]\) 的内部。该矩形的四面符号给出存在性，固定公版的全窗割线行列式给出唯一性。存在域的归一角面积为 \(1\)，未覆盖面积为 \(0\)。[全窗唯一性与同参考能标分离](https://github.com/the-omega-institute/trureturing-experiments/blob/6edf5566588be9ca9dcd5e777754fe4c7469c9df/experiments/ch39-omega-research/replay/ch39-two-zero-paired-flow-reference-residual.md)

## 参考塔的九层对数和

复算按固定高度切口重新核验第 35、99596、4194321 枚的零点计数和 Hardy \(Z\) 端点符号，再用各高度球认证五荷九层弧谱。第 35 枚的参考谱用于锚定耦合残差。任意参考的五荷共用同一对钟相位。若原双钟以周数表示为 \((u,v)\)，原始镜像依赖 \((x,y)=(2u,2v)\bmod 1\)。在 \(x,y\) 中用归一闭单位方形复算，原环面每个闭格有四份原像，周期接缝及其交点均计入。[原始镜像铅笔与阈值](https://github.com/the-omega-institute/trureturing-experiments/blob/6edf5566588be9ca9dcd5e777754fe4c7469c9df/experiments/ch39-omega-research/replay/ch39-raw-mirror-amplitude-gauge-meetings.md)

令 \(T_q\) 为零能十九站铅笔的九站轻主块，\(\lambda_{q,j}\) 是该块的排序本征值。两个钟只进入前六站和接下来三站之间的十二条轻边。对这个 \(6+3\) 分块，记两个对角块为 \(A,D_3\)，交叉块为 \(B\)。行列式等于 \(\det(A)\det(D_3-B^*A^{-1}B)\)。程序将后三阶行列式展开成两个钟变量的 Laurent 多项式。厄米性将正负指数配成实三角项。对一个有边长 \(1/n\) 的闭格，程序在格心计算常数和两个一阶项，并对每组写成 \(\operatorname{Re}(C_ke^{2\pi iq k\cdot(x,y)})\) 的项加上余项界
\[
 |C_k|\frac{\pi^2 q^2}{2n^2}(|k_1|+|k_2|)^2 .
\]
每荷先用有效相位 \((qx,qy)\bmod 1\) 的闭格覆盖认证自身的行列式下界。计算两圈残差时再用共同 \((x,y)\) 的闭格同时取五个行列式。

原连续弧谱的第 \(j\) 个轻层 \(E_{q,j}\) 满足
\[
 \frac{\lambda_{q,j}-0.00007}{1.001}<E_{q,j}\le \lambda_{q,j}.
\]
这里 \(0.00007\) 界定重块的 Schur 损失，\(1.001\) 来自轻层区间内的弧能量依赖。复算比对重建的势、边、弧权及透射系数，并重跑公开的全角谱比较检查。每荷在 \(16^2\) 个有效角格的中心提出静态本征对，逐格用 Arb 验证 Gram 矩阵与对角化残差。若它们相对单位阵与提议对角阵的范数误差为 \(g,e\)，每个排序本征值的误差至多 \((e+g\max_j |d_j|)/(1-g)\)。格心向全格的算子范数变化至多 \(\sqrt{8}\pi/16\)，由钟边最大行度二、列度四给出。第一层下界还可用行列式下界除以其余八层上界的乘积来提高。该过程也包围有重数的谱。[公开弧谱比较及一圈积分](https://github.com/the-omega-institute/trureturing-experiments/blob/6edf5566588be9ca9dcd5e777754fe4c7469c9df/experiments/ch39-omega-research/replay/ch39-two-zero-one-loop-reference-cancellation.md)

设 \(m_{q,j}=\tfrac12\log E_{q,j}-\log32\)，参考塔的 \(U_q=\sum_j m_{q,j}\) 由 \(\tfrac12\log\det T_q-9\log32\) 加一项小修正得到。把逐秩静态下界代入上面的谱比较，就得到此修正的区间。全窗每荷有 117 个轻阈值在终点以前开启，重阈值在终点以后。本证书将参考谱的九个对数按荷合并进 \(U_q\)，逐秩包围只用于两圈响应的余项。

## 四面符号与根数

令 \(\boldsymbol A\) 为末端三支逆规范耦合，并取
\[
P_1=(115,-333,218)/128,\quad P_2=(0,-1,1),\qquad R=P_1-P_2/40.
\]
\(R\boldsymbol A=P_2\boldsymbol A=0\) 等价于三支耦合相等。对每个待查面，复算用第 35 枚参考、\(s=1\) 及面中点作为残差锚点。\(w=-.40015\) 面沿 \(L\) 细分成八个闭段，各用自己的中点。完整九味矩阵 Taylor 积分给各锚点残差的区间。前向流和后向伴随使用每段 1024 个时间步，包围面内参数变化和整个 \([0,1]\) 的反馈变化。所用有号投影的强度导数均严格为正，故从 \(s=1\) 改到任意 \(s\) 的残差增量落在 \([-\sup\partial_s,0]\)。

对固定面内参数和反馈强度，将 **一座** 参考塔的有序质量对数从实际第 35 枚插值到当前参考。对投影行 \(H\in\{R,P_2\}\)，推迟荷 \(q\) 的第 \(j\) 个阈值，其响应为 \(Hb_q+\rho_{q,j}\)。一圈系数 \(b_q\) 固定，\(\rho_{q,j}\) 由该事件上的规范伴随、沿程逆耦合和两圈阈值矩阵包围。重合事件的跳跃相加，参数连续，沿插值积分可越过重合点。程序为各荷选取一个常数 \(c_q\)，得到参考改变量的包围
\[
 \sum_q (Hb_q+c_q)\bigl(U_q-U_q^{35}\bigr)
 +\sum_{q,j}[\rho_{q,j}-c_q]\,[m_{q,j}-m^{35}_{q,j}].
\]
第一项逐闭格用共同参考的行列式取界。第二项由带符号的伴随包围和逐秩质量对数差给出。两项与面中点残差、面内参数变化和反馈变化相加。参与面检验的完整流中，三支逆规范耦合始终大于 \(6.298065297114\)。[原两圈规范和九味流的伴随证书](https://github.com/the-omega-institute/trureturing-experiments/blob/6edf5566588be9ca9dcd5e777754fe4c7469c9df/experiments/ch39-omega-research/replay/ch39-two-zero-paired-flow-reference-residual.md)

下表列出有号残差在整个对应面上的严格正裕量下界。公共覆盖有 3100 个闭格，深度 4、5、6、7 的叶数分别为 4、356、2564、176。五荷的有效相位行列式另用 106、124、52、160、100 个闭格认证。所有闭格覆盖的归一面积均精确等于 \(1\)。

| 目标 | \(w=-.425\)，\(R\boldsymbol A\) | \(w=-.40015\)，\(-R\boldsymbol A\) | \(L=28.06\)，\(-P_2\boldsymbol A\) | \(L=28.72\)，\(P_2\boldsymbol A\) |
| --- | ---: | ---: | ---: | ---: |
| 99596 | 0.061694624371 | 0.050511420321 | 0.111154921941 | 0.065740992730 |
| 4194321 | 0.112378497001 | 0.000001382087 | 0.094375481844 | 0.082548916455 |

固定任一参考与 \(s\)，按上述符号对连续残差用 Poincaré–Miranda 定理，内矩形至少有一根。严格符号将根置于矩形内部。复算随后在原闭窗重跑公版的平均雅可比行列式检验。平均雅可比行列式落在 \([-19.305647966104,-5.793825359767]\)。两点之间整条割线的平均雅可比可逆，故相同参考和强度下全闭窗至多有一根。由此，原窗的 \(w\) 两面距唯一根分别至少 \(0.024999999999\)、\(0.000149999999\)，\(L\) 两面分别至少 \(0.428978884071\)、\(1.213606208922\)。全部原闭面及其交点无根。面检验和全窗割线检验均包含 \(s=0\) 和 \(s=1\)。\(s=0\) 时保留纯规范两圈项。适用范围为固定原始镜像模型的两枚目标与自由共同参考。第 39 章原四问仍开放。[固定公版的割线证明](https://github.com/the-omega-institute/trureturing-experiments/blob/6edf5566588be9ca9dcd5e777754fe4c7469c9df/experiments/ch39-omega-research/replay/ch39-two-zero-paired-flow-reference-residual.md)

## 复算

从书库根目录执行。脚本从固定公开提交 \(\texttt{6edf5566588be9ca9dcd5e777754fe4c7469c9df}\) 及其锁定对象提取源码，临时文件留在项目缓存。环境为 Python 3.12.13、NumPy 2.5.4、python-flint 0.9.0。谱与流使用 160 位 Arb，零点切口使用 192 位。成功退出时，标准输出为一行 JSON。字段后缀 \(\texttt{e12}\) 表示以 \(10^{-12}\) 为单位向外舍入的整数。含末尾换行的标准输出 SHA-256 为 \(\texttt{234bd40b3964d82e3c3542c08da71de76d8c2413576b9f485c9c4705ef19765f}\)。[复算源码](ch39-two-target-reference-existence-domain.py)

~~~sh
python3 -B .cache/ch39-experiments-public/experiments/ch39-omega-research/replay/ch39-two-target-reference-existence-domain.py \
  > .cache/ch39-two-target-reference-existence-domain.json
shasum -a 256 .cache/ch39-two-target-reference-existence-domain.json
~~~
