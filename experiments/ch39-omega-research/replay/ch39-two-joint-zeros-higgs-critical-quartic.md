# 两个实际联立交点的 Higgs 临界四次耦合

固定参考零点第 35 枚，在原始镜像透射模型的两个实际全反馈交点分别施加 \(\lambda(Q_\star)=0\)。以 \(V(H)=-m_H^2H^\dagger H+\lambda(H^\dagger H)^2\) 定义四次耦合，记满足该边界的 1 TeV 运行值为 \(\lambda_{\mathrm{crit}}\)。

| 目标零点编号 | \(Q_\star/\mathrm{GeV}\) 的闭区间 | \(\lambda_{\mathrm{crit}}(1\,\mathrm{TeV})\) 的闭区间 |
| ---: | ---: | ---: |
| 99596 | \([2020402431999872,2020448620544128]\) | \([0.111140757190,0.111143522659]\) |
| 4194321 | \([1944636246015872,1944680585216128]\) | \([0.111093001375,0.111095793630]\) |

第 4194321 枚减第 99596 枚的四次耦合差值落入 \([-0.000050521284,-0.000044963560]\)。两个包围均覆盖各自的精确规范根、轻阈值位置和区间积分余项。根的存在及原窗唯一性沿用公开证书。两份证书还分别证明了原磁端的单位荷净指标 \(+3\)。[第 99596 枚证书](https://github.com/the-omega-institute/trureturing-experiments/blob/05efcc1ac314b775c3d8934820d139cfbca8266a/experiments/ch39-omega-research/replay/ch39-raw-mirror-gauge-density-at-99596.md) · [第 4194321 枚证书](https://github.com/the-omega-institute/trureturing-experiments/blob/05efcc1ac314b775c3d8934820d139cfbca8266a/experiments/ch39-omega-research/replay/ch39-4194321-actual-joint-continuation.md)

## 标量方程与输入

用 \(s=\log(Q/(1\,\mathrm{TeV}))\)，以 \(A_i=4\pi/g_i^2\) 为三支规范逆精细结构常数。原轨道的 \(g_1\) 采用 \(g_1^2=(5/3)g_Y^2\)，所以标量方程使用 \(g_Y^2=(3/5)(4\pi/A_1)\) 和 \(g_2^2=4\pi/A_2\)。三组厄米味平方矩阵为 \(H_f=Y_fY_f^\dagger\)，其中 \(f=u,d,e\)。原一圈矩阵方程从给定的九个 1 TeV 奇异值出发，以 CKM 矩阵共轭初始化下型矩阵。令
\[
T=3\operatorname{tr}H_u+3\operatorname{tr}H_d+\operatorname{tr}H_e,\qquad
S=3\operatorname{tr}(H_u^2)+3\operatorname{tr}(H_d^2)+\operatorname{tr}(H_e^2).
\]
在原有的两圈规范与一圈 Yukawa 流上，采用一圈最小标准模型标量方程
\[
16\pi^2\frac{d\lambda}{ds}
=24\lambda^2+(4T-9g_2^2-3g_Y^2)\lambda
+\frac{3}{8}\bigl[2g_2^4+(g_2^2+g_Y^2)^2\bigr]-2S.
\]
固定单个 Higgs 弱双重态背景可把四次费米圈写成质量平方矩阵的平方迹。同一夸克双重态上的上型与下型质量块分别带 \(\widetilde H\widetilde H^\dagger\) 和 \(HH^\dagger\)，而 \(H^\dagger\widetilde H=0\)。因此四次迹中的混合交叉块为零，\(\operatorname{tr}(H_uH_d)\) 在这个一圈标量 beta 中的系数为零。两组夸克矩阵在 Yukawa 方程中的反对易项仍参与运行。每个 \(\operatorname{tr}(H_f^2)=\sum_i y_{fi}^4\)，色重数只乘在夸克两项上。 [原九味矩阵方程](https://github.com/the-omega-institute/trureturing-experiments/blob/05efcc1ac314b775c3d8934820d139cfbca8266a/experiments/ch39-omega-research/replay/ch39-all-strength-gauge-root-continuation.md#完整的一圈味矩阵与两圈规范流) · [同一归一约定下的一圈第三代标量方程](https://github.com/the-omega-institute/trureturing-experiments/blob/05efcc1ac314b775c3d8934820d139cfbca8266a/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#在同一两圈交点轨迹上检验-higgs-四次边界与电弱尺度)

五荷的表示、运行系数及质量开关都取自原模型。此诊断把新增阈值物质的直接 Higgs Yukawa、标量门户及有限匹配取零，令 \(\lambda\) 在每个阈值连续。原方程中两圈规范项依赖 \(A_i\)、开层数和三个味迹，一圈味矩阵项依赖 \(A_i\) 和味矩阵，因而加入 \(\lambda\) 后这两组方程仍先行闭合。在所取圈阶，阈值物质经已有规范流间接影响标量方程，\(g_3\) 也经已有运行间接进入。固定外部轨道及 \(\lambda(Q_\star)=0\) 后，标量初值问题只剩下已定的数据，无需引入新的独立紫外耦合。零边界本身是外加的诊断条件。 [原反馈项和阈值处方](https://github.com/the-omega-institute/trureturing-experiments/blob/05efcc1ac314b775c3d8934820d139cfbca8266a/experiments/ch39-omega-research/replay/ch39-light-yukawa-full-magnetic-rectangles.md#原模型与插值)

## 区间证据

- 在分母 \(2^{24}\) 的相邻高度端点上重验全临界带零点计数与 Hardy \(Z\) 的反号。第 35、99596、4194321 枚的左端整数分别为 \(1876945321,1252427438599,37524902927578\)。以实际高度的 Arb 包围构造原始镜像铅笔，复用逐秩惯性包围每荷九条轻层。每层以 \(\tfrac12\log E-\log 32\) 加原荷依赖位移给出阈值相对 \(Q_\star\) 的对数时间。每荷有 117 项，五荷共 585 项，余下重层都在 \(Q_\star\) 之后。 [原谱和阈值复算](https://github.com/the-omega-institute/trureturing-experiments/blob/05efcc1ac314b775c3d8934820d139cfbca8266a/experiments/ch39-omega-research/replay/ch39-raw-mirror-amplitude-gauge-meetings.py)
- 从已认证的 \(t=1\) 根盒出发，把 \(p=(w,L)\)、\(L=\log(Q_\star/(1\,\mathrm{TeV}))\) 代入 \(p-CPA(p)\)。\(P\) 是两行规范投影，\(C\) 是固定可逆预条件矩阵。在原盒中用公开伴随包围该映射的导数，计入移动阈值的跳项。在权范数 \(\max(|\Delta w|,|\Delta L|/16)\) 下，两个导数范数上界分别为 \(0.099563325491\) 和 \(0.063524336639\)。在五次收缩中，每次用完整矩阵方程认证盒中点的端点，再用均值形式取必要根像与当前盒的交。末次 \(L\) 包围分别为 \([28.334317851083,28.334340668355]\) 与 \([28.296096069564,28.296118819614]\)。 [含阈值跳项的伴随](https://github.com/the-omega-institute/trureturing-experiments/blob/05efcc1ac314b775c3d8934820d139cfbca8266a/experiments/ch39-omega-research/replay/ch39-all-strength-gauge-root-continuation.md#含反馈的伴随与移动阈值)
- 对每个根盒，在绝对对数时间轴上包住每次阈值开关，把重叠的时间区间合并。开关区间之外开层数固定，先验证 Picard 管，随后用三次 Taylor 多项式加管内四阶余项推进。开关区间内用可能的开层数包围右端，在同样验证过的管内积分导数，覆盖任意允许的开关顺序。各步长度至多 \(1/32\)。两个最终流管的三支 \(A_i\) 下界分别为 \(7.455179623364\) 与 \(7.430887185469\)。最后在包含不确定 \(L\) 的终点设 \(\lambda=0\)，逐步反向同时积分规范、Yukawa 与标量方程。反向每步使用对应正向端点的新包围，因而标量读数沿同一条实际规范及 Yukawa 轨道。该构造给出到 1 TeV 的有限解。对固定轨道，标量右端在 \(\lambda\) 上局部 Lipschitz，解的唯一性保证只有一个 1 TeV 值能回到指定边界。 [区间复算源码](ch39-two-joint-zeros-higgs-critical-quartic.py)

## 与第一问的关系

\(m_h\simeq125.25\,\mathrm{GeV}\) 和 \(v\simeq246.22\,\mathrm{GeV}\) 给出电弱尺度的树级换算 \(m_h^2/(2v^2)\simeq0.12938\)。本实验表中是在 1 TeV 处、由指定紫外边界反推的无量纲运行参数。要和测得的 Higgs 极点质量比较，需统一重整化方案，用电弱阈值匹配以及相应阶数的跑动把极点读数转为 1 TeV 参数。预测极点质量还需从主联络导出标量边界及电弱真空尺度。 [树级弱尺度输入及二次项讨论](https://github.com/the-omega-institute/trureturing-experiments/blob/05efcc1ac314b775c3d8934820d139cfbca8266a/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#在同一两圈交点轨迹上检验-higgs-四次边界与电弱尺度)

第一问仍需从离散圆弧配分函数导出晶格至连续统的重场谱、表示与有限阈值匹配，计算相应高圈规范及标量修正和单胞引力算符贡献，并给出决定 Higgs 四次和二次参数及 \(v/M_P\) 的动力学。若重场的直接 Higgs 耦合由作用量产生，还需由该作用量确定门户、Yukawa 和它们的匹配贡献。这里的区间只比较两个指定轨道在一圈标量截断下的边界读数。原四问仍开放。 [书中四问](https://github.com/the-omega-institute/trureturing-books/blob/main/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability)

## 复算

在公开实验 Git 检出根目录运行，令 `cache` 指向已有的项目缓存目录。脚本从 `05efcc1ac314b775c3d8934820d139cfbca8266a` 的 Git 对象读取公开依赖。该提交在本地存在时可以离线运行。复算使用 Python 3.12.13、NumPy 2.5.4、python-flint 0.9.0、FLINT 3.6.0，Arb 和 BLAS 各单线程。规范与标量积分使用 160 位，高度认证使用 192 位。

~~~sh
name=ch39-two-joint-zeros-higgs-critical-quartic
python3 -B "experiments/ch39-omega-research/replay/$name.py" --cache "$cache" > "$cache/$name.json"
shasum -a 256 "$cache/$name.json"
~~~

复算退出码为 0，标准错误为空。JSON 中 `e12` 表示乘以 \(10^{12}\) 后向外取整的整数端点，`root_energy_GeV` 按整数 GeV 向外取整。标准输出含末尾换行的 SHA-256 为 `cd64cabda7aa99218d99e94ab45dd9d52b0252b79619dda2d735e286223d7031`。Python 源码 SHA-256 为 `1400ec831436fd8a2de229c4b3300a11461db82aab91f85bd897ab220865c11b`。

将源码的最大步长从 1/32 改为 1/64 重算时，第 99596 枚得到 [0.111142046162, 0.111142227075]，第 4194321 枚得到 [0.111094315733, 0.111094474469]。两项各落在表中的原区间内。
