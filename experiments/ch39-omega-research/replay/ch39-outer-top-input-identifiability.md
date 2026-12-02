# 同一外支零点的味读数与顶汤川输入

固定第 2,852,211,511 枚正 \(\zeta\) 零点及其实际双钟。双素数味证书和六边十三项味证书各自都允许 \(y_t(1\,\mathrm{TeV})\) 取闭带 \([0.8573,0.8659]\) 内的任意值。在原五塔规范流中，取独立输入 \(y_t=0.8616\)，整个物理尺度窗无精确三支交汇。取既有证书所保证的某个 \(y_t^\star\in(0.86198,0.86213)\) 则有精确交汇。两种输入在各自的味模型内给出完全相同的味读数。[有向复算][data] · [原外支交汇][gauge] · [独立 1 TeV 输入][inputs]

## 源码中的上型与下型

- **32aba0a60 的双素数味证书。** 行字符 \(0,1,2\) 分别标记非简并上型质量轴。`central_fit` 用 PDG 矩阵的第二列除以 50、第三列原值构造归一化秩二下型 Gram 矩阵。`readout` 读四个 CKM 参数、下型谱差比 \(\rho\) 和由 CKM 导出的有号 \(J\)。`gauge_crossing` 独立把顶初值送入 ODE。[双素数源码][prime] · [已有的独立选谱构造][rank]
- **688242e13 的外支规范证书。** `integrate` 接收独立的顶值端点或区间。\(\log(y_t^2)\) 进入 ODE 初态。\(0.8616\) 来自低能标定表。[规范源码][gauge-code] · [表 2][inputs]
- **编号 11661 标定的六边证书。** `reference_matrix` 固定上型对角基，用三个已输入的下型奇异值 \((0.0000135,0.000268,0.01401)\) 和 CKM 中心构造目标矩阵，在第 11661 枚正零点标定下型系数。`matrix_readings` 以 \(Y_dY_d^\dagger\) 的三个谱投影读九个 CKM 模方，以本征值读三个下型奇异值，以有向三边积读 \(J\)。[六边证书][six] · [标定函数][calibration]

两套味读数对应各自固定的下型矩阵。双素数证书使用独立输入 \(\rho=1/2500\)，六边证书使用其原下型绝对标定。本次用同一外支零点的相位分别复算双素数中心见证和六边十三项读数。[有向复算][data]

## 同一味读数的两种物理输入

写 \(H_a=Y_aY_a^\dagger\)，取左质量基 \(V_u,V_d\) 使 \(V_{\rm CKM}=V_u^\dagger V_d\)，并固定各证书的 \(H_d\)。对任意 \(y\in[0.8573,0.8659]\)，以表 2 的轻上型中心为共同输入，取
\[
H_u(y)=V_u\operatorname{diag}\bigl((6.15\times10^{-6})^2,\ (0.00311)^2,\ y^2\bigr)V_u^\dagger .
\]
三条上型谱轴及其顺序与 \(y\) 无关，故 CKM 的模方和有号 \(J\) 精确相同。可取右质量基为单位阵，即 \(Y_u=V_u\operatorname{diag}(6.15\times10^{-6},0.00311,y)\)。固定 \(H_d\) 同时固定 \(Y_d\) 的三个绝对奇异值及下型谱差比。只给 \(\rho\) 时，下型还可独立选择平方谱基线和谱宽，即 \(H_d=aI+bK_d\)，其中 \(a\ge0,b>0\)，\(K_d\) 的有序谱为 \((0,\rho,1)\)。[已有秩二构造][rank] · [表 2][inputs]

两种输入采用同一套动力项与 Higgs 归一。\(Y_u,Y_d\) 是无量纲的重整化 Yukawa 矩阵，在共同的质量匹配约定下 \(M_a(\mu)=v_R(\mu)Y_a(\mu)/\sqrt2\)，其中 \(M_a,v_R\) 以 GeV 计。以正定动能矩阵 \(Z_Q,Z_a\) 与正标量 \(Z_H\) 记波函数归一，可写 \(Y_a=Z_Q^{-1/2}C_aZ_a^{-1/2}Z_H^{-1/2}\)。固定这些因子后仍有独立的上、下型顶点系数 \(C_a\)。在规范化的上型质量基中只需改变顶对角系数即可实现上式中的 \(y\) 变化。六边的三个下型奇异值已用低能数据定标。另给同方案的上型跑动质量及 \(v_R\) 才会固定对应的上型奇异值。表 2 的顶边界是由低能数据提取后用标准模型跑到 \(1\,\mathrm{TeV}\) 的 \(\overline{\mathrm{MS}}\) 无量纲参数。极质量或其他方案的系数都需完成相应的匹配和跑动后再代入。[表 2 与 §2][inputs]

## 规范交汇的有向检验

固定两种输入共有的 \(u=0.660822441228651\ldots\)、\(10^9d=+93.415232595477075\ldots\)、五座 Dirac 塔、两档共 168 个周期复标量分量、自旋 \(0011\)、零标量 VEV、\(M_{\rm KK}=2\times10^{16}\,\mathrm{GeV}\) 和 \(1\,\mathrm{TeV}\) 三规范中心。记 \(t=\log(\mu/(1\,\mathrm{TeV}))\)、\(D_{ij}=4\pi/g_i^2-4\pi/g_j^2\)。积分从 \(t=0\) 推进至物理窗上端，在全部 \(\mu\in[10^{13},10^{15}]\,\mathrm{GeV}\) 上验证 \(D_{12}\) 严格下降，并用同一条轨道的平均导数包住唯一根 \(t_{12}\) 处的 \(D_{23}\)。[全窗方法及谱尾][gauge] · [有向结果][data]

- **独立实测中心 \(y=0.8616\)。** 全窗 \(\partial_t D_{12}\le-0.858554254\)。在 \(t=26.90320645\pm0.0003\) 的左、右面，\(D_{12}\) 依次严格为正、负。唯一根在 \([26.903199558,26.903199848]\)，且 \(D_{23}(t_{12})\in[0.000010535152,0.000010944096]\)。因此全窗严格无精确交汇。[有向结果][data]
- **规范方程选出的 \(y=y_t^\star\)。** 在 \(y=0.86198\) 有 \(D_{23}(t_{12})\in[0.000002478182,0.000002882258]\)，在 \(y=0.86213\) 有 \(D_{23}(t_{12})\in[-0.000000704770,-0.000000302616]\)。在此顶值闭段内，唯一根 \(t_{12}(y)\) 连续。介值定理给出至少一个内点 \(y_t^\star\) 和对应精确共同尺度 \(\mu_\star\in[482961003526687,482961879347306]\,\mathrm{GeV}\)。顶初值间的差 \(y_t^\star-0.8616\) 严格位于 \((0.00038,0.00053)\)，两值都在外部给定误差带内。[原异号证书][gauge]

冻结的经典 RH 给出全局临界线结论。具名编号、双钟与相位由计重和 Hardy \(Z\) 异号的有限算术包围确定。规范结论适用于指定的热权阈值流。原 609 真空在该角有严格降能方向，原自然双素数味核也有独立排除。以规范方程反演 \(y_t^\star\) 得到交汇对顶输入的要求。从同一微观作用推出经过波函数归一及 1 TeV 匹配的顶输入，仍是物理上的开放步骤。[冻结 RH][rh] · [《OMEGA MATH》][omega] · [原排除][closure]

独立读出 \(\sigma_{\max}(Y_u(1\,\mathrm{TeV}))\) 即可确定本处缺少的标量。若轻上型已经另行固定，任何正整数 \(k\) 的单项读数 \(\operatorname{Tr}H_u^k\) 也足够，因为
\[
y_t=\bigl(\operatorname{Tr}H_u^k-y_u^{2k}-y_c^{2k}\bigr)^{1/(2k)} .
\]
轻谱也自由时，可微调 \(y_t\) 并用 \(y_c\) 的对应变化补偿这一个迹，同时保住谱顺序。

## 复算

在本目录或下载包解压根，使用 Python 3.12.13 与 python-flint 0.9.0。JSON 的钟、味、时间和残差均按各自分母向外取整。[复算程序][code] · [有向输出][data] · [下载包](../ch39-omega-math-replay.zip)

~~~sh
set -o pipefail
python3 -B ch39-outer-top-input-identifiability.py |
    cmp - ch39-outer-top-input-identifiability.json
~~~

[code]: ch39-outer-top-input-identifiability.py
[data]: ch39-outer-top-input-identifiability.json
[prime]: https://github.com/the-omega-institute/trureturing-experiments/blob/32aba0a60bb11c06c7a4e5e2d2b587c59e4523f5/experiments/ch39-omega-research/replay/ch39-2852211511-two-prime-ckm.py
[gauge]: ch39-outer-actual-zero-exact-gauge.md
[gauge-code]: https://github.com/the-omega-institute/trureturing-experiments/blob/688242e13c1839bb6661f45864855ebe06b970bf/experiments/ch39-omega-research/replay/ch39-outer-actual-zero-exact-gauge.py
[six]: ch39-six-edge-algebraic-quark-observables.md
[calibration]: https://github.com/the-omega-institute/trureturing-experiments/blob/ba0ac9539cdb641744054bf3a0398494f4cba1c8/experiments/ch39-omega-research/replay/ch39-chiral-neutral-flavor-phase.py#L67-L85
[rank]: ch39-independent-prime-clock-ckm.md
[inputs]: https://arxiv.org/html/2510.01312v2#Sx1.T2
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[closure]: ch39-six-actual-gauge-flavor-closure.md
