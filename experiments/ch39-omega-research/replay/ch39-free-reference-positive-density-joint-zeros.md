# 任意参考下，原生磁指数与规范交汇的联合零点密度

在原十九站、十二座目标塔和一座参考塔的模型内，存在一个包含第 \(99596\) 枚实际正零点钟相位的开矩形。矩形内的每个目标相位均有原生单位荷磁指标 \(F_1=3\)。给定任意参考双钟相位 \(r\in(\mathbb R/\mathbb Z)^2\) 和任意九味汤川反馈强度 \(s\in[0,1]\)，原高能窗内部恰有一个三支规范交汇，原窗边界的根数为零。参考与强度可随目标编号任意选取。按正零点编号、计解析重数，联合事件的下自然密度至少为
\[
  \frac{9}{2^{48}}=\frac{9}{281474976710656}>0.
\]
固定参考的正面积相位带提供了同一原钟与磁读数下的先例。这里把对参考的量词扩展到整个环面，采用 99596 的全参考四面符号裕量和原相位小盒。 [全参考四面证书](https://github.com/the-omega-institute/trureturing-experiments/blob/4b1b1a102fc71ac81676f2de4bc19a0cbce30aa9/experiments/ch39-omega-research/replay/ch39-two-target-reference-existence-domain.md) · [固定参考相位带](https://github.com/the-omega-institute/trureturing-experiments/blob/090fa1fd2e3da66e5de5baa1e65de30a593a7d44/experiments/ch39-omega-research/replay/ch39-99596-joint-phase-tube-density.md)

## 原钟开矩形

令 \(\theta_d=\arccos(1-d/1734)\) 且 \(\omega_d=\theta_d-\theta_{244}\)。原钟坐标为 \(x_d=\gamma\omega_d/(2\pi)\bmod1\)，次序为 \(d=724,804\)，单位为周。取
\[
X=\frac{(4243904,4243907)\times(12523108,12523111)}{2^{24}}.
\]
两轴的中点分别为 \(8487811/2^{25}\)、\(25046219/2^{25}\)，半径各为 \(3/2^{25}\) 周，宽各为 \(3/2^{24}\) 周。四条边和四个角全在单位正方形内部。规范和磁谱的检验在闭包 \(\overline X\) 上进行，密度见证集取 \(X\)。程序用高度护栏 \([1252427438599,1252427438600]/2^{24}\) 验证该零点的全临界带计数为 \(99595,99596\)、端点 Hardy \(Z\) 符号为 \((+,-)\)，并把实际双钟角严格定位在 \(X\) 内。 [原双钟与高度护栏](https://github.com/the-omega-institute/trureturing-experiments/blob/c174b03b1c2f1867a9133181c8a1d6aec83cf72c/experiments/ch39-omega-research/replay/ch39-raw-mirror-gauge-density-at-99596.md#原角盒与编号)

磁端读原钟。复算重建原 \(13^4\) 周期格、严格闭合第五链、单位颜色链和 Wilson 质量 \(139/40\) 的 Schur 矩阵。改边的两个整数地址为 \(p_e,q_e\)，各入射点的 \(\sum_e(|p_e|+|q_e|)\) 至多 18，单个自旋跳块范数至多 1。若两原角从实际零点各移动至多 \(\delta\) 弧度，使用 \(|e^{iu}-1|\le |u|\) 逐边取行和，Schur 扰动范数至多 \(18\delta\)。程序重新认证零点处的 Schur 惯性 \((521,515)\)，其谱隙严格大于 \(0.00009\)。全盒扣除扰动后，Schur 隙仍大于 \(0.000077749338\)，完整 Wilson 核的谱隙大于 \(1.943\times10^{-9}\)，惯性恒为 \((n_0,n_-,n_+)=(0,57125,57119)\)。自由 Schur 块的负惯性为 518，故 \(F_1=521-518=3\)。这是两个原钟可独立变化的核检验。 [全 Wilson 核与原钟](https://github.com/the-omega-institute/trureturing-experiments/blob/c174b03b1c2f1867a9133181c8a1d6aec83cf72c/experiments/ch39-omega-research/replay/ch39-raw-mirror-gauge-density-at-99596.md#磁端原钟与完整-wilson-核)

## 十二座目标塔的谱位移

规范端在弦 \(d\) 上读 \(z_d^2\)，其中 \(z_d=e^{2\pi i x_d}\)。荷 \(q\in(1,-4,6,2,-3)\) 的钟边输运为 \((g_e z_d^2)^q\cos(q\delta_d)\)，保留原始镜像透射模长。对于能量 \(E\) 低于首 Dirichlet 极点，固定顶点迹消去弧内函数，所得十九站厄米铅笔 \(K(E)\) 满足 \(\partial_E K\preceq-I\)。弧内质量给负项，顶点质量给 \(-I\)。任意目标相位与实际零点相比，钟边的非对角改变量由
\[
 B_{e,q}=\frac{\sqrt{13\,a_d}}{\sin\sqrt{13\,a_d}}\,
         |g_e^q|\,\cos(q\delta_d)\,2|q|\,\delta_d^{\rm box}
\]
在 \(0\le E\le13\) 统一控制，其中 \(a_d\) 为弧权，\(\delta_d^{\rm box}\) 为第 \(d\) 角从实际零点到盒端的弧度距离上界。用全顶点最大行和 \(\eta_q=\max_i\sum_{e\ni i} B_{e,q}\) 界定算子范数。由 Weyl 排序界，任一中心能量 \(E_{q,j}^0\) 的两侧距离超过 \(\eta_q\) 时，对应的铅笔本征值仍为相反符号。让距离趋于 \(\eta_q\)，即得 \(|E_{q,j}(x)-E_{q,j}^0|\le\eta_q\)。各扩大能量区间均在 \((0,13)\) 内。原铅笔在 \(0,20000\) 的整盒负惯性为 \(0,9\)，且首极点在 \(20000\) 以上。 [有序弧谱、扰动与阈值](https://github.com/the-omega-institute/trureturing-experiments/blob/c174b03b1c2f1867a9133181c8a1d6aec83cf72c/experiments/ch39-omega-research/replay/ch39-raw-mirror-gauge-density-at-99596.md#原始透射与谱误差)

记 \(e^-_{q,j}>0\) 为上述扩大区间的向下有理端点。对数质量 \(m_{q,j}=\tfrac12\log E_{q,j}-\log32\) 满足
\[
  |m_{q,j}(x)-m_{q,j}(x_{99596})|
      \le \frac{\eta_q}{2e^-_{q,j}}.
\]
程序对五荷九个秩逐一计算上界。每一项在阈值表中出现十二次，合计移动 540 个目标阈值。参考塔的 45 个阈值在这段插值中固定，但初值可随整个参考环面变化。参考谱用全角 Schur 秩区间包围。所有 585 个轻阈值处于 \(L+(-8,0)\)，各重层均晚于终点。对数质量的线性插值保持在各自区间内，因而同一响应界覆盖从零点到任意盒内目标的整段插值。 [全参考谱与伴随响应](https://github.com/the-omega-institute/trureturing-experiments/blob/6edf5566588be9ca9dcd5e777754fe4c7469c9df/experiments/ch39-omega-research/replay/ch39-two-zero-paired-flow-reference-residual.md)

## 全参考与全反馈的存在性和唯一性

记原窗 \(D=[-9/20,-2/5]\times[12\log10,13\log10]\)，\(Q=1000e^L\,\mathrm{GeV}\)。三支末端逆耦合记作 \(A_s\)，取
\[
 P_1=(115,-333,218)/128,\qquad P_2=(0,-1,1),\qquad R=P_1-P_2/40.
\]
\(RA_s=P_2A_s=0\) 等价于三支交汇。固定公开证书对第 99596 枚目标、全参考双钟和 \(s\in[0,1]\) 认证内矩形 \(I=[-.425,-.40015]\times[28.06,28.72]\) 的四面严格有号裕量。参考端使用平方钟闭格，取原环面上的全部四份原像，包含周期接缝和接缝交点。 [已发表的全参考四面符号](https://github.com/the-omega-institute/trureturing-experiments/blob/4b1b1a102fc71ac81676f2de4bc19a0cbce30aa9/experiments/ch39-omega-research/replay/ch39-two-target-reference-existence-domain.md#四面符号与根数)

把 \(D\) 的两轴各分成八个闭段，对 64 个参数盒计算共同的前向区间流，覆盖全部参考谱包围、整个 \([0,1]\) 和整条目标阈值插值。反向伴随将推迟一个荷 \(q\)、秩 \(j\) 的阈值对投影残差 \(HA_s\) 的响应包围为 \(Hb_q+\rho_{q,j}\)。这里 \(Hb_q\) 是一圈项，\(\rho_{q,j}\) 含两圈和九味反馈。程序用 \(H=P_1,P_2-P_1/8\) 的响应区间经线性组合取得 \(R,P_2\) 的区间。对各荷各秩的响应绝对上界乘对数质量位移上界，求和并乘十二，得到两个残差的总位移上界。重合阈值的向量场跳跃在同一连续状态上相加，沿插值可积分分段导数。 [原伴随与阈值变分](https://github.com/the-omega-institute/trureturing-experiments/blob/6edf5566588be9ca9dcd5e777754fe4c7469c9df/experiments/ch39-omega-research/replay/ch39-two-zero-paired-flow-reference-residual.md)

整个参数窗上的三支逆耦合统一下界为 \(4.211534100239\)。十二座塔合计使 \(RA_s\) 改变至多 \(0.000248115196\)，使 \(P_2A_s\) 改变至多 \(0.000096326913\)。下表端点为向外舍入的精确十进有理数。

| 内矩形面与有号残差 | 99596 的已发表裕量下界 | 扣除目标位移后的裕量下界 |
| --- | ---: | ---: |
| \(w=-.425\)，\(RA_s\) | 0.061694624371 | 0.061446509175 |
| \(w=-.40015\)，\(-RA_s\) | 0.050511420321 | 0.050263305125 |
| \(L=28.06\)，\(-P_2A_s\) | 0.111154921941 | 0.111058595028 |
| \(L=28.72\)，\(P_2A_s\) | 0.065740992730 | 0.065644665817 |

固定任一 \(x\in\overline X\)、参考 \(r\) 与 \(s\)，四面保留的严格符号使 Poincaré–Miranda 定理适用，根落在 \(I\) 内部。用同一组 64 个参数盒包围 \((P_1 A_s,(P_2-P_1/8)A_s)\) 对 \((w,L)\) 的全部雅可比元素。\(w\) 列由逐荷位移的导数与 117 个阈值响应相乘求和，\(L\) 列由无塔前段的入口导数和尾段伴随给出。移动阶跃的系数随阈值在时间 \(L^1\) 意义下连续，正逆耦合流管中的端点因而连续且沿参数割线绝对连续。顺序改变处的作用由同一状态下的跳项给出。逐元素取全窗并包后再计算行列式，也包围沿任意割线取平均后的雅可比行列式。所得区间为 \([-19.280941494076,-4.636381130555]\)，因此任取原闭窗内的两个不同参数，其残差差等于一个可逆平均雅可比作用于非零参数差。原闭窗内恰有一个根，原闭窗的四条边及其角点根数为零。内矩形边界也由严格符号排除。此根可以随目标、参考和反馈强度改变。

## 按实际零点编号计数

令 \(\gamma_n\) 在全临界带内按递增高度列出所有正非平凡零点，计解析重数。所用等分布前提是 Hlawka 的纵坐标定理。对每个固定实数 \(\alpha\ne0\)，\(\{\alpha\gamma_n\}\) 在 \(\mathbb R/\mathbb Z\) 上等分布，适用全临界带，无条件。由公开的双钟频率独立性，对每个非零整数对 \(k\)，\(k_1\omega_{724}+k_2\omega_{804}\ne0\)。一个有限验证方法是取 \(z_d=e^{i\theta_d}\)。三个相位的有理迹均为非整数，且虚二次域的三个符号特征两两不同。对根的乘积关系施加全部 Galois 共轭，再按各符号特征取带符号乘积，会使对应 \(z_d\) 成为单位根，除非那个指数为零。于是 Hlawka 定理可用于每个 \(\alpha=(k_1\omega_{724}+k_2\omega_{804})/(2\pi)\)，二维 Weyl 判据给出原双钟的 Haar 等分布。若从按高度截止的形式出发，在 \(T=\gamma_N\) 截成恰好前 \(N\) 个编号最多改动 \(O(\log T)\) 项，由 Riemann–von Mangoldt 公式可知比例趋零。 [Hlawka 定理见 Ford–Zaharescu §1](https://doi.org/10.1515/crll.2005.2005.579.145) · [双钟独立性、逐字符证明和同高度截断](https://github.com/the-omega-institute/trureturing-experiments/blob/c174b03b1c2f1867a9133181c8a1d6aec83cf72c/experiments/ch39-omega-research/replay/ch39-six-magnetic-box-frequency.md#逐字符的零点平均)

\(X\) 的边界由四条线段组成，Haar 测度为零。落在边界上的编号计数为 \(o(N)\)，按开矩形定义予以排除。前 \(N\) 枚中落入 \(X\) 的比例趋于 \((3/2^{24})^2\)。每一命中都满足联合事件的全称量词，故事件的下自然密度至少等于此值。全临界带纵坐标的结论是无条件的。把同一序列解释为只由临界线零点组成时，使用 RH。此处的严格正下界是固定开集的渐近结论，复算给出的实际有限编号锚点是 99596。

## 模型范围

结论使用指定的十九站几何、等权原始镜像、十二座同谱目标塔、原质量分裂、阈值关闭条件与两圈规范及九味反馈方程。磁指标是指定 Wilson 核的净惯性差，十三塔的可调参数根和指标只在这套有限模型中同时获得。从同一主联络推导镜像权重和质量规律、将净磁指标落实为四维三代动力学，以及原第 39 章四问，仍是开放研究。 [原四问](https://github.com/the-omega-institute/trureturing-books/blob/main/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#sec-ch39-11-4)

## 复算

在含上述公开 Git 对象的实验仓库检出根目录运行。脚本只读固定对象并核对直接输入的 SHA-256，导入的模型源另按公版的 44 文件清单校验。全参考中心面裕量取自哈希锁定的已发表四面表，脚本重算的是整个目标盒的谱扰动、两圈流响应、全窗割线界及单位荷磁谱。输出列出 56 个固定源文件的逐文件 SHA-256。临时文件留在当前项目缓存。环境为 Python 3.12.13、NumPy 2.5.4、python-flint 0.9.0 和 FLINT 3.6.0。Arb 与 BLAS 单线程，谱与流、零点护栏、磁惯性分别使用 160、192、128 位。结果为一行 JSON，带 e12 后缀的字段以 \(10^{-12}\) 为单位向外取整。 [同目录复算脚本](ch39-free-reference-positive-density-joint-zeros.py)

~~~sh
mkdir -p .cache
python3 -B experiments/ch39-omega-research/replay/ch39-free-reference-positive-density-joint-zeros.py \
  --repository . --scratch .cache > .cache/ch39-free-reference-positive-density-joint-zeros.json
shasum -a 256 .cache/ch39-free-reference-positive-density-joint-zeros.json
~~~

两次复算均以退出码 0 完成，标准输出逐字节一致，共 17755 字节，含末尾换行。

| 对象 | SHA-256 |
| --- | --- |
| 本脚本 | 93f86fd9f92776ce4201475ff82ccf15364187492af66cc79c811500af64dacd |
| 本脚本的标准输出 | 2b18d175b2e140f820fa579af1da40fc97514e0c50fa01045c3487f9a65c249e |
