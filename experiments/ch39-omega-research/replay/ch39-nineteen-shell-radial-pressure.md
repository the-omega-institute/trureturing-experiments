# 十九态壳相位自由能无法在原标尺补齐紧化半径力

固定五步四环面的形状、原五座 Dirac 味塔、自旋 \(0011\)、各自的无量纲味联络 \(A\)、零标量 VEV、短线 Wilson 差钟 \(d\) 和两档周期复标量场表。设物理重档 \(m=10^9\,\mathrm{GeV}\)，参考 \(M_0=2\times10^{16}\,\mathrm{GeV}\)，径向坐标 \(M\propto R^{-1}\)。在 \(M_0\) 处，对整个 \(|d|\le10^{-3}\) 周的闭带、任意固定相位与任意给定 \(T>0\)，加一份下述十九态壳自由能后，两标架都还有严格的缩径降能方向。对固定两档谱，归一化剩余力在乘积标架大于 \(0.12711729995\)，在四维 Einstein 标架大于 \(0.38135209981\)。在六枚全顶带规范匹配的实际角上，\(T=1\) 时新增项本身沿每个固定相位方向都严格加强原负压力。正温包络及 Haar 积分对每个非零 \(d\) 也都加强该方向。[原两档谱与六枚零点][six] · [原径向定义][radial] · [复算][replay]

## 十九态谱与径向变分

取非负整数球壳 \(x^2+y^2+z^2=867\) 的十九个站点，令 \(P\) 为三坐标循环置换。它固定 \((17,17,17)\)，其余十八点分成六个三循环。因此 \(P\) 的本征值 \(1,\omega,\omega^2\) 各有重数 \(7,6,6\)，其中 \(\omega=e^{2\pi i/3}\)。给定 \(d\)，吸收两臂差 \(1-e^{2\pi i d}\) 的幅角以及能量符号后，将相位写成 \(\phi\in\mathbb R/(2\pi\mathbb Z)\)。十九态的归一化均匀谱测度下，\(X_\phi\) 取三个值 \(\cos(\phi+2\pi j/3)\)，权重分别为 \(7/19,6/19,6/19\)。记 \(h=2|\sin\pi d|\)，并指定
\[
 \lambda=m/M,\qquad \tau=T\lambda^2,\qquad s=h/(T\lambda),\qquad
 Z_\phi(s)=\mathbb E_0 e^{sX_\phi}.
\]
\(T>0\) 是径向变分中固定的模型参数。\(\mathbb E_s\) 表示指数倾斜后除以 \(Z\) 的平均。谱指数来自能量 \(-\lambda h X_\phi\)，取 \(Z_\phi(0)=1\) 固定壳项的零角归一化。这个归一化计入全势定义，换成未归一化的迹会额外留下径向项。[整数壳][shell] · [两臂角作用][haar]

指定附加势为 \(\Delta V_p=-\kappa M^p T\lambda^2\log Z(s)\)。乘积标架 \((p,\kappa)=(4,1)\)，固定八维 Einstein 系数的四维 Einstein 标架 \((p,\kappa)=(12,M_0^{-8})\)。在固定 \(A,d,\phi,m,T\) 的切片上，\(\partial_{\log M}\lambda=-\lambda\)，\(\partial_{\log M}s=s\)。令 \(D_p=(\kappa M^p)^{-1}\partial_{\log M}V_p\)，得
\[
 \Delta D_p=-T\lambda^2[(p-2)\log Z(s)+s\mathbb E_s X].
\]
正 \(\partial_{\log M}V_p\) 可以抵消原负压力。由于 \(\partial_{\log R}=-\partial_{\log M}\)，总 \(D_p<0\) 给出减小 \(R\) 的严格降能方向。固定真实零点时，其 \(A,d\) 及算术相位均固定，以上偏导直接适用。若允许相位独立变化，固定相位的半径方向仍是可用的局部变分。[两标架定义][radial]

在可自由连续选择相位的能量包络里，先最小化 \(\Delta V_p\)，等价于最大化 \(Z_\phi\)。展开 \(e^{s\cos\phi}\) 的 Fourier 级数，频率 \(n\) 的系数 \(I_{|n|}(s)=\sum_{k\ge0}(s/2)^{2k+|n|}/(k!(k+|n|)!)\) 在 \(s>0\) 时为正。十九态谱的第 \(n\) 个字符是 \(\operatorname{Tr}P^n/19\)，在 \(3\mid n\) 时为 \(1\)，其余为 \(1/19\)。故所有谐波同时在 \(\phi=0\) 取最大，包络为 \((7e^s+12e^{-s/2})/19\)，同一相位对每个 \(s>0\) 都实现包络。Haar 边缘自由能先均匀积分 \(Z_\phi\)，再取对数，故 \(Z_{\rm Haar}=I_0(s)\)。这两种概率分布的 \(\mathbb E_0X\) 分别为 \(1/19\) 和零，且方差严格为正。由 \((\log Z)'=\mathbb E_sX\)、\((\log Z)''=\operatorname{Var}_sX\)，对所有 \(s>0\) 都有 \(\Delta D_p<0\)。在 \(d=0\) 三种处方都给 \(\Delta D_p=0\)。

## 任意温比的统一压力上界

对每个固定相位，\(\mathbb E_0X=\cos\phi/19\ge-1/19\)。凸性给出 \(\log Z(s)\ge s\mathbb E_0X\) 与 \(\mathbb E_sX\ge \mathbb E_0X\)，所以
\[
 \Delta D_p\le \frac{(p-1)\lambda h}{19}.
\]
在 \(d\ne0\) 时，\(\phi=\pi\) 且 \(T\to\infty\) 给出此上界的极限。在每个有限正温比，方差严格为正。若累加 \(N\) 份同型壳项，每份各自可有固定相位或固定正温比，总正压力的上界是单份上界的 \(N\) 倍。若原压力严格小于 \(-C_p\)，驻点要求 \(N>C_p/[(p-1)\lambda h/19]\)。在自由相位包络、Haar 平均或下节的全相位负压力条件下，任意有限的正数份壳项都只能增加负压力。

590c3795 的 \(C_4=0.0820733,\ C_{12}=0.2462197\) 来自九个重周期标量家族加八个周期弱双态的两组质量盒。六枚实际角使用 \(153\) 个重和 \(15\) 个无质量复分量的两档场表。沿用同一非零绕行积分，令 \(J(0)>0.00066242624\) 为一个无质量平凡标量的积分，\(L<0.002577143\) 为其一阶质量矩，\(B=3\cdot2214\,L<17.117384\) 为角损失系数。所有五个费米塔的绝对值在零角至多 \(120\) 个 \(J(0)\) 单位。两档的阈值可由下式逐标架复算
\[
 D^{\rm wind}_p
 \le -p(168-120)J(0)+(p-2)L\,153\lambda^2+p B d^2 .
\]
具体地，归一化导数的标量核因子是 \((p+2y)e^{-y}\)，其中 \(y=(m_i/M)^2t\)，\(t\) 是无量纲固有时。对 \(p\ge4\) 它位于 \([0,p]\)，且其一阶导数在 \([-(p-2),0]\)。前一界允许用无质量的角振幅，后一界控制零角的质量损失。短线角估计用 \(1-\cos x\le x^2/2\) 与五位置换对称的绕行二阶矩。由此在整个闭带得 \(D^{\rm wind}_4<-0.1271173\)、\(D^{\rm wind}_{12}<-0.3813521\)。[八双态原数值][prior] · [两档场表与格和常数][tiers]

在 \(M_0\) 处，\(\lambda=5\times10^{-8}\)。闭带内单份正压力上界分别小于 \(4.960402\times10^{-11}\) 和 \(1.818814\times10^{-10}\)。使用八双态原阈值时，剩余负压力绝对值分别大于 \(0.08207329995\) 和 \(0.24621969981\)。使用两档场表阈值时，分别大于 \(0.12711729995\) 和 \(0.38135209981\)。在全部六枚实际角上，单份正压力小于 \(4.634\times10^{-15}\) 和 \(1.700\times10^{-14}\)。 因此六枚各自的两档场表余量大于 \(0.1271172999999953\) 与 \(0.381352099999983\)。由于 \(|d|\) 在该闭带内增大时 \(h\) 增大，闭带行给出整个带统一的整数必要条件。\(d=0\) 时压力上界为零。

下表每格都是同型拷贝数的必要整数下界。原阈值列也可作为两档场表的较弱比较，右两列使用两档场表自身的压力界。

| 角或实际编号 | 原阈值 \(p=4\) | 原阈值 \(p=12\) | 两档场表 \(p=4\) | 两档场表 \(p=12\) |
| --- | ---: | ---: | ---: | ---: |
| 整个闭带 | 1654569765 | 1353737799 | 2562641458 | 2096707747 |
| 11261467729 | 748442031953237 | 612361165096820 | 1159206834724682 | 948442453094204 |
| 17407131733 | 744755546829509 | 609344952445605 | 1153497108962241 | 943770856838554 |
| 8533062591 | 242860318476309 | 198703735531557 | 376148491188346 | 307758017830433 |
| 9246927185 | 242778358054427 | 198636677059033 | 376021548716964 | 307654155753923 |
| 2852211511 | 17711961923895 | 14491593439189 | 27432755566893 | 22444993598728 |
| 1665780304 | 17718732838814 | 14497133274168 | 27443242539185 | 22453573853286 |

## \(T=1\) 的全相位证明

归一化的头三个矩是
\[
 \mathbb E_0X=\frac{\cos\phi}{19},\qquad
 \mathbb E_0X^2=\frac12+\frac{\cos2\phi}{38},\qquad
 \mathbb E_0X^3=\frac{3\cos\phi/19+\cos3\phi}{4}.
\]
任意实数 \(y\) 上 \(e^y\ge1+y+y^2/2+y^3/6\)，因为四阶余项非负。取 \(s=1/4\) 并逐项用矩下界，有
\[
 Z_\phi(1/4)-1
 \ge -\frac1{76}+\frac9{608}-\frac{11}{14592}
 =\frac{13}{14592}>0 .
\]
对 \(s\ge1/4\)，凸性给出 \((\log Z)'(s)\ge4\log Z(1/4)>0\)，且 \(\log Z(s)>0\)。因此不需要相位网格，整个相位圆上的 \(\Delta D_p\) 都严格为负。Arb 用全临界带计重差一和 Hardy \(Z\) 异号隔离每枚零点，将整个高度盒传到短线角。六枚的 \(s(T=1)\) 各大于 \(0.2778\)，所以该证明覆盖六个实际素数相位及同角的所有其他固定相位。它也覆盖各角的 \(0<T\le 4h/\lambda\)。[六枚实际编号与隔离输入][zeros] · [算术及压力重放][replay]

## 与第四问的接入范围

即使某个温比使 Wilson 极小落在中支全顶带达标区，在固定 \(A,d\) 的径向方向上，该模型在原紧化半径仍有负压力。已有角匹配沿用附加壳项未改动规范流的设定。四维负压力是这条原标尺切片的一阶条件，完整第四问需要同一作用量给出其余径向项的反向压力、总势驻点的径向及混合曲率，以及统一引力归一化下的真空能。零绕行、裸真空项、局部曲率和规范反项、尺度对数及相互作用需要按明确作用和同一减除方案接入。若模型约束 \(A,d,\phi,T\) 或质量随半径共同变动，须同时改变允许的变分及相应链式导数。[原绕行范围][radial] · [局部 Einstein 项示例][tiers]

《OMEGA MATH》引用的冻结 RH 声明给出经典 \(\zeta\) 零点的全局临界线位置。本页六个编号的有限算术证据由端点计数、严格变号和外向区间给出。十九态耦合、正温比缩放、体质量、场表及四维度量是有效作用的输入。由共同作用确定角、半径和局部有限系数，以及在同一能标令两项独立规范差严格为零，仍是开放问题。[《OMEGA MATH》][omega] · [冻结 RH][rh] · [六点全顶带容差][six]

## 重放

在本目录或 [公开复算包][zip] 的解包根目录，使用 Python 3.12 和 python-flint 0.9.0。脚本先核对三份所用公开源码的 SHA-256。它用精确有理数核对三阶矩证书与两档压力常数，用 Arb 重放绕行格和、六枚编号及必要拷贝数。

~~~sh
python3 -B ch39-nineteen-shell-radial-pressure.py
python3 -B -O ch39-nineteen-shell-radial-pressure.py
~~~

Python 3.12.13 和 python-flint 0.9.0 的两种模式均退出 0，标准错误为空。两次标准输出的 SHA-256 均为 `09d6af786285a5e5a3e91e85fc5eb43a1e61972e86fc00bb6cd4c9373f12a213`。复算脚本的 SHA-256 为 `57e1dfbbd2af50375139bf3e2879396905f57b08344babaac0e001986bf3e194`。

[replay]: ch39-nineteen-shell-radial-pressure.py
[zip]: ../ch39-omega-math-replay.zip
[shell]: ch39-nineteen-lattice-shells.py
[haar]: ch39-two-arm-finite-haar-wilson.md
[zeros]: ch39-six-zero-two-arm-stationarity.md
[six]: https://github.com/the-omega-institute/trureturing-experiments/blob/6ac4813cec63e400aa874f34e0de6048975e8002/experiments/ch39-omega-research/replay/ch39-three-scale-reflected-zero-pairs.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[prior]: https://github.com/the-omega-institute/trureturing-experiments/blob/92a00e9166783878e502aa26335901f41e766c8a/experiments/ch39-omega-research/replay/ch39-periodic-scalars-nonzero-winding-radial.md
[tiers]: ch39-periodic-scalars-einstein-radial-exclusion.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
