# 荷三壁极限的完整手征热项在全部正热时不能修复联合径向曲率

固定原生形状、自旋 `0011`、五阶平坦双对偶壁及从光滑荷三 SD 一侧延续的三枚上手征指标零模。设 \(M=M_{\rm KK}>0\)、固定物理固有时 \(\theta>0\)、\(\sigma=\theta M^2\)、\(D=\partial_{\log M}\)、\(P=(D-4)(D-12)\)。对 \(q\in\{1,-4,2,-3,6\}\)、\(t=|d|\le6.9\times10^{-9}\)，以下联合量严格为负。

\[
 \frac{P\chi+(7/\pi)\tan(\pi t)\partial_t\chi}{M^8}<-25.64,
 \qquad \chi=M^8(3H_-+3).
\]

该结论覆盖全部 \(\sigma>0\)。固定正紧热时窗上，它也延续至充分靠近此壁的光滑荷三联络。以下为模型内书面证明和全区间 Arb 复算。[原生壁谱][wall] · [局部选荷三][chiral] · [复算][replay]

## 1. 两条平坦线与完整指标计数

采用周期一坐标，\(G_0=I-\mathbf1\mathbf1^T/5\)，\(Q[n]=|n|^2+(\sum_i n_i)^2\)，\(q_*(w)=w^TG_0w\)。设 \(h=(0,0,1/2,1/2)\)、\(\nu=(1,1,1,1)/5\)、\(e=(0,0,1,-1)\)、\(\delta=qd\)。两条味线在负手征各有两重自旋，因此

\[
 H_-(\sigma,\delta)=2\sum_{n\in\mathbb Z^4}\big[e^{-\sigma Q[n+h+\nu+\delta e]}+e^{-\sigma Q[n+h-\nu+\delta e]}\big].
\]

反演 \(n\mapsto-n-2h\) 把负角色的谱送到正角色、反号 \(\delta\) 的谱。交换第 3、4 坐标再把 \(-\delta\) 送回 \(+\delta\)，保持 \(Q,h,\nu\)。所以在每个有号 \(\delta\) 上两支热迹精确相等，且各自为 \(\delta\) 的偶函数。故 \(H_-=4\sum_n e^{-\sigma Q[n+h+\nu+\delta e]}\)。光滑荷三 SD 一侧的完整迹由配对和指标给出 \(H_+=H_-+3\)。在壁上取负手征平坦底并保留这三个缺陷指标态，故权 \((u,v)=(1,2)\) 的完整迹确为 \(3H_-+3\)。壁底平坦 Dirac 算子本身具有零指标。原光滑族的指标态由指定极限数据给出。[壁谱、配对和指标][wall]

## 2. 全正热时的格证书

写 \(T=\sigma\partial_\sigma\)。\(D(M^8 f)=M^8(8+2T)f\)，因此

\[
 B=\frac{P(M^8 H_-)}{M^8}=4(T^2-4)H_-.
\]

对正谱直接求导给出 \(B=4\sum_n(4x^2-4x-16)e^{-x}\)，其中 \(x=\sigma Q[n+h+\nu+\delta e]\)。Poisson 公式的完整角色为

\[
 H_-=\frac{4\pi^2}{\sqrt5\,\sigma^2}\sum_{w\in\mathbb Z^4} \cos(2\pi[w\cdot(h+\nu)+\delta(w_3-w_4)]) e^{-y},\qquad y=\pi^2 q_*(w)/\sigma .
\]

零绕行对 \(B\) 的贡献为零。非零项的 \(P\) 因子是 \(4y(y-5)\)，角导数因子为 \(-2\pi(w_3-w_4)\sin(2\pi[w\cdot(h+\nu)+\delta(w_3-w_4)])\)。当 \(0<\sigma\le1\) 时，设 \(a=\pi^2/\sigma\)，则 \(y\ge4a/5\ge4\pi^2/5>5\)。\(a^2y(y-5)e^{-y}\) 随 \(a\) 递减，因为其对 \(y\) 的对数导数为 \(3/y+1/(y-5)-1<0\)。同理 \(a^2 e^{-y}\) 递减。取角色绝对值上界一和导数上界 \(2\pi|w_3-w_4|\)，保留整个 \(\delta\) 区间。枚举 \([-4,4]^4\) 的绕行，以 \(5q_*\) 计壳，前两壳 \((4,6)\) 分别有 10、20 项。对外层 \(\|w\|_\infty=k\ge5\)，加第五坐标零，则 \(q_*\ge k^2/2\)、\(|w_3-w_4|\le2k\)，层重数 \(64k^3+16k\)。以 \(a=\pi^2\)、\(y=ak^2/2\)、\(y(y-5)\le y^2\) 估计径向尾，层间比小于 \((6/5)^7 e^{-11\pi^2/2}<1/2\)，导数尾也满足此比界。首外层乘二包住整个尾。[原全圆整格枚举][radial]

对 \(\sigma\ge1\) 改用正谱。把移位平衡成 \((.2,.2,-.3,-.3)+\delta e\)，枚举 \(n\in[-8,8]^4\) 的整数 \(100 Q_0\)，零位移最小为 30，盒外更大。由三角不等式 \(|\sqrt Q-\sqrt{Q_0}|\le\sqrt2|\delta|\)，在 \(|\delta|\le10^{-6}\) 上有 \((1-10^{-5})Q_0<Q<(1+10^{-5})Q_0\) 及 \(Q>.29\)。对每个 \([1,2],[2,4],\ldots,[16,32]\) 均分为 128 个闭胞。每胞包住 \(x\) 的上下端点。核 \(4(4x^2-4x-16)e^{-x}\) 在 \(x=(3+\sqrt{21})/2\) 达到全正轴最大值，故用端点和区间可能包含的该极值取上界。\(x>40\) 可使用 \(200e^{-x/2}\)。\(\sigma\ge32\) 时每个 \(x>4\)，核递减，使用 \(32(1-10^{-5})Q_0\) 作下端点。

统一全正轴有 \(|4(4x^2-4x-16)e^{-x}|\le200e^{-x/2}\)。由 \(|\partial_\delta Q|\le2\sqrt{2Q}\)、\(Q>.29\)，有 \(|4\sigma\partial_\delta Q e^{-x}|\le32e^{-x/2}\)。盒外层 \(k\ge9\) 满足 \(Q\ge(k-.301)^2\)，指数上界的层间比严格小于 \((10/9)^3 e^{-18.398/2}<1/2\)。全盒加这一尾给出如下向外放宽的上界。

| 热时 | 径向 \(B\) 上界 | \(|\partial_\delta H_-|\) 上界 |
| --- | ---: | ---: |
| \(0<\sigma\le1\) | 6.84（绝对值） | 0.175 |
| \(1\le\sigma\le32\) | 3.795 | 565 |
| \(32\le\sigma<\infty\) | 0.086 | 565 |

每个角色满足 \(B<7.45\)，所以 \(3B-48<-25.65\)。负手征导数保守地取 \(10^4\) 上界，\(\partial_t H_-(\sigma,qt)=q\partial_\delta H_-\)，包括负荷和 \(t=0\)。于是

\[
 \frac7\pi\tan(\pi t)|q|\,|\partial_\delta H_-|<.003,
 \qquad 3(B+.003)-48<-25.64.
\]

对 \(\eta=0\) 的局部选荷三区间 \(1/5<r=u/v<13/17\)、\(u,v>0\)，完整权迹为 \((u+v)H_-+3u\)，径向为 \((u+v)B-48u\)。联合量除以 \(M^8(u+v)\) 小于 \(7.453-48r/(1+r)<-.547\)。这一权域来自局部 \(a_4\) 作用，并且该结论是针对荷三壁的变分。全候选丛的完整有限热作用选荷需要比较其真实完整热迹。局部选荷三报告已给出会随热时交换选荷的例子。[局部权域及热时交换][chiral]

## 3. 光滑趋壁的一致性

在原壁谱所规定的 Uhlenbeck 点外收敛和固定平坦度量下，负手征平方是归一化协变 Laplace 算子 \(L_\delta\)。原 min–max 证明给每个固定序号本征值在紧角色集合上的一致收敛。对 \(\sigma\in[a,b]\subset(0,\infty)\)，Kato 热核支配给与联络及实角色无关的 \(\operatorname{Tr} e^{-aL_\delta/4}\) 上界。由此对固定正整数 \(j\)，\(\sum_{k>N}\lambda_k^j e^{-a\lambda_k}\) 一致趋零。例如由 \(N e^{-a\lambda_N/4}\le\operatorname{Tr}e^{-a L_\delta/4}\) 得 \(\lambda_N\to\infty\) 一致，再从 \(\lambda^j e^{-a\lambda/2}\) 有界得到尾界。连同逐序号收敛给热迹及其前两阶热时导数的一致收敛。

角色导数也一致收敛。\(L_\delta\) 由一个固定平坦角色沿 \(e\) 加到协变导数产生。对实 \(\delta\) 的二阶形式导数 \(L_\delta''=4I\)，一阶算子 \(A=L_\delta'\) 满足 \(\|Af\|^2\le8\langle f,L_\delta f\rangle\)（\(Q[e]=2\)）。在每个光滑联络上用 Duhamel 公式和迹循环性，

\[
 \partial_\delta^2 H_-=-4\sigma\operatorname{Tr}e^{-\sigma L_\delta}
 +\sigma^2\int_0^1\operatorname{Tr}[Ae^{-v\sigma L_\delta}Ae^{-(1-v)\sigma L_\delta}]\,dv .
\]

本征基中的积分核用指数函数的凸性 \(e^{-v\sigma\lambda_i-(1-v)\sigma\lambda_j}\le v e^{-\sigma\lambda_i}+(1-v)e^{-\sigma\lambda_j}\)，得第二项绝对值至多 \(8\sigma^2\operatorname{Tr}L_\delta e^{-\sigma L_\delta}\)。这两个上界由 Kato 支配在整个正紧窗一致有限，也证明 Duhamel 迹积分绝对收敛。用稍大的紧角色区间，差商与一阶导数的误差由一致二阶界乘步长控制。先取小步长，再用一致热迹收敛，得到 \(\partial_\delta H_-\) 一致收敛。在任何该热时窗及有限荷表上，联合不等式保留严格负余量。趋壁邻域依赖热时窗及原联络收敛；所有正热时统一的光滑邻域或定量邻域宽度仍需证明。[点外收敛、截断和角色一致谱][wall]

## 4. 联合径向驻点的意义

以标准四维 Einstein 框架计，\(M_0\) 是固定的 Weyl 参考标尺。固定内部拉回，宇宙学端项为 \(a M^4\)，角独立有限四次内曲率端项及无质量绕行径向因子为 \(b M^{12}\)（正常数 \(M_0^{-8}\) 可吸收入系数）。前两类局部端项在纯尺度幂律模型中均由 \(P\) 消去，也没有角力。设 \(\mathcal J V=PV+(7/\pi)\tan(\pi t)\partial_t V\)。联合驻点 \(DV=\partial_tV=0\) 时有 \(\mathcal J V=D^2V+48V\)。在 \(t=0\) 亦成立，因为乘角力的系数为零。若预定真空值非负，\(\mathcal J V<0\) 强制严格负径向 Hessian。若真空值为负，需要另外检查 \(D^2V=\mathcal J V-48V\)。[原 Einstein Weyl 与局部端项][radial]

原等幅两臂且统计温度物理尺度固定的作用取 \(\lambda=m/M\)、\(\tau=(\mu/M)^4\)。在 Einstein 归一化后，统计项为 \(V_{\rm stat}=-c M^8\log I_0(x)\)，其中 \(c>0\) 固定、\(x=2m M^3\sin(\pi t)/\mu^4\ge0\)。写 \(L(x)=\log I_0(x)\)。由统计配分积分 \(L(0)=0,L''\ge0\)（方差），有 \(L\le xL'\)。直接微分得到 P-热统计联合不等式

\[
 \frac{\mathcal J V_{\rm stat}}{cM^8}=16(L-xL')-9x^2 L''\le0.
\]

这里角力可能非零。使用联合算子消去总角力后，仍可逐项控制曲率。对原两档周期标量和原五塔，可进一步独立证出近中小角上的一个明确物理质量比窗。令 \(s=(10^9\,\mathrm{GeV}/M)^2\in[2.5\times10^{-15},10^{-12}]\)，即 \(10^{15}\le M/\mathrm{GeV}\le2\times10^{16}\)。153 个重复标量复分量的计数为 \(10\cdot6+9\cdot3+9\cdot3+15\cdot2+9=153\)。用原全圆文献的记号 \(J,I_j\)，原费米塔与无质量标量是固定 \(A,t\) 下的纯 \(M^{12}\) 项，重标量的每单位径向贡献为

\[
 \frac{P(-M^{12}J(s,qt))}{M^{12}}=12sJ_s-4s^2J_{ss}
 =-\frac{2s}{16\sqrt5}\sum_{w\ne0}\cos(2\pi q t(w_3-w_4))\,[6I_1+2s I_2].
\]

其中 \(6I_1+2sI_2=L_w^{-3}\Phi_8(s L_w)\)、\(L_w=\pi^2 q_*\)、\(\Phi_8\) 递减且 \(0<\Phi_8(z)\le12\)，并有 \(\Phi_8(z)\ge12-6z\)（\(f_1(0)=2,f_2(0)=1,f'_1=-f_2\)）。用直径至多 12 的 122460 个完整代表。角色的余弦下界为 \(1-(2\pi\cdot6\cdot6.9\times10^{-9}\cdot12)^2/2\)，外尾按 \(8(10/12^2+5/(2\cdot12^4))\) 扣除。复算给加权矩下界 42.75，故 \(PV_{\rm matter}/(M^{12}M_0^{-8})<-1.1412\times10^{-14}\)。对角势，原覆盖热核支配和壳层的交换对称性给无量纲二阶绝对上界 \(3\cdot2214(\sum q_*^{-3})/(4\sqrt5\pi^6)<33.888472\)，其中 2214 为原带荷分量平方荷总权（含费米子绝对权）。角势关于 \(t\) 偶且零位一阶导数为零，所以角力的联合修正小于 \(1.1295\times10^{-14}\)。程序直接核对相减余量大于 \(10^{-16}\)，故 \(\mathcal J V_{\rm matter}<-10^{-16}M^{12}M_0^{-8}\) 于上述闭窗。[原统计尺度及场表][stat] · [全圆径向核][radial]

任何固定非负系数乘本文的荷三完整热项，联合量都为非正，且系数正时严格为负。它无力修复上述窗中总势的负联合曲率，即使它改变了共同驻点的短线角力。对其他近中尺度，凡已有严格 \(\mathcal J V_{\rm matter}+\mathcal J V_{\rm stat}<0\) 证书，结论同样适用。这里局部端项仅指角独立并严格按 \(M^4,M^{12}\) 伸缩的项。其他局部作用、尺度对数、半径依赖权重、额外角势、曲率及规范反项需要实际算子；普通 \(M^8\) 局部常数也不会被 P 消去。阈值反馈若改变规范场表、物理体质量或稳定联络选择，需要重新核对相应模型的联合不等式与 Q1 交点。本证明只对指定场表、固定物理热时及固定内部拉回的变分给出证书。

## 5. 算术输入与复算

OMEGA MATH 引用的冻结 RH 声明提供经典 zeta 临界线结论。原实际编号的有限盒、总计数与 Hardy 符号见固定修订 32a07d22 的独立证书。本页全热时不等式对连续的整个闭小角带有效，因而可用于该带中已有算术证书的候选，无需假定精确实际零点命中。指定近中支的最新全尺度实际规范流数据未包含在给定固定修订的这两份实际编号证书中，本页的独立质量比闭窗及一般联合不等式条件给出可核对的使用范围。剩余开放输入包括物理系数、完整联络动力学、同一减除的规范反馈、真正的联合驻点及有限算术命中。 [OMEGA MATH][omega] · [冻结 RH][rh] · [实际零点复算][zeros]

在 `replay/` 或公开 ZIP 的解包根目录用 Python 3 与 python-flint 0.9.0 运行。两种模式均执行所有严格检查。

~~~sh
python3 -B ch39-charge-three-wall-heat-radial-obstruction.py
python3 -B -O ch39-charge-three-wall-heat-radial-obstruction.py
~~~

普通与优化模式均退出 0，标准错误为空，标准输出逐字节相同。源码 SHA-256 为 `0892ba1c2270d6df762eaa396eb4bf93f595eba489b3245f587307ca310e5865`，标准输出 SHA-256 为 `666b522f5c1167e2441d17175b37aa6e8945299fbf48abd1fcd3cae1569d788b`。

[wall]: https://github.com/the-omega-institute/trureturing-experiments/blob/12a777f1/experiments/ch39-omega-research/replay/ch39-instantonic-collision-twist-spectrum.md
[chiral]: https://github.com/the-omega-institute/trureturing-experiments/blob/12a777f1/experiments/ch39-omega-research/replay/ch39-local-chiral-heat-selects-charge-three.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c3795/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[stat]: https://github.com/the-omega-institute/trureturing-experiments/blob/12a777f1/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-statistical-prime-phase.md
[zeros]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[replay]: ch39-charge-three-wall-heat-radial-obstruction.py
