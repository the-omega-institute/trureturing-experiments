# 精确共用能标时阈值和逆耦合的有限容差密度

取第 99,596 与第 4,194,321 枚正零点为靶点。第一参考固定为第 132 枚，第一反馈强度固定为 \(0.77845\)。在原始镜像 \(12+1\) 塔和九味汤川流模型中，以固定证书的连续参考根 \((w_*,L_*,t_*,u_*,v_*)\) 为基准，记第一组的共同逆耦合为 \(A_*\)。在第二组精确共用能标 \(1000e^{L_*}\,\mathrm{GeV}\) 时，取精确半宽
\[
a_0=\frac{37}{10^{11}},\qquad b_0=\frac{7}{1250000000}.
\]
对每个 \(0<a\le a_0\)、\(0<b\le b_0\)，在下文给出的单个原周数邻域 \(U\) 内，条件 \(|w-w_*|<a,\ |A-A_*|<b\) 的相位集 \(E_{a,b}\) 恰由同一张图覆盖。其归一化 Haar 面积及实际第二参考零点的自然密度满足
\[
111.848\,ab\ \le\ \mu(E_{a,b})\ =\ d(a,b)\ \le\ 169.542\,ab .
\]
两个系数均为精确十进有理数。固定 \(a,b\) 后，分母为前 \(N\) 枚全临界带正零点，按解析重数计，再令 \(N\to\infty\)。[固定连续根](https://github.com/the-omega-institute/trureturing-experiments/blob/6389f53789bf6c134d7a56dc4dbccfd5ea3fc121/experiments/ch39-omega-research/replay/ch39-two-target-full-gauge-triple-reference-domain.md) · [固定局部渐近式](https://github.com/the-omega-institute/trureturing-experiments/blob/75cb57af384203e6bb8d91156af9b110bfa74736/experiments/ch39-omega-research/replay/ch39-local-density-exact-energy-triple.md)

## 真根中心与整个输出矩形

固定 \(L=L_*\)，令 \(p=(t,u,v)\)、\(p_*=(t_*,u_*,v_*)\)。第二组的三支末端逆耦合记为 \(\boldsymbol B\)。两条规范残差 \(F,G\) 分别取投影 \((115,-333,218)/128\) 和 \((0,-1,1)\)，在 \(F=G=0\) 时共同逆耦合 \(A=B_2\)。给定输出 \((x,y)\)，令 \(w=w_*+x\)，对 \(p\) 解
\[
\mathcal R_{x,y}(p)=(F,G,A_*-B_2+y)=0.
\]
原试探盒的源码十进中心和半宽分别为
\[
\begin{aligned}
c&=(-.40540081882,\,28.33692493268,\,.462308913,\,.14500018274,\,.38171140456),\\
r&=(5\cdot10^{-10},\,10^{-9},\,1.2\cdot10^{-6},\,2\cdot10^{-8},\,5\cdot10^{-8}).
\end{aligned}
\]
复算以有理数核对 \(c+[-r,r]\) 含于原 Arb 试探盒。取 \(p\) 的闭盒 \(P=p_*+[-\rho,\rho]\)，其中 \(\rho=(6\cdot10^{-7},10^{-8},2.5\cdot10^{-8})\)。记 \(\lambda=201/200\)，并取扩大后的闭输出矩形 \(\bar R=[-\lambda a_0,\lambda a_0]\times[-\lambda b_0,\lambda b_0]\)。设 \(I_i\) 为公开根包围，则把 \(w\) 的偏移放宽到 \(\lambda a_0\)，将 \(p\) 放宽到 \(P\)，各轴仍有下列严格余量。它们按 \(r_i-\max_{z\in I_i}|z-c_i|-\mathrm{width}_i\) 计算，所用 \(\mathrm{width}=(\lambda a_0,0,\rho)\)。
\[
(7.115\cdot10^{-11},\ 2.07\cdot10^{-10},\
 5.14554\cdot10^{-7},\ 4.124\cdot10^{-9},\ 5.014\cdot10^{-9}).
\]
全域因此留在原试探盒内部。原证书把轻谱和阈值事件严格隔开，故此处的各残差连续可微，且 \(0<t<1\)。

取原预条件器 \(C\) 的右下 \(3\times3\) 块 \(C_3\)。其源码十进值为
\[
\begin{pmatrix}
8.72772 & -29.96985 & -53.31039\\
-1.17151 & 4.78139 & .766451\\
-5.09422 & 16.14928 & 2.018887
\end{pmatrix}.
\]
复算采用实际使用的 160 位二进制有理中点。第一组与 \(p\) 无关，故 \(I-C_3D_p\mathcal R\) 就是原五维缺陷矩阵的右下块。以 \(\rho\) 为权的最大范数取原 \(p\) 轴权重的一半，行比值相同。原 \(0.141\) 上界适用，抽取此块后各加权行和分别小于 \(0.068711,\ 0.122708,\ 0.125130\)。\(C_3\) 的行列式为负。

在 \(p_*\) 处，原残差在 \(x=y=0\) 时为零。沿 \(w\) 的线段，位移界只需第二组的响应。复算直接调用固定证书中第二组的有号伴随，用末端行 \((0,1,0)\) 读出
\[
 B_{2,w}\in[-0.098614185600,\ 0.153931176740].
\]
这一步使用第二试探盒的事件跳跃响应，计算 \(\sum_{q=1,2,3}(\partial_w\log m_q)\sum_{j} n_{qj}\,\mathrm{response}(q,j)\)。用 \(F_w,G_w,B_{2,w}\) 各自的绝对值上界逐项相乘，在 \((|x|,|y|)\le(10^{-10},2\cdot10^{-9})\) 时，三个归一化中心位移分别小于 \(0.219343,\ 0.501843,\ 0.710616\)。

扩大容差时，在同一流管中直接取末端行 \(C_{3,i1}P_1+C_{3,i2}P_2-C_{3,i3}(0,1,0)\)，其中 \(P_1,P_2\) 是上述两条规范投影。由线性性，所得有号 \(w\) 响应是 \(J_i=(C_3(F_w,G_w,-B_{2,w})^\top)_i\)。其绝对值上界可取 \(3.953711,\ 11.424542,\ 16.893702\)。脚本以未舍粗的外包端点核对，在整个 \(\bar R\) 上，
\[
\frac{|(C_3\mathcal R_{x,y}(p_*))_i|}{\rho_i}
\ \le\ \frac{\sup |J_i|\lambda a_0+|C_{3,i3}|\lambda b_0}{\rho_i}
\ <\ (0.502502,\ 0.856181,\ 0.705770)_i
\ <\ 1-0.141 .
\]
因此 \(p\mapsto p-C_3\mathcal R_{x,y}(p)\) 把 \(P\) 严格映入自身，并给每一个 \((x,y)\in\bar R\) 唯一的 \(p(x,y)\in\operatorname{int}P\)。在整个闭矩形上，解随输出连续，并在每个点附近由隐函数定理给出连续可微延拓。[固定证书的伴随和预条件器](https://github.com/the-omega-institute/trureturing-experiments/blob/6389f53789bf6c134d7a56dc4dbccfd5ea3fc121/experiments/ch39-omega-research/replay/ch39-two-target-full-gauge-triple-reference-domain.py)

## 相位邻域与面积雅可比

在整个原试探盒上，记
\[
 M=\det D_{(w,t)}(F,G),\qquad H=\det D_{(t,u,v)}(F,G,A_*-B_2).
\]
从原雅可比区间求得 \(M\in[-0.136224106164,-0.120610617186]\)。对同一相位、同一 \(L_*\) 的任意两个解，连接其 \((w,t)\) 的线段留在原试探盒。两方程之差是沿线段的平均 \(2\times2\) 矩阵乘以参数之差。平均矩阵的每个条目仍在原区间内，其行列式也在这个负区间内。因此同一相位在试探盒内至多给出一对 \((w,t)\)，也就至多给出一对输出。

令 \(\Psi(x,y)=(u(x,y),v(x,y))\)，取明确的开邻域 \(U=\Psi(\operatorname{int}\bar R)\)。以 \((w,t,u,v)\) 为列，对 \((F,G,w,A_*-B_2)\) 取行列式。沿 \(w\) 那一行展开给出 \(H\)。改用 \((F,G,u,v)\) 作坐标，再取 \(y=B_2-A_*\)，得到 \(\det D\Psi=-M/H\)。用原区间缺陷矩阵的右下块 \(D\)，有 \(H=\det(I-D)/\det C_3\)。行列式对九个矩阵条目分别仿射，枚举 \(2^9\) 个区间顶点得到
\[
 H\in[-0.004313367343,-0.003213936423],\qquad
 111.848222157887\ \le\ 4|\det D\Psi|\ \le\ 169.541755907298.
\]
最后一对界由未舍入的有理数区间相除，再向外舍入。二者对整个输出矩形统一成立。雅可比处处可逆且相位投影单射，故 \(\Psi\) 给出 \(\operatorname{int}\bar R\) 到 \(U\) 的微分同胚。

\(U\) 含有以 \((u_*,v_*)\) 为中心、半宽 \(9\cdot10^{-10}\) 周的闭正方形，并且 \(U\subset\{|u-u_*|<10^{-8},\ |v-v_*|<2.5\cdot10^{-8}\}\)。为核对内方形，连接根和任意图上解，设 \(d=\max(|u-u_*|,|v-v_*|)\)。对 \(F,G\) 的割线用 Cramer 法则和同一个平均行列式界，得 \(|x|\le0.301044444090\,d\)、\(|t-t_*|\le268.478380690699\,d\)。再用第二组 \(B_{2,w}\) 与原第三残差的 \(p\) 列，得 \(|y|\le5.784018441096\,d\)。当 \(d\le9\cdot10^{-10}\) 时两个输出都严格小于扩大半宽。闭矩形的连续单射给出 \(\partial U=\Psi(\partial\bar R)\)，这条边界因而避开内方形。由从根出发的线段，内方形全部位于 \(U\)。两轴坐标在单位正方形内部，且这里的角度单位为原周数。[原周数和导数约定](https://github.com/the-omega-institute/trureturing-experiments/blob/75cb57af384203e6bb8d91156af9b110bfa74736/experiments/ch39-omega-research/replay/ch39-local-density-exact-energy-triple.md)

\(E_{a,b}=\Psi((-a,a)\times(-b,b))\)，且 \([-a,a]\times[-b,b]\subset\operatorname{int}\bar R\)。四条闭输出边的像为紧 \(C^1\) 弧，边界 Haar 面积为零，改用闭容差也给出相同的面积和密度。对 \(|\det D\Psi|\) 在面积为 \(4ab\) 的输出矩形上换元，即得所述有限双边界。每轴平移半周会给出另一张同面积图，本文只计根所在的原周数单图。

## 实际参考的编号密度与有限高度

写 \(\gamma_n\) 为全临界带按高度递增并按重数排出的正零点纵坐标。双钟相位为 \(\gamma_n(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})/(2\pi)\pmod 1\)，其中 \(\theta_d=\arccos(1-d/1734)\)。固定公开等分布证明用 Galois 字符分离频率，再对实际零点应用 Weyl 判据。在每对固定正容差下，前 \(N\) 枚落入 \(E_{a,b}\) 的个数除以 \(N\) 趋于 \(\mu(E_{a,b})\)。分母包含 \(U\) 外的零点。全临界带的陈述无条件成立，在 RH 下这些纵坐标全来自临界线。[双钟等分布证明](https://github.com/the-omega-institute/trureturing-experiments/blob/5240f2851e412d145dff68f21e427484bfe703b9/experiments/ch39-omega-research/replay/ch39-dilated-zero-phase-independence.md)

公开的 \(10^9\) 高度证书排除了 \(0<\gamma\le10^9\) 内实际零点对精确根的命中，也覆盖同双倍相位的半周平移。本文的有限界控制固定正容差的 Haar 面积和极限密度。给定高度内的正容差命中数、首个实际参考编号和随编号收缩容差的速率仍待核验。原第 39 章四问仍开放。[十亿高度的全临界带零点计数](https://github.com/the-omega-institute/trureturing-experiments/blob/5ec2d3b6afc1d8da2a30e368f89b8cf4df960e37/experiments/ch39-omega-research/replay/ch39-billion-height-actual-reference-exclusion.md) · [原四问](https://github.com/the-omega-institute/trureturing-books/blob/main/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#sec-ch39-11-4)

## 复算

在含固定对象的公开实验仓库根目录执行。环境为 Python 3.12.13、NumPy 2.5.4、python-flint 0.9.0 和 FLINT 3.6.0。脚本校验固定根证书和固定渐近式脚本的 SHA-256，再运行原谱与流的复算并校验其完整 JSON。它截取同一次计算中第二组已经得到的伴随响应，有限矩形和面积计算用 Python 的精确有理数。JSON 中后缀为 *_e12* 的端点以 \(10^{-12}\) 为单位向外取整。[复算脚本](ch39-finite-window-exact-energy-density.py)

~~~sh
set -eu -o pipefail
replay=experiments/ch39-omega-research/replay
mkdir -p .cache
snapshot=$(mktemp -d "$PWD/.cache/finite-window.XXXXXX")
pin=6389f53789bf6c134d7a56dc4dbccfd5ea3fc121
density=75cb57af384203e6bb8d91156af9b110bfa74736
p1=7511086aaf2db418ccf998c791ad5291fda261c8
p2=5240f2851e412d145dff68f21e427484bfe703b9
p3=05efcc1ac314b775c3d8934820d139cfbca8266a
fixed=ch39-fixed-actual-references-exact-common-scale
git archive "$pin" "$replay/ch39-two-target-full-gauge-triple-reference-domain.py" |
  tar -xf - -C "$snapshot"
git archive "$density" "$replay/ch39-local-density-exact-energy-triple.py" |
  tar -xf - -C "$snapshot"
git archive "$p1" "$replay/$fixed.py" "$replay/$fixed.md" | tar -xf - -C "$snapshot"
git archive "$p2" "$replay/ch39-raw-mirror-enriched-4194305-forecast.py" \
  "$replay/ch39-two-independent-reference-energy-overlap.md" \
  "$replay/ch39-dilated-zero-phase-independence.md" | tar -xf - -C "$snapshot"
python3 -B "$snapshot/$replay/$fixed.py" --sources "$snapshot/$replay" --list-sources |
  sed "s|^|$replay/|" | xargs git archive "$p2" | tar -xf - -C "$snapshot"
git archive "$p3" "$replay/ch39-two-positive-zeros-common-gauge-scale.py" \
  "$replay/ch39-two-positive-zeros-common-gauge-scale.md" | tar -xf - -C "$snapshot"
python3 -B "$replay/ch39-finite-window-exact-energy-density.py" --sources "$snapshot/$replay"
~~~
