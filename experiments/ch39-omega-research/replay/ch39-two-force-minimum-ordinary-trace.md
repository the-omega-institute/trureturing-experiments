# 609 整路由两处力的精确最小普通迹维数

在原微温、每标记归一 \(N=12789\) 下，一个固定厄米生成元的普通等权有限迹，要在 \(x\) 与 \(y=x/2\) 逐处逼近 609 整路由的无量纲力，闭容差分别为 \(0.001\)，最少需要 **421 位十进制整数**所给的维数。下式中的指数与取整定义该整数，两能级谱达到它。[原有限路由][original] · [Arb 复算][script]

~~~text
1335704063320614298392247724827009316907901831696622324172855068234151288780813255540174028978136413694699958209568745186751321234316449776720686847405947210463929041511141151308848901899990312418846536921697292750657108769611480690154356867562981619608547939691875004995777059378720721165020760103746193762314395633024460752525921835495353214369977111603059396220407578606063749952265899566814746761843771669831058884653
~~~

## 固定读数与判定

令 \(t=6.899\times10^{-9}\) 周、\(\lambda=5\times10^{-8}\)、\(\tau_0=\lambda^2\)，并定义 \(x=2\sin(\pi t)/\lambda\)、\(y=x/2\)。读取 \(R=(\log Z)'/N\)，其中 \(Z\) 是固定公开源码的 21 源、29 汇、每源 609 标记、每汇 609 份十九态壳的退火配分。两处力约为 \(R(x)=0.399954477051364\) 和 \(R(y)=0.224874690599822\)。半倾斜给出同一微温处的第二个谱幅。这两个读数和归一化沿用公开的有限精度维数界。[原力的定义][original] · [两点的选取][coarse]

候选谱 \(a_1,\ldots,a_D\) 由同一个固定厄米生成元给出，按整数重数计数，定义
\[
 Z_D(v)=D^{-1}\sum_{i=1}^D e^{v a_i},\qquad
 R_D(v)=N^{-1}\frac{d}{dv}\log Z_D(v).
\]
对 \(v=x,y\) 同时要求 \(|R_D(v)-R(v)|\le\epsilon=1/1000\)。令
\[
 w=Ny\bigl(R(x)-R(y)-2\epsilon\bigr),\quad s=e^{w+1},\quad
 b=ws,\quad c_0=w(w+1)^2,\quad k=\lfloor b+c_0\rfloor .
\]
此处 \(w>0\)。两闭窗要求 \(Ny(R_D(x)-R_D(y))\ge w\)。若谱的两力差恰为 \(w/(Ny)\)，同加一个常数到全部 \(a_i\) 即可使两力命中最近的端点 \(R(y)+\epsilon\) 和 \(R(x)-\epsilon\)。

## 排除所有 \(D\le k+1\)

一维谱的两力差为零。任取 \(D\ge2\)，以 \(p_i=e^{y a_i}/\sum_j e^{y a_j}\) 表示 \(y\) 处的概率，并令 \(m=\max_i p_i\)、\(n=D-1\)、\(u=(1-m)/m\)。由 \(x=2y\)，\(x\) 处的概率正比于 \(p_i^2\)。在一个最大坐标之外，令 \(r_i=p_i/m\) 和 \(q_i=p_i/(1-m)\)。后者为条件尾分布。以 \(H(p)=-\sum_i p_i\log p_i\) 表示熵，则
\[
 Ny(R_D(x)-R_D(y))=A-B_2,\qquad
 A=H(p)+\log m,\qquad
 B_2=\frac{\sum_{\rm tail}r_i^2(-\log r_i)}{1+\sum_{\rm tail}r_i^2}.
\]
记 \(U(n,u)=\frac{u}{1+u}\log(n/u)\)。用均匀条件尾分布 \(Q_i=1/n\) 可得
\(U-A=(1-m){\rm KL}(q\Vert Q)\ge0\)。又 \(B_2\ge0\)，所以能通过两力测试的谱必有 \(U(n,u)\ge w\)。

设 \(h(z)=z-1-\log z\)。从 \(U(n,u)\ge w\) 化简得
\(\log(n/b)\ge h(w/u)\ge0\)，故 \(n\ge b\)。同一恒等式给出 \(U(b,u)-w=-\frac{u}{1+u}h(w/u)\le0\)。若 \(n\le k\)，则
\[
 h(w/u)\le\delta=\frac{k-b}{b}<10^{-410},\qquad
 U(n,u)-w\le\frac{u}{1+u}\delta .
\]
在 \([1/2,2]\) 上 \(h''(z)=z^{-2}\ge1/4\)，且 \(h(1)=h'(1)=0\)，故 \(h(z)\ge(z-1)^2/8\)。端点下界与区间外的单调性迫使 \(w/u\in[1/2,2]\)。Arb 验证 \(8\delta<10^{-406}\)。令 \(\eta=10^{-203}\)，则
\(w/(1+\eta)<u<w/(1-\eta)\)。这个包围也给出 \(0.001<m<0.002\)。

若某尾坐标 \(r_j\ge1/8\)，则 \(q_j\ge m/(8(1-m))>m/8\)。把条件尾分布按坐标 \(j\) 和其余坐标合成二元分布。对数和不等式使相对熵在合并时不增加。二元相对熵在第一概率变量上的二阶导为 \(1/z+1/(1-z)\ge4\)，在 \(z=1/n\) 处值和一阶导都为零，由此
\[
 U-A\ \ge\ 2(1-m)(q_j-1/n)^2
 \ >\ 2(1-0.002)(0.001/16)^2\ >\ \delta .
\]
中间一步使用 \(1/n\le1/b<0.001/16\)。这与 \(A\ge w\) 及 \(U-w\le\delta\) 矛盾。故所有尾比 \(r_i<1/8\)，包括最大概率的坐标只能有一个。

令 \(B_0=u^2\log(n/u)/(n+u^2)\)。以 \(B_0\) 为常数，函数 \(g(r)=r^2(-\log r-B_0)\) 在 \(0<r\le1/8\) 上严格凸，因为 \(g''(r)=2\log(1/r)-3-2B_0\)，而证书验证 \(2\log8-3-2B_0>0\)。尾比均值为 \(u/n\)，Jensen 给出
\[
 \sum_{\rm tail}g(r_i)\ \ge\ n g(u/n)=B_0,
 \qquad B_2\ge B_0 .
\]
记 \(u_-=w/(1+\eta)\)、\(u_+=w/(1-\eta)\)。为了检验整个 \(b\le n\le k\) 区间，在程序中逐因子取界
\[
 \frac{u_-^2\log(b/u_+)}{k+u_+^2}\le B_0
 \le\frac{u_+^2\log(k/u_-)}{b}.
\]
整个区间上，Arb 验证
\[
 s B_0-\frac{u}{1+u}\frac{k-b}{w}>0.0000744 .
\]
由于 \(s[U(n,u)-w]\le\frac{u}{1+u}\frac{k-b}{w}\)，必有 \(A-B_2\le U(n,u)-B_0<w\)。因此所有 \(D\le k+1\) 均无法通过。

## 两能级谱在 \(D=k+2\) 达到

按生成元本征值排序，取 \(n=k+1\) 份较低本征值和一份较高本征值，以 \(g=y(a_{\rm high}-a_{\rm low})\) 表示无量纲间距。在 \(y\) 和 \(2y\) 处，较低本征值的总概率分别为 \(n/(n+e^g)\) 和 \(n/(n+e^{2g})\)，所以
\[
 Ny(R_D(x)-R_D(y))=g\left(\frac{n}{n+e^g}-\frac{n}{n+e^{2g}}\right).
\]
试取 \(g=\log s=w+1\)。令 \(c=n-b\)，代入 \(n/s=w+c/s\) 并乘上正分母 \((w+c/s+1)(w+c/s+s)\)。此时力差至少为 \(w/(Ny)\) 当且仅当
\[
 c-c_0-(2w^2+2w+1)c/s-wc^2/s^2\ge0.
\]
Arb 为左端给出严格下界 \(0.9285\)。间距从零连续增加到 \(w+1\) 时，所需的无量纲差 \(w\) 由介值定理达到。再用共同能级平移命中两个闭窗最近端点，得到 \(D_{\min}=k+2\)。

## 复算与适用范围

用 Python 3 与 python-flint 0.9.0 在两个源码所在目录执行。代码校验公开求迹源码的 SHA-256，在 1690 位 Arb 工作精度调用 \(R(x),R(x/2)\) 的有限卷积。若只下载文件，使用固定提交的原求迹源码与本页的复算脚本。区间覆盖取整、整个假设尾部区间的排除量，以及两能级的严格达到余量。[固定版本的原求迹源码][trace] · [复算脚本][script]

~~~sh
python3 -B ch39-two-force-minimum-ordinary-trace.py
~~~

整数取整证书给出 \(\operatorname{frac}(b+c_0)\in(0.07148,0.07149)\)。余量与尾部区间均由 Arb 比较验证，输出中的十进制球是便于阅读的外包围。

已公开的单纯形极值分析将任意维数的最大两力宽度约化为一维优化。本页的排除步骤只需在临界维数区间内控制条件尾概率，用熵缺口与凸性直接处理任意谱。[同一读数的一维极值判据][extremum]

结论适用于同一归一、同一线性倾斜生成元、普通等权迹和两个指定力窗。另有关于联合对数迹和力的维数界。达到谱同时用两个目标读数确定间距与平移，属于事后两点插值。第三点、整段热迹、选角与规范耦合须各自另证。原路由、短线相位、微温和场表属于物理模型输入。[其他读数的维数界][coarse] · [原模型][original]

冻结的经典 RH 给出非平凡零点位于临界线的定理。此处只消耗有限壳计数与区间证书。若要求在实际零点编号上实现原模型的相位，仍需联合相位包围、有限零点计数与隔离，以及由同一作用导出制备和场表的动力学输入。[OMEGA MATH][omega] · [冻结 RH][rh] · [统一问题研究图谱][map]

[original]: https://github.com/the-omega-institute/trureturing-experiments/blob/bf4922b2fe6b0678582e2cfc31143713e67ac0ae/experiments/ch39-omega-research/replay/ch39-finite-routed-wilson-trace.md
[trace]: https://github.com/the-omega-institute/trureturing-experiments/blob/bf4922b2fe6b0678582e2cfc31143713e67ac0ae/experiments/ch39-omega-research/replay/ch39-finite-routed-wilson-trace.py
[script]: ch39-two-force-minimum-ordinary-trace.py
[coarse]: https://github.com/the-omega-institute/trureturing-experiments/blob/cc828d4ad80e8e131809fbed76e86d0a2402bbb1/experiments/ch39-omega-research/replay/ch39-finite-routing-dimension-stability.md
[extremum]: https://github.com/the-omega-institute/trureturing-experiments/blob/05ddb9782d62004dab3907ddcaf2dc623bcfb4fe/experiments/ch39-omega-research/replay/ch39-routed-two-reading-state-bound.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[map]: ../README.md#统一问题研究图谱
