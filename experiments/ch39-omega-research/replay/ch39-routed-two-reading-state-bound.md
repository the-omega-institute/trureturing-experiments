# 两次 609 路由热力读数所需的普通有限迹维数

固定 [bf4922b2 的正系数卷积][convolution]，取 \(N=21\cdot609=12789\)、\(t=6.899\times10^{-9}\) 周、\(\lambda=5\times10^{-8}\)、\(x=2\sin(\pi t)/\lambda\)、\(y=x/2\)。两处绝对容差均为 \(\epsilon=1/1000\)。定义
\[
w=Ny\bigl(R_{\rm orig}(x)-R_{\rm orig}(y)-2\epsilon\bigr),
\qquad L=1+w e^{1+w}.
\]
最少微观态数 \(D_{\min}\) 满足
\[
0<D_{\min}-L<885\,221\,000,\qquad
\frac{D_{\min}-L}{L}<6.63\times10^{-412}.
\]
\(L\) 与 \(D_{\min}\) 均约为 \(1.3357040633206143\times10^{420}\)。两者的十进对数均在开区间 \((420.12571024713386939370103209469,\ 420.12571024713386939370103209470)\)。\(D_{\min}\) 有 421 位，十九态无法满足这两个读数。对这一对固定读数，高精度检验还给出 \(D_{\min}=1+\lceil w e^{1+w}+w(w+1)^2\rceil\)，其中 \(w\) 按上式精确定义。[复算][replay]

## 必要条件

普通迹给每个微观态相同的先验权重，重复能级用整数重数计。对有限实能级 \(E_i\)，令 \(R_E(u)=(\log\sum_i e^{-NuE_i})'/N=-\langle E\rangle_u\)。写 \(a_i=NyE_i\)，\(p_i=e^{-a_i}/\sum_j e^{-a_j}\)，\(m=\max_i p_i\)，\(q_i=p_i^2/\sum_j p_j^2\)。因为 \(x=2y\)，\(q\) 正是 \(x\) 处的分布。以自然对数计熵，
\[
Ny\bigl(R_E(x)-R_E(y)\bigr)
=\mathbb E_p a-\mathbb E_q a
\ \le\ \mathbb E_p a-\min_i a_i=H(p)+\ln m.
\]
正响应差要求至少两个不同能级。每个有限能级的 \(q_i>0\)，此时第一个不等式严格。对剩下 \(n=D-1\) 态按总质量 \(1-m\) 均分可最大化它们的熵，所以
\[
H(p)+\ln m\le (1-m)\ln\frac{nm}{1-m}.
\]
令 \(z=nm/(1-m)\ge1\)。右端为 \(n\ln z/(n+z)\)。导数符号由 \(1+n/z-\ln z\) 决定，此式从正值严格减到负值。唯一极大点满足 \(v=\ln z-1=n/z\)，极大值等于 \(v\)，亦即 \(n=v e^{1+v}\)。满足两闭窗口时宽度至少为 \(w>0\)，故 \(n>w e^{1+w}\)。

## 两能级充分构造

按 Gibbs 能量 \(E\) 排序，取低能级一态、高能级 \(n\) 态。按力本征值 \(-E\) 排序，则下级重数为 \(n\)，上级为一态。无量纲间距 \(Ny\Delta E=\ln s=w+1\)，其中 \(s=e^{w+1}\)。高能级的两处 Gibbs 质量依次为 \(n/(s+n)\) 和 \(n/(s^2+n)\)。响应宽度是
\[
F=(w+1)\left(\frac{s^2}{s^2+n}-\frac{s}{s+n}\right).
\]
令 \(A=w(w+1)^2\) 及 \(n=ws+c\)。通分展开得到精确等价式
\[
F\ge w \iff c\ge A+(2w^2+2w+1)c/s+wc^2/s^2.
\]
取 \(n=\lceil ws+A+1\rceil\)，则 \(c\in[A+1,A+2)\)。用有理上界 \(w<959.5087761367\) 可得 \(A+2<885\,221\,000\)。因 \(w+1>60\) 且 \(e>2\)，可在余项中用 \(s>2^{60}\)、\(c<885\,221\,000\) 及同一 \(w\) 上界。两项余量之和小于一，故 \(F>w\)。这个整数构造使用精确的 \(w\)。

固定重数并将间距从零连续增至 \((w+1)/(Ny)\)，可取得任意介于零和 \(F\) 之间的宽度。取宽度 \(w\)，再共同平移全部能级，让 \(R_E(y)=R_{\rm orig}(y)+\epsilon\)，即得 \(R_E(x)=R_{\rm orig}(x)-\epsilon\)。取比 \(w\) 略大的宽度并平分误差，则两点均在窗口内部。独立小例取 \(D=5\)，低态一、高态四，\(s=4\)。直接按五个微观态求和给出高态质量 \(1/2\) 与 \(1/5\)，宽度为 \(3\ln(4)/10\)，在 \(2/5\) 与 \(9/20\) 之间。源码还用有理输入逐项检查通分恒等式，覆盖严格小于、等于与严格大于三种情形。[复算][replay]

## 固定读数的精确整数阈值

对任意 \(D\ge2\)，两读数的最大宽度由上述一低态、\(D-1\) 个等高态取得。把宽度视作概率单纯形上的连续函数
\[
G(p)=-\sum_i p_i\ln p_i+\frac{\sum_i p_i^2\ln p_i}{\sum_i p_i^2}.
\]
边界点可给一个零分量加入 \(\delta\)，其余同时乘以 \(1-\delta\)。熵增为 \(-\delta\ln\delta+O(\delta)\)，第二项只变动 \(O(\delta)\)，所以极大点在内部。记 \(S=\sum_i p_i^2\)、\(B=\sum_i p_i^2\ln p_i/S\)。驻点的各正分量 \(t\) 都满足同一个等式 \(h(t)=\text{常数}\)，其中
\[
h(t)=-1-\ln t+\frac{2t\ln t+t-2tB}{S},\qquad h''(t)=t^{-2}+2/(St)>0.
\]
把驻点的 \(S,B\) 固定，方程至多有两根。等概率给零宽度，故极大点有两根。大根的 \(h'\) 严格为正。若大根有两个分量，沿这两个分量等量反向变化时 \(S,B\) 的一阶变化均为零，\(G\) 的二阶导为 \(2h'(t)>0\)，与极大矛盾。由此得到精确的一维判据
\[
D\ \text{可行}\iff
\max_{g>0}\frac{g n e^g(e^g-1)}{(e^{2g}+n)(e^g+n)}\ \ge w,\qquad n=D-1.
\]
同一最大宽度随 \(D\) 非减，因为在单纯形边界可嵌入更小维的概率向量。

对 \(g>0\)，记上式分式为 \(F_n(g)\)，\(\ell(g)=\ln F_n(g)\)。\(\ln g\) 与 \(\ln(e^g-1)\) 凹，两项对数分母各为凸函数，故 \(\ell''(g)\le-1/g^2\)。设 \(g_0=w+1\)，\(k=1/(g_0+1)^2\)，\(d=\ell'(g_0)\)。若 \(0<d<k\)，极大点在 \((g_0,g_0+1)\)，且
\[
\max_g\ell(g)-\ln w\le \frac{F_n(g_0)-w}{w}+\frac{d^2}{2k}.
\]
用 1664 位 Arb 区间，对 \(n=\lfloor ws+A\rfloor\) 验证上式右端严格为负。计算时先乘 \(s\)，并从通分恒等式中消去首项，斜率写为 \(d=c/[g_0(s+n)]+1/(s-1)+2n/(s^2+n)\)。对 \(n=\lfloor ws+A\rfloor+1\) 在 \(g_0\) 直接验证 \(F_n(g_0)>w\)。区间还严格分离 \(ws+A\) 与相邻整数，所以整数门槛可用精确公式表示。由此得到 \(D_{\min}-L\in(885220833.71076,885220833.71077)\)。[复算][replay]

## 算术输入与适用范围

区间复算用公开的 \(B(z,u)^{29}\) 与 \(29 B_u(z,u)B(z,u)^{28}\) 的 \(z^N\) 系数比，分别在 \(u=x\) 与 \(u=x/2\) 求 \(R_{\rm orig}\)。两处响应约为 \(0.39995447705136362187\) 和 \(0.22487469059982158348\)。由区间得到
\[
959.50877613660750130048447249651<w<959.50877613660750130048447249653.
\]
对数下端使用 \(\ln L/\ln 10\)，上端使用 \(\ln(L+885221000)/\ln 10\)。严格加性界来自精确表达式 \(A+2\)，其有理上界严格低于 \(885221000\)。整数检验用新的高精度卷积包络计算 \(ws+A\) 的相邻整数。[公开卷积][convolution] · [复算][replay]

这里的最小化对象是同一组实能级的两次 Gibbs 读数，温度参数比例、均匀先验、各点绝对容差和允许共同能量平移都属于模型假设。原路由的有标号全迹由 \(29^N 19^{29\cdot609}\) 个配置给出。两级谱和共同位移由两个目标读数选取，其他温度的响应、相位依赖和真实谱仍需独立检验。[原路由][convolution]

冻结 RH 给出经典非平凡零点的临界线位置。实际编号与 Wilson 相位命中另需有限零点计数、隔离和相位包围。这里使用的有限算术输入是 \(21,29,609\) 的明示重数及其卷积。把真实零点的相位落实到选定角、从同一作用确定能级和尺度、以及用固定谱作留出预测，仍属开放工作。[OMEGA MATH][omega] · [冻结 RH][rh] · [有限零点证书示例][zeros]

## 复算

在复算目录或公开复算包的解包根目录，用 Python 3.12 与 python-flint 0.9.0 运行。同目录的原卷积源码按 SHA-256 核对。

~~~sh
python3 -B ch39-routed-two-reading-state-bound.py
python3 -B ch39-routed-two-reading-state-bound.py --exact
~~~

[convolution]: https://github.com/the-omega-institute/trureturing-experiments/blob/bf4922b2fe6b0678582e2cfc31143713e67ac0ae/experiments/ch39-omega-research/replay/ch39-finite-routed-wilson-trace.md#正系数卷积与端点
[replay]: ch39-routed-two-reading-state-bound.py
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[zeros]: ch39-two-fixed-mass-actual-zeros.md
