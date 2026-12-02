# 二十亿高度的双钟候选在三素数壳势上均无角向驻点

从 \(0<\gamma_n\le2\times10^9\) 的 5,913,731,665 枚计重正零点出发，原双钟按共同尺度 \(s\) 校准，差钟改变量 \(|(s-1)v|\le2^{-48}\)。固定首钟近整周容差 \(1/1024\) 周和温比 \(29/21,29/15\) 的原四个有号闭窗。精确计重及角窗裁剪留下 83 个实际编号、332 个允许的钟速闭区间。[固定输入证书](ch39-common-clock-zero-certificate.json) · [双钟判据与 RH 的作用](ch39-common-clock-zero-certificate.md)

给十九态两臂壳加入同一编号的三个实际素数相位 \(2^{i\gamma_n},3^{i\gamma_n},5^{i\gamma_n}\)，各素数取固定非负权，总权为 \(\lambda=5\times10^{-8}\)。在原物质短线势满足下述曲率界的背景上，**全部 332 个候选窗中，自由能沿 \(u=|d|\) 严格上升**。每个窗内的角都可向较小的 \(u\) 略移以降低势，因此无法成为原可变 Wilson 角的局部极小。这里按原模型在固定素数相位和味背景上改变短线角。窗口端点也适用普通角圆上的导数。[固定相位与壳模型](ch39-common-clock-prime-gibbs.md) · [全权重复算](ch39-high-zero-simplex-slope.py)

## 势的导数如何排除驻点

令 \(\eta_p\ge0,\ \sum\eta_p=1\)，\(z=\sum\eta_p p^{i\gamma_n}\)，\(T=\tau/\lambda^2\)，\(d=\sigma u,\ \sigma=\pm1\)。写 \(B=(1-e^{2\pi i d})z/(T\lambda)\)，\(x=2\sin(\pi u)/(T\lambda)\)，\(\omega=e^{2\pi i/3}\)。壳的规范化自由能为 \(H(u)=F(u)-\tau\log(Z/19)\)，其中 \(F\) 是原物质短线势。用 \(m_0=7,\ m_1=m_2=6\)，定义
\[
 h_j=-\Re(\omega^j B),\quad Z=\sum_j m_j e^{h_j},\qquad
 D_j=\frac{h'_j(u)}{x'(u)}
 =-\Re\!\left(\omega^j \frac{-\sigma i\, e^{2\pi i d}z}{\cos(\pi u)}\right).
\]
据此
\[
 \frac{H'(u)}{2\pi\lambda\cos(\pi u)}
 =\frac{F'(u)}{2\pi\lambda\cos(\pi u)}-\frac{\sum_jm_je^{h_j}D_j}{Z}.
\]
模型的平坦壁曲率界为 \(18.2125926048<F_{\rm flat}''(0)<18.2125926051\)。原文在指定邻域给出 \(10^{-6}\) 的背景曲率误差，并对近角曲率漂移给出 \(2.46\times10^{-8}\) 的上界。因 \(F'(0)=0\)，可用 \(F'(u)\ge (18.2125926048-0.0000010246)u\)。指定平坦背景与满足原曲率条件的邻近背景均在适用范围。用于枚举编号的 \(1/1024\) 是读数容差；应用于某个具体味背景仍要核验其曲率。[平坦壁与近角导数证书](ch39-berend-c3-count-temperature.md) · [原曲率计算](ch39-berend-c3-count-temperature.py)

令 \(C=(18.2125926048-0.0000010246)u/(2\pi\lambda\cos(\pi u))\)。在每个闭角窗上，\((h_j,D_j)\) 对三个素数权重都是仿射函数。程序在权重三角形的顶点求区间，取包络，并验证
\[
 \sum_j m_j e^{h_j}(C-D_j-10^{-6})>0 .
\]
遇到未决三角形时用三边中点四等分，保留边界。332 个窗的完整覆盖共 67,637 个叶三角形，最大深度 17。因此 \(H'(u)/(2\pi\lambda\cos(\pi u))>10^{-6}\)。等权时直接计算得到更强的下界 \(1/100\)。权重沿角变化时会出现权重的导数项；本结果使用固定权重。[权重三角形复算](ch39-high-zero-simplex-slope.py) · [等权导数复算](ch39-high-zero-prime-gibbs.py)

## 同角自由能差

在相同 \(u\) 上，独立调相最优配分函数为 \(Z_*=7e^x+12e^{-x/2}\)。原三素数钟上，\(\log(Z_*/Z)>1/796\) 对等权成立，任意非负归一化权均满足 \(\log(Z_*/Z)>1/1272050\)。另一种约定将素数钟也随 \(s\) 缩放，实际素数读数取 \(p^{i(k-d)/v}\)，同角自由能差除以 \(\tau\) 后分别严格大于 \(1/796\) 和 \(1/1390131\)。表述角向驻点时取上一节固定原素数相位的导数。[能量区间与输入摘要](ch39-high-zero-prime-gibbs.py)

权重单纯形上的能量下界由 \(Z\) 的凸性归结为三个顶点。在接近最优相位时，还可用无消去的正下界。设 \(\beta=-B/|B|\) 为顶点相对于最优方向的单位相位。原十九态配分函数的贝塞尔展开各项系数非负，第一项给出 \(Z_*-Z\ge2 I_1(x)(1-\Re\beta)\ge x|1-\beta|^2/2\)。因此 \(\log(Z_*/Z)\ge x|1-\beta|^2/(2Z_*)\)。程序同时计算该下界和直接配分函数的区间下界，使用较强者。[贝塞尔展开](ch39-berend-c3-all-temperature.md)

在[复算包](../ch39-omega-math-replay.zip)根目录，使用 python-flint 0.9.0 运行：

~~~sh
python3 -B ch39-high-zero-prime-gibbs.py
python3 -B ch39-high-zero-simplex-slope.py
~~~
