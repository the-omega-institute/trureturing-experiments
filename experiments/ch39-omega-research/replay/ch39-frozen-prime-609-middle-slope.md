# 固定六振幅时 609 热迹在中支的全相位斜率

采用原五座 Dirac 塔、自旋 \(0011\)、两档共 168 个周期复标量分量及零标量 VEV，取 \(M_0=2\times10^{16}\,\mathrm{GeV}\) 和 \(\lambda=5\times10^{-8}\)。冻结 146a94c8 的三字符双素数六振幅，要求质量平方差比 \(\rho=1/2500\) 与校准点的有号 \(J\) 精确相等。对所有共同绝对相位、两个角号及闭窗 \(6.718\le10^9|d|\le6.90\)，原指定整周壁及充分邻壁的固定光滑联络都有 \(K_{\rm req}<16.9\) 和 \(\partial_{|d|}H_A>8.81\times10^{-9}\)。减小绝对角便降低势。在该壁条件下，任意编号的精确味命中都无法在这段规范窗产生短线驻点。[六振幅][amplitudes] · [相对相位唯一性][unique] · [原刚度][wall] · [有向证书][certificate]

## 短线力

由固定振幅的 Gram 乘积，质量比严格确定 \(\Re\eta\)，其中 \(\eta=z_3\bar z_2\)。有号 \(J\ne0\) 从两个共轭相位中选定校准相位。这里 \(z_p=e^{i\gamma\log p}\)。热迹仍等权使用 \(p=2,3\)，故 \(|(z_2+z_3)/2|=r=\sqrt{(1+\Re\eta)/2}\)。程序从 146a94c8 发表的校准高度内盒包围 \(\Re\eta\in(0.19823917309451767,0.19823917309451768)\) 和 \(r\in(0.77402815617215039,0.77402815617215040)\)。共同绝对相位在味 Gram 矩阵中可由行重相位消去，在完整热迹里仍改变权重。[校准高度][amplitudes] · [味谱与有号 CP][unique]

令 \(t=|d|\)、\(\sigma=\operatorname{sgn}(d)\)、\(x=2\sin(\pi t)/\lambda\)，并写
\[
r e^{i\psi}=\tfrac12(z_2+z_3)e^{i\pi\sigma(t+1/2)} .
\]
固定编号的两个素数相位时有 \(\psi'=\sigma\pi\)。原 21 源、29 汇、每源 609 标记及每汇 609 份十九态壳给出 \(N=12789\) 与 \(|Y|\le1\)，其中 \(Y\) 是全路由平均复荷。令
\[
L(x,\psi)=N^{-1}\log \mathbb E_0 e^{Nxr\Re(Y e^{i\psi})},
\qquad H_A(d)=F_A(d)-\lambda^2 L(x,\psi).
\]
在 609 正卷积中，荷载 \(j\) 的三项投影指数是 \(jx r\cos(\psi+2\pi k/3)/609\)，重数为 \((7,6,6)\)。以 \(R_\psi(x)=\partial_x L(x,\psi)\) 表示固定方向响应，则
\[
\partial_t H_A=F_A'(t)-tK_{\rm req},\qquad
tK_{\rm req}=2\pi\lambda\cos(\pi t)R_\psi(x)+\lambda^2\sigma\pi\,\partial_\psi L(x,\psi).
\]
第二项的绝对值至多 \(\lambda^2\pi r x\)，由 \(|Y|\le1\) 得出。沿有号短线 \(H'_A(d)=\sigma\partial_t H_A\)。原证书对整周平坦底给出 \(\chi_{\rm flat}=F_{\rm flat}''(0)\in(18.2125926048,18.2125926051)\)。对光滑原联络，使用 \(|F_A''(0)-\chi_{\rm flat}|<10^{-6}\) 的充分邻壁条件及原小角漂移界。由偶性和积分，两种情况均有 \(F_A'(t)/t>18.212591575\)。[原固定相位链式法则][force] · [原 609 与邻壁刚度][wall]

## 连续覆盖

每个固定方向上 \(\partial_x^2L\) 是 \(N\) 倍实投影的倾斜方差，所以在每个绝对角盒上，固定方向响应以 \(x_b=x(t_{\rm right})\) 的前向割线为上界。取 \(h=1/4\)。反射给 \(L(x,-\psi)=L(x,\psi)\)，故只需计算 \([0,\pi]\) 内的等距节点 \(\psi_i=i\pi/12\)。同时，角二阶导数满足 \(\partial_\psi^2 L=N\operatorname{Var}_\xi[xr\partial_\psi\Re(Y e^{i\psi})]-\mathbb E_\xi[xr\Re(Y e^{i\psi})]\ge -rx\)。因此 \(B_x(\psi)=L(x,\psi)+rx\psi^2/2\) 为凸函数。[正卷积与端点控制][code]

在相邻两节点之间取 \(\psi=(1-s)\psi_i+s\psi_{i+1}\)。记 \(C_x(\psi)\) 为 \(B_x\) 在该格的弦。凸函数的左右邻格给两条延伸割线下界，故
\[
0\le C_x(\psi)-B_x(\psi)\le\min(sD_i,(1-s)D_{i+1}),\qquad
D_i=B_x(\psi_{i-1})-2B_x(\psi_i)+B_x(\psi_{i+1}).
\]
两个外侧节点用 \(L\) 的反射得到。右边的最大值是 \(D_iD_{i+1}/(D_i+D_{i+1})\)。对 \(B_{x+h}\) 用弦作上界。两弦相减、扣掉二次项，再除以 \(h\)，得到同相位前向割线的上界。它等于两个端点热迹割线的上界，加上上述最大弦差除以 \(h\)，再加 \(r(\pi/12)^2/8\)。最后用每个角盒的左端 \(t_a\) 除两项力的统一上界即可。Arb 对所有 24 个闭盒输出外向整数界，同时以原对齐的双权卷积交叉核验归一化。两个绝对角盒上的刚度上界分别小于 16.899955429 和 16.840793560。角链式项在刚度中的绝对贡献小于 \(7.75\times10^{-7}\)。[逐盒数字][certificate]

能量极值可以独立处理。对 \(u=\cos3\psi\)，三个 \(c_k=\cos(\psi+2\pi k/3)\) 是 \(4c^3-3c-u\) 的根。对 \(u\) 求 \(\sum_k e^{v c_k}\) 的导数，等于 \(v/4\) 乘 \(e^{vc}\) 的二阶差商。当 \(v>0\) 它严格为正，重根处取连续值。等重和在 \(\psi=0,\pi\) 分别达到最大、最小。原权重是六倍等重和再加 \(e^{v\cos\psi}\)，与这两个极值相容，并在 \([0,\pi]\) 使极值严格唯一。每个正荷载系数继承它们，正卷积因 \(N>0\) 也继承严格次序。斜率用上面的割线证书判定。

## 规范条件与适用范围

原五塔两圈流在整周壁的指定平坦正谱上、以及原证书覆盖的稳定首钟上，对此闭角窗、两个角号和 \(y_t(1\,\mathrm{TeV})\in[0.8573,0.8659]\) 给出逐输入的 \(\Delta_*<10^{-3}\)，最优 \(\mu\) 可随输入在 \(10^{13}\) 至 \(10^{15}\,\mathrm{GeV}\) 内变化。共同能标 \(u=26.65176\) 的已发表严格界覆盖较窄角盒 \(6.899\)–\(6.8995\) 纳周。规范流约束角度和物质阈值，精确味读数约束相对素数相位。上述热力排除在整个较宽闭窗成立，也覆盖其中满足严格规范相等的任何候选。[原全角规范证书][gauge] · [共同能标角盒][wall]

《OMEGA MATH》引用的冻结 RH 给出所有非平凡零点的临界线位置。有限算术输入来自公开校准高度区间与固定振幅的唯一性证书。任意高编号的结论由相位圆上的统一斜率界推出，无需给其它高度逐枚编号。热迹、等权、六振幅、固定联络和场表均属于模型输入。精确相对相位在其它实际零点是否重复、一般光滑联络的实际刚度、其它角支的真空，以及同一个作用能否推出味和规范耦合并满足质子寿命约束，仍各需独立证据。[OMEGA MATH][omega] · [冻结 RH][rh] · [统一问题研究图谱](../README.md#统一问题研究图谱)

在复算目录以 Python 3.12 和 python-flint 0.9.0 运行。程序复算原物质刚度。标准输出为有向 JSON。

    python3 -B ch39-frozen-prime-609-middle-slope.py

[code]: ch39-frozen-prime-609-middle-slope.py
[certificate]: ch39-frozen-prime-609-middle-slope.json
[amplitudes]: https://github.com/the-omega-institute/trureturing-experiments/blob/146a94c865c4976f48228af7f29e95b347d55c03/experiments/ch39-omega-research/replay/ch39-independent-prime-clock-ckm.md
[unique]: https://github.com/the-omega-institute/trureturing-experiments/blob/7ef93fa36cbb5316d4ee5e39c6146128472933aa/experiments/ch39-omega-research/replay/ch39-frozen-prime-amplitude-holdouts.md
[force]: ch39-actual-phase-609-stiffness.md
[wall]: ch39-finite-routed-wilson-trace.md
[gauge]: https://github.com/the-omega-institute/trureturing-experiments/blob/aa1a44a261a03d7a1f4bc69c641b98c858a51489/experiments/ch39-omega-research/replay/ch39-c5-wall-angle-all-scale.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
