# 接地球壳的三份有限自由 overlap 算子

修正后的实际黎曼零点读数给出三个目标能带。各带的坐标三循环固定线给出秩三有理投影。把该投影接入指定的自由 Wilson 核，在任何有限四维周期超立方格上，核的平方奇异值下界恰为 \(1\)。零动量恰有三份无质量 Dirac 模。施加左手 Weyl 约束后各留两复维。证据等级为有限零点的外向区间证书、模型内书面证明及 \(L=4\) 的完整整数与有理复算。

## 从 36 窗到有理投影

令 \(B\) 为十九点贝伦德球壳去掉极点 \((17,17,17)\) 的接地拉普拉斯。每点度数按去点前的图计算，故 \(B\) 是 \(18\times18\) 的实对称整数矩阵。用九个能级之间的 36 个正对数比值窗，取宽度参数 \(a=2^{-17}\) 和频域半宽 \(4a\)。在 \(T=2^{23}\) 以内，按重数计共有 \(17\,495\,678\) 枚正零点。用显式公式的极点与伽马项修正该有限零点和，逐窗判断修正读数的绝对值是否严格大于 \(1\)。33 窗的整个外向区间在 \([-1,1]\) 内。其余三窗的下界均大于 \(29512.25\)，对应 \(11/1,17/1,19/1\)。复算通过显式公式和尾界围住 \(S_T\)，并对高度 \(4096\) 内的 3573 枚零点另作直接求和。筛选使用窗和统一阈值，随后才读出目标能级。[公开 36 窗推导](https://github.com/the-omega-institute/trureturing-experiments/blob/0f66ffb57accee8b1a209ce261d3259de86f0de1/experiments/ch39-omega-research/replay/ch39-grounded-shell-prime-transitions.md)

取 \(U=E_{11}\oplus E_{17}\oplus E_{19}\)，每个 \(E_j=\ker(B-jI)\) 三维。记 \(f(t)\) 为 \(B\) 的特征多项式的无重因子部分。对 \(j\in\{11,17,19\}\) 设 \(f_j(t)=f(t)/(t-j)\)，则 \(Q_j=f_j(B)/f_j(j)\) 是到 \(E_j\) 的有理正交投影。设 \(R e_{(x,y,z)}=e_{(y,z,x)}\)。图连边、度数和接地极点均由 \(R\) 保持，所以 \(B\) 与 \(R\) 对易。在各目标带上，\((I,R,R^2)\) 的迹为 \((3,0,0)\)，故平均投影在每带的秩为 \(1\)。因此
\[
P_U=\sum_{j\in\{11,17,19\}}Q_j,\qquad
P=\frac{I+R+R^2}{3}\,P_U,\qquad
P^2=P=P^\dagger,\qquad \operatorname{rank}P=3 .
\]
证书给出三条固定线的整数生成向量 \(u_{11},u_{17},u_{19}\)，其平方范数为 \(6,6,90\)。由此还可直接重建 \(P=\sum_j u_j u_j^{\mathsf T}/\|u_j\|^2\)。[公开整数特征标计算](https://github.com/the-omega-institute/trureturing-experiments/blob/22dfb2e3a1553b338723d3cb5733745eda4dd248/experiments/ch39-omega-research/replay/ch39-grounded-triplet-cp.py)

## 有限作用和谱隙

指定四维欧氏周期格 \(\Lambda_L=(\mathbb Z/L\mathbb Z)^4\)，格距为单位长度。每站的复空间为 \(\mathbb C^4\otimes\mathbb C^{18}\)。第一因子承载欧氏 Dirac 自旋表示，第二因子是接地壳。取厄米 Clifford 矩阵 \(\{\gamma_\mu,\gamma_\nu\}=2\delta_{\mu\nu}I\)，\(\gamma_5=\gamma_1\gamma_2\gamma_3\gamma_4\)。复算取 \(\gamma_j=\sigma_1\otimes\sigma_j\)（\(j=1,2,3\)）和 \(\gamma_4=\sigma_2\otimes I_2\)。平移 \(T_\mu\) 沿格的第 \(\mu\) 向移动一站，所有规范链为单位。Wilson 系数 \(r=1\)，壳质量算子取 \(M=2P-I\)，在 \(P\) 和 \(I-P\) 上分别为 \(+1\) 和 \(-1\)。定义
\[
 A=\sum_{\mu=1}^4\left[\gamma_\mu\frac{T_\mu-T_\mu^{-1}}2+
                 I-\frac{T_\mu+T_\mu^{-1}}2\right]-M,\qquad
 D=I+A(A^\dagger A)^{-1/2}.
\]
各项隐含作用在其余因子上的恒等算子。自由费米子二次作用为 \(\sum_{x,y}\bar\psi(x)D(x,y)\psi(y)\)。周期格、自由表示、Wilson 系数、质量符号与固定线相接的方式都是构造的输入。

在 \(p_\mu=2\pi n_\mu/L\) 处，令 \(s_\mu=\sin p_\mu\)、\(x_\mu=1-\cos p_\mu\)、\(W=\sum_\mu x_\mu\)。质量 \(m=\pm1\) 的块为 \(A_m(p)=(W-m)I+i\sum_\mu\gamma_\mu s_\mu\)。Clifford 关系和 \(s_\mu^2=2x_\mu-x_\mu^2\) 给出
\[
\begin{aligned}
 A_m^\dagger A_m &= g_m I,\qquad g_m=(W-m)^2+\sum_\mu s_\mu^2,\\
 g_+ &= 1+2\sum_{\mu<\nu}x_\mu x_\nu,\\
 g_- &= 1+4W+2\sum_{\mu<\nu}x_\mu x_\nu .
\end{aligned}
\]
每个 \(x_\mu\in[0,2]\)，所以 \(1\le g_+\le49\)、\(1\le g_-\le81\)。两部门都在 \(p=0\) 取到下界。若 \(L\) 为偶数，两部门都在 \(p=(\pi,\pi,\pi,\pi)\) 取到各自上界。这一谱隙与体积无关。

整个有限算子可用代数数运算构造。位置空间的 \(A\) 有高斯有理系数。离散 Fourier 变换只用 \(L\) 次单位根和有理系数。动量块的正根 \(\sqrt{g_m(p)}\) 只需有限多个代数扩张。转回位置空间亦为有限和。\(L=4\) 时正弦和余弦均为 \(0,\pm1\)，复算用整数矩阵验证关系，谱以平方根的精确数据表示。

## 角点、非角点和 Weyl 积分

设 \(V=A(A^\dagger A)^{-1/2}\)。在每个动量质量块上
\[
 D_m^\dagger D_m=2\left(1+\frac{W-m}{\sqrt{g_m}}\right)I .
\]
只有 \(\sum_\mu s_\mu^2=0\) 且 \(W-m<0\) 才有零模。在每个连续布里渊区角点，若有 \(k\) 个 \(\pi\) 分量，则 \(W=2k\)。\(k=0\) 时 \(D_+=0\)、\(D_-=2I\)。\(k=1,2,3,4\) 时两部门皆为 \(2I\)，依次排除 \(4,6,4,1\) 个角点的轻物种。偶数 \(L\) 取遍所有 16 个角点，奇数 \(L\) 的离散动量只含原点这一角点。其余动量均严格可逆。连续动量符号在原点满足 \(D_+(p)=i\sum_\mu\gamma_\mu p_\mu+O(|p|^2)\)。三条壳线因此给出三个同处原点的简单无质量 Dirac 锥，有限格核的复维数为 \(12\)。

\(L=4\) 的整数证书覆盖两个质量部门的全部 256 个动量，包含 240 个非角点。例如 \(p=(\pi/2,0,0,0)\) 时 \(D_+=I+i\gamma_1\)，\(D_-=I+(2I+i\gamma_1)/\sqrt5\)。完整的 \((W-m,g_m)\) 频数给出所有 \(D^\dagger D\) 谱值及重数。[精确动量证书](ch39-grounded-free-overlap.json)

由 \(V^\dagger V=I\) 及 \(\gamma_5V\gamma_5=V^\dagger\)，可得 \(\gamma_5D+D\gamma_5=D\gamma_5D\)。令
\[
 \widehat\gamma_5=\gamma_5(I-D)=-\gamma_5V,\qquad
 \widehat P_-=(I-\widehat\gamma_5)/2,\qquad P_+=(I+\gamma_5)/2 .
\]
\(\widehat\gamma_5\) 是厄米对合，且 \(D\widehat P_-=P_+D\)。在独立的 Grassmann 变量上施加 \(\psi=\widehat P_-\psi\)、\(\bar\psi=\bar\psi P_+\)，得到约束后的 Weyl 二次型。每个动量每条壳线的两侧空间各有两复维。在质量正部门的原点，\(\widehat\gamma_5=\gamma_5\)，故三个轻模共留下六复维左手零模。无约束作用同时含右手零模，\(\tfrac12\operatorname{Tr}(\gamma_5+\widehat\gamma_5)=0\)。无插入的自由周期 Grassmann 积分受零模影响，完整和约束后的行列式都为零。去零或饱和零模后，约束行列式还须指定两侧基底和测度相位。规范场随背景变化时，这些相位须由相容的测度构造控制。[格上手征对称](https://arxiv.org/abs/hep-lat/9802011) · [手征规范测度的一个构造](https://arxiv.org/abs/hep-lat/9811032)

## 局域性与原四问

\(A\) 的时空步距不超过 \(1\)，壳投影在每站内部作用。设 \(G=A^\dagger A\)。\(I-G/81\) 的步距不超过 \(2\)，范数至多 \(80/81\)。二项式级数给出
\[
 D=I+\frac A9\sum_{n\ge0}\frac{\binom{2n}{n}}{4^n}(I-G/81)^n .
\]
用周期格最短曼哈顿步距 \(d\) 度量，非对角项从 \(n\ge\max(0,\lceil(d-1)/2\rceil)\) 才可能有贡献。结合 \(\|A\|\le9\) 和级数系数至多为 \(1\)，得到与 \(L\) 无关的指数上界 \(81(80/81)^{\max(0,\lceil(d-1)/2\rceil)}\)。此界控制时空距离，接地壳内部使用整个有限投影。

这是原第二问的自由构造。三份轻模的计数在指定质量及投影下成立。即使保留相同的自由格、壳和 \(C_3\) 对称，取 \(M=I\) 也会给出十八份轻模。因此第二问仍需从原主联络推导动力格、规范链、表示与质量符号，构造规范协变 Weyl 测度，并用四维拓扑指标或接收窗上同调唯一强制三代。自由零指数只对应这里的平直背景。第一问的规范与希格斯匹配、第三问的味层级和重子选择律、第四问的时空与引力尺度仍需从共同作用推出。[原四问研究图谱](../README.md#统一问题研究图谱)

## 复算

用 Python 3.12 和 `python-flint==0.9.0`，在 `replay/` 或公开 ZIP 解压目录中运行。脚本先核对两个上游复算程序的 SHA-256，再执行两个证书。输出 JSON 中的修正窗端点乘以 \(10^{-12}\)。

~~~sh
python3 -B ch39-grounded-free-overlap.py | diff - ch39-grounded-free-overlap.json
~~~

[复算程序](ch39-grounded-free-overlap.py) · [JSON 证书](ch39-grounded-free-overlap.json)
