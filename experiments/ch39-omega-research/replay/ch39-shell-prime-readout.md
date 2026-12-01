# 同一组三自旋子在三个弧长标定下的素数侧预测

以三只自旋子自同一中心沿独立各向同性方向走精确弧长 $r$ 的乘积律为参考，取同一球壳上密度为 $1\pm cF/L_r$ 的两种正制备。记 $B$ 为同组三边实内积之积，$\Delta$ 为两种制备的 $B$ 均值差。用固定的 $0<c<1$ 调整两种制备的三体相关强度。所有成对边缘在两种制备中都相同。令 $s=\sin^2r$，由该制备的精确方差与上确界，
$$
\frac{\Delta}{2c}=g(s)=\frac{s^2[(1-s)^2+7s^2/225]}{9-8s}.
$$
已知每条边原 Ω 比较概率时，三边有符号均值的积就是 $B$。给定同一试次的实际三元组，若三边比较位条件独立且正号概率为 $(1+q_i\cdot q_j)/2$，则其 $\pm1$ 编码之积的条件期望等于 $B$。[球帽、定长壳层与精确响应](ch39-shrinking-spinor-caps.md) · [Ω 四元数比较](https://github.com/the-omega-institute/trureturing/blob/b0a5b1f1/D5/S3/Quantum/AURICOmega/QuaternionComparisonModel.lean#L71)

**弧长与 ξ 钟的具体对应。** 给定正零点序号 $n$，在尺度 $a>0$ 选取弧长 $r_n=\arctan(a/\gamma_n)$。于是 $s=a^2/(\gamma_n^2+a^2)$，正好是该序号在标准 ξ 钟有理读数中的亏量。这里显式选择弧长标定，并将同一半径和同一 $c$ 用于两种制备。按重数取 $S_2=\sum_{n\ge1}\gamma_n^{-2}$ 和谱权 $w_n=(S_2\gamma_n^2)^{-1}$。在 RH 下，中心化 ξ 乘积给出
$$
R(z)=\sum_n\frac1{\gamma_n^2+z}
=\frac{\xi'(1/2+\sqrt z)}{2\sqrt z\,\xi(1/2+\sqrt z)},\qquad R(0)=S_2 .
$$
这一关系用到全部谱的归一。单个零点的虚部仍由有序零点列定义。[RH 原声明](https://github.com/the-omega-institute/trureturing/blob/e38bec90e0cbaa89370ee5f6cd7dfa7c7a6dbf86/D5/S3/Zeros/GRH.lean#L18) · [ξ 钟的有理函数](ch39-six-of-seven-arrival-times.py)

写 $z=a^2,\ x=\gamma_n^2$。每个序号对 $S_2\Delta_a/(2c)$ 的贡献为 $z^2(x^2+7z^2/225)/[x(x+z)^3(9x+z)]$。分式分解给出
$$
\frac{S_2\Delta_a}{2c}=\frac7{225} S_2+N(z),\qquad
N(z)=\frac{443}{14400}R(z)-\frac{43}{1800}zR'(z)
+\frac{29}{450}z^2R''(z)-\frac{99}{1600}R(z/9).
$$
各项及导数级数在 $z>0$ 绝对收敛。程序通过有理多项式通分核对全部系数。三个尺度各自按同一谱权抽样、采用同一强度 $c$ 和各尺度指定的弧长。每个尺度给出两制备的总体均值差，对三项均值差再作差并取比，共同强度和全谱归一同时消去。

**从素数幂计算一个比值。** 在 $a>3/2$ 时，$R(z)$ 和 $R(z/9)$ 涉及的 $\sigma=1/2+a,\ 1/2+a/3$ 都超过一。由
$$
\frac{\xi'}{\xi}(\sigma)=\frac1\sigma+\frac1{\sigma-1}-\tfrac12\log\pi
+\tfrac12\psi(\sigma/2)-\sum_{p,k\ge1}\frac{\log p}{p^{k\sigma}}
$$
以及两次微分，可在使用素数幂和显式 Gamma 因子的情况下计算 $N$。三标定取 $a=6,9,12$，最小实部为 $5/2$。枚举 $p^k\le50{,}000$，每个阶数 $j=0,1,2$ 的对数导数 Taylor 系数余项绝对值由 $\int_{50{,}000}^\infty (\log t)^{j+1}t^{-\sigma}\,dt/j!$ 控制。积分被积函数在该区间递减，且 $\Lambda(n)\le\log n$。如此只用有限素数数据、实 Gamma 项和这个尾界即有
$$
1.227 < \frac{\Delta_{12}-\Delta_9}{\Delta_9-\Delta_6}<1.229 .
$$
用 Arb 直接计算 ξ 在相应点的导数，同一比值在 $[1.227798413688,1.227798413690]$ 中。直接由 ξ 得到的三个绝对响应 $\Delta_a/c$ 约为 $0.001124365,0.003510541,0.006440283$。以同一 ξ 中心归一计算最初 300 枚零点的部分和，并用余谱质量作正尾界，三个 ξ 结果均落在对应区间内。素数幂比值的公式只用实 Gamma 因子、有限素数幂和尾界。该预测依赖所述定长制备、跨尺度共用强度以及弧长标定。从同一作用量确定这些制备条件仍待解决。[素数幂、ξ 导数及有序零点的三种复算](ch39-shell-prime-readout.py)
