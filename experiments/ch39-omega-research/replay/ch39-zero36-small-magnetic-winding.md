# 第 36 枚实际零点的最小磁端双净三绕数

规范端固定第 36 枚正零点的十二座目标塔和第 35 枚的一座参考塔，九味轻汤川反馈取原模型的全强度。只在磁端把第 36 枚的原双钟 $\theta$ 换成 $x=h\theta\pmod 1$。在原 $13^4$ 周期格、闭合五链、单位颜色链及 Wilson 质量 $139/40$ 下，双净三的最小绝对绕数为 **75**。独立复算对五个较小绕数用原净零闭格，对余下 69 个逐点用 Arb 合同检查，两类合计排除全部 74 个较小正绕数。四个倍角的完整 Wilson 核均可逆，并有
$$
(F(x),F(2x),F(3x),F(4x))=(3,3,0,1).
$$
这里 $F=-\operatorname{Tr}(\operatorname{sgn}H)/2$。$d^c,u^c$ 各色的净指数均为 $+3$，计入三色后各为 $+9$。$e^c$ 的净指数为零。固定模型 $h=1$ 的首角净指数为零，因而与双净三不相容。磁端绕数是额外输入，原四问仍开放。 [完整磁核和反号等谱](ch39-fifth-root-index-torus.md) · [五表示的整数线幂](ch39-color-preserving-singlet-dilation.md#七条有号线幂的分类)

## 零点编号与规范根

从编号 $n\in\{35,36\}$ 出发，用 Arb 计算临界线零点球。用分母 $2^{24}$ 的相邻有理切口严格夹住整个高度球。两侧全临界带累计零点数分别为 $(34,35)$ 和 $(35,36)$，故各球包含所需按解析重数排序的简单零点。双钟用整周为单位，
$$
\theta_n=\frac{\gamma_n}{2\pi}(\alpha_{724}-\alpha_{244},\alpha_{804}-\alpha_{244})\pmod1,
\qquad
\alpha_d=\arccos(1-d/1734).
$$
第 36 枚的两钟约为 $(0.4981517235890527,0.5111668831297962)$。

复算直接运行公开提交 `fcb5c88f840f89138ca3ed7ab9a12858fc331fbd` 的原闭盒证书。它包住目标角 $[130586,130589]\times[133998,134001]$ 除以 $262144$，以及参考角 $[22133,22136]\times[21566,21569]$ 除以 $65536$。新脚本用上面两个带端点计数的实际角球核验严格内含。规范闭盒为 $w\in[-0.435,-0.427]$、$L\in[28.51,28.76]$，其中 $Q=1000e^L\,\mathrm{GeV}$。反馈强度 $t$ 在整个 $[0,1]$ 上有严格 Brouwer 内含，因此包括 $t=1$ 的全反馈根存在性。原证书给出至少一根，尺度包在 $[2582490812121088,2864032575782912]\,\mathrm{GeV}$。 [固定版规范闭盒](https://github.com/the-omega-institute/trureturing-experiments/blob/fcb5c88f840f89138ca3ed7ab9a12858fc331fbd/experiments/ch39-omega-research/replay/ch39-all-strength-gauge-root-neighborhood.md)

## 磁端快筛和证书

先在 $1\le h\le4096$ 上查已知六个有理双净三中心及其反号的 $1/128$ 周邻域，用公开磁核的浮点谱提名。局部搜索首个提名 $h=344$。再从 1 朝该上界按整数顺序快筛，对已证净零闭格直接检验包含，其余检查首角及必要的二倍角，首次提名 $h=75$。 [公开双净三局部中心](ch39-simultaneous-three-singlets-torus.md#双净三的开盒和连通分量) · [公开磁核](ch39-free-torus-magnetic-cover.md)

复用 425 条改边与 259 个改边站。自由核的全部 $13^4$ 个 Fourier 纤维通过平方隙 $1/100$ 的检查。对 1036 阶 Schur 块，Neumann 残差给出近似逆误差 $\|X-G^{-1}\|_2<10^{-9}$。自由 Schur 负正惯性为 $(518,518)$。逐个用整个 $kh\theta_{36}$ 的角球构造矩阵，Arb 严格检验其在两组试探列上的带隙合同矩阵行对角占优。惯性给出 $F=n_--518$。Schur 隙严格大于 $b$ 时，Woodbury 恒等式给出完整 Wilson 核的严格下界 $[10+100(20+400/b)]^{-1}$。 [逐号严格 Arb 合同](ch39-free-reference-candidate-magnetic-index.md) · [自由核与全核谱隙](ch39-free-torus-magnetic-cover.md#完整核schur-块与闭盒证书)

| 倍角 $k$ | Schur 负正惯性 | $F(kx)$ | Schur 隙严格下界 | Wilson 隙严格下界 |
| ---: | ---: | ---: | ---: | ---: |
| 1 | $(521,515)$ | 3 | $900000000/10^{12}$ | $22498/10^{12}$ |
| 2 | $(521,515)$ | 3 | $90000000/10^{12}$ | $2249/10^{12}$ |
| 3 | $(518,518)$ | 0 | $90000000000/10^{12}$ | $2239870/10^{12}$ |
| 4 | $(519,517)$ | 1 | $900000000/10^{12}$ | $22498/10^{12}$ |

对每个 $1\le h<75$，复算为 $k=1,2$ 中至少一个倍角认证 $F(kh\theta_{36})\ne3$。其中 5 个绕数用整个 Arb 角球严格落入旧净零有理闭格来排除。$h=1$ 用的是闭格 $[255,256]\times[261,262]$ 除以 $512$。其余 69 个绕数在近邻 $2^{-44}$ 格点上复用公开的 binary64 矩阵残差界。设 $V$ 为试探基，$\Lambda$ 为浮点对角阵，并以 $g,e$ 分别界定 $\|V^*V-I\|_2$ 与 $\|V^*S V-\Lambda\|_2$。由于 $g<1$，正隙证书可从合同传回 $S$。若 $\min|\Lambda|>e$，中心 Schur 隙至少为 $(\min|\Lambda|-e)/(1+g)$。再减去整个角邻域的行和扰动界，所得正余量认证实际角。最小的残差法 Schur 隙下界出现在 $h=19,k=1$，为 $461777897/10^{12}$。此法继承公开的 binary64 点积误差前提。$h=0$ 对应自由核且 $F=0$，负绕数由同时反号的精确等谱覆盖。 [binary64 残差界](ch39-newton-remainder-magnetic.md#闭盒证书) · [磁反号等谱](ch39-fifth-root-index-torus.md)

## 复算

使用 Python 3.12.13、NumPy 2.5.4、python-flint 0.9.0、FLINT 3.6.0。规范计算与零点球使用 160 位 Arb，磁合同使用 128 位 Arb，FLINT 与 BLAS 各用一线程。把固定公开 ZIP 解压到单独目录，命令的目录参数指向其中的 Python 源文件。ZIP 的 SHA-256 为 `bc81c0461c3bad973c74eae5bde38d47f84661ab303e3c25e56c17f0b36d5eb1`。 [固定公开 ZIP](https://github.com/the-omega-institute/trureturing-experiments/blob/fcb5c88f840f89138ca3ed7ab9a12858fc331fbd/experiments/ch39-omega-research/ch39-omega-math-replay.zip) · [单号复算程序](ch39-zero36-small-magnetic-winding.py)

~~~sh
python3 -B ch39-zero36-small-magnetic-winding.py /path/to/fcb5c88f > certificate.jsonl
~~~

默认复算退出 0。单线程实测规范闭盒 1.910 秒，含规范闭盒、磁核准备、快筛和四项 Arb 合同共 105.747 秒，完成全部排除共 163.127 秒。输出含原规范证书、四条倍角证书及 74 条排除证书。高度及角球中的 `[m,e]` 表示精确的 $m2^e$。隙的整数单位为 $10^{-12}$，耗时字段以秒计。原规范证书标准输出（含末尾换行）的 SHA-256 为 `222381089dcd4dc2271201d90383e579e7af8c6abe0d889cb6a21e4d97c5e2cc`。可用 `--arb-prefix` 选择对闭格外的较小绕数逐点做 Arb 合同。默认复算采用残差法。另在固定公开 ZIP 内执行下列区间版本，退出码为 0。它得到 4 条见证合同、69 条较小绕数的 Arb 合同及 5 条净零闭格记录；这 78 条记录按输出顺序组成数组，以排序键、紧凑 UTF-8 JSON 序列化，SHA-256 为 `2f2b5b1755e4a4c702865272cb465462f0d4d4c3fdbfd0df3fc88c3080320b4d`。

~~~sh
python3 -B ch39-zero36-small-magnetic-winding.py /path/to/fcb5c88f --arb-prefix > arb-prefix.jsonl
~~~
