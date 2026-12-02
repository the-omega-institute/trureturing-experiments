# 居中 Poisson 制备下的原规范选角命中率

在《OMEGA UNIFICATION》第 3 章的零中心、宽度 \(a=1/2\) 制备下，折叠正负零点并按重数抽取正编号。对原差钟的两支闭窄角窗，单次命中概率严格小于 \(1.449967033424\times10^{-7}\)。对 \(29/21\) 窄窗另加两个实际素数相位门，单次命中概率严格小于 \(1.617614666\times10^{-8}\)。投影测量后每次重新独立制备时，平均首次命中次数的严格下界分别为 \(6{,}896{,}708.52\) 和 \(61819419.74\)。[书中制备][preparation] · [复算程序][replay] · [逐盒与逐格证书][certificate]

| 正编号上的验收条件 | 完全排除的高度 \((0,H]\) | 该高度内计重数 | 单次命中概率上界 | 平均首次命中次数下界 |
| --- | ---: | ---: | ---: | ---: |
| \(29/21\) 与 \(29/15\) 原窄角窗的并集 | \(10^9\) | 2,846,548,032 | \(1.449967033424\times10^{-7}\) | \(6{,}896{,}708.52\) |
| \(29/21\) 原窄角窗，且 \(p=2,3\) 各距最优相位至多 \(0.001\) 周 | \(10^{10}\) | 32,130,158,315 | \(1.617614666\times10^{-8}\) | \(61819419.74\) |

## 全谱制备和测量

《OMEGA MATH》引用的冻结经典 RH 声明 \(\texttt{riemannHypothesis}\) 把每个非平凡零点放在 \(\Re s=1/2\)。将 \(\gamma_n>0\) 按高度和解析重数编号。正、负两份 \(\pm\gamma_n\) 在书的制备中各有相同质量，折叠得到

\[
D=\frac{\xi'(1)}{\xi(1)}
=1+\frac{\gamma_{\mathrm E}}2-\frac{\log(4\pi)}2,\qquad
w_n=\frac{1}{D(1/4+\gamma_n^2)},\qquad \sum_{n\ge1}w_n=1 .
\]

这里 \(D\) 来自书的全谱配对归一式，代入 \(\zeta\) 在 \(1\) 的 Laurent 展开和 \(\psi(1/2)=-\gamma_{\mathrm E}-2\log 2\)。取验收集 \(A\) 的编号对角投影 \(\Pi_A=\sum_{n\in A}|n\rangle\langle n|\)。制备的编号对角元为 \(w_n\)，所以命中概率是 \(p_A=\sum_{n\in A}w_n\)。独立重复制备并测量时，\(\Pr(T_A>m)=(1-p_A)^m\) 且 \(\mathbb E T_A=1/p_A\)；\(p_A=0\) 时永不命中。两条均值下界各自用未舍入的区间上界取倒数并向下取整。第二行仅用表内已向上舍入的概率上界取倒数，会得到约 \(61819419.7307\)。[《OMEGA MATH》第十五章][omega] · [冻结 RH][rh] · [配对归一化][prior]

已公开的双钟与有限素数的乘积 Haar 等分布保证，两个验收集各自包含非空开集，因而都有实际正编号且每个这样的编号质量 \(w_n>0\)。这一论证也覆盖任何仍使联合验收域含非空开集的额外固定首钟窗口。Haar 给出计重自然密度和正质量存在性，实际的制备质量由逐编号权重决定。[双钟与有限素数等分布][haar]

## 有限高度证书

原差钟是 \(d=k-v\gamma\) 的近零代表，\(v=\delta/(2\pi)\)，\(\delta=\theta_{804}-\theta_{724}>0\)，\(\theta_j=\arccos(1-j/1734)\)。两支原选角闭盒是 \(10^9|d|\in[6.790266,6.790273]\) 与 \(10^9|d|\in[2.281899,2.281901]\)。并集由高度 \(10^8\) 的已公开前缀和 32 段扩展拼接，共排除 \(35{,}444{,}830\) 个非空闭高度窗直到 \(10^9\)，无素数门或首钟预筛。[固定并集前缀][prefix]

对第一支定义 \([d_-,d_+]=[6.790266,6.790273]\times10^{-9}\)、\(d_c=(d_-+d_+)/2\) 及 \(r=(d_+-d_-)/2\)。原未旋转素数 \(p\) 的实际相位到连续最优位置的短弧距为

\[
e_p(k,d)=\operatorname{dist}\left(a_pk+(1/2-a_p)d+\frac{\operatorname{sgn}(d)}4,\ \mathbb Z\right),
\qquad a_p=\frac{\log p}{\delta}.
\]

本门是 \(e_2,e_3\le 1/1000\) 周，即各至多 \(2\pi/1000\) 弧度。旧提交 \(f9d1dd98\) 所排的 \(1/1000\) 弧度门只覆盖本门的一部分。独立程序遍历 \(0\le k\le 88612071\) 和两种符号，使用 \(Q=2^{64}\) 上最近整数约化的频率与偏移。[原相位公式及旧门][old]

| 固定点字（模 \(Q\)） | \(p=2\) | \(p=3\) |
| --- | ---: | ---: |
| \(a_p\) | 8292231139764152343 | 13503509410115257984 |
| \(\operatorname{sgn}(d)=-1\) 的偏移 | 13835059552059829974 | 13835060464254359476 |
| \(\operatorname{sgn}(d)=+1\) 的偏移 | 4611684521649721642 | 4611683609455192140 |

对每个 \(p\)，取最近字的舍入误差以 \(Q^{-1}\) 为单位至多半格。因此真实相位与中心固定点相位的短弧偏差至多 \(|1/2-a_p|r+(k+1)/(2Q)\)。240 位 Arb 给出统一上界 \(2.469147117763\times10^{-12}\) 周，严格小于 \(2.48\times10^{-12}\) 周。整数阈值 \(18446744119457477\) 除以 \(Q\) 覆盖 \(1/1000\) 周加这一误差。两项固定点循环距离都至多此阈值，才保留对应符号的完整高度盒。真实双门命中必在这些盒中。

重放得负支 351 盒、正支 356 盒。把 \((k,\mathrm{sgn})\) 按整数二元组升序写成 ASCII \(\texttt{k sign}\) 加 LF，SHA-256 为 `80f51426fb6bcbc841ea651360344cc3bff2c23b824b0d3af50e908968068920`。逐盒将完整闭高度逆像输入 \(\operatorname{acb}\zeta(1/2+i\gamma)\)。707 盒的最小向下舍入模界为 \(0.000222636212>0.00022263\)。冻结 RH 将临界线上的非零证书用于全部非平凡零点，故门内在 \(H=10^{10}\) 前没有命中，含端点和重数。[逐盒证书][certificate] · [复算程序][replay] · [冻结 RH][rh]

## 用精确零点计数包住尾质量

记 \(N(t)=\#\{n:0<\gamma_n\le t\}\)，\(W(H)=\sum_{\gamma_n>H}(1/4+\gamma_n^2)^{-1}\)。已排掉高度至 \(H\) 的验收事件满足 \(p_A\le W(H)/D\)。对 \(j=0,\ldots,6\)，将 \([2^jH,2^{j+1}H]\) 各等分 16 格。对每个计数格 \((l,r]\) 有

\[
\sum_{l<\gamma_n\le r}\frac{1}{1/4+\gamma_n^2}
\le \frac{N(r)-N(l)}{1/4+l^2}.
\]

128 位 Arb 计算每组 113 个整高端点的精确计重数，并向外累加 112 个格上界。取 \(K=128H\) 和 \(s=K+\tfrac12\)。冻结 RH 与 \(\xi\) 的配对对数导数给出

\[
\frac1K\frac{\xi'(s)}{\xi(s)}=\sum_{n\ge1}\frac{2}{K^2+\gamma_n^2}.
\]

用实轴 \(s>1\) 上的 \(\zeta'(s)/\zeta(s)<0\) 和 \(\psi(s/2)<\log(s/2)\) 上界右侧。每项 \(\gamma_n>K\) 满足 \((1/4+\gamma_n^2)^{-1}<2/(K^2+\gamma_n^2)\)。每项 \(\gamma_n\le K\) 在右侧贡献至少 \(1/K^2\)。因此

\[
W(K)<\frac{1/s+1/(s-1)+\tfrac12\log(s/(2\pi))}{K}
       -\frac{N(K)}{K^2}.
\]

格和上界加这一余项再除以 \(D\)，给出表中的严格单次概率上界。在 \(H=10^9\) 时，归一尾质量的计算上界向上取整为 \(14499670334237/10^{20}\)，仍低于 \(1.449967033424\times10^{-7}\)。同一个 Arb 上界的倒数向下取整为 \(689670852473/10^5\)，高于 \(6{,}896{,}708.52\)。证书保留全部端点的计数、未归一格和与解析余项的向上舍入值、归一上界和倒数向下舍入值。[FLINT 计数接口][count] · [逐格证书][certificate]

## 适用范围与复算

两支选角沿用原十九点贝伦德壳、\(C_3=(7,6,6)\)、自旋 \(0011\)、原五塔两档 168 个周期复标量和 \(m/M_0=5\times10^{-8}\)。原规范容差来自指定整周平坦首钟壁或满足原条件的邻近固定稳定首钟。数值上界适用于这两支窄角及其进一步的验收限制。改变规范角窗、Poisson 中心或宽度、投影门或制备抽样规则时，概率须按相应定义求取。尾质量控制的是指定制备的命中上界。统一问题仍需同一作用选定温比、首钟与角，并控制跨联络能量、阈值及真空稳定性。[原物理输入][model] · [统一问题研究图谱][map]

在公开复算目录或 ZIP 解包根目录，使用 Python 3.12、python-flint 0.9.0 与 NumPy 2.5.4。程序单线程，默认完整重算两个证书部分并把 JSON 写到标准输出。需要分别核算时可选 `--part fixed-point` 或 `--part probability`。并集原闭盒排除另用固定前缀链接所列命令重放。[复算包][zip]

~~~sh
python3 -B ch39-centered-poisson-gauge-windows.py --compare ch39-centered-poisson-gauge-windows.json
~~~

[preparation]: https://github.com/the-omega-institute/trureturing-books/blob/bd829f0fc2c73792b60f1e47fcbbf298a71da371/books/omega-unification/en/ch03-s04-poisson-preparations-and-clock-readouts.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/23358dcfdaaf2c194b0f816c26833ccb9ee542e5/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
[prior]: ch39-c3-poisson-map.md
[prefix]: ch39-two-gauge-angle-zero-billion.md
[old]: https://github.com/the-omega-institute/trureturing-experiments/blob/f9d1dd981826ee214eb00f69e1d2ef15e3eeb103/experiments/ch39-omega-research/replay/ch39-two-prime-height-fixed-point.md
[haar]: ch39-two-clocks-prime-phases.md
[model]: ch39-berend-c3-minimum-count-temperature.md
[count]: https://python-flint.readthedocs.io/en/latest/arb.html#flint.arb.zeta_nzeros
[replay]: ch39-centered-poisson-gauge-windows.py
[certificate]: ch39-centered-poisson-gauge-windows.json
[map]: ../README.md#统一问题研究图谱
[zip]: ../ch39-omega-math-replay.zip
