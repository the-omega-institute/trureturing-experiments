# 四枚实际零点共用的正余弦混合恰需 5,216,790 阶

令 \(d\) 为原双钟的有号周差，\(t=2\pi d\)。在原十九站六面味模型中，取 \(A\) 为两钟均置为 \(1\) 时的六面余弦，约为 \(0.998810426891861861\)。固定原参考编号 \(11661\) 标定的 Yukawa 矩阵，令 \(U=|V_{ub}|^2\)，\(J\) 为原取向下的有号 Jarlskog 不变量。两项参考值 \(U_*,J_*\) 均为正。对四枚实际零点共用
\[
p(t)=\sum_{k=0}^N w_k\cos(kt),\qquad w_k\ge 0,\qquad \sum_{k=0}^N w_k=1,\qquad c=A\,p(t).
\]
要在四点同时实现 \(\lvert U/U_*-1\rvert\le 10^{-3}\) 和 \(\lvert J/J_*-1\rvert\le 10^{-3}\)，最低次数为 \(5\,216\,790\)。以下下界只使用两端点的 \(U\) 约束。显式达到式覆盖四枚的 \(U\) 和有号 \(J\)。[原六面模型与参考矩阵][flavor] · [区间复算][replay]

## 四枚零点与规范处方

| 实际计重编号 | 有号差钟 \(d\)（周，近似） | 相应规范处方 |
| ---: | ---: | --- |
| 991831665 | \(+9.18359228731\times 10^{-8}\) | 纯规范两圈 |
| 1939980794 | \(-9.19088329781\times 10^{-8}\) | 纯规范两圈 |
| 1665780304 | \(-9.33795355398\times 10^{-8}\) | 含顶汤川反馈的两圈 |
| 2852211511 | \(+9.34152325954\times 10^{-8}\) | 含顶汤川反馈的两圈 |

数值证书直接读取固定修订 270c4a48 用 Hardy 异号和全临界带端点计数得到的宽 \(10^{-18}\) 有理差钟盒。按 \(\lvert d\rvert\) 排序，最小值 \(r_-\) 来自 991831665，最大值 \(r_+\) 来自 2852211511。经典 RH 的冻结声明给出全局临界线结论。有限编号、差钟盒和下述次数结论分别由零点证书和区间复算给出。两枚内点使用纯规范流的 \(t_g=26.9053541\)，两枚外点使用含顶流的 \(t_g=26.90320645\)，其中 \(t_g=\log(\mu/(1\,\mathrm{TeV}))\)。共同的 \(p\) 用于味读出，规范流各自在原 \(d\) 上计算。[四点零点认证][clocks] · [纯规范全塔证书][gauge] · [含顶全塔证书][top] · [Omega Math][omega] · [冻结 RH][rh]

## 下界

取 \(s=\exp(i\arccos(c)/3)\) 及归一化厄米矩阵 \(Q=YY^\dagger/(0.01401)^2\)。记其特征三次式为 \(q(\lambda)=\lambda^3-e_1\lambda^2+e_2\lambda-e_3\)。最大本征值 \(\lambda\) 的投影给出
\[
U(c)=\frac{(Q^2)_{00}+(\lambda-e_1)Q_{00}+e_3/\lambda}{q'(\lambda)}.
\]
复算沿用原模型的谱多项式，从三次式隐式求导与区间 Newton 包围计算 \(U'\)。在覆盖 \(c\in[-1,1]\) 的 512 个闭区间上，\(U'\) 的最大上界小于 \(-9.12\times10^{-4}\)。这个范围覆盖全差钟圆上所有许可的 \(c\)。分别定义 \(c_{\rm lo}\) 和 \(c_{\rm hi}\) 为 \(U(c)=1.001U_*\) 和 \(U(c)=0.999U_*\) 的唯一解。两根用有严格符号的二分包围。于是 \(U\) 达标当且仅当损失 \(\ell(r)=1-c/A\) 落入 \([L,H]\)，其中
\[
L=1-c_{\rm hi}/A\approx 0.011162261491294874,\qquad
H=1-c_{\rm lo}/A\approx 0.011192815780159857 .
\]
[谱多项式来源][spectral] · [单调性与反解复算][replay]

写 \(z_k(r)=1-\cos(2\pi k r)=2\sin^2(\pi k r)\)。对 \(1\le k\le5\,216\,790\) 有 \(0<\pi k r_-\le\pi k r_+<\pi/2\)，所以 \(z_k(r)\) 在四点所在的正区间严格上升。将 \(k\) 视为正实数，令 \(R(k)=z_k(r_+)/z_k(r_-)\)，则
\[
\frac{d}{dk}\log R(k)
=\frac{2}{k}\bigl[(\pi k r_+)\cot(\pi k r_+)-(\pi k r_-)\cot(\pi k r_-)\bigr]<0.
\]
因为 \(x\cot x\) 的导数为 \((\sin x\cos x-x)/\sin^2 x<0\)。常数项的损失为零。若 \(\ell(r_-)=0\)，直接违反 \(L>0\)。否则 \(\ell(r_+)/\ell(r_-)\) 是 \(R(k)\) 按权 \(w_k z_k(r_-)/\ell(r_-)\) 的平均，必至少为 \(R(N)\)。两端点达标要求该平均至多为 \(H/L\)。整个端点盒上有
\[
R(5\,216\,789)-H/L>9.22\times10^{-9}.
\]
由 \(R\) 严格递减，这排除了所有 \(N\le5\,216\,789\) 的非负余弦权混合，包括纯常数。[端点严格间距][replay]

## 达到式

取 \(K=5\,216\,790\) 和精确有理数 \(w=560528725/10^{11}=0.00560528725\)，则
\[
p(t)=1-w+w\cos(Kt).
\]
区间证书给出 \(H/L-R(K)>5.38\times10^{-9}\) 和严格夹逼 \(L/z_K(r_-)<w<H/z_K(r_+)\)。由于 \(z_K\) 在四点所在区间上升，同一个 \(w\) 使四处损失均落在 \((L,H)\)。另从四处的 Yukawa 矩阵直接计算有序本征投影和原有号 \(J\)。表内为区间值的舍入显示，严格误差界为 \(\lvert U/U_*-1\rvert<0.000999999\)、\(\lvert J/J_*-1\rvert<0.000611\)。[达到式和直接矩阵复算][replay]

| 编号 | \(U/U_*-1\) | \(J/J_*-1\) |
| ---: | ---: | ---: |
| 991831665 | \(-0.00099999803\) | \(-0.00061079662\) |
| 1939980794 | \(-0.00088615891\) | \(-0.00054124424\) |
| 1665780304 | \(+0.00096560093\) | \(+0.00058941681\) |
| 2852211511 | \(+0.00099999803\) | \(+0.00061040660\) |

精确次数适用于上述正权余弦类和指定四点。由同一作用量选出 Wilson 角、稳定味背景和半径仍是动力学问题。在已证的普通周期标量与原五塔一圈非零绕行物质势内，只要有正体质量且允许径向变分，全圆上的有限半径驻点均为径向严格极大。真空选择还需要模型给出额外作用及其稳定性。[全圆径向证书][radial]

## 重放

在本目录或公开复算 ZIP 的解包目录中使用 Python 3.12 和 python-flint 0.9.0。前两条命令重建并核对四点算术输入。最后一条运行上下界和八项观察量比较，在 Python 优化模式下也保留本证书的严格检查。

~~~sh
python3 -B ch39-difference-clock-event-fft.py > /tmp/ch39-difference-clock-event-fft.json
cmp /tmp/ch39-difference-clock-event-fft.json ch39-difference-clock-event-fft-certify.stdout.json
python3 -B ch39-four-zero-positive-cosine-degree.py
~~~

[flavor]: ch39-chiral-neutral-flavor-phase.py
[spectral]: ch39-two-ckm-probabilities.py
[replay]: ch39-four-zero-positive-cosine-degree.py
[clocks]: https://github.com/the-omega-institute/trureturing-experiments/blob/270c4a4841633c8d59ce70e96c814b07603055d3/experiments/ch39-omega-research/replay/ch39-difference-clock-event-fft.md
[gauge]: https://github.com/the-omega-institute/trureturing-experiments/blob/92a907690ba2557385ac718bfd7b8259be163505/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-pure-gauge-actual-zeros.md
[top]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/a19094368d5f93838c5f275a589d5846b7818580/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
