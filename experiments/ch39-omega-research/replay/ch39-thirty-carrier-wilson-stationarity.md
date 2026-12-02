# 六枚实际零点与三十个整数载频的共同素数相位驻点排除

固定第 39 章原双钟和两档体质量下通过规范容差的六枚实际编号。令
\[
 \theta_s=\arccos(1-s/1734),\qquad
 v=\frac{\theta_{804}-\theta_{724}}{2\pi},\qquad
 d_n=k_n-v\gamma_n,
\]
其中 \(\gamma_n\) 是按重数计的第 \(n\) 个正 ζ 零点高度，\(k_n\) 是最近整数，差钟 \(d_n\) 以周计。对每个预先给定的整数载频 \(m\in\{2,3,\ldots,31\}\)，令 \(\phi_{n,m}=\gamma_n\log m\)（弧度）。对每个整数绕行数 \(1\le|\ell|\le2^{53}\)，定义干涉项
\[
 J(\phi,d)=\lambda\Re[e^{i\phi}(1-e^{2\pi i\ell d})],\qquad
 \lambda\in\mathbb R\setminus\{0\}.
\]
在全部六枚实际高度与三十个载频、两个符号的整个闭整数窗上，有严格统一界
\[
 \boxed{\left|\partial_\phi J(\phi_{n,m},d_n)\right|
 >0.0048\,2^{-72}|\lambda|.}
\]
因此，如果 \(\phi\) 的某个素数分量是允许独立变分的坐标，且其余势对此坐标无依赖，这一模型在上述所有实际输入上均无法驻定。这个必要条件适用于固定首钟、味联络、差钟和 KK 半径时的相位变分。固定 \(m=2\) 的先行稿在同一有号绕行窗给出了更强的间距下界和达到最小间距的见证。单位绕行稿还比较了差钟方向的力。本页给三十个载频共用的相位导数界。[六枚匹配输入][six] · [固定载频先行稿][prior] · [单位绕行稿][unit] · [独立复算][replay]

## 实际编号与有限证书

延用 6ac4813c 的低、中支四枚和 32a07d22 的外支两枚。复算将两份公开源码中的精确外盒端点直接登记为有理数，复验全临界带计重的端点计数 \((n-1,n)\)。每枚内盒是 \([P/2^{192},(P+1)/2^{192}]\)，整数 \(P\) 固定在本目录脚本中。内盒严格位于原外盒，两端 Hardy \(Z\) 严格异号。计数差一与变号共同给出唯一简单的临界线零点及其实际编号。所有角与相位均由其整个高度盒传播。程序再次核对差钟的有号包围、最近整数以及首钟到半整数格的距离大于 0.005 周。

| \(n\) | \(k_n\) | 内盒 Hardy 符号 | \(10^9d_n\) 约值 | 三十载频的 \(\min_m|\cos\phi_{n,m}|\) 严格下界 |
| ---: | ---: | :---: | ---: | ---: |
| 11261467729 | 32672857 | −,+ | 2.210681619 | 0.0195 |
| 17407131733 | 49436372 | −,+ | −2.221624330 | 0.0315 |
| 8533062591 | 25101755 | −,+ | 6.812834032 | 0.0635 |
| 9246927185 | 27092488 | −,+ | −6.815134002 | 0.0123 |
| 1665780304 | 5336817 | +,− | −93.379535540 | 0.00246 |
| 2852211511 | 8877903 | −,+ | 93.415232595 | 0.0390 |

《OMEGA MATH》所引用的冻结 RH 声明确立经典 ζ 零点的全局临界线结论。本页六枚编号的有限计数及变号各自隔离真实零点。以下整数格计数、角与导数界是书面推导配合 Arb 严格区间复算。[低、中支来源][six] · [外支来源][outer] · [OMEGA MATH][omega] · [冻结 RH][rh]

## 覆盖两个有号闭窗的整数计数

设 \(N=2^{53}\)、\(D=2^{220}\)、\(\epsilon=2^{-72}\)。记 \(\|x\|_{\mathbb T}=\min_{z\in\mathbb Z}|x-z|\)。对每枚高度与每个载频，本页认证
\[
 \|\ell d_n\|_{\mathbb T}>\epsilon,\qquad
 \|\ell d_n+\phi_{n,m}/\pi-1/2\|_{\mathbb T}>\epsilon
 \quad(1\le|\ell|\le N).
\]
以 Arb 的下、上端点乘 \(D\) 后向外取整，把 \(d_n\) 包入 \([a_0/D,a_1/D]\)，把偏移 \(\beta\) 包入 \([b_0/D,b_1/D]\)。第一式取 \(\beta=0\)，第二式取 \(\beta=\phi/\pi-1/2\)。在此基础上用精确整数将偏移窗扩宽 \(D\epsilon=2^{148}\)，分别记扩宽后的整数端点为 \(B_0,B_1\)。程序逐窗核实
\[
 \frac{N(a_1-a_0)+(b_1-b_0)}{D}<2^{-130}.
\]
即使经过最大绕行放大，向外取整及高度不确定性的总带宽仍远小于排除半宽。

对正绕行 \(j=1,\dots,N\)，扩大后的闭区间内整数个数为
\[
 c_j=1+\left\lfloor\frac{ja_1+B_1}{D}\right\rfloor
       +\left\lfloor\frac{-ja_0-B_0}{D}\right\rfloor .
\]
这里使用 \(\lceil x\rceil=-\lfloor-x\rfloor\)，所以两端恰落整数时均被计入。负绕行 \(-j\) 用 \((-a_1,-a_0)\) 代替 \((a_0,a_1)\)，保留相同偏移窗。覆盖总数是两组非负整数计数之和。

令
\[
 S(n,D,a,b)=\sum_{i=0}^{n-1}\left\lfloor\frac{ai+b}{D}\right\rfloor .
\]
正绕行之和恰为
\[
 N+S(N,D,a_1,B_1+a_1)+S(N,D,-a_0,-B_0-a_0).
\]
负绕行同理。程序以带符号的欧几里得递推求 \(S\)。先作 \(a=qD+r\)、\(b=sD+t\)，其中 \(0\le r,t<D\)，把 \(qn(n-1)/2+sn\) 加到和中。对归约后的 \(r,t\)，若 \(rn+t<D\)，余和为零。否则令 \(rn+t=n'D+t'\)，第 \(j\) 条水平线（\(1\le j\le n'\)）以上的点数是 \(n-\lceil(Dj-t)/r\rceil=\lfloor(D(n'-j)+t')/r\rfloor\)。按水平线求和，得到余和 \(S(n',r,D,t')\)。分母严格下降，遇 \(r=0\) 时余和为零，所以算法使用精确整数且快速终止。

复算先对小分母、有号斜率和偏移、退化及非退化闭窗比较独立穷举的整数格点。另检验最大正负绕行恰落在任一闭端点的情形。六个整周窗和 \(6\times30=180\) 个正交窗各自给出零命中。因为原违界闭窗包含在扩大的窗内，所有 \(1\le|\ell|\le2^{53}\) 均满足上述严格距离界。这共覆盖 \(180\cdot 2^{54}=3242591731706757120\) 个编号、载频与有号绕行组合，无需逐个枚举。[精确整数计数与消失证书][replay]

## 统一导数下界

对所给实系数干涉项直接求导，
\[
 \partial_\phi J
 =2\lambda\sin(\pi\ell d)\cos(\phi+\pi\ell d).
\]
对 \(0\le t\le1/2\)，凹性给出 \(\sin(\pi t)\ge2t\)。应用两个距离界，令
\[
 s=|\sin(\pi\ell d_n)|,\qquad c=|\cos(\phi_{n,m}+\pi\ell d_n)|.
\]
则 \(s,c>2\epsilon\)。由余弦差角恒等式及三角不等式，
\[
 |\cos\phi_{n,m}|\le c+s.
\]
Arb 逐个认证 \(|\cos\phi_{n,m}|>0.0024\)，故 \(\max(s,c)>0.0012\)。于是 \(2|\lambda|sc>0.0048\epsilon|\lambda|\)。若相位坐标以周 \(x=\phi/(2\pi)\) 计量，导数界乘 \(2\pi\)。

三十个载频是同一有限组素数的整数乘积。取 \(m=\prod_p p^{a_p}\)，每个指数 \(a_p\) 为非负整数，\(\phi_m=\sum_p a_p\phi_p\pmod{2\pi}\)，在实际零点取 \(\phi_p=\gamma_n\log p\)。若某个 \(a_p>0\) 的素数相位能独立变分，
\[
 |\partial_{\phi_p}J|=a_p|\partial_\phi J|
 >a_p\,0.0048\,2^{-72}|\lambda|.
\]
多个载频的共同素数相位存在整数关系。对其能量叠加，驻定条件需要计算总导数，因为不同项可以相消。只有单个干涉项提供该独立坐标的全部相位依赖时，以上排除直接适用于总势。

## 模型范围

原角势在固定味背景时与该独立素数相位无关。若新增势还有其他素数依赖，驻定要求它的相位导数恰抵消本页导数。反号双相位耦合如何改变消元后的有效角势由前述整数相位秩工作处理。固定实际零点标签而只允许 Wilson 角变分时，本页相位导数没有对应的可变方向。此时仍需按实际作用计算角导数、曲率、跨背景基线及径向条件。有限绕行上界之外及未列载频和零点均待独立认证。

原全圆非零绕行物质势的有限半径极小排除仍适用于其指定模型。新增干涉项的系数、相位独立性及径向依赖都是物理输入，需要从共同作用导出，并重验改变后的谱和精确规范交汇。本页仅证有限算术和条件性的驻点排除。[有限素数相位消元及反例][affine] · [原全圆径向证书][radial]

## 重放

Python 3.12 与 python-flint 0.9.0 即可复算。单文件固定全部六枚有理端点，无须下载其余源码或读取私人路径。正常模式与优化模式均执行相同严格检查。

~~~sh
python3 -B ch39-thirty-carrier-wilson-stationarity.py
python3 -B -O ch39-thirty-carrier-wilson-stationarity.py
~~~

[replay]: ch39-thirty-carrier-wilson-stationarity.py
[six]: https://github.com/the-omega-institute/trureturing-experiments/blob/6ac4813cec63e400aa874f34e0de6048975e8002/experiments/ch39-omega-research/replay/ch39-three-scale-reflected-zero-pairs.md
[outer]: https://github.com/the-omega-institute/trureturing-experiments/blob/32a07d2270399ed20447eff0fbadfecd4c3d6b36/experiments/ch39-omega-research/replay/ch39-two-fixed-mass-actual-zeros.md
[prior]: ch39-six-zero-two-arm-stationarity.md
[unit]: https://github.com/the-omega-institute/trureturing-experiments/blob/fdaa33dcbf2893b37344d7af5a0666f399221d9a/experiments/ch39-omega-research/replay/ch39-native-clock-interference-stationarity.md
[affine]: https://github.com/the-omega-institute/trureturing-experiments/blob/faccab75d010d0a3d89da3c7dc701d1cc4f1c6f5/experiments/ch39-omega-research/replay/ch39-finite-prime-wilson-affine.md
[radial]: https://github.com/the-omega-institute/trureturing-experiments/blob/590c37959d96385afa2cce4abe8d48fe02b6928b/experiments/ch39-omega-research/replay/ch39-periodic-scalars-all-angle-radial.md
[omega]: https://github.com/the-omega-institute/trureturing-books/blob/849a01798afed4cdf56acab0d44b2a4e22d42908/books/omega-math/zh/ch15-rational-hecke-ramanujan-spectrum.md#rem-ch15-rh-epistemology
[rh]: https://github.com/the-omega-institute/trureturing/blob/93394d06a301dd998426a4ae852714d756ead3f8/Golden/Frozen/state/D5/S3/Zeros/GRH.lean.json
