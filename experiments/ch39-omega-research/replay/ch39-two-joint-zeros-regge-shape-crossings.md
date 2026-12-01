# 两枚联合阳性零点在 28 胞 Regge 四球上的五荷形状交叉

固定同一个外格距和内壳质量单位，将第 99596 枚与第 4194321 枚实际正零点的原始镜像弧谱分别接入已发表的等铰链阶数 Regge 四球。每荷只取九个轻层，每层贡献一份最小耦合实高斯标量探针。令 \(\Delta_q(s)=\Phi_{99596,q}(s)-\Phi_{4194321,q}(s)\)，其中 \(\Phi_{n,q}\) 取第二球对第一球的对数配分权比。两枚零点在已发表的原闭窗、共同第 35 枚参考、十二份原始镜像目标塔和全反馈下均有三线规范交汇，单位荷磁指标均为 \(F_1=3\)。[第 99596 枚联合证书](https://github.com/the-omega-institute/trureturing-experiments/blob/05efcc1ac314b775c3d8934820d139cfbca8266a/experiments/ch39-omega-research/replay/ch39-99596-minimum-joint-height-word.md) · [第 4194321 枚联合证书](https://github.com/the-omega-institute/trureturing-experiments/blob/05efcc1ac314b775c3d8934820d139cfbca8266a/experiments/ch39-omega-research/replay/ch39-raw-mirror-enriched-4194305-reveal.md)

下表覆盖整个正半轴。每个开区间内恰有一个简单根。符号列从 \(0^+\) 起，依次给出经过各根后的符号。所有小数端点按精确有理数读取。导数界适用于所列根窗的闭包，表中按向外放宽后的数值列出。

| 荷 \(q\) | 正根数 | 正根所在的开区间 \(s\) | \(\Delta_q\) 的符号 | 根窗内的 \(\Delta_q'(s)\) |
| ---: | ---: | --- | :---: | --- |
| \(1\) | 2 | \((0.0000055413153,\,0.0000055413155)\)；\((0.08782039369,\,0.08782039370)\) | \(+,-,+\) | \([-3.776,-3.775]\,10^{-14}\)；\([3.75517,3.75519]\,10^{-7}\) |
| \(-4\) | 1 | \((0.24427702108,\,0.24427702110)\) | \(-,+\) | \([1.05578,1.05580]\,10^{-5}\) |
| \(6\) | 1 | \((0.20234884569,\,0.20234884570)\) | \(-,+\) | \([2.03502,2.03504]\,10^{-5}\) |
| \(2\) | 1 | \((0.28349641685,\,0.28349641686)\) | \(-,+\) | \([2.79699,2.79702]\,10^{-6}\) |
| \(-3\) | 2 | \((0.0000055262805,\,0.0000055262807)\)；\((0.08864339481,\,0.08864339482)\) | \(+,-,+\) | \([-3.249,-3.247]\,10^{-13}\)；\([3.26328,3.26330]\,10^{-6}\) |

\(q=-4\) 和 \(q=6\) 各只有一个根，且其容许区间互不相交。这两荷已经排除任何同时使五荷探针相等的共同 \(s>0\)。其余根窗也两两不交，因此任意两个不同电荷都没有共同交叉尺度。比如在 \(0.20234884570\le s\le0.24427702108\) 上，\(q=6\) 的差严格为正，\(q=-4\) 的差严格为负。

## 四球、轻谱与质量单位

从五单形的边界出发，依次作公开的 \(1\to5,2\to4,1\to5\) 移动，得到含 16 个四单形的母体。第一球在 \((0,1,2,4,6),(0,1,2,4,7),(0,1,2,7,9)\) 依次细分，第二球在 \((0,1,2,4,7),(0,1,2,4,8),(0,1,2,7,8)\) 依次细分。每步添加的顶点依次为 \(8,9,10\)。两球各有 28 个四单形，阶数 \(3,4,5,7\) 的铰链各为 \(37,24,9,4\) 个。在共同等边边长 \(a\) 下，体积项和任意共用的逐铰链项在球间权比中抵消，包括裸 Einstein–Regge 项和宇宙项。[公开的 28 胞球面和标量作用](https://github.com/the-omega-institute/trureturing-experiments/blob/05efcc1ac314b775c3d8934820d139cfbca8266a/experiments/ch39-omega-research/replay/ch39-native-regge-scaling-shell-force.md) · [整数移动规则](https://github.com/the-omega-institute/trureturing-experiments/blob/05efcc1ac314b775c3d8934820d139cfbca8266a/experiments/ch39-omega-research/replay/ch39-regge-move-readout.py)

对偶图拉普拉斯为 \(L_T=5I-\operatorname{Adj}_T\)。一份实标量的积分给出 \(\det(L_T+xI)^{-1/2}\)，提出的共同动能系数按每模在两球间抵消。程序从整数剖分计算两个行列式，再除以共同的五次因子，分别得到首一的 23 次多项式 \(p,r\)。定义
\[
f(x)=\tfrac12\log\frac{p(x)}{r(x)},\qquad
W=p r'-p'r.
\]
\(p,r,p-r,W\) 的系数全严格为正。\(p-r\) 的次数为 17、最高系数为 36，\(W\) 的次数为 39、最高系数为 216。由此 \(f(x)>0\) 且 \(f'(x)=-W(x)/(2p(x)r(x))<0\) 对整个非负轴成立。

高度输入沿用固定提交的有理切口。第 99596 枚用分母 \(2^{24}\)，两端分子为 \(1252427438599,1252427438600\)。第 4194321 枚用分母 \(2^{41}\)，两端分子为 \(4918464076523573853,4918464076523573855\)。Arb 在每对切口复验全临界带累计零点数为 \(n-1,n\)，且 Hardy \(Z\) 异号。精细高度球严格位于所验证的切口内。[固定零点与原生轻谱证书](https://github.com/the-omega-institute/trureturing-experiments/blob/05efcc1ac314b775c3d8934820d139cfbca8266a/experiments/ch39-omega-research/replay/ch39-two-positive-zeros-common-gauge-scale.md)

以精细高度球重算十九站原壳。两条钟弦的非对角输运使用 \((B_e z_d^2)^q c_{d,q}\)，其中 \(B_e\) 是原几何输运，\(z_d=\exp(i\gamma_n(\theta_d-\theta_{244}))\)，\(\theta_d=\arccos(1-d/1734)\)。原始镜像因子取整个复幂的实部 \(c_{d,q}=\operatorname{Re}\bigl(((a_d+i\sqrt3 b_d)/\sqrt{a_d^2+3b_d^2})^q\bigr)\)。\(d=724,804\) 分别用 \((a_d,b_d)=(30,1),(69,2)\)。其余弦用原输运的 \(q\) 次幂。弧的实对角出射项保留。第一 Dirichlet 极点大于 \(20000\)，极点前零迹弧的二次形式为正，消去弧后的端点铅笔随平方能量严格递减。Hermitian \(LDL^*\) 区间惯性在 \(E=0,16,20000\) 分别为 \(0,9,9\)。每个秩的两个紧邻 \(2^{-72}\) 格点上，负惯性恰从 \(j-1\) 增到 \(j\)。这给出两枚目标、五种荷共 90 个轻层有理包围。每一谱行的九个区间互不相交，各含一个简单层。[原壳几何输运与势](https://github.com/the-omega-institute/trureturing-experiments/blob/05efcc1ac314b775c3d8934820d139cfbca8266a/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py) · [原始镜像的双弧与单调惯性](https://github.com/the-omega-institute/trureturing-experiments/blob/05efcc1ac314b775c3d8934820d139cfbca8266a/experiments/ch39-omega-research/replay/ch39-raw-mirror-amplitude-gauge-meetings.md)

令 \(E_{n,q,j}\) 为上述铅笔的平方能量。原规范阈值输入为 \(\ell_{n,q,j}=\tfrac12\log E_{n,q,j}-\log 32\)。这里沿用公开形状探针的约定，在物种阈值偏移前取 \(M_{n,q,j}=M_*\sqrt{E_{n,q,j}}\)，于是 \(x=sE_{n,q,j}\) 且 \(s=(aM_*)^2\)。若用原质量对数所乘的公共单位 \(M_0\) 表示同一个探针，则 \(M_*=M_0/32\)，且 \((aM_0)^2=1024s\)。使用 \(\exp(2\ell)=E/1024\) 作平方谱时，表中所有尺度端点须乘 1024。共同的单位重标只伸缩横轴，原规范交汇的物种偏移没有进入这个探针。[原阈值到 Regge 探针的质量约定](https://github.com/the-omega-institute/trureturing-experiments/blob/05efcc1ac314b775c3d8934820d139cfbca8266a/experiments/ch39-omega-research/replay/ch39-adjacent-regge-transfer-calibration.md)

每份目标谱的读数为 \(\Phi_{n,q}(s)=\sum_{j=1}^{9} f(sE_{n,q,j})\)。加入共同参考和十二份目标后，每荷读数为 \(\Phi_{35,q}(s)+12\Phi_{n,q}(s)\)。两个背景相减时，第 35 枚参考项精确抵消，差为 \(12\Delta_q(s)\)。因此上表每个符号和根数也适用于这一复制约定。

## 从有理谱界到全正轴证明

令 \(D=2^{72}\)，设两座目标塔的第 \(j\) 层分别落在 \([a_j^-,a_j^+]/D\) 与 \([b_j^-,b_j^+]/D\)，其中 \(a_j^\pm,b_j^\pm\) 都是整数。单模的严格单调性把 \(\Delta_q(s)\) 夹在两次端点代入之间。下界使用 \((a_j^+,b_j^-)\)，上界使用 \((a_j^-,b_j^+)\)。对每一组端点写 \(y=s/D\)，并构造整数多项式
\[
H(y)=
\prod_{j=1}^{9} p(a_jy)\,r(b_jy)
-
\prod_{j=1}^{9} r(a_jy)\,p(b_jy).
\]
对应端点和的符号与 \(H(y)\) 相同，因为它是两项正乘积之比的半对数。在 \(y>0\) 上可除以公有的因子 \(y\)。重放得到两组各 407 次的 \(P(y)=H(y)/y\)，分别记作下界和上界的符号多项式。取界只用了函数关于 \(E_j\) 的单调性。下面的系数由各组已定的整数端点独立作精确运算。

对每一个有限排除段 \(s\in(l,h)\)，取整数 \(A,B,C\) 使 \(A/C=l/D\)、\(B/C=h/D\)、\(C>0\)，并令
\[
y=\frac{A+Bt}{C(1+t)},\quad t>0 .
\]
将 \(P\) 代入并乘上正因子 \(C^{407}(1+t)^{407}\)。无穷尾段 \(s>l\) 使用 \(y=(A+t)/C\)，乘 \(C^{407}\)。两组代入后的所有 408 个系数在每一排除段均严格同号，符号为表中相应的一段。Descartes 符号法则给出零个正根，且同号系数直接给出函数符号。常数项及有限段最高项也严格同号，覆盖根窗的有理端点。合计认证 12 个排除段和两组共 9,792 个系数符号。

每个根窗两端的差严格异号，连续性给出至少一个根。对固定谱计算 \(\Delta_q'\) 在窗中点的 Arb 区间，然后用整窗中的 \(\Delta_q''\) 乘以有符号的尺度位移区间，包住整窗导数。这里可取 \(J=2pr\)，用 \(f''=(WJ'-W'J)/J^2\) 并按链式法则求和。尺度位移是共用的，在各模的二阶导数求和之后才乘入。所得导数区间严格避零，给出至多一个根且为简单根。低尺度窗也通过独立端点对数核验，例如 \(q=1\) 的低根窗左端 \(\Delta_1>3.95\times10^{-27}\)，右端 \(\Delta_1<-2.99\times10^{-27}\)。

## 同一背景与无拟合目标

在固定的九模探针内，共同正尺度总能区分这两组五荷向量。若用某一荷的等值来选尺度，另外四荷各有非零差。这样的比较采用共同尺度，并把探针作用和模式选择作为明确输入。原书的无事后拟合目标还要求由同一主联络选出实际背景和物理单位，并导出实际作用。这里的有限读数限于实高斯标量探针、九个轻层和两座固定 Regge 球。完整物质行列式与连续极限属于不同计算。共同曲率和体积项已抵消，且 \(a\mapsto ca,\ M_*\mapsto M_*/c\) 保持读数不变，因而这些交叉不标定 \(G_N\) 或暗能量。两端 \(s\downarrow0\) 与 \(s\to\infty\) 的 \(\Delta_q\) 都趋于零，所以全正轴上没有统一的正绝对间隔。原四问仍开放。[原书 §33.9](https://github.com/the-omega-institute/trureturing-books/blob/b53823eda621cb67caaa82154565975a3e070a60/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md) · [四问的同一主联络与无事后拟合准则](https://github.com/the-omega-institute/trureturing-books/blob/b53823eda621cb67caaa82154565975a3e070a60/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md)

## 复算

单文件复算需要 Python 和 `python-flint`。实测 Python 3.12.13、python-flint 0.9.0、FLINT 3.6.0，单线程 256 位 Arb，用时 7.88 秒，退出码为 0。脚本重建剖分和谱，不读取同目录的其他输入。把 `cache` 设为已有项目缓存目录的绝对路径，在脚本所在目录运行。[复算源码](ch39-two-joint-zeros-regge-shape-crossings.py)

```sh
python3 -B ch39-two-joint-zeros-regge-shape-crossings.py > "$cache/ch39-two-joint-zeros-regge-shape-crossings-output.json"
shasum -a 256 ch39-two-joint-zeros-regge-shape-crossings.py "$cache/ch39-two-joint-zeros-regge-shape-crossings-output.json"
```

单行 JSON 包含高度切口、90 个轻层的整数界、几何整数多项式、每段系数符号数、根窗端点函数差与导数界。模式界除以 \(2^{72}\)，端点差的整数界除以 \(10^{32}\)，导数的整数界除以 \(10^{24}\)。散列包括标准输出的末尾换行。

| 对象 | SHA-256 |
| --- | --- |
| Python 源码 | `2707ee0a9ed88dafb1e23e3c6397cf8d93ce196efc7755609745e6153e324c64` |
| 标准输出 | `7230dfe77ea7e8ee84545e8620f6572fe1a4894a82faf7a463088bba785c7675` |
