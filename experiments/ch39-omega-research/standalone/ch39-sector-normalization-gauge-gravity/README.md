# 十九点球壳中规范与牛顿匹配要求的质量归一化差

在十九点贝伦德球壳的同一零点分布上，三个重扇区若使用公共三次项归一化，同时施加实测牛顿常数与非负局域真空系数，三个规范逆耦合平均余差中至少一个满足 $|\mathbb E H_i|>2.433$，单位为 $2\pi\alpha^{-1}$。若三个扇区分别使用固定的非零三次项系数 $a_X,a_E,a_C$，要使三个平均规范余差同时为零，必须有

$$
\frac{|a_X|}{|a_E|^{4/9}|a_C|^{5/9}}>48.2 .
$$

这是对扇区质量**归一化**的必要条件。数字比较使用源文的低能中心输入、轻场跑动、重 Dirac 一圈阈值、裸 Regge 归一化及局域热核场计数。每次取样的九个物理质量均须处于 $1\,\mathrm{TeV}<m<\sqrt{4\pi}\,v$。零点与共同质量单位之间可有关联。依据为代数推导与有向区间证书。[规范与物理质量](https://github.com/the-omega-institute/trureturing-experiments/tree/dddd962e13793d2321c3d68979c9350863ba709d/experiments/ch39-omega-research/standalone/ch39-cubic-absolute-gauge-masses) · [引力与真空系数](https://github.com/the-omega-institute/trureturing-experiments/tree/48eca43c1ecb0f793d7bcca4fc68da3d6d388a71/experiments/ch39-omega-research/standalone/ch39-prime-window-regge) · [数值证书](certificate.json)

## 从一个重质量扇区到两条规范差

在正旋转字符的六维压缩上，令 $A,B$ 为原两钟与反向两钟的厄米矩阵，$e$ 为枢轴，$d=(A-B)e$，$U=[e,d]$，$S$ 为交换两列的矩阵。由两钟只接枢轴的两条臂得 $A-B=USU^\dagger$。取 $K_A=[U,AU,A^2U]$，并对 $B$ 作同样定义。将 $B=A-USU^\dagger$ 代入可得 $K_B=K_A T$，$T$ 为对角块等于 $I_2$ 的上三角分块矩阵。对任意实三次式 $p(z)=az^3+hz^2+jz+k$，作幂差的望远镜展开，得到

$$
p(A)-p(B)=K_A
\begin{pmatrix}jS&hS&aS\\ hS&aS&0\\ aS&0&0\end{pmatrix}
K_B^\dagger .
$$

交换首末两组块列的置换符号为正。中间矩阵的行列式等于 $\det(aS)^3=-a^6$。反酉对称将每个本征值与其相反数配对，故三个正本征值之积等于 $|a|^3|\det K_A|$。若 $a=0$，秩至多四，已经违反三份质量的下界。各扇区都可独立改变 $h,j,k$，每次取样也可改变它们。能进入这两条一圈投影的是三个正质量的几何平均数。[枢轴与反酉配对](https://github.com/the-omega-institute/trureturing-experiments/tree/92e141aff5941111555f8fe5cd93dcdc6185bedf/experiments/ch39-omega-research/standalone/ch39-cubic-gauge-torus-range)

按 $X,E,C$ 顺序取荷 $-4,6,1$，令 $\ell_j=\log|\det K_{A,j}|/3$。在共用单位 $u_m>0$ 下，各扇区的几何平均质量为 $u_m|a_j|\exp\ell_j$。记 $f=\ell_X-4\ell_E/9-5\ell_C/9$，并记 $z=\log|a_X|-(4\log|a_E|+5\log|a_C|)/9$。三个权重之和为零，共同的 $u_m$ 因此精确消去。

按 $U(1),SU(2),SU(3)$ 排列，$H$ 表示高能端加重阈值减去跑动后的低能逆耦合。沿用源文的 $L=(115,-333,218)$、$W=(5,3,-8)$、$r=-\log\epsilon-L\cdot\delta/804$ 及 $\sigma=W\cdot\delta/12$。取 $t=23/67+4/9$，由两条一圈匹配恒等式得到

$$
Q=L/804-t W/12=(-10,-33,43)/54,\qquad
Q\cdot H = T-f-z,\qquad T=r+t\sigma .
$$

这里 $\|Q\|_1=43/27$。这些有理权重用来检验任一候选作用，不参与确定该作用的质量或耦合。[两条投影的符号与尺度](https://github.com/the-omega-institute/trureturing-experiments/tree/10fb750b6d1fe1e266a9aa8e19f7406503d8d1c4/experiments/ch39-omega-research/standalone/ch39-gauge-residual-newton-budget)

## 所有高度与平均

令 $b$ 为原模型无量纲裸逆牛顿系数，$b_0=1+4.4\times10^{-7}$，$s=13/15$。对高度 $40\,000$ 以下的全部 $49\,395$ 枚正零点，复算程序证明

$$
T-f+s(b-b_0)>3.8755 .
$$

程序从每个零点的有向包围直接构造两个带荷相位，再计算三个单位三次项的行列式。每个区块之间以全临界带计数核验序号，截点处的带内计数闭合最后一块。有限段中最接近此界的是第 $4\,847$ 枚。这个有限段的估计只用首一行列式，在重质量检验之前就适用。[零点隔离及系数复算](https://github.com/the-omega-institute/trureturing-experiments/tree/de55a9686a50625afd4bd8f6bf9575b09f3d7bc6/experiments/ch39-omega-research/standalone/ch39-signed-gauge-physical-all-ordinates)

在更高处，直接对**调整后的**九个物理质量施加质量窗。由于 $4/9+5/9=1$，任一容许的谱都给出 $f+z<\log(\sqrt{4\pi}\,v/1000\,\mathrm{GeV})$，其中对数内的质量比为无量纲量。把尾段上 $v$ 的统一上界及裸系数 $b$ 的统一下界代入，就得到 $T-f-z+s(b-b_0)>3.8755$。因此，对任意满足质量窗的读数，包括系数依赖于零点的情形，都有

$$
Q\cdot H+s(b-b_0)+{\bf1}_{\gamma\le40000}\,z>3.8755 .
$$

取各项可积的共同分布。实测牛顿归一化和非负局域真空项给出 $\mathbb E b<b_0$。公共三次项归一化使 $z=0$，从而 $\|\mathbb E H\|_\infty>3.8755(27/43)>2.433$。反过来，若坚持公共归一化并要求平均规范精确匹配，则必须 $\mathbb E b>b_0+3.8755/s>5.47$。若固定三个独立系数并同时要求规范与引力匹配，则 $\Pr(\gamma\le40000)z>3.8755$，这就给出开头的比例下界。更一般地，读数随零点改变时须满足 $\mathbb E[{\bf1}_{\gamma\le40000}z]>3.8755$。证明只给必要条件，原四问的共同微观作用仍待确定。

## 复算

在 Python 3.12、python-flint 0.9.0、NumPy 与 SymPy 环境运行以下命令。程序对公开的固定提交逐文件校验 SHA-256，重新隔离全部正零点并复算有限段及解析尾界。离线复算可用两个参数分别指定先前零点实验的脚本目录和其中所列固定输入的本地目录。

~~~sh
set -o pipefail
python3 -B replay.py | diff -u certificate.json -
~~~
