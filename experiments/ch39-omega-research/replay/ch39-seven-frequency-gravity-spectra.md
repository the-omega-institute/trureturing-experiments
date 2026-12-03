# 六个非实频率与一个静态 TT 读数不能普遍识别无质量极点

在第十章固定的几何镜面 \(y_1=y_2\) 和横向特征标 \((1,-1,-1)\) 上，取
\[
z=(2-X-X^{-1})/8,\qquad \gamma=3/10,\qquad w=(z+1)/\gamma .
\]
定住原来的守恒源 TT（横向无迹）投影 \(P\)，其秩为二。比较 \(G(w)=\gamma E(-1+\gamma w)\) 的六个非实探针 \(w=\pm i,\pm2i,\pm3i\)，并加入同一横向动量的静态 TT 读数 \(X=1,\ z=0,\ w=c=10/3\)。非实探针取自欧氏核的解析延拓。静态 TT 读数是本实验附加的第七点。几何例中的两个根 \(X+X^{-1}=10,62/5\) 定出 \(w=0,-1\) 和上述展宽。源保持同一 TT 投影与归一，仿射接触项两边均置零，转移测度在 \(u=0\) 也无常数原子。[原探针与守恒源约定][probes] · [减除与正谱核][filter]

## 正谱构造

对 \(t\in[0,1/2]\)，置 \(x_0=0,\ x_j=j+t\)（\(1\le j\le7\)），定义
\[
N(w)=(c-w)(w^2+1)(w^2+4)(w^2+9),\quad
K_t=\frac{20\prod_{j=1}^7x_j}{36c},\qquad
D_t(w)=\frac{K_t N(w)}{\prod_{j=0}^7(w+x_j)}.
\]
其在 \(w=-x_j\) 的留数为 \(r_j=K_t N(-x_j)/\prod_{k\ne j}(x_k-x_j)\)。分子严格为正，分母有 \(j\) 个负因子，故 \((-1)^jr_j>0\)，且 \(r_0=20\)。将偶号的 \(r_j\) 赋给谱 A，将奇号的 \(-r_j\) 赋给谱 B，每项乘 \(P\)。部分分式分解给出 \(G_{A,t}-G_{B,t}=D_t P\)。七个因子根恰使原 \(G\) 在指定七点相等。有了 \(\pm3i\) 处的相等，两边的仿射插值 \(L\) 相同。滤波差 \((G_{A,t}-G_{B,t})/(w^2+9)\) 仍在 \(\pm i,\pm2i,c\) 为零，给出同一 \(R_1,I_1,R_2,I_2\)。\(\pm3i\) 的相等用于插值，除去 \(w^2+9\) 后不能据此推出该处的滤波值相等。

每个正的 \(G\) 权重 \(a_j\) 对应附录中的 \(u_j=(1+\gamma x_j)^{-1}>0\)、原转移权 \(u_j a_j P\) 和滤波权 \(a_jP/(x_j^2+9)\)。静态相等同时固定原转移测度总权 \(G(c)/\gamma\)。同一 \(L\) 固定滤波测度的零阶和一阶矩。连续实现所用的 \(G\) 权重总和可变，两边之差为 \(D_t\) 的 \(1/w\) 系数 \(-K_t\)。在有限原子类中，共用接触项时，若支撑并集最多七点，差分子次数至多六，七个零点将使差恒零。此构造的八点并集达到下界。

以 \(2\,dt\) 平均，七点等式和 \(L\) 保持不变。每条正质量带 \([j,j+1/2]\) 上对 \(dx\) 的密度是 \(2|r_j(x-j)|\)，严格为正且有界。A 保留 \(20P\delta_0\)，另有 \(j=2,4,6\) 三条连续带。B 只有 \(j=1,3,5,7\) 四条连续带，因而有严格质量隙。原几何的 \(w=-1\) 在 B 中只对应连续带阈值。B 在阈值和带内均无原子，带外的 Stieltjes 变换解析，因此 B 没有孤立洛伦兹极点。

## 动量、符号和适用范围

- 格上取 \(X=e^{i\theta}\)，所以 \(z=(1-\cos\theta)/4\)。\(E(z)\) 的单项为 \(a_j/(1+\gamma x_j+z)\)，时间系数是 \(4a_j e^{-\mathcal E_j|n|}/\sinh\mathcal E_j\)，其中 \(\mathcal E_j=\operatorname{arcosh}(5+4\gamma x_j)\)。正时反射的核将 \(|n|\) 换成 \(n+m\)，每项是正倍数的秩一外积。正谱叠加给出整个固定横向动量的 TT 时间反射正性。两边的格上能量都至少为 \(\operatorname{arcosh}5>0\)。B 的下阈值为 \(\operatorname{arcosh}(31/5)\)，A 的连续部分从 \(\operatorname{arcosh}(37/5)\) 起。
- 独立的平直连续实现取固定参照动量模 \(M>0\)，以 \(m^2=\gamma M^2x\) 作为不变量质量平方。用欧氏分母 \(p_4^2+|\mathbf p|^2+m^2\)，在 \(|\mathbf p|=M\) 时令 \(z=p_4^2/M^2\)，故 \(G=\gamma M^2 C_E\)，其中 \(C_E\) 是此 TT 交换核。真实欧氏频率处的 TT 协方差也半正定。格上的 \(\mathcal E\) 与连续能量采用各自的色散关系。洛伦兹约定为 \(\eta=(-,+,+,+)\)，作 \(p_4=-i(\omega+i0)\) 延拓。A 的极点是 \(\omega^2=|\mathbf p|^2\)，在 \(|\mathbf p|^2-(\omega+i0)^2\) 分母约定下两偏振系数均为 \(20\)。正频时间谱每单位质量权另乘 \(1/(2\sqrt{|\mathbf p|^2+m^2})>0\)，对应连续 TT 的时间反射正性。\(M\) 在见证中独立选定，七点等式只在这个固定空间动量模下建立。
- 在 \(|\mathbf p|=M\) 时，两套连续实现的全部能量都至少为 \(M\)。A 的连续部分从 \(m^2=3M^2/5\)、\(\omega^2=8M^2/5\) 开始。B 从 \(m^2=3M^2/10\)、\(\omega^2=13M^2/10\) 开始。两边都把有质量部分留在共同的正下界 \(m\ge\sqrt{3/10}\,M\) 以上，A 另有零质量原子。固定非零动量的能量隙与不变质量隙是两项不同的读数。
- 共同读数配对的是 \(T^{*}:P:S\) 的 TT 系数。静态单位密度源的树级牛顿核 \(10/|\mathbf p|^2\) 涉及迹源，范围超出这组 TT 读数。若另选使全部守恒源交换也相等的平直两点模型，可在有质量自旋二分子中用扣迹系数 \(1/3\)，同时在 A 的零质量 \(1/2\) 扣迹自旋二交换上附加相对谱权 \(1/6\) 的正零质量标量，合成 \(T:S-\operatorname{tr}T\operatorname{tr}S/3\)。该补充使用额外的标量输入。正性证明适用于这里显式构造的两点谱。第四问要求从同一个相互作用配分函数得到缩放谱、物质 Ward 顶角、爱因斯坦顶角和绝对标定，那些量在本构造中没有被求出。[守恒源裸核][bare] · [第四问][q4]

## 已有反例与仍需的输入

原文的 \(x=0,1\) 算例与替代谱共享前三项滤波读数，议题在于壳上留数的秩，两边都保有 TT 原子。原算例指定的 \(I_2\) 使迹通道正核饱和，继而唯一确定该谱。另一公开例在三个半径匹配的是由外场积分得到的 Laplace 矩，比较含零质量权 \(1/6\) 的双原子张量谱与在零质量附近仍有支撑的连续张量谱。此处匹配的是原非实探针及静态 Stieltjes 值，同时给出有严格质量隙的 B。作为同一对谱的额外区分读数，\(X=-1\) 给出真实欧氏 \(z=1/2,\ w=5\)。此时 \(D_t(5)\) 是负常数乘 \(\prod_{j=1}^7 x_j/(5+x_j)\)，随 \(t\) 严格递减。两个端点的有理差为 \(-6409/3564\) 和 \(-8294/2185\)，平均差严格位于两者之间。[原滤波算例][probes] · [三半径反例][radial]

同读数是上述正谱选出的数据。在树级目标 \(bP/w\) 加仿射接触项时，\(\operatorname{tr}(R_2-R_1)=0\)。给定正的 TT 转移谱，\(R_2-R_1\) 的核 \(3x^2/[(1+x^2)(4+x^2)]\) 仅在 \(x=0\) 处为零。故精确零迹迫使 TT 谱只支撑在零，再由 \(R_1=bP/9\) 确定正的双偏振留数。本文两边都有正质量权，因此都给出严格正的迹增量。第四问仍需从同一雷吉–球壳配分函数的缩放极限得到守恒源正转移谱，并证明这个饱和条件或给出等效的红外谱证据。[饱和判据][filter] · [第四问][q4]

原终端同时核对了实际 ζ 零点编号 \(1665780304\) 和 \(2852211511\)。在 192 位 Arb 下，两盒的全带计数各增加一，Hardy \(Z\) 分别按 \(+,-\) 和 \(-,+\) 变号。第二号的窄盒还复现首钟约 \(0.6608224412286\) 和差钟约 \(9.341523\times10^{-8}\)。这两枚编号及其各自的钟可以作为两模型共同固定的算术背景。构造留数只用七个采样点、展宽与质量节点，算术高度和钟角均未进入谱计算。\(w=0,-1\) 是几何坐标中的谱位置，差分子真正使用的零点是 \(\pm i,\pm2i,\pm3i,c\)。[实际零点的公开计数与双钟][arithmetic]

## 复算

将 Python 文件和 JSON 数据放在同一目录。解压公开 ZIP 后也可从任意工作目录运行脚本，默认读取脚本旁的 JSON。Python 3 标准库即可复算。

~~~sh
python3 -B ch39-seven-frequency-gravity-spectra.py
~~~

脚本用 160 个有理等式核对通分后的二元多项式恒等式，并以直接谱求和复算两个端点的正权重、全部探针、滤波读数、转移总权和额外欧氏读数。连续支撑与反射正性由上文的密度和核公式给出。[独立复算](ch39-seven-frequency-gravity-spectra.py) · [有理输入和终端数据](ch39-seven-frequency-gravity-spectra.json)

[probes]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/ch10-regge-gravity-and-spin2.md#sec-ch10-propagator-slices
[filter]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/appendix-h-regge-edge-norm.md#ou-regge-tt-nonreal-bound
[radial]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/appendix-a-regge-stability.md#ou-regge-massless-christoffel
[q4]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/omega-unification/zh/ch15-unified-verdict-and-open-roadmap.md#prob-ou-q4-lorentzian-gravity-and-dark-energy
[bare]: ch39-regge-conserved-source.py
[arithmetic]: ch39-two-fixed-mass-actual-zeros.md
