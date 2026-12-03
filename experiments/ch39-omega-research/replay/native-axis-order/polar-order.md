# 一个八分球地址的旋转角、整除条件与素数尾和

在根空间的同一个欧氏度量下，取交互卡中数字 0 的角胞矩阵 \(K\) 和数字 3 的中心胞矩阵 \(C\)。三次选择构成一帧。走 \(n\) 帧 \(000\)，再接两帧 \(333\)。整数嵌入为
\[
 M_n=K^{3n} C^6,\qquad K=I+e_1(0,1,1),\quad C=J-I,
\]
其中 \(J\) 为三阶全一矩阵。用 \(U(A)=A(A^\mathsf{T}A)^{-1/2}\) 提取实际的旋转部分。两套测量分别记录 \(U(K^{3n})\,U(C^3)^2\) 和 \(U(M_n)\)。前者把整个角胞前缀作为一次测量。若在角胞的每个三步帧上单独取极因子，前缀旋转会成为 \(U(K^3)^n\)。有向贝里相位另由球面上的实际闭路确定。[有序顶点及根空间度量](https://github.com/the-omega-institute/trureturing-experiments/blob/a74a19f83fc5fb3fb46b6c730d0c0a2efaf27f3c/experiments/ch39-omega-research/replay/native-axis-order/octant-frame-reset.md) · [中心子胞的球面闭路](https://github.com/the-omega-institute/trureturing-books/issues/6623#issuecomment-7371811038)

取 \(u=(1,1,1)/\sqrt3,\ v=(2,-1,-1)/\sqrt6,\ w=u\times v=(0,1,-1)/\sqrt2\)。在平面有序基 \((u,v)\) 上，
\[
 K^{3n}=\begin{pmatrix}1+2n&-\sqrt2 n\\2\sqrt2 n&1-2n\end{pmatrix},
 \qquad C^6=\operatorname{diag}(64,1).
\]
两个三维矩阵都固定 \(w\)。\(C^3\) 的极因子是绕 \(u\) 半转。若另规定每个中心帧从恒等沿同一方向连续半转，单位四元数升元 \(h=(i+j+k)/\sqrt3\) 满足 \(h^2=-1,\ h^4=1\)。把两个中心帧一次合并后 \(C^6=I+21J\) 为正定矩阵，其极因子为恒等。只给端点无法决定旋量升元的符号。[书中固定轴实验](https://github.com/the-omega-institute/trureturing-books/blob/9b550f0da68fe89fb7ab467451dfb9ffab09ea6f/books/quantum-geometry/zh/ch30-s08-mobius-klein-taiji-and-projective-throat-reflux.md)

对行列式为正的二阶矩阵 \(\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)\)，极因子的角度为 \(\operatorname{atan2}(c-b,a+d)\)。这是使旋转逆乘原矩阵成为正定对称矩阵的角度。两次读出的角分别位于 \((0,\pi/2)\)，前者减后者为
\[
 \delta(n)=\arctan\frac{3\sqrt2 n}{2}-
 \arctan\frac{129\sqrt2 n}{65+126n}.
\]
对实变量 \(x\ge1\)，两项正切之比为 \((65+126x)/86>1\)。直接求导得
\[
 \delta'(x)=
 \frac{\sqrt2(72009x^2+49140x-4095)}
 {(2+9x^2)((65+126x)^2+2(129x)^2)}.
\]
因此每个 \(W_n=\delta(n+1)-\delta(n)\) 都严格为正。分子和分母的最高项给出 \(\delta'(x)=c x^{-2}+O(x^{-3})\)，其中 \(c=889\sqrt2/5462\)。在 \([n,n+1]\) 上积分即得 \(W_n=c/n^2+O(n^{-3})\)。

对同一个 \(M_n\)，源坐标能否整除可直接从目标格点 \(y\in\mathbb Z^3\) 读出。令 \(z=K^{-3n}y\) 和 \(L_n(y)=\sum z_i=y_1+(1-3n)(y_2+y_3)\)。由于 \((I+21J)^{-1}=I-(21/64)J\)，
\[
 M_n^{-1}y=z-\tfrac{21}{64}L_n(y)\mathbf1,\qquad
 d_n(y)=\frac{64}{\gcd(64,L_n(y))}.
\]
\(d_n(y)\) 是使 \(d_n(y)M_n^{-1}y\) 为整向量的最小正整数。商格由满射 \(y\mapsto L_n(y)\bmod64\) 描述，循环且阶为 64。取 \(y_a=(3a-1,1,0)\) 就能探测任意余类，\(d_n(y_a)=1\) 当且仅当 \(n\equiv a\bmod64\)。因此 \(n=2\) 与 \(66\) 对所有整数探针给出完全相同的分母，但角差分别约为 \(0.483836\) 与 \(0.600935\) 弧度。在有理数上取 \(|2|_2=1/2\)，分母只来自素位 2，且 \(|\det M_n|_\infty |\det M_n|_2=64/64=1\)。

最后以角胞前缀的完整帧数为尺度 \(n\)，在各尺度上赋予冯·曼戈尔特权 \(\Lambda(n)\)。这样能在同一族换帧上比较整除测试和全部素数幂。从 \(0\le\Lambda(n)\le\log n\) 和上面的渐近式，对 \(x\ge2\) 有
\[
 T(x)=\sum_{n>x}\Lambda(n)W_n
 =\frac c2\sum_{n>x}\Lambda(n)\frac{2}{n^2+2}
       +O(x^{-2}\log(2x)).
\]
误差严格低于 \(x^{-3/2}\log^2(2x)\)，且 \(c>0\)。调用已给出的 Gram 亏量单侧 Landau 判据，得到在该模型中 RH 等价于存在 \(A>0,x_0\ge2\)，对全部 \(x\ge x_0\) 有
\[
 T(x)-c/x\ \ge -A x^{-3/2}\log^2(2x).
\]
只取相应上界也等价。整数格给出的素位 2 与外加的 \(\Lambda(n)\) 在不同变量上取值，单凭格指标无法恢复这份权重，例如 \(\Lambda(2)=\log2,\ \Lambda(66)=0\)。以上为书面推导。配套程序在 128 个前缀上按实际次序生成每一个胞，独立以三维余子式核验 8,192 次分母，并比较两种角度算法。[Gram 亏量的单侧传递与解析输入](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7369913243)

[OmegaMath 的两个矩阵等式](OmegaCentralBlock.lean)使用钉版 3c2b40898227cb21e1bb59aaa3060dec83c488d8 的整数三阶矩阵乘法。将该文件编译到严格库的搜索路径后，用[空核重放入口](ReplayCentralBlock.lean)只装载这两个根，共 62 个传递声明、0 个公理。[复算程序](polar-order.py)只依赖 Python 标准库。极分解、连续升元、整格商和无穷尾和均为上述书面证明。
