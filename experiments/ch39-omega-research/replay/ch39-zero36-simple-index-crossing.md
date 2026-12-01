# 第 36 枚高度的二倍角只向上过零一次

取第 36 枚实际高度为路径起点，第 35 枚为固定规范参考，磁绕数为 75。沿原来向平滑计数中点上升的高度路径，二倍角 Wilson 核在 $(114.3204780,114.3204784)$ 中恰有一个奇异高度 $T_*$。两个有理端点把它夹到

$$
114.3204781910454568547174<T_*<114.3204781910454568547175.
$$

区间宽 $10^{-22}$。零特征值重数为一，向上谱流为 $+1$。二倍角的手征净指数从 $3$ 变为 $2$，所以四个倍角的指数从 $(3,3,0,1)$ 变为 $(3,2,0,1)$。从第 36 枚实际高度一直到 $114.3204786$，每个反馈强度 $t\in[0,1]$ 在原参数盒 $[-0.435,-0.427]\times[28.51,28.76]$ 内都有唯一且连续的规范根。原书四问仍开放。 [原高度路径和规范盒](ch39-zero36-magnetic-height-crossings.md)

## 固定正交补与导数

设 $H(T)$ 是完整 Hermitian Wilson 核，$S(T)=G^{-1}+K(T)$ 是将未改边端点消去后的 $1036$ 阶 Schur 块。自由 Green 压缩 $G$ 在固定公开包上由全部 $13^4$ 个 Fourier 纤维重建。程序按区间乘法计算自由符号的平方并逐纤维确认 $\|H_0^{-1}\|_2<10$。这个写法容纳总正弦的球横跨零。原模型的自由 Schur 块负、正惯性各为 $518$。 [完整核与压缩的惯性关系](ch39-free-torus-magnetic-cover.md)

在 $c=114.3204785$ 取原右侧失败格使用的近零试探列并归一化为 $v$，在整个闭窗 $J=[114.3204780,114.3204784]$ 固定该列。令 $P=I-vv^*$，写成

$$
S=\begin{pmatrix}a&b^*\\b&D\end{pmatrix},
\qquad a=v^*Sv,\quad b=PSv,\quad D=PSP|_{v^\perp}.
$$

在中心，先以原回放的整数 Gram 与特征方程残差包围按序谱。移去两个非对角块的扰动范数为 $\|b(c)\|_2$。Weyl 界把其中 $520$ 个负值和 $515$ 个正值与中心的小标量 $a(c)$ 隔开。这 $1035$ 个值全属于 $D(c)$。对全窗扣去 $\sup_J |T-c|\cdot\|S'\|_2$ 后，$D$ 在 $J$ 上的负、正惯性恒为 $(520,515)$，离零距离严格大于 $d=0.01244$。

令 $L$、$C$ 分别为二倍角路径上的 $\|S'\|_2$、$\|S''\|_2$ 上界。程序用每个站点两端的改边速度和平方速度验证 $L<1172$、$C<192172$。设 $\delta=T-c$，$h=5\times10^{-7}$。取固定响应试探 $w\in v^\perp$，用 Arb 包围 $e=\|b'(c)-D(c)w\|_2$。由 Taylor 余项及 $D$ 的谱隙，

$$
\begin{aligned}
\|D(T)^{-1}b(T)-\delta w\|_2
&\le E=\frac{\|b(c)\|_2+h e+h^2(C/2+L\|w\|_2)}{d},\\
\big|\operatorname{Re} b'(T)^*D(T)^{-1}b(T)\big|
&\le h|\operatorname{Re}b'(c)^*w|+h^2C\|w\|_2
   +(\|b'(c)\|_2+hC)E .
\end{aligned}
$$

第一式来自对 $b(T)-D(T)\delta w$ 加减 $\delta b'(c)$ 和 $D(c)\delta w$。第二式利用固定响应与 $b'(c)$ 的配对，把变化部分用范数包住。写 $F=a-b^*D^{-1}b$，直接求导得

$$
F'=a'-2\operatorname{Re} b'^*D^{-1}b
     +b^*D^{-1}D'D^{-1}b.
$$

首项用 $a'(c)\pm hC$，末项的绝对值用 $L(h\|w\|_2+E)^2$。复算以同一个 $v$ 和 $w$ 在 $J$ 上验证 $1<F'<1.30$。

## 窄窗端点和完整核的谱流

固定包提供 Hermitian 近似逆 $X$，通过区间残差认证 $\|G^{-1}-X\|_2<10^{-9}$。令 $R=I-GX$，则 $\|R\|_2<10^{-8}$。对端点试探向量用 192 位 Arb 计算 $X(I+R+R^2)$ 的作用。精确恒等式

$$
G^{-1}-X(I+R+R^2)=(G^{-1}-X)R^2
$$

把剩余的算子范数误差压到 $10^{-25}$ 以下。

在每个有理端点取 $q=v-y$，其中 $y\in v^\perp$ 是数值解投影所得的试探。令 $r=PSq$，则

$$
F=q^*Sq-r^*D^{-1}r,\qquad
|F-q^*Sq|\le\|r\|_2^2/d.
$$

此式可由 $r=b-Dy$ 展开。复算把逆的剩余误差同时计入 $q^*Sq$ 和 $\|r\|_2$，在窄窗左端认证 $F<0$，在右端认证 $F>0$。全窗导数严格为正，因此这个根在整个 $J$ 内唯一。

两次消元都是随 $T$ 光滑的可逆合同，先消去未改边端点，再消去 $D$。在 $T_*$ 处，标量零模给出完整 Wilson 核的一个核向量 $u$。对合同求导后夹在 $u$ 上，含有 $H(T_*)u$ 的两项为零，留下 $u^*H'(T_*)u=F'(T_*)>0$。简单本征值的导数为这一值除以 $\|u\|_2^2$。负惯性因此减少一。本次回放复核了 $[114.3204780,114.3204786]$ 上首角、三倍角和四倍角的固定指数以及二倍角的右侧失败格。实际高度起点至原窗左端的磁覆盖沿用前证书。 [此前的闭格覆盖](ch39-zero36-magnetic-height-crossings.md#统一的-schur-扰动界)

## 复算

在本工作树根目录运行下列命令。参数依次为固定公开包的解压目录和既有规范邻域证书。使用 Python 3.12、NumPy 2.5.4、python-flint 0.9.0，BLAS 和 FLINT 各一线程。程序先核对依赖摘要和规范证书，在磁端复用原回放的闭格谱证书。成功时以 JSONL 给出有理端点、端点符号、谱隙、导数界、闭格覆盖和规范盒。 [固定公开包](https://github.com/the-omega-institute/trureturing-experiments/blob/fcb5c88f840f89138ca3ed7ab9a12858fc331fbd/experiments/ch39-omega-research/ch39-omega-math-replay.zip) · [复算源](ch39-zero36-simple-index-crossing.py)

~~~sh
python3 -B \
  .cache/ch39-experiments-public/experiments/ch39-omega-research/replay/ch39-zero36-simple-index-crossing.py \
  .cache/ch39-zero36-small-magnetic-winding.zCyBXxbH/fcb5c88f \
  .cache/ch39-zero36-small-magnetic-winding.zCyBXxbH/gauge.json
~~~
