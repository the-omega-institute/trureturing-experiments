# 用三个中间门检验 Hopf 输运的单比特接口

[第 39 章的数值检验 #8450](https://github.com/the-omega-institute/trureturing-books/issues/8450) 要求比较同一操作下的几何模型和标准量子过程。先输运再沿原路返回的两拍实验可以用带记忆的泡利误差复现。本实验保持正反输运装置固定，在中途加入已知旋转。正向装置只向中间门暴露一个量子比特。门在正向装置之后选定，只作用于这个比特。反向装置没有额外的门选择输入，前后装置可以共用任意量子记忆。[两拍实验](ch39-hopf-holonomy-channel.md) · [标准量子超信道的实现定理](https://arxiv.org/abs/0804.0180)

## 几何模型的结果

对单位四元数输运 $T(q)=LqR^{-1}$，让中间门在代表元上以左乘 $g$ 实现，保留相位直到逆输运。直接代入得到 $T^{-1}(gT(q))=(L^{-1}gL)q$。所以在扣除正向旋转 $L$ 的坐标中，中间门的左乘旋转会完整出现在最终 Hopf 读数。制备时的均匀相位使单拍暴露射线的平均 Bloch 向量收缩 $c$ 倍。选三个门 $I,P,U=(I+iP)/\sqrt2$，其中 $P$ 是任一泡利矩阵。三门在各自目标通道下的层析 Choi 保真度都为 $1$。这里的保真度可由纯态的完备层析数据求得。几何计算本身只涉及单原胞输入和输出。

左乘提升是模型假设。若门实际作用为 $q\mapsto gq s$，其中 $s\in\{\exp(it)\}$，它与左乘在中间给出相同的 Hopf 读数，逆输运后却会多出右因子 $R^{-1}sR$。例如在直角三角形上，中间的 $q\mapsto qi$ 给出同一个恒等射线门，逆输运后把所有初始纯射线送到对跖点，回返概率由 $1$ 变为 $0$。中间射线层析只能校准可见旋转，完整回返依赖所选提升。

## 标准量子过程的结果

在同一坐标中，设正向装置的等距表示 $V$ 把输入送入可见的中间比特和记忆，反向装置的等距表示为 $W$。最终环境随后取迹。设

$$A=WV,\qquad B=W(P\otimes I)V,\qquad
C=W(U\otimes I)V=(A+iB)/\sqrt2.$$

令 $\mathcal E_{\rm mid}$ 为把记忆取迹后测到的中间通道。测量 $P$ 的两个本征态，得到其收缩系数 $c_P=\tfrac12\operatorname{Tr}[P\mathcal E_{\rm mid}(P)]$，它等于归一化 Hilbert–Schmidt 内积 $\langle AP,B\rangle=\tfrac12\operatorname{Tr}[(AP)^\dagger B]$。这个等式使用 $W^\dagger W=I$，对任意记忆维数成立。

若前两种选择的末端通道恰为 $I$ 与 $P$，它们的 Choi 矩阵秩都是一。于是 $A=I\otimes a$、$B=P\otimes b$，其中 $a,b$ 是单位环境向量。前一内积等式给出 $\langle a,b\rangle=c_P\in\mathbb R$。因此

$$C=U\otimes(a+b)/2+U^\dagger\otimes(a-b)/2.$$

两个环境向量正交，平方范数为 $(1+c_P)/2$ 与 $(1-c_P)/2$。取迹后得到两种共轭旋转的概率混合。因为 $\operatorname{Tr}(U^\dagger U^\dagger)=0$，目标 $U$ 的平方 Choi 保真度恰为 $(1+c_P)/2$。保留相同泡利误差标签的标准量子过程达到这个值，也使另外两个门恰好通过校准。

| 三角形 | 单拍 $c_P$ | 几何通道的目标保真度 | 标准量子过程在两门精确校准时的目标保真度 |
| --- | --- | --- | --- |
| $1,(3+4i)/5,(3+4j)/5$ | $15/17$ | $1$ | $16/17$ |
| $1,i,j$ | $0$ | $1$ | $1/2$ |

## 校准误差

设 $I,P$ 两个末端 Choi 保真度分别至少为 $1-\epsilon_0,1-\epsilon_1$，记 $\delta=\sqrt{\epsilon_0}+\sqrt{\epsilon_1}$。使用归一化 Hilbert–Schmidt 范数。把 $A,B$ 正交投影到形如 $I\otimes a,P\otimes b$ 的子空间，得到 $\|a\|,\|b\|\le1$，两项残差分别至多为 $\sqrt{\epsilon_0},\sqrt{\epsilon_1}$。比较 $\langle AP,B\rangle$ 与 $\langle a,b\rangle$ 可得两者之差的绝对值至多为 $\delta$。

将 $C_0=(I\otimes a+iP\otimes b)/\sqrt2$ 投影到形如 $U\otimes d$ 的子空间，投影平方范数为 $\|(a+b)/2\|^2\le (1+c_P+\delta)/2$。同时 $\|C_0\|\le1$ 且 $\|C-C_0\|\le\delta/\sqrt2$。比较两个投影的平方范数，得到

$$F_U\le \frac{1+c_P}{2}+\left(\frac12+\sqrt2\right)\delta+\frac{\delta^2}{2}
     \le \frac{1+c_P}{2}+2\delta+\frac{\delta^2}{2}.$$

用直角三角形时，若实测 $c_P\le1/100$，并且两个校准保真度各至少为 $399/400$，第三门保真度至多为 $71/100$。门的单比特接口、随机选择和校准范围是物理协议的一部分。台架结果需核对这些条件，并对三个保真度和 $c_P$ 给出实验置信界。

若实际中间门与相应理想通道的半钻石距离至多为 $\xi_G$，任意固定前后装置下，最终的单项目标保真度与理想门情形相差至多 $\xi_G$。应用上式时，把两个校准保真度的实测下界各减 $\xi_I,\xi_P$，再将算出的第三门上界加 $\xi_U$。这个修正来自含参考系和量子记忆的迹距离收缩。

## 只校准恒等门时的原生门词

记 $U=\alpha I+i\beta P$，其中 $\alpha,\beta$ 为实数且 $\alpha^2+\beta^2=1$。只要求恒等回返精确，即 $A=I\otimes a$、$\|a\|=1$。写 $M=A^\dagger B=\mathcal E_{\rm mid}^*(P)=tI+cP+xQ+yS$，其中 $P,Q,S$ 取正交的泡利轴。把 $B$ 分解为 $M\otimes a+B_\perp$。沿环境方向 $a$ 的目标 Choi 振幅为 $\alpha^2+\beta^2c+i\alpha\beta t$。正交部分投影前的平方范数为 $\beta^2(1-t^2-c^2-x^2-y^2)$。两项相加给出

$$F_U\le 1-\alpha^2\beta^2(1-c)^2-\beta^4t^2-\beta^2(x^2+y^2).$$

只测 $c$ 已足以给出上界。若 $M=cP$ 且 $|c|<1$，则 $((P\otimes I)V-cVP)/\sqrt{1-c^2}$ 是与 $V$ 值域正交的等距映射。取固定的 $W$，将这两个子空间分别映到 $I\otimes a$ 和 $U\otimes b$，其中 $b\perp a$，便取到上界。必要时扩大输出环境即可将 $W$ 等距延拓。若 $|c|=1$，正交部分消失。

在直角三角形上，取 $u=(1+i+j+k)/2$，即 $\alpha=1/2,\ \beta=\sqrt3/2$，$P$ 沿体对角轴。正向标架中的门为 $(1-i+j+k)/2$。按书中 §39.11 的编号，二步词 $0,63$ 实现带符号恒等，$0,55$ 实现此纯左乘。把两个词各作为一次独立的单比特操作，前后装置与记忆在两脉冲之间不插入操作。几何左乘模型预测目标 Choi 保真度为 $1$。标准装置在 $c=0$ 时的上界为 $13/16$。

误差版令 $\epsilon$ 为恒等回返的 Choi 不保真度，$\gamma=\|M\|_{\rm HS}$ 为整个压缩泡利算符的归一化范数。把 $A$ 近似为 $I\otimes a'$，其中 $a'$ 为单位向量，残差 $\eta\le\sqrt{2\epsilon}$。于是 $\|(I\otimes a')^\dagger B\|_{\rm HS}\le\eta+\gamma$。沿 $a'$ 的振幅至多 $\alpha^2+|\beta|(\eta+\gamma)$，正交部分的投影范数至多 $|\beta|$，另加原残差 $|\alpha|\eta$。因此

$$F_U\le\left(\sqrt{(\alpha^2+|\beta|(\eta+\gamma))^2+\beta^2}+|\alpha|\eta\right)^2.$$

若 $\epsilon\le 1/10000$ 且 $\gamma\le 1/100$，则上述体对角门的上界小于 $17/20$。

## 复算

~~~sh
python3 -B experiments/ch39-omega-research/replay/ch39-hopf-midpoint-witness.py
~~~

程序用有理算术核对两个三角形的几何输运、中途门的 Hopf 输出、标准量子对照的 Choi 保真度、两段原生门词和误差界数值。一般量子记忆上界由上面的等距表示推导给出。
