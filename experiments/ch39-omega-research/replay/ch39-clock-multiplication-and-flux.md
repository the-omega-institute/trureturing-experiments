# 两只钟的字符相乘能选取哪些通量

设 $h:C\to E$ 为原两钟纵向曲面的全纯三盖，$A=\widehat E$ 为横向钟参数椭圆曲线。令 $p:C\times A\to C,\ q:C\times A\to A$，在给定乘积复结构上考虑单一物质规范线
$$
L=P_h\otimes p^*M\otimes q^*N,\qquad P_h=(h,\mathrm{id})^*\mathcal P,\qquad \deg M=m,\quad\deg N=n .
$$
这里的群律作用于规范因子，自旋线另行张量。若把整个纵向线丛类 $[L_y]$ 要求为横向参数 $y$ 的群同态，则 $M$ 必须全纯平凡。该条件既令纵向通量 $m=0$，也去掉了残余的纵向平坦因子，横向次数 $n$ 仍自由。若把群律提升为整个线丛族的严格乘法，则还必须有 $n=0$。[纵向 Wilson 字符与切片度数](ch39-saddle-longitudinal-holonomy.md)

| 对物质规范线施加的全纯条件 | 纵向线 $M$ | 横向线 $N$ | 紧 Kähler 单场鞍点中允许的 $n$ |
| --- | --- | --- | --- |
| 逐参数 $[L_{y+z}]=[L_y]+[L_z]$ | $\mathcal O_C$ | 任意 | 任意非零整数 |
| 全族具有严格的乘法同构 | $\mathcal O_C$ | 任意零次线，平坦因子自由 | 无 |
| 全族的乘法同构可带仅依赖 $y,z$ 的标量线 | $\mathcal O_C$ | 任意 | 任意非零整数 |
| 仅要求归一化的 $[L_y]-[L_0]$ 相加 | 任意 | 任意 | 任意非零整数，$m$ 仍自由 |

## 零参数处的单位

规一化庞加莱线在零截面上平凡，且 $\mathcal P_{y+z}\simeq\mathcal P_y\otimes\mathcal P_z$。在纵切片 $C_y$ 上，$N_y$ 只给一个常数一维因子，因此 $[L_y]=[M]+h^*[\mathcal P_y]$。把 $y=z=0$ 代入逐参数群律，立刻得到 $[M]=0$。反过来，$M\simeq\mathcal O_C$ 时上述庞加莱相加式给出群律。如果只要求每条切片线有某个平坦酉代表，条件仅是 $m=0$，其中非平凡 $M\in\operatorname{Pic}^0(C)$ 会把整个字符族平移，使零参数处的字符变成 $M$。减去零参数的值总会恢复 $y\mapsto h^*\mathcal P_y$，故对任意 $M,N$ 都得到相对群律。此前已知的三盖使这个横向椭圆字符族忠实。[三盖的字符嵌入](ch39-saddle-longitudinal-holonomy.md)

## 两参数上的乘法缺陷

在 $C\times A\times A$ 上令 $a(x,y,z)=(x,y+z)$，$\pi_1(x,y,z)=(x,y)$，$\pi_2(x,y,z)=(x,z)$，$r(x,y,z)=(y,z)$，$p_C(x,y,z)=x$。定义
$$
\Delta L=a^*L\otimes(\pi_1^*L\otimes\pi_2^*L)^{-1}.
$$
在 $A^2$ 上令 $s(y,z)=y+z$，$u_1,u_2$ 为投影。将原点的一维纤维 $N_0$ 刚性化，令
$$
B_N=s^*N\otimes u_1^*N^{-1}\otimes u_2^*N^{-1}.
$$
按已选刚性化略去常数线，庞加莱线的双可加性给
$$
\Delta L\simeq p_C^*(M^{-1})\otimes r^*B_N .
$$
在任何固定 $(y,z)$ 的切片上限制，左边的全纯类是 $[M^{-1}]$。所以存在一个仅来自 $A^2$ 的标量缺陷线，当且仅当 $M$ 平凡。这时标量线就是 $B_N$。其类也唯一，因为把 $r^*B_N$ 限制到任意 $\{x\}\times A^2$ 就恢复 $B_N$。三次相加时，两种括号次序所得标量线有自然同构
$$
B_N(y,z)\otimes B_N(y+z,w)
 \simeq B_N(z,w)\otimes B_N(y,z+w).
$$
两边都由 $N_{y+z+w}$ 除去 $N_y\otimes N_z\otimes N_w$ 得到。虽然每个固定参数对的标量空间是一维，全参数上的这条线可以有非零陈类。

给 $A$ 取正定向的周期一坐标，面积一类为 $dy_1\wedge dy_2$。直接拉回椭圆加法得
$$
c_1(B_N)=n(dy_1\wedge dz_2-dy_2\wedge dz_1),\qquad
c_1(\Delta L)=-p_C^*c_1(M)+r^*c_1(B_N).
$$
两参数分别绕第一周期和第二周期时，相应乘积环面上的第一陈数为 $n$。交换两周期，按 $y$ 在前、$z$ 在后的积定向读得 $-n$。沿对角 $y=z$ 限制的次数为 $2n$。特别地，两个单位通量已经给出原始整数障碍。平方定理同时说明 $B_N$ 在每个变量中是乘法线，且其刚性化同构类只依赖 $n$。写 $N=\mathcal O_A(n[0])\otimes D$，则平坦线 $D\in\operatorname{Pic}^0(A)$ 对 $B_N$ 的贡献平凡。也可用平坦字符描述 $D$，提升沿两条参数周期相加时的平行移动就是两个字符值的积。[归一化庞加莱线与椭圆加法](ch39-three-mode-kaehler-gravity-obstruction.md)

因此严格同构 $a^*L\simeq\pi_1^*L\otimes\pi_2^*L$ 迫使 $M$ 平凡且 $n=0$。这两个条件也充分。规一化庞加莱线有相干的乘法结构，零次 $N$ 刚性化后可取其平坦字符的相干乘法，二者张量即得有单位、满足结合律的全族乘法。非平凡纵向平线在第一陈类中不可见，但能在 $y=z=0$ 的切片中检测。横向平线则始终允许。

## 实际联络的相对字符

固定 $\kappa>0,\Lambda<0$ 的紧欧氏 Kähler 单场鞍点要求 $n\ne0$。已证每个容许通量的调和实曲率 $F$ 唯一，限制到原纵切片满足
$$
F_y=2\pi\left(m+\frac{J_h-3}{n}\right)\sigma,\qquad
h^*\tau=J_h\sigma .
$$
这里 $\sigma$ 是纵向面积一的常曲率面积形式，$\tau$ 是椭圆的面积一平移不变形式。$J_h$ 在分歧点为零、平均为三，故 $F_y$ 与 $y$ 无关且对任意允许的 $m,n$ 都不恒为零。[全部 Kähler 鞍点上的切片曲率与局部和乐](ch39-saddle-longitudinal-holonomy.md)

给任一纵向闭环 $\ell$ 记 $H_y(\ell)$ 为这个实际联络的规范和乐。$L_y\otimes L_0^{-1}$ 的诱导联络曲率是 $F_y-F_0=0$，其全纯类为 $h^*\mathcal P_y$，故它的酉字符就是 $y\circ h_*$。于是
$$
\frac{H_y(\ell)}{H_0(\ell)}=y(h_*[\ell]),\qquad
H_{y+z}(\ell)=\frac{H_y(\ell)H_z(\ell)}{H_0(\ell)} .
$$
这一相对群律对所有允许的 $m,n$ 和平坦规范选择成立。若要求对所有纵向闭环都有绝对群律，则令 $y=z=0$ 已迫使 $H_0(\ell)=1$。分歧曲率产生非平凡的可收缩小环和乐，排除了这种要求。

同样，对于 $m=0,M=\mathcal O_C$ 的鞍点，全纯缺陷线虽然是从参数空间拉回的 $B_N$，实际诱导联络的曲率却含有纵向分量。把上面的 $\tau$ 取作平移不变坐标面积形式，在 $C\times A^2$ 有
$$
\frac{\Delta F}{2\pi}
=-p_C^*\frac{F_0}{2\pi}
+n\,r^*(dy_1\wedge dz_2-dy_2\wedge dz_1).
$$
这由剪切曲率中混合项对 $y,z$ 的线性和纵向项的重复相减得到。因此实际联络的缺陷不能只由 $(y,z)$ 上的标量联络吸收。若不施加引力方程，$M=\mathcal O_C$ 时可给归一化 $P_h$ 取标准纯混合联络，给 $N$ 取平移不变曲率的 Chern 联络，此时带参数标量缺陷的相乘确可与联络相容。若还取 $n=0$，平坦 $N$ 也允许严格的联络相乘。

## 三份零模所需的附加条件

在未归一化的**纵向全纯类**上施加单位与群律，或者只允许全族相乘有参数标量线缺陷，都直接迫使 $M\simeq\mathcal O_C$。此处没有预先指定手征指标。与单场鞍点条件 $n\ne0$ 联用时，$I=3-mn=3$。沿用已证的经典作用 $S=(4\pi^2/e^2)\sqrt{(3-mn)^2+bn^2}$、$b>0$，条件内最低值恰由 $n=\pm1$ 达到，两支的物理正负核均为 $(3,0)$。若要求严格的全族乘法，则 $n=0$ 同时成立，与单场鞍点条件冲突。[作用排序](ch39-three-mode-flux-saddle-action.md) · [三盖完整手征核](ch39-three-cover-spin-fourier-support.md)

在原壳图上，两只钟赋予闭流整数绕数 $\chi(k)$，$y\mapsto\exp(2\pi i\langle y,\chi(k)\rangle)$ 按参数相加就是字符相乘。给固定边背景乘上这些钟角色后，除以零钟参数的背景和乐仍精确实现同一群律。把该图上相对关系提升为整条纵向全纯线族的绝对单位条件，是额外的连续延拓要求。原有限回路的相对群律本身兼容全部允许的通量，故三份零模的作用选择依赖这个附加要求。[原有限壳的钟角色](ch39-shell-hodge-clock-plane.md) · [原曲面与连续延拓的输入](ch39-shell-oriented-symmetric-square.md)

在本目录运行标准库复算，可核对两个有向交叉陈数、对角限制及三次相加的结合式。

~~~sh
python3 -ISB ch39-clock-multiplication-and-flux.py
~~~

[精确复算脚本](ch39-clock-multiplication-and-flux.py)

