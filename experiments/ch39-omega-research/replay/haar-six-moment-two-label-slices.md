# 八枚标签再加两枚：已经排除的几类位置（Haar 六次矩）

本文接着 `haar-six-moment-remaining-maps.md`。那里判定了两枚新增标签由 $96$ 个映射联系的情形；这里不假设两枚标签之间有任何关系，证明几类位置上没有律。本文由一位作者写成。第二位读者以找错为目的，把第 1 至 5 节每一步从头重推，并另写程序核对，结论是四条命题都成立；复核在 `haar-six-moment-two-label-slices-review.md`。它指出的十处表述问题已在本文改正（第 9 节），改动处标了“按复核改”或“按复核补”。没有形式化。

证据标记：〔推导〕书面推导；〔精确〕整数或有理数运算的程序核对；〔引〕引用已归档的结果。

## 0 结论

八枚旧标签是 $U=\lbrace(1\pm\mathbf i\pm\mathbf j\pm\mathbf k)/2\rbrace$（只看射线）。两侧再加入同样的两枚标签 $g,h$，它们是任意非零实四元数。律是十枚标签的有序对上的实函数 $p$，对每个六次单项式 $m$ 满足

$$\sum_{x,y}p(x,y)\,\frac{m(x\bar y)}{|x\bar y|^6}=\int m ,$$

共 $84$ 个方程，右边是单位球面上的 Haar 平均。权可以带符号，不要求对称。〔按复核改：原稿没有写出方程〕

已经归档的结果： $g,h$ 取模方为 $2$ 的十二条射线里不同组的两条时有律，这样的无序对共 $48$ 对。**没有回答的问题是：除了这 $48$ 对，是否总没有律。** 它没有证明，也没有找到反例。下面四件事已经证明，每一步都有手算或精确计算〔按复核改：原稿写“每一步都有手算”〕；本文没有写出的手算在复核里。

1. **只加一枚标签**：对一切非零实 $g$， $U\cup\lbrace g\rbrace$ 上没有律。〔推导〕
2. **一枚标签在 Hurwitz 射线上，或两枚同射线**：都没有律。其中“$g\in V=\lbrace1,\mathbf i,\mathbf j,\mathbf k\rbrace$、 $h$ 任意”用的是三次型 $x_1x_2x_3$（第 3 节）。〔推导〕〔精确〕
3. **有限群切片**：若 $g,h$ 同在一个包含 $T$ 的有限旋转群里，则有律当且仅当 $\lbrace g,h\rbrace$ 是那 $48$ 对之一，也就是 $\lbrace g,h\rbrace\subset O\setminus T$ 且 $gK\ne hK$。〔推导〕〔精确〕
4. **十六条线**：取 $s=\pm\mathbf i\pm\mathbf j\pm\mathbf k$（差一个符号的算同一个，共四个）， $w\in V$。 $g,h$ 各在十六条线 $(\mathbb R+\mathbb Rs)w$ 中的任一条上（两条线可以不同），都没有律。〔推导〕〔精确〕

这四件事都与 $48$ 对有律的事实相符。对有理标签的含义：一枚取 $1,\mathbf i,\mathbf j,\mathbf k$ 之一、另一枚任意时没有律；两枚都在十六条线上时没有律，而这些线上有无穷多个有理单位点，例如 $(1+4\mathbf i+4\mathbf j+4\mathbf k)/7$。没有结清的是 $g,h$ 都不在 $T$ 上、也不同射线的其余位置；其中由 $h=v_1gv_2$ 或由 $96$ 个映射联系的各对已经归档判定。〔按复核改：原稿说“剩下的正是一般位置”〕

只有计算证据的部分：

- $\mathbb F_7,\mathbb F_{11},\mathbb F_{13}$ 上枚举全部有序射线对，有律的恰是 $48$ 对的 $96$ 个有序约化。〔精确，`recheck.py` 第 F 段〕它只是证据，不推出实数上的结论。
- 小整数射线的普查：坐标绝对值不超过 $2$ 的 $33670$ 对、不超过 $3$ 的 $613278$ 对，有律的都只有那 $48$ 对。〔引：`haar-six-moment-twelve-maps.md` 与 `haar-six-moment-remaining-maps-review.md`〕
- 公分母不超过 $16$ 的有理单位四元数（$4316$ 条射线、 $828672$ 对）没有一对有律。〔引：`two-label-sixth-moment-certificate.py`〕

没做成的：一般实位置的证明；有理单位标签的完整证明。

```text
  已证的切片与它们怎样拼起来（箭头上写用到的东西）

  [归档的结论：h = v1 g v2 无律]  --补零-->  [一枚标签：无律]  <--补零--  [g = 1、h 任意：无律]
                                                  |
                         g 在 U 或 g、h 同射线：地址集合不变
                                                  v
  [g 在 U；g、h 同射线]  ------------------> 无律
  [g 在 V]  --右平移到 g=1；解耦恒等式；S = R*x1x2x3-->
        h 必须让 x1x2x3 在 h 与 8 个 h*cbar 上为零 --手算或精确枚举--> h 是 12 条模方 2 射线
        --维数计数（或有限群切片）--> 无律
  [有限群切片：g,h 同在 O 或同在 I]  --傅里叶反演--> 有律 <=> 地址取遍该群：O 上恰是 48 对，I 上没有
  [十六条线：g,h 各在一条线上]  --解耦恒等式 + 2x2 配对秩 2--> 无律
  [其余位置]  --> 没有证明；证据：F_p 普查、小整数普查、有理单位普查
```

## 1 记号与三条基本事实

四元数 $q=x_0+x_1\mathbf i+x_2\mathbf j+x_3\mathbf k$。 $V=\lbrace1,\mathbf i,\mathbf j,\mathbf k\rbrace$， $U=\lbrace(1\pm\mathbf i\pm\mathbf j\pm\mathbf k)/2\rbrace$， $T=V\cup U$ 是十二条 Hurwitz 射线，也就是四面体旋转群。 $K=V$ 作为旋转是 Klein 四元群。 $O=T\cup N_2$， $N_2$ 是十二条模方为 $2$ 的射线 $(\pm1,\pm1,0,0)$ 及其坐标置换。

标签集合 $\Lambda=U\cup\lbrace g,h\rbrace$。有序对 $(x,y)$ 的**地址**是射线 $x\bar y$；作为旋转是 $\rho(x)\rho(y)^{-1}$。律是 $\Lambda^2$ 上的实函数 $p$，满足第 0 节的 $84$ 个方程。

**事实 1（对称化与地址形式）。** 若 $p$ 是律， $p'(x,y)=p(y,x)$ 也是律，因为 $y\bar x=\overline{x\bar y}$，而 Haar 测度在 $q\mapsto\bar q$ 下不变。所以可以设 $p$ 对称。这时满足 $F(\bar q)=-F(q)$ 的六次型两边都是 $0$，只剩 $F(\bar q)=F(q)$ 的 $50$ 个单项式（$x_0$ 的次数为偶数）。于是：有律，当且仅当 $50$ 维空间里的 Haar 泛函落在各地址处的求值泛函（除以 $|a|^6$）张成的子空间里。反过来，地址集合上满足这 $50$ 个方程的权 $w$，先换成 $\tfrac12\bigl(w(a)+w(\bar a)\bigr)$（标签集合的地址集合在 $q\mapsto\bar q$ 下封闭），就满足全部 $84$ 个方程，再由某个 $p$ 给出：每个地址选一对标签，把权放上去即可。〔推导〕〔按复核改：原稿少了取平均这半句〕`recheck.py` 的律判定就是这个秩比较，正对照（$48$ 对之一）与负对照都在 B 段。〔精确〕

**事实 2（补零）。** 若 $\Lambda$ 的地址集合含于 $\Lambda'$ 的地址集合，则 $\Lambda$ 上有律推出 $\Lambda'$ 上有律（多出的对给权 $0$）。所以“无律”传给地址更少的标签集合，“有律”传给地址更多的标签集合。〔推导〕

**事实 3（解耦恒等式）。** 记 $\mathcal C$ 为满足 $A(\bar q)=-A(q)$ 的三次型，共 $13$ 维（单项式 $x_0^2x_m$ 与 $x_1,x_2,x_3$ 的全部三次单项式）。对标签 $x$ 记 $\mathcal A_x=\lbrace A\in\mathcal C: A(x\bar c)=0,\ c\in U\rbrace$，维数至少 $13-8=5$。若 $\Lambda=U\cup\lbrace g,h\rbrace$ 上有律（不必对称），则存在实数 $x_t$（$t$ 取 $T\setminus\lbrace1\rbrace$ 在 $q\mapsto\bar q$ 下的七个轨道，即 $\mathbf i,\mathbf j,\mathbf k$ 与 $U$ 里的四对）与 $\lambda$，〔按复核改：原稿称“七个共轭类”，并要求律对称〕使对一切 $A\in\mathcal A_g$、 $B\in\mathcal A_h$，

$$\int AB\,dq=\sum_{t}x_t\,A(t)B(t)+\lambda\,A(P)B(P),\qquad P=g\bar h .$$

理由：取 $F=AB$，把律的方程用在 $F$ 上， $\lambda=\bigl(p(g,h)+p(h,g)\bigr)/|P|^6$。 $F$ 在 $g\bar c$、 $c\bar g$、 $h\bar c$、 $c\bar h$ 上为零（$A(\bar q)=-A(q)$，所以 $A$ 在 $q$ 处为零也在 $\bar q$ 处为零）。 $x\bar x$ 与 $1$ 同射线，而 $A(1)=0$。剩下的地址只有 $U\bar U=T$ 与 $g\bar h,h\bar g$。〔推导〕$\mathcal C$ 上的 Haar 配对矩阵 $H$ 正定：非零的三次型在球面上不恒为零。〔推导〕〔精确，A 段〕

## 2 只加一枚标签

**命题 1。** 对一切非零实 $g$， $U\cup\lbrace g\rbrace$ 上没有律。

证明： $U\cup\lbrace g\rbrace\subset U\cup\lbrace g,\mathbf ig\rbrace$。归档说明 `haar-six-moment-involution-strata.md` 第 10 节的结论（$h=v_1gv_2$，取 $v_1=\mathbf i,v_2=1$）说后者对一切非零实 $g$ 没有律。由事实 2，前者也没有。〔推导〕（那条结论由归档说明自带的复算支持，这里直接引用。）〔按复核补〕也可以不引用它：下面命题 2 的 (iii) 取 $g=1$，就是 $U\cup\lbrace1,h\rbrace$ 对一切 $h\ne0$ 没有律，由事实 2， $U\cup\lbrace h\rbrace$ 也没有；(iii) 的证明没有用到命题 1。复核第 5 节另给出一个显式的证书。`recheck.py` B 段另对三个随机整数 $g$ 做了精确判定，结果一致。〔精确〕

## 3 一枚标签在 Hurwitz 射线上，或两枚同射线

**命题 2。** 下列情形都没有律：(i) $g\in U$（或 $h\in U$）；(ii) $g,h$ 同一射线；(iii) $g\in V$（或 $h\in V$）， $h$ 为任意非零实四元数。

(i)、(ii)： $g\in U$ 时，含 $g$ 的地址都已是含 $U$ 中同一标签的地址； $g=h$ 时多出的地址只有 $g\bar g\sim1\in T$。两种情形的地址集合都等于某个一枚标签集合的地址集合，由命题 1 无律。〔推导〕

(iii) 分四步。

1. **化到 $g=1$。** 全部标签同时右乘 $\bar v$，地址 $x\bar y$ 变成 $|v|^2x\bar y$，不变。 $U\bar v=U$（作为射线集合）。所以 $U\cup\lbrace v,h\rbrace$ 与 $U\cup\lbrace1,h\bar v\rbrace$ 的地址集合相同。〔推导〕〔精确，C 段〕
2. **解耦。** 设 $U\cup\lbrace1,h\rbrace$ 上有律。 $\mathcal A_1$ 是在 $U$ 的八条射线上为零的 $A\in\mathcal C$。令 $W=\lbrace B\in\mathcal A_h: B(\mathbf i)=B(\mathbf j)=B(\mathbf k)=B(h)=0\rbrace$，维数至少 $5-4=1$。对 $A\in\mathcal A_1$、 $B\in W$，事实 3 右边每一项都为零（$A$ 在 $U$ 的类与 $1$ 上为零， $B$ 在 $\mathbf i,\mathbf j,\mathbf k$ 与 $P=\bar h$ 上为零），所以 $\int AB=0$。于是 $W\subset\mathcal A_1^{\perp}=\operatorname{span}\lbrace k_u:u\in U\rbrace$， $k_u=H^{-1}\operatorname{ev}_u$ 是 $\mathcal C$ 的再生核。〔推导〕
3. **固定的一维空间。** $S=\lbrace B\in\operatorname{span}\lbrace k_u\rbrace: B(\mathbf i)=B(\mathbf j)=B(\mathbf k)=0\rbrace$ 是一维的，由 $x_1x_2x_3$ 张成。〔精确，C 段〕手算见复核第 2 节。所以 $W=\mathbb R\,x_1x_2x_3$： $x_1x_2x_3$ 在 $h$ 与八个 $h\bar c$ 上都为零。〔推导〕
4. **解出 $h$。** 每个条件是三个关于 $h$ 的线性式之积为零。对每种“每个条件挑一个线性式”的选法求零空间，全部 $3^9$ 种选法里， $19395$ 种只有零解， $288$ 种给出单条射线，没有更大的解空间，合起来恰是 $N_2$ 的十二条。〔精确，C 段〕〔按复核改〕手算见复核第 2 节。而 $h\in N_2$ 时地址集合是 $O$ 去掉 $hK$ 中的两条或三条（$hU\cup Uh^{-1}=(O\setminus T)\setminus hK$，再加上 $h$ 与 $\bar h$； $h$ 为纯虚时这两条是同一射线），不是整个 $O$，由第 4 节无律；C 段也对这十二个 $h$ 直接做了精确判定。〔推导〕〔精确〕〔按复核补〕更短的理由： $h\in N_2$ 时 $hU$ 是 $O\setminus T$ 里的两个陪集，每个陪集只给三个独立的求值，所以 $\dim\mathcal A_h\ge13-6=7$， $\dim W\ge3$，与 $W\subset S$、 $\dim S=1$ 矛盾。这样 (iii) 不需要第 4 节。

对照：把 $U$ 中一枚标签改错一处，第 4 步的解集就变了，`recheck.py` 报错。〔精确〕

## 4 有限群切片

这条线索不是本文作者提出的。作者以找错为目的逐条核对，没有发现问题；每条都配了精确核对。

把地址看成 $SO(3)$ 中的旋转。六次型在 $S^3$ 上的限制是次数 $0,2,4,6$ 的调和函数，对应 $SO(3)$ 上自旋 $l=0,1,2,3$ 的矩阵系数，维数 $1+9+25+49=84$。所以律就是地址集合上的实权 $w$，总和为 $1$，自旋 $1,2,3$ 的傅里叶系数 $\sum_a w(a)D^l(a)$ 全为零。〔推导〕

设 $\Gamma\supseteq T$ 是有限旋转群。按有限旋转群的经典分类（凭通行的陈述引用，没有查原文）， $\Gamma$ 只能是 $T$、 $O$ 或包含 $T$ 的两个二十面体群 $I,I'$； $I'$ 是 $I$ 在 $O\setminus T$ 中一个元共轭下的像，这个共轭属于问题的对称群，所以只需看 $I$。

- **(a)** $\Gamma=O$ 或 $I$：自旋 $1,2,3$ 限制到 $\Gamma$ 上，含 $\Gamma$ 的每个非平凡不可约表示，不含平凡表示。由有限群的傅里叶反演，满足条件的 $w$ 是常数 $1/|\Gamma|$，所以有律当且仅当地址取遍 $\Gamma$。〔推导〕(a) 等价于下面两件事，两件都精确核对：均匀权 $1/|\Gamma|$ 重现全部 $84$ 个 Haar 矩（平凡表示不出现）； $84\times|\Gamma|$ 的求值矩阵秩为 $|\Gamma|$（$O$ 在整数上模大素数验证； $I$ 在 $\mathbb Q(\sqrt5)$ 上精确求和，秩在 $\mathbb F_{1009}$ 上验证，模 $p$ 的秩是下界）。〔精确，D 段〕
- **(b)** $\Gamma=T$：自旋 $3$ 含平凡表示（$T$ 上平均 $U_6(\cos\tfrac\theta2)$ 得 $1$），与总和为 $1$ 矛盾，无律。〔推导〕〔精确，D 段〕
- **(c)** $\Gamma=O$， $g,h\in O\setminus T$： $gU\cup Ug^{-1}=(O\setminus T)\setminus gK$， $g\bar h\in T$。所以地址取遍 $O$ 当且仅当 $gK\ne hK$。 $66$ 对里 $48$ 对有律、 $18$ 对无律。 $h\in K$ 时只多出 $gK$ 中至多两条，无律。 $h\in U$ 时没有新地址， $gK$ 的四条都缺，无律〔按复核补〕。〔推导〕D 段对 $66$ 对逐一精确判定，并核对“地址取遍 $O$”与“$gK\ne hK$”一致。〔精确〕
- **(d)** $\Gamma=I$：地址至多 $12+16+16+2=46<60$ 条，无律。〔推导〕

## 5 十六条线

取 $s\in\lbrace \mathbf i+\mathbf j+\mathbf k,\ \mathbf i+\mathbf j-\mathbf k,\ \mathbf i-\mathbf j+\mathbf k,\ -\mathbf i+\mathbf j+\mathbf k\rbrace$， $L_s=\mathbb R+\mathbb Rs$。十六条线是 $L_sw$（$w\in V$）；程序的输出里把它们叫作 dg 线。

**命题 3。** 若 $g\in L_sw$、 $h\in L_{s'}w'$（$s,s'$ 可以不同），则没有律。

证明。

1. $s^2=-3$，所以 $L_s$ 对乘法封闭。对每个 $w\in V$、 $c\in U$， $w\bar c\in L_sw''$（某个 $w''\in V$）； $T$ 也落在四条线 $L_sV$ 上。〔精确，E 段〕于是 $g=xw$（$x\in L_s$）时， $g\bar c=x(w\bar c)\in L_sw''$： $g$ 的全部地址都在四条线 $L_sV$ 上。〔推导〕
2. 令 $\mathcal Y_s$ 为在四条线 $L_sV$ 上恒为零的 $A\in\mathcal C$。它是二维的，在 $T$ 上为零。〔精确，E 段；每条线取六个点，二元三次式在六点为零即恒为零〕所以 $\mathcal Y_s\subset\mathcal A_g$， $\mathcal Y_{s'}\subset\mathcal A_h$。〔按复核补〕显式写法：记 $s=e_1\mathbf i+e_2\mathbf j+e_3\mathbf k$，则

   $$\mathcal Y_s=\Bigl\lbrace\Bigl(\sum_mp_me_mx_m\Bigr)\Bigl(x_0^2+\sum_{m<n}e_me_nx_mx_n\Bigr):\ p_1+p_2+p_3=0\Bigr\rbrace .$$

   一次因子在 $L_s$ 上为零，二次因子在另外三条线上为零。
3. 由事实 3，对 $A\in\mathcal Y_s$、 $B\in\mathcal Y_{s'}$， $\int AB=\lambda A(P)B(P)$，右边作为双线性型秩至多为 $1$。而 Haar 配对 $\mathcal Y_s\times\mathcal Y_{s'}$ 对全部 $16$ 对 $(s,s')$ 秩都是 $2$。〔精确，E 段〕〔按复核补〕用上面的写法，参数 $(e,p)$ 与 $(e',p')$ 的两个三次型的配对是 $\tfrac1{192}\cdot2\,(e\cdot e')(p\cdot p')$； $e\cdot e'$ 是 $\pm3$ 或 $\pm1$， $p\cdot p'$ 在平面 $p_1+p_2+p_3=0$ 上正定，秩是 $2$。〔精确，`lines_form.py`〕矛盾。〔推导〕

一致性： $N_2$ 的射线都不在这十六条线上，与 $48$ 对有律相符。〔精确〕对照：把 $s$ 换成模方为 $2$ 的方向 $(0,1,1,0)$，第 1 步的核对失败。〔精确〕E 段还对两个随机整数对直接做了律判定。〔精确〕

这个切片是 $\mathbb P^3\times\mathbb P^3$ 里 $16\times16$ 块二维曲面的并。只把一枚标签放在线上时，同样的论证只给出“$\mathcal A_h\cap\ker\operatorname{ev}_P\subset\mathcal Y_s^{\perp}$”这个余维数约为 $4$ 的必要条件，作者没有把它解完。复核第 7 节用一个计算机辅助的证明做完了这一步：一枚标签在十六条线上、另一枚任意，就没有律。那条结论只有复核的人一个人推过、算过一遍，本文不采用，列在第 6 节。

## 6 没有采用与没有归档的部分

- **一枚标签在十六条线上、另一枚任意。** 复核第 7 节证明这时没有律。它同时包含命题 1、2、3。证明里有一步是程序给出的显式余因子（$471$ 项），没有短的手算，目前只有复核的人一个人推过、算过一遍。本文不把它列为结论；程序在 `review/p7_one_on_a_line.py`。
- **有理单位标签的 $11$-进筛选。** 作者另做过一条路线： $g,h$ 有理时，有实权的律就有 $\mathbb Q_{11}$ 上的律，于是可以按标签模 $11$ 的类型逐类排除。这条路线依赖一段很长的筛选程序，没有独立复算，也没有做完，程序与中间结果都没有归档，本文不引用它的任何结论。
- 作者试过而没有走通的另外几种判据（把同一剩余附近的地址合成一簇、 $50$ 维的一阶判据、下一阶的行列式判据）也没有归档。

## 7 复算

```sh
cd haar-six-moment-two-label-slices
python3 -I recheck.py                    # 约一分钟
python3 -I lines_form.py                 # 约十秒
python3 -B direct_check.py               # 约半分钟
```

`recheck.py` 是作者的程序，分 A 至 F 六段，每段都有改错一处的对照，对照必须报错才算通过；末行是 `RESULT: as stated` 或 `RESULT: FAILED`。它只用标准库与 `numpy`。`lines_form.py` 与 `direct_check.py` 是归档时添的，各由一位作者写成：前者用 `sympy` 核对第 5 节的显式写法与配对公式；后者用 `haar-six-moment-three-labels/triples.py` 里的律判定（另一位作者写的，全部 $84$ 个单项式上的精确秩比较）直接判定 $4832+6000+48$ 组“一枚在 $V$ 上”的标签与十六条线上的 $8128$ 对，都没有律，对照是模方为 $2$ 的 $66$ 对里恰有 $48$ 对有律；它需要 `python-flint`。复核的程序见复核第 9、10 节。

## 8 没有核到的部分

- 没有形式化。
- “有限旋转群的分类”凭通行的陈述引用，没有查原文。
- 第 0 节列为计算证据的三项都不是证明。

## 9 复核之后改了什么

1. 结论的第一句原来写“每一步都有手算”。有几步原稿只有程序（$S$ 是一维、 $3^9$ 枚举、 $\mathcal Y_s$ 的维数、十六个配对的秩），已改成“手算或精确计算”；这几步的手算在复核第 2、3 节，第 5 节抄了显式写法。
2. “七个共轭类”改成 $T\setminus\lbrace1\rbrace$ 在 $q\mapsto\bar q$ 下的七个轨道。
3. 原稿里“命题 3”既指归档说明的一条结论，又指本文第 5 节的命题。前者现在称“归档的结论”；命题 1 另补了一个不引用它的证明。
4. 原稿用了三个没有定义的词。现在第 0 节写出 $84$ 个方程与没有回答的问题，“dg 线”改称十六条线并写出定义。
5. 第 3 节第 4 步原来写“全部 $3^9$ 种选法给出的解都是单条射线”，已改成准确的计数。
6. 作者的结果摘要没有归档，其中“标签重复的情形已经结清”的说法范围不准，本文第 0 节写的是“$g$ 或 $h$ 在 Hurwitz 射线上，或两枚同射线”。
7. 结论里“剩下的正是一般位置”已改。
8. 事实 1 补了取平均的半句。
9. 第 4 节 (c) 补了 $h\in U$ 的情形。
10. `recheck.py` 开头的说明补上 F 段也跑 $\mathbb F_{13}$。

另外按复核的两条建议：事实 3 改成对不必对称的律陈述； $H$ 正定补了一句理由。原稿第 6 至 8 节（$11$-进筛选、别的证据、没有走通的路线）没有保留原文，缩成本文第 0 节的三项证据与第 6 节。
