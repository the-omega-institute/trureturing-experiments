# 三枚新增标签与 Haar 六次矩：绕同一坐标轴的一族

证据标记：

- 〔推导〕：步骤在本文写全，可以手工核对。
- 〔精确〕：有理数上的秩、有理数解或有理系数证书，由子目录 `haar-six-moment-three-labels/` 里的程序核对，括号里是程序名。
- 〔浮点〕：浮点计算，只作对照。

“前一份说明”指 `haar-six-moment-twelve-maps.md`。本文由一位作者写成。第二位读者从头复核，复核在 `haar-six-moment-three-labels-review.md`；它指出的十处表述问题已在本文改正（第 11 节）。复核还多证了定理 3 与定理 3′，证明在复核第 4 节，本文只抄陈述。第三位读者以找错为目的，把这两条定理的证明从头重推了一遍，并从定义出发直接检验，结论是两条定理都成立；这位读者提出的八处表述上的缺口已在复核第 4 节补上。意见全文在 `haar-six-moment-three-labels-review-2.md`。

## 0 结论

八枚旧标签是 $1\pm\mathbf i\pm\mathbf j\pm\mathbf k$（只看射线），记作 $U$。记 $h=(1+\mathbf i+\mathbf j+\mathbf k)/2$。两侧再加入同样的三枚标签

$$y_x=g_xh^{e_x},\qquad g_x=a_x+b_x\mathbf i,\quad a_xb_x\ne0,\quad e_x\in\lbrace0,1,2\rbrace,\qquad x=1,2,3 .$$

$g_x$ 是绕 $\mathbf i$ 轴的旋转，转角 $\varphi_x=2\arg(a_x+b_x\sqrt{-1})$，$a_xb_x\ne0$ 就是 $\varphi_x\not\equiv0\pmod\pi$。记

$$q_x=\sin^2\varphi_x=\frac{4a_x^2b_x^2}{(a_x^2+b_x^2)^2},\qquad s_x=\sin2\varphi_x=\frac{4a_xb_x(a_x^2-b_x^2)}{(a_x^2+b_x^2)^2}.$$

律是十一枚标签的有序对上的实函数 $p$，对每个六次单项式 $m$ 满足 $\sum_{x,y}p(x,y)\,m(x\bar y)/|x\bar y|^6=\int m$。权可以带符号。“陪集均匀的律”指这样的律：它在地址射线上的权，是第 3 节十五个陪集上的均匀概率测度的实系数线性组合。几个陪集共用的射线上，各份相加。

**定理 1。** 〔推导〕

1. 若 $e_1,e_2,e_3$ 两两不同，$\varphi_1,\varphi_2,\varphi_3$ 模 $\pi$ 两两不同，则 $U\cup\lbrace y_1,y_2,y_3\rbrace$ 上有实权的对称律实现 Haar 六次矩。它是陪集均匀的，权由第 6 节的闭式给出；对称的陪集均匀律在地址射线上的权是唯一的。$p(x,y)$ 本身不唯一：同一条射线是几个标签对的地址时，权在它们之间怎样分都可以。
2. 若 $s_1s_2s_3\ne0$，而 1 的条件不成立，则没有陪集均匀的律。

有理单位标签都有 $s_x\ne0$。一个分母最小的例子是

$$y_1=\frac{12+5\mathbf i}{13},\qquad y_2=\frac{1+7\mathbf i+\mathbf j+7\mathbf k}{10},\qquad y_3=\frac{1-7\mathbf i-7\mathbf j-\mathbf k}{10},$$

即 $g_1=12+5\mathbf i$、$g_2=4+3\mathbf i$、$g_3=4-3\mathbf i$，$e=(0,1,2)$。权见第 6 节的表，其中一个陪集的权是 $-28561/414720$。〔精确，`coset_system.py`〕这一族里能给出律的三枚有理标签，分母至少有一个不小于 $13$（第 6 节）；把 $g_1$ 换成 $12-5\mathbf i$，或换一种 $e$ 的分配，得到分母相同的别的例子。

**定理 2。** 〔推导〕若 $s_1s_2s_3\ne0$，则没有权全非负的陪集均匀律。特别地，这一族的三枚有理标签没有非负的陪集均匀律。

**定理 3。** 〔推导，证明在复核第 4 节〕设 $\varphi_1,\varphi_2,\varphi_3$ 是任意实数，$s_1s_2s_3\ne0$。

1. $U\cup\lbrace y_1,y_2,y_3\rbrace$ 上有律（权可以带符号，不要求对称，也不要求陪集均匀），当且仅当 $e_1,e_2,e_3$ 两两不同，$\varphi_1,\varphi_2,\varphi_3$ 模 $\pi$ 两两不同。
2. 这时每一个律在六组射线上的总权都是定死的：$g_xh^mK$ 与它的逆合起来（$m\ne0$，$m\ne e_x$）是 $2b_{x,m}$；$g_x\mathbf j,g_x\mathbf k$ 两条（$e_x\ne0$）是 $b_{x,0}$。$b_{x,m}$ 是第 6 节闭式给出的数。六个数里总有负的，所以没有非负的律。

例如第 6 节的第一组例子：每个律在 $g_1h^2K$ 与它的逆这八条射线上的总权都是 $-28561/207360$。

**定理 3′。** 〔推导，证明在复核第 4.5 节〕三枚不是 Hurwitz 射线的有理单位标签 $y_x\in g_xh^{e_x}K$ 上有律，当且仅当 $e_x$ 两两不同、转角模 $\pi$ 两两不同；这时每个律在上面六组射线上的总权仍是那些数，没有非负的律。假设 $y_x\in g_xh^{e_x}K$ 的另一种说法：三枚标签的旋转各自把某条坐标轴送到 $\mathbf i$ 轴；$e_x$ 两两不同就是这三条轴两两不同。加上 $96$ 个保持旧标签的映射，$\mathbf i$ 换成 $\mathbf j$ 或 $\mathbf k$ 同样成立。

**对照计算。** 定理 3 之后，前两项只是对照。

- 分母不超过 $100$ 的有理旋转模 $\pi$ 共 $32$ 类，每类取一个代表 $g_x$，三个转角两两不同类，$e$ 取 $0,1,2$ 的全部六种分配，共 $29760$ 组标签。每一组都有一个逐项核对过的有理系数六次型，它在全部地址射线上为正而 Haar 平均为负，所以这一组没有非负权的律，不限于陪集均匀的。〔精确，`nonnegative_scan.py`〕把某个 $g_x$ 换成同类的另一个代表 $g_x\mathbf i$，陪集不变，新标签之间的地址却会变；这样的标签组不在扫描里，由定理 3 覆盖。
- 七个转角、$e$ 的全部 $27$ 种取法共 $945$ 个模式：完整的精确判定（任意实权、全部地址射线）说有律的，恰是定理 1 第 1 条的那 $180$ 个模式。〔精确，`coset_family.py`〕
- 不限于这一族：公分母不超过 $7$ 的全部有理射线（$488$ 条）里任取三枚，按 $96$ 个保持旧标签的映射约化后 $388327$ 组，都没有律。〔精确，`triples.py`〕这 $488$ 条不含 $1,\mathbf i,\mathbf j,\mathbf k$ 四条射线。它们单独加进来不添地址，与别的新标签并用时却添地址 $y\bar k$、$k\bar y$，所以另行普查：公分母不超过 $7$ 时，含这四条之一的三枚标签也都没有律。〔精确，`hurwitz_triples.py`〕合起来，公分母不超过 $7$ 的任意三枚有理标签都没有律。$1,\mathbf i,\mathbf j,\mathbf k$ 之一配上这一族的两枚（分母到 $50$）也没有律。〔精确，`hurwitz_family.py`〕三个结构族的扫描也没有找到律（第 8 节）。

**对书中问题的含义。** 三枚有理标签可以精确实现完整的 Haar 六次矩，但所得的权带负号。书中的问题要的是概率律。这一族里没有非负的律，同一陪集里换代表、再作 $96$ 个映射也没有（定理 3、定理 3′）。这一族之外的三枚有理标签上有没有非负的律，本文没有回答。

```
三枚标签 y_x = g_x h^{e_x}（g_x 绕 i 轴，sin 2φ_x ≠ 0，x = 1, 2, 3）
  │
  ├─ e_1, e_2, e_3 不是两两不同，或有两个转角模 π 相等
  │     └─ 没有律，带符号的也没有〔推导：定理 3 第 1 条〕
  │        945 个模式里，完整的精确判定也都说没有律〔精确，对照〕
  │
  └─ e 两两不同，转角模 π 两两不同
        ├─ 有带符号的对称律，权有闭式〔推导：定理 1 第 1 条；精确：例子〕
        └─ 每个律在六组射线上的总权都定死，其中总有负的
              └─ 没有非负的律〔推导：定理 3 第 2 条〕
                 分母不超过 100、每类一个代表的 29760 组各有证书〔精确，对照〕

这一族之外的三枚有理标签：有没有非负的律，没有回答
```

## 1 记号

四元数 $q=(q_0,q_1,q_2,q_3)=q_0+q_1\mathbf i+q_2\mathbf j+q_3\mathbf k$。非零的 $q$ 给出 $\mathbb R^3=\operatorname{span}(\mathbf i,\mathbf j,\mathbf k)$ 的旋转 $\rho(q):v\mapsto qvq^{-1}$，它只依赖射线 $\mathbb Rq$，并且 $\rho(\bar q)=\rho(q)^{-1}$。下面把射线与旋转等同，射线的乘积、逆、陪集都按旋转理解。

- $K=\lbrace1,\mathbf i,\mathbf j,\mathbf k\rbrace$：恒等与绕三条坐标轴转 $\pi$。
- $\rho(h)$ 把坐标轴轮换，阶为 $3$，并且正规化 $K$。$T=K\cup hK\cup h^2K$ 是十二条 Hurwitz 射线，$U=hK\cup h^2K$。〔推导：$h\mathbf i=(-1+\mathbf i+\mathbf j-\mathbf k)/2$ 等，逐个乘开〕
- 地址是 $x\bar y$ 的射线，$x,y$ 取遍标签。旧标签之间的地址正好是 $T$。

$\omega=e^{2\pi\sqrt{-1}/3}$。$\operatorname{Re}$、$\operatorname{Im}$ 是复数的实部、虚部。

## 2 六次矩方程的傅里叶形式

$H_\ell$ 是三个变量 $x,y,z$ 的 $\ell$ 次调和多项式空间，维数 $2\ell+1$。$D^\ell(R)f=f\circ R^{-1}$ 是 $SO(3)$ 在 $H_\ell$ 上的表示。在不变内积的标准正交基下 $D^\ell(R)$ 是正交矩阵，$D^\ell(R^{-1})=D^\ell(R)^{\mathsf T}$。

**引理 0。** 〔推导〕设 $\mu(a)=\sum_{x\bar y\in\mathbb Ra}p(x,y)$ 是 $p$ 在地址射线上的和。$p$ 是律，当且仅当

$$\sum_a\mu(a)=1,\qquad \sum_a\mu(a)\,D^\ell(\rho(a))=0\quad(\ell=1,2,3).$$

*证明。* $\rho(q)$ 的矩阵元是 $q$ 的二次型除以 $|q|^2$；$D^\ell(R)$ 的矩阵元是 $R$ 的矩阵元的 $\ell$ 次齐次多项式。所以 $|q|^6D^\ell(\rho(q))$（$\ell\le3$）的矩阵元是 $q$ 的六次型，共 $1+9+25+49=84$ 个。$D^\ell$ 是两两不等价的绝对不可约表示，它们的矩阵元在 $SO(3)$ 上线性无关，拉回到 $S^3$ 上仍线性无关。四元六次型的空间也是 $84$ 维，所以这些函数张成全部六次型。$\ell\ge1$ 时 $\int D^\ell=0$，$\ell=0$ 时是常数 $1$。$\square$

Haar 测度在 $q\mapsto\bar q$ 下不变，所以 $p(y,x)$ 也是律，$\tfrac12(p(x,y)+p(y,x))$ 仍是律。有没有律、有没有非负的律、有没有陪集均匀的律，都可以只在对称的 $p$ 里看；对称的 $p$ 给出在 $a\mapsto a^{-1}$ 下不变的 $\mu$。

## 3 陪集上的均匀测度

**$K$ 的不变量。** $\rho(\mathbf i)=\operatorname{diag}(1,-1,-1)$，其余类似。单项式 $x^\alpha y^\beta z^\gamma$ 在 $K$ 下不变，当且仅当 $\alpha,\beta,\gamma$ 同奇偶。所以 $H_1^K=0$，$H_2^K=E:=\operatorname{span}(2x^2-y^2-z^2,\ y^2-z^2)$，$H_3^K=\mathbb R\,xyz$。〔推导〕

取

$$\epsilon_1=\tfrac1{\sqrt3}(2x^2-y^2-z^2),\quad \epsilon_2=y^2-z^2,\quad f=2yz,\qquad v=xyz,\quad w=\tfrac12x(y^2-z^2).$$

$\epsilon_1,\epsilon_2,f$ 两两正交、等长；$v,w$ 正交、等长。〔推导：用高斯矩 $\mathbb E x^2=1$、$\mathbb Ex^4=3$ 直接算，同次调和多项式上不变内积与它成比例〕

**$\rho(h)$。** 它保持 $E$，在 $E$ 上是三阶正交变换且没有非零不动向量（$x^2+y^2+z^2$ 不调和），所以是转 $\pm120^\circ$。它保持 $v$。把 $E$ 与 $\mathbb C$ 等同，使 $\epsilon_1\mapsto1$、$D^2(\rho(h))|_E$ 是乘以 $\omega$；于是 $\epsilon_2\mapsto\pm\sqrt{-1}$，把 $\epsilon_2$ 变号而固定 $\epsilon_1$ 的反射是复共轭。实线性映射 $\zeta\mapsto\alpha\zeta+\beta\bar\zeta$ 对内积 $\operatorname{Re}(\bar\zeta\eta)$ 的转置是 $\eta\mapsto\bar\alpha\eta+\beta\bar\eta$。

**绕 $\mathbf i$ 轴的旋转。** $g=a+b\mathbf i$ 固定 $x$，把 $(y,z)$ 平面转 $\varphi$。代入 $y\mapsto y\cos\varphi+z\sin\varphi$、$z\mapsto-y\sin\varphi+z\cos\varphi$ 得

$$D^2(g)\epsilon_1=\epsilon_1,\qquad D^2(g)\epsilon_2=\cos2\varphi\,\epsilon_2+\sigma\sin2\varphi\,f,\qquad D^3(g)v=\cos2\varphi\,v+\sigma'\sin2\varphi\,w,\tag{3.1}$$

$\sigma,\sigma'\in\lbrace\pm1\rbrace$ 只依赖定向的约定，对所有 $g$ 相同。〔推导〕在 $E\cong\mathbb C$ 上，$D^2(g)$ 的 $E$ 分量是 $\zeta\mapsto(1-q)\zeta+q\bar\zeta$，$q=\sin^2\varphi$；$f$ 分量是 $\pm s\operatorname{Im}\zeta$，$s=\sin2\varphi$，符号对所有 $g$ 相同。

**陪集。** 对旋转 $a$，$aK$ 上的均匀概率测度记作 $\lambda_{aK}$。它的傅里叶系数是 $D^\ell(a)\Pi^\ell$，$\Pi^\ell=\tfrac14\sum_{k\in K}D^\ell(k)$ 是到 $K$ 不变量的正交投影：$\Pi^1=0$，$\Pi^2=P_E$，$\Pi^3=vv^{\mathsf T}/|v|^2$。逆陪集 $Ka^{-1}$ 上的均匀测度的系数是它的转置。〔推导〕

标签 $y=gh^e$ 与旧标签之间的地址是 $y\bar u$ 与 $u\bar y$，$u\in U$。因为 $K$ 在 $T$ 中正规，

$$\lbrace y\bar u\rbrace=yhK\cup yh^2K=\bigcup_{m\ne e}gh^mK,\qquad \lbrace u\bar y\rbrace=\bigcup_{m\ne e}(gh^mK)^{-1}.$$

$m$ 按模 $3$ 理解。三枚标签给出六个左陪集 $gh^mK$ 与它们的六个逆，加上 $T$ 的三个陪集 $h^jK$，一共十五个陪集。新标签之间的地址 $y_x\bar y_{x'}$（$x\ne x'$）一般不在其中。由 (3.1)，对 $\zeta\in E$：

| 测度 | $\ell=2$，$E\to E$ | $\ell=2$，其余 | $\ell=3$ |
|---|---|---|---|
| $\lambda_{h^jK}$ | $\omega^j\zeta$ | $0$ | $vv^{\mathsf T}$ |
| $\lambda_{gh^mK}$ | $(1-q)\omega^m\zeta+q\bar\omega^m\bar\zeta$ | $E\to\mathbb Rf$：$\pm s\operatorname{Im}(\omega^m\zeta)\,f$ | $(\cos2\varphi\,v+\sigma's\,w)v^{\mathsf T}$ |
| $\lambda_{(gh^mK)^{-1}}$ | $\bar\omega^m\bigl((1-q)\zeta+q\bar\zeta\bigr)$ | $\mathbb Rf\to E$：$f\mapsto\pm s\sqrt{-1}\,\bar\omega^m$ | $v(\cos2\varphi\,v+\sigma's\,w)^{\mathsf T}$ |

这里 $v,w$ 已归一化。$\ell=1$ 的系数都是零。〔推导〕

## 4 方程组

陪集均匀的测度是

$$\mu=\sum_{j}m_j\lambda_{h^jK}+\sum_x\sum_{m\ne e_x}\Bigl(b_{x,m}\lambda_{g_xh^mK}+c_{x,m}\lambda_{(g_xh^mK)^{-1}}\Bigr),$$

$m_j,b_{x,m},c_{x,m}$ 是实数，是各陪集的总权。对称的律对应 $c_{x,m}=b_{x,m}$。记

$$\beta_x=\sum_{m\ne e_x}b_{x,m}\omega^m,\quad \gamma_x=\sum_{m\ne e_x}c_{x,m}\omega^m,\quad B_x=\sum_mb_{x,m},\quad C_x=\sum_mc_{x,m},\quad M=\sum_jm_j\omega^j .$$

因为 $\omega^{-e_x}\beta_x=b_{x,e_x+1}\omega+b_{x,e_x+2}\omega^2$，

$$B_x=-2\operatorname{Re}(\omega^{-e_x}\beta_x),\qquad b_{x,e_x+1}-b_{x,e_x+2}=\tfrac2{\sqrt3}\operatorname{Im}(\omega^{-e_x}\beta_x),\tag{4.1}$$

$\beta_x$ 可以是任何复数；$\gamma_x,C_x$ 同理。把第 3 节的表代入引理 0，逐块读出：〔推导〕

| 块 | 方程 |
|---|---|
| $\ell=2$，$E\to E$，线性部分 | $M+\sum_x(1-q_x)(\beta_x+\bar\gamma_x)=0$ |
| $\ell=2$，$E\to E$，反线性部分 | $\sum_xq_x(\beta_x+\gamma_x)=0$ |
| $\ell=2$，$E\to\mathbb Rf$ | $\sum_xs_x\beta_x=0$ |
| $\ell=2$，$\mathbb Rf\to E$ | $\sum_xs_x\gamma_x=0$ |
| $\ell=3$，$vv^{\mathsf T}$ | $\sum_jm_j+\sum_x(1-2q_x)(B_x+C_x)=0$ |
| $\ell=3$，$wv^{\mathsf T}$ 与 $vw^{\mathsf T}$ | $\sum_xs_xB_x=0$，$\sum_xs_xC_x=0$ |
| 总质量 | $\sum_jm_j+\sum_x(B_x+C_x)=1$ |

其余的块（$\ell=1$；$\ell=2$ 的 $E^\perp\to E^\perp$、$E\to E^\perp$ 中 $f$ 以外的方向，以及它的转置 $E^\perp\to E$ 中 $f$ 以外的方向；$\ell=3$ 中 $v,w$ 以外的方向）恒为零。

令 $u_x=\beta_x+\gamma_x$、$d_x=\beta_x-\gamma_x$。总质量减去 $vv^{\mathsf T}$ 一行得 $\sum_x2q_x(B_x+C_x)=1$。于是方程组等价于

$$\sum_xq_xu_x=0,\tag{1}$$
$$\sum_xs_xu_x=0,\tag{2}$$
$$\sum_xs_x\operatorname{Re}(\omega^{-e_x}u_x)=0,\tag{3}$$
$$\sum_xq_x\operatorname{Re}(\omega^{-e_x}u_x)=-\tfrac14,\tag{4}$$

加上关于 $d$ 的齐次方程 $\sum_xs_xd_x=0$、$\sum_xs_x\operatorname{Re}(\omega^{-e_x}d_x)=0$，以及

$$\sum_jm_j=-\sum_x(1-2q_x)(B_x+C_x),\qquad M=-\sum_x(1-q_x)(\beta_x+\bar\gamma_x).\tag{T}$$

(T) 对任何 $\beta,\gamma$ 唯一地定出实数 $m_0,m_1,m_2$。所以：**有陪集均匀的律，当且仅当 (1)–(4) 对复数 $u_1,u_2,u_3$ 有解**；有解时取 $d=0$ 就得到对称的律。〔推导〕

## 5 定理 1 的证明

令 $n=q\times s$，即 $n_1=q_2s_3-q_3s_2$ 及其轮换。直接算得

$$n_3=q_1s_2-q_2s_1=2\sin\varphi_1\sin\varphi_2\sin(\varphi_1-\varphi_2),\tag{5.1}$$

所以 $n_1n_2n_3\ne0$ 当且仅当三个转角都不是 $\pi$ 的倍数并且模 $\pi$ 两两不同。

**第 1 条。** 设 $n_1n_2n_3\ne0$，$e$ 两两不同。$q,s$ 线性无关，(1)(2) 的解是 $u_x=n_xz$，$z\in\mathbb C$。记

$$P=\sum_xs_xn_x\omega^{-e_x},\qquad Q=\sum_xq_xn_x\omega^{-e_x},$$

(3)(4) 成为 $\operatorname{Re}(zP)=0$、$\operatorname{Re}(zQ)=-\tfrac14$。把 $\bar PQ$ 展开，对角项是实数，$(x,x')$ 与 $(x',x)$ 两项合并，得

$$\operatorname{Im}(\bar PQ)=\sum_{x<x'}n_xn_{x'}(s_xq_{x'}-s_{x'}q_x)\operatorname{Im}\omega^{e_x-e_{x'}}=\pm\tfrac{3\sqrt3}2\,n_1n_2n_3\ne0,\tag{5.2}$$

$(e_1,e_2,e_3)$ 是 $(0,1,2)$ 的轮换时取正号，否则取负号。〔推导：$s_1q_2-s_2q_1=-n_3$、$s_2q_3-s_3q_2=-n_1$、$s_1q_3-s_3q_1=n_2$，三项同号〕所以 $P,Q$ 在 $\mathbb R$ 上线性无关，解唯一：

$$z=\frac{\sqrt{-1}\,\bar P}{4\operatorname{Im}(\bar PQ)}.\tag{5.3}$$

这给出对称的陪集均匀律，并且在对称的陪集均匀律里唯一。

**第 2 条。** 设 $s_x\ne0$。令 $u'_x=s_xu_x$、$t_x=q_x/s_x=\tfrac12\tan\varphi_x$。方程成为

$$\sum_xt_xu'_x=0,\quad \sum_xu'_x=0,\quad \sum_x\operatorname{Re}(\omega^{-e_x}u'_x)=0,\quad \sum_xt_x\operatorname{Re}(\omega^{-e_x}u'_x)=-\tfrac14 .$$

- $e$ 全相等：第四式左端是 $\operatorname{Re}(\omega^{-e}\sum_xt_xu'_x)=0$。
- $e_1=e_2=e\ne e_3=e'$：由前两式，第三式是 $\operatorname{Re}((\omega^{-e'}-\omega^{-e})u'_3)=0$，第四式左端是 $t_3\operatorname{Re}((\omega^{-e'}-\omega^{-e})u'_3)=0$。
- $e$ 两两不同而 $t_1=t_2=t$：前两式给出 $(t_3-t)u'_3=0$。若 $t_3\ne t$，则 $u'_3=0$、$u'_2=-u'_1$，第四式左端是第三式左端的 $t$ 倍；若 $t_3=t$ 也是如此。

三种情形第四式都不成立。$t_x=t_{x'}$ 当且仅当 $\varphi_x\equiv\varphi_{x'}\pmod\pi$。$\square$

同样的计算说明：两枚这样的标签（$s_1s_2\ne0$）没有陪集均匀的律。

## 6 显式公式与最小的例子

对称律里 $\beta_x=\gamma_x=\tfrac12n_xz$，$z$ 由 (5.3) 给出。各陪集的总权是：

- $g_xh^mK$ 与它的逆，$m=e_x+1,e_x+2$：由 (4.1)，$b_{x,e_x+1},b_{x,e_x+2}=\tfrac12\bigl(B_x\pm\tfrac2{\sqrt3}\operatorname{Im}(\omega^{-e_x}\beta_x)\bigr)$，$B_x=-2\operatorname{Re}(\omega^{-e_x}\beta_x)$；
- $h^jK$：由 (T)，$\sum_jm_j=-2\sum_x(1-2q_x)B_x$，$M=-2\sum_x(1-q_x)\operatorname{Re}\beta_x$ 是实数，所以 $m_1=m_2=\tfrac13(\sum_jm_j-M)$，$m_0=\tfrac13(\sum_jm_j+2M)$。

每个陪集的权平分给它的四条射线；几个陪集共用的射线把各份相加。$e$ 两两不同、转角模 $\pi$ 两两不同、$s_x\ne0$ 时，共用只有两种：$e_x\ne0$ 时，$g_xK$ 与它的逆共用 $g_x\mathbf j$、$g_x\mathbf k$ 两条（它们是半转，等于自己的逆）；$e_x,e_{x'}\ne0$ 而 $\varphi_{x'}\equiv-\varphi_x\pmod\pi$ 时，$g_xK$ 与 $g_{x'}K$ 的逆还共用绕 $\mathbf i$ 轴的两条。第一组例子里 $g_3=\bar g_2$，属于后一种。〔精确，`coset_overlaps.py`〕闭式与精确解在 $180$ 个模式上逐个陪集比较，最大相差 $1.6\times10^{-16}$。〔浮点对精确，`coset_family.py`〕

**有理标签。** $g=a+b\mathbf i$ 乘开：

$$g\,h\ \text{的射线是}\ (a-b,\ a+b,\ a-b,\ a+b),\qquad g\,h^2\ \text{的射线是}\ (a+b,\ b-a,\ b-a,\ -(a+b)),$$

模方都是 $2(a-b)^2+2(a+b)^2=4(a^2+b^2)$。所以 $gh^e$ 有有理单位代表，当且仅当 $a^2+b^2=c^2$ 是平方数；取 $a,b$ 互素，$e=0$ 时分母是 $c$，$e\ne0$ 时分母是 $2c$。$c=5$ 只给出模 $\pi$ 的两类转角（$4\pm3\mathbf i$；$3\pm4\mathbf i=\pm\mathbf i(4\mp3\mathbf i)$ 与它们同类）。三个转角两两不同类，至少要用到 $c\ge13$ 的一个，所以三枚标签的分母里至少有一个不小于 $13$；$(13,10,10)$ 达到。〔推导〕

**例子。** $g_1=12+5\mathbf i$、$g_2=4+3\mathbf i$、$g_3=4-3\mathbf i$，$e=(0,1,2)$，标签是第 0 节的 $y_1,y_2,y_3$。对称律在各陪集上的总权：〔精确，`coset_system.py`：九个未知数的方程组秩为 $9$，解代回 $84$ 个方程逐个相等〕

| 陪集 | 总权 | 陪集（及其逆，各自） | 总权 |
|---|---|---|---|
| $K$ | $527/3456$ | $g_1hK$ | $28561/760320$ |
| $hK$ | $1/6$ | $g_1h^2K$ | $-28561/414720$ |
| $h^2K$ | $1/6$ | $g_2h^2K$ | $10625/82944$ |
| | | $g_2K$ | $625/13824$ |
| | | $g_3K$ | $625/13824$ |
| | | $g_3hK$ | $10625/152064$ |

右栏每个权出现两次（陪集与它的逆），总和是 $1$。这组标签有 $58$ 条地址射线，矩向量的秩是 $56$；去掉任一枚标签后都没有律。〔精确〕另一组 $g=(4+3\mathbf i,\ 4-3\mathbf i,\ 12+5\mathbf i)$、$e=(0,1,2)$，即标签 $(4+3\mathbf i)/5$、$(7+\mathbf i+7\mathbf j+\mathbf k)/10$、$(17-7\mathbf i-7\mathbf j-17\mathbf k)/26$，同样有律，$62$ 条地址射线，秩 $56$，负权也是 $-28561/414720$。〔精确〕

## 7 非负权：定理 2

设有非负权的陪集均匀律。按第 2 节取对称化，它仍是非负的陪集均匀律，于是由定理 1，$e$ 两两不同、$n_1n_2n_3\ne0$，并且 $\beta_x=\tfrac12n_xz$，$z\ne0$。

非负的是射线上的权，先要由它推出各 $b_{x,m}\ge0$。$m\ne0$ 时，$g_xh^mK$ 与另外十四个陪集都不相交（用到 $s_x\ne0$ 与转角模 $\pi$ 两两不同），它的每条射线上的权是 $b_{x,m}/4$。$m=0$ 时（$e_x\ne0$），$g_x\mathbf j$、$g_x\mathbf k$ 只属于 $g_xK$ 与它的逆，对称律在这两条射线上的权是 $b_{x,0}/4+b_{x,0}/4=b_{x,0}/2$。所以 $b_{x,m}\ge0$。$g_xK$ 里绕 $\mathbf i$ 轴的另两条射线可能还与别的陪集共用（第 6 节），这里不用它们。〔精确，`coset_overlaps.py`：$22034$ 组标签上逐条射线核对〕

$b_{x,m}\ge0$ 说的是 $\omega^{-e_x}\beta_x=b_{x,e_x+1}\omega+b_{x,e_x+2}\omega^2$ 落在闭扇形 $\Gamma=\lbrace r e^{\sqrt{-1}\theta}:r\ge0,\ 120^\circ\le\theta\le240^\circ\rbrace$ 里，即

$$n_xz\in\omega^{e_x}\Gamma\qquad(x=1,2,3).$$

三个扇形 $\Gamma,\omega\Gamma,\omega^2\Gamma$ 铺满平面，内部互不相交；$\omega^{e}\Gamma\cap\omega^{e'}\Gamma$（$e\ne e'$）是射线 $\mathbb R_{\ge0}\,\omega^{e''}$，$e''$ 是第三个指标。三个非零数 $n_xz$ 在过原点的同一条直线上，所以有两个，设为 $x=b,c$，落在同一条开射线上。这条射线同时在 $\omega^{e_b}\Gamma$ 与 $\omega^{e_c}\Gamma$ 里，所以它是 $\mathbb R_{>0}\,\omega^{e_a}$，$a$ 是剩下的那个标签。于是 $z\in\mathbb R\,\omega^{e_a}$，由 (5.3)，$\operatorname{Re}(\omega^{e_a}P)=0$。而

$$\operatorname{Re}(\omega^{e_a}P)=s_an_a+\operatorname{Re}\bigl(s_bn_b\omega^{e_a-e_b}+s_cn_c\omega^{e_a-e_c}\bigr)=s_an_a-\tfrac12(s_bn_b+s_cn_c)=\tfrac32s_an_a,$$

因为 $\lbrace e_a-e_b,e_a-e_c\rbrace\equiv\lbrace1,2\rbrace$ 且 $\sum_xs_xn_x=0$。所以 $s_an_a=0$，与 $n_a\ne0$、$s_a\ne0$ 矛盾。$\square$

$s_a=0$ 就是 $g_a$ 与 $1\pm\mathbf i$ 同射线，是八面体群的元素，没有有理单位代表。这时定理 2 的结论确实不成立：标签 $1+\mathbf i$、$(1+7\mathbf i+\mathbf j+7\mathbf k)/10$、$(1-7\mathbf i-7\mathbf j-\mathbf k)/10$，$e=(0,1,2)$，有非负的对称陪集均匀律（复核第 2 节乙的末行，精确）。

证明只用到 $b_{x,m}\ge0$，没有用到 $T$ 的三个陪集上的权非负。

定理 2 只排除陪集均匀的非负律。非负律不必是陪集均匀的：把律在陪集上取平均会把权搬到地址以外的射线上。定理 3 去掉这个限制，分两步：新标签之间还有不在十五个陪集里的地址 $g_xhg_{x'}^{-1}$ 一类，先证明每个律在这些射线上的权都是零；再证明任意的律也给出第 4 节方程 (1)–(4) 的一组解。于是 (1)–(4) 的唯一解定出六组射线上的总权，上面的扇形论证原样适用。两步的证明在复核第 4 节。下一节对具体的标签组逐组给出证书，是对照。

## 8 精确计算

**有没有律的判定。** 有律，当且仅当 Haar 矩向量落在地址射线的矩向量张成的空间里（引理 0 的另一种说法）。程序用有理数矩阵的秩判定，与前一份说明的独立普查相同。

**排除非负律的证书。** 若六次型 $F$ 在每条地址射线上为正而 Haar 平均为负，则没有非负权的律：对 $F$ 用矩方程，左端非负，右端为负。`nonnegative_scan.py` 对每一组标签用浮点线性规划找 $F$，把系数取成有理数，再用分数逐条地址射线核对。线性规划依次试几种求解器设置（有两组标签在第一种设置下求解器异常返回，换一种后得到证书）；哪一种设置给出的 $F$ 都一样要过这道核对。算数的只有最后这一步核对。

| 程序 | 范围 | 结果 |
|---|---|---|
| `coset_system.py` | 四组标签的九未知数方程组 | 三组有唯一解并代回核对；$e=(0,0,1)$ 的一组无解 |
| `coset_family.py` | 七个转角（$4\pm3\mathbf i$、$12\pm5\mathbf i$、$15+8\mathbf i$、$(4+3\mathbf i)^2$、$(4+3\mathbf i)\mathbf i$）取三个，$e$ 的 $27$ 种取法，$945$ 个模式 | 完整判定、九未知数方程组的可解性、定理 1 的预言三者处处一致；$180$ 个模式有律；这 $180$ 个对称陪集均匀律都有负权 |
| `nonnegative_certificate.py` | 第 6 节的两组标签，证书存在 `nonnegative-certificate.json` | 两个六次型在全部地址射线上的最小值约 $59.76$，Haar 平均是 $-191999989/192000000$ |
| `nonnegative_scan.py` | 分母不超过 $100$ 的转角类 $32$ 个，取三个，$e$ 的六种分配，$29760$ 组 | 每组都有核对过的证书 |
| `triples.py 7` | 公分母不超过 $7$ 的 $488$ 条有理射线（分母 $3,5,6,7$ 各 $48,120,96,224$ 条），在 $96$ 个映射下分成 $7$ 个轨道，$388327$ 组 | 没有律；遇到的地址射线最少 $30$ 条 |
| `hurwitz_triples.py 7` | 三枚里有落在 $1,\mathbf i,\mathbf j,\mathbf k$ 上的。$96$ 个映射在这四条射线上可迁，固定 $1$ 的 $24$ 个在其余三条上可迁，所以只需查：$1$ 配 $488$ 条里的任意两枚（$118828$ 组）；$1,\mathbf i$ 配任意一枚（$488$ 组）；$1,\mathbf i,\mathbf j$ | 没有律；遇到的地址射线最少 $30$ 条 |
| `hurwitz_family.py` | $1,\mathbf i,\mathbf j,\mathbf k$ 之一，配上这一族的两枚 $g_xh^{e_x}$：七个转角、全部指数，$840$ 组 | 没有律 |
| `axis_family.py` | 三枚各绕一条坐标轴、三条轴不全相同：轴型 $(\mathbf i,\mathbf j,\mathbf k)$、$(\mathbf i,\mathbf i,\mathbf j)$、$(\mathbf i,\mathbf j,\mathbf j)$，五个勾股角，全部符号与指数，$39600$ 组 | 有律的恰是轴型 $(\mathbf i,\mathbf j,\mathbf k)$、指数全为零、转角两两不同的 $240$ 组 |
| `families.py F0 25` | 两枚标签 $\lbrace g,g\tau\rbrace$，$\tau\in U$，$g$ 取分母不超过 $25$ 的轨道代表，$1480$ 对 | 没有律 |
| `families.py F1 8 10` | 三枚标签 $\lbrace g,g\tau,t\rbrace$，$g$ 取 $11$ 个代表，$t$ 取分母不超过 $10$ 的射线与若干字，$246992$ 组 | 没有律 |
| `families.py F2 8 10` | 三枚标签 $\lbrace g,g^{-1},t\rbrace$，同样的 $g,t$，$24784$ 组（$g$ 与 $g^{-1}$ 同射线的略去） | 没有律 |

`triples.py` 的对照：八枚旧标签没有律；八面体群的一对有律；书中的四枚有理标签 $(4+3\mathbf i)/5$、$(1+7\mathbf i+\mathbf j+7\mathbf k)/10$ 及其逆有律（$62$ 条地址射线，秩 $57$），其中任取三枚都没有律。这四枚在本文的记号里是 $g,gh,g^{-1},g^{-1}h$，$e=(0,1,0,1)$，转角只有两类。

$96$ 个映射是 $x\mapsto ox\bar ov$，$o$ 取八面体群的 $24$ 条射线，$v\in K$；它们保持旧标签，所以保持“有没有律”。扫描取遍 $e$ 的全部六种分配。其中有两倍的重复：$o=\mathbf j-\mathbf k$ 的映射把 $(g_x,e_x)$ 的地址集恰好送到 $(\bar g_x,-e_x)$ 的地址集，分母不变。重复无害。

## 9 复算

```sh
cd experiments/ch39-omega-research/replay/haar-six-moment-three-labels
python3 coset_system.py                  # 不到 10 秒
python3 coset_family.py                  # 约 20 秒
python3 nonnegative_certificate.py       # 约 5 秒
python3 nonnegative_scan.py 100          # 约 12 分钟（四核机器上与别的计算同时运行，下同）
python3 triples.py 7                     # 约 20 分钟
python3 hurwitz_triples.py 7             # 约 6 分钟
python3 hurwitz_family.py                # 约 10 秒
python3 coset_overlaps.py                # 约 5 秒
python3 axis_family.py                   # 约 5 分钟
python3 families.py F0 25                # 约 10 秒
python3 families.py F2 8 10              # 约 2 分钟
python3 families.py F1 8 10              # 约 14 分钟
```

需要 `python-flint`；`nonnegative_scan.py` 与 `nonnegative_certificate.py --make` 另需 `numpy` 与 `scipy`。`coset_family.py`、`nonnegative_certificate.py`、`nonnegative_scan.py` 的末行是 `RESULT: as stated` 且退出码为 $0$ 表示通过；`coset_overlaps.py` 与 `axis_family.py` 同样；`triples.py`、`hurwitz_triples.py`、`hurwitz_family.py` 与 `families.py` 的末行以 `RESULT: controls as expected` 开头并写明有没有找到律。改错一处的对照：`coset_family.py --break=pred`，`nonnegative_certificate.py --break=sign`、`--break=labels`、`--break=coef`，`nonnegative_scan.py 100 0 60 --break=mean`，都以 `RESULT: FAILED` 结束。

程序只读同目录的文件。`nonnegative-certificate.json` 由 `nonnegative_certificate.py --make` 生成；证书对不对，只看精确核对。

## 10 没有核到的部分

- 定理 1、定理 2、定理 3、定理 3′ 的〔推导〕都没有形式化。程序核对的是具体标签组上的秩、解与证书，以及闭式在 $180$ 个模式上的数值。
- 定理 3 与定理 3′ 的证明不在本文里，在复核第 4 节。
- 这一族之外的三枚有理标签：公分母不超过 $7$ 时没有律，更大的分母没有普查。含 $1,\mathbf i,\mathbf j,\mathbf k$ 的那一部分普查（`hurwitz_triples.py`、`hurwitz_family.py`）与 `coset_overlaps.py` 是归档时添的，只有一位作者，复核没有看过。这一族之外也有带符号的律。把 $g_xh^{e_x}$ 里的 $g_x$ 换成绕别的坐标轴的有理转动：三条轴两两不同时（$g_1,g_2,g_3$ 分别绕 $\mathbf i,\mathbf j,\mathbf k$），五个勾股角、全部符号与指数的 $13500$ 组里，有律的恰是指数全为零、三个转角两两不同的 $240$ 组（$66$ 条地址射线，秩 $63$），例如 $(4+3\mathbf i)/5$、$(12+5\mathbf j)/13$、$(15+8\mathbf k)/17$；两条轴相同、一条不同的 $26100$ 组都没有律。〔精确，`axis_family.py`〕三条轴两两不同的那些标签不在定理 3′ 的范围里，那里有没有非负的律没有判定。`axis_family.py` 也是归档时添的，只有一位作者。
- 所以“三枚有理标签上有没有概率律实现 Haar 六次矩”仍没有解决。

## 11 复核

第二位读者以找错为目的，用自己写的程序与自己的推导重做了本文的各步：$84$ 个 Haar 矩另用两种办法算出；两组例子的权代回 $84$ 个方程，并写成具体的对称有理数表 $p(x,y)$；引理 0、陪集表、方程表、(5.1)–(5.3)、闭式、定理 1 与定理 2 的证明逐步重推；两张证书在自己枚举的地址射线上重新核对。结论是存在性、定理 1、定理 2 都成立。

复核指出十处表述问题，归档时已在本文改正：

1. 第 0 节“陪集均匀”的定义原来写成“权在十五个陪集上各自为常数”。陪集有共用的射线，按那个字面，第 6 节的第二组例子就不是陪集均匀的，定理 1 第 1 条也不成立。现在改成第 4 节实际使用的意思：均匀概率测度的线性组合。证明没有改动。
2. 唯一性说的是地址射线上的权，不是 $p(x,y)$。
3. “分母至少有一个不小于 $13$”补上前提“能给出律的”。
4. 原来写“分母不超过 $100$ 时没有任何非负律（精确计算）”。扫描每个转角类只取一个代表，只覆盖这个范围内四分之一的标签组。现在这句话由定理 3 支持，扫描改称对照。
5. 第 7 节补上从“射线上的权非负”到 $b_{x,m}\ge0$ 的一步。归档时另用程序逐条射线核对了这一步用到的“哪些陪集共用射线”，并补写了转角相反时的第二种共用；它不在这一步用到的射线上。
6. 第 6 节写明共用的射线把各份相加。
7. (5.2) 的理由改为直接展开；$\sum_xs_xn_x=0$ 用在第 7 节末。
8. 第 4 节恒为零的块补上 $E^\perp\to E$ 的方向。
9. “最小的例子”改为“一个分母最小的例子”。
10. 第 8 节末关于这一族在 $96$ 个映射下不封闭的理由不对，已改。

归档时另外发现一处覆盖上的缺口，复核没有提到：`triples.py` 的候选不含 $1,\mathbf i,\mathbf j,\mathbf k$，程序里的理由“这样的标签不添地址”只在它单独出现时成立。已用 `hurwitz_triples.py` 补上（第 0、8 节）。定理 3′ 本来就不涉及这四条射线。

复核另外证明了定理 3 与定理 3′，回答了原稿第 10 节列为“没有一般证明”的两条。第三位读者以找错为目的，把这两条定理的证明从头重推了一遍，并从定义出发直接检验，结论是两条定理都成立；这位读者提出的八处表述上的缺口已在复核第 4 节补上。意见全文在 `haar-six-moment-three-labels-review-2.md`。
