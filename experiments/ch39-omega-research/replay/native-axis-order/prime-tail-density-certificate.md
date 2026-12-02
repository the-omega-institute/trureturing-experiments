# 原生三峰钟的上尾能隐藏多大的偏移差？

原生权重为 $w=2-\log_2 3$、$v=1-w$。每次独立取均匀 $X,Y\in[0,1)$ 与圆周偏移 $D$，测量 $S=wX+vY-\{X+Y+D\}$。固定参考，只在 $S\ge v$ 时记录精确值，其余记同一个删失符号。下面给出两个严格正的连续偏移密度。它们产生完全相同的删失观测，圆周最短弧距离下的第一 Wasserstein 距离却大于 $0.00169$。独立重复时，任意样本量仍给出同一个联合观测律。[固定参考的上尾投影](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7361643662)

## 指定两个复根

令 $F(q)=v^q-w^q-(v-w)$，正底数的幂一律使用实对数。以 $-0.36422+18.19225i$、$-0.24579+54.59047i$ 为中心，半径各取 $10^{-4}$。分别记两个圆盘中的唯一根为 $q_1,q_2$。复算以 128 比特球运算检验每盘上的 Rouché 不等式。对中心 $z$、半径 $r$，令 $a=\log v$、$b=\log w$，有

$$
M=a^2 e^{a(\Re z-r)}+b^2 e^{b(\Re z-r)}
\ \ge\ \sup_{|q-z|\le r}|F''(q)|.
$$

程序验证 $|F(z)|+Mr^2/2<|F'(z)|r$。因此 $F$ 与线性函数 $F'(z)(q-z)$ 在盘内零点的总重数相同。两个圆盘均完全位于左半平面，且虚部区间为正并互不相交。[FLINT 区间复算](prime-tail-density-certificate.c)

| 圆盘 | $\lvert F(z)\rvert$ 上界 | $\lvert F'(z)\rvert$ 下界 | $Mr^2/2$ 上界 |
| --- | ---: | ---: | ---: |
| $q_1$ | $2.037\times10^{-6}$ | $0.5606$ | $7.075\times10^{-9}$ |
| $q_2$ | $2.779\times10^{-6}$ | $0.4889$ | $6.441\times10^{-9}$ |

## 两个完全同观测的密度

写 $\beta=\Im q$，在 $0<x\le1$ 上置

$$
g_q(x)=\Re\frac{i(1-q)x^{-q}}{\beta},\qquad
f_\pm(x)=1\pm\frac{g_{q_1}(x)-g_{q_2}(x)}3 .
$$

对这两个根，$g_q(0)=0$ 由连续延拓给出，$g_q(1)=1$，且 $\int_0^1g_q=\Re(i/\beta)=0$。两种密度都归一，扰动在圆周接缝两侧均为零。程序对整个根圆盘的外接区间使用 $\lVert g_q\rVert_\infty\le |1-q|/\beta$，得到 $\lVert f_\pm-1\rVert_\infty<0.668$，保证两者严格为正。

对 $t=1-s\in(0,w)$，若 $H''=g$，则 $S$ 在 $s$ 处的密度扰动为

$$
\frac{H(t)}{wv}-\frac{vH(t/v)}{w(v-w)}+\frac{wH(t/w)}{v(v-w)}.
$$

这是相位在三个顶点为 $t,t/v,t/w$ 的三角形上的积分。对 $H(x)=x^{2-q}$，代入后得到系数正比于 $(v-w)-v^q+w^q=0$。$g_q$ 为 $x^{2-q}$ 二阶导数的复常数倍的实部，故整个开上尾的密度差处处为零。每个固定偏移下的 $S$ 在分数部分的各区域上均有非零梯度，两个边界值没有原子。总概率又相同，因此删失符号的概率也相同。[所有正权重的分类](https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7362248264)

## 圆周距离的可计算下界

取 $\psi(x)=x(1-x)$，其两端一致，周期延拓相对于圆周最短弧距离是 1-Lipschitz。直接积分给出

$$
J_q=\int_0^1\psi(x)g_q(x)\,dx=
\Re\frac{i(1-q)}{\beta(2-q)(3-q)}.
$$

程序把两个完整根区间代入，得到 $\int\psi(f_- - f_+)=(2/3)(J_{q_2}-J_{q_1})\in[0.0016920,0.0016922]$。因此 $W_1(f_+\,dx,f_-\,dx)>0.00169$。这个数是所给密度对的认证下界。由测试函数对偶不等式即可得到它。

在本目录使用 FLINT 3.6.0 及 C11 编译器复算。

```sh
cc -std=c11 -O2 -Wall -Wextra -Werror prime-tail-density-certificate.c -o /tmp/prime-tail-density-certificate $(pkg-config --cflags --libs flint)
/tmp/prime-tail-density-certificate
```
