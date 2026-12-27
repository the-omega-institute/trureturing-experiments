# 记录链的落点概率与玻恩权重

本文接着《量子计算的几何直觉》附录 J 第三节“列标每拍读出时：逐条记录与落点的统计”，下文的“书页”指这一节。本文由一位作者写成。第二位读者以找错为目的，逐步重推了第 1 至 6 节与 7.1 至 7.5，并另写程序核对，结论是定理与推论成立；意见与归档时的处理见[复核意见](klein64-record-chain-landing-review.md)，按意见改过的地方在下文用“〔按复核改〕”标出。没有形式化，没有查文献。

**标记。** 〔推导〕是写全步骤的手工推导；〔精确〕是有理数或整数运算；〔浮点〕是数值，只作旁证。

## 0. 结论

记录链照书页的定义（附录 J 的“列标每拍读出时”一节）： $m$ 个槽， $0<c<1$，读到槽 $j$ 时把 $u_j$ 乘以 $c^{-2}$，读到 $j$ 的概率正比于 $u_j\bigl((1-c^2)u_j+c^2U\bigr)$， $U=\sum_ku_k$， $w=u/U$。 $\pi_i(w)$ 是落进槽 $i$ 的概率。

**定理。**〔推导〕 设 $m\ge2$， $0<c<1$， $w_i\ge w_k>0$。则
$$
\frac{\pi_i(w)}{\pi_k(w)}\ \ge\ \frac{w_i}{w_k},
$$
等号只在 $w_i=w_k$ 时成立。权重是任意实数，不必在同一个格点上。权重为零的槽从不被读到，去掉即可，以下设各槽的权重都是正的。

**推论。**〔推导〕 设 $w_1\ge w_2\ge\dots\ge w_m>0$。

1. $\pi_i/w_i$ 随 $i$ 不增。
2. 对每个 $1\le k<m$， $\pi_1+\dots+\pi_k\ge w_1+\dots+w_k$，等号只在全部权重相等时成立。
3. 特别地，最大的槽 $\pi_1\ge w_1$，最小的槽 $\pi_m\le w_m$，等号都只在全部权重相等时成立（第 2 条取 $k=1$ 与 $k=m-1$）。〔按复核改：补上等号条件〕

书页留下的问题因此全部是肯定的：三个槽时最大的槽的落点概率不低于、最小的槽不高于它的玻恩权重；任意槽数时也是；并且有更强的“前 $k$ 大之和”。 $c$ 取遍 $(0,1)$，证明不用数值。 $c=0$ 时 $\pi_i=w_i^2/\sum_kw_k^2$，定理与推论直接成立。

*推论的证明。* 第 1 条就是定理。记 $\lambda_i=\pi_i/w_i$， $\sum_iw_i\lambda_i=1$。 $\lambda_i$ 不增，所以它在前 $k$ 个槽上按 $w$ 加权的平均不小于在后 $m-k$ 个槽上的平均，从而不小于总平均 $1$。等号要求前后两段的平均相等，即 $\lambda$ 是常数，由定理的等号条件，权重全部相等。 $\square$

**证明的思路。** 只看一对槽，叫槽 $1$ 和槽 $2$， $w_1\ge w_2$。

- 落进槽 $1$ 的每条路径都有“这一对最后一次打平”的时刻，下一次读到的必是槽 $1$，以后槽 $1$ 的读数一直领先。落进槽 $2$ 也一样。打平时两者的读出概率之比至少是 $w_1/w_2$，这已经给出定理里的比。
- 剩下要比较的是“从此一直领先并且赢”的概率：一边是大的槽多读了一次，另一边是小的槽多读了一次。这两个状态只差把这一对的权重对调（第 4 节的 (E)）。
- 两个权重相差至少 $c^{-2}$ 倍时，用一个耦合直接比较（第 5 节）。相差不到 $c^{-2}$ 倍时，把一个状态连续地变成另一个，导数不小于沿途各步的协方差之和，再证明每个协方差都非负（第 6 节）。

**证据等级。** 第 1–6 节与 7.1–7.4 各步都是〔推导〕，步骤写全。多项式恒等式由第 8 节的程序 `recheck.py` 的阶段 A 逐项核对〔精确〕，代数不等式在阶段 B 的有理点上抽样核对〔精确〕。阶段 C、D 用带上下界的落点概率直接核对各条引理与定理〔浮点〕，证明不依赖它们。7.6 记一条不成立的加强。没有形式化。

## 1. 记号

$q=c^2$， $\epsilon=1-q$。状态是 $u\in(0,\infty)^m$， $U=\sum_ju_j$， $w=u/U$。

- $Q_j=qU+\epsilon u_j$， $D=\sum_ju_jQ_j=qU^2+\epsilon\sum_ju_j^2$，读到 $j$ 的概率 $P_j=u_jQ_j/D$。
- 读到 $j$ 之后的状态 $u^{(j)}$： $u_j\mapsto u_j/q$，其余不变。总和变成 $U+(1/q-1)u_j=Q_j/q$。
- $qU<Q_j<U$，所以对任意 $i,j$， $q<Q_i/Q_j<1/q$； $u_i\ge u_j$ 时 $Q_i\ge Q_j$。
- 一切概率只依赖 $u$ 的比例。

$u(t)$ 是读了 $t$ 次之后的状态， $u(0)$ 是初态。

## 2. 以概率一落定

**引理 1。**

(a) 从任何状态出发，以后每次都读到当前最大的那个槽（并列时取编号最小的）的概率不小于 $\beta=\prod_{n\ge0}\bigl(1+(m-1)q^n\bigr)^{-1}>0$。

(b) 以概率一，从某一步起只读到同一个槽，记作 $J$。 $w(u(t))$ 趋于第 $J$ 个顶点， $\pi_i(u)=\mathbb P_u(J=i)$，并且每个 $\pi_i(u)>0$。

(c) 令 $L(u)=1-\max_jP_j(u)$。则 $\mathbb E_u\sum_{t\ge0}L(u(t))\le\dfrac{m-1}{(1-q)\beta}$，与 $u$ 无关。

*证明。* (a) 连读 $n$ 次最大的槽 $\ell$ 之后， $u_k/u_\ell\le q^n$、 $Q_k\le Q_\ell$（$k\ne\ell$），所以 $(1-P_\ell)/P_\ell\le(m-1)q^n$， $P_\ell\ge\bigl(1+(m-1)q^n\bigr)^{-1}$。

(b) 记这个事件为 $\mathcal A$。由 (a)，在每个时刻 $t$，给定到那时为止的读出， $\mathcal A$ 的条件概率不小于 $\beta$；而条件概率以概率一收敛到 $\mathbf 1_{\mathcal A}$（莱维零一律），所以 $\mathbf 1_{\mathcal A}\ge\beta$， $\mathbb P(\mathcal A)=1$。连读足够多次槽 $i$ 就使它成为最大的，再用 (a)， $\pi_i>0$。

(c) 把时间按“读到不是当时最大者的槽”切成段。一段里第 $n$ 步（$n=0,1,\dots$）有 $L\le(m-1)q^n$，一段的总和不超过 $\frac{m-1}{1-q}$。由 (a)，段数超过 $n$ 的概率不超过 $(1-\beta)^n$。 $\square$

## 3. 槽 1 的时钟

把记录链嵌进连续时间：在状态 $u$，槽 $j$ 以速率 $u_jQ_j/Q_1$ 被读到。速率之比就是 $P_j$ 之比，所以读出的顺序与记录链同分布。槽 $1$ 的速率是 $u_1$，只在读到槽 $1$ 时改变。其余各槽叫**对手**。

最后总是同一个槽被读到，它的速率按 $1/q$ 的幂增长，所以无穷多次读出全部发生在一个有限的时刻 $\zeta$ 之前。落点是槽 $1$，当且仅当对手在 $\zeta$ 之前一共只被读到有限次。

**一直领先并且赢。** 对整数 $n\ge0$，令
$$
e(u,n)=\mathbb P_u\bigl(J=1,\ \text{且对每个 }t\ge0,\ n+N_1(t)-N_2(t)\ge0\bigr),
$$
$N_j(t)$ 是前 $t$ 次读出里槽 $j$ 的次数。约定 $n<0$ 时 $e(u,n)=0$。 $n\ge0$ 时 $0<e(u,n)\le1$（一直读到槽 $1$ 有正的概率： $1-P_1$ 沿途几何地趋于零）。

**引理 2（比较）。** 设 $x_1\ge y_1/q$， $x_j\le y_j$（$j\ge2$）， $n_x\ge n_y$。则 $e(x,n_x)\ge e(y,n_y)$。

*证明。* 设 $X$、 $Y$ 是从 $x$、 $y$ 出发的链， $\lambda=x_1/y_1\ge1/q$。把 $X$ 的时钟放慢 $\lambda$ 倍，两边读到槽 $1$ 的速率就都是 $y_1$，让它们同时读到槽 $1$；于是始终 $x_1=\lambda y_1$（这里 $x,y$ 也表示当前状态）。放慢之后， $X$ 读到对手 $j$ 的速率是 $\frac{x_jQ_j(x)}{\lambda Q_1(x)}$。只要当前 $x_j\le y_j$（$j\ge2$），就有
$$
\frac{x_jQ_j(x)}{\lambda Q_1(x)}\le\frac{y_jQ_j(y)}{Q_1(y)}\qquad(j\ge2).
\tag{1}
$$
若 $y_j\ge y_1$：右边不小于 $y_j$，左边不超过 $\frac{x_j}{\lambda q}\le x_j$。若 $y_j<y_1$：则 $x_j\le y_j<y_1<x_1$， $Q_j(x)\le Q_1(x)$，左边不超过 $x_j/\lambda\le qx_j$，右边不小于 $qy_j$。

所以可以让 $X$ 每次读到对手 $j$ 的时候 $Y$ 也读到 $j$（$Y$ 另外还会单独读到一些）。读后 $x_j\le y_j$ 仍成立，(1) 一直可用。于是在 $Y$ 的 $\zeta$ 之前的每一时刻，两边槽 $1$ 的读数相同， $X$ 里每个对手的读数不超过 $Y$ 里的。（$Y$ 不落进槽 $1$ 时， $Y$ 的 $\zeta$ 到了 $X$ 可能还没有走完，此后让 $X$ 按自己的速率独立地走下去；下面只用到 $Y$ 落进槽 $1$ 的事件。〔按复核改：原稿少这一句；复核意见第 2.3 节另有一个不用连续时间的证明〕）若 $Y$ 落进槽 $1$ 并且一直满足 $n_y+N_1-N_2\ge0$，则到 $\zeta$ 为止 $X$ 也读到槽 $1$ 无穷多次，而对手只读到有限次，所以 $X$ 落进槽 $1$，并且一直满足 $n_x+N_1-N_2\ge0$。 $\square$

**引理 3（槽 1 迟早被读到一次的概率）。** 若某个对手 $j$ 有 $u_j\ge u_1$，则从 $u$ 出发，槽 $1$ 至少被读到一次的概率不超过 $\dfrac{u_1}{(1-q)u_j}$。

*证明。* 先不让槽 $1$ 被读到，只看对手们。此时 $u_1$ 不变， $u_j$ 只增不减，所以始终 $Q_j\ge Q_1$，对手 $j$ 的速率不小于它当前的权重：读过 $n$ 次之后不小于 $q^{-n}u_j$。于是无穷多次读出所用的时间 $\zeta'$ 满足 $\mathbb E\zeta'\le\sum_{n\ge0}q^n/u_j=\frac1{(1-q)u_j}$。在第一次读到之前，槽 $1$ 的速率一直是 $u_1$，所以它的第一次读出是一个与此独立的、速率 $u_1$ 的指数时间。它早于 $\zeta'$ 的概率是 $\mathbb E\bigl(1-\exp(-u_1\zeta')\bigr)\le u_1\mathbb E\zeta'$。 $\square$

## 4. 最后一次打平

固定一对槽，编号为 $1$、 $2$，设 $u_1\ge u_2$。 $N(t)=N_1(t)-N_2(t)$， $N(0)=0$。 $\sigma$ 是把第 $1$、 $2$ 两个坐标对调。

设 $J=1$。槽 $2$ 只被读到有限次，槽 $1$ 被读到无穷多次，所以 $N(t)\to+\infty$。设 $\tau$ 是最后一个使 $N(\tau)=0$ 的时刻。 $N$ 每步至多变 $1$，所以第 $\tau+1$ 次读到的是槽 $1$，此后一直 $N\ge1$。反过来，若 $N(t)=0$，下一次读到槽 $1$，以后一直 $N\ge1$，并且 $J=1$，那么 $\tau=t$。对 $\tau$ 的取值求和，再用马尔可夫性，
$$
\pi_1(u)=\sum_{t\ge0}\mathbb E_u\Bigl[\mathbf 1_{N(t)=0}\,P_1(u(t))\,e\bigl(u(t)^{(1)},0\bigr)\Bigr].
\tag{2}
$$
把两个槽对调，
$$
\pi_2(u)=\sum_{t\ge0}\mathbb E_u\Bigl[\mathbf 1_{N(t)=0}\,P_2(u(t))\,e\bigl(\sigma(u(t)^{(2)}),0\bigr)\Bigr].
\tag{3}
$$
$N(t)=0$ 时槽 $1$ 与槽 $2$ 的读数相同， $u_1(t)/u_2(t)=u_1/u_2\ge1$，因此 $Q_1(u(t))\ge Q_2(u(t))$，
$$
\frac{P_1(u(t))}{P_2(u(t))}=\frac{u_1}{u_2}\cdot\frac{Q_1(u(t))}{Q_2(u(t))}\ge\frac{u_1}{u_2}.
\tag{4}
$$
所以只要证明下面这条，逐项比较 (2) 与 (3) 就得到 $\pi_1(u)\ge\frac{u_1}{u_2}\pi_2(u)$。

> **(E)** 对任意 $x_1\ge x_2>0$ 与 $r\in(0,\infty)^{m-2}$， $\ e\bigl((x_1/q,\,x_2,\,r),0\bigr)\ \ge\ e\bigl((x_2/q,\,x_1,\,r),0\bigr)$。

用法： $u(t)=(x_1,x_2,r)$ 时， $u(t)^{(1)}=(x_1/q,x_2,r)$， $\sigma(u(t)^{(2)})=(x_2/q,x_1,r)$。

**等号。** 若 $u_1>u_2$，则 (4) 是严格的。(3) 里 $t=0$ 的一项是正的，所以 $\pi_1(u)>\frac{u_1}{u_2}\pi_2(u)$。若 $u_1=u_2$，由对称 $\pi_1=\pi_2$。

## 5. (E)， $x_1\ge x_2/q$

用引理 2，取 $x=(x_1/q,x_2,r)$， $y=(x_2/q,x_1,r)$， $n_x=n_y=0$。条件是 $x_1/q\ge\frac1q\cdot\frac{x_2}q$ 与 $x_2\le x_1$，都成立。 $\square$

## 6. (E)， $x_2\le x_1\le x_2/q$

### 6.1 沿路径的导数

令 $\mathsf D=u_1\partial_{u_1}-u_2\partial_{u_2}$， $R_j=u_jQ_j$，于是 $P_j=R_j/D$， $D=\sum_jR_j$。记 $g_j=\mathsf D\ln R_j$， $\bar g=\sum_jP_jg_j=\mathsf D\ln D$，则 $\mathsf DP_j=P_j(g_j-\bar g)$。直接计算，
$$
g_1=1+\frac{u_1-qu_2}{Q_1},\qquad g_2=-1+\frac{qu_1-u_2}{Q_2},\qquad g_j=\frac{q(u_1-u_2)}{Q_j}\quad(j\ge3).
\tag{5}
$$
由 $Q_1\ge u_1+qu_2$， $Q_2\ge u_2+qu_1$， $Q_j\ge q(u_1+u_2)$，得 $0\le g_1\le2$， $-2\le g_2\le0$， $\lvert g_j\rvert\le1$。

对 $n\ge0$ 与状态 $u$，记
$$
a_1=e(u^{(1)},n+1),\quad a_2=e(u^{(2)},n-1),\quad a_j=e(u^{(j)},n)\ (j\ge3),\qquad C(u,n)=\sum_jP_j(g_j-\bar g)\,a_j .
$$
$C(u,n)$ 是 $a$ 与 $g$ 在分布 $P$ 下的协方差。

**引理 4。** 若对每个 $n\ge0$ 与每个满足 $u_1\ge u_2$ 的状态 $u$ 都有 $C(u,n)\ge0$，则 (E) 对 $x_2\le x_1\le x_2/q$ 成立。

*证明。* 先取有限的步数。令 $f_n^{0}=w_1$（$n\ge0$）， $f_n^{M}=0$（$n<0$），
$$
f_n^{M+1}(u)=P_1f_{n+1}^{M}(u^{(1)})+P_2f_{n-1}^{M}(u^{(2)})+\sum_{j\ge3}P_jf_n^{M}(u^{(j)})\qquad(n\ge0).
$$
这就是 $f_n^M(u)=\mathbb E_u\bigl[\mathbf 1_{\mathcal G_M}\,w_1(u(M))\bigr]$，事件 $\mathcal G_t$ 是“对每个 $t'\le t$， $n(t')=n+N(t')\ge0$”。每个 $f_n^M$ 是光滑函数，取值在 $[0,1]$。由引理 1(b)， $w_1(u(M))\to\mathbf 1_{J=1}$，所以 $f_n^M(u)\to e(u,n)$。

$u\mapsto u^{(j)}$ 只是把一个坐标乘以常数，与 $\mathsf D$ 可交换。对上式求导并逐步展开，
$$
\mathsf Df_n^{M}(u)=\mathbb E_u\Bigl[\sum_{t=0}^{M-1}\mathbf 1_{\mathcal G_t}\,C^{M-1-t}(u(t),n(t))\Bigr]+\mathbb E_u\bigl[\mathbf 1_{\mathcal G_M}(\mathsf Dw_1)(u(M))\bigr],
\tag{6}
$$
$C^{k}$ 是在 $C$ 的定义里把 $e(\cdot,n')$ 换成 $f^{k}_{n'}$。

- 最后一项非负： $\mathsf Dw_1=w_1(1-w_1)+w_1w_2\ge0$。
- $\lvert C^k(u,n)\rvert\le\sum_jP_j\lvert g_j-\bar g\rvert\le8L(u)$， $L$ 是引理 1(c) 里的量：设 $P_{j^*}$ 最大， $\lvert g_j-g_{j^*}\rvert\le4$，所以 $\sum_jP_j\lvert g_j-g_{j^*}\rvert\le4L$， $\lvert\bar g-g_{j^*}\rvert\le4L$。由引理 1(c)，(6) 右边的和被一个可积的量控制，并且 $\mathsf Df_n^M$ 有与 $u$、 $M$ 无关的下界。
- $k\to\infty$ 时 $C^k(u,n)\to C(u,n)$。

令 $M\to\infty$，由控制收敛，
$$
\liminf_{M\to\infty}\mathsf Df_0^M(u)\ \ge\ \mathbb E_u\Bigl[\sum_{t\ge0}\mathbf 1_{\mathcal G_t}\,C(u(t),n(t))\Bigr].
\tag{7}
$$

取路径 $v(s)=(x_2\exp(s)/q,\;x_1\exp(-s),\;r)$， $0\le s\le S=\ln(x_1/x_2)$。它从 $(x_2/q,x_1,r)$ 走到 $(x_1/q,x_2,r)$，并且 $\frac{d}{ds}F(v(s))=(\mathsf DF)(v(s))$。路径上 $\frac{v_1}{v_2}=\frac{x_2}{qx_1}\exp(2s)\ge1$，这里用到 $x_1\le x_2/q$。从 $v(s)$ 出发，在 $\mathcal G_t$ 上 $\frac{u_1(t)}{u_2(t)}=q^{-N(t)}\frac{v_1}{v_2}\ge1$。所以 (7) 右边的每个 $C$ 都非负。最后由法图引理，
$$
e(v(S),0)-e(v(0),0)=\lim_{M\to\infty}\int_0^S(\mathsf Df_0^M)(v(s))\,ds\ \ge\ \int_0^S\liminf_{M\to\infty}(\mathsf Df_0^M)(v(s))\,ds\ \ge\ 0.\qquad\square
$$

### 6.2 协方差非负

**引理 5。** 设 $n\ge0$， $u_1\ge u_2$。则 $C(u,n)\ge0$。

*证明。* $C$ 只依赖 $u$ 的比例，设 $U=1$。记 $\Delta=u_1-u_2\ge0$， $\Sigma=u_1+u_2$， $T=q+\epsilon\Sigma$。由 (5)，
$$
R_1g_1+R_2g_2=\Delta(T+\Sigma),\qquad \sum_jR_jg_j=2\Delta T,\qquad \bar g=\frac{2\Delta T}D\ge0,
\tag{8}
$$

$$
P_j(\bar g-g_j)=\frac{\Delta}{D}\,u_j\Bigl(\frac{2TQ_j}{D}-q\Bigr)\qquad(j\ge3).
\tag{9}
$$
（$R_1g_1+R_2g_2=u_1Q_1-u_2Q_2+u_1^2-u_2^2$， $u_1Q_1-u_2Q_2=\Delta T$； $j\ge3$ 的各项合计 $q\Delta(1-\Sigma)$。）

由引理 2，对每个 $j\ge2$， $a_1\ge a_j$： $u^{(1)}$ 的第 $1$ 个坐标是 $u^{(j)}$ 的 $1/q$ 倍，其余坐标不大于 $u^{(j)}$ 的，计数也不小。又 $n+1\ge0$，所以 $a_1>0$。由 (5)， $g_2\le0\le\bar g$。

**情形 A：对每个 $j\ge3$， $2TQ_j\ge qD$。** 由 (9)， $j\ge3$ 时 $g_j\le\bar g$； $j=2$ 也是。 $\sum_jP_j(g_j-\bar g)=0$，所以
$$
C(u,n)=\sum_{j\ge2}P_j(\bar g-g_j)(a_1-a_j)\ge0 .
$$

两个槽时没有 $j\ge3$。三个槽时总是情形 A： $TQ_3=q+\epsilon^2u_3\Sigma\ge q\ge qD$。 $c^2\ge\frac12$ 时对任意槽数也总是情形 A： $2TQ_j\ge2q^2\ge q\ge qD$。

**情形 B：某个 $j\ge3$ 有 $2TQ_j<qD$。** 由 $Q_j>q$ 得
$$
2T<D .
\tag{10}
$$
又 $T\ge q$， $D\le1$，所以 $2q<1$。

*第一步：对手 $j$ 重的时候， $a_j$ 比 $a_1$ 小得多。* 设 $j\ge3$， $u_j\ge qu_1$。则
$$
a_j\le\frac{qD}{\epsilon u_j}\,a_1 .
\tag{11}
$$
从 $u^{(j)}$ 出发，槽 $1$ 要赢，至少要被读到一次。 $u^{(j)}$ 里对手 $j$ 的权重是 $u_j/q\ge u_1$，由引理 3，被读到一次的概率不超过 $\frac{qu_1}{\epsilon u_j}$。刚读到第一次之后，状态 $y$ 满足 $y_1=u_1/q$， $y_k\ge u_k$（$k\ge2$），计数不超过 $n+1$。把它与从 $u$ 连读两次槽 $1$ 的状态 $z=(u_1/q^2,u_2,\dots,u_m)$、计数 $n+2$ 比较，引理 2 给出 $e(y,\cdot)\le e(z,n+2)$。而 $a_1\ge P_1(u^{(1)})\,e(z,n+2)$。所以
$$
a_j\le\frac{qu_1}{\epsilon u_j}\cdot\frac{a_1}{P_1(u^{(1)})} .
$$
剩下要 $P_1(u^{(1)})\ge u_1/D$。代入 $u^{(1)}$，两边通分之后，它等价于
$$
\epsilon u_1\bigl[(1+q)D-2q^2-\epsilon(1+2q)u_1\bigr]\ge0 .
\tag{12}
$$
由 (10)， $D>2T\ge2q+2\epsilon u_1$，方括号大于 $2q+2\epsilon(1+q)u_1-\epsilon(1+2q)u_1>0$。(11) 得证。

*第二步：求和。* $j=2$ 用 $g_2\le\bar g$ 与 $a_2\le a_1$。 $j\ge3$ 里 $g_j>\bar g$ 的各项是非负的，去掉。由 (8)、(9)，
$$
C(u,n)\ \ge\ \frac{\Delta a_1}{D}\Bigl[A-\sum_{j\ge3}B_j\Bigr],\qquad
A=T+\Sigma-\frac{2T(R_1+R_2)}{D},\qquad
B_j=u_j\,\frac{a_j}{a_1}\Bigl(\frac{2TQ_j}{D}-q\Bigr)^{+}.
$$

- $R_1+R_2=q\Sigma+\epsilon(u_1^2+u_2^2)\le\Sigma T$。连同 (10)， $A\ge T+\Sigma-\Sigma T$。
- 由 (10)， $\frac{2TQ_j}D-q=\frac{2T\epsilon u_j}D-q\bigl(1-\frac{2T}D\bigr)\le\frac{2T\epsilon u_j}D$。若 $u_j\ge qu_1$，用 (11)， $B_j\le\frac{qD}{\epsilon}\cdot\frac{2T\epsilon u_j}{D}=2qTu_j$。若 $u_j<qu_1$，用 $a_j\le a_1$ 与 $D>2T\ge2\epsilon u_1$， $B_j\le\frac{2T\epsilon qu_1u_j}{D}\le qTu_j$。

$\sum_{j\ge3}u_j=1-\Sigma$， $2q<1$，所以 $\sum_{j\ge3}B_j\le2qT(1-\Sigma)\le T(1-\Sigma)$，
$$
C(u,n)\ \ge\ \frac{\Delta a_1}{D}\bigl[T+\Sigma-\Sigma T-T(1-\Sigma)\bigr]=\frac{\Delta\,\Sigma\,a_1}{D}\ \ge0 .\qquad\square
$$

引理 4、引理 5 给出 (E) 在 $x_2\le x_1\le x_2/q$ 时成立，第 5 节给出其余情形，第 4 节给出定理。 $\blacksquare$

## 7. 补充

**7.1 优超。**〔推导〕 $\pi_i/w_i$ 与 $w_i$ 都随 $i$ 不增，所以 $\pi_1\ge\pi_2\ge\dots\ge\pi_m$，推论第 2 条就是“落点分布优超初始权重”。于是对每个凸函数 $\varphi$， $\sum_i\varphi(\pi_i)\ge\sum_i\varphi(w_i)$（卡拉马塔不等式）。例如落点分布的熵不大于玻恩权重的熵。

**7.2 自己的权重变大，落点概率不变小。**〔推导〕 固定其余的 $u_k$， $\pi_1$ 随 $u_1$ 不减，对任意 $m$ 与任意 $0<c<1$ 成立。

*证明。* 添一个权重为零的槽，编号为 $2$。它从不被读到， $P_2\equiv0$，各式里含 $j=2$ 的项都是零（$g_2$ 不必有定义），引理 1(b) 的“每个 $\pi_i>0$”不包括它，引理 2 的 (1) 在 $j=2$ 处是 $0\le0$〔按复核改：原稿没有交代〕。所以 $n\ge0$ 时 $e(u,n)=\pi_1(u)$，引理 1–5 的证明在 $u_2=0$ 时照样成立，条件 $u_1\ge u_2$ 自动满足。 $\mathsf D$ 只剩 $u_1\partial_{u_1}$。沿路径 $(x\exp(s),0,r)$ 用 (7)、引理 5 和法图引理。 $\square$

**7.3 两个槽时更强。**〔推导〕 $m=2$ 时， $N(t)=0$ 的状态都与初态成比例，(4) 的左边恒等于 $p_1/p_2$， $p_j=w_jZ_j/\bar Z$ 是第一次读到 $j$ 的概率。所以 $w_1\ge w_2$ 时 $\pi_1/\pi_2\ge p_1/p_2$，即 $\pi_1\ge p_1\ge w_1$。

**7.4 领先者的显式下界。**〔推导〕 对任意 $m$，把其余各槽并成一个槽，槽 $1$ 的落点概率不会变大：
$$
\pi_1(w)\ \ge\ 1-\pi_2\Bigl(\frac{w_1}{1-w_1}\Bigr),
$$
右边的 $\pi_2(r)$ 是书页第 3 条的两槽封闭式。 $w_1>\frac12$ 时右边大于 $w_1$，差额是显式的。

*证明。* 用第 3 节的时钟。记 $V=\sum_{j\ge2}u_j$， $U=u_1+V$。对手的总速率是
$$
\frac{qUV+\epsilon\sum_{j\ge2}u_j^2}{Q_1}\le\frac{V(qU+\epsilon V)}{Q_1}=V\,\frac{V+qu_1}{u_1+qV}.
$$
右端是两个槽 $(u_1,V)$ 的链里对手的速率，随 $V$ 增大。读到对手 $j$ 时， $V$ 变成 $V+(1/q-1)u_j\le V/q$；两个槽的链里，对手被读到一次恰好乘以 $1/q$。让两边同时读到槽 $1$，并且每次读到对手时两个槽的链也读到对手，则两个槽的链里对手的权重始终不小于 $V$。所以它的对手只被读到有限次时，原来的链也是。 $\square$

**7.5 证明在哪里用到各条件。** $x_1\le x_2/q$ 只用来保证路径上始终 $u_1\ge u_2$。情形 B 只在 $m\ge4$ 且 $c^2<\frac12$ 时出现。所以三个槽的证明只要引理 1、2、4 与情形 A。

**7.6 一条不成立的加强。**〔按复核改：原稿把它记作没有找到反例的开放问题〕 $m\ge3$ 时， $w_i\ge w_k$ 是否总有
$$
\frac{\pi_i}{\pi_k}\ \ge\ \frac{p_i}{p_k}=\frac{w_iZ_i}{w_kZ_k}\ ?
$$
它比定理强，因为 $Z_i\ge Z_k$；两个槽时成立（7.3）； $c\to0$ 时两边趋于相等。**一般不成立**： $62$ 个槽以上，每个槽数都有反例。 $73$ 个槽以上是第二位读者的〔推导〕， $62$ 到 $77$ 个槽是同一位读者的〔精确〕上下界，都在复核意见第 6 节。例： $c=\tfrac1{10}$， $102$ 个槽， $u=(\tfrac{11}{10},1,\tfrac3{20},\dots,\tfrac3{20})$，左边除以右边再减 $1$ 是 $-3.497\times10^{-5}$；同一组里 $\pi_1/\pi_2=1.19376>1.1$，定理照样成立。 $3$ 到 $61$ 个槽时这条加强是否成立，不知道； $62$ 是搜索到的，不保证最小。`recheck.py` 的阶段 E 查的是三到六个槽，在那里没有反例〔浮点〕。

道理：先读到一个轻的对手，总权重变大，(4) 里的 $Q_1/Q_2$ 降到初态的值以下，下一次读出对小的槽更有利。一个对手的这份作用很弱，对手多到七十来个就盖过两个槽自己的较量。逐步的版本在三个槽就不成立： $c=0.05$、 $u=(1.5,1,0.1)$ 时 $\pi_1/\pi_2$ 是 $2.2452$，读到一次槽 $3$ 之后降到 $2.1901$〔精确，复核的 `strong_counterexample.py` 阶段 E〕。

可以代替它的一条： $c^2\ge\tfrac12$ 时，前 $k$ 大的槽的落点概率之和不小于它们第一次被读到的概率之和，特别地 $\pi_1\ge p_1\ge w_1$。它由第二位读者推出，在复核意见第 6.3 节；归档的人逐步读过，没有发现问题。 $c^2<\tfrac12$ 时没有证明，数值上没有反例。

**7.7 没有做的。** 三个以上的槽里 $\pi$ 的封闭式没有找到，也没有证明它不存在。 $w_1<\frac12$ 且 $c^2<\frac12$ 时没有 $\pi_1-w_1$ 的显式下界（$c^2\ge\frac12$ 时 7.6 末段给出 $\pi_1-w_1\ge p_1-w_1$）。7.6 的加强在 $3$ 到 $61$ 个槽时是否成立。

## 8. 核对

作者的程序是 [klein64-record-chain-landing/recheck.py](klein64-record-chain-landing/recheck.py)，只用标准库：

~~~sh
cd experiments/ch39-omega-research/replay/klein64-record-chain-landing
python3 -B recheck.py   # 约两分钟
~~~

末行是 `RESULT: as stated`；有一项不符时末行是 `RESULT: FAILED`（退出状态恒为 0，以末行为准）。第二位读者自己写的程序在 [klein64-record-chain-landing/review/](klein64-record-chain-landing/review/)，用法与结果见复核意见。

| 阶段 | 核对什么 | 等级 | 结果 |
| --- | --- | --- | --- |
| A | (5)、(8)、(12)、 $TQ_3=qU^2+\epsilon^2u_3\Sigma$ 等恒等式， $m=2,\dots,6$，两边当作 $q,u_1,\dots,u_m$ 的多项式 | 〔精确〕 | 51 条全部逐项相等 |
| B | (1)，引理 1(a)， $g$ 的界，(9)，情形 A、B 的划分，(10)， $P_1(u^{(1)})\ge u_1/D$， $B_j\le2qTu_j$， $A-\sum_jB_j\ge\Sigma$；有理点抽样 | 〔精确〕 | 没有违反；引理 5 的六万组里情形 B 有 21396 组， $u_2=0$ 有 7921 组 |
| C | 引理 2、3、5，(E)，(11)，7.2；(2)、(3) 两边相比；(7) 的协方差之和与差商算出的导数相比 | 〔浮点〕 | 没有违反；(2)、(3) 两边相差不到 $10^{-14}$，导数相差不到 $10^{-5}$ |
| D | 定理、推论、7.4；两个槽时与书页的封闭式相比；与书页的蒙特卡罗频率相比（$c=0.9$、 $0.97$） | 〔浮点〕 | 1452 组权重、6690 对槽没有违反；权重不等的 5514 对，严格不等式都由上下界确认；与封闭式相差不到 $10^{-10}$ |
| E | 7.6 的加强，两到六个槽 | 〔浮点〕 | 6690 对没有反例； $62$ 个槽以上有反例，见 7.6 |

阶段 C、D 的概率都带上下界：从初态起把概率质量逐层往前推，停下的地方用引理 1(a) 与引理 3 的界计入误差。 $c$ 的范围随槽数缩小：两个槽到 $0.8$，三个槽到 $0.72$，四、五、六个槽到 $0.55$、 $0.42$、 $0.33$。

作者另把程序故意改错八处（恒等式的系数、不等式的常数、引理的条件、定理的指数），八次都报 `FAILED`；改错用的脚本没有归档。
