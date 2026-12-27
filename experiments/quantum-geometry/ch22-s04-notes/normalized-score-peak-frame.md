# Where the normalized Robin score peaks on the rays of one depth

Supports section 22.4 of *Geometric Intuition for Quantum Computing*, the sentence "the difference $i_{63}-i_1$ takes only the values 0 and 1, at most $\log_{64}(X\ln X)+O(1)$ depths up to $X$ have different values; the first split occurs at depth about $3.52194\times10^{68}$, where the two gates peak after 39 and 40 frames; at every earlier positive multiple of three, all odd parents of the layer share the first peak frame".

## 1. Definitions

$C=e^\gamma$, $h=\ln64$, $T(n)=\sigma(n)/(n\,C\ln\ln n)$. At depth $t\ge3$ the odd parents are the odd integers $q$ with $64^t<q<2\cdot64^t$. For such $q$ let $I(q)$ be the first $k\ge0$ at which $T(64^kq)$ is largest. Put

$$
F(y)=1+\frac{63}{64}\,\frac{\ln y}{\ln(1+h/y)}\qquad(y>1).
$$

A depth $t$ *splits* if two odd parents of depth $t$ have different values of $I$.

## 2. The threshold rule

**Lemma 1.** For odd $q$ with $\ln q\ge3h$, $I(q)$ is the first $k$ with $F(\ln q+kh)\le2\cdot64^k$.

*Proof.* Let $n_k=64^kq$, $Y_k=\ln n_k=\ln q+kh$, $D_k=\sigma(n_k)/n_k=(2-64^{-k})D$ with $D=\sigma(q)/q$, and $L_k=C\ln Y_k$. As in the [first-extremum note](first-extremum-order.md), $T_{k+1}$ is a positive weighted average of $T_k=D_k/L_k$ and $Q_k=(D_{k+1}-D_k)/(L_{k+1}-L_k)$, and $Q_k/Q_{k+1}>32$; so $I(q)$ is the first $k$ with $Q_k\le T_k$. Here $Q_k=\tfrac{63}{64}64^{-k}D/(C\ln(1+h/Y_k))$ and $T_k=(2-64^{-k})D/(C\ln Y_k)$. The factor $D/C$ cancels, and $Q_k\le T_k$ becomes $\tfrac{63}{64}\ln Y_k/\ln(1+h/Y_k)\le2\cdot64^k-1$, that is $F(Y_k)\le2\cdot64^k$. $\square$

The rule does not depend on the divisors of $q$, only on $\ln q$.

## 3. Two properties of $F$

$F$ is strictly increasing: $\ln y$ increases and $\ln(1+h/y)$ decreases. For $y\ge3h$ and $v>0$,
$$
F(y+v)\le(1+v/y)^2F(y).
$$
Indeed $\ln(y+v)=\ln y+\ln(1+v/y)\le(1+v/y)\ln y$ because $\ln y\ge1$. The function $y\ln(1+h/y)$ increases in $y$, so $\ln(1+h/y)/\ln(1+h/(y+v))\le(y+v)/y$. So $F-1$ grows by at most the factor $(1+v/y)^2$, and so does $F$. Finally $F(3h)>2$, so no ray of depth $t\ge3$ stops at $k=0$.

## 4. Theorem

1. If $q\le q'$ are odd parents of the same depth $t\ge3$, then $0\le I(q')-I(q)\le1$.
2. At most $\log_{64}(X\ln X)+O(1)$ depths $t\le X$ split.
3. When $t$ splits, the smallest odd parent stops at some $k$ and the largest at $k+1$.

*Proof.* (1) By Lemma 1 and the monotonicity of $F$, $I$ is nondecreasing in $q$. Let $k=I(q)$ and $y=\ln q+kh\ge3h$. Since $\ln q'-\ln q<\ln2<h$, we get $\ln q'+(k+1)h<y+2h$, and section 3 gives $F(\ln q'+(k+1)h)<(1+2/3)^2F(y)=\tfrac{25}{9}F(y)\le\tfrac{25}{9}\cdot2\cdot64^k<2\cdot64^{k+1}$. So $I(q')\le k+1$.

(2) and (3). By (1), a depth $t$ splits exactly when the smallest odd parent stops at some $k$ and the largest does not, so $F(y_{\min}+kh)\le2\cdot64^k<F(y_{\max}+kh)$ with $y_{\min},y_{\max}\in[th,th+\ln2)$. As $F$ is increasing and continuous, the equation $F(y)=2\cdot64^k$ has one solution $y^*_k$, and then $y^*_k-kh\in[th,th+\ln2)$. These intervals are disjoint for different $t$, so each $k$ is the split frame of at most one depth. For $t\le X$ we have $y_{\max}+kh\le(X+1+k)h$, so a split at frame $k$ needs $2\cdot64^k<F((X+1+k)h)=O((X+k)\ln(X+k))$, hence $64^k=O(X\ln X)$. So at most $\log_{64}(X\ln X)+O(1)$ frames, and hence depths, can occur. $\square$

So outside a set of depths of natural density zero, the depth alone fixes the frame at which an odd parent's ray reaches its largest score.

## 5. The first split among multiples of three

For a frame $k$, let $t_k$ be the first positive multiple of three at which the largest odd parent $2\cdot64^t-1$ still rises at frame $k$, that is $F(\ln(2\cdot64^t-1)+kh)>2\cdot64^k$. Before $t_k$ no parent rises at $k$, so no split occurs at frame $k$. After $t_k$, the smallest parent of depth $t+3$ has a larger logarithm than the largest parent of depth $t$, so every parent rises at $k$. Hence frame $k$ produces a split at a multiple of three only at $t_k$, and only if the smallest odd parent $64^{t_k}+1$ does not rise there. Once the largest parent stops at frame $k$, it stops at every later frame, because $F(y+h)\le(16/9)F(y)<64F(y)$.

The replay `replay/robin-hurwitz-products.py`, function `check_first_score_split`, computes every $t_k$ for $k\le39$ by doubling and integer bisection with 1000-bit Arb balls, writing the logarithm of each parent as $th+\ln(1+64^{-t})$, $th+\ln(64/63)+\ln(1-64^{-t}/64)$ or $th+\ln2+\ln(1-64^{-t}/2)$. It finds that for $k\le38$ the smallest parent also rises at $t_k$, and that $t_{39}=t_*=352193692838012617159905742305392653559253599036186438379914023221186\approx3.52194\times10^{68}$. At $t_*$ the parent of the constant gate 1, $(64^{t_*+1}-1)/63$, stops at frame 39, while the parent of gate 63, $2\cdot64^{t_*}-1$, rises at 39 and stops at 40. So $t_*$ is the first split among positive multiples of three, and gates 1 and 63 peak after 39 and 40 zero frames.

## 6. What the program checks

`normalized-score-peak-frame.py` (python-flint 0.9.0) compares Lemma 1 with direct Arb evaluation of $T(64^kq)$ for all 20000 odd $q$ in $(64^3,64^3+40000]$, checks $F(3h)>2$, the constants $25/9<32$ and $16/9<64$, the inequality of section 3 on a grid, and property (1) at every depth $t\le3000$. It then solves $F(y)=2\cdot64^k$ for $k=1,\dots,12$ and finds one split depth, $t=109428542$ at frame 5, which is not a multiple of three. It prints `PASS 10 checks`. The exact depth $t_*$ is checked by the replay named in section 5.

First posted as a discussion comment on the book repository.
