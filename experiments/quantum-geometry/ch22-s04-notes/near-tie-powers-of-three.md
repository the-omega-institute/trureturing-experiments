# Near ties between the two candidate frames, inside any prefix

Supports section 22.4 of *Geometric Intuition for Quantum Computing*, the paragraph "how close can the margins of the two candidates be?": inside any ordered prefix, powers of 3 have their unique minimum after $k$ or after $k+1$ frames, the adjacent difference has either sign and size $O_P(64^{-2k})$, and in prefix 72 the start $b=313\,791\,984\,898$ gives a difference in $(4.95,4.96)\times10^{-22}$ with the minimum at frame 6.

## 1. Statement

Let $C=e^\gamma$, $h=\ln64$, $R(n)=C\ln\ln n-\sigma(n)/n$ and $\Delta_k(n)=R(64^{k+1}n)-R(64^kn)$. A sentinel prefix is an integer $H\ge1$; the integer $n$ lies in the prefix if $H\,64^r\le n<(H+1)\,64^r$ for some $r\ge0$.

**Theorem.** For every $H$ there are constants $K_H$ and $M_H$ such that for every $k\ge K_H$ there are $n_-=3^{b_-}$ and $n_+=3^{b_+}$ in the prefix $H$ with
$$
0<\Delta_k(n_-)<M_H\,64^{-2k},\qquad -M_H\,64^{-2k}<\Delta_k(n_+)<0 .
$$
The ray $64^jn_-$ has its unique minimum at $j=k$, and the ray $64^jn_+$ at $j=k+1$. Every margin on both rays is at least $C\ln\ln n-3$.

## 2. The increment for powers of 3

For $n=3^b$, $\sigma(64^j3^b)/(64^j3^b)=(2-2^{-6j})\cdot\tfrac32(1-3^{-b-1})$. With $x=kh+b\ln3$ and $d=\tfrac32\cdot\tfrac{63}{64}=\tfrac{189}{128}$,

$$
\Delta_k(3^b)=C\ln\Bigl(1+\frac hx\Bigr)-d\,64^{-k}\bigl(1-3^{-b-1}\bigr).
$$

The divisor ratio stays below $2\cdot\tfrac32=3$ along the whole ray, which gives the lower bound $C\ln\ln n-3$ on every margin.

## 3. Proof

**The crossing.** Put $\varphi(b)=C\ln(1+h/x)-d\,64^{-k}$, the increment with the tiny factor $1-3^{-b-1}$ replaced by 1. It strictly decreases in the real variable $b$ and vanishes at
$$
\beta_k=\frac{h}{\ln3\,\bigl(\exp(d\,64^{-k}/C)-1\bigr)}-\frac{kh}{\ln3}.
$$
Near $\beta_k$ we have $x\sim(Ch/d)\,64^k$. The derivative is $\varphi'(b)=-Ch\ln3/[x(x+h)]$, so $\lvert\varphi'\rvert\asymp64^{-2k}$ uniformly for $\lvert b-\beta_k\rvert$ bounded. The omitted term $d\,64^{-k}3^{-b-1}$ is positive and $o(64^{-2k})$. Hence an integer $b$ with $1\le\beta_k-b\le M$ gives $0<\Delta_k(3^b)=O(M\,64^{-2k})$, and an integer $b$ with $1\le b-\beta_k\le M$ gives $-O(M\,64^{-2k})<\Delta_k(3^b)<0$, once $k$ is large.

**The prefix.** $3^b$ lies in the prefix $H$ exactly when the fractional part of $b\log_{64}3$ lies in an interval $I_H$ of positive length (the interval $[\log_{64}H,\log_{64}(H+1))$ shifted by an integer). The number $\alpha=\log_{64}3$ is irrational, since $3^v=64^u$ has no solution in positive integers. As in the [sharpness note](single-endpoint-sharpness.md), the orbit of an irrational rotation returns to a fixed open interval with bounded gaps: there is $M_H$ such that every $M_H$ consecutive integers contain some $b$ with $\lbrace b\alpha\rbrace\in I_H$. Apply this on each side of $\beta_k$ to get $b_-$ and $b_+$.

**Unique minima.** Write $\Delta_j/C=P_j-N_j$ with $P_j=\ln(1+h/(jh+b\ln3))$ and $N_j=d\,64^{-j}(1-3^{-b-1})/C$. As in the [single-endpoint note](single-endpoint-ray-error.md), $N_{j+1}=N_j/64$ and $P_{j+1}>P_j/2$, so once $P_j>N_j$ holds it holds for all later $j$. For $n_-$ we have $P_k>N_k$, and $P_k/N_k\to1$; then $P_{k-1}=P_k(1+O(64^{-k}))<64N_k=N_{k-1}$. So $\Delta_j<0$ for $j<k$ and $\Delta_j>0$ for $j\ge k$, and the minimum is unique at $k$. For $n_+$ we have $P_k<N_k$ and $P_{k+1}=P_k(1+O(64^{-k}))>N_k/64=N_{k+1}$, so the minimum is unique at $k+1$. $\square$

## 4. Examples

The program certifies these four rows. $r$ is the number of frames written after the prefix.

| $H$ | $b$ | $r$ | $k$ | $\Delta_k(3^b)$ | unique minimum |
|---:|---:|---:|---:|---|---:|
| 1 | 76609351 | 20237158 | 4 | $(3.77,3.78)\times10^{-15}$ | 4 |
| 1 | 76609366 | 20237162 | 4 | $(-1.35,-1.34)\times10^{-14}$ | 5 |
| 72 | 313791984898 | 82891421514 | 6 | $(4.95,4.96)\times10^{-22}$ | 6 |
| 72 | 313791986575 | 82891421957 | 6 | $(-1.15,-1.14)\times10^{-19}$ | 7 |

These are strict inequalities between margins that are numerically very close. They say nothing about whether an exact tie can occur.

## 5. What the program checks

`near-tie-powers-of-three.py` (python-flint 0.9.0) never writes out $3^b$. It certifies the prefix with Arb balls for $b\log_{64}3$, the interval for $\Delta_k$, the unique minimum (first $j$ with $\Delta_j>0$, which is unique by section 3) and the positive lower bound for each row of the table. It then runs the construction of section 3 for $H=1,72$ and $k=6,\dots,14$: it locates $\beta_k$, searches outward for $b_\pm$ in the prefix, and checks the two signs, the two minimum positions and $\lvert\Delta_k\rvert\,64^{2k}<10^4$. For $H=72$, $k=6$ the search returns exactly the two values of $b$ in the table. It prints `PASS 35 checks`.

First posted as a discussion comment on the book repository.
