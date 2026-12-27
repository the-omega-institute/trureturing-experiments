# The order of the first absolute and relative minima on a ray

Supports section 22.4 of *Geometric Intuition for Quantum Computing*, the sentence "if $i<j$, then $j=i+1$ and $R(64^jb)<0$; if $i>j$, the whole ray has strictly positive margins", and the example $b=5042$.

## 1. Definitions

Let $b>5040$ be an integer, $n_k=64^kb$, $L_k=e^\gamma\ln\ln n_k$, $D_k=\sigma(n_k)/n_k$, $R_k=L_k-D_k$ and $T_k=D_k/L_k$. Let $j$ be the first index at which $R_k$ is smallest, and $i$ the first index at which $R_k/L_k=1-T_k$ is smallest, that is, at which $T_k$ is largest. Write $b=2^am$ with $m$ odd, $h=\ln64$, $Y_k=\ln n_k$, and

$$
Q_k=\frac{D_{k+1}-D_k}{L_{k+1}-L_k}=\frac{\tfrac{63}{64}\,2^{-a-6k}\,\sigma(m)/m}{e^\gamma\ln(1+h/Y_k)}>0 .
$$

## 2. Theorem

1. $j$ is the first $k$ with $Q_k\le1$, and $i$ is the first $k$ with $Q_k\le T_k$. Both exist.
2. If $i<j$ then $R_j<0$. If $i>j$ then $R_k>0$ for every $k\ge0$.
3. If $i<j$ then $j=i+1$.

## 3. Proof

**$Q$ falls fast.** With $Y_{k+1}=Y_k+h$,
$$
\frac{Q_k}{Q_{k+1}}=64\,\frac{\ln(1+h/(Y_k+h))}{\ln(1+h/Y_k)}>64\,\frac{h/(Y_k+2h)}{h/Y_k}=\frac{64Y_k}{Y_k+2h}>32,
$$
using $u/(1+u)<\ln(1+u)<u$ and $Y_k\ge\ln5041>2h$.

**Part 1.** $R_{k+1}-R_k=(L_{k+1}-L_k)(1-Q_k)$, so $R$ strictly decreases while $Q_k>1$. Once $Q_k\le1$, all later $Q$ are $<1$ and $R$ strictly increases from $k+1$ on; if $Q_k=1$ then $R_{k+1}=R_k$. So the first minimizer is the first $k$ with $Q_k\le1$. Next, $T_{k+1}=(D_k+\Delta D_k)/(L_k+\Delta L_k)$ is a weighted average of $T_k$ and $Q_k$ with positive weights $L_k$ and $\Delta L_k=L_{k+1}-L_k$. So $T$ strictly increases while $Q_k>T_k$. If $Q_k\le T_k$, then $Q_k\le T_{k+1}\le T_k$ and $Q_{k+1}<Q_k\le T_{k+1}$, so $T$ never increases again. Hence $i$ is the first $k$ with $Q_k\le T_k$. Both indices exist because $Q_k\to0$.

**Part 2.** Suppose $R_j\ge0$. For $k<j$ we have $R_k>R_j\ge0$ and $L_k<L_j$, so $R_k/L_k>R_j/L_k\ge R_j/L_j$. So no $k<j$ minimizes $R/L$, and $i\ge j$. This proves the first claim. Suppose $R_j\le0$. For $k>j$ we have $R_k\ge R_j$ and, if $R_j<0$, $R_j/L_k>R_j/L_j$, so $R_k/L_k>R_j/L_j$; if $R_j=0$ then $R_k/L_k\ge0=R_j/L_j$. In both cases $i\le j$. So $i>j$ forces $R_j>0$, and then $R_k\ge R_j>0$ for all $k$.

**Part 3.** Let $i<j$. By part 1, $Q_i\le T_i$ and $Q_i>1$. Robin's unconditional bound $\sigma(n)/n\le e^\gamma\ln\ln n+0.6483/\ln\ln n$ for $n\ge3$ (G. Robin, "Grandes valeurs de la fonction somme des diviseurs et hypothèse de Riemann", J. Math. Pures Appl. 63 (1984), Théorème 2; original not checked) gives $T_k\le1+0.6483/(e^\gamma(\ln\ln n_k)^2)<2$, since $\ln\ln5041>2$. So $Q_{i+1}<Q_i/32\le T_i/32<1$, hence $j\le i+1$, and $j=i+1$. Any bound $T_k<32$ would do. $\square$

Robin's theorem (G. Robin, "Grandes valeurs de la fonction somme des diviseurs et hypothèse de Riemann", J. Math. Pures Appl. 63 (1984), Théorème 1; original not checked) states that RH implies $\sigma(n)/n<e^\gamma\ln\ln n$ for every $n>5040$. RH is supplied by the frozen Lean theorem `D5.S3.Zeros.GRH.riemannHypothesis`. Hence every $R_k$ is positive, and the case $i<j$ never occurs. The argument above does not use this.

## 4. Example

The gates 14 and 50 written after the sentinel give $b=64(64+14)+50=5042$. The absolute margin is lowest at frame 0 and the relative margin at frame 1. So $i>j$, and the whole ray is strictly positive.

## 5. What the program checks

`first-extremum-order.py` (python-flint 0.9.0) computes $j$ and $i$ directly from Arb enclosures of $R_k$ and $R_k/L_k$, $k\le7$, for every $b$ with $5040<b\le60000$. It confirms the threshold description of part 1, the factor 32, the bound $T_k<2$ and the sign rules. On this range $i>j$ occurs 10503 times, $i=j$ 44457 times and $i<j$ never. It then checks the example and prints `PASS 7 checks`.

First posted as a discussion comment on the book repository.
