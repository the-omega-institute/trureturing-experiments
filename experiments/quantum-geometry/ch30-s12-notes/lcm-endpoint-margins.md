# Robin margins at the four LCM endpoints of one unordered record

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the paragraph asking where the least Robin margin of one unordered record occurs (the addresses $4162$, $4176$, $4610$, $4624$, the common first-minimum index $J(L_q)=1$, the enclosures $0.0310812<R(L_{4610})<0.0310814$, $R(L_{4162})>0.0323729$, $R(L_{4624})>0.0310975$, and the unique maximum of $S$ at $4610$).

## Setting

Write $D(n)=\sigma(n)/n$, $C=e^\gamma$ and $R(n)=C\ln\ln n-D(n)$. For an address $q$ put $L_q=\operatorname{lcm}(1,\dots,q)$, and let $J(L_q)$ be the least $k\ge0$ at which $R(64^kL_q)$ attains its minimum over all $k\ge0$. Put $S(n)=\ln\bigl(D(n)/(C\ln\ln n)\bigr)$.

The two-frame record $\{0,1\},\{0,2\}$ allows the digits $1,8$ and $2,16$, so its addresses are $4096+64a+b$ with $a\in\{1,8\}$, $b\in\{2,16\}$, that is, $4162$, $4176$, $4610$, $4624$. No prime power lies in $(4162,4176]$, so $L_{4162}=L_{4176}$.

## Lemma 1. $J(L_q)=1$ for the four addresses

Let $2^a\Vert L_q$ (here $a=12$), $y=\ln L_q$ and $D_{\rm odd}=D(L_q)/D(2^a)$. Then $D(64^kL_q)=D_{\rm odd}(2-2^{-a-6k})$, and the step $\Delta_k=R(64^{k+1}L_q)-R(64^kL_q)$ is

$$
\Delta_k=C\ln\Bigl(1+\frac{6\ln2}{y+6k\ln2}\Bigr)-\frac{63}{64}\,D_{\rm odd}\,2^{-a-6k}.
$$

The program encloses $\Delta_0<0$. For $k\ge1$, $\ln(1+x)\ge x/(1+x)$ gives $\Delta_k\ge 6C\ln2/(y+6(k+1)\ln2)-\tfrac{63}{64}D_{\rm odd}2^{-a-6k}$, so $\Delta_k>0$ whenever

$$
g(k)=\frac{63}{64}\,D_{\rm odd}\,2^{-a-6k}\,\frac{y+6(k+1)\ln2}{6C\ln2}<1 .
$$

Since $g(k+1)/g(k)=\frac1{64}\,\frac{y+6(k+2)\ln2}{y+6(k+1)\ln2}<\frac2{64}$, the sequence $g$ decreases, and the enclosure $g(1)<1$ gives $\Delta_k>0$ for every $k\ge1$. So the minimum over the whole ray is attained only at $k=1$. $\square$

## Proposition 2. The four margins and scores

The program computes $\ln L_q=\sum_{p\le q}\lfloor\log_pq\rfloor\ln p$ and the exact rational $D(L_q)=\prod_{p^e\Vert L_q}(p^{e+1}-1)/(p^e(p-1))$, then encloses with $256$-bit balls

| $q$ | $R(L_q)$ | $S(L_q)$ |
| ---: | --- | --- |
| $4162$, $4176$ | $0.03237294467\ldots$ | $-0.002182174105\ldots$ |
| $4610$ | $0.03108132142\ldots$ | $-0.002071029737\ldots$ |
| $4624$ | $0.03109760126\ldots$ | $-0.002071665531\ldots$ |

All four margins are positive. Only $4610$ has $R(L_q)<0.03109$; its margin lies in $(0.0310812,0.0310814)$, the least address has margin above $0.0323729$ and the greatest above $0.0310975$. The interior address $4610$ also has the unique largest score $S$. $\square$

## What the program checks

`lcm-endpoint-margins.py` needs python-flint 0.9.0. It rebuilds the four addresses, checks $L_{4162}=L_{4176}$, encloses $\Delta_0$ and $g(1)$ for each address, and checks every inequality of Proposition 2.
