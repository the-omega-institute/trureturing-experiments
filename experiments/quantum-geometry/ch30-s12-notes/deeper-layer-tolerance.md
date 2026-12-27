# Recovering a prefix from a deeper layer

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the paragraph on waiting for a higher layer. For every target length $r\ge1$ the two frames read at layer $j=r+1$ each tolerate an error of $107$ frames; two records that differ in the first $r$ slots differ by at least $(20/3)64^{-r}$ in one of the two extreme tails, with equality attained; in integer frames this is at least $216$, attained for arbitrarily large $r$, so independent errors of $108$ frames can make two reports coincide; and the "all orientations" clock alone cannot separate $\{0,1\},\{7,7\},\ldots$ from $\{0,2\},\{0,0\},\ldots$.

Notation and the crossing window are those of [crossing-clock-decoder.md](crossing-clock-decoder.md): slots $\{i_n,l_n\}$ with $i_n\le l_n$, extreme tails $u_-=1+\sum(8i_n+l_n)64^{-n}$ and $u_+=1+\sum(8l_n+i_n)64^{-n}$, $a=128/63$, $T_j(u)=a64^j/u-\log_{64}u$, and the crossing frame $\tau_j(u)\in(T_j(u)-\tfrac1{200},T_j(u)+1+\tfrac1{200})$. At layer $j$ the reader is given $\tau_j(u_+)$ and $\tau_j(u_-)$, possibly with errors.

## Lemma 1 (sharp spacing)

If two records differ in the first $r$ slots, then $\max(|\Delta u_-|,|\Delta u_+|)\ge(20/3)64^{-r}$, and equality holds for suitable records.

*Proof.* Let the first difference be at slot $k\le r$, with $(h,b)=(\Delta i_k,\Delta l_k)\ne(0,0)$. Multiply both differences by $64^k$. The slot $k$ contributes $(8h+b,\,h+8b)$, and the later slots contribute at most $63\sum_{m\ge1}64^{-m}=1$ to each coordinate.

* If $\max(|h|,|b|)\ge2$: the inverse of $\begin{pmatrix}8&1\\1&8\end{pmatrix}$ is $\frac1{63}\begin{pmatrix}8&-1\\-1&8\end{pmatrix}$, whose largest absolute row sum is $1/7$, so one coordinate is at least $14$ before the tails, at least $13$ after.
* If $|h|,|b|\le1$ and $(h,b)\ne\pm(1,-1)$: one coordinate is at least $8$, at least $7$ after the tails.
* If $(h,b)=(1,-1)$ (the case $(-1,1)$ is symmetric): for the later slots let $w_n$ be the difference of the spans $l-i$ and $s_n$ the difference of the row sums $i+l$, and put $W=\sum w_n64^{-n}$, $S=\sum s_n64^{-n}$ (indices relative to $k$). Since $8\Delta i+\Delta l=(9s-7w)/2$ and $8\Delta l+\Delta i=(9s+7w)/2$, the two scaled differences are $7+(9S-7W)/2$ and $-7+(9S+7W)/2$, so their larger absolute value is at least $7-(7W-9|S|)/2$. Now $w_n\equiv s_n\pmod2$, so $s_n=0$ forces $|w_n|\le6$. If some $s_n\ne0$, the first one fixes the sign of $S$, because $|s_m|\le14$ and $14/63<1$. Its score $7w_n-9|s_n|$ is at most $40$, every later score $7w_m\mp9s_m$ is at most $126$ (the difference of $16i+2l$ or $2i+16l$ over two slots), and $126\sum_{m\ge1}64^{-m}=2$. So $7W-9|S|\le42\sum_{m\ge1}64^{-m}=2/3$ in every case, and the larger coordinate is at least $7-1/3=20/3$.

Since $k\le r$, the distance is at least $(20/3)64^{-k}\ge(20/3)64^{-r}$. For equality take slot $r$ to be $\{1,1\}$ or $\{0,2\}$, followed forever by $\{0,6\}$ or $\{3,3\}$ respectively: every later $s_m=0$, $w_m=6$, and the differences are exactly $(20/3,-20/3)64^{-r}$. $\square$

## Theorem 2 (integer distance at layer $j=r+d$)

Put $G_d=(640/189)64^d$ and $D_d=\lfloor G_d\rfloor$. Two records that differ in the first $r$ slots have true frames at layer $j=r+d$ that differ by at least $D_d$ in some coordinate.

*Proof.* On $[1,2]$, $|T_j'(v)|\ge a64^j/4=(32/63)64^j$, so by Lemma 1 one coordinate of $T_j$ differs by at least $(32/63)(20/3)64^{d}=G_d$. By the window, the true integer frames differ by more than $G_d-1-\tfrac2{200}$. The fractional part of $G_d$ is $73/189$, $136/189$ or $10/189$ according to $d\bmod3$ (because $64^3\equiv1\pmod{189}$), always more than $0.01$. So the integer difference exceeds $D_d-1$, that is, it is at least $D_d$. $\square$

Hence, if each of the two reports is within $E$ frames of its true value and $2E<D_d$, two records with different first $r$ slots never give the same report, and the report determines the first $r$ slots. A finite decoder enumerates the slot prefixes of length $j+2$: for each prefix and each coordinate the completions confine $T_j$ to an interval of width at most $(a64^j+1)64^{-j-2}<0.0006$, and a prefix is kept if both reports are within $E$ of an integer allowed by the window. The true prefix is kept. Any other kept prefix whose first $r$ slots differ would give two integers at distance at most $2E\le D_d-1$, although by the argument above they are farther apart than $G_d-1.01-0.0006>D_d-1$. So all kept prefixes share the first $r$ slots. For $d=0$, $D_0=3$ gives tolerance $1$; for $d=1$, $D_1=216$ gives tolerance $107$.

## Theorem 3 (the bound $D_d$ is attained)

For every $d\ge0$ and arbitrarily large $r$ there are two records with different first $r$ slots whose true frames at layer $r+d$ differ by exactly $D_d$ in both coordinates. So independent errors of $\lceil D_d/2\rceil$ frames (for $d=1$, $108$) can produce a common report, and the largest tolerance valid for every $r$ is exactly $\lfloor(D_d-1)/2\rfloor$.

*Proof.* Take the equality records of Lemma 1, preceded by $\{7,7\}$ in slots $1,\dots,r-2$ and the common slot $\{h,h+1\}$ in slot $r-1$. For each of the four extreme tails write $u=2-p\,64^{-r}$; with $b,c,t$ the digits of that extreme in the common slot, in slot $r$ and in the constant tail, $p=64(63-b)+64-c-t/63$. With $m=64^d$ and $j=r+d$,
$$T_j(u)=\frac{64^{j+1}-1}{63}+P+O\bigl(p^2\,64^{d-r}\bigr),\qquad P=\frac1{63}-\frac16+\frac{32}{63}\,m\,p ,$$
where the first term is an integer common to all four extremes. If $P$ is not an integer, then for all large $r$ the true frame equals that integer plus $\lfloor P\rfloor+1$. Within one coordinate the two phases differ by exactly $G_d$ (Lemma 1), so the integer frames differ by $D_d$ or $D_d+1$. All $p$ have denominators dividing $21$ and $64^{21}\equiv1\pmod{63\cdot21}$, so the fractional parts of the phases depend only on $d\bmod21$. For each class the program takes the first $h$ in the order $0,1,3,4$ for which all four phases are non-integers and both coordinates differ by exactly $D_d$:

| $h$ | $d\bmod21$ |
| --- | --- |
| $0$ | $1,2,4,8,11,15,17,18,20$ |
| $1$ | $3,5,6,10,13$ |
| $3$ | $0,7,14$ |
| $4$ | $9,12,16,19$ |

The program also computes the true frames for $d=0,1,2$ and $r=d+6,d+7,d+9$ directly and finds the gap $D_d$. When $2E\ge D_d$ the intersection of the two error intervals in each coordinate is nonempty, and both records can be given the same report. $\square$

## Proposition 4 (both clocks are needed)

The records $\{0,1\},\{7,7\},\{7,7\},\ldots$ and $\{0,2\},\{0,0\},\{0,0\},\ldots$ differ in the first slot. At depth $t$ their smaller addresses are $66\cdot64^{t-1}-1$ and $66\cdot64^{t-1}$. The latter is divisible by $2$ and $3$, so it is not a prime power and $L$ takes the same value at the two addresses. So the "all orientations" index agrees at every depth, and the "all" clock is the same at every layer. $\square$

## What the program checks

`deeper-layer-tolerance.py` (python-flint 0.9.0, under a second) enumerates the slot pairs and checks every case bound of Lemma 1, the scores $40$ and $126$, and the equality records; checks the fractional parts of $G_d$, $D_0=3$, $D_1=216$ and the margins; computes the phases for $d=0,\dots,20$ and reproduces the table, with every phase gap equal to $G_d$; certifies the true frames for $d=0,1,2$ at three values of $r$; and checks the addresses of Proposition 4 for $t\le8$. It prints `PASS 114 checks`.
