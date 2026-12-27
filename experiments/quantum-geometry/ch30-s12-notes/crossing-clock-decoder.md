# Two crossing frames recover an unordered record

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the paragraph on inverting the two crossing frames. Each crossing frame lies within $(-0.01,1.01]$ of $(128/63)64^j/u-\log_{64}u$; solving two linear combinations of the two extreme tails gives $\sum i_n64^{-n}$ and $\sum l_n64^{-n}$; the unknown tail is at most $1/9$ after scaling by $64^j$, so the first $j$ slots are recovered by rounding even when each frame is off by one; with errors of two frames two records with different $j$-th slots can give the same report.

## Setting

A stream of ordered digits $d_n\in\{0,\dots,63\}$ written from the sentinel $1$ gives after $t$ frames the address $q_t=64^t+\sum_{n\le t}d_n64^{t-n}$. Put $u_t=q_t/64^t$ and $u=\lim u_t\in[1,2]$; then $0\le u-u_t\le64^{-t}$. Let $L_q=\operatorname{lcm}(1,\dots,q)$ and let $J(L_q)$ be the first lowest frame of the Robin margin on the ray $64^kL_q$. For $j\ge1$ let $\tau_j$ be the first $t$ with $J(L_{q_t})>j$. Write $a=128/63$, $M=64^j$ and
$$T_j(u)=\frac{aM}u-\log_{64}u .$$

We use two results of the notes for §22.4, both under the Riemann hypothesis, which the book takes from the frozen theorem `D5.S3.Zeros.GRH.riemannHypothesis`:

* [lcm-endpoint-frame-switch.md](../ch22-s04-notes/lcm-endpoint-frame-switch.md): on the band $64^j<6t\le64^{j+1}$ the index $J(L_q)$ is $j$ or $j+1$, and it is $j+1$ exactly when $Q_j(q)>1$, where $Q_j$ is the ratio of the divisor gain to the ruler gain of the next frame.
* [lcm-endpoint-prefix-reader.md](../ch22-s04-notes/lcm-endpoint-prefix-reader.md), §1–2: with $A(q)=u_t(t+\log_{64}u_t)/(aM)$ and $b=(6t+1)^2/8^t$ one has $|Q_j-A|<60b$, and $t-(aM/u_t-\log_{64}u_t)=(aM/u_t)(A-1)$.

## Lemma 1 (crossing window)

For every stream and every $j\ge1$,
$$T_j(u)-\tfrac1{200}<\tau_j<T_j(u)+1+\tfrac1{200}.$$

*Proof.* Before the band ($6t\le64^j$) the index is at most $j$; after it ($6t>64^{j+1}$) it is at least $j+1$. In the band $t\ge11$. Put $f(v)=aM/v-\log_{64}v$. Multiplying by $aM/u_t\le aM<6at$,
$$\Bigl|\frac{aM}{u_t}(Q_j-1)-(t-f(u_t))\Bigr|<360a\,t\,(6t+1)^2\,8^{-t}.$$
On $[1,2]$, $|f'(v)|\le aM+1/\ln64<6at+1$, so $|f(u_t)-f(u)|<(6at+1)64^{-t}$. Hence
$$\Bigl|\frac{aM}{u_t}(Q_j-1)-(t-T_j(u))\Bigr|<\varepsilon(t)=360a\,t(6t+1)^2\,8^{-t}+(6at+1)\,64^{-t}.$$
The program checks $\varepsilon(11)<1/200$ and that $\varepsilon$ decreases from $t=11$. So in the band, $t\ge T_j(u)+\varepsilon(t)$ forces $Q_j>1$ and $t\le T_j(u)-\varepsilon(t)$ forces $Q_j<1$. For $u\in[1,2]$ the points $T_j(u)\pm2$ lie in the band. Therefore no $t\le T_j(u)-1/200$ has crossed, and the least integer $t\ge T_j(u)+1/200$ has, which gives the window. $\square$

In particular, if the fractional part of $T_j(u)$ is farther than $\varepsilon$ from $0$ and $1$, then $\tau_j=\lceil T_j(u)\rceil$. The book's window $(-0.01,1.01]$ contains this one; it is also the window of the first frame at which the rational reader of §22.4 certifies the crossing.

## Theorem 2 (decoding)

Write the $n$-th unordered slot as $\{i_n,l_n\}$ with $i_n\le l_n$. The smaller digit stream $8i_n+l_n$ has limit $u_-$ and the larger stream $8l_n+i_n$ has limit $u_+$. Within one band the index does not decrease with the address (frame-switch note, Theorem 2), and every address of depth $t$ lies between the two extreme ones. So the first frame at which *at least one* orientation has crossed $j$ is $\tau_j(u_+)$, and the first frame at which *all* orientations have crossed is $\tau_j(u_-)$. From the two tails,
$$I=\frac{8(u_--1)-(u_+-1)}{63}=\sum_{n\ge1}i_n64^{-n},\qquad D=\frac{8(u_+-1)-(u_--1)}{63}=\sum_{n\ge1}l_n64^{-n}.$$

Suppose each of the two frames is reported as an integer $n$ within one frame of its true value. Clip $n-\tfrac12$ into $T_j([1,2])$ and invert $T_j$. By Lemma 1, $n-\tfrac12-T_j(u)\in(-1.51,1.51)$, and $|T_j'(v)|\ge aM/v^2\ge aM/4$ on $[1,2]$; clipping only moves the value towards the true one. So each tail is estimated within $1.51\cdot(4/a)\,64^{-j}<3\cdot64^{-j}$, and $I$, $D$ within $(8\cdot3+3)/63\cdot64^{-j}=\tfrac37\,64^{-j}$. The digits after frame $j$ contribute to $64^jI$ at most $7\sum_{m\ge1}64^{-m}=1/9$. So $64^j\widehat I-1/18$ differs from the integer $\sum_{n\le j}i_n64^{j-n}$ by less than $3/7+1/18=61/126<1/2$, and rounding recovers it; likewise for $D$. Writing the two integers with exactly $j$ base-$64$ digits gives the smaller and the larger row of each of the first $j$ slots. $\square$

## Proposition 3 (two-frame errors)

For every $j\ge1$ there are two records with different $j$-th slots and true frame pairs within $4$ of each other in each coordinate. Reports with independent errors of two frames per coordinate can then coincide.

*Proof.* For $j\ge2$ take $\{7,7\}^{j-1}$, then $\{0,7\}$ or $\{1,6\}$, then $\{0,0\}$ forever. The digit pairs of the $j$-th slot are $(7,56)$ and $(14,49)$, so in each coordinate the two tails differ by $7\cdot64^{-j}$ and both are at least $2-57/4096$. Hence each coordinate of $T_j$ differs by at most $7a/(2-57/4096)^2<3.61$, and by Lemma 1 the integer frames differ by at most $4$. For $j=3$ the true frames (at least one, all) are $(266309,266334)$ and $(266313,266331)$, and the report $(266311,266332)$ is within two frames of both. For $j=1$ the records $\{0,6\},\{7,7\},\{0,0\},\ldots$ and $\{0,7\},\{1,1\},\{0,0\},\ldots$ have true frames (all, at least one) $(118,74)$ and $(117,70)$. $\square$

## Example

For $\{1,6\},\{2,5\},\{0,0\},\ldots$ the two frames (at least one, all) are $(74,107)$ at $j=1$ and $(4687,6800)$ at $j=2$; the decoder returns $(1,2)$ and $(6,5)$ for the smaller and larger rows of the first two slots, also after each of the nine perturbations by at most one frame. The integer-only version of the decoder is the replay [robin-clock-decoder.py](../replay/robin-clock-decoder.py).

## What the program checks

`crossing-clock-decoder.py` (python-flint 0.9.0, under a second) checks $\varepsilon(11)<1/200$ and the decrease of $\varepsilon$, computes the crossing frames as $\lceil T_j(u)\rceil$ after certifying that the fractional part of $T_j(u)$ is farther than $\varepsilon$ from an integer, checks the example and the decoder budget, runs the decoder on three records and all nine one-frame perturbations each, and checks the two-frame examples for $j=1$, $j=3$ and the gaps for $j=2,\dots,8$. It prints `PASS 62 checks`.
