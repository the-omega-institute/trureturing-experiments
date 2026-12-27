# Orienting six prime clocks with an uncertain height

Section 38.18.4 calibrates the relative directions $s_p=\pm1$ of the six prime clocks $p=2,3,5,7,11,13$ with two-clock readings at a height difference of zeta zeros. This note proves the half-widths for a shared input, for edges fitted one by one, and for the five-edge star in which only two edges share a fit. The program `clock-orientation-heights.py` evaluates all numbers with interval arithmetic.

## 1. Shared input

Let $g=\gamma_{549}-\gamma_{512}=47.00257828125675846\ldots$, $f_p=4\log p$ and $d_p=\operatorname{dist}(gf_p,\pi\mathbb Z)$. A reading of the edge $(p,q)$ at the actual height $H$ is $\sin^2(2H(s_p\log p+s_q\log q))$. It depends only on the product $s_ps_q$, and a global flip of all clocks keeps all readings. By $\sin^2a-\sin^2b=\sin(a+b)\sin(a-b)$, changing the product changes the reading by
$$\pm\sin(f_pH)\sin(f_qH).$$

**Proposition 1.** Suppose both interpretations see the same actual height $H$ with $|H-g|\le\delta$, and the measured edges form a connected graph. If $\delta<D=\min_p d_p/f_p$, the readings determine all relative directions. For $\delta=D$ they do not.

*Proof.* For $|H-g|<D$ the distance of $f_pH$ from $\pi\mathbb Z$ is at least $d_p-f_p|H-g|>d_p-f_pD\ge0$, so all factors are non-zero. Two interpretations that differ by more than a global flip differ on a cut of the graph, and an edge across the cut changes its reading. At $\delta=D$ choose $H$ with $\sin(f_{13}H)=0$. Then flipping the clock 13 alone keeps all readings. $\square$

The program finds $D=0.15286235594529274683\ldots$, attained only by $p=13$.

## 2. Edges fitted one by one

Now each interpretation may fit its own height in $[g-\delta,g+\delta]$ for every edge. For $p<q$ put $A=2\log(pq)$ and $B=2\log(q/p)$. The two products give equal readings if and only if $A(g+u)=\pm B(g+v)+m\pi$ for some $|u|,|v|\le\delta$ and an integer $m$. For each sign $Au\mp Bv$ fills $[-(A+B)\delta,(A+B)\delta]$, with $A+B=f_q$, while $A\mp B$ is $f_p$ or $f_q$. So the edge decides its product if and only if
$$\delta<D_{pq}=\frac{\min(d_p,d_q)}{f_q}.$$
Five edges decide all directions only if they form a spanning tree with all $D_{pq}>\delta$. The program evaluates all 1296 spanning trees. The best one has the half-width $0.152079127073940570\ldots$, less than $D$.

## 3. The star with one shared batch

Take the star with the edges $(2,3),(2,5),(2,7),(2,11),(2,13)$. The edges $(2,3)$ and $(2,13)$ share one fitted height per interpretation, and the other three are fitted one by one.

**Proposition 2.** For $\delta<D$ this star determines all directions. For $\delta=D$ it does not.

*Proof.* The four edges $(2,p)$ with $p=3,5,7,11$ have $D_{2p}=0.18084\ldots,0.15503\ldots,0.18326\ldots,0.15780\ldots$, all greater than $D$, so each of them decides its product alone. It remains to show that the two interpretations cannot use opposite products on $(2,13)$ and still agree on the batch. Let $H,H'$ be their heights. On $(2,3)$ they use the same frequency $A\in\{2\log6,2\log\frac32\}$, and $\sin^2(AH)=\sin^2(AH')$ gives $A(H\mp H')\in\pi\mathbb Z$. Since $2AD<\pi$, either $H=H'$ or $H+H'=m\pi/A$. In the first case the readings of $(2,13)$ differ by $\sin(f_2H)\sin(f_{13}H)\ne0$. In the second case the midpoint $c=m\pi/(2A)$ lies in $[g-D,g+D]$. The program shows that only $A=2\log6$, $m=107$ is possible. Write $H=c+x$, $H'=c-x$. Then $|x|\le D-|c-g|=0.05256360874504\ldots$ On $(2,13)$ the two frequencies are $U=2\log26$ and $V=2\log\frac{13}2$, with $U+V=f_{13}$ and $U-V=f_2$. Equal readings need $UH\pm VH'\in\pi\mathbb Z$, that is $f_{13}c+f_2x\in\pi\mathbb Z$ or $f_2c+f_{13}x\in\pi\mathbb Z$. This needs $|x|\ge0.1962826\ldots$ or $|x|\ge0.12041490046\ldots$, which is impossible. At $\delta=D$ the argument of Proposition 1 applies with a common height. $\square$

So the star with one shared batch reaches the half-width $D$ of a shared input, while any five edges fitted one by one stay below $0.1520792\ldots$

First posted as discussion comments on the book repository.
