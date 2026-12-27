# Robin readings of a record with an erased window

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the paragraphs on one Robin reading of a record that lost a run of frames. They state the identification bound $2\delta+2\tau<-C\ln[\lambda(2-\lambda)]$ for windows of a fixed fraction $\lambda$ of the depth and the indistinguishable pairs for $\lambda>e^{-2\delta/C}$, the number of valuation labels needed for windows of length $o(t)$, the critical power $1-2^{-N-6k}$ for windows of length $t^\alpha$, the same pairs inside a cell shrunk by central frames and read with $M_t$ copies, and the numbers of the examples.

## Setting

A record of depth $t$ is the gate word of an arithmetic address $q\in[64^t,2\cdot64^t)$, one base-64 digit per frame after the sentinel. Write $Y=t\ln64$, so $Y\le\ln q<Y+\ln2$, and
$$C=e^\gamma,\quad D(n)=\frac{\sigma(n)}n,\quad H(n)=2D(\operatorname{odd}n),\quad R(n)=C\ln\ln n-D(n),\quad m(q)=\inf_{k\ge0}R(64^kq).$$
A window of $L$ frames at a known position is erased; the completions of the record are the addresses of the layer that agree with $q$ outside the window. A reading is a rational number within $\delta$ of $R(64^kq)$ for a chosen $k$. Asymptotic statements are for $t\to\infty$ with the stated parameters fixed; $o(1)$ is uniform over the layer.

We use two standard inputs: Mertens' product $\prod_{p\le x}(1-1/p)^{-1}=C\ln x\,(1+O(1/\ln^2x))$ and $n/\varphi(n)<C\ln\ln n+2.51/\ln\ln n$ for $n\ge3$ ([Rosser–Schoenfeld 1962](https://doi.org/10.1215/ijm/1255631807), (3.30) and Theorem 15), and the prime number theorem $\psi(x)\sim x$.

## Lemma 1 (the zero tail)

If $v_2(q)=a$ then $D(64^kq)=\beta_{a+6k}H(q)$ with $\beta_j=1-2^{-j-1}$. For every $q$ of layer $t$,
$$C\ln Y-H(q)\le m(q)\le R(64^{k_t}q)\le C\ln Y-H(q)+O\Big(\frac{\ln Y}Y\Big),\qquad k_t=\lceil\log_{64}Y\rceil.$$

*Proof.* $D(2^ao)=(2-2^{-a})D(o)$ gives the first identity. Since $\beta\le1$ and $\ln\ln(64^kq)\ge\ln Y$, every $R(64^kq)\ge C\ln Y-H(q)$. At $k_t$ one has $2^{-6k_t-1}\le1/(2Y)$, $\ln(64^{k_t}q)\le Y+\ln Y+\ln128$, and $H(q)<\operatorname{odd}(q)\cdot2/\varphi(\operatorname{odd}q)\le C\ln Y+O(1)$ by the second input. $\square$

## Lemma 2 (common factors)

Let $g=\gcd(\operatorname{odd}q,\operatorname{odd}q')$ and $l=\operatorname{lcm}(\operatorname{odd}q,\operatorname{odd}q')$. Then $H(q)H(q')=H(g)H(l)$, and $gl<4e^{2Y}$. If $q\ne q'$ differ only inside a window of $L$ frames, then $g<64^L$.

*Proof.* $D$ is multiplicative and $D(p^i)D(p^j)=D(p^{\min})D(p^{\max})$. The difference is $d\,64^j$ with $0<|d|<64^L$, and the odd $g$ divides it, hence divides $d$. $\square$

## Lemma 3 (Euler products)

(a) For every $n$, $H(n)\le\Phi(2n):=\prod_{p\mid2n}p/(p-1)\le C\ln\ln(2n)+O(1/\ln\ln n)$; in particular $H(n)\le C\ln\ln(2n)+O(1)$.

(b) For $G=\operatorname{odd}\operatorname{lcm}(1,\ldots,w)$, $H(G)=C\ln w+O(1/\ln w)$, and every multiple of $G$ has $H\ge H(G)$.

(c) If every odd prime factor of $n$ is at most $w$ or larger than $z$, and $V=\sum_{p\mid n,\,p>z}1/p\le1$, then $H(n)\le C\ln w\,(1+O(1/\ln^2w))e^{2V}$.

*Proof.* (a) $H(n)=2\prod_{p^e\Vert\operatorname{odd}n}(1-p^{-e-1})/(1-p^{-1})$, and $\Phi(m)$ is at most the product over the first $\omega(m)$ primes, which is $m'/\varphi(m')$ for a primorial $m'\le m$. (b) With $p^{e_p}\le w<p^{e_p+1}$, $\sum_{p\le w}p^{-e_p-1}\le\sqrt w\cdot w^{-1}+\sum_{m>\sqrt w}m^{-2}<3/\sqrt w$, so $H(G)=\prod_{p\le w}(1-1/p)^{-1}(1+O(w^{-1/2}))$; divisibility gives monotonicity. (c) Bound each factor by $p/(p-1)$ and use $\prod_{p>z,\,p\mid n}(1-1/p)^{-1}\le e^{2V}$. $\square$

## Lemma 4 (the other completions)

Let $q$ satisfy $H(q)\ge C\ln Y-K$ for a fixed $K$, and let $q'\ne q$ agree with $q$ outside a window of $L$ frames. Put $x=\ln(2g)/Y$.

(a) If $L\le\lambda t$ with $0<\lambda<1$ fixed, then $H(q')\le C\ln Y+C\ln[\lambda(2-\lambda)]+K+o(1)$.

(b) If $L=o(t)$, then $H(q')\le C\ln Y+C\ln(2\xi)+K+o(1)$ for every fixed $\xi\in(0,1)$, so $H(q)-H(q')\to\infty$.

(c) If $L\le t^\alpha$ with $0<\alpha<1$ fixed, then $H(q')\le\alpha C\ln Y+O(1)$.

*Proof.* By Lemma 2, $x\le\lambda+o(1)$ in (a), and $\ln(2l)\le(2-x)Y+O(1)$. If $x\ge\xi$, Lemma 3(a) gives $H(g)H(l)\le[C\ln(xY)+o(1)][C\ln((2-x)Y)+o(1)]=C^2[(\ln Y)^2+\ln Y\ln(x(2-x))]+o(\ln Y)$. Dividing by $H(q)\ge C\ln Y-K$ gives $H(q')\le C\ln Y+C\ln(x(2-x))+K+o(1)$, and $x(2-x)$ increases on $[0,1]$. If $x<\xi$, the same computation with $H(g)\le C\ln(\xi Y)+O(1)$, or $H(g)=O(1)$ for bounded $g$, and $H(l)\le C\ln(2Y)+o(1)$ gives the bound with $2\xi$. For (a) choose $2\xi<\lambda(2-\lambda)$; (b) is the case $x\to0$. For (c), $\ln(2g)\le(\ln64)^{1-\alpha}Y^\alpha+\ln2$ gives $H(g)\le\alpha C\ln Y+O(1)$ and $H(l)\le C\ln Y+O(1)$. $\square$

## Theorem 5 (windows of a fixed fraction of the depth)

Let $L\le\lambda t$, $0<\lambda<1$, and fix $\tau\ge0$, $\delta>0$ with $2\delta+2\tau<-C\ln[\lambda(2-\lambda)]$. For all large $t$, one reading of $R(64^{k_t}q)$ decides whether the actual parent is the unique completion $c$ with $H(c)\ge C\ln Y-\tau$, and every parent with $m(q)\le\tau$ is that completion.

*Proof.* Lemma 1 puts every $q$ with $m(q)\le\tau$ into the set $S$ of completions with $H\ge C\ln Y-\tau$. Two members of $S$ would contradict Lemma 4(a) with $K=\tau$, because $2\tau+C\ln[\lambda(2-\lambda)]<0$. If $S=\{c\}$ and the actual parent $q\ne c$, Lemma 4(a) applied to $c$ and Lemma 1 give $R(64^{k_t}q)\ge-C\ln[\lambda(2-\lambda)]-\tau-o(1)$, while $R(64^{k_t}c)\le\tau+o(1)$; the two values differ by more than $2\delta$, so the reading is consistent with $c$ exactly when $q=c$. All completions are finitely many integers and $H$ is an exact rational, so the test is effective. $\square$

For $\delta=1/1024$ the condition $\lambda(2-\lambda)<e^{-2\delta/C}$, needed for some $\tau\ge0$, holds for $\lambda<1-\sqrt{1-e^{-2\delta/C}}=0.9668941\ldots>0.96689411$.

## Lemma 6 (two completions)

Let $t\to\infty$, let $P$ be a prefix of $p_t=o(t)$ frames, $L_t\le t-p_t$ a window length, $0\le a<b$ integers with $2^{b+1}\le Y^2$, and $w=w_t\to\infty$ with $2^{b+1-a}\le w\le(1-\varepsilon)Y$ for a fixed $\varepsilon>0$ and $\psi(w)+(b+2)\ln2<L_t\ln64$. Then there are $q,q'$ in layer $t$, both beginning with $P$ and equal outside the last $L_t$ frames, with
$$v_2(q)=a,\quad v_2(q')=b,\quad H(q)=C\ln Y+o(1),\quad H(q')=C\ln w+o(1).$$

*Proof.* Put $\gamma_t=2\sqrt{Y(\sqrt Y+p_t\ln64)}$, so $\gamma_t=o(Y)$ and $\gamma_t-p_t\ln64\ge Y^{3/4}$. Let $z$ be the largest integer with $\psi(z)\le Y-\gamma_t$; by the prime number theorem $\ln z=\ln Y+o(1)$ and $w<z$. Let $A=\operatorname{odd}\operatorname{lcm}(1,\ldots,z)$ and $G=\operatorname{odd}\operatorname{lcm}(1,\ldots,w)$, so $G\mid A$. The integers $q$ of the aligned block of $P$ with $A\mid q$ and $q\equiv2^b-2^aG\pmod{2^{b+1}}$ form a progression of modulus $2^{b+1}A\le Y^2e^{Y-\gamma_t}$ in a block of length $64^{t-p_t}\ge e^{Y-p_t\ln64}$, so it has $N\ge e^{Y^{3/4}}/Y^2-1$ terms. Each has $v_2(q)=a$, and $H(q)\ge H(A)=C\ln z+o(1)=C\ln Y+o(1)$ by Lemma 3(b), while $H(q)\le C\ln Y+o(1)$ by Lemma 3(a).

Take the shifts $s_1=2^aG$ and $s_2=(2^a-2^{b+1})G$. Both $q+s_i\equiv2^b\pmod{2^{b+1}}$, so $v_2(q+s_i)=b$. Since $s_1-s_2=2^{b+1}G<64^{L_t}$, one of $q+s_1,q+s_2$ lies in the aligned block of $64^{L_t}$ addresses that contains $q$; call it $q'$. It agrees with $q$ outside the last $L_t$ frames and begins with $P$. Its odd part is a multiple of $G$, so $H(q')\ge C\ln w+o(1)$. An odd prime $p\le z$ dividing $q+s_i$ divides $A$, hence $q$, hence $s_i$, whose odd part is $G$ or $G(2^{b+1-a}-1)$; so $p\le w$. For a prime $p>z$, $p$ divides $q+s_i$ for at most $N/p+1$ terms of the progression, so the mean over the progression of $V_i=\sum_{p\mid q+s_i,\,z<p\le Y^2}1/p$ is at most $1/z+(\ln\ln Y^2+1)/N=o(1/\ln Y)$. Primes above $Y^2$ contribute at most $(Y+2)/(2Y^2\ln Y)$ because $q+s_i<4\cdot64^t$. Choose the term $q$ that minimizes $V_1+V_2$; then Lemma 3(c) gives $H(q')\le C\ln w+o(1)$. $\square$

## Theorem 7 (indistinguishable pairs for $\lambda>e^{-2\delta/C}$)

Let $e^{-2\delta/C}<r<\lambda<1$ and erase the last $\lfloor\lambda t\rfloor$ frames. For all large $t$ there are two parents $q,q'$ of layer $t$ with the same record such that, for every $k\ge0$, the intervals of radius $\delta$ about $R(64^kq)$ and $R(64^kq')$ meet, while $m(q)\to0$ and $m(q')\to C\ln(1/r)$. So the full sequence of readings, chosen adaptively or not, can be the same for two rays with different minima.

*Proof.* Apply Lemma 6 with $p_t=0$, $a=\lceil2\log_2Y\rceil$, $b=a+1$, $w=\lfloor rY\rfloor$, $L_t=\lfloor\lambda t\rfloor$; the window condition holds because $\psi(w)\sim rY<\lambda Y$. Both valuations are at least $a$, so $D(64^kq)$ and $D(64^kq')$ differ from $H(q)$ and $H(q')$ by at most $H/(2Y^2)=o(1)$, and $|\ln\ln(64^kq)-\ln\ln(64^kq')|\le|q-q'|/(64^tY)=o(1)$. Hence $\sup_k|R(64^kq)-R(64^kq')|=|H(q)-H(q')|+o(1)=C\ln(1/r)+o(1)<2\delta$. Lemma 1 gives the two minima. $\square$

For $\delta=1/1024$, $e^{-2\delta/C}=0.998904005\ldots<0.99890401$.

## Corollary 8 (central frames and copies)

Keep $\delta,r,\lambda$ as in Theorem 7, fix any prefix $P_0$, and let $M_t\ge1$ with $\ln(2+M_t)=o(t)$. Put $J_t=\lceil\ln(2+M_t)\rceil$ and let $P$ be $P_0$ followed by $J_t$ frames of arithmetic gate $63$ (the central child three times). For all large $t$ there are two completions $q,q'$ as in Theorem 7 that both begin with $P$. If the two cells have equal priors and $M_t$ copies of the pure state along one direction drawn from the actual cell's conditional Born law are given, together with probe answers that both rays allow, the optimal success probability is at most $1/2+c_{P_0}\sqrt{M_t}\,8^{-J_t}\to1/2$.

*Proof.* Lemma 6 applies with $p_t=|P_0|+J_t=o(t)$. The centre matrix $K_3$ has column sums $2$, so on the normalized simplex it is an affine contraction with ratio $1/2$; $3J_t$ central steps after the cell of $P_0$ give a subcell whose directions are within angle $\theta\le c'_{P_0}8^{-J_t}$ of each other. For pure states at Bloch angle $\theta$, $\tfrac12\|\psi^{\otimes M}-\psi'^{\otimes M}\|_1=\sqrt{1-\cos^{2M}(\theta/2)}\le\sqrt M\,\theta/2$, and the trace distance of the two mixtures is at most the largest pairwise distance. Helstrom's bound gives the claim, and $\sqrt{M_t}\,8^{-J_t}\le(2+M_t)^{1/2-\ln8}\to0$. $\square$

## Theorem 9 (valuation labels)

Before the erasure the recorder may store $g_t(v_2(q))$ from a table of $N_t\ge1$ symbols. One reading of $R(64^{k_t}q)$ with error at most $\delta$ is taken, for given integers $k_t\ge0$. Fix $\tau,\delta>0$. Require, for every window-length sequence $L_t=o(t)$, that for all large $t$ the reader decides correctly between $m(q)\le\tau/2$ and $m(q)\ge2\tau$ for every window position, promised address and allowed reading. This is possible if and only if $\sup_{t\gg1}(\log_2\ln Y-N_t-6k_t)<\infty$. The table $g_t(a)=\min(a,N_t-1)$ suffices, and it fits in $\lceil\log_2N_t\rceil$ bits.

*Proof of sufficiency.* Let $S$ be the completions with the observed label and $H\ge C\ln Y-\tau$; by Lemma 1 it contains every $q$ with $m(q)\le\tau$. Lemma 4(b) with $K=\tau$ shows $|S|\le1$ for large $t$. The reader outputs the side of $m(c)$ if $S=\{c\}$ and the reading is within $\delta$ of $R(64^{k_t}c)$, and the high side otherwise. This is correct unless the actual $q\ne c$ is consistent with the reading. Write $\beta_q,\beta_c$ for the factors $\beta_{v_2+6k_t}$, both in $[1/2,1]$. If the label is below $N_t-1$ the valuations agree; otherwise $|\beta_q-\beta_c|\le2^{-N_t-6k_t}$. So
$$R(64^{k_t}q)-R(64^{k_t}c)\ge\tfrac12\big(H(c)-H(q)\big)-2^{-N_t-6k_t}(C\ln Y+O(1))-o(1)\to\infty$$
by Lemma 4(b) and the hypothesis, which exceeds $2\delta$.

*Proof of necessity.* Suppose $N_t+6k_t\le\log_2\ln Y-\omega_t$ with $\omega_t\to\infty$ along a subsequence. Among the valuations $0,\ldots,N_t$ two, $a<b$, share a label. Then $\rho=\beta_{a+6k_t}/\beta_{b+6k_t}$ satisfies $\rho\ge1/2$ and $(1-\rho)\ln Y\ge2^{-b-6k_t-1}\ln Y\ge2^{\omega_t-1}\to\infty$. Apply Lemma 6 with $p_t=0$, $w=\lfloor Y^\rho\rfloor$ (so $\sqrt Y-1\le w=o(Y)$) and $L_t=\lceil2w/\ln64\rceil=o(t)$; here $2^{b+1}\le2\ln Y\le w$. The two parents have the same label, and $\beta_{b+6k_t}H(q')-\beta_{a+6k_t}H(q)=\beta_{b+6k_t}C\ln w-\beta_{a+6k_t}C\ln Y+o(1)=o(1)$, so a common answer within $\delta$ exists. By Lemma 1, $m(q)\to0$ and $m(q')=C(1-\rho)\ln Y+o(1)\to\infty$. Short windows on the other layers complete an $o(t)$ sequence. $\square$

For example, a known last gate $40$ forces $q=64b+40$, $v_2(q)=3$, and $D(q)=\tfrac{15}{16}H(q)$, where $H(q)=\sup_kD(64^kq)$.

## Theorem 10 (critical power for a fixed register)

Fix $N\ge1$, $k\ge0$, $\tau,\delta>0$, and allow any $N$-symbol table on each layer. Windows of length at most $\lfloor t^\alpha\rfloor$ can be read correctly on all large layers, in the sense of Theorem 9, if and only if $\alpha<\alpha_*=1-2^{-N-6k}$. Without zero frames ($k=0$), one, two and four labels give $1/2$, $3/4$, $15/16$.

*Proof.* For $\alpha<\alpha_*$ use $\min(a,N-1)$: equal labels give $\beta_q/\beta_c\le1/\beta_{N-1+6k}=1/\alpha_*$, so with Lemma 4(c)
$$R(64^kq)-R(64^kc)\ge\beta_c\Big(H(c)-\frac{H(q)}{\alpha_*}\Big)-o(1)\ge\tfrac12\Big(1-\frac\alpha{\alpha_*}\Big)C\ln Y-O(1)\to\infty,$$
and the decision of Theorem 9 applies. At $\alpha=\alpha_*$ let $B=\lceil2\log_2\ln Y\rceil$ and restrict the table to $0,\ldots,B$. If some $a\le N-2$ shares a label with a larger $b$, then $\rho=\beta_{a+6k}/\beta_{b+6k}\le\beta_{N-2+6k}/\beta_{N-1+6k}<\beta_{N-1+6k}=\alpha_*$, because $(1-2e)/(1-e)<1-e$ for $e=2^{-N-6k}$. Otherwise $0,\ldots,N-2$ fill $N-1$ labels alone and $N-1$ shares the last one with $B$, so $\rho\le\alpha_*/\beta_{B+6k}=\alpha_*+O(1/\ln^2Y)$. In both cases $a<b\le B$, so $2^{b+1}=O(\ln^2Y)$, and $\rho\ge1/2$ is bounded away from $1$. Apply Lemma 6 with $w=\lfloor Y^\rho\rfloor$ and $L_t=\lfloor t^{\alpha_*}\rfloor$: $\psi(w)\le(1+o(1))Y^{\alpha_*}$ while $L_t\ln64\sim(\ln64)^{1-\alpha_*}Y^{\alpha_*}$ and $(\ln64)^{1-\alpha_*}>1$. The rest is the necessity proof of Theorem 9. $\square$

## The three-frame example

The gate words $(10,39,13)$ and $(10,39,55)$ are $q=305613=3^4\,7^3\,11$ and $q'=305655=3\cdot5\cdot7\cdot41\cdot71$; erasing the last frame leaves the same record. Both are odd, so for every $k$, $|R(64^kq)-R(64^kq')|\le|H(q)-H(q')|+C\ln(\ln q'/\ln q)<0.001797976<2/1024$, and a common answer within $1/1024$ exists at every probe. The minima are at $k=1$: $R(64q)\in(1.25271807,1.25271809)$ and $R(64q')\in(1.25449735,1.25449737)$; the values at $k=0$ are larger, and $C\ln\ln(64^2u)-H(u)>1.61$ bounds every $k\ge2$. So the minima lie on both sides of $1.253$.

## What the program checks

`erased-window-readers.py` needs python-flint 0.9.0 and runs in under a second. It checks the two constants for $\delta=1/1024$, the three-frame example with 200-bit balls, the valuation and the ratio $15/16$ for $q=64b+40$, the identity of Lemma 2 on random pairs, the inequality $\sum_{p\le w}p^{-e_p-1}<3/\sqrt w$ on sampled $w\le20000$, and, on the valuations $0,\ldots,5$, that the truncated table is the unique table with the best least same-label ratio $\beta_{N-1}/\beta_5$ ($16/21$, $8/9$, $20/21$ for two, three and four labels), together with $\beta_{N-2}/\beta_{N-1}<\beta_{N-1}$ and the critical powers $1/2,3/4,15/16$.
