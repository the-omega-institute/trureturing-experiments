# Ergodic lemmas for one measured direction

Several statements in §30.12.1 of *Geometric Intuition for Quantum Computing* follow a single measured direction in the root octant: the cell containing it is subdivided again and again, and the gates read along the way write an address. This note proves the facts about that process which those statements share. The notes that use them cite the lemma numbers below.

## Setting

Write $\Delta=\{u\in\mathbb R^3:u\ge0,\ u_1+u_2+u_3=1\}$ for the plane section of the octant, and $\lambda$ for normalized area on it. A cell is given by an integer matrix $V$ with positive determinant; its columns $v_j$ span the cone, and the cell is the triangle $\Delta_V=\{Vu/\mathbf 1^{\mathsf T}Vu:u\in\Delta\}$. With column sums $s_j=\mathbf 1^{\mathsf T}v_j$,
$$\lambda(\Delta_V)=\frac{\det V}{s_1s_2s_3},$$
because the vertices $v_j/s_j$ lie on the plane and the determinant of three points on it is proportional to the area they span. The root is $V=I$. A substep replaces $V$ by one of its four children $VK_1,VK_2,VK_3$ (corners) and $VN$ (centre), where $K_i$ keeps $e_i$ and sends $e_j$ to $e_i+e_j$, and $N$ has columns $e_1+e_2,\ e_2+e_3,\ e_3+e_1$. So the corner child at vertex $1$ has column sums $(a,a+b,a+c)$ and the centre child $(a+b,b+c,c+a)$, where $(a,b,c)$ are the sums of $V$. The four children tile the cell. Three substeps form a frame. The book attaches a fixed vertex order to each child; the order is irrelevant below, since every bound is symmetric in the three vertices.

Under $\lambda$ conditioned on a cell, the next substep chooses a child with probability equal to its area ratio. A Born law conditioned on the root octant, for any qubit state with Bloch vector $r$, has density $(1+r\cdot x)/(\pi/2+\pi S/4)$ on the sphere, with $S=r_1+r_2+r_3\ge-\sqrt3$. The radial map from the plane has $d\Omega/d\lambda\le3\sqrt3/2$, so every such Born law has density at most $12\sqrt3/(\pi(2-\sqrt3))$ with respect to $\lambda$. **An event of $\lambda$-measure zero therefore has probability zero under every Born law, and a tail bound under $\lambda$ holds under every Born law with this constant.**

The map $T:\Delta\to\Delta$ sends each child triangle onto $\Delta$ by the inverse of $u\mapsto K u/\mathbf 1^{\mathsf T}Ku$. For a depth-$n$ cylinder with matrix $V$, $T^n$ maps $\Delta_V$ bijectively onto $\Delta$; its inverse $\psi_V(u)=Vu/\mathbf1^{\mathsf T}Vu$ has Jacobian $\det V/(\sum_js_ju_j)^3$ with respect to $\lambda$.

## Lemma 1. Invariant density

$\mu=\rho\,\lambda$ with $\rho(u)=\dfrac{2}{\pi^2(1-u_1)(1-u_2)(1-u_3)}$ is a $T$-invariant probability measure, equivalent to $\lambda$.

*Proof.* Invariance means $\sum_K\rho(\psi_K(u))\,J_{\psi_K}(u)=\rho(u)$, summed over the four children. Put $f=1/\prod(1-u_j)$. For the corner at vertex $1$, $\psi(u)=(1,u_2,u_3)/(2-u_1)$ with Jacobian $(2-u_1)^{-3}$, and $1-\psi_j$ equals $(1-u_1)$, $(1+u_3)$, $(1+u_2)$ over $2-u_1$. The term is $1/[(1-u_1)(1+u_2)(1+u_3)]$. For the centre, $\psi(u)=(1-u_2,1-u_3,1-u_1)/2$ with Jacobian $2/8$, and the term is $2/\prod(1+u_j)$. With $e_2,e_3$ the elementary symmetric functions of $u$ (so $e_1=1$), $\prod_{j\ne i}(1-u_j)=u_i+u_ju_k$ and
$$\sum_i(1+u_i)(u_i+u_ju_k)+2\prod(1-u_j)=(2-e_2+3e_3)+2(e_2-e_3)=2+e_2+e_3=\prod(1+u_j).$$
Dividing by $\prod(1+u_j)\prod(1-u_j)$ gives the invariance identity. A permutation of the child's vertices composes $\psi$ with a coordinate permutation, which leaves $f$ and the Jacobian unchanged. For the normalization, integrate first over $u_2$ with $u_1$ fixed, using $d\lambda=2\,du_1du_2$: $\int_\Delta f\,d\lambda=4\int_0^1\frac{-\ln u}{1-u^2}\,du=4\sum_{k\ge0}(2k+1)^{-2}=\pi^2/2$. $\square$

The density is unbounded at the vertices but integrable, so $\lambda(E_n)\to0$ implies $\mu(E_n)\to0$.

## Lemma 2. Balance

Write $\kappa(V)=\max_js_j/\min_js_j$.

1. The column sums satisfy the triangle inequality at every cell, and $\kappa\le2$ after every centre.
2. Call a *segment* a maximal run of substeps that keep one vertex, closed by the first centre or the first substep at a different corner (that substep included). Every segment ends with $\kappa\le3$.
3. From any cell with $\kappa\le3$, the probability that the next $k$ substeps keep one vertex is at most $27/(k+3)^2$; from $\kappa\le5$ it is at most $75/(k+5)^2$. The first corner substep from $\kappa\le3$ has conditional probability at most $9/16$, and a centre at most $1/4$.
4. Within two substeps after a cell with $\kappa\le3$, the next frame boundary has $\kappa\le5$.

*Proof.* The root has sums $(1,1,1)$, and both kinds of child preserve the triangle inequality: $a\le(a+b)+(a+c)$ and $a+b\le a+(a+c)$ follow from $b\le a+c$, and $a+b\le(b+c)+(c+a)$. After a centre, $(a+b)/(b+c)\le2$ is $a\le b+2c$. After $k\ge1$ substeps at vertex $1$ the sums are $(a,ka+b,ka+c)$; moving to the corner at vertex $2$ gives $((k+1)a+b,\ ka+b,\ 2ka+b+c)$, whose ratio is at most $3$ because $c\le a+b\le ka+2b$. For 3, the conditional probability of $k$ steps at vertex $1$ is the product of the area ratios, $bc/((ka+b)(ka+c))$; it increases in $b,c\le\kappa a$, so it is at most $\kappa^2/(k+\kappa)^2$. Summing over the three vertices gives the bounds, and $k=1,\kappa=3$ gives $9/16$. The centre ratio is $2abc/((a+b)(b+c)(c+a))\le1/4$ by $a+b\ge2\sqrt{ab}$. For 4, a corner child has sums $(a,a+b,a+c)$ with $a$ among the old sums, so its ratio is at most $1+\kappa$; a centre gives at most $2$. $\square$

In particular a segment from a cell with $\kappa\le3$ has length $L$ with $\Pr(L>k\mid\text{past})\le27/(k+3)^2$, so $\mathbb E[L\mid\text{past}]\le1+27\sum_{k\ge1}(k+3)^{-2}<8.67$. A segment that never ends keeps one vertex forever, which has probability zero, so $\lambda$-almost every direction has infinitely many segment ends.

## Lemma 3. Distortion

For a cylinder $\Delta_V$ and measurable $B\subset\Delta$, $\kappa^{-3}\lambda(B)\le\lambda(\psi_V(B))/\lambda(\Delta_V)\le\kappa^3\lambda(B)$ with $\kappa=\kappa(V)$.

*Proof.* The conditional density of $T^n$ on $\Delta_V$ is $s_1s_2s_3/(\sum_js_ju_j)^3$, and $\min_js_j\le\sum_js_ju_j\le\max_js_j$. $\square$

## Lemma 4. Ergodicity with a finite register

Let $Q$ be a finite set and let each substep symbol $c$ act on $Q$ by a permutation $\pi_c$. Let $S\subset Q$ be an orbit of the group generated by the $\pi_c$. On the space of symbol sequences with the measure induced by $\mu$, the skew product $(x,q)\mapsto(Tx,\pi_{c(x)}q)$ preserves $\mu\times\mathrm{unif}_S$ and is ergodic.

*Proof.* Preservation holds because each $\pi_c$ is a bijection. Let $A$ be invariant and write $A_q$ for its fibres; then $x\in A_q$ if and only if $T^nx\in A_{\pi_w q}$, where $w$ is the word of the first $n$ symbols. So on a depth-$n$ cylinder $P$ with word $w$, $A_q\cap P=\psi_P(A_{\pi_wq})$. Suppose $\lambda(A_q)>0$. Since $A_q$ is measurable for the $\sigma$-algebra generated by cylinders, Lévy's theorem gives a point of $A_q$ with $\lambda(P_n\setminus A_q)/\lambda(P_n)\to0$ along its cylinders, and we may require infinitely many segment ends (Lemma 2). At those $n$, Lemma 3 gives $\lambda(\Delta\setminus A_{\pi_{w_n}q})\le27\,\lambda(P_n\setminus A_q)/\lambda(P_n)\to0$. Some $q'$ occurs infinitely often, so $A_{q'}$ has full measure. Every element of $S$ is reached from $q'$ by a positive word, since a semigroup of permutations of a finite set is a group. For such a word $w$ with cylinder $P$, almost every $x\in P$ lies in $A_{q'}$, hence $T^nx\in A_{\pi_wq'}$ for almost every $x\in P$; since $T^n$ maps $P$ onto $\Delta$ nonsingularly, $A_{\pi_wq'}$ has full measure. So every fibre over $S$ is full or every fibre is null. $\square$

*Frame version.* The same proof applies to $T^3$ with the $64$ blueprint gates as symbols and a permutation $\pi_G$ of $Q$ for each gate: use frame boundaries with $\kappa\le5$, which occur infinitely often (Lemma 2.4), and the constant $125$.

**Consequences used later.** Apply Lemma 4 with $Q=\mathbb Z/3\times\mathbb Z/3\times\mathbb Z/M$, $M$ odd: the substep phase, the vertex offset of the label, and the address modulo $M$. The book's rule (§39.11) is: a blueprint centre keeps the offset and appends the digit $3$; a blueprint corner $b\in\{1,2,3\}$ moves the offset from $o$ to $o+b-1$ and appends the digit $o+b-1\bmod 3$; the address becomes $4x+\text{digit}$. Each symbol acts by a permutation since $M$ is odd. The orbit of the start $(0,0,1)$ is all $9M$ states: every symbol advances the phase; the inverse of corner $1$ followed by the centre keeps phase and offset and translates the address by $3-o$, which at offset $1$ generates $\mathbb Z/M$; corner $2$ moves between offsets. With Birkhoff's theorem, for $\mu$-almost every direction and hence (Lemma 1 and the Setting) for $\lambda$- and Born-almost every direction:

- (4a) every finite blueprint word occurs at frame boundaries with frequency equal to its $\mu$-measure, which is positive;
- (4b) at frame boundaries, (offset, $q_t\bmod M$) is equidistributed on $\mathbb Z/3\times\mathbb Z/M$, jointly with the next frames: the frequency of $\{q_t\equiv a\pmod M\text{ and the next frames read }w\}$ is $\mu(w)/M$;
- (4c) the same holds for any other finite register driven by permutations, on the orbit of its start. For example, fix a bijection $\pi$ of $\{0,\dots,63\}$ and let $q^\pi_t=64q^\pi_{t-1}+\pi(g_t)$ from $q^\pi_0=1$, where $g_t$ is the arithmetic gate of frame $t$. The frame register (offset, $q^\pi\bmod M$) is driven by permutations, and its orbit is all of $\mathbb Z/3\times\mathbb Z/M$: in $\ell$ frames with $64^\ell\ge M$ the digits $\pi(g_i)$ run over all base-$64$ words, so every residue is reached, and a final gate chosen for its offset change fixes the offset after the preceding residue is solved for. So $q^\pi_t$ is equidistributed modulo $M$ at frame boundaries, jointly with the following frames.

Countably many such statements hold on one common full-measure set.

## Lemma 5. Linearly many swappable gates

Blueprint gate $0$ is three centres, with matrix $M_0=N^3$; blueprint gate $1$ is two centres and the corner at vertex $1$, with matrix $M_1=N^2K_1$:
$$M_0=\begin{pmatrix}2&3&3\\3&2&3\\3&3&2\end{pmatrix},\qquad M_1=\begin{pmatrix}1&2&3\\2&3&3\\1&3&2\end{pmatrix},\qquad\det M_0=8,\ \det M_1=4.$$
Both keep the vertex offset. From a frame boundary with $\kappa\le5$, the gate-$0$ child has conditional probability $8s_1s_2s_3/\prod_j(\mathbf1^{\mathsf T}VM_0e_j)\ge1/(64\kappa^3)\ge1/8000$, because each new sum is at most $8\max_js_j$.

There is an absolute $c>0$ such that, from any cell at a frame boundary with $\kappa\le5$, the next $n$ frames contain at least $cn$ blueprint gates in $\{0,1\}$ except on an event of conditional probability $O(\ln(2n)/n)$.

*Proof.* Let $J_1,J_2,\dots$ be the successive segment lengths. By Lemma 2, $\Pr(J_i>h\mid\text{past})\le75/(h+5)^2$ (the first segment may start at $\kappa\le5$; later ones start at $\kappa\le3$). With $J_i'=\min(J_i,n)$, the conditional mean of $J_i'$ is bounded and its conditional second moment is $O(\ln 2n)$. Take $m=\lfloor c_1n\rfloor$ with $c_1$ small. The probability that some $J_i>n$, $i\le m$, is $O(m/n^2)$. The martingale $\sum_{i\le m}(J_i'-\mathbb E[J_i'\mid\text{past}])$ has variance $O(m\ln 2n)$, so by Chebyshev $\sum_{i\le m}J_i\le3n-3$ except with probability $O(\ln(2n)/n)$. Then at least $m$ segment ends lie in the first $3n-3$ substeps. Moving each to the next frame boundary gives $\kappa\le5$ (Lemma 2.4), and one boundary receives at most three ends, so at least $m/3$ of the first $n$ frames start with $\kappa\le5$. Let $B_f$ mark those frames and $I_f$ indicate a gate in $\{0,1\}$ at frame $f$. Then $\sum_fB_f(I_f-\mathbb E[I_f\mid\text{past}])$ is a martingale with variance at most $n$, and $\mathbb E[I_f\mid\text{past}]\ge1/8000$ when $B_f=1$. Chebyshev gives $\sum_fI_f\ge m/24000-c_1n/48000$ except with probability $O(1/n)$, so $c=c_1/50000$ works for large $n$. $\square$

From the root, (4a) gives more simply that the number $J_r$ of gates in $\{0,1\}$ among the first $r$ frames satisfies $J_r/r\to\mu(\{0,1\})>0$ almost surely.

## Lemma 6. One divisible choice in a hidden block

*Swap ratio.* Replacing one gate $0$ by a gate $1$, or back, in any fixed context $PM_0S$ versus $PM_1S$ changes the cell area by a factor in $[2/27,27/4]$, so certainly in $[1/54,54]$. Indeed the entries of $M_0/M_1$ lie in $[2/3,3]$, so each column sum of $wM_0S$ and $wM_1S$ (with $w=\mathbf1^{\mathsf T}P\ge0$) differ by a factor in $[2/3,3]$, and the determinants differ by $2$.

Let $d>1$ be odd and $r=\lfloor\log_{64}d\rfloor\ge1$. Fix a frame boundary $\tau$ with any cell, address and offset, consider the next $n$ frames with $r\le cn/2$, and let $t\ge\tau+n$. Let $G$ be the event of Lemma 5 for these $n$ frames. Then
$$\Pr\bigl(G\cap\{d\mid q_t\}\bigm|\text{cell at }\tau\bigr)\le(55/54)^{-cr/2}\le C_0\,d^{-\alpha},\qquad\alpha=\frac{c\ln(55/54)}{2\ln64}.$$
The same bound with $(55/54)^{-cr}$ holds from the root for $\{J_r\ge cr,\ d\mid q_t\}$.

*Proof.* Split the $n$ frames into consecutive groups of $r$ frames. On $G$ some group contains at least $cr/2$ gates in $\{0,1\}$, since otherwise the total would be below $cn/2+r\le cn$. Choose the first such group, and hide only the distinction between $0$ and $1$ at its positions in that group; everything else stays visible, including which group was chosen and whether $G$ holds. Within one class of hidden choices, the offsets are the same everywhere, so the arithmetic gates outside the block are fixed, and the $2^J$ choices give distinct addresses at the end of the block, all in one interval of $64^r\le d$ consecutive integers. Afterwards the address is updated by $x\mapsto64^\ell x+B$ with fixed $\ell,B$, which is invertible modulo the odd $d$, so at most one choice gives $d\mid q_t$. By the swap ratio, every choice at Hamming distance $j$ from it has at least $54^{-j}$ of its mass, so its share of the class is at most $(1+1/54)^{-J}$. Summing over classes gives the bound. $\square$

## What the program checks

`direction-ergodic-lemmas.py` uses only the Python standard library and runs in about ten seconds. It checks:

- the transfer identity of Lemma 1 exactly at random rational points, for random vertex orders, and the series for $\pi^2/2$;
- that the children tile the cell and the corner and centre ratios, on all words of length $4$;
- Lemma 2 on all words of length $8$: the triangle inequality, $\kappa\le3$ at every segment end and $\kappa\le5$ within two more substeps, and the tail and first-step bounds exactly on a grid of balanced sums; the bound $8.67$;
- the distortion bounds of Lemma 3 at random points of random cells;
- that every blueprint substep permutes (phase, offset, address mod $M$), and that the orbit of $(0,0,1)$ is all $9M$ states, for twelve odd $M$ up to $315$;
- $M_0=N^3$, $M_1=N^2K_1$, their determinants and entry ratios, the swap ratio in $400$ random contexts, and the gate-$0$ bound $1/(64\kappa^3)$ on all cells of depth $5$ with $\kappa\le5$.

It prints `PASS 17 checks`.
