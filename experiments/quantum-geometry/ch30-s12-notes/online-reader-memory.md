# Memory of an online reader of ray margins

Supports two paragraphs of §30.12.1 of *Geometric Intuition for Quantum Computing*:

- **memory lower bound.** "for almost every direction record, if the upper limit of the absolute error in estimating the ray minimum margin, divided by $C\ln\ln t$, is to be strictly below $1/2$, then after $j$ frames the reader must keep $64^j$ mutually orthogonal memory states, that is at least $6j$ classical bits or qubits. Two different prefixes, even after receiving exactly the same blueprint gates, have ray minimum margins differing by $(1+o(1))C\ln\ln t$ at infinitely many depths ... When the upper limit may equal $1/2$, the clock alone gives $C\ln(t\ln64)-(C/2)\ln\ln t$, which attains the bound ... also for the uniform stream prepared independently in $I_8/8$ in every frame";
- **limited memory.** "let $d_j$ be the total memory dimension available at frame $j$. For the independent uniform stream the optimal success probability is exactly $\inf_{j\ge1}\min(1,d_j/64^j)$ ... The ordered cells of the true subdivision have a geometric entropy rate of about $4.7200655$ bits per frame. If the space rate is strictly below this number along a subsequence, the probability of long-run accuracy below half the peak is zero. With any higher space rate ... the success probability of the whole record can be made arbitrarily close to one."

Lemma numbers refer to [the lemma note](direction-ergodic-lemmas.md); Propositions A and B and equation (1) are in [the running-maximum note](running-divisor-maximum.md).

## Setting

$C=e^\gamma$, $D(n)=\sigma(n)/n$, $R(n)=C\ln\ln n-D(n)$, $H(n)=2D(\operatorname{odd}n)$, $A_t=C\ln(t\ln64)$. The *ray minimum margin* of an address $q$ at depth $t$ is $m(q)=\min\{R(64^kq):k\ge0,\ 64^kq>5040\}$. For $64^t\le q<2\cdot64^t$ and large $t$, §0 of the running-maximum note gives
$$m(q)=A_t-H(q)+O((\ln t)/t).\tag{0}$$

*Two models.* In model G one direction is measured in the root octant and the reader receives the blueprint gates of its subdivision. In model U the $64$ blueprint gates of the frames are independent and uniform. (Given the offsets, blueprint and arithmetic gates determine each other frame by frame, so in model U the arithmetic gates are also independent and uniform.) The Born law of every qubit state has a density with respect to $\lambda$ that is at most $K=12\sqrt3/(\pi(2-\sqrt3))$ (Setting of the lemma note) and vanishes in at most one direction, so it has the same null sets as $\lambda$.

*Histories and tails.* A past $w$ is a blueprint word of $j$ frames; there are $64^j$ of them, each with positive probability in both models. A tail $\beta$ is an infinite blueprint word. Write $q^w_t(\beta)$ for the address after reading $w$ and then the first $t-j$ frames of $\beta$, and $m^w_t(\beta)=m(q^w_t(\beta))$. In model G, given $w$, the tail coordinate $T^{3j}x$ has a density with respect to $\lambda$ between $\kappa(w)^{-3}$ and $\kappa(w)^3$ (Lemma 3), and $\kappa(w)\le3j+1$ because a corner raises the column ratio by at most one and a centre resets it to at most $2$. So for every $w$ the conditional law of the tail has the same null sets as $\lambda$; in model U the tail is independent of $w$.

*Readers.* Between frames $j$ and $j+1$ the reader keeps a quantum system of dimension $d_j$ (classical memory is the special case of diagonal states). At each frame it receives the gate, applies a quantum instrument to its memory and emits a number $Y_t$. The clock $t$ is free, and arbitrary computation within a frame is allowed. Let $\rho_w$ be the memory state after the past $w$, averaged over the reader's own randomness. Given $\rho$ and a tail $\beta$, the future outputs $(Y_t)_{t>j}$ have a law $P_{\rho,\beta}$. For a measurable set $E$ of output sequences, $\rho\mapsto P_{\rho,\beta}(E)$ is affine: it is affine on cylinder sets by linearity of the instruments, and a measure is determined by its values on cylinders. An affine map from the states of a $d_j$-dimensional system to $[0,1]$ has the form $\rho\mapsto\operatorname{tr}(B\rho)$ with $0\le B\le I$; write $B_E(\beta)$ for this effect. Disjoint events have effects summing to the effect of their union, which is at most $I$.

The success event is $S=\{\limsup_t|Y_t-m_t|/(C\ln\ln t)<1/2\}$, with $m_t$ the actual ray minimum margin.

## 1. Two histories on one tail

**Lemma C (common covering).** Let $\delta\in\{1,2\}$, $\pi(a)=a+\delta\bmod3$ for $a\in\{0,1,2\}$ and $\pi(3)=3$. Let $M>1$ be odd and $B=\lceil\log_4M\rceil$. Put $f(x)=\bigl|\frac14\sum_{a=0}^3e^{2\pi i(ax_1+\pi(a)x_2)}\bigr|$, and let $r<1$ be its maximum over $x\in[-\frac12,\frac12]^2$ with $\max_c|x_c|\ge1/8$. If $(1+24r^m)^B<2$, then every pair of residues modulo $M$ has the form $\sum_{i<mB}4^{mB-1-i}(a_i,\pi(a_i))$ with $a_i\in\{0,1,2,3\}$. So $O(\ln M\,\ln\ln(3M))$ digits suffice.

*Proof.* The vectors $(a,\pi(a))$ differ from $(0,\pi(0))$ by vectors that generate $\mathbb Z^2$: for $\delta=1$ they include $(1,1)$ and $(3,2)$, of determinant $-1$, and for $\delta=2$ they are $(1,-2),(2,-1),(3,1)$, whose $2\times2$ determinants $3,5,7$ have greatest common divisor $1$. Hence $f(x)=1$ only for $x\in\mathbb Z^2$, and $r<1$ by compactness. Take the digits independent and uniform. The Fourier coefficient of the sum at a frequency $\xi\in(\mathbb Z/M)^2$ has modulus $\prod_if(4^i\xi/M)$. Group the $mB$ digits into $m$ blocks of $B$ and put $F(\xi)=\prod_{i<B}f(4^i\xi/M)$. As in Lemma 1 of [the extremal-ray note](two-gate-extremal-rays.md), Hölder's inequality and the fact that multiplication by $4^B$ permutes the nonzero frequencies bound the nontrivial Fourier mass by $\sum_{\xi\ne0}F(\xi)^m$. Let $x_i\in[-\frac12,\frac12)^2$ represent $4^i\xi/M$ and $v_i=4x_i-x_{i+1}\in\{-2,\dots,2\}^2$. The code $(v_0,\dots,v_{B-1})$ places $x_0$ in a half-open square of side $4^{-B}\le1/M$, so it determines $\xi$, and the zero code belongs only to $\xi=0$. If $v_i\ne0$, some coordinate has $4|x_{i,c}|\ge1-|x_{i+1,c}|\ge\frac12$, so $f(x_i)\le r$. Counting codes by their nonzero entries, each with $24$ choices,
$$\sum_{\xi\ne0}F(\xi)^m\le(1+24r^m)^B-1<1.$$
By Fourier inversion every pair has positive probability. $\square$

The program bounds $r<0.97$ (the maximum on a grid of spacing $1/400$ is $0.94226$, plus a Lipschitz margin) and checks the covering directly for small $M$.

**Lemma S (separation).** In either model, fix pasts $u\ne v$ of $j$ frames. For almost every tail $\beta$,
$$\limsup_{t\to\infty}\frac{|m^u_t(\beta)-m^v_t(\beta)|}{C\ln\ln t}=1,$$
and the same holds with $m$ replaced by $D$ or $H$ of the two addresses.

*Proof.* *Upper bound.* By (0), $|m^u_t-m^v_t|\le\max(H(q^u_t),H(q^v_t))+o(1)$. Proposition A applies to each address process. Its proof uses only hidden choices between the blueprint gates $0$ and $1$ inside the tail; these keep the offset, and at offset $o$ they are the arithmetic gates $63$ and $60+o$, which differ by $3-o\ne0$. So the choices in a hidden block of $r$ frames lie in an interval of fewer than $64^r$ addresses and are distinct modulo every odd $d\ge64^r$. In model U the first $r$ tail frames are uniform, so $\Pr(d\mid q^w_t)\le64^{-r}\le64/d$ directly. With Mertens this gives $\limsup H(q^w_t)/(C\ln\ln t)\le1$ for both addresses, as in the running-maximum note.

*Lower bound.* For $T=100^l$ let $y=\lfloor\ln T/(\ln\ln T)^2\rfloor$, $L_y=\operatorname{lcm}(1,\dots,y)$ and $M=\operatorname{odd}(L_y)$. It suffices to find, for all large $l$, a depth $t\in[T/100,T]$ with
$$L_y\mid q^u_t,\qquad\text{and no odd prime }p\le y\text{ divides }q^v_t\text{ unless }p\mid q^v_j-q^u_j.\tag{2}$$
Then $D(q^u_t)\ge D(L_y)=(1+o(1))C\ln y=(1+o(1))C\ln\ln t$ by (1), while
$$H(q^v_t)\le2\prod_{p\mid q^v_j-q^u_j}\frac p{p-1}\cdot\prod_{y<p\le(\ln t)^{1+\varepsilon}}\frac p{p-1}\cdot e^{o(1)},$$
the last factor by Proposition A for $q^v$ and the middle product tending to $1+\varepsilon$ by Mertens. So $H(q^v_t)=O_{u,v}(1)$, and with $D(q^u_t)\le H(q^u_t)$ and (0), $|X^u_t-X^v_t|\ge(1+o(1))C\ln\ln t$ for all three targets.

Every substep preserves the offset difference $\delta$ of the two histories and appends a digit to both: a centre gives $3$ to both, and a corner gives $a$ to the first and $\pi(a)$ to the second.

- *Same final offset* ($\delta=0$). The tails give the same arithmetic gates, so $q^v_t-q^u_t=(q^v_j-q^u_j)64^{t-j}$ with $q^v_j\ne q^u_j$. If $L_y\mid q^u_t$, an odd $p\le y$ divides $q^v_t$ only if it divides $q^v_j-q^u_j$. The proof of Proposition B, applied to the address process $q^u$ along the tail, gives such $t$ in every scale, since $\lfloor\ln T/10\rfloor\ge y$.
- *Different offsets* ($\delta\ne0$). At a frame boundary $\tau\in[T/100,T]$ with $\kappa\le5$, specify the next substeps. A final block of $F=\lceil\frac12\log_2y\rceil$ substeps carries the digit $0$ for $u$, which makes $2^{2F}\mid q^u_t$. Before it, by Lemma C, $O(\ln M\ln\ln M)$ digits move the pair $(q^u,q^v)$ to the residues modulo $M$ that become $(0,1)$ after the final block; the starting pair only translates the target. At most two padding substeps align the end to a frame boundary. Then $q^u_t\equiv0$ and $q^v_t\equiv1\pmod M$, so (2) holds. The word has $O(y\ln y)=o(\ln T)$ substeps, since $\ln M\le1.04y$. Its cell has area at least $2^{-3\cdot o(\ln T)}$ from the root, since the largest column sum at most doubles at each substep, so by Lemma 3 its conditional probability is at least $T^{-o(1)}$ in model G; in model U it is $T^{-o(1)}$ as well. Balanced frame boundaries have positive lower density (proof of Proposition B), so $[T/100,T]$ holds $T^{1-o(1)}$ disjoint trials, each decided before the next starts, and all fail with probability at most $\exp(-T^{1-o(1)})$, which is summable over $l$. $\square$

Along the successes of the different-offset trials, $H(q^v_t)\to2$.

## 2. Orthogonal memory

**Theorem 1.** In either model, if a reader has $\Pr(S)=1$ for some input state, then for every $j$ the states $\rho_w$ of the $64^j$ pasts have pairwise orthogonal supports. Hence $d_j\ge64^j$, that is at least $6j$ bits or qubits.

*Proof.* For a tail $\beta$ put $E_w(\beta)=\{\limsup_t|Y_t-m^w_t(\beta)|/(C\ln\ln t)<1/2\}$ and $B_w(\beta)=B_{E_w(\beta)}(\beta)$. By Lemma S, for almost every $\beta$ these events are pairwise disjoint over the $64^j$ pasts, since an output sequence in two of them would keep the two margins within $(1-\epsilon)C\ln\ln t$ of each other for all large $t$. So $\sum_wB_w(\beta)\le I$. Given the past $w$, the memory state $\rho_w$ is independent of the tail, and $S$ coincides with $E_w(\beta)$. So $\Pr(S)=1$ means that $\operatorname{tr}(B_w(\beta)\rho_w)=1$ for almost every $\beta$ under the conditional tail law given $w$, hence for $\lambda$-almost every $\beta$, simultaneously for all $w$. Fix such a $\beta$. Since $\operatorname{tr}((I-B_w)\rho_w)=0$ and $I-B_w\ge0$, $\rho_w$ is supported on the eigenspace $\{B_w=1\}$. For a unit vector $\psi$ in it and $w'\ne w$, $\langle\psi,B_{w'}\psi\rangle\le\langle\psi,(I-B_w)\psi\rangle=0$, so $B_{w'}\psi=0$ and $\psi$ is orthogonal to $\{B_{w'}=1\}$. $\square$

*Attaining the bound.* Keeping the whole past uses $64^j$ states; with it the reader knows $q_t$ and outputs $Y_t=A_t-H(q_t)$, whose error is $O((\ln t)/t)$ by (0). If the upper limit may equal $1/2$, no memory is needed: $Y_t=A_t-\frac C2\ln\ln t$ has $|Y_t-m_t|/(C\ln\ln t)=|H(q_t)/(C\ln\ln t)-\frac12|+o(1)$, and $H(q_t)/(C\ln\ln t)$ lies in $[0,1+o(1)]$ almost surely with upper limit $1$ (Propositions A and B), so the upper limit of the error is exactly $1/2$.

## 3. Limited memory

### 3.1 The uniform stream

**Theorem 2.** In model U, for every sequence of dimensions $d_j\ge1$,
$$\max_{\text{readers}}\Pr(S)=\inf_{j\ge1}\min(1,d_j/64^j).$$

*Upper bound.* Fix $j$. As in Theorem 1, for almost every tail $\sum_wB_w(\beta)\le I$, and $\Pr(S)=64^{-j}\sum_w\mathbb E_\beta\operatorname{tr}(B_w(\beta)\rho_w)$ because the past is uniform and independent of the tail. Since $\operatorname{tr}(B\rho)\le\operatorname{tr}B$ for a state $\rho$ and $B\ge0$,
$$\Pr(S)\le64^{-j}\,\mathbb E_\beta\operatorname{tr}\sum_wB_w(\beta)\le d_j/64^j.$$

*Attainment.* Put $n_0=1$ and $n_j=\min(d_j,64n_{j-1})$. A deterministic classical reader keeps a set $K_j$ of $n_j$ pasts of length $j$, all children of pasts in $K_{j-1}$, and stores the index of the current one; transitions out of $K_j$ are mapped to an arbitrary index. While the true past stays in $K_j$, the reader knows it and outputs $A_t-H(q_t)$, so $S$ holds on $\bigcap_j\{w_j\in K_j\}$. These events decrease, and $\Pr(w_j\in K_j)=n_j/64^j=\min\bigl(1,\min_{i\le j}d_i/64^i\bigr)$. $\square$

### 3.2 The geometric rate

**Proposition H.** For $\lambda$-almost every direction, the areas $A_j=\lambda(\Delta_{w_j})$ of the cells after $j$ frames satisfy $-\frac1j\log_2A_j\to h_{\rm geom}$, where
$$h_{\rm geom}=\frac3{\ln2}\Bigl[(1-3\mu_1)\ln4+\frac{72}{\pi^2}\int_{1/2}^1\frac{(\ln x)^2}{1-x^2}\,dx\Bigr],\qquad\mu_1=\frac8{\pi^2}\int_{1/2}^1\frac{-\ln x}{1-x^2}\,dx,$$
that is $h_{\rm geom}=4.72006550035621490843\ldots$ bits per frame.

*Proof.* Let $J$ be the Jacobian of the substep map $T$ with respect to $\lambda$. On the corner child at vertex $i$, $x=K_iu/(2-u_i)$, so $x_i=1/(2-u_i)\ge\frac12$ and $J(x)=(2-u_i)^3=x_i^{-3}$. On the centre child $x=Nu/2$, so every $x_k\le\frac12$, and $J=8/2=4$. Thus $1\le J\le8$. For $x$ in a depth-$n$ cell $V$ and $u=T^nx$, the Jacobian of $T^n$ is $(\sum_ks_ku_k)^3/\det V$ while $\lambda(\Delta_V)=\det V/(s_1s_2s_3)$, so
$$\Bigl|\ln\lambda(\Delta_V)+\sum_{k<n}\ln J(T^kx)\Bigr|\le3\ln\kappa(V)\le3\ln(n+1).$$
By Lemma 4, $T$ is ergodic for the invariant probability $\mu$ with density $2/(\pi^2\prod_k(1-x_k))$ (Lemma 1). Birkhoff's theorem therefore gives $-\frac1n\ln\lambda(\Delta_{V_n})\to\int\ln J\,d\mu$ for $\mu$-, hence $\lambda$-almost every $x$. A frame is three substeps.

To evaluate the integral, integrate the density over $x_2$ at fixed $x_1$, with $x_3=1-x_1-x_2$ and $d\lambda=2\,dx_1dx_2$:
$$\frac4{\pi^2(1-x_1)}\int_0^{1-x_1}\frac{dx_2}{(1-x_2)(x_1+x_2)}=\frac{-8\ln x_1}{\pi^2(1-x_1^2)},$$
the density of $x_1$ under $\mu$ (its integral is $1$). The corner cells are $\{x_i\ge\frac12\}$ and the centre cell is the rest, so by symmetry $\int\ln J\,d\mu=(1-3\mu_1)\ln4+9\int_{x_1\ge1/2}(-\ln x_1)\,d\mu$, which is the formula. Expanding $1/(1-x^2)=\sum_nx^{2n}$ turns both integrals into rapidly convergent series. $\square$

*Remark.* $h_{\rm geom}$ is also the entropy rate of the process of blueprint gates under $\mu$, and of the arithmetic gates. By the Shannon–McMillan–Breiman theorem $-\frac1j\log_2\mu(\Delta_{w_j})$ tends to that entropy rate. Moreover $\mu(\Delta_{w_j})/\lambda(\Delta_{w_j})$ stays bounded along almost every path, since after the first segment end the cell stays at positive distance from the root vertices, where the density is bounded.

### 3.3 One measured direction

**Theorem 3.** In model G:

1. If $\liminf_j\frac1j\log_2d_j<h_{\rm geom}$, then $\Pr(S)=0$ for every reader and every input state.
2. For every $R>h_{\rm geom}$ and $\delta>0$ there is a deterministic classical reader with $\log_2d_j\le Rj+O(1)$ and $\Pr(S)\ge1-\delta$ for every input state; on its success event the normalized error tends to $0$.

*Proof of 1.* Fix $\varepsilon>0$ and $j$ with $d_j\le2^{(h_{\rm geom}-2\varepsilon)j}$. Under the Born law, the pair (past $w$, tail coordinate $y$) has density at most $K(3j+1)^3A_w$ with respect to counting measure times $\lambda$. Split according to whether $A_w\le2^{-(h_{\rm geom}-\varepsilon)j}$. On the small-area part, as in Theorem 2,
$$\Pr(S,\ A_w\text{ small})\le\sum_w\int\operatorname{tr}(B_w(y)\rho_w)\,K(3j+1)^3A_w\,d\lambda(y)\le K(3j+1)^3\,2^{-(h_{\rm geom}-\varepsilon)j}\,d_j\le K(3j+1)^32^{-\varepsilon j}.$$
The other part has probability at most $K\lambda(A_{w_j}>2^{-(h_{\rm geom}-\varepsilon)j})\to0$ by Proposition H. Letting $j\to\infty$ along the subsequence gives $\Pr(S)=0$.

*Proof of 2.* Choose $h_{\rm geom}<R'<R$. By Proposition H the paths with $A_{w_i}\ge2^{-R'i}$ for all $i\ge N$ have $\lambda$-measure tending to $1$ as $N\to\infty$, hence Born probability at least $1-\delta$ for large $N$ and every input state. The reader keeps the whole past for the first $N$ frames. After that it keeps only pasts whose cells met the threshold at every depth $i\ge N$, plus one failure state; distinct cells of one depth have disjoint interiors, so at most $2^{R'j}$ pasts qualify at depth $j$. The test uses the exact integer cell matrices. On the success event the reader knows the true past and outputs $A_t-H(q_t)$. $\square$

So $h_{\rm geom}$ is the infimum of the fixed space rates that achieve success probability arbitrarily close to $1$, while success probability $1$ needs $d_j\ge64^j$ for every $j$ (Theorem 1).

## What the program checks

`online-reader-memory.py` uses only the Python standard library and runs in a few seconds. It checks:

- that the digit pairs $(a,\pi(a))$ generate $\mathbb Z^2$ for both offset differences, and the bound $r<0.97$ from a grid of spacing $1/400$ with a Lipschitz margin;
- the covering of all residue pairs for $M=15,21,45,105$ and both offset differences, with $8$ to $10$ digits;
- the corner and centre child maps with exact rationals (two checks): $\mathbf1^{\mathsf T}K_iu=2-u_i$, the image coordinate $x_i=1/(2-u_i)$, the centre coordinates at most $1/2$, and the Jacobians $x_i^{-3}$ and $4$;
- the distortion inequality $|\ln\lambda(\Delta_V)+\ln J_{T^n}(x)|\le3\ln\kappa(V)$ at random depth-$12$ cells and points;
- the closed form of the $x_1$-marginal, by quadrature at several $x_1$;
- $h_{\rm geom}$ from the series, to $12$ digits;
- a $\lambda$-random path of $300000$ substeps whose area rate lies within $0.1$ of $h_{\rm geom}$;
- that the greedy reader of Theorem 2 attains $\inf_j\min(1,d_j/64^j)$ on random dimension sequences.

It prints `PASS 10 checks`.
