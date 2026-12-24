# Which dephasing snapshots have a memoryless past

A device leaves the eight addresses of a three-bit register alone and shrinks the coherences between them. The factor for the pair $i,j$ depends only on the difference $i\oplus j$. Somebody measures the seven factors at one instant and nothing else. Could the device have worked without a memory, so that a valid quantum channel leads from every moment to every later one? This note proves that the answer is a finite list of linear inequalities for the logarithms of the measured factors. There is one inequality for each nonzero bit mask, for every number of bits. They say that the noise acts, up to the choice of the history, like independent phase flips with nonnegative rates. The Hamiltonian, the jump operators and the rates of the unknown history may depend on time in any way. The note also gives the criterion for coherence factors without any symmetry, as long as no factor is zero, in closed form for three levels, and the version for every finite abelian group. Factors that are exactly zero remain open.

## 1. The question

[Section 38.33](https://github.com/the-omega-institute/trureturing-books/blob/982d5796ec3c73eae6b7b03d9cbbb35c5d4ff9b7/books/quantum-geometry/en/ch38-s33-triad-radix-hexadecimal-4096-yilin-superoperator-and-von-staudt-2730.md) of *Geometric Intuition for Quantum Computing* labels eight addresses by three bits. It lets the matrix entry $\rho_{ij}$ decay as $e^{-tr_s}$ with $s=i\oplus j$ and $r_0=0$. As a model it assumes that for each nonzero mask $m$ an independent jump multiplies the address $i$ by $(-1)^{m\cdot i}$ at rate $w_m/2$. Then $r_s$ is the sum of the $w_m$ with $m\cdot s=1$. The section proves four things.

1. Seven given rates come from weights $w_m\ge0$ exactly when $r_7$ lies in an explicit interval. This is checked in Lean.
2. For $r_1=\dots=r_6=1$ the map is a channel at every time $t\ge0$ exactly when $0\le r_7\le2$.
3. For $r_1=\dots=r_6=1$ and $r_7>2$ the map can be a channel at a single instant, but no memoryless evolution reaches it. The proof is in [Appendix J.1.1](https://github.com/the-omega-institute/trureturing-books/blob/982d5796ec3c73eae6b7b03d9cbbb35c5d4ff9b7/books/quantum-geometry/en/ch04-s02-s02-finite-environment-histories.md#sec-appendix-j-memoryless-origin).
4. The rate of an entry is minus the logarithm of its factor, divided by the elapsed time. The entries with the same difference $s=i\oplus j\ne0$ form a class, and the mean rate of a class is the average over its entries. Suppose the noise consists of independent real diagonal jumps, each of which acts only on the two ends of one of the twelve edges of the cube. Then the four classes whose $s$ has at least two ones have a common mean rate $R$, and the mean rates $a_1,a_2,a_3$ of the three edge classes $s=001,010,100$ satisfy $\sum_i\lvert R-a_i\rvert\le R$. All real numbers with this property occur. The same holds for every number $n\ge2$ of bits.

Two examples show what is at stake. Let $r_1=\dots=r_6=1$, $r_7=3$ and $q=e^{-t}$. The only eigenvalue of the matrix of factors that can become negative is $1-2q+q^3=(1-q)(1-q-q^2)$. It is $\frac18$ at $q=\frac12$ and $-\frac5{64}$ at $q=\frac34$, so the first map is a channel and the second is not. At $q=\frac9{16}$ the map is a channel, but the map at half the time, its entrywise square root with $q=\frac34$, is not. In the second example, rate $1$ in the three edge classes and rate $\frac12$ in the other four violate the inequality of item 4, although the phase flips of the model reproduce these rates with weights $\frac14$ on two-bit masks and $\frac12$ on the mask $111$.

Items 1, 2 and 3 describe the same interval in the special case where they overlap. Is this so for every rate vector and every number of bits? Is the phase-gate form an assumption, or does it follow from the absence of memory? And which measured numbers exclude every memoryless device, and which exclude only independent edges?

Two notes in this repository treat neighbouring cases with three bits. [Chair transposition and coherence](../chair-transpose.md) shows that a *time-independent* evolution that fixes the basis states and respects all translations $i\mapsto i\oplus g$ consists of phase gates. [Cube-edge noise and the three-site flip](../cube-edge-noise.md) computes the class means of independent edge jumps and shows that those of independent real diagonal jumps have nonnegative weights $w_m$. Here the evolution may depend on time and need not respect any symmetry.

## 2. Definitions and results

**Channels.** $M_N$ is the space of complex $N\times N$ matrices, $E_{ab}$ are the matrix units, $J$ is the matrix with all entries $1$, and $\dagger$ denotes the conjugate transpose. A *channel* is a completely positive trace-preserving linear map $M_N\to M_N$. For a matrix $C$ let $S_C(\rho)=C\circ\rho$ be the entrywise product, and for a unitary $U$ let $\mathrm{Ad}_U(\rho)=U\rho U^\dagger$. We measure distances between maps with the diamond norm $\lVert\cdot\rVert$, for which channels have norm $1$ and $\lVert AB\rVert\le\lVert A\rVert\thinspace \lVert B\rVert$. All norms on this finite-dimensional space are equivalent, so the notions below do not depend on this choice.

**Memoryless.** A channel $\Phi$ is *memoryless-reachable*, or has a time-dependent Markovian history, if there are channels $T_s$, $0\le s\le1$, depending continuously on $s$, with $T_0=\mathrm{id}$, $T_1=\Phi$, such that for all $s\le u$ some channel $V_{u,s}$ satisfies $T_u=V_{u,s}T_s$. This is the definition of the book. Nothing is assumed about how $V_{u,s}$ depends on $s$ and $u$.

**Small steps.** $\Phi$ is *chain reachable* if for every $\varepsilon>0$ there are channels $V_1,\dots,V_K$ such that $T_0=\mathrm{id}$, $T_k=V_kT_{k-1}$ satisfy $T_K=\Phi$ and $\lVert T_k-T_{k-1}\rVert\le\varepsilon$ for all $k$. A memoryless-reachable channel has this property, because $s\mapsto T_s$ is uniformly continuous. So does a channel that is, for every $\varepsilon>0$, a finite product of channels at distance at most $\varepsilon$ from the identity, because then $\lVert T_k-T_{k-1}\rVert\le\lVert V_k-\mathrm{id}\rVert$. Wolf and Cirac call the limits of such products *infinitesimal divisible*. By Lemma A below these limits are chain reachable as well.

**Definiteness on zero-sum vectors.** A Hermitian matrix $L$ is *conditionally positive* if $v^\dagger Lv\ge0$ for all $v\in\mathbb C^N$ with $\sum_av_a=0$. A Hermitian matrix $D$ is *of negative type* if $-D$ is conditionally positive. For a real symmetric matrix it suffices to test real $v$, because $v=x+\mathrm iy$ gives $v^\dagger Dv=x^TDx+y^TDy$.

**Walsh weights.** Let $N=2^n$ and label the rows by $\mathbb F_2^n$. Put $\chi_m(s)=(-1)^{m\cdot s}$ and $Z^m=\mathrm{diag}(\chi_m(i))_i$. For $r\colon\mathbb F_2^n\to\mathbb R$ with $r(0)=0$ let

$$
w_m=-2^{1-n}\sum_s\chi_m(s)\thinspace r(s)\quad(m\ne0),\qquad C_t(i,j)=e^{-t\thinspace r(i\oplus j)},\qquad \Phi_t=S_{C_t},\qquad \mathcal L_r(\rho)=-\bigl(r(i\oplus j)\bigr)_{ij}\circ\rho .
$$

So $\Phi_t=e^{t\mathcal L_r}$. The rates $r(s)$ may be negative. The *Walsh cone* is the set of all $r$ with $w_m\ge0$ for every $m\ne0$. A generator has *GKSL form*, named after Gorini, Kossakowski, Sudarshan and Lindblad, if it is $\rho\mapsto-\mathrm i[H,\rho]+\sum_k(L_k\rho L_k^\dagger-\frac12L_k^\dagger L_k\rho-\frac12\rho L_k^\dagger L_k)$ with $H$ Hermitian.

**Theorem 1.** Let $n\ge1$. For every $r$ with $r(0)=0$,

$$
r(s)=\sum_{m\cdot s=1}w_m,\qquad \mathcal L_r(\rho)=\sum_{m\ne0}\frac{w_m}2\bigl(Z^m\rho Z^m-\rho\bigr),
$$

and the coefficients are unique in both formulas. The following are equivalent.

- (i) $w_m\ge0$ for every $m\ne0$.
- (ii) $\Phi_t$ is a channel for every $t\ge0$.
- (iii) $\Phi_{t_j}$ is a channel along some sequence of times $t_j>0$ with $t_j\to0$.
- (iv) $\Phi_t$ is memoryless-reachable for some $t>0$.
- (iv′) $\Phi_t$ is memoryless-reachable for every $t>0$.
- (iv″) $\Phi_t$ is chain reachable for some $t>0$.
- (v) The matrix $d(i,j)=r(i\oplus j)$ is of negative type. Equivalently, $d$ is a nonnegative combination of the cuts $[m\cdot i\ne m\cdot j]$. Equivalently, $d(i,j)=\lVert y_i-y_j\rVert_1$ for points $y_i$ of some $\mathbb R^k$. Equivalently, $d\ge0$ and $\sqrt{d(i,j)}=\lVert x_i-x_j\rVert_2$ for points $x_i$ of some $\mathbb R^k$. In both cases different indices may have the same point.
- (vi) $\mathcal L_r$ has GKSL form.

In this case the operators $\sqrt{w_m/2}\thinspace Z^m$ are jump operators for $\mathcal L_r$, and $\mathcal L_r$ is the only generator of the family $(\Phi_t)_{t\ge0}$.

For $n=1$ condition (i) says $r(1)\ge0$. For $n=2$ it says that each of the three rates is at most the sum of the other two. For $n=3$ it is the interval of item 1. For $r_1=\dots=r_6=1$ the numbers $4w_m$ are $r_7$ and $2-r_7$, so Theorem 1 contains item 2, the statement about memoryless evolutions in item 3 and its converse.

**Theorem 2.** Let $\Phi=S_C$ be a channel on $M_N$ with $C_{ab}\ne0$ for all $a,b$. The following are equivalent.

- (a) $\Phi$ is memoryless-reachable.
- (b) $\Phi$ is chain reachable.
- (c) $\Phi$ is a limit of memoryless-reachable channels, which need not be entrywise multipliers.
- (d) There is a conditionally positive Hermitian matrix $L$ with zero diagonal and $e^{L_{ab}}=C_{ab}$ for all $a,b$.

Then $T_s=S_{(e^{sL_{ab}})}$, $s\ge0$, is a semigroup of channels with $T_1=\Phi$. In particular the matrix $-\log\lvert C_{ab}\rvert$ is of negative type. If all $C_{ab}>0$, the conditions hold exactly when the matrix $(C_{ab}^{\thinspace s})$ is positive semidefinite for every $s\ge0$, that is, when $C$ is *infinitely divisible*.

So for multipliers without zeros nothing is gained by varying the Hamiltonian, the jumps or the rates in time, or by leaving the class of entrywise multipliers on the way. If any memoryless history exists, then so does one with constant diagonal jumps and a constant diagonal Hamiltonian.

**Corollary 3.** Let $N=3$ and let $S_C$ be a channel with no zero entry. Put $\Lambda_{ab}=-\log\lvert C_{ab}\rvert\ge0$ and let $\sigma\in(-\pi,\pi]$ be the argument of $C_{01}C_{12}C_{20}$. Then $S_C$ is memoryless-reachable if and only if $\sqrt{\Lambda_{01}},\sqrt{\Lambda_{12}},\sqrt{\Lambda_{02}}$ are the sides of a triangle, possibly degenerate, whose area $A$ satisfies $\lvert\sigma\rvert\le4A$.

Here $\sigma$ is the phase that no choice of basis phases can remove. Two examples show both parts of the condition.

- Let $C_{01}=C_{12}=\frac12$ and $C_{02}=\frac1{32}$. This is a channel. The sides are proportional to $1,1,\sqrt5$, which is not a triangle, so there is no memoryless history.
- Let all off-diagonal entries be $-x$ with $x>0$. The eigenvalues of $C$ are $1+x$ and $1-2x$, so this is a channel exactly for $x\le\frac12$. The triangle is equilateral, $4A=-\sqrt3\log x$ and $\sigma=\pi$. So a memoryless history exists exactly for $x\le e^{-\pi/\sqrt3}=0.16303\ldots$. In between, the moduli alone give no obstruction, but the signs do.

**Theorem 4 (class means).** Let $N=2^n$ and $\tau>0$. Let $S_C$ be a chain reachable channel with no zero entry, not assumed to respect any symmetry. Then the class means

$$
\bar r(s)=-\frac1{\tau N}\sum_a\log\lvert C_{a,a\oplus s}\rvert
$$

lie in the Walsh cone. For fixed $\tau$ every vector of the cone occurs.

So class means outside the cone exclude every memoryless device that leaves the populations alone, and class means inside the cone can always come from such a device.

**Proposition 5 (edge readout).** Let $n\ge2$, let $e_i$ be the unit vectors, and let $r(e_i)=a_i$ and $r(s)=R$ for all $s$ with at least two ones.

(a) $\sum_i\lvert R-a_i\rvert\le R$ holds if and only if $r$ lies in the Walsh cone and $(n+1)R\ge\sum_ia_i$.

(b) Consider independent jumps with real diagonal operators, each supported on one edge $\lbrace x,x\oplus e_i\rbrace$ of the cube. Let a jump with diagonal entries $u_a$ add $(u_a-u_b)^2$ to the decay rate of the entry $ab$, which means that its jump operator in the GKSL form is $\sqrt2\thinspace \mathrm{diag}(u)$. The vectors of class means that such jumps produce are exactly the vectors above with $\sum_i\lvert R-a_i\rvert\le R$.

Hence a readout of the form of Proposition 5 can fail item 4 in two ways. Outside the cone, no memoryless device can produce it. Inside the cone with $(n+1)R<\sum_ia_i$, a memoryless device can produce it, but independent edges cannot. The example of section 1 with $a_i=1$ and $R=\frac12$ is of the second kind, since $4R=2<3$.

**Proposition 6 (single snapshots).** $\Phi_t$ is a channel if and only if $\lambda_m(t)=\sum_s\chi_m(s)e^{-t\thinspace r(s)}\ge0$ for all $m$.

(a) For $n=1$ and every $t>0$ this is the condition $w_1\ge0$.

(b) Let $n\ge2$, $s_0\ne0$ and $\rho>2$. Give the class $s_0$ the rate $\rho$ and all other nonzero classes the rate $1$. The function $1-2q+q^\rho$ has exactly one zero $q_\rho$ in $(0,1)$. It lies in $(\frac12,1)$, and $q_3=\frac{\sqrt5-1}2$. For $t>0$ the map $\Phi_t$ is a channel if and only if $e^{-t}\le q_\rho$. But $w_m=2^{1-n}(2-\rho)<0$ for the $2^{n-1}-1$ masks $m\ne0$ with $m\cdot s_0=0$, so no $\Phi_t$ with $t>0$ is memoryless-reachable. For the other masks $w_m=2^{1-n}\rho$.

(c) If $r(s)>0$ for all $s\ne0$, then $\Phi_t$ is a channel for all $t>\log(N-1)/\min_{s\ne0}r(s)$.

(d) The set of times at which $\Phi_t$ is a channel need not be an interval. Let $n=3$ and $(r_1,\dots,r_7)=(5,5,5,2,2,2,12)$, where the index is read in binary, so that rate $5$ belongs to $001,010,011$, rate $2$ to $100,101,110$ and rate $12$ to $111$. Then $\Phi_t$ is a channel for $e^{-t}=\frac12$ and $e^{-t}=\frac{83}{100}$, but not for $e^{-t}=\frac{77}{100}$ and $e^{-t}=\frac{19}{20}$.

**Proposition 7 (what is and is not determined).** Let $w\ge0$ and $t>0$.

(a) If $k$ is a nonconstant vector of integers, then $\mathcal L_r-\mathrm i[\frac{2\pi}t\mathrm{diag}(k),\cdot\thinspace ]$ has GKSL form, differs from $\mathcal L_r$ and gives the same map $\Phi_t$ at time $t$.

(b) If $r(s\oplus g)=r(s)$ for all $s$ and some $g\ne0$, then $\mathcal L_r-\mathrm i[\frac\pi tX^g,\cdot\thinspace ]$ with $X^ge_i=e_{i\oplus g}$ has the same properties and commutes with all $\mathrm{Ad}_{X^h}$.

(c) For $N\ge2$ the memoryless history of $\Phi_t$ is never unique.

So one snapshot at a known time determines the weights $w_m$, but not the dynamics. The phase gates describe the total effect of every memoryless history. They need not be what happened at each moment.

**Finite abelian groups.** Let $G$ be a finite abelian group of order $N$, written additively, with character group $\widehat G$. Let $\psi\colon G\to\mathbb C$ satisfy $\psi(0)=0$ and $\psi(-s)=\overline{\psi(s)}$. Put

$$
\mu_\chi=-\frac1N\sum_s\psi(s)\overline{\chi(s)},\qquad C_t(i,j)=e^{-t\psi(i-j)},\qquad \Phi_t=S_{C_t},\qquad Z_\chi=\mathrm{diag}(\chi(i))_i .
$$

**Theorem 8.** Let $\psi$ be real-valued. These conditions are equivalent: $\mu_\chi\ge0$ for all $\chi\ne1$; the conditions (ii), (iii), (iv), (iv′), (iv″) of Theorem 1 for this $\Phi_t$; the matrix $\psi(i-j)$ is of negative type; $\psi\ge0$ and $\sqrt{\psi(i-j)}$ is a Euclidean distance; the generator $\rho\mapsto-(\psi(i-j))\circ\rho$, which always equals $\sum_{\chi\ne1}\mu_\chi(Z_\chi\rho Z_\chi^\dagger-\rho)$, has GKSL form.

For $G=\mathbb F_2^n$ this is Theorem 1 with $w_m=2\mu_{\chi_m}$, except for the $\ell_1$ and cut conditions in (v). These do not carry over.

**Proposition 9.** The function $\psi(i-j)$ is an $\ell_1$ distance of points in some $\mathbb R^k$ for every real $\psi$ with all $\mu_\chi\ge0$ if and only if the exponent of $G$, the largest order of an element, is $1$, $2$, $3$ or $4$.

**Proposition 10.** Let $\psi$ be real-valued. If $\lvert G\rvert\le3$, then for each single $t>0$ the map $\Phi_t$ is a channel if and only if $\mu_\chi\ge0$ for all $\chi\ne1$. If $\lvert G\rvert\ge4$, there is a real $\psi$, positive outside $0$, with some $\mu_\chi<0$ and $\Phi_t$ a channel for all large $t$.

**Proposition 11 (complex rates).** Let $\psi$ be complex-valued.

(a) These are equivalent: $\mu_\chi\ge0$ for all $\chi\ne1$; (ii); (iii); (iv′); $\Phi_{t_j}$ is memoryless-reachable along some $t_j>0$ with $t_j\to0$; the generator has GKSL form.

(b) One snapshot is not enough. For $G=\mathbb Z_3$, $\psi(1)=1+\frac{2\pi}3\mathrm i$, $\psi(2)=\overline{\psi(1)}$ and $t=1$ the map $\Phi_1$ is memoryless-reachable, but for the character $\chi(x)=e^{2\pi\mathrm ix/3}$ we have $\mu_\chi=\frac13\bigl(1-\frac{2\pi}{\sqrt3}\bigr)=-0.8758\ldots$.

## 3. Tools

We use the following standard facts: Choi's theorem (a map is completely positive if and only if $\sum_{a,b}E_{ab}\otimes\Phi(E_{ab})$ is positive semidefinite), the Kraus form of a channel, that positive trace-preserving maps do not increase the trace norm $\lVert\cdot\rVert_1$ of Hermitian matrices, that a generator of GKSL form generates channels for $t\ge0$, and Schur's theorem that $A\circ B$ is positive semidefinite if $A$ and $B$ are. We write $A\succeq0$ for positive semidefinite. If $A\succeq0$ has unit diagonal, then $\lvert A_{ab}\rvert\le1$, by its $2\times2$ minors, and $\overline A=A^T\succeq0$.

**Lemma A.** For each $\varepsilon>0$ the set of channels with a chain $T_0=\mathrm{id}$, $T_k=V_kT_{k-1}$, $T_K=\Phi$, $\lVert T_k-T_{k-1}\rVert\le\varepsilon$ is closed. Hence the set of chain reachable channels is closed.

*Proof.* The set of channels is compact. Cover it by $M$ sets of diameter at most $\varepsilon$. Take a chain for $\Phi$ of least length $K$. Suppose $T_k$ and $T_l$ with $l\ge k+2$ lie in the same set of the cover. Then the single channel $V_l\cdots V_{k+1}$ leads from $T_k$ to $T_l$ in one step of size at most $\varepsilon$, and the chain would become shorter. So each set contains at most two members of the chain, and $K+1\le2M$. This bound does not depend on $\Phi$.

Let $\Phi_j\to\Phi$, where each $\Phi_j$ has a chain. Add identity steps so that all chains have length $2M$. By compactness we may pass to a subsequence along which each of the $2M$ step channels converges. The limits form a chain for $\Phi$, and its steps have size at most $\varepsilon$. The second statement follows because an intersection of closed sets is closed. ∎

**Lemma B.** $S_C$ is a channel if and only if $C\succeq0$ and $C_{aa}=1$ for all $a$. A channel $\Psi$ with $\Psi(E_{aa})=E_{aa}$ for all $a$ is equal to some $S_M$.

*Proof.* The Choi matrix of $S_C$ is $\sum_{a,b}C_{ab}\thinspace E_{ab}\otimes E_{ab}$. It acts as $C$ on the span of the vectors $e_a\otimes e_a$ and as $0$ on the span of the other $e_a\otimes e_b$. So complete positivity means $C\succeq0$, and preserving the trace of every $E_{aa}$ means $C_{aa}=1$. For the second statement write $\Psi(\rho)=\sum_jK_j\rho K_j^\dagger$. Then $\sum_j(K_je_a)(K_je_a)^\dagger=E_{aa}$. For $x\perp e_a$ this gives $\sum_j\lvert x^\dagger K_je_a\rvert^2=0$. So every $K_je_a$ is a multiple of $e_a$, each $K_j=\mathrm{diag}(u_j)$ is diagonal, and $\Psi=S_M$ with $M=\sum_ju_ju_j^\dagger$. ∎

**Lemma C (Schoenberg).** Let $L$ be conditionally positive with zero diagonal. Then the matrix $(e^{sL_{ab}})$ is positive semidefinite for every $s\ge0$. Conversely, if $L$ is real symmetric with zero diagonal and $(e^{s_jL_{ab}})\succeq0$ along some $s_j>0$ with $s_j\to0$, then $L$ is conditionally positive.

*Proof.* Let $0$ be one of the indices and $K_{ab}=L_{ab}-L_{a0}-L_{0b}$. For $x\in\mathbb C^N$ put $v=x-(\sum_cx_c)e_0$, a zero-sum vector. Since $L_{00}=0$, expanding gives $x^\dagger Kx=v^\dagger Lv\ge0$, so $K\succeq0$. Now $e^{sL_{ab}}=e^{sL_{a0}}\thinspace e^{sK_{ab}}\thinspace \overline{e^{sL_{b0}}}$. The matrix $(e^{sK_{ab}})=\sum_j\frac{s^j}{j!}(K_{ab}^{\thinspace j})$ is a convergent sum of positive semidefinite matrices by Schur's theorem, and multiplying it by a diagonal matrix on the left and its adjoint on the right keeps it positive semidefinite. For the converse let $v$ be real with zero sum. Then $0\le\sum v_av_b(e^{s_jL_{ab}}-1)=s_j\sum v_av_bL_{ab}+O(s_j^2)$. Divide by $s_j$. ∎

## 4. Memoryless chains and the proof of Theorem 2

**Lemma D.** Let $T_0=\mathrm{id}$ and $T_k=V_kT_{k-1}$, $1\le k\le K$, be channels, and let $T_K=\Phi$ satisfy $\Phi(E_{aa})=E_{aa}$ for all $a$.

(a) Each $T_k(E_{aa})$ is a projection $\psi_a(k)\psi_a(k)^\dagger$ of rank one, and for each $k$ the unit vectors $\psi_a(k)$ form an orthonormal basis.

(b) For every choice of phases of these vectors the matrix $M(k)_{ab}=\psi_a(k)^\dagger\thinspace T_k(E_{ab})\thinspace \psi_b(k)$ is positive semidefinite with unit diagonal, and $M(k)=A^{(k)}\circ M(k-1)$ for some $A^{(k)}\succeq0$ with unit diagonal. Moreover $\lvert M(0)_{ab}\rvert=1$. If $\Phi=S_C$ and $\psi_a(K)=d_ae_a$, then $M(K)_{ab}=\overline{d_a}d_bC_{ab}$.

(c) $\lvert M(k)_{ab}\rvert^2=G_{ab}(T_k)$ with $G_{ab}(T)=\mathrm{tr}\bigl(T(E_{aa})T(E_{ab})T(E_{bb})T(E_{ba})\bigr)$. For fixed $a,b$ this number does not increase with $k$. It starts at $1$ and ends at $\lvert C_{ab}\rvert^2$.

*Proof.* First let $\sigma,\tau$ be density matrices with $\lVert\sigma-\tau\rVert_1=2$. We claim $\sigma\tau=0$. Write $\sigma-\tau=X_+-X_-$ with $X_\pm\succeq0$ and $X_+X_-=0$. The traces of $X_+$ and $X_-$ are equal and add up to $2$. Let $Q$ be the projection onto the range of $X_+$. Then $1=\mathrm{tr}\thinspace Q(\sigma-\tau)\le\mathrm{tr}\thinspace Q\sigma\le1$. So $\mathrm{tr}\thinspace Q\tau=0$ and $\mathrm{tr}(1-Q)\sigma=0$, hence $Q\tau=0$ and $\sigma=\sigma Q$, and $\sigma\tau=\sigma Q\tau=0$.

(a) Let $a\ne b$. The map $\Phi$ is $T_k$ followed by a channel, so

$$
2=\lVert\Phi(E_{aa}-E_{bb})\rVert_1\le\lVert T_k(E_{aa})-T_k(E_{bb})\rVert_1\le2 .
$$

By the claim the $N$ density matrices $T_k(E_{aa})$ have pairwise orthogonal ranges. In $\mathbb C^N$ this leaves one dimension for each.

(b) Let $W_k$ be the unitary with $W_ke_a=\psi_a(k)$. The channel $\mathrm{Ad}_{W_k^\dagger}T_k$ fixes every $E_{aa}$. By Lemma B it is entrywise multiplication by a positive semidefinite matrix with unit diagonal, and its entry at $ab$ is $e_a^\dagger W_k^\dagger T_k(E_{ab})W_ke_b=M(k)_{ab}$. The channel $\mathrm{Ad}_{W_k^\dagger}V_k\mathrm{Ad}_{W_{k-1}}$ fixes every $E_{aa}$ too, so it equals $S_{A^{(k)}}$. Composing it with $\mathrm{Ad}_{W_{k-1}^\dagger}T_{k-1}$ gives $M(k)=A^{(k)}\circ M(k-1)$. At $k=0$ and $k=K$ the vector $\psi_a(k)$ is a multiple of $e_a$, which gives the last two statements.

(c) $\mathrm{tr}(\psi_a\psi_a^\dagger X\psi_b\psi_b^\dagger X^\dagger)=\lvert\psi_a^\dagger X\psi_b\rvert^2$ with $X=T_k(E_{ab})$. The moduli do not increase because $\lvert A^{(k)}_{ab}\rvert\le1$. ∎

**Lemma E.** Let $S_C$ be a chain reachable channel without zero entries. Then $\Lambda_{ab}=-\log\lvert C_{ab}\rvert$ is of negative type.

*Proof.* This is the argument of Appendix J.1.1 of the book, with an arbitrary zero-sum vector and without a continuous choice of frame. Let $c=\min\lvert C_{ab}\rvert^2>0$ and $0<\eta<\frac c2$. The function $G_{ab}$ is continuous on the compact set of channels. So there is $\varepsilon>0$ such that $\lVert T-T'\rVert\le\varepsilon$ implies $\lvert G_{ab}(T)-G_{ab}(T')\rvert\le\eta$ for all $a,b$. Take a chain with steps of size at most $\varepsilon$ and use Lemma D. Put

$$
\Delta^k_{ab}=\log G_{ab}(T_{k-1})-\log G_{ab}(T_k)=-\log\lvert A^{(k)}_{ab}\rvert^2 .
$$

Then $0\le\Delta^k_{ab}\le\delta$ with $\delta=-\log(1-\frac\eta c)$, and $\sum_k\Delta^k_{ab}=2\Lambda_{ab}$. The matrix with entries $e^{-\Delta^k_{ab}}=\lvert A^{(k)}_{ab}\rvert^2$ is $A^{(k)}\circ\overline{A^{(k)}}\succeq0$. Let $v$ be real with zero sum. Since $\lvert e^{-x}-1+x\rvert\le\frac{x^2}2$ for $x\ge0$,

$$
0\le\sum_{a,b}v_av_b\bigl(e^{-\Delta^k_{ab}}-1\bigr)\le-\sum_{a,b}v_av_b\Delta^k_{ab}+\frac12\sum_{a,b}\lvert v_av_b\rvert(\Delta^k_{ab})^2 .
$$

Sum over $k$ and use $\sum_k(\Delta^k_{ab})^2\le2\delta\Lambda_{ab}$. This gives $2\sum v_av_b\Lambda_{ab}\le\delta\sum\lvert v_av_b\rvert\Lambda_{ab}$. For $\eta\to0$ also $\delta\to0$. ∎

*Proof of Theorem 2.* (d)⇒(a): By Lemma C the matrices $(e^{sL_{ab}})$, $s\ge0$, are positive semidefinite with unit diagonal. So the maps $T_s$ are channels, they satisfy $T_uT_s=T_{u+s}$, and $V_{u,s}=T_{u-s}$ shows (a). The generator of this semigroup is $\rho\mapsto L\circ\rho$. With an index $0$ and the matrix $K\succeq0$ from the proof of Lemma C write $K=\sum_ku_ku_k^\dagger$. Then $L_{ab}=K_{ab}+L_{a0}+L_{0b}$ and $\mathrm{Re}\thinspace L_{a0}=-\frac12K_{aa}$. So the generator has GKSL form with the constant jump operators $\mathrm{diag}(u_k)$ and the constant Hamiltonian $-\mathrm{diag}(\mathrm{Im}\thinspace L_{a0})_a$, as claimed after the theorem. (a)⇒(c) is trivial. (c)⇒(b): memoryless-reachable channels are chain reachable, and Lemma A applies.

(b)⇒(d): For $N=1$ take $L=0$. Let $N\ge2$, let $0$ be one of the indices, $c=\min\lvert C_{ab}\rvert^2$ and $\lambda=\max\Lambda_{ab}$.

*Step 1, removing the frame and the phases.* Let $\mathcal K$ be the set of channels $T$ such that every $T(E_{aa})$ is a projection of rank one and $G_{0a}(T)\ge c$ for all $a$. It is compact. On $\mathcal K$ put

$$
F_{ab}(T)=\frac{\mathrm{tr}\bigl(T(E_{00})T(E_{0a})T(E_{aa})T(E_{ab})T(E_{bb})T(E_{b0})\bigr)}{\sqrt{G_{0a}(T)\thinspace G_{0b}(T)}} .
$$

$F_{ab}$ is uniformly continuous on $\mathcal K$. Let $T\in\mathcal K$ with $T(E_{aa})=\psi_a\psi_a^\dagger$, and let $M_{ab}=\psi_a^\dagger T(E_{ab})\psi_b$. Choose the phases of the $\psi_a$ with $a\ne0$ so that $M_{0a}>0$. This is possible because $\lvert M_{0a}\rvert^2=G_{0a}(T)>0$. Then $M_{0a}=\sqrt{G_{0a}(T)}$ and $M_{b0}=\overline{M_{0b}}=\sqrt{G_{0b}(T)}$. The numerator of $F_{ab}(T)$ is $M_{0a}M_{ab}M_{b0}$. So $M=F(T)$ for this choice of phases.

*Step 2, a chain.* Let $0<\eta\le\frac14\sqrt c$. Choose $\varepsilon$ such that $\lvert F_{ab}(T)-F_{ab}(T')\rvert\le\eta$ for all $T,T'\in\mathcal K$ with $\lVert T-T'\rVert\le\varepsilon$, and take a chain with steps of size at most $\varepsilon$. All $T_k$ lie in $\mathcal K$ by Lemma D. Choose the phases as in step 1 for every $k$. Then $M(k)=F(T_k)$, $M(0)=J$ and $M(k)=A^{(k)}\circ M(k-1)$. Since $\lvert M(k-1)_{ab}\rvert\ge\lvert C_{ab}\rvert\ge\sqrt c$, we get $\lvert A^{(k)}_{ab}-1\rvert\le\eta/\sqrt c\le\frac14$. Let $\Delta^k_{ab}$ be the principal logarithm of $A^{(k)}_{ab}$. From $\lvert\log(1+z)\rvert\le\frac43\lvert z\rvert$ for $\lvert z\rvert\le\frac14$ we obtain

$$
\lvert\Delta^k_{ab}\rvert\le\delta,\qquad \delta=\frac{4\eta}{3\sqrt c}\le\frac13 .
$$

The matrix $\Delta^k$ is Hermitian with zero diagonal. Its entries $\Delta^k_{0a}$ are real, because $A^{(k)}_{0a}=M(k)_{0a}/M(k-1)_{0a}>0$. The numbers $\rho^k_{ab}=-\mathrm{Re}\thinspace \Delta^k_{ab}$ lie in $[0,\delta]$ and $\sum_k\rho^k_{ab}=\Lambda_{ab}$.

*Step 3, the phases have small quadratic variation.* Let $a,b\ne0$ be different, $x=A^{(k)}_{0a}$, $z=A^{(k)}_{0b}$ and $A^{(k)}_{ab}=ye^{\mathrm i\varphi}$. The numbers $x,y,z$ lie in $[\frac34,1]$ and $\lvert\varphi\rvert\le\frac13$. The $3\times3$ minor of $A^{(k)}$ on the indices $0,a,b$ is $1-x^2-y^2-z^2+2xyz\cos\varphi\ge0$. With $\alpha=1-x$, $\beta=1-y$, $\gamma=1-z$ this gives

$$
2xyz(1-\cos\varphi)\le1+2xyz-x^2-y^2-z^2=2(\alpha\beta+\beta\gamma+\gamma\alpha)-(\alpha^2+\beta^2+\gamma^2)-2\alpha\beta\gamma\le\tfrac13(\alpha+\beta+\gamma)^2 .
$$

The last step uses $\alpha\beta+\beta\gamma+\gamma\alpha\le\alpha^2+\beta^2+\gamma^2$. Since $xyz\ge\frac{27}{64}$, $1-\cos\varphi\ge\frac{2\varphi^2}{\pi^2}$ and $\alpha\le-\log x=\rho^k_{0a}$, and likewise for $\beta$ and $\gamma$, we get $\varphi^2\le2(\rho^k_{0a}+\rho^k_{ab}+\rho^k_{0b})^2$. For pairs that contain $0$ the phase is $0$. So for all $a,b$

$$
\sum_k\lvert\Delta^k_{ab}\rvert^2\le\delta\lambda+2\cdot3\delta\cdot3\lambda=19\thinspace \delta\lambda\le\kappa\eta,\qquad \kappa=\frac{26\lambda}{\sqrt c} .
$$

*Step 4, summation.* Let $\ell=\sum_k\Delta^k$. This matrix is Hermitian with zero diagonal and $e^{\ell_{ab}}=F_{ab}(\Phi)$. Let $v\in\mathbb C^N$ have zero sum. Then $v^\dagger(A^{(k)}-J)v=v^\dagger A^{(k)}v\ge0$. Since $\lvert e^z-1-z\rvert\le\lvert z\rvert^2$ for $\lvert z\rvert\le1$, replacing $A^{(k)}_{ab}-1$ by $\Delta^k_{ab}$ costs at most $\lvert\Delta^k_{ab}\rvert^2$ in each entry. Summing over $k$ gives

$$
v^\dagger\ell v\ge-\kappa\eta\Bigl(\sum_a\lvert v_a\rvert\Bigr)^2\ge-\kappa N\eta\thinspace \lVert v\rVert^2 .
$$

*Step 5, only finitely many logarithms.* The matrix $\ell$ depends on $\eta$. Two Hermitian matrices with zero diagonal and the same entrywise exponential differ by $2\pi\mathrm iY$, where $Y$ is an antisymmetric matrix of integers. Let $P=1-\frac1NJ$ be the projection onto the zero-sum vectors. Then $P\ell P=S+\mathrm iB$, where $S=-P\Lambda P$ is fixed, and $B$ is real antisymmetric and lies in a fixed coset of a subgroup of $2\pi N^{-2}\mathbb Z^{N\times N}$. For real unit vectors $x,y$ in the range of $P$ step 4 with $v=x\pm\mathrm iy$ gives

$$
x^TSx+y^TSy\mp2x^TBy\ge-2\kappa N\eta .
$$

So $\lvert x^TBy\rvert\le\lVert S\rVert+\kappa N\eta$ for all these $x,y$, a bound that stays finite as $\eta\to0$. Hence only finitely many matrices $B$ occur. Along a sequence $\eta_j\to0$ one of them, $B^\ast$, occurs infinitely often, and $S+\mathrm iB^\ast\succeq-\kappa N\eta_jP$ for infinitely many $j$. So $S+\mathrm iB^\ast\succeq0$. A logarithm $\ell^\ast$ of $F(\Phi)$ with $P\ell^\ast P=S+\mathrm iB^\ast$ is conditionally positive.

*Step 6, restoring the phases.* By Lemma D, $F_{ab}(\Phi)=\overline{d_a}d_bC_{ab}$ with $d_a=e^{\mathrm i\theta_a}$. Put $L_{ab}=\ell^\ast_{ab}+\mathrm i(\theta_a-\theta_b)$. This matrix is Hermitian with zero diagonal and $e^{L_{ab}}=C_{ab}$. For zero-sum $v$ we have $\sum_{a,b}\overline{v_a}v_b(\theta_a-\theta_b)=0$, so $v^\dagger Lv=v^\dagger\ell^\ast v\ge0$. This proves (d).

*The last two statements.* For real zero-sum $v$ the imaginary part of $L$, which is antisymmetric, contributes nothing to $v^TLv$. So $\log\lvert C_{ab}\rvert$ is conditionally positive. If $C_{ab}>0$ for all $a,b$, this shows that (d) holds exactly when it holds with the real matrix $L=\log C$. By Lemma C this is the case exactly when $(C_{ab}^{\thinspace s})\succeq0$ for all $s\ge0$. ∎

*Proof of Corollary 3.* Let $L$ be Hermitian with zero diagonal and $e^{L_{ab}}=C_{ab}$, so $L_{ab}=-\Lambda_{ab}+\mathrm i\theta_{ab}$. For $v_0=-v_1-v_2$ we get $v^\dagger Lv=\sum_{a,b\in\lbrace1,2\rbrace}\overline{v_a}v_bQ_{ab}$ with $Q_{ab}=L_{ab}-L_{a0}-L_{0b}$, that is,

$$
Q_{11}=2\Lambda_{01},\qquad Q_{22}=2\Lambda_{02},\qquad Q_{12}=\Lambda_{01}+\Lambda_{02}-\Lambda_{12}+\mathrm i(\theta_{01}+\theta_{12}+\theta_{20}) .
$$

The sum of the three phases runs through all of $\sigma+2\pi\mathbb Z$ when $L$ runs through the possible logarithms, and its least modulus is $\lvert\sigma\rvert$. The diagonal entries of $Q$ are nonnegative. So by Theorem 2 a memoryless history exists if and only if

$$
4\Lambda_{01}\Lambda_{02}-(\Lambda_{01}+\Lambda_{02}-\Lambda_{12})^2\ge\sigma^2 .
$$

With $a=\sqrt{\Lambda_{01}}$, $b=\sqrt{\Lambda_{02}}$, $c=\sqrt{\Lambda_{12}}$ the left side is $(a+b+c)(a+b-c)(b+c-a)(c+a-b)$. If $a,b,c$ are the sides of a triangle, this is $16A^2$ by Heron's formula. If they are not, exactly one factor is negative and no other factor is zero, because the sum of two of the last three factors is $2a$, $2b$ or $2c$. Then the left side is negative. ∎

## 5. Walsh analysis and the proof of Theorem 1

**Lemma F.** Let $r(0)=0$. Then $r(s)=\sum_{m\cdot s=1}w_m$, and $w$ is the only vector with this property. For $v\in\mathbb C^N$ with zero sum and $\hat v(m)=\sum_av_a\chi_m(a)$,

$$
\sum_{a,b}\overline{v_a}v_b\thinspace r(a\oplus b)=-\frac12\sum_{m\ne0}w_m\lvert\hat v(m)\rvert^2 .
$$

For $v=\chi_m$, $m\ne0$, the right side is $-\frac12N^2w_m$. Moreover $\mathcal L_r(\rho)=\sum_{m\ne0}\frac{w_m}2(Z^m\rho Z^m-\rho)$, and the maps $\rho\mapsto Z^m\rho Z^m-\rho$, $m\ne0$, are linearly independent.

*Proof.* Use $\sum_m\chi_m(s)=N$ for $s=0$ and $0$ otherwise. The indicator of $m\cdot s=1$ is $\frac12(1-\chi_m(s))$. So

$$
\sum_{m\cdot s=1}w_m=-\frac1N\sum_ur(u)\sum_m(1-\chi_m(s))\chi_m(u)=-\bigl(r(0)-r(s)\bigr)=r(s) .
$$

The functions $1-\chi_m$ with $m\ne0$ are linearly independent because characters are. This gives uniqueness and also the last statement, since $Z^m\rho Z^m-\rho$ multiplies $\rho_{ab}$ by $\chi_m(a\oplus b)-1$. The formula for $\mathcal L_r$ is the formula for $r$. For the quadratic identity insert $r(a\oplus b)=\sum_m\frac{w_m}2(1-\chi_m(a)\chi_m(b))$. The constant terms vanish because $\sum_av_a=0$. ∎

**Lemma G.** The four forms of condition (v) in Theorem 1 and condition (i) are equivalent.

*Proof.* If $w\ge0$, Lemma F gives $d(i,j)=\sum_mw_m[m\cdot i\ne m\cdot j]$, a nonnegative combination of cuts. If $d=\sum_mc_m[m\cdot i\ne m\cdot j]$ with $c_m\ge0$, then the points $y_i=(c_m\thinspace [m\cdot i=1])_m$ represent $d$ as an $\ell_1$ distance, and the points $x_i=(\sqrt{c_m}\thinspace [m\cdot i=1])_m$ represent $\sqrt d$ as a Euclidean distance. An $\ell_1$ distance between finitely many points is a sum over coordinates, and in each coordinate $\lvert y_i-y_j\rvert$ is a nonnegative combination of cuts $\lvert1_S(i)-1_S(j)\rvert$, where $S$ runs through the sets of points above a threshold. Each cut is of negative type, because $\sum v_av_b(1_S(a)-1_S(b))^2=-2(\sum_{a\in S}v_a)^2$ for real zero-sum $v$. If $d(i,j)=\lVert x_i-x_j\rVert_2^2$, then $\sum v_av_bd(a,b)=-2\lVert\sum_av_ax_a\rVert^2\le0$. So all the conditions imply negative type. If $d$ is of negative type, Lemma F with $v=\chi_m$ gives $-\frac12N^2w_m\le0$. ∎

For symmetric functions $d(i,j)$ with $d(i,i)=0$ on a general finite set, being an $\ell_1$ distance is strictly stronger than being of negative type. Proposition 9 gives examples.

*Proof of Theorem 1.* The two formulas and their uniqueness are Lemma F.

(i)⇒(ii): For $x_m=e^{-tw_m}\in(0,1]$ the factor $x_m^{[m\cdot s=1]}$ equals $\frac{1+x_m}2+\frac{1-x_m}2\chi_m(s)$. So $C_t$ is the entrywise product over $m\ne0$ of the matrices $\frac{1+x_m}2J+\frac{1-x_m}2\chi_m\chi_m^T\succeq0$, and Lemma B applies.

(ii)⇒(iii) is trivial.

(iii)⇒(i): The vector $\chi_m$ is an eigenvector of $C_t$ with eigenvalue $\lambda_m(t)=\sum_s\chi_m(s)e^{-t\thinspace r(s)}$. For $m\ne0$ we have $\lambda_m(0)=0$ and $\lambda_m(t)/t\to-\sum_s\chi_m(s)r(s)=2^{n-1}w_m$ as $t\to0$. So $w_m\ge0$.

(i)⇒(iv′): By (ii) the maps $T_s=\Phi_{st}$ and $V_{u,s}=\Phi_{(u-s)t}$ are channels. (iv′)⇒(iv)⇒(iv″) is clear.

(iv″)⇒(v): $C_t$ has positive entries. Lemma E says that $-\log C_t=t\thinspace d$ is of negative type.

(v)⇔(i) is Lemma G.

(i)⇒(vi): Take the jump operators $\sqrt{w_m/2}\thinspace Z^m$ and $H=0$ in Lemma F. (vi)⇒(ii): GKSL generators generate channels.

A family $(e^{t\mathcal L})_{t\ge0}$ determines $\mathcal L$ as its derivative at $0$. ∎

*Relation to the book.* For $n=3$ put $A_m=-\sum_{s=1}^6\chi_m(s)r_s$. Then $4w_m=A_m-\chi_m(7)r_7$. So (i) says $r_7\ge-A_m$ for the four masks with $m\cdot7=1$ and $r_7\le A_m$ for the three others, which is the interval of the book.

## 6. Class means and the edge readout

*Proof of Theorem 4.* By Lemma E the matrix $\Lambda_{ab}=-\log\lvert C_{ab}\rvert$ is of negative type. For $g\in\mathbb F_2^n$ so is the matrix $\Lambda_{a\oplus g,b\oplus g}$, because a translation permutes the zero-sum vectors. Hence the average over $g$ is of negative type. Its entry at $ab$ is $\frac1N\sum_c\Lambda_{c,c\oplus(a\oplus b)}=\tau\thinspace \bar r(a\oplus b)$, and $\bar r(0)=0$. By Lemma G, $\bar r$ lies in the Walsh cone. Conversely, let $r$ lie in the cone. The channel $\Phi_\tau$ of Theorem 1 is memoryless-reachable, and its class means are $\bar r=r$. ∎

The jump operator $\mathrm{diag}(u)$ with complex entries $u_a$, acting for the time $\tau$, gives $\Lambda_{ab}=\frac\tau2\lvert u_a-u_b\rvert^2$. Expanding the square shows that the weights of its class means are $2\lvert\frac1N\sum_a\chi_m(a)u_a\rvert^2$. This proves the theorem directly for constant diagonal jumps. The theorem says that nothing else can happen in general.

*Proof of Proposition 5.* (a) For $m\ne0$ we have $\sum_s\chi_m(s)r(s)=-R+\sum_i(a_i-R)(-1)^{m_i}$, so

$$
w_m=2^{1-n}\Bigl(R+\sum_i(-1)^{m_i}(R-a_i)\Bigr).
$$

The condition $\sum_i\lvert R-a_i\rvert\le R$ says $R+\sum_i\epsilon_i(R-a_i)\ge0$ for all $2^n$ choices of signs $\epsilon_i$. The choices other than $\epsilon=(1,\dots,1)$ are the conditions $w_m\ge0$, $m\ne0$. The remaining one is $(n+1)R\ge\sum_ia_i$.

(b) Consider a jump with values $A,B$ at $x,y=x\oplus e_i$ and $0$ elsewhere. For $s\ne0,e_i$ the four points $x,y,x\oplus s,y\oplus s$ are different. The ordered pairs $(a,a\oplus s)$ with $a$ equal to one of them receive $A^2,B^2,A^2,B^2$, and all other pairs of this class receive $0$. For $s=e_i$ the pairs $(x,y)$ and $(y,x)$ receive $(A-B)^2$ each. Let $P_i$ and $Q_i$ be the sums of $(A+B)^2/N$ and of $(A-B)^2/N$ over the jumps in direction $i$. Since $2(A^2+B^2)=(A+B)^2+(A-B)^2$, averaging over $a$ and summing over the jumps shows that every class with at least two ones has the mean $R=\sum_i(P_i+Q_i)$, and that the class $e_i$ has the mean $a_i=R-P_i+Q_i$. Hence $\sum_i\lvert R-a_i\rvert\le\sum_i(P_i+Q_i)=R$.

Conversely, let $\sum_i\lvert R-a_i\rvert\le R$. Put $P_i=\max(R-a_i,0)$ and $Q_i=\max(a_i-R,0)$ and add half of $R-\sum_i\lvert R-a_i\rvert$ to each of $P_1$ and $Q_1$. In direction $i$ one jump with $A=B$ and $4A^2=NP_i$ and one jump with $A=-B$ and $4A^2=NQ_i$ produce these numbers. ∎

## 7. Single snapshots and uniqueness

*Proof of Proposition 6.* The vectors $\chi_m$ form an orthogonal basis of eigenvectors of $C_t$ with eigenvalues $\lambda_m(t)$. So Lemma B gives the criterion. (a) For $n=1$ the eigenvalues are $1+e^{-tr(1)}$ and $1-e^{-tr(1)}$, and $w_1=r(1)$.

(b) Let $q=e^{-t}$. From $\sum_{s\ne0}\chi_m(s)=-1$ for $m\ne0$ we get $\lambda_m=1-q-\chi_m(s_0)q+\chi_m(s_0)q^\rho$. This is $1-q^\rho>0$ if $m\cdot s_0=1$, and $f(q)=1-2q+q^\rho$ if $m\cdot s_0=0$. In the same way $2^{n-1}w_m=1-(\rho-1)\chi_m(s_0)$ is $\rho$ or $2-\rho$. Also $\lambda_0>0$. There are $2^{n-1}-1\ge1$ masks $m\ne0$ with $m\cdot s_0=0$. The function $f$ is strictly convex on $[0,1]$ with $f(1)=0$, $f'(1)=\rho-2>0$ and $f(\frac12)=2^{-\rho}>0$. So $f$ is negative just below $1$ and has a zero $q_\rho\in(\frac12,1)$. By strict convexity $f$ has no zeros other than $q_\rho$ and $1$, is negative between them and positive on $[0,q_\rho)$. For $\rho=3$ use $f(q)=(1-q)(1-q-q^2)$. The statement about memoryless histories is Theorem 1.

(c) $\lvert\lambda_m(t)-1\rvert\le(N-1)e^{-t\min r}<1$.

(d) This is a computation with fractions. At $q=\frac{77}{100}$ the eigenvalue for $m=100$ is negative. At $q=\frac{19}{20}$ those for $m=011,101,110$ are negative. At the other two values all eight are positive. ∎

In (d) the weights are $\frac14(15,15,-5,3,-5,-5,15)$ for $m=1,\dots,7$. Because of the negative weights $\Phi_t$ is not a channel at the beginning. The interruption later comes from a mask with positive weight. For $0<q<1$ the eigenvalue of the mask $100$ changes its sign at two points $q_1=0.7306\ldots$ and $q_2=0.8146\ldots$ and is negative between them. Those of $011,101,110$ change their sign at one point $q_3=0.8398\ldots$, and the other four never do. So the map is a channel exactly for $q\le q_1$ and for $q_2\le q\le q_3$. The order of the rates matters. With rate $5$ on $001,010,100$ and rate $2$ on $011,101,110$ the map is a channel at $q=\frac{77}{100}$. The book's statement that the map stays valid once it has become valid concerns the one-class rates of (b), where it is correct.

*Proof of Proposition 7.* (a) The map $-\mathrm i[\frac{2\pi}t\mathrm{diag}(k),\cdot\thinspace ]$ multiplies the entry $ab$ by $-\frac{2\pi\mathrm i}t(k_a-k_b)$. It commutes with $\mathcal L_r$, is not zero, and its exponential at time $t$ is the identity.

(b) Shifting the summation variable by $g$ gives $w_m=\chi_m(g)w_m$. So $w_m\ne0$ implies $m\cdot g=0$, and then $Z^m$ commutes with $X^g$. Hence the additional term commutes with $\mathcal L_r$. Since $(X^g)^2=1$, we have $e^{-\mathrm i\pi X^g}=-1$, so the additional term generates the identity at time $t$. All $X^h$ commute with $X^g$. The term is not zero because $X^g$ is not a multiple of the identity.

(c) Let $U_s$, $0\le s\le1$, be a continuous path of unitaries with $U_0=U_1=1$ that is not constant up to phases. Then $T_s=\mathrm{Ad}_{U_s}\Phi_{st}$ is another history, with $V_{u,s}=\mathrm{Ad}_{U_u}\Phi_{(u-s)t}\mathrm{Ad}_{U_s^\dagger}$. It differs from $\Phi_{st}$, because $\Phi_{st}$ is invertible and $\mathrm{Ad}_{U_s}\ne\mathrm{id}$ for some $s$. Whenever $U_s$ is not diagonal, $T_s$ is not an entrywise multiplier. ∎

## 8. Finite abelian groups

**Lemma H.** Let $\psi(0)=0$ and $\psi(-s)=\overline{\psi(s)}$. Then all $\mu_\chi$ are real, $\psi=\sum_{\chi\ne1}\mu_\chi(1-\chi)$ with unique coefficients, and $-(\psi(a-b))_{ab}\circ\rho=\sum_{\chi\ne1}\mu_\chi(Z_\chi\rho Z_\chi^\dagger-\rho)$. The vector $\chi$ is an eigenvector of $C_t$ with the real eigenvalue $\lambda_\chi(t)=\sum_se^{-t\psi(s)}\overline{\chi(s)}$, and $\lambda_\chi(t)/t\to N\mu_\chi$ as $t\to0$ for $\chi\ne1$. For zero-sum $v$ and $\hat v(\chi)=\sum_bv_b\overline{\chi(b)}$,

$$
\sum_{a,b}\overline{v_a}v_b\thinspace \psi(a-b)=-\sum_{\chi\ne1}\mu_\chi\lvert\hat v(\chi)\rvert^2 .
$$

*Proof.* Substituting $-s$ for $s$ shows $\overline{\mu_\chi}=\mu_\chi$ and $\overline{\lambda_\chi}=\lambda_\chi$. Fourier inversion gives $\psi=-\sum_\chi\mu_\chi\chi$, and $\sum_\chi\mu_\chi=-\psi(0)=0$. Characters are linearly independent. The other formulas follow as in Lemma F and in the proof of Theorem 1. ∎

*Proof of Theorem 8.* Replace Lemma F by Lemma H in the proof of Theorem 1. For (i)⇒(ii) use that $-\psi(a-b)$ is conditionally positive by the last formula of Lemma H and apply Lemma C. For (iv″)⇒(negative type) note that $\psi$ is real, so $C_t$ has positive entries and Lemma E applies. For real symmetric matrices negative type for real $v$ implies it for complex $v$, so $v=\chi$ is allowed and gives $-N^2\mu_\chi\le0$.

For the Euclidean distance let all $\mu_\chi\ge0$. Since $\psi$ is real, $\psi=\sum_{\chi\ne1}\mu_\chi(1-\mathrm{Re}\thinspace \chi)\ge0$. The points $x_i=(\sqrt{\mu_\chi/2}\thinspace \chi(i))_\chi$ satisfy $\lVert x_i-x_j\rVert^2=\sum_\chi\frac{\mu_\chi}2\cdot2(1-\mathrm{Re}\thinspace \chi(i-j))=\psi(i-j)$. The converse is the computation in Lemma G. ∎

Theorem 4 holds for $G$ as well, with means over the pairs with $a-b=s$ and with the same proof.

*Proof of Proposition 9.* As above $\psi=\sum_{\chi\ne1}\mu_\chi(1-\mathrm{Re}\thinspace \chi)$. Let the exponent be at most $4$ and let $\chi$ have order $k\in\lbrace2,3,4\rbrace$. Then $1-\mathrm{Re}\thinspace \chi(i-j)$ is a function of the values of $\chi$ at $i$ and $j$, which are $k$-th roots of unity, numbered $0,\dots,k-1$. For $k=2$ it is twice the cut between the two values. For $k=3$ it is $\frac32$ for different values, which is $\frac34$ times the sum of the three cuts that separate one value from the others. For $k=4$ it is $0,1,2,1$ for differences $0,1,2,3$, which is the sum of the cuts $\lbrace0,1\rbrace\mid\lbrace2,3\rbrace$ and $\lbrace1,2\rbrace\mid\lbrace3,0\rbrace$. So $\psi(i-j)$ is a nonnegative combination of cuts, hence an $\ell_1$ distance.

Let the exponent be $e\ge5$. Then some character $\chi$ has order $e$, and $\chi(x)=e^{2\pi\mathrm i/e}$ for some $x\in G$. Let $\psi=1-\mathrm{Re}\thinspace \chi$. Its nonzero weights are $\mu_\chi=\mu_{\overline\chi}=\frac12$. With $c=\cos\frac{2\pi}e\in(0,1)$,

$$
\psi(2x)-2\psi(x)=(2-2c^2)-(2-2c)=2c(1-c)>0 .
$$

So the triangle inequality fails for the points $0,x,2x$, and $\psi(i-j)$ is not a distance. ∎

*Proof of Proposition 10.* Let $\lvert G\rvert\le3$. If $\Phi_t$ is a channel, then $\lvert C_t(a,b)\rvert\le1$ and $\psi\ge0$. For $\mathbb Z_2$ we have $\mu=\frac12\psi(1)$, and for $\mathbb Z_3$ both weights are $\frac13\psi(1)$, because $\psi(1)=\psi(2)$. The converse is Theorem 8.

Let $N=\lvert G\rvert\ge4$. If $G$ is not cyclic of prime order, choose $s\ne0$ that does not generate $G$ and a character $\chi\ne1$ that is $1$ on $s$. If $G=\mathbb Z_p$ with a prime $p\ge5$, let $s=1$ and $\chi(x)=e^{2\pi\mathrm ix/p}$, so $\mathrm{Re}\thinspace \chi(s)>0$. Let $\psi(\pm s)=1+\epsilon$ and $\psi=\epsilon$ at the other elements $x\ne0$. Then $\mu_\chi=\frac1N(\epsilon-\sum_{x\in\lbrace s,-s\rbrace}\mathrm{Re}\thinspace \chi(x))<0$ for small $\epsilon>0$. As in Proposition 6(c), $\Phi_t$ is a channel for $t>\log(N-1)/\epsilon$. By Theorem 8 it has no memoryless history. ∎

*Proof of Proposition 11.* (a) As in Theorem 1, Lemma H gives the equivalence of $\mu\ge0$, (ii), (iii) and the GKSL form, and these imply (iv′), which implies reachability along a sequence. Suppose $\Phi_{t_j}$ is memoryless-reachable and $t_j\to0$. By Theorem 2 there are antisymmetric integer matrices $Y_j$ such that $L_j=-t_j\Psi+2\pi\mathrm iY_j$ is conditionally positive, where $\Psi=(\psi(a-b))_{ab}$. Let $P=1-\frac1NJ$. The entries of $PY_jP$ are multiples of $N^{-2}$. If $PY_jP\ne0$, then $\lVert PY_jP\rVert\ge N^{-2}$. The spectrum of the Hermitian matrix $\mathrm iPY_jP$ is symmetric about $0$, so there is a unit vector $u$ in the range of $P$ with $u^\dagger\mathrm iY_ju\le-N^{-2}$, and $u^\dagger L_ju\le t_j\lVert\Psi\rVert-2\pi N^{-2}$. This is negative for large $j$, a contradiction. So $PY_jP=0$ for large $j$, and $\Psi$ is of negative type. Lemma H with $v=\chi$ gives $\mu_\chi\ge0$.

(b) With $\omega=e^{2\pi\mathrm i/3}$ we have $\mu_\chi=-\frac23\mathrm{Re}\bigl(\psi(1)\overline\omega\bigr)=-\frac23\bigl(-\frac12+\frac{2\pi}3\cdot\frac{\sqrt3}2\bigr)=\frac13\bigl(1-\frac{2\pi}{\sqrt3}\bigr)$. For $i,j\in\lbrace0,1,2\rbrace$, read as integers, $C_1(i,j)=e^{-[i\ne j]}\omega^{j-i}$. Consider

$$
M(s)_{ij}=e^{-s[i\ne j]}\thinspace e^{2\pi\mathrm is(j-i)/3},\qquad 0\le s\le1 .
$$

Then $M(0)=J$ and $M(1)=C_1$. For $s\le u$ the entrywise quotient $M(u)/M(s)$ is $e^{-(u-s)}J+(1-e^{-(u-s)})1\succeq0$, multiplied by a diagonal unitary on the left and its adjoint on the right. So the maps $S_{M(s)}$ form a memoryless history of $\Phi_1$. The maps on the way are not invariant under translations of $\mathbb Z_3$. ∎

For complex $\psi$ and a single $t$ Theorem 2 still gives an exact criterion: $\Phi_t$ is memoryless-reachable if and only if $-t\Psi+2\pi\mathrm iY$ is conditionally positive for some antisymmetric integer matrix $Y$. Then the real part of $\psi$ has nonnegative weights. In (b) one can take $Y_{02}=1$, $Y_{20}=-1$ and all other entries $0$.

## 9. Literature and what is new

- The equivalence of $w\ge0$, positivity for all times and negative type is classical. I. J. Schoenberg, *Metric spaces and positive definite functions*, Transactions of the AMS 44 (1938), 522–536, [doi:10.1090/S0002-9947-1938-1501980-0](https://doi.org/10.1090/S0002-9947-1938-1501980-0), connects distances of negative type with $e^{-td}$. The expansion $\psi=\sum\mu_\chi(1-\chi)$ with $\mu_\chi\ge0$ is the finite case of the Lévy–Khintchine formula, see C. Berg, J. P. R. Christensen and P. Ressel, *Harmonic Analysis on Semigroups*, Springer 1984, [doi:10.1007/978-1-4612-1128-0](https://doi.org/10.1007/978-1-4612-1128-0). For cuts and $\ell_1$ distances see M. M. Deza and M. Laurent, *Geometry of Cuts and Metrics*, Springer 1997, [doi:10.1007/978-3-642-04295-9](https://doi.org/10.1007/978-3-642-04295-9). The passage from the eigenvalues $\lambda_m(t)$ to the weights $w_m$ through a logarithm between two Walsh transforms is known in phylogenetics as Hadamard conjugation: M. D. Hendy and D. Penny, *Spectral analysis of phylogenetic data*, Journal of Classification 10 (1993), 5–24, [doi:10.1007/BF02638451](https://doi.org/10.1007/BF02638451).
- Infinitely divisible matrices were characterised by R. A. Horn, *The theory of infinitely divisible matrices and kernels*, Transactions of the AMS 136 (1969), 269–286, [doi:10.1090/S0002-9947-1969-0264736-5](https://doi.org/10.1090/S0002-9947-1969-0264736-5). His Theorem 1.4, quoted here from Theorem 6.4 of A. Belton, D. Guillot, A. Khare and M. Putinar, *A panorama of positivity*, [arXiv:1812.05482](https://arxiv.org/abs/1812.05482), also covers complex entries and zeros. It concerns the entrywise powers of one matrix. For positive entries it is the last statement of Theorem 2. K. R. Parthasarathy and K. Schmidt, *Positive Definite Kernels, Continuous Tensor Products, and Central Limit Theorems of Probability Theory*, Lecture Notes in Mathematics 272, Springer 1972, [doi:10.1007/BFb0058340](https://doi.org/10.1007/BFb0058340), treat infinitely divisible kernels and limit theorems. Steps 2 to 5 in the proof of Theorem 2 are of this kind, but the book was not available for a comparison.
- The GKSL form is due to G. Lindblad, Communications in Mathematical Physics 48 (1976), 119–130, [doi:10.1007/BF01608499](https://doi.org/10.1007/BF01608499), and V. Gorini, A. Kossakowski and E. C. G. Sudarshan, Journal of Mathematical Physics 17 (1976), 821–825, [doi:10.1063/1.522979](https://doi.org/10.1063/1.522979). Choi's theorem is in M.-D. Choi, Linear Algebra and its Applications 10 (1975), 285–290, [doi:10.1016/0024-3795(75)90075-0](https://doi.org/10.1016/0024-3795(75)90075-0).
- M. M. Wolf and J. I. Cirac, *Dividing quantum channels*, Communications in Mathematical Physics 279 (2008), 147–168, [doi:10.1007/s00220-008-0411-y](https://doi.org/10.1007/s00220-008-0411-y), [arXiv:math-ph/0611057](https://arxiv.org/abs/math-ph/0611057), introduce infinitesimal divisibility (Definition 14 of the arXiv version) and show that up to closure it coincides with continuous memoryless evolution (Theorem 16). Their introduction remarks that Horn's results translate to channels with diagonal Kraus operators. For qubits they give a detailed characterisation. Their conclusion says that a similar classification in higher dimensions might be hard to obtain unless one restricts to specific classes, and names diagonal channels as an example.
- M. M. Wolf, J. Eisert, T. S. Cubitt and J. I. Cirac, *Assessing non-Markovian quantum dynamics*, Physical Review Letters 101 (2008), 150402, [doi:10.1103/PhysRevLett.101.150402](https://doi.org/10.1103/PhysRevLett.101.150402), decide from one snapshot whether a channel belongs to a semigroup, by searching the branches of a matrix logarithm. Condition (d) of Theorem 2 is an entrywise version of such a search, over the integer multiples of $2\pi\mathrm i$ in each entry.

This note adds the following. A memoryless history of a multiplier without zeros, with arbitrary intermediate channels, forces a conditionally positive entrywise logarithm (Theorem 2, (b)⇒(d)). For three levels this is the triangle condition of Corollary 3. For the model of the book the phase-gate cone is exactly the set of memoryless snapshots for every $n$ (Theorem 1), the class means of all memoryless multipliers fill exactly the same cone (Theorem 4), and the edge inequality is the cone together with one further inequality (Proposition 5). Proposition 5(b) and the validity criterion in Proposition 6(b) are already in the book, for every $n\ge2$. The remaining statements of sections 7 and 8 are elementary. A short search found no source for Theorem 2 in this form. It was not systematic, and no claim of priority is made.

*What is checked in Lean.* For $n=3$ the inversion of the weights and the interval for $r_7$ are [`phase_spectrum_iff`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/Measurement/Dephasing/ThreeBitPhaseCone.lean#L28) and [`phase_completion_iff`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/Measurement/Dephasing/ThreeBitPhaseCone.lean#L69). For $n=3$ the solvability of the equations for $P_i,Q_i$ in Proposition 5 is [`edge_power_iff`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/Measurement/Dephasing/CubeEdgePhaseRates.lean#L26). That the entrywise exponential of a real positive semidefinite matrix is positive semidefinite, a step of Lemma C, is [`entrywise_exp_posSemidef`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Weil/Probability/FiniteGaussianSchoenberg.lean#L54). Everything else in this note, in particular every statement about memoryless histories, is a written proof that no proof assistant has checked.

## 10. Finite checks

The program [memoryless-dephasing-walsh-cone.py](memoryless-dephasing-walsh-cone.py) uses only the Python standard library and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/memoryless-dephasing-walsh-cone.py
```

It prints one line per check and ends with `54 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 6 seconds of processor time.

For integer rates the eigenvalues are polynomials in $q=e^{-t}$ with integer coefficients. The program decides their sign on the whole interval $0<q<1$ with Sturm sequences, so condition (ii) is tested for all times and not on a grid.

| Statement | Range checked |
| --- | --- |
| Theorem 1, (i), (ii), (iii), (v) | exactly, all 343 integer rate vectors with $-1\le r\le5$ for $n=2$ (111 in the cone), all 2187 vectors with rates $0,1,2$ for $n=3$ (143 in the cone), 300 further vectors for $n=3$ |
| Lemmas F and G, the generator | exactly, random fractions, $n\le5$ |
| the interval of the book for $n=3$ | exactly, 1500 random rational rate vectors, a third of them at an endpoint |
| Proposition 6 | exactly, the one-class rates for $n\le7$, the zero of $1-2q+q^\rho$ for $\rho=3,\dots,12$, the example in (d) with the number of sign changes of each eigenvalue |
| Proposition 7(b) | exactly, all periods for $n=2,3$ with random rates |
| Theorem 2, step 3 | exactly, the identity and the inequality at 400 rational triples |
| Lemma D; Theorem 2, steps 1 to 4 | floating point, nine chains for $N=3$ in a rotating frame. The small steps have no conditionally positive logarithm themselves and carry phase kicks whose sum of moduli grows as the steps shrink. The chains with one jump end on the boundary of the criterion, and they violate it by an amount that is four times smaller for four times as many steps |
| Corollary 3 | floating point, random $3\times3$ channels against a search over branches of the logarithm, and the threshold $0.16303$ |
| Theorem 4 | exactly, 200 random sets of complex diagonal jumps and 60 random squared distances |
| Proposition 5 | exactly, 1700 slice vectors for $n=2,\dots,5$ including boundary cases, random edge jumps, and the construction of the converse |
| Theorem 8 | exactly, 300 integer rate functions on $\mathbb Z_3$, $\mathbb Z_4$, $\mathbb Z_6$, $\mathbb Z_2\times\mathbb Z_4$, $\mathbb Z_3^2$ |
| Proposition 9 | exactly, the cuts on six groups of exponent at most $4$; floating point, the violated triangle inequality for orders $5$ to $60$ |
| Proposition 10 | twelve groups of order $4$ to $13$, exactly that the snapshot is a channel, the weights in floating point |
| Proposition 11(b) | floating point, the weights, the path at 13 times and all intermediate maps between them |

The checks cannot replace the proof that conditions (iv), (iv′) and (iv″) of Theorem 1 and (a), (b), (c) of Theorem 2 imply the inequalities. Those conditions quantify over all histories. A program can only follow single histories and see that they respect the criterion. Lines that rest on floating point arithmetic say so.

## 11. What remains open

- *Zeros.* All statements about memoryless histories assume that no factor $C_{ab}$ vanishes. Coherences that are completely destroyed can occur in a memoryless evolution. For example, the multipliers with all off-diagonal entries $1-s$, $0\le s\le1$, lead from the identity to complete dephasing. The logarithm has no meaning there, and no criterion is given.
- *One snapshot with complex rates.* The criterion after Proposition 11 asks for a suitable integer matrix. For three levels Corollary 3 solves this. For larger $N$ no simpler form is given.
