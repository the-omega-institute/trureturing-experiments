# Near $\rho=1$ almost every gap label of the Tribonacci chain belongs to an open gap

Appendix O.2.6.1 of *Geometric Intuition of Quantum Computing* studies the bulk spectrum of the hopping chain whose bonds follow the Tribonacci word, with hoppings $(t_A,t_B,t_C)=(\rho^2,\rho,1)$. Let $\beta\approx1.83929$ be the real root of $\beta^3=\beta^2+\beta+1$. In every bulk gap the integrated density of states (IDS) is a number in $\mathbb Z[\beta]\cap(0,1)$. In this note these numbers are called *labels*. At $\rho=1$ the chain is uniform and has no gap. The question here is which labels belong to a gap when $\rho<1$ is close to $1$.

This note continues [The two pair-block bulk gaps of the Tribonacci chain are open for every $0<\rho<1$](tribonacci-pair-block-bulk-gaps.md), called the *bulk-gap note* below. Item 4 of its Section 13 says that the method of its Lemma 6 seems to work for every label with $\zeta\ne0$, that the general statement has not been written down, and that it has not been proved for which labels $\zeta\ne0$. Sections 2 and 3 of the present note write down the general statement and prove it. Sections 4 to 7 study for which labels the number in question is not zero. They answer this for almost all labels, but not for all.

The evidence is labelled as follows.

- **derivation**: the argument is written out here.
- **exact computation**, with the name of the program: a finite computation with rigorous error bounds. This covers integer and rational arithmetic, ball arithmetic, and double precision with an error bound that is derived in the text.
- **floating point**: a number without error control, given for orientation only.
- **not checked**: a statement that has not been checked.

The programs are in `experiments/quantum-geometry/replay/`, and their names share the prefix `tribonacci-periodic-limit-gaps-`. Four Python files are imported by other programs. Python module names cannot contain hyphens, so these four have the prefix `tribonacci_periodic_limit_gaps_` instead. The text omits both prefixes: `chat-scan.c` stands for `tribonacci-periodic-limit-gaps-chat-scan.c`, and `chat_bounds.py` for `tribonacci_periodic_limit_gaps_chat_bounds.py`.

The *page* is Appendix O.2.6.1 of the book, "Bulk bands and end states at dimer filling", in the file `books/quantum-geometry/en/ch39-s05-s08-s06-s01-dimer-bulk-bands.md` at commit `92c6e86d4b12` of the book repository. Line numbers refer to that version. The Chinese page has the same line numbers.

## 0. Results

Write $e(t)=e^{2\pi it}$. Let $W=W_0W_1W_2\cdots=ABACABA\cdots$ be the Tribonacci word, and $k_A=2$, $k_B=1$, $k_C=0$, so the hopping on bond $j$ is $\rho^{k(W_j)}$. For a label $\nu$ put

$$\hat c(\nu)=\lim_{N\to\infty}\frac1N\sum_{j<N}k(W_j)\,e(\nu j).$$

The limit exists (Section 2.2). Every label can be written in exactly one way as $\nu\equiv a\beta^{-1}+b\beta^{-2}\pmod1$ with integers $(a,b)\ne(0,0)$, and every such pair gives a label (Section 1). The mirror label $1-\nu$ belongs to $(-a,-b)$, and $\hat c(1-\nu)=\overline{\hat c(\nu)}$. The label $\nu=\beta^{-1}$ of the dimer gap is $(1,0)$. The labels $\beta^{-3}+\beta^{-5}$ and $\beta^{-2}+\beta^{-3}-\beta^{-5}$ of the two pair-block gaps are $(-2,1)$ and $(0,-2)$.

**Theorem 1 (gaps near the uniform limit).** Fix a label $\nu$. Put $x=1-\rho$, $\theta_0=\pi(1-\nu)$ and $p_0=-2\cos\theta_0\,(2\beta^{-1}+\beta^{-2})$, and for real $\kappa$ consider the energy $E_\kappa(x)=2\cos\theta_0+(p_0+\kappa)x$.

- (i) If $|\kappa|<2|\hat c(\nu)|$, there is $x_0(\nu,\kappa)>0$ such that for every $0<x\le x_0(\nu,\kappa)$ the energy $E_\kappa(x)$ lies in a bulk gap in which the IDS is $\nu$.
- (ii) If $|\kappa|>2|\hat c(\nu)|$, there is $x_0(\nu,\kappa)>0$ such that for every $0<x\le x_0(\nu,\kappa)$ the IDS at $E_\kappa(x)$ satisfies $\operatorname{sgn}(\kappa)\,(\mathrm{IDS}-\nu)\ge\dfrac{|\kappa|-2|\hat c(\nu)|}{8\pi\sin\theta_0}\,x$.
- (iii) For every real $\kappa$, as $x\to0$, the IDS at $E_\kappa(x)$ is
$$\nu+\operatorname{sgn}(\kappa)\,\frac{\sqrt{\max(0,\,\kappa^2-4|\hat c(\nu)|^2)}}{2\pi\sin\theta_0}\,x+o(x).$$
  The error $o(x)$ is uniform for $\kappa$ in a bounded interval, but not in $\nu$.
- (iv) If $\hat c(\nu)\ne0$, then for every $\rho<1$ sufficiently close to $1$ there is exactly one bulk gap with IDS $\nu$, and its width is $(4|\hat c(\nu)|+o(1))(1-\rho)$. If $\hat c(\nu)=0$, then as $\rho\to1$ either there is no gap with IDS $\nu$ or its width is $o(1-\rho)$.

(Derivation: Sections 2 and 3. It uses Theorem A, Lemma 6 and Sections 8, 9 and 12.4 of the bulk-gap note.)

"Sufficiently close" depends on $\nu$. No single threshold is given for all labels, and nothing is said about smaller $\rho$.

**Theorem 2 (bounds for $\hat c$).** (a) $\hat c(\nu)$ can be computed with the explicit error bound (4) of Section 4.2. If $\hat c(\nu)\ne0$, a finite computation with this bound proves it. (b) $\hat c(\nu)\ne0$ for all $400\,040\,000$ labels with $|a|,|b|\le10^4$. The smallest value of $|\hat c|$ among them is $2.35942734254\ldots\cdot10^{-16}$, at $\pm(9809,-7622)$.
(Derivation: Section 4. Exact computation: `chat-scan.c` and `decide-small.py`.)

**Theorem 3 (an explicit infinite family).** For every $M\ge1$ and both signs, $\nu=\frac12(1\pm\beta^{-4M})$ is a label and $|\hat c(\nu)|\ge(0.173+0.2316M)\,\beta^{-4(M-1)}$.
(Derivation: Section 6.2. Exact computation: `half-family.py`.)

**Theorem 4 (strings of labels that tend to $\frac12$).** For every label $\nu_0$ the numbers $\nu_M=\frac12+\beta^{-4M}(\nu_0-\frac12)$, $M\ge0$, are labels, and $\hat c(\nu_M)=0$ for at most finitely many $M$.
(Derivation: Section 6.3.)

**Theorem 5 (bounded norm).** Let $\operatorname N$ be the norm of the field $\mathbb Q(\beta)$. Then $\hat c(\nu)\ne0$ for every label with $|\operatorname N(2\nu-1)|\le10^6$. These are the labels of $288\,569$ strings of Theorem 4 with $\nu_0>\frac12$, together with their mirror labels. Each string is infinite.
(Derivation: Section 6.4. Exact computation: `norm-strings.py`; `second-reader-all-strings.c` and `second-reader-all-strings.py` by a second method.)

**Theorem 6 (almost all labels).** For a real weight $w=(w_A,w_B,w_C)$ let $\hat c_w(\nu)$ be the same mean with $w(W_j)$ in place of $k(W_j)$. As $w$ runs over all real weights whose three entries are not all equal,
$$\sup_w\#\{(a,b):\ |a|,|b|\le R,\ \hat c_w(\nu_{a,b})=0\}=o(R^2)\qquad(R\to\infty).$$
In particular $\hat c(\nu)\ne0$ for all labels outside a set of natural density zero.
(Derivation: Section 7. Exact computation: `density-cert.py`.)

**Corollary.** For all labels in Theorem 2(b), in Theorem 3 and in Theorem 5, and for a set of labels of natural density one, there is $\rho_\nu<1$ such that for every $\rho_\nu<\rho<1$ the chain has a bulk gap with IDS $\nu$.

**What is not proved.** It is not known whether $\hat c(\nu)\ne0$ for every label. Theorem 6 gives no rate and does not name the exceptions, if there are any. See Section 8.

## 1. Notation, and how it matches the page

**The chain.** The conventions are those of Section 1 of the bulk-gap note: $\sigma(A)=AB$, $\sigma(B)=AC$, $\sigma(C)=A$, $W=\sigma^\infty(A)$; $X$ is the set of two-sided words all of whose finite factors occur in $W$; $M_a=\begin{pmatrix}E/t_a&-1/t_a\\t_a&0\end{pmatrix}$ is the transfer matrix of a bond with letter $a$, and the bond that is crossed first stands on the right. The IDS is the limit of the level counts of finite open chains (line 228 of the page). It is a continuous function of the energy, it is constant on the gaps, and it increases strictly across every point of the spectrum (line 258). Hence two gaps at the same $\rho$ with the same IDS are the same gap.

**The matrix $S$.** For $y=(y_A,y_B,y_C)$ let $Sy=(y_A+y_B,\ y_A+y_C,\ y_A)$. This is an integer matrix with determinant $1$. Let $f=(\beta^{-1},\beta^{-2},\beta^{-3})$. These are the letter frequencies of $W$, they add up to $1$, and $f\cdot Sy=\beta\,f\cdot y$. So the plane $E^s=\{y:f\cdot y=0\}$ is invariant. On $E^s$, in a suitable inner product, $S$ is a rotation times $|\alpha|=\beta^{-1/2}$, where $\alpha\approx-0.41964+0.60629i$ is the complex root of the same cubic equation in the upper half plane. Let $G$ be the vector with $SG=\beta G$ and $f\cdot G=1$. With $\mathbf 1=(1,1,1)$ one has $f\cdot\mathbf 1=1$, so $\mathbf 1-G\in E^s$ and $S^n\mathbf 1=\beta^nG+O(\beta^{-n/2})$. The entries of $S^n\mathbf 1$ are the lengths of the blocks $\sigma^n(A),\sigma^n(B),\sigma^n(C)$. Write $T_n=|\sigma^n(A)|=1,2,4,7,13,\dots$, with $T_{n+3}=T_{n+2}+T_{n+1}+T_n$, $T_{-1}=1$ and $T_{-2}=0$.

**Labels** (derivation). $\mathbb Z[\beta]=\mathbb Z\beta^{-1}+\mathbb Z\beta^{-2}+\mathbb Z\beta^{-3}$, because $\beta$ is a unit. So every label is $\nu=m\cdot f$ with exactly one $m\in\mathbb Z^3$. Since $1=\beta^{-1}+\beta^{-2}+\beta^{-3}$, one can also write $\nu=a\beta^{-1}+b\beta^{-2}+c$ with integers $a,b,c$, and then $m=(a+c,\,b+c,\,c)$. The numbers $1,\beta^{-1},\beta^{-2}$ are linearly independent over $\mathbb Q$. So $(a,b)\mapsto$ the fractional part of $a\beta^{-1}+b\beta^{-2}$ is a bijection from $\mathbb Z^2\setminus\{(0,0)\}$ to the set of labels. There are $(2R+1)^2-1$ labels with $|a|,|b|\le R$. Labels are irrational; in particular $\frac12$ is not a label. For a label, $\theta_0=\pi(1-\nu)\in(0,\pi)$ and $\sin\theta_0=\sin\pi\nu>0$.

**The point of a label.** To $\nu=m\cdot f$ belongs the vector $y=\nu\mathbf 1-m\in E^s$. Its coordinates give back $a=y_C-y_A$ and $b=y_C-y_B$, and $S^ny=\nu S^n\mathbf 1-S^nm\to0$.

| Here | On the page and in the bulk-gap note |
| :--- | :--- |
| $x=1-\rho$, $\theta_0=\pi(1-\nu)$, $E_\kappa(x)=2\cos\theta_0+px$ with $p=p_0+\kappa$ | the energy curves $E(x)$ of Section 12 of the bulk-gap note; its $p(0)$ is $p$ |
| $m$ and $\Delta_U=\nu\lvert U\rvert-m_U$ for a block $U$ | $(a,b,c)$ and $\Delta_U$ in Section 12.3 there |
| $\zeta_\infty=-ie^{-i\theta_0}\hat c(\nu)/\sin\theta_0$ (Section 2.3) | the limit of $z_{A_n}/\lvert A_n\rvert$ in Sections 12.3 and 12.5 there |
| $2\lvert\hat c(\nu)\rvert$ | the limit of the half-width divided by $x$, estimated there as $0.0360$ and $0.1820$ |
| for $\nu=\beta^{-1}$: $k_a$, $\theta_0$ and $\overline{\hat c(\nu)}$ | the weights $\omega$, the angle $\theta$ and the limit of $D_U$ in lines 80, 150 and 177 of the page |
| $(a,b)$ (integers) | nothing; the letter $a=\rho^2$ of the page is not used here |

The page itself makes the first-order computation for one label, $\nu=\beta^{-1}$, from line 150 on. There $\theta=\pi(1-\beta^{-1})$, so $e^{2ij\theta}=e(-\beta^{-1}j)$, and by Section 2.2 the number $D_U$ of the page tends to $\overline{\hat c(\beta^{-1})}$ (derivation). The bounds in line 187 of the page give $0.384<\lvert D_U\rvert<0.425$, which agrees with $\lvert\hat c(\beta^{-1})\rvert=0.40495\ldots$ (exact computation, `half-family.py`).

The letters $\kappa$, $p$ and $M$ have a different meaning in Section 7. It is explained there.

## 2. Inside and outside the gap

All statements of Sections 2 and 3 are derivations unless marked otherwise. Fix a label $\nu$ and a real $\kappa$. Constants may depend on $\nu$ and on an upper bound for $|\kappa|$. Write $s_0=\sin\theta_0$ and $p=p_0+\kappa$. $U$ stands for one of the three blocks $\sigma^n(A)$, $\sigma^n(B)$, $\sigma^n(C)$ of some level $n$.

### 2.1 What is used

- **Theorem A** of the bulk-gap note: if for some level $n$ one closed arc $K$ satisfies $M(\sigma^n(a))K\subset\operatorname{int}K$ for the three letters $a$, then $E$ is not in the *common spectrum*, that is, not in the spectrum of the chain of any word of $X$.
- **Lemma 6** of the bulk-gap note, for the curve $E_\kappa$. Its constants are $\bar\Delta$ (bound for $|\Delta_U|$ on all levels $n\ge N_0$), $\varepsilon$ and $\Gamma$ (with $|G_U-|U|\operatorname{sym}(\zeta)|\le\varepsilon|U|$ and $|G_U|\le\Gamma|U|$ on these levels) and $c_1$, $c_2$. If (i) $\Gamma'^2+\frac12c_1c_2\Gamma'\le c_2$ with $\Gamma'=\Gamma+c_1c_2$, (ii) $\frac{4\pi\bar\Delta(1+c_1\Gamma)}{c_1}+\varepsilon+\frac{c_1c_2}2<|\zeta|$ and (iii) $|M_U''|\le c_2|U|^2$ on $[0,c_1/|A_{N_0}|]$ for the three blocks of level $N_0$, then for every $0<x\le c_1/|A_{N_0}|$ all three blocks of some level $n\ge N_0$ send one common cone into its interior.
- **Its set-up.** All matrices are written in the frame $F=\begin{pmatrix}1&0\\\cos\theta_0&\sin\theta_0\end{pmatrix}$, that is, as $F^{-1}MF$. At $x=0$ every bond is then the rotation $R_{\theta_0}$. $J$ is the rotation by $90^\circ$ and $\operatorname{sym}(z)v=z\bar v$, with the plane regarded as $\mathbb C$. $G_U=M_U(0)^{-1}M_U'(0)=\omega_UJ+\operatorname{sym}(z_U)$, and $\omega_{UV}=\omega_U+\omega_V$, $z_{UV}=z_U+e(\nu|U|)z_V$ if $U$ is crossed first. For the letters, $\omega_a=-\dfrac{p+2k_a\cos\theta_0}{2s_0}$ and $z_a=-k_a+i\omega_a$.

Lemma 6 says nothing about energies outside the gap. There a relation between rotation numbers and the IDS is needed that also holds in the spectrum. Theorem B of the bulk-gap note does not provide it, because it assumes a cone family. Section 2.6 proves it.

### 2.2 The limit exists

For a word $U$ let $v_U=\sum_{j<|U|}k(U_j)e(\nu j)$, so $v_{UV}=v_U+e(\nu|U|)v_V$. Let $v_n$ be the vector of the three numbers $v_{\sigma^n(A)},v_{\sigma^n(B)},v_{\sigma^n(C)}$. From $\sigma^{n+1}(A)=\sigma^n(A)\sigma^n(B)$, $\sigma^{n+1}(B)=\sigma^n(A)\sigma^n(C)$ and $\sigma^{n+1}(C)=\sigma^n(A)$,

$$v_{n+1}=(v_A+u_nv_B,\ v_A+u_nv_C,\ v_A),\qquad u_n=e(\nu T_n),\qquad v_0=(2,1,0). \tag{1}$$

On the right the components of $v_n$ are written $v_A,v_B,v_C$. The difference between $\nu T_n$ and an integer is $(S^ny)_A=O(\beta^{-n/2})$, so $v_{n+1}=(S+O(\beta^{-n/2}))v_n$. Also $|v_n|=O(\beta^n)$, because $|v_U|\le2|U|$.

Hence $f\cdot v_{n+1}=\beta\,f\cdot v_n+O(\beta^{n/2})$. So $\beta^{-n}f\cdot v_n$ converges to a number $\hat c$, with error $O(\beta^{-n/2})$. The rest $v_n-(f\cdot v_n)G$ lies in the complexification of $E^s$. There $S$ contracts, so the rest is $O(\beta^{n/2})$. Together $v_n=\hat c\,\beta^nG+O(\beta^{n/2})$. The vector of block lengths is $S^n\mathbf 1=\beta^nG+O(\beta^{-n/2})$. So for each of the three blocks $U$ of level $n$
$$v_U=\hat c\,|U|+O(\beta^{n/2}).$$

Now let $N$ be arbitrary. The proper prefixes of the words $\sigma(a)$ are the empty word and $A$. So the prefix of length $N$ of $W=\sigma(W)$ has the form $\sigma^m(w_m)\sigma^{m-1}(w_{m-1})\cdots w_0$, where each $w_i$ is empty or $A$. Thus $N=\sum_id_iT_i$ with $d_i\in\{0,1\}$, and the piece of level $i$ begins at position $\sum_{l>i}d_lT_l$. Its first phase $e(\nu\sum_{l>i}d_lT_l)$ differs from $1$ by $O(\beta^{-i/2})$. Adding up the pieces gives
$$\Bigl|\sum_{j<N}k(W_j)e(\nu j)-\hat c\,N\Bigr|=O\Bigl(\sum_{i:\,T_i\le N}\beta^{i/2}\Bigr)=O(\sqrt N).$$
So the limit in the definition of $\hat c(\nu)$ exists and equals $\hat c$. The constant depends on $\nu$.

### 2.3 The first-order data

Since $1+i\cot\theta_0=ie^{-i\theta_0}/\sin\theta_0$, the formula for the letters reads $z_a=-\dfrac{ie^{-i\theta_0}}{s_0}k_a-\dfrac{ip}{2s_0}$. Therefore
$$z_U=-\frac{ie^{-i\theta_0}}{s_0}\,v_U-\frac{ip}{2s_0}\sum_{j<|U|}e(\nu j).$$
The last sum is a geometric series. Its absolute value is at most $1/|\sin\pi\nu|=1/s_0$. Dividing by $|U|$ and using Section 2.2, for the three kinds of blocks
$$\frac{z_U}{|U|}\to\zeta_\infty=-\frac{ie^{-i\theta_0}}{\sin\theta_0}\,\hat c(\nu),\qquad\frac{\omega_U}{|U|}\to\eta=f\cdot(\omega_A,\omega_B,\omega_C)=-\frac{p+2\cos\theta_0(2\beta^{-1}+\beta^{-2})}{2s_0}=-\frac{\kappa}{2\sin\theta_0}.$$
So $|\eta|<|\zeta_\infty|$ is the same as $|\kappa|<2|\hat c(\nu)|$.

### 2.4 One constant $c_2$ for all levels

The operator norm of $\omega J+\operatorname{sym}(z)$ is $|\omega|+|z|$, and conjugation by rotations does not change it. So $|G_U|=|\omega_U|+|z_U|\le K_0|U|$ with $K_0=\max_a(|\omega_a|+|z_a|)$, and in the limit $|\eta|+|\zeta_\infty|\le K_0$.

Choose $c_2>\max\bigl(K_0^2,\ \max_a\sup_{0\le x\le1/2}|M_a''(x)|\bigr)$. Then choose $0<c_1\le\frac12$ with $(K_0+c_1c_2)^2+\frac12c_1c_2(K_0+c_1c_2)<c_2$. The induction in step 5 of Lemma 6 can be started at level $0$ with $\Gamma=K_0$: the bound for the letters holds on $[0,c_1]\subset[0,\frac12]$. It gives

$$|M_U''(x)|\le c_2|U|^2\qquad\text{for }0\le x\le c_1/|\sigma^n(A)|\text{ and every level }n\ge0.$$

$c_2$ does not depend on $c_1$, and $c_1$ may be made smaller later without changing $c_2$. The condition $c_1\le\frac12$ is needed because $c_2$ bounds the second derivatives of the letters on $[0,\frac12]$ only.

### 2.5 Inside: proof of (i)

Let $|\kappa|<2|\hat c(\nu)|$, so $|\eta|<|\zeta_\infty|$. Make $c_1$ so small that also $\frac12c_1c_2<\frac12(|\zeta_\infty|-|\eta|)$, and apply Lemma 6 with $\zeta=\zeta_\infty$. As $N_0\to\infty$, $\bar\Delta\to0$, $\varepsilon\to|\eta|$ and $\Gamma\to|\zeta_\infty|+|\eta|\le K_0$. The left side of (ii) tends to $|\eta|+\frac12c_1c_2<|\zeta_\infty|$, and (i) holds for large $N_0$ because the inequality of Section 2.4 is strict. (iii) is the statement of Section 2.4. So for large $N_0$ and every $0<x\le x_0=c_1/|\sigma^{N_0}(A)|$ there is a common cone at the energy $E_\kappa(x)$, and by Theorem A this energy is not in the common spectrum.

The label is found as in Section 12.4 of the bulk-gap note. The curve $(1-x,E_\kappa(x))$, $0<x\le x_0$, does not meet the common spectrum, so the IDS is constant along it (Section 9 there). Finite chains satisfy $\|H_F(\rho)-H_F(1)\|\le4x$, and at $\rho=1$ the IDS is the continuous function $\mathcal N(E)=1-\frac1\pi\arccos\frac E2$. By Weyl's inequality the IDS at $E_\kappa(x)$ lies between $\mathcal N(E_\kappa(x)-4x)$ and $\mathcal N(E_\kappa(x)+4x)$. As $x\to0$ both tend to $1-\theta_0/\pi=\nu$. So the constant is $\nu$. Since $0<\nu<1$, there is spectrum on both sides, and the energy lies in a bounded gap. This proves (i).

### 2.6 Rotation number and IDS at every energy

**Lemma R.** Let $0<\rho\le1$ and let $E$ be any real number. For an open chain with $N$ sites start from the angle $\phi_1=0$ and let $\phi_N$ be the angle after its $N-1$ bonds, computed with the lifts $\tilde M$ of Section 8 of the bulk-gap note. Let $n_{>E}(N)$ be the number of eigenvalues above $E$. Then
$$-\frac12\le n_{>E}(N)-\frac{\phi_N}\pi\le\frac32,\qquad\text{and therefore}\qquad1-\mathrm{IDS}(E)=\lim_{N\to\infty}\frac{\phi_N}{\pi N}.$$

*Proof.* Let $\zeta_1=0$, $\zeta_{j+1}=t_j^2/(E-\zeta_j)$ as in Section 8 there, and suppose first that no $\zeta_j$ equals $E$. The numbers $\zeta_j-E$ are the pivots of $H_F-E$, so by the law of inertia $n_{>E}(N)=\#\{j\le N:\zeta_j>E\}$. The half-turn number goes up by one exactly at the bonds with $\zeta_j>E$, so after $N-1$ bonds it is $h_N=\#\{j\le N-1:\zeta_j>E\}$. Hence $0\le n_{>E}(N)-h_N\le1$. By the definition of the half-turn number $|\phi_N-h_N\pi|\le\frac\pi2$. This gives the inequality.

For given $N$ the excluded energies are finite in number, because they are eigenvalues of truncated chains. If $E$ is one of them, take $E'\downarrow E$. Then $n_{>E'}(N)=n_{>E}(N)$ once $E'$ is close to $E$, and $\phi_N(E')\to\phi_N(E)$ by continuity, so the inequality holds at $E$ as well. Dividing by $N$ and using that the IDS is continuous gives the limit. $\square$

No cone is assumed, and $E$ may lie in the spectrum.

**The lift in the frame $F$.** $F$ keeps the vertical direction and $\det F>0$. Let $\tilde F$ be its lift that maps $(-\frac\pi2,\frac\pi2)$ onto itself. At $x=0$ one has $M_a=FR_{\theta_0}F^{-1}$, so $\tilde M_a$ and $\tilde F\circ(\,\cdot+\theta_0)\circ\tilde F^{-1}$ are lifts of the same map of the projective line. The first sends $-\frac\pi2$ to $0$, the second sends it to $\tilde F(-\frac\pi2+\theta_0)\in(-\frac\pi2,\frac\pi2)$. Two lifts differ by a multiple of $\pi$, so these two are equal. Therefore in the frame $F$ the lift of a block $U$ at $x=0$ is exactly the shift by $\theta_0|U|$, without additional multiples of $\pi$. For $x>0$ the lift is obtained by continuous extension from $x=0$. The change of frame changes $\phi_N$ by a bounded amount and does not affect the limit in Lemma R.

### 2.7 Outside: proof of (ii)

Let $|\kappa|>2|\hat c(\nu)|$ and $g=|\eta|-|\zeta_\infty|=\dfrac{|\kappa|-2|\hat c(\nu)|}{2\sin\theta_0}>0$. In the frame $F$ write $M_U(x)=R_{\theta_0|U|}(1+N_U(x))$ with $N_U(x)=xG_U+\mathrm{Rem}$. By Section 2.4, $|\mathrm{Rem}|\le\frac12c_2\xi^2$ for $\xi=x|U|\le c_1$.

Make $c_1$ so small that $\frac12c_1c_2\le\frac g4$ and $c_1(K_0+\frac12c_1c_2)<1$. Then choose $N_0$ such that on every level $n\ge N_0$ the three blocks satisfy $\bigl|\frac{\omega_U}{|U|}-\eta\bigr|+\bigl|\frac{z_U}{|U|}-\zeta_\infty\bigr|\le\frac g4$. For $0<x\le c_1/|\sigma^{N_0}(A)|$ take $n\ge N_0$ with $c_1/|\sigma^{n+1}(A)|<x\le c_1/|\sigma^n(A)|$.

For a unit vector $v$, regarded as a complex number,
$$\det\bigl(v,(1+N_U)v\bigr)=\xi\Bigl(\frac{\omega_U}{|U|}+\operatorname{Im}\frac{z_U\bar v^2}{|U|}\Bigr)+\det(v,\mathrm{Rem}\,v).$$
This has the sign of $\eta$, and its absolute value is at least $\xi\bigl(g-\frac g4-\frac g4\bigr)=\frac g2\xi$. Since $|N_U|<1$, the vector $(1+N_U)v$ has length less than $2$ and forms an angle less than $\frac\pi2$ with $v$. So $1+N_U(x)$ turns every direction towards the side of $\eta$ by an angle of at least $\frac g4\xi$ and less than $\frac\pi2$. The same bound $|N_U|<1$ holds on all of $[0,x]$. So this angle is the one that the lift gives, and there are no additional half turns.

Cut the chain into blocks of level $n$ and add up. The rotation number $\lim\phi_N/N$ differs from $\theta_0$ by at least $\frac g4x$ in the direction of $\eta$. By Lemma R, $\mathrm{IDS}-\nu=\frac1\pi(\theta_0-\lim\phi_N/N)$. Since $\eta$ and $\kappa$ have opposite signs,
$$\operatorname{sgn}(\kappa)\,(\mathrm{IDS}-\nu)\ge\frac{g\,x}{4\pi}=\frac{|\kappa|-2|\hat c(\nu)|}{8\pi\sin\theta_0}\,x .$$
This proves (ii). The case $\hat c(\nu)=0$ is included.

## 3. The square-root law and the width

### 3.1 Proof of (iii)

**The case $|\kappa|>2|\hat c(\nu)|$.** Let $A=\eta J+\operatorname{sym}(\zeta_\infty)$. Its trace is $0$ and its determinant is $\eta^2-|\zeta_\infty|^2>0$. So there is $P\in SL_2(\mathbb R)$ with $PAP^{-1}=\Omega J$ and $\Omega=\operatorname{sgn}(\eta)\sqrt{\eta^2-|\zeta_\infty|^2}$.

Let $\epsilon>0$. Write $\theta_0|U|=\pi(|U|-m_U)-\pi\Delta_U$. Choose $c_1$ small, depending on $\epsilon$ and $P$, and then $N_0$ large. For $x$ and $n$ as in Section 2.7 one has $\frac{c_1}4<\xi\le c_1$. Since $\bar\Delta\to0$ as $N_0\to\infty$ while $\xi>\frac{c_1}4$,
$$F^{-1}M_U(x)F=(-1)^{|U|-m_U}\bigl(e^{\xi A}+E_U\bigr),\qquad|E_U|\le\epsilon\xi,\qquad\pi|\Delta_U|\le\epsilon\xi .$$
Pass to the frame $FP^{-1}$. If $c_1$ is so small that $|P||P^{-1}|\,c_1(K_0+\frac12c_1c_2)<1$, the argument of Section 2.7 again excludes additional half turns. So in this frame the lift of a block is the shift by $\pi(|U|-m_U)+\xi\Omega$, up to an error $C_P\,\epsilon\xi$. Here $\pi(|U|-m_U)=\theta_0|U|+\pi\Delta_U$. Adding up the blocks gives
$$\Bigl|\lim_{N\to\infty}\frac{\phi_N}N-\theta_0-x\Omega\Bigr|\le C_P'\,\epsilon\,x$$
for all sufficiently small $x>0$. Since $\epsilon$ is arbitrary, Lemma R gives $\mathrm{IDS}=\nu-\frac{x\Omega}\pi+o(x)$, which is the formula in (iii).

**The other cases.** For $|\kappa|<2|\hat c(\nu)|$ the claim follows from (i). For $|\kappa|=2|\hat c(\nu)|$ it follows from the neighbouring values of $\kappa$, because for fixed $x$ the IDS does not decrease with $\kappa$ and the limit function is continuous. A sequence of nondecreasing functions of $\kappa$ that converges pointwise to a continuous function converges uniformly on bounded intervals. So $o(x)$ is uniform there.

`square-root-law.c` counts levels of an open chain with $2\cdot10^7$ bonds at $x=2\cdot10^{-4}$, for the labels $(0,1)$, $(0,3)$ and $(3,-5)$ and nine values of $\kappa$ each. The number of levels below $E_\kappa(x)$ minus $\nu(N+1)$, where $N$ is the number of bonds, differs from the formula by at most $1.2$ in all $27$ cases, while the formula reaches $391$ (floating point).

### 3.2 Proof of (iv), and numbers

The set $\{E:\mathrm{IDS}(E)=\nu\}$ is a closed interval. By line 258 of the page its interior contains no spectrum, and a gap with IDS $\nu$ is the interior of this interval. Write the interval as $2\cos\theta_0+x\,(p_0+[\kappa_-(x),\kappa_+(x)])$. By (i) and (ii), $\kappa_\pm(x)\to\pm2|\hat c(\nu)|$ as $x\to0$. So the width divided by $1-\rho$ tends to $4|\hat c(\nu)|$. If $\hat c(\nu)=0$, this limit is $0$. This proves (iv) and Theorem 1. $\square$

**A second way to see the width** (formal; not part of the proof). Near $x=0$ the operator is the uniform chain plus $xV$, where $V$ has the hopping $-k(W_j)$ on bond $j$. The two plane waves $e^{\pm i\theta_0j}$ at the energy $2\cos\theta_0$ are coupled by $V$ with the matrix element $-2e^{-i\theta_0}\hat c(\nu)$, because $e^{-2i\theta_0j}=e(\nu j)$. Degenerate perturbation theory gives a splitting of $4|\hat c(\nu)|x$.

**The pair-block gaps.** For the labels of $G_1$ and $G_2$, $2|\hat c(\nu)|$ is $0.0359839510\ldots$ and $0.1820068968\ldots$ (exact computation, `chat_bounds.py`). These are the limits of the half-width divided by $1-\rho$. This proves the statement that Section 12.5 of the bulk-gap note gives with an outline only.

**Measured widths** (floating point, `gap-width.c`). The edges were read off open chains with $N$ bonds by bisection. An open chain can have a few levels inside the gap. So the level number $\lfloor\nu(N+1)\rfloor-3$ was taken as the lower edge and the level number $\lfloor\nu(N+1)\rfloor+4$ as the upper edge. The table shows the ratio of the measured width to $4|\hat c(\nu)|x$.

| $(a,b)$ | $\nu$ | $\lvert\hat c(\nu)\rvert$ | Bonds | $x$ | Ratio |
| :--- | :--- | :--- | ---: | :--- | :--- |
| $(0,1)$ | $0.295598$ | $0.0635725$ | $4\cdot10^6$ | $0.02,\ 0.01,\ 0.005,\ 0.002$ | $1.0052,\ 1.0027,\ 1.0014,\ 1.0007$ |
| $(0,3)$ | $0.886793$ | $0.0169442$ | $4\cdot10^6$ | the same | $0.9897,\ 0.9960,\ 0.9983,\ 0.9997$ |
| $(-2,2)$ | $0.503817$ | $0.0572587$ | $4\cdot10^6$ | the same | $0.9754,\ 0.9894,\ 0.9952,\ 0.9985$ |
| $(3,-5)$ | $0.153078$ | $0.00323335$ | $2\cdot10^7$ | $0.01,\ 0.004,\ 0.002$ | $1.0055,\ 1.0027,\ 1.0021$ |
| $(2,2)$ | $0.678574$ | $0.00130093$ | $2\cdot10^7$ | $0.01,\ 0.004$ | $1.2238,\ 1.0937$ |

The last row shows why the thresholds in Theorem 1 cannot be the same for all labels: when $|\hat c(\nu)|$ is small, terms of second order in $x$ are comparable with the gap at values of $x$ where other labels have already settled.

## 4. Rigorous bounds for $\hat c(\nu)$

### 4.1 The recursion and its phases

The block sums satisfy the recursion (1). Write $\nu=a\beta^{-1}+b\beta^{-2}+c$. With $\ell_A(\lambda)=1/(2\lambda^{-1}-\lambda^{-2}+\lambda^{-4})$ one has $T_n=\ell_A(\beta)\beta^n+2\operatorname{Re}(\ell_A(\alpha)\alpha^n)$. In the integer $aT_{n-1}+bT_{n-2}+cT_n$ the contribution of $\beta$ is exactly that of $\nu T_n$. Therefore (derivation)

$$\nu T_n\equiv\Delta_n:=2\operatorname{Re}(g\,\alpha^n)\pmod1,\qquad g=\ell_A(\alpha)(\nu-\nu'),\qquad\nu'=a\alpha^{-1}+b\alpha^{-2}+c. \tag{2}$$

This is the same number as $(S^ny)_A$. From $|\alpha|=\beta^{-1/2}$ one gets $|\Delta_n|\le2|g|\beta^{-n/2}$ and

$$S_n:=\sum_{l\ge n}|\Delta_l|\le\frac{2|g|\,\beta^{-n/2}}{1-\beta^{-1/2}} . \tag{3}$$

### 4.2 The tail bound: proof of Theorem 2(a)

Let $v_A,v_B,v_C$ be the components of $v_n$, and let $m_n=\beta^{-n}\bigl(\beta^{-1}v_A+\beta^{-2}v_B+\beta^{-3}v_C\bigr)$. Then

$$|\hat c(\nu)-m_n|\le2\pi S_n\cdot\beta^{-n}\bigl(\beta^{-1}|v_A|+\beta^{-2}|v_B|+\beta^{-3}|v_C|\bigr). \tag{4}$$

*Proof* (derivation). Cut $W$ into blocks of level $n$. The sequence of block types is $W$ again. So the three types have the frequencies $\beta^{-1},\beta^{-2},\beta^{-3}$, and the mean block length is $\beta^n$. A block of type $a$ that begins at position $j$ contributes $e(\nu j)v_a$ to the sum. As in Section 2.2, $j=\sum_{l\ge n}d_lT_l$ with $d_l\in\{0,1\}$ and finitely many nonzero terms. By (2) the distance from $\nu j$ to some integer is at most $S_n$, so $|e(\nu j)-1|\le2\pi S_n$. For a prefix of length $N$ that consists of complete blocks, $\#_a$ of them of type $a$,
$$\Bigl|\sum_{j<N}k(W_j)e(\nu j)-\sum_a\#_a\,v_a\Bigr|\le2\pi S_n\sum_a\#_a|v_a| .$$
Divide by $N$ and let the number of blocks tend to infinity. Then $\#_A/N,\#_B/N,\#_C/N$ tend to $\beta^{-n}$ times the frequencies. $\square$

The bound is relative: its right side is $2\pi S_n$ times a number of the order of $|\hat c(\nu)|+O(\beta^{-n/2})$. So if $\hat c(\nu)\ne0$, then at some level the right side of (4) is smaller than $|m_n|$, and a computation that reaches this level proves $\hat c(\nu)\ne0$. If $\hat c(\nu)$ were zero, no level would decide it. The program can prove that $\hat c(\nu)$ is not zero, but never that it is zero.

### 4.3 Ball arithmetic up to $|a|,|b|\le200$

`chat_bounds.py` works with 192 bits. It encloses $\beta$ and $\alpha$ and checks the enclosures by sign changes and by inserting them into the equation. The formula for $T_n$ is checked against the first 40 integers $T_n$. Then it runs (1) and (2), and at every fourth level it compares both sides of (4). It stops when the right side is below $10^{-15}|m_n|$ and adds this error to the radius of the ball. The highest levels needed for $R=10,40,200$ were 132, 136 and 144.

| Range | Labels | Result | Smallest $\lvert\hat c\rvert$ |
| :--- | ---: | :--- | :--- |
| $\lvert a\rvert,\lvert b\rvert\le10$ | $440$ | all $\lvert\hat c\rvert>0$ | $1.4449668493\ldots\cdot10^{-5}$ at $\pm(8,10)$, $\nu=0.305489526757$ and $0.694510473243$ |
| $\lvert a\rvert,\lvert b\rvert\le40$ | $6560$ | all $>0$ | $2.2413075099\ldots\cdot10^{-9}$ at $\pm(24,-30)$, $\nu=0.180604028947$ and $0.819395971053$ |
| $\lvert a\rvert,\lvert b\rvert\le200$ | $160800$ | all $>0$ | $7.0495234828\ldots\cdot10^{-10}$ at $\pm(5,-105)$, $\nu=0.680682098641$ and $0.319317901359$ |
| $\lvert a\rvert,\lvert b\rvert\le10^4$ | $400040000$ | all $>0$ (Section 4.4) | $2.3594273425\ldots\cdot10^{-16}$ at $\pm(9809,-7622)$, $\nu=0.999531993247$ and $0.000468006753$ |

(Exact computation, `chat_bounds.py`; last row `chat-scan.c` and `decide-small.py`.) The program can write a table with $a$, $b$, $\nu$, a lower and an upper bound of $|\hat c(\nu)|$ with 15 digits, rounded outward, and the level. It lists the labels with $a>0$, and with $a=0$, $b>0$; the others are their mirror labels. `table-check.py` recomputes every row with the second reader's module `second_reader_chat.py`, that is, with integers and without the ball-arithmetic library, and compares exact rational numbers. For $R=10,40,200$ all $220+3280+80400$ rows pass (exact computation).

Some values, rounded (exact computation, `chat_bounds.py`):

| $(a,b)$ | $\nu$ | $\lvert\hat c(\nu)\rvert$ | |
| :--- | :--- | :--- | :--- |
| $(1,0)$ | $\beta^{-1}=0.543689012692$ | $0.404954864027$ | dimer gap |
| $(-2,1)$ | $\beta^{-3}+\beta^{-5}=0.208219717138$ | $0.0179919755095$ | gap $G_1$ of the bulk-gap note |
| $(0,-2)$ | $\beta^{-2}+\beta^{-3}-\beta^{-5}=0.408804514956$ | $0.0910034484322$ | gap $G_2$ of the bulk-gap note |
| $(0,1)$ | $\beta^{-2}=0.295597742522$ | $0.0635725022464$ | |
| $(0,3)$ | $0.886793227566$ | $0.0169442034063$ | |
| $(-2,2)$ | $0.503817459660$ | $0.0572586980803$ | |
| $(3,-5)$ | $0.153078325466$ | $0.00323334692512$ | |
| $(2,2)$ | $0.678573510428$ | $0.00130092556453$ | |

**Controls.**

- With the weight $(1,1,1)$ the coefficient is $0$ at every label. For all $6560$ labels with $|a|,|b|\le40$ the enclosure contains $0$, and its upper bound is at most $1.42\cdot10^{-52}$ (exact computation, `chat_bounds.py control 40`). So the program does not report rounding errors as lower bounds.
- Direct summation over prefixes of length $1\,389\,537$ and $2\cdot10^7$, for six labels, agrees with the enclosures. For $(0,1)$ and the longer prefix it gives $6.357260\cdot10^{-2}$ against $6.357250\cdot10^{-2}$. In all cases $|\sum_{j<N}k(W_j)e(\nu j)-\hat c(\nu)N|\le269$, which is consistent with $O(\sqrt N)$ (floating point, `prefix-sum.py`).

### 4.4 All $400\,040\,000$ labels with $|a|,|b|\le10^4$

`chat-scan.c` uses the same recursion and the bound (4), in double precision and without a library. Let $u=2^{-53}$. Multiplications and additions are not fused (`-ffp-contract=off`). The error has four sources (derivation).

1. **Phases.** $\nu T_n\bmod1$ is kept as a 128-bit fixed-point integer and follows $T_{n+3}=T_{n+2}+T_{n+1}+T_n$ without rounding. Only the two constants $B_1\approx2^{128}/\beta$ and $B_2\approx2^{128}/\beta^2$ are inexact. At the start the program verifies by integer multiplication that $r+r^2+r^3<1$ for $r=(B_1-3)/2^{128}$ and $r+r^2+r^3\ge1$ for $r=(B_1+4)/2^{128}$, so $|B_1-2^{128}/\beta|\le4$. It also verifies that $B_2$ differs from $B_1^2/2^{128}$ by at most $5$, so $|B_2-2^{128}/\beta^2|\le10$. Hence the phase error is at most $10\,T_n(|a|+|b|)2^{-128}$. Converting the leading 64 bits to double precision adds at most about $2^{-54}$.
2. **Cosine and sine.** For $t\in[-\frac12,\frac12]$ the nearest multiple of $\frac14$ is subtracted exactly. The rest $r$ satisfies $|2\pi r|\le\frac\pi4$, and Taylor polynomials up to degree 15 and 16 are used. The error of each component is at most $10^{-15}$. Together with item 1 the computed $\tilde u_n$ satisfies $|\tilde u_n-u_n|\le\eta_n:=2\cdot10^{-15}+63\,T_n(|a|+|b|)2^{-128}$.
3. **Recursion.** The rounding error of a complex product $\tilde u_nB$ is at most $\sqrt5\,u|B|$, and that of a sum $A+B$ is at most $u(|A|+|B|)$. Since $(1+\sqrt5)u<4\cdot10^{-16}$, the error bounds $E_A,E_B,E_C$ of the three components can be propagated by
$$E_A'=\bigl(E_A+E_B+(\eta_n+4\cdot10^{-16})|B|_1+u|A|_1\bigr)(1+10^{-15}),$$
   where $|\cdot|_1$ is the sum of the absolute values of the two components of a complex number. $E_B'$ is the same with $C$ in place of $B$, and $E_C'=E_A$.
4. **The end.** The right side of (4) is evaluated with $|v_a|\le|\tilde v_a|+E_a$. The term $\beta^{-1}E_A+\beta^{-2}E_B+\beta^{-3}E_C$ and an allowance for rounding in $m_n$ are added. The program stops when the total error is below $10^{-3}|m_n|$, or at level 100.

The scan covers $a\ge0$; the other half are the mirror labels. Double precision leaves an error of about $10^{-14}$ at the last level. For $46$ labels with $a\ge0$ this is not enough, and the lower bound is $0$. `decide-small.py` therefore recomputes in ball arithmetic all $304$ labels with $a\ge0$ whose lower bound is below $4\cdot10^{-14}$. Every one of them is strictly positive. This proves Theorem 2(b). It also shows that the following list of the smallest values is complete (exact computation, `chat-scan.c` and `decide-small.py`; rounded values).

| $\pm(a,b)$ | $\nu$ of $(a,b)$ | $\lvert\hat c(\nu)\rvert$ |
| :--- | :--- | :--- |
| $(9809,-7622)$ | $0.999531993247$ | $2.35942734255\cdot10^{-16}$ |
| $(5216,-8901)$ | $0.766384012794$ | $4.83967268579\cdot10^{-16}$ |
| $(4686,-6952)$ | $0.731207461537$ | $5.23693004446\cdot10^{-16}$ |
| $(7462,-2260)$ | $0.956514608362$ | $5.34176357883\cdot10^{-16}$ |
| $(4609,8150)$ | $0.984261052771$ | $5.36110041052\cdot10^{-16}$ |

`compare-scan.py` recomputes in ball arithmetic every label of a dump of `chat-scan.c` and checks that the two enclosures meet. This was done for all labels with $R=40$ and $R=200$, and for the two complete rows $a=1234$ and $a=7777$ with $|b|\le10^4$, in total $123\,682$ labels with $a\ge0$ (exact computation). A second reader scanned all labels again with a different recursion, see Section 9.

**How the values are distributed** (floating point, output of `chat-scan.c`). The size of $\hat c(\nu)$ decreases with $r=|\nu-\nu'|$, which is comparable to $\max(|a|,|b|)$. The root mean square over the labels with $r$ between $r_0$ and $\sqrt2r_0$ falls roughly like $r_0^{-1.45}$, from $2.9\cdot10^{-1}$ at $r_0=1.4$ to $4.5\cdot10^{-7}$ at $r_0=11585$. The smallest value in such a shell shows no regular pattern. This is compatible with "no label has $\hat c(\nu)=0$", but it proves nothing.

## 5. The coefficient as a product of matrices

### 5.1 The function $\Phi$

Let $\ell(j)\in\mathbb Z^3$ count the letters in the prefix of length $j$ of $W$. Then $j=\mathbf 1\cdot\ell(j)$. For a label with $y=\nu\mathbf 1-m$ this gives $e(\nu j)=e(y\cdot\ell(j))$. For every $y\in E^s$ and every letter $a$ put
$$\Phi_a(y)=\lim_{N\to\infty}\frac1N\sum_{j<N,\ W_j=a}e\bigl(y\cdot\ell(j)\bigr).$$
The limit exists by the argument of Section 2.2, because $S^ny\to0$ exponentially fast. (It is also the Fourier transform of a measure on one piece of the Rauzy fractal. This is not used.) The substitution gives (derivation)
$$\Phi(y)^{\mathsf T}=\beta^{-1}\,\Phi(Sy)^{\mathsf T}\,\mathbf S(y),\qquad\mathbf S(y)=\begin{pmatrix}1&e(y_A)&0\\1&0&e(y_A)\\1&0&0\end{pmatrix},\qquad\Phi(0)=f. \tag{F}$$
So $\Phi(y)$ is an infinite product, which converges also for complex $y$, and $\Phi$ is real analytic. $\det\mathbf S(y)=e(2y_A)\ne0$ and $\Phi(S^ny)\to f$, so $\Phi(y)\ne0$ for every $y\in E^s$. At a label
$$\hat c(\nu)=\Phi(y)\cdot(2,1,0)=2\Phi_A(y)+\Phi_B(y),\qquad\Phi_A(y)+\Phi_B(y)+\Phi_C(y)=0,$$
because the mean of $e(\nu j)$ is $0$. So also $\hat c(\nu)=\Phi_A(y)-\Phi_C(y)$. At four random points of $E^s$ the product (F) and direct averages over $4.7\cdot10^6$ letters differ by less than $4\cdot10^{-5}$ (floating point, `setup-check.py`).

### 5.2 The real form

Let $\theta(y)=-\frac14(y_A+y_B+y_C)$. There is a real vector function $r(y)=(r_A,r_B,r_C)$ with $\Phi_a(y)=e\bigl(\theta(y)-\frac12y_a\bigr)r_a(y)$ and
$$r(y)=\beta^{-1}C(Sy)\,r(Sy),\qquad C(y)=\begin{pmatrix}\cos\pi y_A&\cos\pi y_B&\cos\pi y_C\\1&0&0\\0&1&0\end{pmatrix},\qquad r(0)=f, \tag{R1}$$
$$\sum_a\sin(\pi y_a)\,r_a(y)=0 . \tag{R2}$$

*Proof* (derivation). $C(0)f=\beta f$ and $C(S^ny)\to C(0)$ exponentially fast. So the real vectors $\beta^{-n}C(Sy)C(S^2y)\cdots C(S^ny)f$ converge to a real vector function $r(y)$ that satisfies (R1). If $r(y)=\beta^{-1}C(Sy)r(Sy)$, then by the addition theorem the left side of (R2) at $y$ is $\beta^{-1}\cos(\pi y_A)$ times the left side at $Sy$. Far out the left side is close to $\sum_a\sin(\pi(S^ny)_a)f_a$, which tends to $0$. So (R2) holds at every $y$.

Now let $\hat\Phi_a(y)=e\bigl(\theta(y)-\frac12y_a\bigr)r_a(y)$. Since $\theta(y)=\theta(Sy)+\frac12y_A$, the second and third components of (F) for $\hat\Phi$ are the last two rows of (R1). The first component requires $r_A(y)=\beta^{-1}\sum_be(-\frac12(Sy)_b)\,r_b(Sy)$. The real part of this is the first row of (R1), and the imaginary part is (R2) at $Sy$. So $\hat\Phi$ satisfies (F) and is continuous with $\hat\Phi(0)=f$. The infinite product determines the solution, so $\hat\Phi=\Phi$. $\square$

At a label $y_a=\nu-m_a$. With $R_a=(-1)^{m_a}r_a(y)$, (R2) becomes $R_A+R_B+R_C=0$, and
$$\hat c(\nu)=-e\bigl(-\tfrac54\nu\bigr)\,i^{\,m_A+m_B+m_C}\,(R_B+2R_C). \tag{R3}$$
So the argument of $\hat c(\nu)$ is explicit up to a sign, and **$\hat c(\nu)=0$ is one real condition, $R_B=-2R_C$, not two.** At nine labels (R3) agrees with the direct computation to within $10^{-19}$ (floating point, `real-form.py`).

**Other weights** (derivation). For a real weight $w$, $\hat c_w(\nu)=e(\cdot)\,w\cdot R$ with $R\ne0$ and $R\cdot\mathbf 1=0$. So for each label the weights with $\hat c_w(\nu)=0$ form exactly one plane, and it contains $(1,1,1)$. There are countably many labels. Hence for every real weight outside a countable union of planes, $\hat c_w(\nu)\ne0$ holds for all labels at once. Whether $(2,1,0)$ lies in one of these planes is the question that remains open.

### 5.3 What $\hat c(\nu)=0$ would mean

For a label the following are equivalent (derivation).

1. $\hat c(\nu)=0$.
2. The block sums $v_A(n)$ tend to $0$; or: they are bounded.
3. $|v_n|$ is of the exact order $\beta^{-n/2}$. (Otherwise it is of the exact order $\beta^n$. There is nothing in between.)
4. The partial sums $\sum_{j<N}k(W_j)e(\nu j)$ are bounded.
5. $\Phi(y)$ is proportional to $(1,-2,1)$.

*Reasons.* By (1), $v_{n+1}=\mathbf S(S^ny)v_n$ with $\mathbf S(S^ny)=S+O(\beta^{-n/2})$, and by (F), $\Phi(S^ny)\cdot v_n=\beta^n\hat c(\nu)$. If $\hat c(\nu)\ne0$, this forces the order $\beta^n$. If $\hat c(\nu)=0$, $v_n$ stays in the plane annihilated by $\Phi(S^ny)$, which tends to the complexification of $E^s$. There the map is the conformal contraction $S$ up to a summable relative error, so $|v_n|$ is of the exact order $\beta^{-n/2}$. The block decomposition of Section 2.2 then gives 4, and 4 implies 1 because $\hat c(\nu)$ is the limit of the partial sums divided by $N$. For 5 solve $\Phi_A+\Phi_B+\Phi_C=0$ and $2\Phi_A+\Phi_B=0$.

The vectors $Q_0=(1,-2,1)$, $Q_{n+1}=(\bar u_nQ_{n,2},\ \bar u_nQ_{n,3},\ Q_{n,1}-\bar u_n(Q_{n,2}+Q_{n,3}))$ with $u_n=e(\nu T_n)$ satisfy $Q_n\cdot v_n=0$. If $\hat c(\nu)=0$, they are of the order $\beta^{-n}$, and otherwise of the order $\beta^{n/2}$. At five labels, $(8,10)$, $(24,-30)$ and $(5,-105)$ among them, $|Q_n|\beta^{-n/2}$ levels off at a nonzero value (floating point, `setup-check.py`).

## 6. Labels that tend to $\frac12$

$\frac12$ is not a label. But labels near $\frac12$ can be controlled completely. The reason is that $S^4\equiv1$ modulo $2$ and that the product of four matrices at $\frac12$ is unipotent up to sign: it shears and does not rotate.

### 6.1 Four levels at a time

Let $\nu=\frac12+\delta$ be a label. The components of $S^{4i}\mathbf 1$ are odd, so $S^{4i}y=\frac12\mathbf 1+\delta S^{4i}\mathbf 1-m^{(i)}$ with $m^{(i)}\in\mathbb Z^3$. Put $R^{(i)}_a=(-1)^{m^{(i)}_a}r_a(S^{4i}y)$. Then (R2) reads $\sum_a\cos\bigl(\pi\delta(S^{4i}\mathbf 1)_a\bigr)R^{(i)}_a=0$. So as long as the first cosine is not zero, $(R^{(i)}_B,R^{(i)}_C)$ determines everything.

**Lemma 1** (derivation; exact computation, `half-block.py`). Let $z=\pi\delta S^{4i+2}\mathbf 1$ and $X=2z_A+z_B+z_C=\pi\delta T_{4i+4}$, $\cos X\ne0$. Then $(R_B,R_C)^{(i)}=\pm\beta^{-4}G_i\,(R_B,R_C)^{(i+1)}$ with
$$G_i=\frac1{\cos X}\begin{pmatrix}\cos X+4\cos z_A\sin(z_A+z_B)\sin z_C&2\cos z_A\cos(z_B-z_C)\\2\sin(z_A+z_B)\sin z_C&\cos(z_B-z_C)\end{pmatrix},\qquad\det G_i=\frac{\cos(z_B-z_C)}{\cos X}.$$
$G_i$ is an even function of $\delta$, and for $\delta=0$ it equals $\mathsf U=\begin{pmatrix}1&2\\0&1\end{pmatrix}$.

*Proof.* Multiply four matrices of (R1) and eliminate $R_A^{(i+1)}$ with (R2) at the upper level. `half-block.py` does this as an identity between trigonometric polynomials in three independent variables $z_A,z_B,z_C$, with exact coefficients. $\square$

**Lemma 2** (derivation). If $|X|<\frac\pi2$, then $G_i\ge\mathsf U$ entry by entry.

*Proof.* Let $\delta>0$. All components of $z$ are positive, and $z_A+z_B$, $z_C$, $|z_B-z_C|$ and $|z_A\pm(z_B-z_C)|$ are at most $X$. This settles the left column and the lower right entry. For the upper right entry, $\cos z_A\cos(z_B-z_C)=\frac12\bigl[\cos(z_A+z_B-z_C)+\cos(z_A-z_B+z_C)\bigr]\ge\cos X$. $\square$

**Corollary** (derivation). Let $|\delta|\,T_{4M}<\frac12$, and suppose that $R_B^{(M)}$ and $R_C^{(M)}$ are not both zero and do not have opposite signs. Then
$$|\hat c(\nu)|\ge\beta^{-4M}\bigl(|R_B^{(M)}|+(2M+2)|R_C^{(M)}|\bigr)>0 .$$
By (R3), $|\hat c(\nu)|=|(1,2)\cdot(R_B,R_C)^{(0)}|$. All entries are non-negative, and $(1,2)\,\mathsf U^M=(1,\,2M+2)$.

### 6.2 Proof of Theorem 3

Multiplication by $\beta$ on $\mathbb Z[\beta]$ is given by $S$. So $\beta^{-4M}\equiv1$ modulo $2\mathbb Z[\beta]$, and $\nu=\frac12(1\pm\beta^{-4M})$ is a label. It is enough to treat the sign $+$, because the other sign is the mirror label. Then $m=\frac12(\mathbf 1+S^{-4M}\mathbf 1)$ and
$$S^{4M+j}y=\tfrac12\bigl(\beta^{-4M}S^{4M+j}\mathbf 1-S^j\mathbf 1\bigr)\qquad(j\ge-4M).$$
For $j\ge-3$ all components have absolute value less than $\frac12$. So all cosines in (R1) are positive from level $4M-3$ on, and the three numbers $r_a$ at level $4M-4$ are positive, because $r\to f$ far out. At this level $m^{(M-1)}=\frac12(\mathbf 1+S^{-4}\mathbf 1)=(1,0,0)$, so $R_B=r_B$ and $R_C=r_C$ are positive as well. Ball arithmetic gives $R_B\ge0.17319$ and $R_C\ge0.11588$: one by one for $M\le8$, and for all $M\ge9$ at once with one ball. The Corollary of Section 6.1 with $M-1$ blocks gives
$$|\hat c(\nu)|\ge\beta^{-4(M-1)}\bigl(0.17319+2M\cdot0.11588\bigr)\ge(0.173+0.2316M)\,\beta^{-4(M-1)} .\qquad\square$$
(Derivation; exact computation, `half-family.py`.) For $M=1$ the two labels are $\beta^{-1}$ and its mirror label. For $M=2$ they are $\pm(-2,2)$. The true values of $|\hat c(\nu)|\beta^{4(M-1)}$ are $0.40495,\ 0.65530,\ 0.89442,\ 1.13332,\dots$, so the bound is close.

### 6.3 Proof of Theorem 4

Let $\nu_0=m_0\cdot f$, so $2\nu_0-1=(2m_0-\mathbf 1)\cdot f$. $S^{-4}$ maps integer vectors with three odd components to such vectors. So $2\nu_M-1=\beta^{-4M}(2\nu_0-1)=\bigl(S^{-4M}(2m_0-\mathbf 1)\bigr)\cdot f$ shows that $\nu_M$ is a label. The norm of $2\nu_M-1$ does not depend on $M$.

Consider level $4i$ of the label $\nu_M$ and let $h=M-i$. Then $2m^{(i)}-\mathbf 1=S^{-4h}(2m_0-\mathbf 1)$ depends only on $h$, and $\delta_MS^{4i}\mathbf 1=(\nu_0-\frac12)\beta^{-4h}\cdot\beta^{-4i}S^{4i}\mathbf 1$ tends to $(\nu_0-\frac12)\beta^{-4h}G$ as $M\to\infty$ with fixed $h$. The error is $O(\beta^{-6M})$, since $\beta^{-n}S^n\mathbf 1-G=O(\beta^{-3n/2})$. So at fixed $h$ the vectors $(R_B,R_C)^{(M-h)}$ and the matrices $G_{M-h}$ converge with this error. Their limits are nonzero and invertible, respectively, once $h$ is large enough, say $h\ge k_0$, because then $|X|<\frac\pi2$.

Write $G_{M-h}=\mathsf U(1+E_h)$ with $|E_h|=O(\beta^{-8h})$. Moving the powers of $\mathsf U$ to the left,
$$G_0G_1\cdots G_{M-k_0-1}=\mathsf U^{M-k_0}\prod_{h=M}^{k_0+1}\bigl(1+\mathsf U^{-(h-k_0-1)}E_h\,\mathsf U^{h-k_0-1}\bigr),$$
with the factors in the order of decreasing $h$. Conjugation by $\mathsf U^l$ costs a factor $O(l^2)$ only. So the product converges to an invertible matrix as $M\to\infty$. Since $(1,2)\,\mathsf U^n=(1,2n+2)$, there is $(q_B,q_C)\ne(0,0)$, depending only on $\nu_0$ and $k_0$, with
$$|\hat c(\nu_M)|=\beta^{-4(M-k_0)}\bigl|q_B+2(M-k_0+1)\,q_C+O(M^3\beta^{-6M})\bigr| .$$
If $q_C\ne0$ the right side grows relative to $\beta^{-4M}$, and if $q_C=0$ the bracket tends to $q_B\ne0$. In both cases $\hat c(\nu_M)\ne0$ for all large $M$. $\square$ (Derivation.)

### 6.4 Proof of Theorem 5

**Lemma 3** (derivation). Let $\nu=\frac12+\delta$ be a label, $V=(V_B,V_C)$ its vector $(R_B,R_C)$ at level $4n$, $V_C\ne0$, and $\pi|\delta|T_{4n}\le1$. Let $\sigma\ge\sum_{i<n}X_i^2$ with $X_i=\pi|\delta|T_{4i+4}$. Then $\hat c(\nu)=e(\cdot)\,\beta^{-4n}(w_1V_B+w_2V_C)$ with $w_1,w_2>0$ and
$$\Bigl(\frac1{2n+2}+\sigma\Bigr)^{-1}\le\frac{w_2}{w_1}\le(2n+2)\,e^\sigma .$$
So $\hat c(\nu)=0$ requires that $t=-V_B/V_C$ is positive and that the interval $[te^{-\sigma},\ t/(1-t\sigma)]$ contains the even number $2n+2$. (If $t\sigma\ge1$, the right end is $\infty$.)

*Proof.* $(w_1,w_2)=(1,2)G_0G_1\cdots G_{n-1}$. Let $s=w_2/w_1$ after some of the factors, and $s'$ after one more factor $G$, so $s'=(G_{12}+sG_{22})/(G_{11}+sG_{21})$.

*Upper bound.* $G_{12}\le2/\cos X$, $G_{22}\le1/\cos X$, $G_{11}\ge1$ and $G_{21}\ge0$ give $s'\le(s+2)/\cos X$. Starting with $s=2$, induction gives $s\le(2n+2)\prod1/\cos X_i$, and $1/\cos X\le e^{X^2}$ for $0\le X\le1$.

*Lower bound.* $G_{11}-1=2\cos z_A\,G_{21}\le2G_{21}$, $G_{12}\ge2$ and $G_{22}\ge1$ give
$$\frac1{s'}\le\frac{1+(2+s)G_{21}}{s+2}=\frac1{s+2}+G_{21} .$$
With $\tau=1/s$ one has $\frac1{s+2}=\frac\tau{1+2\tau}$. This function is increasing and does not enlarge distances. From $\tau=\frac12$ it leads to $\frac1{2n+2}$ after $n$ steps. And $G_{21}\le\frac{X^2}{2\cos X}\le X^2$, because $(z_A+z_B)z_C\le\frac{X^2}4$ and $\cos X>\frac12$. So $1/s\le\frac1{2n+2}+\sigma$ at the end.

$\hat c(\nu)=0$ means $w_2/w_1=t$. Then $te^{-\sigma}\le2n+2$ and $\frac1{2n+2}\ge\frac1t-\sigma$. $\square$

**One string is a finite computation.** Put $\mu=2\nu-1$. Labels correspond to the $\mu\in\mathbb Z[\beta]\cap(-1,1)$ with $\mu\equiv1$ modulo $2$, the mirror label is $-\mu$, and the string of Theorem 4 is $\mu,\beta^{-4}\mu,\beta^{-8}\mu,\dots$. For $M\le8$ the program computes $\hat c(\nu_M)$ in ball arithmetic. For $M\ge9$ it covers all $M$ with one ball, takes $V$ five blocks before the end, where $X\le9.2\cdot10^{-6}$, and checks that the interval of Lemma 3 contains no even number.

**The list of strings is complete** (derivation). Every string has exactly one member with $\beta^{-4}\le|\mu|<1$. For it $|\operatorname N(\mu)|=|\mu||\mu'|^2\le K$ gives $|\mu'|\le\sqrt K\beta^2$, where $\mu'=2\nu'-1$ is the image of $\mu$ under the field embedding $\beta\mapsto\alpha$. From $\nu-\nu'=a(\beta^{-1}-\alpha^{-1})+b(\beta^{-2}-\alpha^{-2})$ one finds $|a|\le0.592\,|\nu-\nu'|$ and $|b|\le0.520\,|\nu-\nu'|$. The program searches a larger range.

**Result** (exact computation, `norm-strings.py`). For $K=10^6$ there are $288\,569$ strings with $\mu>0$, and none of their labels has $\hat c(\nu)=0$. The representatives have $|a|,|b|\le991$. The closest case is the string of $(-191,360)$, whose norm is $395957$: there $t=3.99982$, and the distance to the even number $4$ is only $1.8\cdot10^{-4}$. The smallest value of $\beta^{4M}|\hat c(\nu_M)|$ with $M\le8$ is $1.8\cdot10^{-11}$. It occurs in the same string, at $M=6$. `norm-strings-second-method.py` treats the $2887$ strings with $|\operatorname N(\mu)|\le10^4$ in another way: it follows each string until $R_B$ and $R_C$ have the same sign and then uses the Corollary of Section 6.1. $\square$

In other words: for every $K$ there is $\varepsilon(K)>0$ such that $\hat c(\nu)\ne0$ whenever $|\operatorname N(2\nu-1)|\le K$ and $|\nu-\frac12|<\varepsilon(K)$. The general question near $\frac12$ is a countable family of finite computations, one for each string. What is missing is an argument for all strings at once.

### 6.5 Other rational points

Let $0<\frac pq<1$. The point $\frac pq\mathbf 1$ of the torus $\mathbb R^3/\mathbb Z^3$ is periodic under $S$, with some period $P$. The product of the $P$ matrices $\mathbf S$ along this orbit fixes the vector $\mathbf 1$ and acts on $\mathbb C^3/\mathbb C\mathbf 1$ by a matrix $B$ with $|\det B|=1$. Labels of the form $\frac pq+\beta^{-Pn}(\nu_0-\frac pq)$ tend to $\frac pq$, and $B$ governs $\hat c$ along them. The invariant is $t^2=(\operatorname{tr}B)^2/\det B$, a real number. The table lists all $\frac pq<1$ with $q\le16$ (exact computation in $\mathbb Z[e(1/q)]$, `monodromy.py`; `second-reader-exact-orbits.py`). The type at $1-\frac pq$ is that at $\frac pq$.

| $p/q$ | $P$ | Type of $B$ | The class of $(2,1,0)$ in $\mathbb C^3/\mathbb C\mathbf 1$ |
| :--- | ---: | :--- | :--- |
| $1/2$ | $4$ | $-B$ is unipotent, $B\ne-1$ | not fixed; this is the linear growth in Theorem 4 |
| $1/3$ | $13$ | unipotent, $B\ne1$ | fixed by $B$ |
| $1/4$ | $8$ | $-B$ is unipotent, $B\ne-1$ | fixed by $-B$ |
| $3/8$ | $16$ | elliptic, $t=\pm(8\sqrt2-10)$, infinite order | |
| all others | | hyperbolic | |

The rows $\frac12$ and $\frac38$ are used in Section 7. At $\frac38$, $t^2=228-160\sqrt2\approx1.7258<4$, so the eigenvalues of $B/\sqrt{\det B}$ have absolute value $1$. They are not roots of unity: for a root of unity $\lambda$ all conjugates of $(\lambda+\lambda^{-1})^2$ lie in $[0,4]$, but the conjugate $228+160\sqrt2$ does not. (That is the value of $t^2$ at $\frac18$.)

## 7. Almost all labels: proof of Theorem 6

In this section $\kappa_0$ and $\kappa_J(\nu)$ are lines, $p=\frac38\mathbf 1$ and $p'=\frac12\mathbf 1$ are points, and $M$, $M'$ are $2\times2$ matrices. $C$ is a constant that may change from line to line, and $C_\varepsilon$ depends on $\varepsilon$. Everything is a derivation, except Lemma 6 and the facts about $S$, $M$ and $M'$ at the beginning of Section 7.3, which use exact computations. $S^{\mathsf T}$ is the transpose of $S$, while $S^T$ is its power with exponent $T=16K$ (Section 7.3). $\mathbb T^3=\mathbb R^3/\mathbb Z^3$, and integrals over $\mathbb T^3$ are taken with Haar measure.

**The idea.** Follow the points $\nu S^J\mathbf 1$, $J=0,1,2,\dots$, on $\mathbb T^3$. Near the periodic point $p$ the matrices of (R1) turn by a fixed angle $\varphi_p$ per period, and $\varphi_p/\pi$ is irrational. Keep everything before and after a visit to $p$ and change only the number of turns. This gives a family of labels, and only few members of a family can satisfy the real condition $\hat c_w(\nu)=0$. Since $S$ is ergodic, what holds near $p$ carries over to all labels. Numbers enter at one place only: the influence of the changed past and future must be summable along typical orbits. For this one needs that the inverse matrix products grow, in the mean of a small power, by less than $\frac14\log\beta$ per level.

### 7.1 Real planes and two perturbation estimates

For $y\in\mathbb R^3$ let $\mathbf n(y)=(\sin\pi y_A,\sin\pi y_B,\sin\pi y_C)$, and for $y\notin\mathbb Z^3$ let $V_y=\{r\in\mathbb R^3:\mathbf n(y)\cdot r=0\}$. This is a real plane, and (R2) says $r(y)\in V_y$. The addition theorem gives, for all $y$ and $r$,
$$\mathbf n(y)\cdot C(Sy)r=\cos(\pi y_A)\;\mathbf n(Sy)\cdot r,\qquad\det C(Sy)=\cos\pi y_A .$$
So $C(Sy)$ maps $V_{Sy}$ into $V_y$ and multiplies areas by $|\mathbf n(y)|/|\mathbf n(Sy)|$ (if $\cos\pi y_A=0$, by continuity). Put
$$D_l(y)=C(Sy)C(S^2y)\cdots C(S^ly):\ V_{S^ly}\to V_y,\qquad A_l(y)=\mathbf S(S^{l-1}y)\cdots\mathbf S(Sy)\,\mathbf S(y),\qquad\mathcal N_l(y)=\|A_l(y)^{-1}\|_F,$$
where $\|\cdot\|_F$ is the Frobenius norm. The computation in Section 5.2 holds for every $y\in\mathbb R^3$: if $r\in V_{S^ly}$ and $\Phi_a=e(-\frac12(S^ly)_a)r_a$, then up to a common phase the vector $A_l(y)^{\mathsf T}\Phi$ has the components $e(-\frac12y_a)(D_l(y)r)_a$. So $|D_l(y)r|=|A_l(y)^{\mathsf T}\Phi|$. For maps between planes, the norm is the area factor times the norm of the inverse. Hence

$$\|D_l(y)^{-1}\|\le\mathcal N_l(y),\qquad\|D_l(y)\|\le\frac{|\mathbf n(y)|}{|\mathbf n(S^ly)|}\,\mathcal N_l(y). \tag{5}$$

The ratio $|\mathbf n(Sy)|/|\mathbf n(y)|$ is bounded above and below: $b(y)=(e(y_a)-1)_a$ satisfies $b(Sy)=\mathbf S(y)b(y)$ and $|b|=2|\mathbf n|$, and $\mathbf S(y)^{\pm1}$ is bounded.

*Representatives.* For $m\in\mathbb Z^3$ let $E_m$ be the diagonal matrix with entries $(-1)^{m_a}$. If $y$ is replaced by $y+m$, then $V_y$ becomes $E_mV_y$, and $D_l(y)$ becomes $\pm E_m\,D_l(y)\,E_{S^lm}$. So lengths and angles depend only on the class of $y$ in $\mathbb T^3$. When two points of $\mathbb T^3$ are compared, representatives close to each other are taken, and the signs are not mentioned again.

*Neighbouring planes.* For $y,y'\notin\mathbb Z^3$ let $\iota:V_y\to V_{y'}$ be the rotation of $\mathbb R^3$ with the smallest angle that takes $V_y$ to $V_{y'}$. Comparing the normals gives $\|\iota-1\|\le C|y-y'|/\max(|\mathbf n(y)|,|\mathbf n(y')|)$. Angles between directions in $V_y$ and in $V_{y'}$ are measured after applying $\iota$. Let $d_i=|S^iy-S^iy'|$. Since $C(\cdot)$ is Lipschitz and $d_{i+1}\le Cd_i$, one step satisfies
$$\bigl\|\iota\,C(S^{i+1}y)-C(S^{i+1}y')\,\iota\bigr\|\le\frac{C\,d_i}{\max(|\mathbf n(S^iy)|,|\mathbf n(S^iy')|)}\qquad\text{on }V_{S^{i+1}y}, \tag{*}$$
and the same bound holds for the inverse maps.

- **Future.** Let $\phi\in V_{S^ly}$ and $\phi'\in V_{S^ly'}$ be unit vectors. The angle between $D_l(y)\phi$ and $D_l(y')\phi'$ is at most
$$C\sum_{i<l}\frac{d_i\,\mathcal N_i(y')\,\mathcal N_{i+1}(y)}{|\mathbf n(S^{i+1}y)|\,|\mathbf n(S^iy')|}+C\,\frac{\mathcal N_l(y')\,\mathcal N_l(y)}{|\mathbf n(S^ly')|}\,|\iota\phi-\phi'| . \tag{6}$$
- **Past.** Let $V_y=V_{y'}$ and let $\kappa_0$ be a line in this plane. The angle between $D_l(y)^{-1}\kappa_0$ and $D_l(y')^{-1}\kappa_0$ is at most
$$\frac C{|\mathbf n(S^ly)|}\sum_{i<l}d_i\,\mathcal N_{l-i-1}(S^{i+1}y')\,\mathcal N_{l-i}(S^iy) . \tag{7}$$

*Proof.* The angle between two vectors $u,v$ is at most $\frac\pi2|u-v|/|u|$ if they are regarded as directions without sign. For (6) write $D_l(y)=D_i(y)Q_i$. Then
$$\iota D_l(y)\phi-D_l(y')\phi'=\sum_{i<l}D_i(y')\bigl(\iota\,C(S^{i+1}y)-C(S^{i+1}y')\,\iota\bigr)Q_{i+1}\phi+D_l(y')(\iota\phi-\phi').$$
By (5), $|Q_{i+1}\phi|=|D_{i+1}(y)^{-1}D_l(y)\phi|\le\mathcal N_{i+1}(y)\,|D_l(y)\phi|$, $\|D_i(y')\|\le C\mathcal N_i(y')/|\mathbf n(S^iy')|$, and $1=|\phi|\le\mathcal N_l(y)\,|D_l(y)\phi|$. Insert $(*)$ and divide by $|D_l(y)\phi|$.

For (7) let $\phi\in\kappa_0$ be a unit vector, $\psi_i=D_i(y)^{-1}\phi$, and let $F_i$, $F_i'$ be the inverses of $C(S^{i+1}y)$, $C(S^{i+1}y')$ on the planes. Then
$$\iota\psi_l-D_l(y')^{-1}\phi=\sum_{i<l}D_{l-i-1}(S^{i+1}y')^{-1}\,(\iota F_i-F_i'\iota)\,\psi_i,\qquad\psi_i=D_{l-i}(S^iy)\,\psi_l .$$
By (5) the first factor is at most $\mathcal N_{l-i-1}(S^{i+1}y')$, and $|\psi_i|\le\frac{|\mathbf n(S^iy)|}{|\mathbf n(S^ly)|}\mathcal N_{l-i}(S^iy)\,|\psi_l|$. By $(*)$ the middle factor is at most $Cd_i/|\mathbf n(S^iy)|$, and $|\mathbf n(S^iy)|$ cancels. $\square$

(5) and the real structure were checked at random points (floating point, `density-lemmas.py`), and (5), (6), (7) by a second program (floating point, `second-reader-sampling.py`).

### 7.2 Past and future of a label

Let $\nu$ be a label, $y=\nu\mathbf 1-m$, and let $w$ be a real weight whose entries are not all equal. The plane $V_{\nu\mathbf 1}=\{r:r_A+r_B+r_C=0\}$ is the same for all $\nu$. In it, $\kappa_0=\{r\in V_{\nu\mathbf 1}:w\cdot r=0\}$ is a line, because $w$ is not a multiple of $\mathbf 1$. By Section 5.2, $\hat c_w(\nu)=0$ means $R\in\kappa_0$. By (R1), $r(y)=\beta^{-J}D_J(y)\,r(S^Jy)$. Let
$$\omega_J(\nu)=\nu S^J\mathbf 1\equiv S^Jy\pmod{\mathbb Z^3},\qquad\kappa_J(\nu)=D_J(\nu\mathbf 1)^{-1}\kappa_0\subset V_{\omega_J(\nu)} .$$
Then for every $J$
$$\hat c_w(\nu)=0\iff r(S^Jy)\in\kappa_J(\nu).$$
Here $S^Jy$ and $\nu S^J\mathbf 1$ are two representatives of the same point of $\mathbb T^3$, and $r(S^Jy)$ is read after multiplication by $E_{S^Jm}$. The line $\kappa_J(\nu)$ depends on $\nu$ and $J$ only (the *past*), and $r(S^Jy)$ depends on the point $S^Jy\in E^s$ only (the *future*). The weight enters through the line $\kappa_0$ and nowhere else.

### 7.3 Families of labels

**Two periodic points.** $S^{16}\equiv1$ modulo $8$ and $S^4\equiv1$ modulo $2$ (exact computation, `second-reader-exact-orbits.py`). So $S^{16}$ fixes $p=\frac38\mathbf 1$ and $p'=\frac12\mathbf 1$ on $\mathbb T^3$. Let $M=D_{16}(p)$ and $M'=D_{16}(p')$, regarded as maps of $V_p$ and $V_{p'}$ into themselves. They are real and preserve area. $V_p$ and $V_{p'}$ are the plane $r_A+r_B+r_C=0$, which is dual to $\mathbb C^3/\mathbb C\mathbf 1$. So $(\operatorname{tr}M)^2/\det M$ is the number $t^2$ of Section 6.5. At $p$ it is $228-160\sqrt2\in(0,4)$. Hence $\det M=1$, and in suitable coordinates $M$ is a rotation by an angle $\varphi_p$ with $4\cos^2\varphi_p=228-160\sqrt2$, where $\varphi_p/\pi$ is irrational. At $p'$ the matrix for four steps is a shear up to sign, so $M'=\pm(1+P)$ with $P\ne0$, $P^2=0$.

**An orbit from $p$ to $p'$.** Let $h=p+\frac18G=p'+\frac18(G-\mathbf 1)$. Since $G$ is stretched and $G-\mathbf 1\in E^s$ is contracted, $S^{-n}h$ approaches the orbit of $p$ and $S^nh$ approaches the orbit of $p'$, both exponentially fast. $h$ is not rational, because $G$ is an eigenvector of an integer matrix for an irrational eigenvalue. So no point of the orbit of $h$ is $0$ in $\mathbb T^3$. It accumulates only at the orbits of $p$ and $p'$, which do not contain $0$. Hence $|\mathbf n(S^nh)|\ge c>0$ for all $n\in\mathbb Z$.

**The sets $U_k$.** Fix a small $\varepsilon>0$ and a positive integer $K$. Let $k+k'=K$, $T=16K$. For $s\in E^s$ with $|s|<\varepsilon$ and $|u'|\le\varepsilon$ let
$$\omega=p+s+uG,\qquad u=\beta^{-16k}\bigl(\tfrac18+\beta^{-16k'}u'\bigr).$$
Modulo $\mathbb Z^3$ one has $S^{16k}\omega=h+S^{16k}s+\beta^{-16k'}u'G$ and
$$S^T\omega=p'+s'+u'G,\qquad s'=\tfrac18S^{16k'}(G-\mathbf 1)+S^Ts,\qquad|s'|\le C\beta^{-8k'} .$$
So the orbit of $\omega$ first makes $k$ turns near $p$ and then $k'$ turns near $p'$. Let $U_k\subset\mathbb T^3$ be the set of these $\omega$. For small $\varepsilon$ the parameters $(s,u')$ are determined by $\omega$. The interval of $u$ has the length $2\varepsilon\beta^{-16K}$, so the Haar measure $h_K>0$ of $U_k$ does not depend on $k$.

**Lemma 4.** There are an invertible linear map $\mathsf X:V_{p'}\to V_p$ that does not depend on $k,k',s,u'$, and invertible maps $\mathsf H_s:V_p\to V_{p+s}$ and $\mathsf H'_{u'}:V_{p'+u'G}\to V_{p'}$, bounded together with their inverses, such that after identifying neighbouring planes
$$D_T(\omega)=\mathsf H_s\,M^k\,\mathsf X\,M'^{\,k'}\,\mathsf H'_{u'}+O\bigl(K^{c}\beta^{-4\min(k,k')}\bigr)$$
with a fixed exponent $c$, whose value does not matter. $\mathsf H_s$ is a Lipschitz function of $s$.

*Proof.* Let $i_1=\lfloor k/2\rfloor$ and $i_2=\lceil k'/2\rceil$. Cut the $T$ steps after $16i_1$, $16k$ and $16(k+i_2)$ steps. On the four pieces compare the orbit of $\omega$ with the orbit of $p+s$, with the orbit of $h$ up to time $0$, with the orbit of $h$ from time $0$ on, and with the backward orbit of $p'+u'G$ that ends at time $0$. After $j$ steps the distances are $O(\beta^{j-16k})$ on the first piece and $O(\beta^{-j/2}+\beta^{j-16K})$ on the second. With $j'=j-16k$ they are $O(\beta^{-8k-j'/2}+\beta^{j'-16k'})$ on the third and $O(\beta^{-j'/2})$ on the fourth. On each piece the sum of the distances is $O(\beta^{-4\min(k,k')})$.

Along the comparison orbits the products have limits: $D_{16i}(p+s)M^{-i}\to\mathsf H_s$ with error $O(\beta^{-8i})$, because $S^{16i}(p+s)$ tends to $p$ at this rate and $M^{\pm i}$ is bounded. In the same way $M^{-i}D_{16i}(S^{-16i}h)\to\mathsf X_1$ with error $O(\beta^{-16i})$. Since $|M'^{\pm i}|=O(i)$, also $D_{16i}(h)M'^{-i}\to\mathsf X_2$ with error $O(i^2\beta^{-8i})$, and $M'^{-i}D_{16i}(S^{-16i}(p'+u'G))\to\mathsf H'_{u'}$ with error $O(i^2\beta^{-16i})$. The area factors converge to ratios of values of $|\mathbf n|$ at points away from $0$. So the limits are invertible with bounded inverses. Put $\mathsf X=\mathsf X_1\mathsf X_2$.

All partial products along the comparison orbits are bounded by a power of $K$. So replacing the orbit of $\omega$ by the four comparison orbits, and then the products by their limits, costs $O(K^c\beta^{-4\min(k,k')})$. The lemma is used only for $k,k'\ge K_0$ and $K=2K_0+L$ with $L$ fixed, where $K^c\beta^{-4K_0}$ is bounded. Counting the powers of $K$ gives $c=4$ here and $c=5$ in Lemma 5. Two values of $s$ give orbits of $p+s$ whose distance decreases like $\beta^{-j/2}$, which gives the Lipschitz bound. $\square$

**Which labels belong to $U_k$.** Let $J\ge1$, and let $\nu$ be a label with $\omega_J(\nu)\in U_k$. Then
$$\nu S^J\mathbf 1=q+p+s+uG,\qquad z:=S^{J+T}y=q'+p'+s'+u'G,\qquad q,q'\in\mathbb Z^3 .$$
Apply $f$. Since $f\cdot S^J\mathbf 1=\beta^J$, $f\cdot s=f\cdot s'=0$ and $z\in E^s$,
$$\nu=\beta^{-J}\bigl(f\cdot(p+q)+u\bigr),\qquad u'=-f\cdot(p'+q') . \tag{8}$$
Conversely let $q$, $q'$ and $k$ be given. (8) defines $u'$, $u$, $\nu$, and $s=\nu S^J\mathbf 1-q-p-uG\in E^s$. If $|u'|\le\varepsilon$, $|s|<\varepsilon$ and $0<\nu<1$, then $\nu$ is a label: $z=q'+p'+s'+u'G$ lies in $E^s$ and differs from $\nu S^{J+T}\mathbf 1$ by an integer vector, so $S^{-J-T}z=\nu\mathbf 1-m$ with $m\in\mathbb Z^3$ and $f\cdot m=\nu$.

Let $s_q=\beta^{-J}f\cdot(p+q)\,S^J\mathbf 1-(p+q)$, and let $z_{q'}=p'+q'+u'G$ be the projection of $p'+q'$ to $E^s$ along $G$. Then $s=s_q+u(\beta^{-J}S^J\mathbf 1-G)$ and $z=z_{q'}+s'$. Define
$$\mathrm{Past}_J=\{q:\ 0<f\cdot(p+q)<\beta^J,\ |s_q|<\varepsilon\},\qquad\mathrm{Fut}_{J+T}=\{q':\ |f\cdot(p'+q')|\le\varepsilon,\ S^{-J-T}z_{q'}\in\text{box}\},$$
where the box is $\{y\in E^s:|y_C-y_A|\le R,\ |y_C-y_B|\le R\}$, that is $|a|,|b|\le R$. The terms $u(\beta^{-J}S^J\mathbf 1-G)=O(\beta^{-3J/2})$ and $s'=O(1)$ matter only near the boundaries of these conditions. So for each $k$ the labels in the box with $\omega_J(\nu)\in U_k$ correspond one to one to the pairs $(q,q')\in\mathrm{Past}_J\times\mathrm{Fut}_{J+T}$, except for a proportion that tends to $0$ as $J\to\infty$ and $R\beta^{-J/2}\to\infty$, uniformly in $k$. **This product set does not depend on $k$.**

*A test* (floating point, `density-family.py`). For four pairs $(q,q')$ with $|m|$ between $10^{44}$ and $10^{45}$, and with $K=16$ and $k=3,\dots,12$, the real numbers in (R3) satisfy, up to $10^{-7}$ of their maximum, the recursion with the characteristic polynomial $(t^2\mp2\cos\varphi_p\,t+1)^2$ that Lemma 4 predicts.

### 7.4 Few zeros in a good family

Let $K=2K_0+L$ and let $k$ run through $K_0,\dots,K_0+L-1$, so $k$ and $k'$ are at least $K_0$. A pair $(q,q')$ gives a family of $L$ labels $\nu_k$. Take the label with $k=K_0$ as reference. The pair is called *good* if for all these $k$ the line $\kappa_J(\nu_k)$ and the direction of $r(S^{J+T}y_k)$ form angles of at most $\beta^{-4K_0}$ with those of the reference label.

**Lemma 5.** For every $\vartheta>0$ there are $L$ and $K_1$ such that for $K_0\ge K_1$ and all sufficiently large $J$, every good pair has at most $\vartheta L$ values of $k$ with $\hat c_w(\nu_k)=0$. $L$, $K_1$ and the lower bound for $J$ do not depend on $w$.

*Proof.* Let $\hat c_w(\nu_k)=0$. By Section 7.2, $r(S^Jy_k)\in\kappa_J(\nu_k)$, and $r(S^Jy_k)$ is a multiple of $D_T(\omega_J(\nu_k))\,r(S^{J+T}y_k)$. Use Lemma 4. Here $|M'^{\,k'}v|\ge c_0|v|/K$ and $M'^{\,k'}$ enlarges angles at most by a factor $CK^2$. The number $u'$ is the same for all $k$, and $s$ changes by $O(\beta^{-3J/2})$ only, which changes $\mathsf H_s$ by the same order. So for large $J$ there are a fixed line $\kappa_*=\mathsf H_s^{-1}\kappa_{\rm ref}\subset V_p$ and a fixed unit vector $v_*\in V_{p'}$, proportional to $\mathsf H'_{u'}r_{\rm ref}$, such that the angle between $\kappa_*$ and $M^k\mathsf XM'^{\,K-k}v_*$ is at most $\epsilon=CK^{c}\beta^{-4K_0}$.

Let $\mathbb Re$ be the image of $P$. Up to sign, $M'^{\,j}v_*=v_*+jPv_*$. Its angle with $e$ is $0$ for all $j$, or it is at most $C/|j-j_*|$, where $j_*$ depends on $v_*$. So for given $\eta>0$, all but at most $C/\eta+1$ values of $k$ have the property that $M'^{\,K-k}v_*$ forms an angle less than $\eta$ with $e$. For these $k$ the angle between $M^k\mathsf Xe$ and $\kappa_*$ is at most $C(\eta+\epsilon)$. In coordinates in which $M$ is a rotation this says that $k\varphi_p$ modulo $\pi$ lies in an arc of length $C(\eta+\epsilon)$. Since $\varphi_p/\pi$ is irrational, at most $C(\eta+\epsilon)L+o(L)$ of $L$ consecutive integers $k$ have this property, uniformly in the position of the arc. First choose $\eta$, then $L$, then $K_1$. $\square$

### 7.5 Few pairs are bad

**Lemma 6** (derivation; exact computation, `density-cert.py`). For each row of the table there is a trigonometric polynomial $v\ge|P_c|^{-2\gamma/(2-\gamma)}$ with non-negative coefficients such that for all $l$
$$\int_{\mathbb T^3}\mathcal N_l^2\le C\,1.4^l,\qquad\int_{\mathbb T^3}\mathcal N_l(\omega)^2\prod_{t<l}|P_c(S^t\omega)|^2\,d\omega\le C\varrho^l,\qquad\int_{\mathbb T^3}\prod_{t<l}v(S^t\omega)\,d\omega\le C\varkappa^l,$$
and $\Lambda:=\varrho^{\gamma/2}\varkappa^{1-\gamma/2}<\beta^{\gamma/4}$, that is, $\frac1\gamma\log\Lambda<\frac14\log\beta=0.1523444658\ldots$

| Row | $P_c(\omega)$ | $\gamma$ | $\varrho$ | $\varkappa$ | $\frac1\gamma\log\Lambda$ |
| :--- | :--- | ---: | ---: | ---: | ---: |
| narrow | $1-\frac4{25}e(\omega_C)$ | $\frac1{16}$ | $1.352$ | $1.0000314$ | $<0.15128$ |
| wide | $1-\frac{17}{100}e(\omega_C)-\frac1{10}e(\omega_A+\omega_C)$ | $\frac1{64}$ | $1.343$ | $1.00000511$ | $<0.14778$ |

Either row is enough. One of them is fixed from now on. (The programs call $\gamma$ `p` or `p0`.)

*Proof.* The three integrands are trigonometric polynomials. Multiply out $A_l^{-1}=\mathbf S(\omega)^{-1}\mathbf S(S\omega)^{-1}\cdots$ level by level. Going down one level replaces a frequency $q\in\mathbb Z^3$ by $S^{\mathsf T}q$ plus a bounded shift, and the integral collects the paths of frequencies that start at $0$ and end at $0$. $S^{\mathsf T}$ expands one direction and contracts two. So such paths stay in a finite set, and each integral is an entry, or a sum of entries, of the $l$-th power of one finite matrix. For the first two integrals the matrix acts on triples $(q,i,j)$, where $i,j$ are indices of components. After the symmetry $(q,i,j)\leftrightarrow(-q,j,i)$ its size is $4$ for the first integral, and $169$ (narrow) or $463$ (wide) for the second. The program finds a rational matrix $H>0$ with $\varrho^2H-\mathsf T^{\mathsf T}H\mathsf T>0$. Both inequalities are proved by an $LDL^{\mathsf T}$ decomposition in ball arithmetic. This bounds the norm of $\mathsf T^l$ by $C\varrho^l$.

For $v$ write $P_c=1-\sum_ic_ie(n_i\cdot\omega)$ with $c_i>0$ and $\sum c_i<1$. The binomial series shows that all Fourier coefficients of $|P_c|^{-2\gamma/(2-\gamma)}$ are non-negative and that their sum is $(1-\sum c_i)^{-2\gamma/(2-\gamma)}$. Let $v$ consist of the terms of low degree plus the constant "total minus sum of the kept coefficients". Then $v\ge|P_c|^{-2\gamma/(2-\gamma)}$. The matrix for the third integral has non-negative entries ($2645$ frequencies in the narrow row, $20951$ in the wide row), and one positive test vector bounds its growth. $\square$

The second moment alone is not enough. The growth of $\int\mathcal N_l^2$ is about $1.39534$ per level (floating point), which gives $\frac12\log1.39534=0.1666$ instead of a number below $0.1523$. The weight $|P_c|^2$ closes this gap. The typical growth, that is the Lyapunov exponent, is about $0.109$ per level (floating point, from the change between $160$ and $320$ levels in `density-growth.py`).

**Lemma 7 (sampling).** Let $g\ge0$ be one of the integrands of Lemma 6 for $l$ levels.

- (a) Let $l\le J$, $J\ge J_0(\varepsilon)$ and let $x_0\in\mathbb R^3$. The mean of $g(S^{-l}(x_0+s_q))$ over $q\in\mathrm{Past}_J$ is at most $C_\varepsilon\int g$.
- (b) Let $\beta^l\le C_1\,\#\mathrm{Fut}_{J+T}$. For fixed $q$ and $k$ the mean of $g(p'+s'+u'G)$ over $q'\in\mathrm{Fut}_{J+T}$ is at most $C_\varepsilon\int g$, where $C_\varepsilon$ also depends on $C_1$.

*Proof.* A frequency $n$ of $g$ is a sum $\sum_{t<l}(S^{\mathsf T})^td_t$ with bounded integer vectors $d_t$. So $|n\cdot G|\le C\beta^l$, and $|n\cdot s|\le C|s|$ for $s\in E^s$.

(a) The function $s\mapsto g(S^{-l}(x_0+s))$ on $E^s$ has the frequencies $n'=(S^{\mathsf T})^{-l}n$. Restricted to $E^s$ they are $O(\beta^{l/2})$, and $|n'\cdot G|\le C$. *The points $s_q$ are separated:* for $q_1\ne q_2$ in $\mathrm{Past}_J$,
$$s_{q_1}-s_{q_2}=S^J\bigl((f\cdot m)\mathbf 1-m\bigr),\qquad m=S^{-J}(q_1-q_2)\in\mathbb Z^3\setminus\{0\},\qquad|f\cdot m|<1 .$$
The vector $(f\cdot m)\mathbf 1-m$ is not zero. Otherwise $f\cdot m$ would be an integer, hence $0$, and then $m=0$. Only finitely many such vectors have length at most $1$, so their lengths are bounded below. Therefore different points $s_q$ have distance at least $c\beta^{-J/2}$.

A non-negative function on the plane with frequencies up to $B$, summed over points with mutual distance at least $\delta$ in a bounded disc, gives at most $C(B+1/\delta)^2$ times its integral against a weight that decreases faster than any given power. With $B=O(\beta^{l/2})$ and $1/\delta=O(\beta^{J/2})$ the factor is $O(\beta^J)$. The weight can be replaced by a larger non-negative kernel $\mathcal K$ whose Fourier transform has compact support, for example a product of sums of two shifted powers of $\sin t/t$. In $\int g(S^{-l}(x_0+s))\,\mathcal K(s)\,ds$ only those $n'$ contribute whose restriction to $E^s$ is bounded. Since $n'\cdot G$ is bounded as well, these are finitely many integer vectors, and their number does not depend on $l$. Because $g\ge0$, each Fourier coefficient of $g$ is at most $\int g$ in absolute value. So the integral is at most $C\int g$. Finally $\#\mathrm{Past}_J\ge c_\varepsilon\beta^J$ for large $J$: it is the number of times the closed curve $\nu\mapsto\nu S^J\mathbf 1$, $0<\nu<1$, crosses a small disc parallel to $E^s$ at $p$, and these curves become equidistributed as $J\to\infty$.

(b) Here the variable is the number $u'$. The vector $s'$ depends on $u'$ only through a tiny affine term, which does not affect the argument. The frequencies are $O(\beta^l)$. *The points $u'$ are separated:* for $q_1'\ne q_2'$ the difference is $f\cdot\Delta$ with $\Delta\in\mathbb Z^3\setminus\{0\}$. $f\cdot\Delta$ is a nonzero element of $\mathbb Z[\beta]$, so its norm is at least $1$ in absolute value: $|f\cdot\Delta|\,|f_\alpha\cdot\Delta|^2\ge1$ with $f_\alpha=(\alpha^{-1},\alpha^{-2},\alpha^{-3})$. Since $f_\alpha\cdot G=0$, $|f_\alpha\cdot\Delta|$ is comparable to the length of the projection of $\Delta$ to $E^s$ along $G$, which is at most $C\bar R$ with $\bar R=R\beta^{-(J+T)/2}$. So the distance is at least $c\,\bar R^{-2}$, and $\#\mathrm{Fut}_{J+T}$ is between $c_\varepsilon\bar R^2$ and $C\bar R^2$. The rest is the same as in (a), in one dimension. The frequencies that remain are bounded in the direction $G$, and in the directions of $E^s$ all frequencies of $g$ are bounded. $\square$

**Lemma 8.** Let $\varepsilon$ and $L$ be fixed. As $K_0\to\infty$, the proportion of pairs in $\mathrm{Past}_J\times\mathrm{Fut}_{J+T}$ that are not good tends to zero, uniformly for all sufficiently large $J$ and $\#\mathrm{Fut}_{J+T}$ (how large may depend on $K_0$) and uniformly in $w$.

*Proof. The past.* Fix $q'$ and $k$, and let $\nu$ and $\nu^0$ be the labels for $k$ and for $K_0$. By (8), $|\nu-\nu^0|\le C\beta^{-J-16K_0}$, so $d_i\le C\beta^{-(J-i)-16K_0}$ for the orbits of $\nu\mathbf 1$ and $\nu^0\mathbf 1$. Apply (7) with $l=J$. The point $\omega_J(\nu)$ is near $p$, so $|\mathbf n|$ is bounded below there. The angle between $\kappa_J(\nu)$ and $\kappa_J(\nu^0)$ is at most
$$C\beta^{-16K_0}\sum_{l=1}^J\beta^{-l}\Bigl(\mathcal N_{l-1}\bigl(S^{-(l-1)}\omega_J(\nu^0)\bigr)^2+\mathcal N_l\bigl(S^{-l}\omega_J(\nu)\bigr)^2\Bigr).$$
$\omega_J(\nu)=p+uG+u(\beta^{-J}S^J\mathbf 1-G)+s_q$, and $u$ is fixed. By Lemma 7(a) and the first bound of Lemma 6 the mean over $q$ is at most $C_\varepsilon\beta^{-16K_0}\sum_l(1.4/\beta)^l=C_\varepsilon'\beta^{-16K_0}$. By Markov's inequality the angle exceeds $\beta^{-4K_0}$ only for a proportion $C_\varepsilon'\beta^{-12K_0}$ of the $q$. Add this up over the $L$ values of $k$.

*The future.* Fix $q$ and $k$, and let $z,z^0\in E^s$ be the points $S^{J+T}y$ for $k$ and for $K_0$. Then $|z-z^0|\le C\beta^{-8K_0}$ and $d_i\le C\beta^{-8K_0-i/2}$. Use (6) down to the first level $l$ at which $S^lz$ lies in a fixed annulus around $0$ in $E^s$. (The $q'$ for which $z$ is already closer to $0$ are bounded in number and can be ignored.) Then $\beta^l\le C|z|^2\le C_\varepsilon\,\#\mathrm{Fut}_{J+T}$. The function $r$ is real analytic and has no zero, and $E^s$ contains no integer point except $0$. So on the annulus the direction of $r$ is a Lipschitz function and $|\mathbf n|$ is bounded below. Hence the last term of (6) has the same form as the terms of the sum.

*Orbits that come close to integer points.* Let $\zeta>0$ and $\epsilon_1>0$. The proportion of the $q'$ for which $|\mathbf n(S^iz)|<\zeta e^{-\epsilon_1i}$ for some $i\le l+1$, or the same for $z^0$, is at most $C_\varepsilon(\zeta+\zeta^2+\zeta^3/\epsilon_1)+o(1)$. To see this, let $\eta_i=C\zeta e^{-\epsilon_1i}$. As $u'$ runs through $[-\varepsilon,\varepsilon]$, $S^iz$ runs modulo $\mathbb Z^3$ along a segment of length about $2\varepsilon\beta^i$ in the direction $G$. If the segment passes two different integer points within the distance $\eta_i$, their difference $\Delta$ has a projection to $E^s$ of length at most $C\eta_i$. Since $|f\cdot\Delta|\,|f_\alpha\cdot\Delta|^2\ge1$, these two points are at least $c\,\eta_i^{-2}$ apart in the direction $G$. So the segment passes at most $C(1+\eta_i^2\beta^i)$ integer points. Each of them accounts for an interval of $u'$ of length at most $C\eta_i\beta^{-i}$. By the separation in the proof of Lemma 7(b) this interval contains at most $1+C\eta_i\beta^{-i}\bar R^2$ of the points $u'$. Multiply, add up over $i$ with $\beta^i\le C\bar R^2$, and divide by $\#\mathrm{Fut}_{J+T}\ge c_\varepsilon\bar R^2$.

For all other $q'$, (6) bounds the angle between the directions of $r(z)$ and $r(z^0)$ by
$$C\beta^{-8K_0}\zeta^{-2}\sum_i\beta^{-i/2}e^{2\epsilon_1(i+1)}\mathcal N_i(z^0)\,\mathcal N_{i+1}(z) .$$
Take the power $\frac\gamma2$ and use $(\sum x_i)^{\gamma/2}\le\sum x_i^{\gamma/2}$ and $(ab)^{\gamma/2}\le a^\gamma+b^\gamma$. The result is at most
$$C\beta^{-4K_0\gamma}\zeta^{-\gamma}\sum_i\beta^{-i\gamma/4}e^{\epsilon_1\gamma(i+1)}\bigl(\mathcal N_i(z^0)^\gamma+\mathcal N_{i+1}(z)^\gamma\bigr).$$
Let $\langle\cdot\rangle$ be the mean over $q'\in\mathrm{Fut}_{J+T}$, and $\Pi_i=\prod_{t<i}|P_c(S^t\,\cdot)|^2$. By Hölder's inequality, Lemma 7(b) and Lemma 6,
$$\langle\mathcal N_i^\gamma\rangle=\bigl\langle(\mathcal N_i^2\Pi_i)^{\gamma/2}\,\Pi_i^{-\gamma/2}\bigr\rangle\le\langle\mathcal N_i^2\Pi_i\rangle^{\gamma/2}\,\bigl\langle\Pi_i^{-\gamma/(2-\gamma)}\bigr\rangle^{1-\gamma/2}\le C_\varepsilon\,\varrho^{i\gamma/2}\varkappa^{i(1-\gamma/2)}=C_\varepsilon\Lambda^i .$$
Since $\Lambda<\beta^{\gamma/4}$, the series converges if $\epsilon_1$ is small enough. By Markov's inequality the angle exceeds $\beta^{-4K_0}$ at most for a proportion $C_{\varepsilon,\zeta}\,\beta^{-2K_0\gamma}$ of these $q'$. Add this up over the $L$ values of $k$. First let $K_0\to\infty$, then $\zeta\to0$. The constants do not depend on $\kappa_0$, hence not on $w$. $\square$

### 7.6 End of the proof

Suppose that the theorem is false. Then there are $\delta>0$, $R_i\to\infty$ and weights $w_i$ such that, after passing to a subsequence, the proportion of labels with $\hat c_{w_i}(\nu)=0$ among all labels with $|a|,|b|\le R_i$ tends to $\delta$. Let $n_i=2\log_\beta R_i$ and $\mathcal J_i=[\frac{n_i}4,\frac{n_i}2]\cap\mathbb Z$. For $U\subset\mathbb T^3$ let
$$\mu_i(U)=\frac1{\#\mathcal J_i}\sum_{J\in\mathcal J_i}\operatorname{Prob}\bigl(\hat c_{w_i}(\nu)=0\ \text{and}\ \omega_J(\nu)\in U\bigr),$$
where $\nu$ is uniformly distributed over the labels of the box.

*Equidistribution.* Let $n\in\mathbb Z^3\setminus\{0\}$. The integer $t=n\cdot S^J\mathbf 1$ is not $0$ for large $J$, and $|t|\le C\beta^J\le CR_i$. The mean of $e(n\cdot\omega_J(\nu))=e(\nu t)$ over the box is a product of two geometric means, one for $t\beta^{-1}$ and one for $t\beta^{-2}$. Let $\delta_t$ be the larger of the distances of $t\beta^{-1}$ and $t\beta^{-2}$ from the integers. The integer vector closest to $t(1,\beta^{-1},\beta^{-2})$ is $O(\delta_t)$ away from an eigenvector of $S^{\mathsf T}$ for $\beta$. The norm argument of Lemma 7(b), applied to $S^{\mathsf T}$, gives $|t|\,\delta_t^2\ge c$. So the mean is $O\bigl(1/(R_i\delta_t)\bigr)=O(R_i^{-1/2})$. Hence without the condition $\hat c_{w_i}(\nu)=0$ the measures $\mu_i$ converge weakly to Haar measure.

So every weak limit $\mu$ of the $\mu_i$ is at most Haar measure, and its total mass is $\delta$. Since $\omega_{J+1}=S\omega_J$ and $\#\mathcal J_i\to\infty$, $\mu$ is invariant under $S$. $S$ is ergodic for Haar measure, because no eigenvalue of $S$ is a root of unity. Therefore $\mu=\delta\cdot$Haar. The boundary of $U_k$ has measure $0$, so $\mu_i(U_k)\to\delta h_K$ for every $k$.

On the other hand let $\vartheta>0$, choose $L$ and then $K_0$ by Lemmas 5 and 8 such that at most a proportion $\vartheta$ of the pairs is not good. For every $J\in\mathcal J_i$ the labels of the box with $\omega_J(\nu)\in U_k$ correspond, up to a proportion $o(1)$, to the same product set for all $k$. The number of its elements divided by the number of labels in the box tends to $h_K$. In a good pair at most $\vartheta L$ of the $L$ labels have $\hat c_{w_i}=0$, and in any other pair at most $L$. Hence
$$\delta\,L\,h_K=\lim_{i\to\infty}\sum_{k=K_0}^{K_0+L-1}\mu_i(U_k)\le(\vartheta L+\vartheta L)\,h_K .$$
So $\delta\le2\vartheta$ for every $\vartheta>0$, a contradiction. This proves Theorem 6. $\square$

### 7.7 Remarks

1. The proof gives no rate of convergence, and it does not say which labels satisfy $\hat c(\nu)\ne0$. It complements Sections 4 and 6, which treat explicit labels.
2. The proof is uniform in the weight. For a suitable weight a given label does have $\hat c_w(\nu)=0$ (Section 5.2). So no argument of this kind can show that a particular weight has no exceptional label at all. For that one would have to use arithmetic properties of $(2,1,0)$.
3. By Theorem 1, for a set of labels of density one there is a gap with IDS $\nu$ once $\rho$ is close enough to $1$. The threshold depends on the label.

## 8. What is not settled, and what was not checked

1. **It is not known whether $\hat c(\nu)\ne0$ for every label.** For a given label a finite computation can prove $\hat c(\nu)\ne0$, but no computation of the kind used here can prove $\hat c(\nu)=0$. For one label, $\hat c(\nu)=0$ is one real condition (Section 5.2). What is missing is an argument that excludes it for all labels at once.
2. Theorem 6 gives no rate of convergence and does not name possible exceptions. It does not say that they are finite in number.
3. The thresholds $x_0(\nu,\kappa)$ in Theorem 1 are not given explicitly. They depend on $\nu$, and no lower bound for them that holds for all labels is claimed. Nothing is said about smaller $\rho$: a gap that is open near $\rho=1$ might close at some smaller $\rho$ and open again.
4. If there is a label with $\hat c(\nu)=0$, the first order in $1-\rho$ does not decide whether there is a gap with this label. The second order was not studied.
5. Near $\frac13$ and $\frac14$ the vector $(2,1,0)$ is fixed by the matrices of Section 6.5. So the leading term that made Section 6 work may vanish there. Whether the statements of Section 6 have analogues at these points is not settled. Strings of labels that tend to $0$ or $1$ are not treated either.
6. No literature search was made. Whether some of these results, or the general question, are known is not checked.
7. Nothing has been formalized.
8. Lemma 6 was verified with two archived programs that use different criteria, and both use the ball-arithmetic library python-flint. A third reader proved its narrow row with the integers and fractions of the Python standard library only; that program is not archived (Section 9). The programs in C rely on IEEE arithmetic with rounding to nearest, two of them (`second-reader-full-scan.c` and `second-reader-all-strings.c`) also on 80-bit extended precision, and on the compiler options in Section 10. The error bounds assume these. With `-march=native` the compiler may fuse a multiplication and an addition in `second-reader-full-scan.c`. That removes a rounding and adds none, so the bounds there still hold.

## 9. Independent review

A second reader reviewed this work. The second reader re-derived the proofs of Theorems 1 to 6, and also of Theorem A and Lemma 6 of the bulk-gap note, and repeated the computations with separately written programs. No error was found that overturns a conclusion.

**What the second reader checked independently.** All programs in the table were written by the second reader and reuse none of the author's code.

| Subject | What the second reader did | Evidence |
| :--- | :--- | :--- |
| Theorem 1 | re-derived Sections 2 and 3. `second-reader-square-root.py` with `second-reader-count.c`: in $1600$ random cases and in $1920$ cases with rational data, of which $932$ meet a vanishing pivot, $n_{>E}(N)-\phi_N/\pi$ lies between $-0.36$ and $1.36$ (Lemma R). Level counts on a chain with $3\cdot10^7$ sites for the labels $(0,3)$ and $(-2,1)$, nine values of $\kappa$ and three values of $x$: at $x=2.5\cdot10^{-4}$ the difference between $(\mathrm{IDS}-\nu)/x$ and (iii) is at most $0.0121$ and $0.0031$ times $2\lvert\hat c(\nu)\rvert$ | derivation; floating point |
| Theorem 2(a), error analysis in Section 4.4 | re-derived the bound (4) and every item of the error analysis. `second_reader_chat.py` with `second_reader_fx.py`: enclosures of $\hat c(\nu)$ from integer fixed-point arithmetic with 384 bits and a separately derived tail bound | derivation; exact computation |
| Theorem 2(b) | `second-reader-full-scan.c` and `second-reader-full-scan.py`: a second scan of all labels in double precision, with separately derived error bounds. Of the $200\,020\,000$ labels of one half, $200\,019\,955$ are decided at once and the other $45$ with 384 bits. The smallest value is the same, and all $249$ labels with $\lvert\hat c\rvert<4\cdot10^{-14}$ are among the $304$ candidates of Section 4.4 | exact computation |
| Lemmas 1, 2, 3 | re-derived. `second-reader-lemmas.py`: the identities of Lemmas 1 and 2 as identities between Laurent polynomials; no exception at $200\,000$ random points for Lemma 2 and in $20\,000$ random products for Lemma 3 | derivation; exact computation; floating point |
| Theorems 3 and 4 | re-derived. `second-reader-strings.py`: rigorous values of $\beta^{4(M-1)}\lvert\hat c(\nu)\rvert$ for $M\le12$, all above the bound of Theorem 3 | derivation; exact computation |
| Theorem 5, the list of strings | `second-reader-strings.py`: enumerates the strings with another choice of representatives, by the size of $\mu'$. It finds the same $288$, $2887$ and $288\,569$ strings for $K=10^3,10^4,10^6$ | exact computation |
| Theorem 5, all labels | `second-reader-all-strings.c` and `second-reader-all-strings.py`: all $288\,569$ strings again, in 80-bit floating point with a running error bound, $M\le16$ one by one and $M\ge17$ together. Two strings remain, $(55,-183)$ and $(-213,-435)$, and are settled with 640 bits. The closest string is the same as in Section 6.4. In addition, `second-reader-strings.py` bounds $\hat c$ away from $0$ for the $3744$ labels with $M\le12$ in the $288$ strings for $K=10^3$, and for $1152$ mirror labels | exact computation |
| Section 6.5, periodic points of Section 7.3 | `second-reader-exact-orbits.py`: $S^4\equiv1$ modulo $2$, $S^{16}\equiv1$ modulo $8$, the exact values of $t^2$ at $\frac38$ and $\frac12$, and the type for all $q\le16$ | exact computation |
| Theorem 6 | re-derived Sections 7.1 to 7.6 | derivation |
| Lemma 6 | `second_reader_growth.py`: growth rates from the row sums of high powers of the matrices, instead of $LDL^{\mathsf T}$. Narrow row: below $1.4$ and $1.352$, $\varkappa\le1.0000384$, together $\frac1\gamma\log\Lambda\le0.15139$. `second-reader-wider-margin.py`: wide row, $\varrho=1.343$, together $\le0.14799$ | exact computation |
| (5), (6), (7), Lemmas 4, 7, 8 | `second-reader-sampling.py`: the ratios in (5) are at most $0.998$, and in (6) and (7) the angle divided by the right side without the constant is at most $0.94$ and $1.20$; the means over $59\,512$ points of $\mathrm{Past}$ and $288\,948$ points of $\mathrm{Fut}$ are at most $1.77$ and $1.39$ times the integral and do not grow with $l$. `second-reader-family.py`: for $150$ random pairs and $K_0=1,2,3,4$ no angle exceeds $\beta^{-4K_0}$, and the median falls from $2.7\cdot10^{-6}$ to $5.0\cdot10^{-19}$ (past) and from $8.4\cdot10^{-7}$ to $2.8\cdot10^{-13}$ (future); in six families with $\lvert m\rvert\approx10^{53}$ the recursion of Section 7.3 holds up to $1.1\cdot10^{-9}$ | floating point |

The second reader also compared the enclosures with the author's for all $6560$ labels with $|a|,|b|\le40$, for the $304$ candidates of Section 4.4 and for $2000$ random labels with $|a|,|b|\le10^4$, recomputed the rounding constants of `chat-scan.c`, and measured the gap width for two labels. These programs are not archived. (Exact computation; the widths: floating point.)

**What the review changed.** One constant in Lemma 6 had been rounded in the wrong direction, and the bounds in the printed tables had been rounded to nearest. The constant has been replaced by smaller proved values, and the tables are now rounded outward. The proofs of Lemmas 4, 5, 7(a) and 8 and Section 7.2 were completed at places where a step had not been spelled out. Lemma R now states different bounds for the two sides. The uniformity in $\kappa$ in Theorem 1(iii) and the uniformity in the weight in Theorem 6 were suggested by the second reader. So was the wide row of Lemma 6, whose margin is about ten times the earlier one; `density-cert.py` proves it by the author's method.

**A third reader.** Sections 5.2 and 7 were rewritten after the second review. A third reader therefore re-derived them in the present wording, including the remark on other weights, and compared the sentences written for the book with Theorems 1, 2, 5 and 6. No error was found that affects a conclusion. Two sentences were wrong as written and have been corrected: the rule for a change of representatives in Section 7.1, and one sentence in the proof of Lemma 7(b), where a factor that enters squared had been described without the square. The third reader counted the powers of $K$ in Lemmas 4 and 5 and proved both rows of Lemma 6 with separately written programs: $\frac1\gamma\log\Lambda\le0.1512791812$ in the narrow row and $\le0.1477774430$ in the wide row. For the narrow row one of these programs uses only the integers and fractions of the Python standard library. The third reader also found that the integers $a_l=\int\mathcal N_l^2$ begin with $3,5,7,9$ and satisfy $a_{l+4}=2a_{l+1}+a_l$; computed directly from the definition, this holds for all $l\le12$ (exact computation). The positive root $1.39533\ldots$ of $x^4=2x+1$ agrees with the growth rate quoted after Lemma 6. Ten archived programs that concern Sections 5.2 and 7 were run again and agree with the text. The programs of the third reader are not archived.

**What only one person has checked.**

- The present wording of all sections except 5.2 and 7. The second reader read an earlier version. The corrections above and the English text, in which some proofs are arranged differently, were written after the second review.
- Section 5.3. Theorems 1 to 6 do not use it.
- The last column of the table in Section 6.5, and the observations on the distribution of the values at the end of Section 4.4.

The programs of the second reader were adapted for the archive: they were renamed, compilation and the calls of the C programs were moved to the command line, exit statuses were added, and two parts were left out (a comparison with a constant of the earlier version in `second_reader_growth.py`, and the measurement of the gap width in `second-reader-square-root.py`). All were run again from the adapted copies.

## 10. Replay

The programs are in `experiments/quantum-geometry/replay/`. The table omits the two common prefixes, as explained at the beginning. The times are processor times of one rerun before archiving. The rerun used Python 3.13, python-flint 0.9, numpy 2.5, scipy 1.18, mpmath 1.3 and gcc 13.3 on a machine with four cores that was running other jobs, and the wall-clock times were up to about 1.9 times as long.

| File | Purpose | Needs | Time | Last line |
| :--- | :--- | :--- | ---: | :--- |
| `chat_bounds.py` | Section 4.3: one label; the control weight; $R=10,40,200$ | python-flint | under 1 s; 5 s; under 1 s; 2 s; 56 s | `RESULT: \|c\| > 0`; `RESULT: every enclosure contains 0`; `RESULT: every \|c\| > 0` |
| `table-check.py` | Section 4.3: every row of the three tables | standard library | under 1 s; 8 s; 4 min | `RESULT: every printed interval contains \|c(nu)\|` |
| `chat-scan.c` | Section 4.4: all labels with $\lvert a\rvert,\lvert b\rvert\le10^4$; four dumps | C compiler | 5 min; under 1 s each | `RESULT: \|c\| > 0 for every label, except 46 of the CAND labels ...`; `RESULT: every \|c\| > 0` |
| `decide-small.py` | Section 4.4: the $304$ candidates | python-flint | under 1 s | `RESULT: all strictly positive` |
| `compare-scan.py` | Section 4.4: comparison with ball arithmetic | python-flint | 71 s | `RESULT: consistent` |
| `prefix-sum.py` | Section 4.3: direct summation | python-flint, numpy | 7 s | `RESULT: every difference below N^(-1/2)` |
| `setup-check.py` | Sections 5.1 and 5.3 | python-flint, numpy | 2 s | `RESULT: as stated` |
| `real-form.py` | Section 5.2 | mpmath | under 1 s | `RESULT: as stated` |
| `half-block.py` | Lemma 1 | standard library | under 1 s | `RESULT: PASS` |
| `half-family.py` | Theorem 3 | python-flint | under 1 s | `RESULT: PASS` |
| `norm-strings.py` | Theorem 5: $K=10^4$; $K=10^6$ | python-flint | 30 s; 35 min | `RESULT: c(nu) != 0 for every label with \|N(2nu-1)\| <= 10000`; the same with `1000000` |
| `norm-strings-second-method.py` | Section 6.4: another method for $K=10^4$ | python-flint | 48 s | `RESULT: c(nu) != 0 for every label with \|N(2nu-1)\| <= 10000` |
| `monodromy.py` | Section 6.5 | python-flint | under 1 s | `RESULT: as stated` |
| `density-cert.py` | Lemma 6, both rows | python-flint, numpy | 28 s | `RESULT: PASS` |
| `density-lemmas.py` | Section 7.1 at random points | python-flint, numpy | under 1 s | `RESULT: as stated` |
| `density-family.py` | Section 7.3: four families | python-flint | under 1 s | `RESULT: every recurrence residual below beta^(-4 K0) = 6.7e-04` |
| `density-growth.py` | Section 7.5: typical growth | numpy | 53 s | `RESULT: log E N^p/(p i) at i = 320, p = 1/16: largest 0.1170, below the proved 0.15128` |
| `square-root-law.c` | Section 3.1: three labels | C compiler | 1 s; under 1 s; 1 s | `RESULT: largest \|(IDS-nu)/x - law\| = 2.9e-04`; `2.3e-04`; `2.4e-04` |
| `gap-width.c` | Section 3.2: five labels | C compiler | 18 s; 16 s; 16 s; 70 s; 44 s | `RESULT: width/(4\|c\|x) = 1.001`; `1.001`; `0.999`; `1.004`; `1.103` |
| `second_reader_fx.py` | integer fixed-point arithmetic; self-test | mpmath | under 1 s | `RESULT: as stated` |
| `second_reader_chat.py` | enclosures of $\hat c(\nu)$; five labels | standard library | under 1 s | `RESULT: as stated` |
| `second-reader-full-scan.py` | Theorem 2(b): writes the input of the next program; checks its output | standard library | under 1 s; under 1 s; 9 s | `RESULT: as stated` |
| `second-reader-full-scan.c` | Theorem 2(b): the scan, for $R=40$ and $R=10^4$ | C compiler; 80-bit `long double` | under 1 s; 16 s | (data) |
| `second-reader-square-root.py` | Theorem 1: Lemma R; writes the input of the next program; checks its output | numpy, scipy | under 1 s; 1 s | `RESULT: as stated` |
| `second-reader-count.c` | Theorem 1: level counts | C compiler | 12 s | (data) |
| `second-reader-lemmas.py` | Lemmas 1, 2, 3 | standard library | under 1 s | `RESULT: as stated` |
| `second-reader-strings.py` | Theorems 3 and 5: the list of strings; labels with $M\le12$; against the table for $K=10^4$ and $K=10^6$ | numpy | 16 s; 18 s | `RESULT: as stated` |
| `second-reader-all-strings.py` | Theorem 5: writes the input of the next program; settles the strings that it leaves open | standard library | under 1 s; under 1 s | `RESULT: as stated` |
| `second-reader-all-strings.c` | Theorem 5: all $288\,569$ strings | C compiler; 80-bit `long double` | 84 s | (data) |
| `second-reader-exact-orbits.py` | Sections 6.5 and 7.3 | mpmath | under 1 s | `RESULT: as stated` |
| `second_reader_growth.py` | Lemma 6, narrow row | python-flint, numpy | 18 s | `RESULT: as stated` |
| `second-reader-wider-margin.py` | Lemma 6, wide row | python-flint, numpy, scipy | 15 s | `RESULT: as stated` |
| `second-reader-sampling.py` | (5), (6), (7), Lemma 7 | numpy | 18 s | `RESULT: as stated` |
| `second-reader-family.py` | Lemmas 4 and 8 | mpmath | 4 min | `RESULT: as stated` |

Where a cell lists several times or lines, they are in the order of the commands below. Run the commands from the repository root and in this order, because some of them read files that earlier ones have written.

~~~sh
# Theorem 2
python3 -B experiments/quantum-geometry/replay/tribonacci_periodic_limit_gaps_chat_bounds.py label 8 10
python3 -B experiments/quantum-geometry/replay/tribonacci_periodic_limit_gaps_chat_bounds.py control 40
python3 -B experiments/quantum-geometry/replay/tribonacci_periodic_limit_gaps_chat_bounds.py 10 /tmp/limit-gaps-table-10.tsv
python3 -B experiments/quantum-geometry/replay/tribonacci_periodic_limit_gaps_chat_bounds.py 40 /tmp/limit-gaps-table-40.tsv
python3 -B experiments/quantum-geometry/replay/tribonacci_periodic_limit_gaps_chat_bounds.py 200 /tmp/limit-gaps-table-200.tsv
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-table-check.py 10 /tmp/limit-gaps-table-10.tsv
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-table-check.py 40 /tmp/limit-gaps-table-40.tsv
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-table-check.py 200 /tmp/limit-gaps-table-200.tsv
gcc -O2 -frounding-math -ffp-contract=off -o /tmp/limit-gaps-chat-scan experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-chat-scan.c -lm
/tmp/limit-gaps-chat-scan 10000 0 10000 4e-14 > /tmp/limit-gaps-scan.txt
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-decide-small.py /tmp/limit-gaps-scan.txt 4e-14
/tmp/limit-gaps-chat-scan 40 0 40 dump > /tmp/limit-gaps-dump-40.txt
/tmp/limit-gaps-chat-scan 200 0 200 dump > /tmp/limit-gaps-dump-200.txt
/tmp/limit-gaps-chat-scan 10000 1234 1234 dump > /tmp/limit-gaps-dump-1234.txt
/tmp/limit-gaps-chat-scan 10000 7777 7777 dump > /tmp/limit-gaps-dump-7777.txt
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-compare-scan.py /tmp/limit-gaps-dump-40.txt /tmp/limit-gaps-dump-200.txt /tmp/limit-gaps-dump-1234.txt /tmp/limit-gaps-dump-7777.txt
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-prefix-sum.py
# Sections 5 and 6; Theorem 5 for K = 10^4
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-real-form.py
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-setup-check.py
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-half-block.py
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-half-family.py
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-norm-strings.py 10000 /tmp/limit-gaps-strings-10000.tsv
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-norm-strings-second-method.py 10000
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-monodromy.py
# Section 7
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-density-cert.py
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-density-lemmas.py
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-density-family.py
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-density-growth.py
# Section 3
gcc -O2 -frounding-math -o /tmp/limit-gaps-square-root-law experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-square-root-law.c -lm
/tmp/limit-gaps-square-root-law 20000000 0.0002 0 1 0.0635725022464
/tmp/limit-gaps-square-root-law 20000000 0.0002 0 3 0.0169442034063
/tmp/limit-gaps-square-root-law 20000000 0.0002 3 -5 0.00323334692512
gcc -O2 -frounding-math -o /tmp/limit-gaps-gap-width experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-gap-width.c -lm
for x in 0.02 0.01 0.005 0.002; do /tmp/limit-gaps-gap-width 4000000 $x 0 1 0.0635725022464; done
for x in 0.02 0.01 0.005 0.002; do /tmp/limit-gaps-gap-width 4000000 $x 0 3 0.0169442034063; done
for x in 0.02 0.01 0.005 0.002; do /tmp/limit-gaps-gap-width 4000000 $x -2 2 0.0572586980803; done
for x in 0.01 0.004 0.002; do /tmp/limit-gaps-gap-width 20000000 $x 3 -5 0.00323334692512; done
for x in 0.01 0.004; do /tmp/limit-gaps-gap-width 20000000 $x 2 2 0.00130092556453; done
# second reader: arithmetic; Theorem 2(b)
python3 -B experiments/quantum-geometry/replay/tribonacci_periodic_limit_gaps_second_reader_fx.py
python3 -B experiments/quantum-geometry/replay/tribonacci_periodic_limit_gaps_second_reader_chat.py
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-second-reader-full-scan.py input 40 1e9 > /tmp/limit-gaps-reader-40.in
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-second-reader-full-scan.py input 10000 5e-14 > /tmp/limit-gaps-reader-10000.in
gcc -O3 -frounding-math -march=native -fno-math-errno -o /tmp/limit-gaps-reader-full-scan experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-second-reader-full-scan.c -lm
/tmp/limit-gaps-reader-full-scan < /tmp/limit-gaps-reader-40.in > /tmp/limit-gaps-reader-40.out
/tmp/limit-gaps-reader-full-scan < /tmp/limit-gaps-reader-10000.in > /tmp/limit-gaps-reader-10000.out
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-second-reader-full-scan.py check /tmp/limit-gaps-reader-40.out /tmp/limit-gaps-reader-10000.out /tmp/limit-gaps-scan.txt
# second reader: Theorem 1
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-second-reader-square-root.py input > /tmp/limit-gaps-reader-energies.in
gcc -O2 -frounding-math -o /tmp/limit-gaps-reader-count experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-second-reader-count.c
/tmp/limit-gaps-reader-count < /tmp/limit-gaps-reader-energies.in > /tmp/limit-gaps-reader-energies.out
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-second-reader-square-root.py check /tmp/limit-gaps-reader-energies.out
# second reader: Theorems 3 and 5
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-second-reader-lemmas.py
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-second-reader-strings.py /tmp/limit-gaps-reader-strings.txt 10000 /tmp/limit-gaps-strings-10000.tsv
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-second-reader-all-strings.py input /tmp/limit-gaps-reader-strings.txt > /tmp/limit-gaps-reader-strings.in
gcc -O2 -frounding-math -o /tmp/limit-gaps-reader-all-strings experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-second-reader-all-strings.c -lm
/tmp/limit-gaps-reader-all-strings < /tmp/limit-gaps-reader-strings.in > /tmp/limit-gaps-reader-strings.out
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-second-reader-all-strings.py check /tmp/limit-gaps-reader-strings.txt /tmp/limit-gaps-reader-strings.out
# second reader: Theorem 6
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-second-reader-exact-orbits.py
python3 -B experiments/quantum-geometry/replay/tribonacci_periodic_limit_gaps_second_reader_growth.py
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-second-reader-wider-margin.py
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-second-reader-sampling.py
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-second-reader-family.py
# Theorem 5 for K = 10^6, by the author's program, and the comparison of the two lists
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-norm-strings.py 1000000 /tmp/limit-gaps-strings-1000000.tsv
python3 -B experiments/quantum-geometry/replay/tribonacci-periodic-limit-gaps-second-reader-strings.py /tmp/limit-gaps-reader-strings.txt 1000000 /tmp/limit-gaps-strings-1000000.tsv
~~~

The last two commands repeat the largest computation of the author, and the comparison of its table with the second reader's list. They can be left out: `second-reader-all-strings.c` proves the same statement in less than two minutes.

Every program prints its checks one by one. Judge success by the last line. The Python programs and `chat-scan.c` exit with a nonzero status when a check fails. When `chat-scan.c` is called with a threshold, it leaves labels undecided on purpose, for `decide-small.py`, and exits with status 0. The C programs of the second reader write only data, and the call of the Python program that follows (`check`) judges them. `square-root-law.c` and `gap-width.c` measure and do not judge. No C program changes the rounding direction, so none of them relies on `-frounding-math`. The last line of `gap-width.c` uses the sixth level on each side of the gap; the table in Section 3.2 uses the third, which the program prints as `J=3`.

Many of the Python programs load `chat_bounds.py`, `second_reader_fx.py`, `second_reader_chat.py` or `second_reader_growth.py` from the same directory, so the file names must not be changed. No program writes into the repository. The commands above write their intermediate files to `/tmp`, under names that begin with `limit-gaps-`, about 38 MB in total. The programs do not use the network and start no subprocesses; `-B` keeps Python from writing `__pycache__`.
