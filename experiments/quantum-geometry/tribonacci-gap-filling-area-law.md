# Interval entropy of the Tribonacci open chain at gap fillings

This note concerns the open Tribonacci hopping chain of free fermions in Appendix O.2.6 of *Geometric Intuition of Quantum Computing* and one question of the open problem on Rauzy fractal-horizon entanglement scaling in Appendix O.2.2: how does the entropy of an interval scale at fillings other than those the book treats, namely half filling, the strong-$C$ filling and the two dimer fillings? The book works with the prefix chains of even length; every result below holds for every start and every length. If the chemical potential lies in a bulk spectral gap, the entropy of every interval is bounded uniformly in the chain, with explicit constants. For four rational fillings inside the spectrum, double-precision numerics on chains of 10608 sites show growth with the logarithm of the interval length, except for $\nu=1/3$ at $\rho=1/2$, where the result depends on a near-degenerate pair of levels at the Fermi level and does not decide whether the entropy grows.

Evidence is stated with each result. *Derivation* means that the complete proof is written out here. Corollary D also uses two facts proved in the book, and the note repeats their short proofs. No derivation uses a result recalled from the literature. *Exact* means a finite integer check done by the replay. *Float* means double-precision numerics. *Recalled from memory, original not consulted* marks literature results that were not checked against the original. The derivations of Lemmas 0 to 4, Theorem A and Corollary D were reread step by step by a second reader. Proposition C and the strong-$C$ bulk gap were not, and the second reader did not rerun the numerics.

1. **Theorem A** (derivation). Fix $0<\rho<1$ and a chemical potential $\mu$ outside the common spectrum $\Sigma_\rho$ of the two-sided chains, and let $\delta=\operatorname{dist}(\mu,\Sigma_\rho)$. For every number of sites $N\ge1$ (either parity), every start $s\ge0$, every particle number $0\le n\le N$ and every interval $I$ of consecutive sites, the $n$-particle ground state satisfies $S_n(I)\le 12/\delta+2\log2\,(\lvert n-n_F(\mu)\rvert+2)$, where $n_F(\mu)$ is the number of levels of this chain below $\mu$. At $n=n_F(\mu)$ the bound is $12/\delta+4\log2$. End states inside the gap are allowed, and no lower bound on the finite-chain gap at the Fermi level is assumed.
2. **Corollary D** (derivation from two facts proved in the book). For $0<\rho<(\sqrt5-1)/2$ and $k$ equal to the number of $C$ bonds, the $k$-particle ground state of every chain satisfies $S(I)\le 8/(1-\rho-\rho^2)$ for every interval. The book obtains a chain-independent bound at this filling from the Jordan–Wigner map and Hastings' area law, with a constant that is not explicit.
3. **Proposition C** (derivation). The correlation matrix decays as $\lvert R_{ij}\rvert\le K_\gamma e^{-\kappa_\gamma\lvert i-j\rvert}$ with $\kappa_\gamma=\operatorname{arcsinh}(\min\{\gamma,1\}/4)$ and $K_\gamma=(2\operatorname{arcsinh}(1/\gamma)+12)/\pi$, where $\gamma$ is the distance from the Fermi level to the spectrum of the finite chain.
4. **Strong-$C$ bulk gaps** (derivation). For $0<\rho<(\sqrt5-1)/2$ and $b=\rho+\rho^2$, the intervals $(-1,-b)$ and $(b,1)$ contain no point of $\Sigma_\rho$. The two dimer gaps are proved open for every $0<\rho<1$ in Appendix O.2.6.1 by a computer-assisted argument. [A later note](tribonacci-pair-block-gaps.md) proves two further gaps open, with integrated density of states $\beta^{-3}+\beta^{-5}$ for $0<\rho\le0.474082109375$ and $\beta^{-2}+\beta^{-3}-\beta^{-5}$ for $0<\rho\le1/2$, together with their mirror images, and [a further note](tribonacci-pair-block-bulk-gaps.md) proves these gaps open for every $0<\rho<1$. No other gap is proved open in the book or in these notes.
5. **Which fillings lie in a gap** (depends on the gap-labelling theorem, recalled from memory; this note has not checked the original. [A later note](tribonacci-in-spectrum-entropy.md) proves the statement needed here directly, without that theorem). Every gap filling has the form $af_A+bf_B+cf_C$ with integers $a,b,c$, so every rational density $0<\nu<1$, including $1/3$, $1/4$ and $1/5$, has its Fermi energy inside the spectrum. Theorem A does not apply to rational densities.
6. **Numerically open gaps** (float). At $\rho=1/2$ a scan of five chains of 15003 to 30000 sites finds 58 gaps wider than $10^{-3}$, each with an integer label. Among the 43 labels with $\max(\lvert a\rvert,\lvert b\rvert,\lvert c\rvert)\le2$, between 40 and 43 are seen open for $0.2\le\rho\le0.8$, 37 at $\rho=0.9$ and 30 at $\rho=0.95$. Every one of these gaps that is in fact open is a further instance of Theorem A.
7. **Fillings inside the spectrum** (float). On chains of 10608 sites, two at $\rho=1/2$ and one at $\rho=4/5$, the position-averaged interval entropy for $32\le\ell\le2585$ grows with $\log\ell$ at all four fillings $\nu=1/2,1/3,1/4,1/5$ for $\rho=4/5$ and at $\nu=1/2$, $1/4$ and $1/5$ for $\rho=1/2$, while two gap fillings used as controls stay flat. The coefficient per cut is $0.086$ to $0.148$ at $\rho=1/2$ and $0.108$ to $0.167$ at $\rho=4/5$. At $\rho=1/2$ the Fermi levels of $\nu=1/2$, $1/3$ and $1/5$ lie in pairs of levels at most $4.2\times10^{-12}$ apart, and the slopes depend on which member is occupied; the statements above hold with either member. At $\nu=1/3$ the slope for $\ell\ge32$ is $0.136$ and $0.146$ on the two chains with the computed state, but $0.041$ and $0.031$ with the other member occupied, so these chains do not decide whether the entropy grows at $\nu=1/3$, $\rho=1/2$. At $\rho=1/2$ the midpoint entropies for $\nu=1/3$ and $1/5$ stay nearly flat up to half lengths of 400 and 1600 with either choice in the near-degenerate chains, while the particle number stays within 2 of the level count of a numerically open nearby gap. This is numerical evidence for logarithmic growth at the other fillings, not a proof.

## Replay

Run the [replay](replay/tribonacci-gap-filling-area-law-certificate.py) from the repository root with Python 3.8 or later, numpy and scipy.

~~~sh
python3 -B experiments/quantum-geometry/replay/tribonacci-gap-filling-area-law-certificate.py
~~~

Every check prints one line that starts with `[ok]` or `[FAIL]` and ends with its evidence class; indented lines print the data behind the checks. The default run prints 26 lines starting with `[ok]`, then `checks: 26 ok, 0 failed` and `RESULT: as stated`, and exits with status 0. If any check fails, the last line is `RESULT: FAILED` and the exit status is 1. The program sets numpy and scipy to one thread. The default run took 54 s on one core of a shared machine with Python 3.13.18, numpy 2.5.3 and scipy 1.18.1.

The default checks are finite tests of the stated facts and inequalities on sample chains; they test the implementation and the inequalities, and the proofs are below. Two word facts are exact; everything else is float.

- The word facts used by Corollary D, on a prefix of 410744 letters (exact).
- $h(x)\le2\sqrt{x(1-x)}$ on $2\times10^6$ grid points and the auxiliary maximum $2e^{-1/2}<\sqrt2$ of Lemma 3(a).
- Lemma 1 on 40 starts and every $N\le3000$. The strong-$C$ windows $(-1,-b)$ and $(b,1)$ use the proven $\delta=(1-b)/2$ at $\rho\in\{0.2,0.35,0.5,0.6\}$, and no chain has an eigenvalue there; the same chains have exactly $\#C$ levels below $-(1+b)/2$. The dimer windows at $\rho\in\{0.2,0.5,0.8,0.95\}$ and the windows of the labels $(0,1,0)$ and $(1,0,1)$ at $\rho=1/2$ use floating-point estimates of the bulk gap from three chains of about 6000 sites, printed with the output, and take the central 80% of the estimated gap. At most two eigenvalues lie in each window, and two occur.
- Lemma 2 on 6930 pairs of chain and window with up to 1001 sites, and Lemma 3, Lemma 4, Theorem A, Corollary D and Proposition C on sample chains of 1 to 101 sites, for all intervals.
- The independent recomputation at $N=300$, the Fermi count at five gap centres for 30 starts and every $N\le5000$, and a reduced comparison inside the spectrum at $N=2000$.

The reduced comparison takes $\rho=1/2$, the starts $0$ and $20011$, and 16 random positions in $[300,N-300-\ell]$ for each of 11 lengths $16\le\ell\le512$. It requires the slope of the mean entropy over both chains against $\log\ell$ for $\ell\ge32$ to be at least $0.12$ at $\nu=1/2$ and $\nu=1/4$, and at most $0.06$ in absolute value at the dimer gap filling with label $(1,0,0)$. The values found are $0.264$, $0.320$ and $-0.004$. The run also prints the Fermi gaps of these chains. At $\nu=1/2$ they are $5.9\times10^{-10}$ and $7.7\times10^{-8}$, so the first value is subject to the caveat on near-degenerate Fermi levels below; at $\nu=1/4$ they are $1.4\times10^{-4}$ and $2.0\times10^{-4}$.

~~~sh
python3 -B experiments/quantum-geometry/replay/tribonacci-gap-filling-area-law-certificate.py --full
~~~

The option `--full` runs the default checks and then five stages that recompute the numerical tables below at their original scale. Each stage compares every number of its table with the printed value, to the printed digits, and prints the recomputed table. Stage F2 also applies the grouping of stage F1 at $\rho=0.95$. Stages F3 and F4 also recompute the rows and chains whose Fermi gap is below $10^{-8}$ with the other member of the pair at the Fermi level occupied.

| Stage | Content | This program | Original run |
| :--- | :--- | :--- | :--- |
| F1 | gap table at $\rho=1/2$ and Fermi counts for 300 starts and every $N\le30000$ | 32 s | |
| F2 | label scan at nine values of $\rho$, grouping at $\rho=0.95$ | about 4 min | |
| F3, $\rho=1/2$, $s=0$ | interval entropies on a chain of 10608 sites | swapped rows only: at most 4.1 min | 20.4 min |
| F3, $\rho=1/2$, $s=20011$ | the same | swapped rows only: at most 4.4 min | 15.8 min |
| F3, $\rho=4/5$, $s=0$ | the same | 5.7 min | 7.3 min |
| F4, $\rho=1/2$ | midpoint entropies of 320 chains and nearby-gap counts | near-degenerate chains only: 23 min | 29.6 min |
| F4, $\rho=4/5$ | the same for 210 chains | 8.4 min | 10.8 min |
| F5 | independent recomputation, including 40-digit mpmath | 2.0 min | |

Stage F5 needs mpmath. Stage F3 holds all eigenvectors of a 10608-site chain and the solver workspace, two arrays of $10608^2$ doubles or about 1.8 GB. The whole of `--full` was not run in one piece. Stages F1, F2 and F5 and the $\rho=4/5$ parts of stages F3 and F4 were run with this program and reproduced the tables of this note and the stored raw entropies of the original run exactly. The $\rho=1/2$ parts of stages F3 and F4 were not rerun in this run; their tables are taken from the original run, which used the same algorithm, random seeds and LAPACK routines, and the times in the last column are those of the original run. This program reanalysed the stored entropies of that run and reproduced every printed slope, error and percentile. Three additions were run separately with the functions of this program: the grouping of stage F2 at $\rho=0.95$, the swapped rows of stage F3, and the near-degenerate chains of stage F4 at both values of $\rho$. Where compared, the entropies computed from the eigenvectors of this run agreed exactly with the stored ones: at one interval length for each swapped row, and at every filling of each recomputed midpoint chain. The column "This program" gives the times of these runs, including the eigenvectors they need. Where both runs timed a stage, this program was about 1.3 times faster, so the whole of `--full` takes about 80 minutes on one core at its speed.

The near-degenerate Fermi levels described below are resolved by the eigensolver in a basis that the replay does not certify. With a different LAPACK build the computed state within such a pair can differ, the affected entropies can change by up to the bound given there, and the comparisons of stages F3 and F4 for those rows and chains can then fail. The conclusions drawn from them below hold for both states tested.

## Model and conventions

The substitution $\sigma(A)=AB$, $\sigma(B)=AC$, $\sigma(C)=A$ has a fixed point $W=ABACABAABACAB\cdots$ starting with $A$. The letter frequencies are $f_A=\beta^{-1}\approx0.54369$, $f_B=\beta^{-2}\approx0.29560$ and $f_C=\beta^{-3}\approx0.16071$, where $\beta\approx1.839287$ is the real root of $\beta^3=\beta^2+\beta+1$.

The open chain with $N$ sites and start $s\ge0$ has sites $0,\dots,N-1$, zero diagonal and hopping $t(W_{s+i})$ on the bond $(i,i+1)$ for $0\le i\le N-2$, where $(t(A),t(B),t(C))=(\rho^2,\rho,1)$ and $0<\rho<1$. Its bond word $F=W_s\cdots W_{s+N-2}$ is a factor of $W$, and every factor of $W$ is the bond word of some chain. Write $H_F$ for this matrix; $\lVert H_F\rVert\le2$.

The hull $\Omega$ is the set of two-sided sequences $x\in\{A,B,C\}^{\mathbb Z}$ whose finite factors are all factors of $W$. For $x\in\Omega$, $H_x$ is the operator on $\ell^2(\mathbb Z)$ with zero diagonal and hopping $t(x_i)$ on the bond $(i,i+1)$.

The off-diagonal entries of $H_F$ are nonzero, so its eigenvalues are simple and the $n$-particle ground state, the Slater determinant of the $n$ lowest eigenvectors, is unique. Let $R$ be the orthogonal projection onto their span and $Q$ the coordinate projection onto an interval $I$ of consecutive sites. The interval entropy is $S_n(I)=\operatorname{Tr}h(C_I)$, where $C_I=QRQ$ restricted to $I$ and $h(x)=-x\log x-(1-x)\log(1-x)$. All logarithms are natural. This is the spatial entropy of the interval used in Appendix O.2.6. That it equals the von Neumann entropy of the reduced state of the interval is the standard correlation-matrix formula for Slater determinants (recalled from memory, original not consulted); the results below are stated and proved for $\operatorname{Tr}h(C_I)$. Write $n_F(\mu)$ for the number of eigenvalues of $H_F$ below $\mu$, and $N_\rho(E)=\lim_{N\to\infty}n_F(E)/N$ for the integrated density of states.

**Word facts** (derivation; the replay also checks them on a prefix of 410744 letters, exact). Every image $\sigma(a)$ begins with $A$, so every $B$ and every $C$ is followed by $A$. A letter $C$ arises only as the last letter of $\sigma(B)=AC$, so it is preceded by $A$, and since the letter after that $B$ is $A$, the image $AB$ follows: every $C$ is followed by $AB$. Hence the factors $CC$, $BB$, $BC$, $CB$, $CAC$ and $CBC$ never occur. In particular two $C$ bonds never share a site, and no bond joins sites of two different $C$ bonds.

**Uniform recurrence** (derivation). The images $\sigma^3(A)=ABACABA$, $\sigma^3(B)=ABACAB$ and $\sigma^3(C)=ABAC$ all contain $A$. A factor $u$ of $W$ occurs in some $\sigma^k(A)$, hence in $\sigma^{k+3}(a)$ for every letter $a$. Since $W=\sigma^{k+3}(W)$ is a concatenation of such blocks, each of length at most $L=\max_a\lvert\sigma^{k+3}(a)\rvert$, every factor of $W$ of length $2L$ contains $u$. Every $x\in\Omega$ has factors of length $2L$, which are factors of $W$, so every factor of $W$ occurs in every $x\in\Omega$.

## Theorem A: a uniform bound at gap fillings

**Lemma 0** (common spectrum; derivation). The spectrum $\Sigma_\rho=\operatorname{spec}H_x$ does not depend on $x\in\Omega$.

*Proof.* Let $\lambda\in\operatorname{spec}H_y$ and $\varepsilon>0$. Since $H_y$ is bounded and self-adjoint, there is a unit vector $\varphi$ with $\lVert(H_y-\lambda)\varphi\rVert<\varepsilon$; truncating and renormalizing, $\varphi$ can be taken finitely supported, say on $[p,q]$. Then $(H_y-\lambda)\varphi$ is supported on $[p-1,q+1]$ and depends only on the bonds $y_{p-1}\cdots y_q$. This word is a factor of $W$ and therefore occurs in $x$ by uniform recurrence. Translating $\varphi$ to that occurrence gives a unit vector $\psi$ with $\lVert(H_x-\lambda)\psi\rVert<\varepsilon$. Hence $\lambda\in\operatorname{spec}H_x$, and by symmetry the two spectra are equal. ∎

Fix now $\mu\notin\Sigma_\rho$ and $\delta=\operatorname{dist}(\mu,\Sigma_\rho)>0$.

**Lemma 1** (at most two levels in the gap window; derivation). Every open chain $H_F$, for any $N\ge1$ and any start, has at most two eigenvalues in the open interval $(\mu-\delta,\mu+\delta)$.

*Proof.* Suppose $v_1,v_2,v_3$ are orthonormal eigenvectors with eigenvalues $\lambda_k\in(\mu-\delta,\mu+\delta)$. The linear map $v\mapsto(v(0),v(N-1))$ on their three-dimensional span has a nonzero kernel; take a unit vector $v=\sum_kc_kv_k$ in it. The hull $\Omega$ is nonempty: by compactness of $\{A,B,C\}^{\mathbb Z}$, the two-sided sequences that agree with $i\mapsto W_{m+i}$ for $i\ge-m$ have a limit point as $m\to\infty$, and its finite factors are factors of $W$. By uniform recurrence there are $x\in\Omega$ and an offset $r$ with $x_{r+i}=F_i$ for $0\le i\le N-2$. Let $\psi(r+i)=v(i)$ for $0\le i\le N-1$ and $\psi=0$ elsewhere. Because $v$ vanishes at both ends, the two bonds of $x$ that leave the chain contribute nothing, and $(H_x-\mu)\psi$ is the extension by zero of $(H_F-\mu)v=\sum_kc_k(\lambda_k-\mu)v_k$. Hence $\lVert(H_x-\mu)\psi\rVert^2=\sum_k\lvert c_k\rvert^2(\lambda_k-\mu)^2<\delta^2$, which contradicts $\lVert(H_x-\mu)\psi\rVert\ge\delta\lVert\psi\rVert=\delta$. ∎

These are the end states that cutting the chain can put into a bulk gap. The bound 2 is attained: in the default replay, 59438 of the 1200000 tested pairs of chain and estimated gap window have two eigenvalues in the window (float).

**Lemma 2** (an auxiliary Fermi level; derivation). There is $\mu_F\in(\mu-\delta,\mu+\delta)$ such that $\gamma:=\operatorname{dist}(\mu_F,\operatorname{spec}H_F)\ge\delta/3$ and $\lvert n_F(\mu_F)-n_F(\mu)\rvert\le2$.

*Proof.* The at most two eigenvalues in the window cut $[\mu-\delta,\mu+\delta]$ into at most three pieces. The longest has length at least $2\delta/3$; let $\mu_F$ be its midpoint. The eigenvalues in the window are endpoints of pieces, and those outside lie at or beyond $\mu\pm\delta$, so all of them are at distance at least half that length, $\delta/3$, from $\mu_F$. The eigenvalues between $\mu$ and $\mu_F$ lie in the window, so there are at most two. ∎

**Lemma 3** (entropy, trace norm and resolvent; derivation). Let $H$ be a finite real symmetric tridiagonal matrix with off-diagonal entries $\lvert t_i\rvert\le1$, let $\gamma=\operatorname{dist}(\mu_F,\operatorname{spec}H)>0$, $R=\mathbf 1_{(-\infty,\mu_F)}(H)$, and let $Q$ be the coordinate projection onto an interval $I$ of consecutive sites. Then

$$
S(I)\le2\lVert QR(1-Q)\rVert_1\le\frac{\lVert[H,Q]\rVert_1}{\gamma}\le\frac4\gamma .
$$

*Proof.* (a) First, $h(x)\le2\sqrt{x(1-x)}$ on $[0,1]$. For $0<x\le1/2$, the inequality $-\log(1-x)\le x/(1-x)$ gives $-(1-x)\log(1-x)\le x$, so $h(x)\le x\log(1/x)+x$, while $2\sqrt{x(1-x)}\ge\sqrt{2x}$. With $u=\sqrt x$ it suffices that $u(2\log(1/u)+1)\le\sqrt2$. The left side has derivative $2\log(1/u)-1$ and attains its maximum $2e^{-1/2}\approx1.2131<\sqrt2\approx1.4142$ at $u=e^{-1/2}$. Both sides are symmetric under $x\mapsto1-x$ and vanish at $0$ and $1$.

(b) Since $R^2=R$, we have $QRQ-(QRQ)^2=QR(1-Q)RQ=YY^*$ with $Y=QR(1-Q)$. So if $\lambda_j\in[0,1]$ are the eigenvalues of $C_I$, the singular values of $Y$ are $\sqrt{\lambda_j(1-\lambda_j)}$ and $\lVert Y\rVert_1=\sum_j\sqrt{\lambda_j(1-\lambda_j)}$. By (a), $S(I)=\sum_jh(\lambda_j)\le2\lVert Y\rVert_1$.

(c) For real $y\ne0$, $\lim_{L\to\infty}\frac1\pi\int_{-L}^{L}(y-is)^{-1}\,ds=\operatorname{sgn}y$, because the odd part of $(y+is)/(y^2+s^2)$ integrates to zero. Since $\mu_F$ is not an eigenvalue, the spectral theorem gives

$$
R=\tfrac12-\lim_{L\to\infty}\frac1{2\pi}\int_{-L}^{L}G(s)\,ds,\qquad G(s)=(H-\mu_F-is)^{-1}.
$$

With $z=\mu_F+is$ one has $[H,Q]=[H-z,Q]$, hence $G[H,Q]G=QG-GQ$ and $QG(1-Q)=QG[H,Q]G(1-Q)$. As $\lVert G(s)\rVert=(\gamma^2+s^2)^{-1/2}$,

$$
\lVert QR(1-Q)\rVert_1\le\frac1{2\pi}\int_{\mathbb R}\frac{\lVert[H,Q]\rVert_1}{\gamma^2+s^2}\,ds=\frac{\lVert[H,Q]\rVert_1}{2\gamma}.
$$

(d) The entries of $[H,Q]$ are $H_{ij}(q_j-q_i)$, where $q$ is the indicator of $I$. They are nonzero only on the at most two bonds that cross the boundary of $I$, with hoppings $t$ and $t'$ (set to zero for a missing bond). Each crossing bond gives an antisymmetric $2\times2$ block with singular values $\lvert t\rvert,\lvert t\rvert$. If $\lvert I\rvert\ge2$ the two blocks act on disjoint sites and $\lVert[H,Q]\rVert_1=2(\lvert t\rvert+\lvert t'\rvert)$. If $\lvert I\rvert=1$ they share the site of $I$; the matrix is then an antisymmetric $3\times3$ matrix of rank 2 with $\lVert[H,Q]\rVert_1=2\sqrt{t^2+t'^2}$. In both cases $\lVert[H,Q]\rVert_1\le2(\lvert t\rvert+\lvert t'\rvert)\le4$. ∎

The sharper inequality $h(x)\le2\log2\,\sqrt{x(1-x)}$ (a Topsøe-type bound, recalled from memory, original not consulted; the replay checks it on the same grid, float) would replace $4/\gamma$ by $4\log2/\gamma$. Nothing below uses it.

**Lemma 4** (one more particle; derivation). Let $P$ be an orthogonal projection and $u$ a unit vector with $Pu=0$. For every interval $I$ the entropies of $P$ and $P+uu^*$ differ by at most $2\log2$. In particular $\lvert S_{n+1}(I)-S_n(I)\rvert\le2\log2$ on the same chain.

*Proof.* The interval correlation matrix changes by the rank-one positive term $ww^*$, $w=Qu$. Order the eigenvalues decreasingly, $\lambda_1\ge\lambda_2\ge\cdots$ before and $\lambda'_1\ge\lambda'_2\ge\cdots$ after; all lie in $[0,1]$. By Courant–Fischer, $\lambda'_j\ge\lambda_j$ because the perturbation is positive. Also $\lambda'_j\le\lambda_{j-1}$: every $j$-dimensional subspace meets $w^\perp$ in a subspace of dimension at least $j-1$, on which the two quadratic forms agree. Hence the intervals $[\lambda_j,\lambda'_j]$ have disjoint interiors, and $\lvert\sum_jh(\lambda'_j)-\sum_jh(\lambda_j)\rvert$ is at most the total variation of $h$ on $[0,1]$, which is $2\log2$. ∎

**Theorem A** (uniform bound at gap fillings; derivation). Fix $0<\rho<1$, $\mu\notin\Sigma_\rho$ and $\delta=\operatorname{dist}(\mu,\Sigma_\rho)$. For every $N\ge1$, every start $s\ge0$, every particle number $0\le n\le N$ and every interval $I$ of consecutive sites,

$$
S_n(I)\le\frac{12}{\delta}+2\log2\,\bigl(\lvert n-n_F(\mu)\rvert+2\bigr).
$$

In particular $S(I)\le12/\delta+4\log2$ at $n=n_F(\mu)$. If the chain has no eigenvalue in $(\mu-\gamma,\mu+\gamma)$, then $S_{n_F(\mu)}(I)\le4/\gamma$.

*Proof.* Take $\mu_F$ from Lemma 2 and $n_*=n_F(\mu_F)$. The correlation projection of the $n_*$-particle ground state is $R=\mathbf 1_{(-\infty,\mu_F)}(H_F)$. The hoppings are at most 1, so Lemma 3 gives $S_{n_*}(I)\le4/\gamma\le12/\delta$. Applying Lemma 4 $\lvert n-n_*\rvert$ times and using $\lvert n-n_*\rvert\le\lvert n-n_F(\mu)\rvert+2$ gives the bound. For the last statement apply Lemma 3 at $\mu_F=\mu$. ∎

The constants are not optimized. The bound holds for every particle number and grows linearly in $\lvert n-n_F(\mu)\rvert$. If the particle number is fixed by a density, as $\lfloor\nu N\rfloor$, $\lceil\nu N\rceil$ or the nearest integer, one needs a bound on $\lvert n_F(\mu)-\nu N\rvert$. This is the following statement, for which only a sketch is available.

**Proposition B** (sketch only; constant not explicit). Let $\mu\notin\Sigma_\rho$ and $\nu=N_\rho(\mu)$. Then $D(\mu)=\sup_{s,N}\lvert n_F(\mu)-\nu N\rvert<\infty$, and Theorem A gives $S_n(I)\le12/\delta+2\log2\,(D(\mu)+3)$ for each of the three roundings.

*Sketch.* Take a smooth $g$ equal to 1 on $(-\infty,\mu-\delta/2]$ and 0 on $[\mu+\delta/2,\infty)$. By Lemma 1, $\lvert\operatorname{Tr}g(H_F)-n_F(\mu)\rvert\le2$. Approximating $g$ on $[-2,2]$ by polynomials of degree $d$ with error $O(d^{-m})$ and using that a polynomial of degree $d$ in $H$ has range $d$, $\operatorname{Tr}g(H_F)$ becomes a sum of Birkhoff sums of cylinder functions along the chain plus a boundary error bounded independently of $N$ and $s$, and $\int g(H_x)_{00}\,dP=N_\rho(\mu)=\nu$ by unique ergodicity. The deviation of a Birkhoff sum of a cylinder function of length $L$ is bounded by the sum over factors $w$ of length $L$ of the maximal deviation $D_w$ of their occurrence counts. Each occurrence of $w$ comes through $\sigma$ from one of at most three ancestors of length at most $2\lvert w\rvert/3+2$, which gives polynomial growth of $D_w$ from bounded letter deviations, and summing over dyadic degrees with $m$ large gives $D(\mu)<\infty$. Two inputs are recalled from memory, original not consulted: the factor complexity $2L+1$ of the Tribonacci word and its bounded letter deviation. The constants are not explicit.

Numerically (float), at $\rho=1/2$ the maximum of $\lvert n_F(\mu)-\nu N\rvert$ at the centres of the 58 gaps found by the scan of the gap table below, over 300 starts and every $N\le30000$, is $2.79$ (`--full`, stage F1). The maximum of $\lvert n_F(\mu)-(a\#A+b\#B+c\#C)\rvert$ with the label $(a,b,c)$ and the letter counts of the bond word is 10. With the nearest integer, $\lvert n-n_F(\mu)\rvert\le3$ on these gaps for every tested chain. The default run finds $1.57$ at five gap centres for 30 starts and every $N\le5000$.

## Corollary D: an explicit constant at strong-C filling

**Corollary D** (derivation). Let $0<\rho<(\sqrt5-1)/2$, $b=\rho+\rho^2<1$, and let $k$ be the number of $C$ bonds of the chain. For every chain and every interval of consecutive sites, the $k$-particle ground state satisfies

$$
S(I)\le\frac{8}{1-\rho-\rho^2}.
$$

The proof uses two facts proved in Appendix O.2.6 of the book, in the paragraph "Strong-$C$ filling (manual application of the area law)". The chain is bipartite; write $T$ for its block of hoppings between even and odd sites, with singular values $\sigma_1\ge\sigma_2\ge\cdots$, so that the eigenvalues of $H_F$ are $\pm\sigma_i$ together with zeros.

- (i) The $C$ dimers give $\sigma_k\ge1$. The rows and columns of $T$ at the endpoints of the $C$ bonds form a $k\times k$ permuted identity matrix, because a bond between two different $C$ bonds would be the middle letter of $CAC$, $CBC$ or $CCC$, all excluded by the word facts. Singular-value min–max then gives $\sigma_k\ge1$ when $k>0$.
- (ii) The remaining matrix has norm at most $b$. After the $k$ entries of the matching are removed, each site meets at most two bonds and at most one of them is a $B$ bond, so the absolute row and column sums are at most $\rho+\rho^2=b$ and the remainder has norm at most $b$. Since the matching has rank $k$, Weyl's inequality gives $\sigma_{k+1}\le b$ whenever it is defined.

*Proof.* By (i) and (ii), $H_F$ has exactly $k$ eigenvalues at or below $-1$, exactly $k$ at or above $1$, and all others in $[-b,b]$. So exactly $k$ levels lie below $\mu=-(1+b)/2$, the $k$-particle ground state has $R=\mathbf 1_{(-\infty,\mu)}(H_F)$, and $\operatorname{dist}(\mu,\operatorname{spec}H_F)\ge(1-b)/2$. The last statement of Theorem A, that is, Lemma 3 at $\mu_F=\mu$, gives $S(I)\le4/\gamma\le8/(1-b)$. ∎

No Jordan–Wigner map and no area-law theorem is needed, and the constant is explicit. The bound $24/(1-b)+4\log2$ of Theorem A with $\delta\ge(1-b)/2$ is weaker. The default replay checks (i), (ii), the level count and the bound on 360 chains, and all intervals of these chains have $S(I)$ at most $0.132$ times the bound (float).

## Proposition C: exponential decay of correlations

**Proposition C** (derivation). In the setting of Lemma 3, so that $\lVert H\rVert\le2$, for all sites $i,j$,

$$
\lvert R_{ij}\rvert\le K_\gamma e^{-\kappa_\gamma\lvert i-j\rvert},\qquad
\kappa_\gamma=\operatorname{arcsinh}\frac{\min\{\gamma,1\}}{4},\qquad
K_\gamma=\frac{2\operatorname{arcsinh}(1/\gamma)+12}{\pi}.
$$

At the auxiliary Fermi level of Theorem A, $\gamma\ge\delta/3$.

*Proof.* If $\mu_F<-2$ then $R=0$, and if $\mu_F>2$ then $R=1$; in both cases the claim is immediate because $K_\gamma\ge12/\pi>1$. Let $-2\le\mu_F\le2$. Let $X$ be the diagonal matrix of positions and $H_\kappa=e^{\kappa X}He^{-\kappa X}$. The entries of $H_\kappa-H$ are $t_i(e^{-\kappa}-1)$ above and $t_i(e^{\kappa}-1)$ below the diagonal, so for $\kappa\ge0$ every absolute row and column sum is at most $(1-e^{-\kappa})+(e^\kappa-1)=2\sinh\kappa$, and $\lVert H_{\pm\kappa}-H\rVert\le2\sinh\kappa$ by the Schur test. If $\operatorname{dist}(z,\operatorname{spec}H)\ge\eta$ and $2\sinh\kappa\le\eta/2$, the Neumann series gives $\lVert(H_{\pm\kappa}-z)^{-1}\rVert\le2/\eta$. Since $(H_\kappa-z)^{-1}=e^{\kappa X}(H-z)^{-1}e^{-\kappa X}$, this means $\lvert(H-z)^{-1}_{ij}\rvert\le(2/\eta)e^{-\kappa\lvert i-j\rvert}$.

Write $R=\frac1{2\pi i}\oint_\Gamma(z-H)^{-1}dz$, where $\Gamma$ is the positively oriented rectangle with corners $-3\pm i$ and $\mu_F\pm i$; it encloses exactly the eigenvalues below $\mu_F$. On the right edge $z=\mu_F+iy$ the distance to the spectrum is at least $\eta=\sqrt{\gamma^2+y^2}\ge\gamma$, and on the other three edges at least 1. With $\kappa=\kappa_\gamma$ one has $2\sinh\kappa=\min\{\gamma,1\}/2\le\eta/2$ on all of $\Gamma$. The right edge contributes $\int_{-1}^1 2(\gamma^2+y^2)^{-1/2}dy=4\operatorname{arcsinh}(1/\gamma)$. The top and bottom edges have length $\mu_F+3\le5$ and contribute at most $2\cdot5$ each, and the left edge contributes at most $4$. Dividing the sum by $2\pi$ gives $K_\gamma$. ∎

Proposition C also bounds the entropy: $S(I)\le2\lVert QR(1-Q)\rVert_1\le2\sum_{i\in I,\,j\notin I}\lvert R_{ij}\rvert\le4K_\gamma e^{-\kappa_\gamma}/(1-e^{-\kappa_\gamma})^2$. This is of order $\gamma^{-2}\log(1/\gamma)$, worse than $4/\gamma$, which is why Theorem A uses the commutator route. In the default replay the ratio $\lvert R_{ij}\rvert/(K_\gamma e^{-\kappa_\gamma\lvert i-j\rvert})$ is at most $0.096$ on eight samples (float).

## The strong-C bulk gaps

**Proposition** (derivation). For $0<\rho<(\sqrt5-1)/2$ and $b=\rho+\rho^2$, the intervals $(-1,-b)$ and $(b,1)$ contain no point of $\Sigma_\rho$. Hence $\delta\ge(1-b)/2$ at $\mu=\mp(1+b)/2$.

*Proof.* By the proof of Corollary D, no finite chain has an eigenvalue in $(-1,-b)\cup(b,1)$. Let $\lambda\in\Sigma_\rho$ lie in one of these intervals and $\varepsilon>0$. As in Lemma 0 there is a unit vector $\varphi$ supported on some $[p,q]$ with $\lVert(H_x-\lambda)\varphi\rVert<\varepsilon$. Let $H'$ be the open chain on the sites $p-1,\dots,q+1$ with the bonds of $x$ between them. Its bond word $x_{p-1}\cdots x_q$ is a factor of $W$, so $H'$ is one of the finite chains above. Since $\varphi$ vanishes at $p-1$ and $q+1$, $H'\varphi=H_x\varphi$ on these sites and both vanish outside, so $\operatorname{dist}(\lambda,\operatorname{spec}H')<\varepsilon$. For $\varepsilon<\min\{\lambda+1,-b-\lambda\}$ on the left, or $\min\{\lambda-b,1-\lambda\}$ on the right, this contradicts the absence of eigenvalues of $H'$ in the interval. ∎

The densities of these gaps are $f_C$ and $1-f_C$, the labels $(0,0,1)$ and $(1,1,0)$.

## Which fillings lie in a gap

**Gap labels** (recalled from memory, original not consulted). For a minimal subshift the integrated density of states on a gap takes values in the $\mathbb Z$-module generated by the frequencies of the cylinder sets; this is the gap-labelling theorem associated with Bellissard. For the Tribonacci subshift all factor frequencies lie in $\mathbb Z[\beta]$. This step is only sketched here: the frequency of a factor is the sum of the frequencies of its at most three ancestors divided by $\beta$, and $\beta^{-1}=\beta^2-\beta-1\in\mathbb Z[\beta]$. Since $\beta$ is a unit, $\mathbb Zf_A+\mathbb Zf_B+\mathbb Zf_C=\beta^{-3}(\mathbb Z\beta^2+\mathbb Z\beta+\mathbb Z)=\mathbb Z[\beta]$. So every gap filling is $\nu=af_A+bf_B+cf_C$, and the triple $(a,b,c)$, the label, is unique because $x^3-x^2-x-1$ has no rational root and $1,\beta,\beta^2$ are linearly independent over $\mathbb Q$.

**Rational densities** (depends on the gap-labelling theorem above, recalled from memory; this note has not checked the original, and the frequency step is a sketch). Since $\mathbb Z[\beta]\cap\mathbb Q=\mathbb Z$, no rational $0<\nu<1$ is a gap filling: for every rational density, including $1/2$, $1/3$, $1/4$ and $1/5$, the Fermi energy lies in $\Sigma_\rho$, and Theorem A applies to none of them.

**Chiral partners** (derivation). With $D=\operatorname{diag}((-1)^i)$, $DHD=-H$, so $N_\rho(-E)=1-N_\rho(E)$ on gaps. Since $f_A+f_B+f_C=1$, a gap with label $(a,b,c)$ has a partner with label $(1-a,1-b,1-c)$. The fillings treated in the book are the strong-$C$ pair $(0,0,1)$, $(1,1,0)$ and the dimer pair $(0,1,1)$, $(1,0,0)$; half filling $1/2$ is not a label.

## Numerics

All numbers in this section are double-precision computations (float). Each paragraph names the chains and the replay option. Eigenvalues come from the LAPACK tridiagonal eigensolvers in scipy; all eigenvectors of a chain come from `dstevd`.

### Gap table at rho = 1/2

Five chains $(s,N)=(0,N_0)$, $(10007,N_0)$, $(45000,N_0-1)$, $(777,20000)$ and $(55555,15003)$ with $N_0=30000$; `--full`, stage F1. The eigenvalues of chain 0 are split into groups wherever the spacing exceeds a threshold. A candidate gap lies between two consecutive groups among those of at least three levels, so that isolated end states are skipped, and it is kept if every chain has at most two eigenvalues inside, the number Lemma 1 allows at the centre of a gap. Its label is the integer triple, with entries at most 12 in absolute value and value within $5/\min N$ of the mean observed density, that minimizes the largest deviation over the chains of $n_F$ at the gap centre from $a\#A+b\#B+c\#C$, where $\#A,\#B,\#C$ are the letter counts of the bond word; ties go to the smallest $\lvert a\rvert+\lvert b\rvert+\lvert c\rvert$. With threshold $10^{-3}$ there are 58 gaps, with $2\times10^{-4}$ there are 120, and every one has a label. The table lists the 16 widest. The edges and widths are those of chain 0. The last column is $\max\lvert n_F-\nu N\rvert$ at the gap centre over the 300 starts $j\cdot1009+(j^2\bmod97)$, $j<300$, and every $N\le30000$.

| Label $(a,b,c)$ | $\nu$ | Gap on chain 0 | Width | Proved open | $\max\lvert n_F-\nu N\rvert$ |
| :--- | :--- | :--- | :--- | :--- | :--- |
| $(1,1,0)$ | 0.83929 | $[0.64025,1.05888]$ | 0.4186 | strong-$C$ partner, $\rho<0.618$ | 1.57 |
| $(0,0,1)$ | 0.16071 | $[-1.05888,-0.64025]$ | 0.4186 | strong-$C$, $\rho<0.618$ | 1.57 |
| $(1,0,0)$ | 0.54369 | $[0.01020,0.36583]$ | 0.3556 | dimer partner, all $\rho$ | 1.50 |
| $(0,1,1)$ | 0.45631 | $[-0.36583,-0.01020]$ | 0.3556 | dimer, all $\rho$ | 1.50 |
| $(0,2,0)$ | 0.59120 | $[0.37054,0.43590]$ | 0.0654 | pair-block partner, all $\rho$ | 1.99 |
| $(1,-1,1)$ | 0.40880 | $[-0.43590,-0.37054]$ | 0.0654 | pair-block, all $\rho$ | 1.99 |
| $(1,0,1)$ | 0.70440 | $[0.51313,0.57809]$ | 0.0650 | no | 1.59 |
| $(0,1,0)$ | 0.29560 | $[-0.57809,-0.51313]$ | 0.0650 | no | 1.59 |
| $(0,1,2)$ | 0.61702 | $[0.43753,0.46421]$ | 0.0267 | no | 1.87 |
| $(1,0,-1)$ | 0.38298 | $[-0.46421,-0.43753]$ | 0.0267 | no | 1.87 |
| $(2,-1,0)$ | 0.79178 | $[0.61165,0.63416]$ | 0.0225 | pair-block partner, all $\rho$ | 1.86 |
| $(-1,2,1)$ | 0.20822 | $[-0.63416,-0.61165]$ | 0.0225 | pair-block, all $\rho$ | 1.86 |
| $(-1,2,2)$ | 0.36893 | $[-0.47976,-0.46512]$ | 0.0146 | no | 1.85 |
| $(2,-1,-1)$ | 0.63107 | $[0.46512,0.47976]$ | 0.0146 | no | 1.85 |
| $(1,0,2)$ | 0.86512 | $[1.05888,1.07287]$ | 0.0140 | no | 2.02 |
| $(0,1,-1)$ | 0.13488 | $[-1.07287,-1.05888]$ | 0.0140 | no | 2.02 |

### Gaps across rho

The same five chains at nine values of $\rho$; `--full`, stage F2. The grouping of the gap table is not used here: at $\rho=0.95$ it finds 118 gaps wider than $10^{-3}$, none of which carries the dimer label, although the dimer gap is proved open (stage F2 checks this). This scan is directed by labels instead. For each of the 43 labels with $\max(\lvert a\rvert,\lvert b\rvert,\lvert c\rvert)\le2$ and $0<\nu<1$, take on each chain the widest spacing among the levels with index within 12 of $\nu N$. A label counts as open if the intersection of these five intervals is nonempty, every chain has at most two eigenvalues inside it, and its width is at least six times the largest, over the chains, of the median spacing in these index windows; a label and its chiral partner count as open if either passes. The table gives the widest spacing of chain 0 near the label, an estimate of the gap from one chain. A level of chain 0 inside the gap splits it: at $\rho=1/2$ the label $(0,1,0)$ shows $0.0338$ here and $0.0650$ in the gap table, which skips isolated levels, so chain 0 has a level inside that gap. A parenthesized value marks a label not counted as open.

| $\rho$ | $(0,0,1)$ | $(0,1,1)$ | $(0,1,0)$ | $(1,-1,1)$ | $(1,0,-1)$ | $(-1,2,1)$ | $(0,1,-1)$ | Open among 43 |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| 0.2 | 0.7806 | 0.1807 | 0.0035 | 0.0181 | 0.0003 | 0.0128 | 0.0002 | 43 |
| 0.3 | 0.6599 | 0.2560 | 0.0108 | 0.0365 | 0.0021 | 0.0208 | 0.0013 | 43 |
| 0.4 | 0.5377 | 0.3169 | 0.0222 | 0.0546 | 0.0075 | 0.0242 | 0.0052 | 41 |
| 0.5 | 0.4186 | 0.3546 | 0.0338 | 0.0654 | 0.0187 | 0.0225 | 0.0140 | 40 |
| 0.6 | 0.3081 | 0.3586 | 0.0391 | 0.0653 | 0.0325 | 0.0196 | 0.0267 | 41 |
| 0.7 | 0.2122 | 0.3222 | 0.0394 | 0.0588 | 0.0372 | 0.0176 | 0.0358 | 42 |
| 0.8 | 0.1321 | 0.2459 | 0.0319 | 0.0497 | 0.0444 | 0.0141 | 0.0326 | 43 |
| 0.9 | 0.0632 | 0.1355 | 0.0176 | 0.0316 | 0.0400 | 0.0076 | 0.0158 | 37 |
| 0.95 | 0.0311 | 0.0697 | 0.0091 | 0.0173 | 0.0225 | not seen ($3.7\times10^{-3}$) | 0.0086 | 30 |

The first column is proved open for $\rho<(\sqrt5-1)/2\approx0.618$ and the second for every $\rho$. The [note on pair-block gaps](tribonacci-pair-block-gaps.md) proves the column $(1,-1,1)$ open for $\rho\le1/2$ and the column $(-1,2,1)$ for $\rho\le0.474082109375$, and the [note on their bulk gaps](tribonacci-pair-block-bulk-gaps.md) proves both open for every $0<\rho<1$. The same holds for the partners; nothing else in the table is proved open. For example, the gap with $\nu=f_B\approx0.2956$, label $(0,1,0)$, is seen open at every tested $\rho$ from $0.2$ to $0.95$. "Not seen" means only that the gap is below the resolution of this scan or that the method fails there. As $\rho\to1$ all gaps narrow and the constant $12/\delta$ of Theorem A grows.

The same scan with $\max(\lvert a\rvert,\lvert b\rvert,\lvert c\rvert)\le3$ (87 labels) sees 79 open at $\rho=1/2$ and 81 at $\rho=4/5$. Three labels near the rational fillings matter below. Their intervals are the intersections over the five chains, numerical estimates of the gaps.

| Label | $\nu$ | $\rho=1/2$ | $\rho=4/5$ |
| :--- | :--- | :--- | :--- |
| $(2,-3,0)$ | 0.20058 | $[-0.63675,-0.63417]$, width $2.57\times10^{-3}$ | $[-1.18891,-1.18745]$, width $1.46\times10^{-3}$ |
| $(2,-2,-1)$ | 0.33547 | $[-0.49924,-0.49014]$, width $9.10\times10^{-3}$ | $[-0.76518,-0.75735]$, width $7.83\times10^{-3}$ |
| $(1,-1,0)$ | 0.24809 | $[-0.59757,-0.59723]$, width $3.32\times10^{-4}$ | $[-1.06721,-1.05924]$, width $7.97\times10^{-3}$ |

### Fillings inside the spectrum: interval entropies

Chains with $N=10608=2\lfloor\lvert\sigma^{15}(A)\rvert/2\rfloor$ sites, so that the chain with $s=0$ is one of the even prefix chains of Appendix O.2.6, with starts $s=0$ and $s=20011$ at $\rho=1/2$ and $s=0$ at $\rho=4/5$; `--full`, stage F3. All eigenvectors are computed once per chain. The particle number is $n=\operatorname{round}(\nu N)$ for $\nu=1/2,1/3,1/4,1/5$, and $E_F$ is the midpoint of the highest occupied and the lowest empty level. At $\rho=1/2$ two gap fillings serve as controls: the number of levels below $-0.5456$ (label $(0,1,0)$, $\nu=f_B$) and below $0.18801$ (label $(1,0,0)$, $\nu=f_A$). The 39 lengths are the values $\operatorname{round}(4\cdot1.25^j)$ and the Tribonacci lengths from 4 to 1705, with $4\le\ell\le2585$. For each length the left ends are random in $[1500,N-1500-\ell]$: 48 for $\ell\le300$, and $\operatorname{round}(48(300/\ell)^{0.8})$ but at least 6 for longer intervals. The random generator is seeded with $12345+s$.

The slope $a$ is the least-squares slope of the mean entropy against $\log\ell$ for $\ell\ge32$, or for $\ell\ge300$. Its error is the standard deviation over 400 bootstrap resamples of the positions at each length. An interval has two cuts, so the coefficient per cut is $a/2$. The power $p$ is the best exponent in $\bar S=A\ell^p+B$ on a grid of 200 values in $[0.005,1]$; the table gives the 16th, 50th and 84th percentiles over 200 bootstrap resamples.

| $\rho$, $s$ | $\nu$ | $n$ | $E_F$ | Slope, $\ell\ge32$ | Slope, $\ell\ge300$ | Per cut | $p$: 16/50/84 |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| $1/2$, $0$ | $1/2$ | 5304 | $0$ | $0.239\pm0.023$ | $0.330\pm0.081$ | 0.119 | 0.01/0.08/0.31 |
| | $1/3$ | 3536 | $-0.4994$ | $0.136\pm0.015$ | $0.226\pm0.050$ | 0.068 | 0.30/0.58/0.92 |
| | $1/4$ | 2652 | $-0.5967$ | $0.296\pm0.011$ | $0.278\pm0.038$ | 0.148 | 0.01/0.01/0.04 |
| | $1/5$ | 2122 | $-0.6368$ | $0.218\pm0.016$ | $0.215\pm0.053$ | 0.109 | 0.01/0.12/0.24 |
| | gap $(0,1,0)$ | 3135 | $-0.5612$ | $0.017\pm0.011$ | $0.066\pm0.033$ | | |
| | gap $(1,0,0)$ | 5768 | $0.1885$ | $-0.013\pm0.013$ | $-0.013\pm0.037$ | | |
| $1/2$, $20011$ | $1/2$ | 5304 | $0$ | $0.238\pm0.020$ | $0.298\pm0.073$ | 0.119 | 0.01/0.10/0.29 |
| | $1/3$ | 3536 | $-0.4994$ | $0.146\pm0.014$ | $0.285\pm0.045$ | 0.073 | 0.33/0.54/0.78 |
| | $1/4$ | 2652 | $-0.5967$ | $0.272\pm0.009$ | $0.133\pm0.031$ | 0.136 | 0.01/0.01/0.01 |
| | $1/5$ | 2122 | $-0.6368$ | $0.172\pm0.020$ | $0.255\pm0.062$ | 0.086 | 0.22/0.40/0.59 |
| | gap $(0,1,0)$ | 3135 | $-0.5596$ | $-0.011\pm0.010$ | $-0.020\pm0.029$ | | |
| | gap $(1,0,0)$ | 5768 | $0.1880$ | $0.005\pm0.013$ | $-0.014\pm0.038$ | | |
| $4/5$, $0$ | $1/2$ | 5304 | $0$ | $0.285\pm0.011$ | $0.321\pm0.039$ | 0.142 | 0.01/0.01/0.07 |
| | $1/3$ | 3536 | $-0.7698$ | $0.309\pm0.003$ | $0.293\pm0.012$ | 0.154 | 0.01/0.01/0.01 |
| | $1/4$ | 2652 | $-1.0534$ | $0.334\pm0.004$ | $0.329\pm0.013$ | 0.167 | 0.01/0.02/0.04 |
| | $1/5$ | 2122 | $-1.1917$ | $0.216\pm0.010$ | $0.194\pm0.040$ | 0.108 | 0.01/0.01/0.01 |

- **Growth against the controls.** Every slope inside the spectrum exceeds eight bootstrap errors, and both gap controls have $\lvert a\rvert\le0.017$ on both chains. The difference between the two chains at $\rho=1/2$ is larger than the bootstrap errors, for instance $0.296$ and $0.272$ at $1/4$: the bootstrap reflects only the sampling of positions, not finite-size structure shared by one chain. Six rows at $\rho=1/2$ have a near-degenerate pair of levels at the Fermi level, and at $\nu=1/3$ the first statement fails when the other member of the pair is occupied; see the section on near-degenerate Fermi levels below.
- **Coefficients.** Averaged over the two chains, the coefficient per cut at $\rho=1/2$ is $0.119$, $0.071$, $0.142$ and $0.097$ for $\nu=1/2,1/3,1/4,1/5$; with the other member of the Fermi pair occupied it is $0.127$, $0.018$ and $0.087$ for $\nu=1/2,1/3,1/5$. At $\rho=4/5$ it is $0.142$, $0.154$, $0.167$ and $0.108$. With either choice at $\rho=1/2$, each grows from $\rho=1/2$ to $4/5$, and $\nu=1/4$ is the largest at both. For comparison, the uniform chain $\rho=1$ has $1/6$ per cut (conformal field theory with central charge 1, recalled from memory, original not consulted).
- **Calibration.** Half filling is the case for which the book proves a uniform logarithmic upper bound on interval entropies. Appendix O.2.7.1 encloses the coefficient of the typical midpoint entropy at half filling, a one-cut coefficient, as $0.12149194<c(1/2)<0.12149226$ at $\rho=1/2$. The per-cut coefficient $0.119$ of the intervals agrees with it within one bootstrap error, and so does the value $0.127$ with the other member of the chiral pair at the Fermi level occupied, and the midpoint slope $0.115\pm0.023$ below, a direct one-cut measurement. With the other member occupied in the near-degenerate midpoint chains, which include every chain with $n\ge1600$, the midpoint slope is $0.162$, above $c(1/2)$ by $1.8$ times the bootstrap error of the computed slope; see the section on near-degenerate Fermi levels. Comparing an interval with the midpoint assumes that each cut contributes $c\log\ell$; this is a heuristic, not a theorem of the book.
- **Logarithm or power.** At $\rho=4/5$ for all four fillings, and at $\rho=1/2$ for $\nu=1/2$ and $1/4$ on both chains, the data agree with a logarithm: the 84th percentile of $p$ is at most $0.31$ in these eight rows, and at most $0.07$ in six of them; the row for $\nu=1/5$ on the chain $s=0$ has $0.24$. At $\rho=1/2$ the curve for $\nu=1/3$ bends upward on both chains, with the slope for $\ell\ge300$ well above the slope for $\ell\ge32$ ($0.226$ against $0.136$ and $0.285$ against $0.146$) and $p$ percentiles from $0.30$ to $0.92$; so does $\nu=1/5$ on the chain $s=20011$ ($0.255$ against $0.172$, percentiles from $0.22$ to $0.59$). With the other member of the Fermi pair occupied, the slopes for $\ell\ge300$ become $-0.017$ and $0.030$ at $\nu=1/3$ and $0.213$ at $\nu=1/5$ on the chain $s=20011$, so the bend at $\nu=1/3$ is carried by the choice within that pair. At $\nu=1/5$ a small power cannot be excluded in this range.
- **No log-periodic oscillation.** The residuals of the logarithmic fit were fitted by a cosine in $\log\ell$. At the periods $\log\beta$, $\log\beta^2$ and $\log\beta^4$ its amplitude is below the noise reference in all 16 rows. The noise reference is the 95th percentile of the largest amplitude over periods from $0.5$ to $3$ when the residuals are replaced by Gaussian noise with the observed standard errors.
- **Maxima.** The maximum over the sampled positions also grows like $\log\ell$, with slopes from $0.108$ to $0.272$ at $\rho=1/2$ and from $0.246$ to $0.328$ at $\rho=4/5$, and $\max S/\log\ell\le0.856$ for $\ell\ge32$. Long intervals have few sampled positions, so these maxima are low estimates.

### Midpoint entropies and plateaus

Chains of $N=2n$ sites, for half lengths $n=25,50,\dots,3200$ at $\rho=1/2$ with 40 starts each and $n=50,\dots,3200$ at $\rho=4/5$ with 30 starts each, the starts drawn uniformly from $[0,300000)$ with generator seed 777; entropy of the left half $[0,n)$, which has one cut; `--full`, stage F4. The table gives the mean over starts and the slope against $\log n$ with its bootstrap error, as above.

| $\rho$ | $\nu$ | $n=25$ | 50 | 100 | 200 | 400 | 800 | 1600 | 3200 | Slope, $n\ge50$ | Slope, $n\ge400$ |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| $1/2$ | $1/2$ | 0.88 | 1.07 | 0.92 | 1.08 | 1.14 | 1.27 | 1.36 | 1.46 | $0.115\pm0.023$ | $0.152\pm0.055$ |
| | $1/3$ | 0.78 | 0.81 | 0.75 | 0.83 | 0.82 | 0.86 | 0.84 | 0.92 | $0.028\pm0.013$ | $0.042\pm0.034$ |
| | $1/4$ | 0.84 | 0.97 | 1.04 | 1.17 | 1.30 | 1.40 | 1.47 | 1.53 | $0.144\pm0.010$ | $0.109\pm0.019$ |
| | $1/5$ | 0.53 | 0.46 | 0.49 | 0.47 | 0.48 | 0.61 | 0.56 | 0.74 | $0.057\pm0.015$ | $0.108\pm0.037$ |
| | gap $(0,1,0)$ | 0.52 | 0.53 | 0.52 | 0.52 | 0.52 | 0.52 | 0.51 | 0.50 | $-0.006\pm0.009$ | $-0.012\pm0.021$ |
| | gap $(1,0,0)$ | 0.41 | 0.40 | 0.38 | 0.35 | 0.41 | 0.39 | 0.38 | 0.32 | $-0.011\pm0.012$ | $-0.041\pm0.026$ |
| $4/5$ | $1/2$ | | 1.07 | 1.15 | 1.28 | 1.51 | 1.57 | 1.41 | 1.62 | $0.128\pm0.014$ | $0.027\pm0.031$ |
| | $1/3$ | | 1.04 | 1.13 | 1.27 | 1.37 | 1.48 | 1.56 | 1.55 | $0.134\pm0.005$ | $0.091\pm0.017$ |
| | $1/4$ | | 1.01 | 1.06 | 1.19 | 1.36 | 1.46 | 1.53 | 1.66 | $0.162\pm0.005$ | $0.143\pm0.013$ |
| | $1/5$ | | 0.95 | 1.04 | 0.99 | 0.97 | 1.04 | 1.36 | 1.30 | $0.089\pm0.009$ | $0.187\pm0.024$ |

At $\rho=1/2$ the midpoint entropy grows steadily for $\nu=1/2$ and $1/4$, with slopes close to the per-cut coefficients above, and the two gap controls stay flat. For $\nu=1/3$ and $1/5$ it stays nearly constant up to $n=400$ and rises later. The half-filling row depends on the choice within near-degenerate pairs at the Fermi level for $n\ge400$; see the section on near-degenerate Fermi levels.

The nearby labels $(2,-2,-1)$ with $\nu\approx0.33547$ and $(2,-3,0)$ with $\nu\approx0.20058$ are seen open at $\rho=1/2$ (table above). On the chain $s=0$ with $N=10608$ the Fermi energies $-0.499410$ of $\nu=1/3$ and $-0.636782$ of $\nu=1/5$ lie $1.7\times10^{-4}$ and $3.6\times10^{-5}$ below the lower ends of the listed intervals. For each midpoint chain let $d=\operatorname{round}(\nu N)-n_g$, where $n_g$ is the number of levels below the centre of the listed interval of the nearby label. The table gives the number of chains with $\lvert d\rvert\le2$.

| $\rho$ | $\nu$ | Nearby label | $n=25$ | 50 | 100 | 200 | 400 | 800 | 1600 | 3200 |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| $1/2$ | $1/5$ | $(2,-3,0)$ | 40 | 40 | 40 | 40 | 40 | 40 | 40 | 1 |
| | $1/3$ | $(2,-2,-1)$ | 40 | 40 | 40 | 40 | 40 | 0 | 0 | 0 |
| | $1/4$ | $(1,-1,0)$ | 40 | 40 | 40 | 40 | 38 | 3 | 0 | 0 |
| $4/5$ | $1/5$ | $(2,-3,0)$ | | 30 | 30 | 30 | 30 | 30 | 30 | 0 |
| | $1/3$ | $(2,-2,-1)$ | | 30 | 30 | 30 | 30 | 0 | 0 | 0 |
| | $1/4$ | $(1,-1,0)$ | | 30 | 30 | 30 | 30 | 0 | 0 | 0 |

At $\rho=1/2$, for $\nu=1/5$ every chain has $\lvert d\rvert\le2$ up to $n=1600$, and the midpoint entropy stays between $0.46$ and $0.61$ there; at $n=3200$, where one chain of 40 has $\lvert d\rvert\le2$, it is $0.74$, or $0.64$ with the other member of the Fermi pair occupied in the 29 near-degenerate chains. For $\nu=1/3$, $\lvert d\rvert\le2$ holds for every chain up to $n=400$ and for none from $n=800$ on; the entropy lies between $0.75$ and $0.83$ up to $n=400$ and between $0.84$ and $0.92$ later, so the end of this plateau is not sharp in the data. A chain with $\lvert d\rvert\le2$ is a gap filling within the margin of Lemma 1 if the nearby gap is open: with $\mu$ the centre of the gap, $\lvert n-n_F(\mu)\rvert=\lvert d\rvert\le2$ and Theorem A applies, although its constant $12/\delta$ is of order $10^3$ to $10^4$ for gaps of the listed widths. The filling $\nu=1/4$ shows that this is not the whole story: its nearby gap $(1,-1,0)$ is much narrower, $\lvert d\rvert\le2$ holds for most chains up to $n=400$, and the entropy grows from the start. At $\rho=4/5$ the plateau of $\nu=1/5$, between $0.95$ and $1.04$ up to $n=800$, ends at $n=1600$, where $\lvert d\rvert\le2$ still holds, and $\nu=1/3$ grows although $\lvert d\rvert\le2$ for $n\le400$. Whether a nearby gap holds the growth down depends on its width and on the distance of the Fermi energy from it; this note does not quantify that. Every rational density has label values in $\mathbb Z[\beta]$ arbitrarily close to it. Where the corresponding gaps are open, finite chains pass through such gap fillings, and the scaling inside the spectrum shows only for chains much longer than these crossover lengths. This is an interpretation of the data, not a proof.

### Near-degenerate Fermi levels

Stage F3 prints the Fermi gap, the spacing of the highest occupied and the lowest empty level. Six of the 16 rows of the interval table have a Fermi gap below $10^{-11}$, all at $\rho=1/2$: $4.2\times10^{-12}$ for $\nu=1/2$ on both chains, $3.7\times10^{-14}$ for $\nu=1/3$ on both chains, and $2.2\times10^{-16}$ and $5.3\times10^{-15}$ for $\nu=1/5$ on the chains $s=0$ and $s=20011$. Every other row has a Fermi gap of at least $1.2\times10^{-5}$. At half filling the two levels form a chiral pair $\pm\lambda$, and $\lambda>0$ (derivation: for even $N$ the block of hoppings from even to odd sites is square and bidiagonal with the nonzero hoppings $t_0,t_2,\dots$ on its diagonal, so it is invertible and $0$ is not an eigenvalue).

The exact eigenvalues are simple, so the exact ground state is unique. The replay does not certify the computed eigenvectors at such spacings, and the state that occupies the lowest empty level in place of the highest occupied one lies above the computed state in energy only by the Fermi gap. Lemma 4 bounds the difference of any two Slater determinants (derivation): if their occupied spaces differ by $m$ orbitals, applying Lemma 4 $m$ times from their common part to each gives $\lvert S(I)-S'(I)\rvert\le4m\log2$ for every interval, independently of $\ell$ and $N$. Such a difference cannot change an asymptotic growth order. It does not control the fitted slopes: the slopes of the table are at most $0.334$, so over its span of $4.4$ in $\log\ell$ the fitted rise is at most $1.5$, less than $4\log2\approx2.77$.

For every row with a Fermi gap below $10^{-8}$, stage F3 therefore recomputes all entropies at the same positions with the lowest empty level occupied in place of the highest occupied one (float; `--full`, stage F3). The table gives the slopes of the computed state from the interval table, the slopes of this swapped state with their bootstrap errors, and the largest change of one entropy and of one position mean.

| $\rho$, $s$ | $\nu$ | Fermi gap | Slope, $\ell\ge32$: computed, swapped | Slope, $\ell\ge300$: computed, swapped | Largest change: one $S$, a mean |
| :--- | :--- | :--- | :--- | :--- | :--- |
| $1/2$, $0$ | $1/2$ | $4.2\times10^{-12}$ | $0.239$, $0.260\pm0.024$ | $0.330$, $0.411\pm0.086$ | $1.385$, $0.308$ |
| | $1/3$ | $3.7\times10^{-14}$ | $0.136$, $0.041\pm0.014$ | $0.226$, $-0.017\pm0.050$ | $0.693$, $0.548$ |
| | $1/5$ | $2.2\times10^{-16}$ | $0.218$, $0.173\pm0.019$ | $0.215$, $0.147\pm0.068$ | $0.693$, $0.303$ |
| $1/2$, $20011$ | $1/2$ | $4.2\times10^{-12}$ | $0.238$, $0.248\pm0.019$ | $0.298$, $0.336\pm0.066$ | $1.215$, $0.135$ |
| | $1/3$ | $3.7\times10^{-14}$ | $0.146$, $0.031\pm0.013$ | $0.285$, $0.030\pm0.041$ | $0.693$, $0.586$ |
| | $1/5$ | $5.3\times10^{-15}$ | $0.172$, $0.176\pm0.018$ | $0.255$, $0.213\pm0.057$ | $0.678$, $0.258$ |

Single entropies change by up to $1.385$ at half filling, close to $2\log2\approx1.386$, and by up to $0.693$, close to $\log2$, at $\nu=1/3$ and $1/5$.

- At $\nu=1/3$ the swapped state is close to flat on both chains: its slope for $\ell\ge32$ is two to three bootstrap errors above zero, and its slope for $\ell\ge300$ is consistent with zero. The rise of the computed state, including its upward bend, is carried by the choice within the pair, so these two chains do not decide whether the entropy grows at $\nu=1/3$, $\rho=1/2$.
- At $\nu=1/5$ the slope for $\ell\ge32$ is at least $0.17$ with either member, and the bend on the chain $s=20011$ is weaker in the swapped state.
- At half filling the swapped slopes for $\ell\ge32$ lie within one bootstrap error of those of the computed state. Averaged over the two chains, the coefficient per cut is $0.127$ in the swapped state against $0.119$; both lie within $0.006$ of the value $c(1/2)\approx0.1215$ of the book, less than the per-cut bootstrap error of about $0.01$ of each chain.

The two states tested are two of a continuum of states within each pair, so they show the sensitivity and do not bound it.

The midpoint chains of stage F4 are treated in the same way (float; `--full`, stage F4). At $\rho=4/5$ no chain has a Fermi gap below $10^{-8}$. At $\rho=1/2$, the number of such chains among the 40 per half length and the mean midpoint entropy with the other member occupied in them are as follows; $\nu=1/4$ and the two gap controls have no such chain.

| $\nu$ | Row | $n=25$ | 50 | 100 | 200 | 400 | 800 | 1600 | 3200 | Slope, $n\ge50$ | Slope, $n\ge400$ |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| $1/2$ | chains | 0 | 0 | 0 | 0 | 13 | 24 | 40 | 40 | | |
| | mean, swapped | 0.88 | 1.07 | 0.92 | 1.08 | 1.15 | 1.27 | 1.44 | 1.72 | 0.162 | 0.272 |
| $1/3$ | chains | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 14 | | |
| | mean, swapped | 0.78 | 0.81 | 0.75 | 0.83 | 0.82 | 0.86 | 0.84 | 0.92 | 0.028 | 0.042 |
| $1/5$ | chains | 0 | 0 | 0 | 0 | 1 | 7 | 13 | 29 | | |
| | mean, swapped | 0.53 | 0.46 | 0.49 | 0.47 | 0.48 | 0.61 | 0.54 | 0.64 | 0.040 | 0.061 |

At $\nu=1/3$ no printed mean and neither slope changes. At $\nu=1/5$ the means up to $n=1600$ stay between $0.46$ and $0.61$, and the mean at $n=3200$ drops from $0.74$ to $0.64$. At half filling every chain with $n\ge1600$ has a Fermi gap below $10^{-8}$, and the swapped means rise faster: the slope for $n\ge50$ is $0.162$, against $0.115\pm0.023$ for the computed states. Which of the two states is closer to the exact ground state is not determined here.

### Independent recomputation

Method A is the production route: all eigenvectors from LAPACK and $S=\operatorname{Tr}h(C_I)$. Method B uses no eigensolver: the eigenvalues $\lambda_n$ and $\lambda_{n+1}$ come from Sturm-sequence bisection, $\mu_F=(\lambda_n+\lambda_{n+1})/2$, the sign $\operatorname{sgn}(H-\mu_F)$ comes from the scaled Newton iteration $X\leftarrow(cX+(cX)^{-1})/2$ on dense matrices, $P=(1-\operatorname{sgn}(H-\mu_F))/2$, and $S=\sum_j\varphi(z_j)$ with $z_j$ the singular values of $Q(1-2P)(1-Q)$ and $\varphi(z)=h((1-\sqrt{1-z^2})/2)$. Method C is the symmetric eigensolver of mpmath at 40 decimal digits.

| Comparison | Chain | Fillings | Intervals | Largest difference | Option |
| :--- | :--- | :--- | :--- | :--- | :--- |
| A and B | $\rho=1/2$, $s=20011$, $N=300$ | $1/2,1/3,1/4,1/5$ | 5 | $2.4\times10^{-12}$ | default |
| A and B | $\rho=1/2$, $s=20011$, $N=2000$ | $1/3$ | 5 | $1.8\times10^{-11}$ | `--full`, F5 |
| A and B | same | $1/5$ | 5 | $8.6\times10^{-12}$ | `--full`, F5 |
| A and B | same | $1/2$ | 5 | $3.4\times10^{-11}$ | `--full`, F5 |
| A and C | $\rho=1/2$, $s=47777$, $N=120$ | $n=40$ | 3 | $1.7\times10^{-13}$ | `--full`, F5 |

The five intervals at $N=2000$ are $[0,1000)$, $[700,933)$, $[950,1031)$, $[400,1400)$ and $[1000,1013)$; the three at $N=120$ are $[0,60)$, $[30,54)$ and $[50,63)$. At $\nu=1/3$ the Fermi gap of this chain is $5.8\times10^{-6}$ and the Newton iteration runs to its limit of 100 steps; the result still agrees to $1.8\times10^{-11}$.

## Scope

The following are not proved here or not settled by the numerics.

1. **Proposition B** has only a sketch. The constant $D(\mu)$ is not explicit, and two of its inputs are recalled from memory. Theorem A itself holds for every particle number; only the translation from a density to a particle number depends on Proposition B.
2. **Fillings inside the spectrum.** For no filling inside the spectrum other than half filling is either a logarithmic upper bound or unboundedness proved. The book's proof at half filling uses structure available only at $\mu=0$: the explicit inverse of the bidiagonal even block with the alternating-charge bound, the resulting spectral distance of blocks and count of near-zero modes, the positivity of the Green function on the imaginary axis through the nonnegative coefficients of $\det(t+iH_B)$, and the zero-energy fixed point of the Schur-complement renormalization. The Combes–Thomas route of Proposition C does not replace them. Heuristically, each dyadic scale $t$ of the resolvent integral then contributes about $t^{-1}[N_\rho(\mu+t)-N_\rho(\mu-t)]$, which diverges as $t\to0$ wherever the integrated density of states has local exponent below 1 at $\mu$, so this route can give at most a bound of power-law type. That the spectrum is a Cantor set of measure zero, where such exponents are expected, is recalled from memory, original not consulted.
3. **Other gaps.** Apart from the strong-$C$ gaps for $\rho<(\sqrt5-1)/2$ and the dimer gaps for all $\rho$, no gap is proved open, for any $\rho$. The openness in the tables above is numerical, and a label that is not seen open may still have an open gap below the resolution of the scan.
4. **Rational densities in the spectrum.** This conclusion depends on the gap-labelling theorem, recalled from memory and not checked against the original here, and on the sketched claim that all factor frequencies lie in $\mathbb Z[\beta]$.
5. **$\rho=1/2$, $\nu=1/3$.** Neither growth nor its order is determined for $\ell\le2585$. On both chains the Fermi level lies in a pair of levels $3.7\times10^{-14}$ apart; with the computed state the curve bends upward with power percentiles from $0.30$ to $0.92$, and with the other member occupied the slope for $\ell\ge32$ drops to $0.041$ and $0.031$.
6. **Near-degenerate Fermi levels.** At Fermi gaps as small as those found here the computed eigenvectors at the Fermi level are not certified, and only two states of each pair with a Fermi gap below $10^{-8}$ are tested. The bound $4m\log2$ per value holds with $m$ the number of orbitals by which the computed and the exact occupied spaces differ, and $m$ is not certified either. The half-filling midpoint slope and the interval slopes at $\nu=1/3$ depend on this choice.
7. **$\rho=4/5$.** The interval entropies use one chain only and no gap control.
8. **Range of the numerics.** Interval entropies use three chains with $\ell\le2585$, a span of $4.4$ in $\log\ell$, which cannot separate $\log\ell$, $(\log\ell)^2$ and powers $p\lesssim0.1$.
9. **Other questions of the problem.** The questions about Pisot windows with $K\ge4$ and about a criterion for a Euclidean area law are not addressed.
