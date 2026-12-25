# Spectral bounds for the spatial-truncation preconditioner of the Nyman–Beurling Gram matrix

Appendix N of *Geometric Intuition of Quantum Computing* preconditions the Nyman–Beurling Gram matrix $G=G^{\mathrm{NB}}_N$ with its spatial truncation $M_N$ and proves $\lambda_{\min}(M_N^{-1}G)>1$ (remark `rem-ch34-nbb-preconditioning-and-hmatrix-obstruction`, item 3). The first item of problem `prob-ch34-arithmetic-schur-subcubic-question` asks for an analytic upper bound $\Lambda_N:=\lambda_{\max}(M_N^{-1/2}GM_N^{-1/2})=N^{o(1)}$, or polylogarithmic in $N$, proved directly and without the Mertens comparison chain through $\widetilde K_N$. This note answers the part of that item that concerns $M_N$ itself. It proves an unconditional upper bound of order $N(\ln N)^2$. It shows that any upper bound $CN^\theta$ with $\theta<1$ already gives a zero-free half-plane of $\zeta$, so $\Lambda_N=N^{o(1)}$ implies the Riemann hypothesis. And it shows that $\Lambda_N$ is not polylogarithmic. Whether $\Lambda_N=N^{o(1)}$ stays open, also when the frozen Riemann hypothesis theorem may be used.

- For $N\ge2$, $\Lambda_N\ge 1+\frac{N}{N-1}\sum_{m=N}^{2N-1}\frac{(M(m)-\beta_N)^2}{m(m+1)}$. Here $M$ is the Mertens function, $\beta_N=M(N)-N\,\check m(N)+1$ and $\check m(x)=\sum_{n\le x}\mu(n)/n$ (Theorem A; derivation, and the identities it rests on are also checked in exact arithmetic for $N\le200$ and at five larger $N$).
- If $\Lambda_N\le CN^\theta$ for all large $N$, with $0\le\theta<1$, then $\zeta(s)\ne0$ for $\operatorname{Re}s>\frac{1+\theta}{2}$. In particular $\Lambda_N=N^{o(1)}$ implies the Riemann hypothesis (Corollary A′; derivation).
- For $N\ge3$, $\Lambda_N\le 1+\operatorname{tr}\bigl(M_N^{-1}(G-M_N)\bigr)\le 1+24N(\ln N)^2+118N\ln N+350N$. The proof uses no information about the zeros of $\zeta$ (Theorem U; derivation, and its lemmas and column bounds are also checked in floating point at a few sizes, and the arithmetic of its ledger for $3\le N\le10^6$).
- $\Lambda_N\ge\exp\bigl((\sqrt2+o(1))\sqrt{\ln N}/\ln\ln N\bigr)$ as $N\to\infty$, so $\Lambda_N$ is not $O((\ln N)^C)$ for any $C$ (Theorem S; derivation from the prime number theorem, and its lemmas are also spot-checked in floating point).
- Theorems A, U and S also hold for the refinements $M_N^+$ and $M_N^{\mathrm{full}}$. In the simplified form of Theorem A the factor $\frac1{4N^2}$ becomes $\frac1{8N^2}$ and the sum starts at $m=N+1$ (Sections 2–4; derivation).
- At the eight computed sizes from $N=64$ to $N=4096$, $\Lambda_N/(\ln N)^2$ lies between $0.3395$ (at $N=512$) and $0.3826$ (at $N=4096$). The value $13.20$ that the book quotes at $N=512$ is the condition number of $G$ relative to $M_N^+$. Relative to $M_N$ it is $13.21$ (Section 5; floating point).

Evidence is stated with each result. *Derivation* means that the proof is written out here. *Exact computation* means integer or rational arithmetic done by the replay. *Floating point* means double precision without interval enclosures. *Literature, from memory* means a published result recalled without consulting the original. No proof below depends on such a result. The closed form for $G$ that the book quotes is used only in the numerics, and the replay compares it there with an independent evaluation.

## Replay

From the repository root, run the [replay](replay/nb-truncation-preconditioner-bounds-certificate.py) with Python 3, NumPy, SciPy and mpmath. It was tested with Python 3.13, NumPy 2.5, SciPy 1.18 and mpmath 1.3.

~~~sh
python3 -B experiments/quantum-geometry/replay/nb-truncation-preconditioner-bounds-certificate.py
~~~

It fixes BLAS to one thread and reads and writes no files. On a shared four-core machine with load average between 9 and 13 it took 4 to 8 seconds. It prints 186 checks and ends with `RESULT: as stated` and exit status 0. Each floating-point check prints the two numbers it compares and the tolerance it allows, which for some checks is zero. Two further lines, marked `[info]`, state cases in which there is nothing to compare; they are not counted as checks. The checks cover the following:

- the identities of Theorem A, in exact arithmetic, for every $N\le200$ and for every $m\in[N,2N)$ at $N=256,512,\dots,4096$;
- the rows $N=64,128,256,512$ of the table in Section 5, to within $10^{-6}$ (the trace column, given to four decimals, to within $10^{-4}$);
- the row $N=512$ again by a second route that shares no code for $G$ or for the eigenvalues with the first;
- Theorem A $\le\Lambda_N\le$ Theorem U at the same $N$, together with the column bounds from the proof of Theorem U, and the arithmetic of its ledger: the sum of the ledger rows of Section 3.4 is at most the right side of Theorem U for $3\le N\le10^6$;
- Lemmas 3 and 4 on six boundary cases and sixteen random instances;
- Lemma S3 for $y\le19$, where for $y=2$ only part (a) has content, because $\mathcal D=\{1,2\}$ lies in one window;
- Lemmas S1 and S2 on the instance $y=7$, $N=200000$ built in Section 4, on six instances at the edges of their hypotheses, and on twelve random instances. For Lemma S1 the edge instances have two periods $k'=2k$, so that two large values of $g$ add up. For Lemma S2 they have $k$ just above $N/3$ and $X$ up to $N^2/9$, where the cross term matters. Where $N$ is $256$ or $512$, the heads and the full tails of the edge instances also come from the matrices of the main route. One random instance of Lemma S2 has a negative bound and gives an `[info]` line.

The integrals in the lemma checks are computed piece by piece in closed form and evaluated in floating point. The constants of Theorem U are checked only as ledger arithmetic: at the computed sizes the traces and the sums of the column bounds lie well below the bound.

The option `--rows 1024 2048 3072 4096` repeats the main-route checks for the other rows of the table. On the same machine, at load average 10 to 14, `--rows 1024 2048` printed 40 checks in 46 to 48 seconds, and `--rows 3072 4096` printed 38 checks in 7 to 9 minutes.

## 1. Setting

Write $\{x\}=x-\lfloor x\rfloor$. For $N\ge2$ and $c\in\mathbb R^N$ put $g_c(u)=\sum_{a=1}^Nc_a\{u/a\}$. With $u=1/x$ and $f_a(x)=\{1/(ax)\}$, appendix N defines

$$
G_{ab}=\int_0^\infty\Bigl\{\frac ua\Bigr\}\Bigl\{\frac ub\Bigr\}\frac{du}{u^2}=\int_0^\infty f_af_b\,dx,\qquad
(M_N)_{ab}=\int_0^N\Bigl\{\frac ua\Bigr\}\Bigl\{\frac ub\Bigr\}\frac{du}{u^2},\qquad
(M_N^{\mathrm{full}})_{ab}=\int_0^{N+1}\Bigl\{\frac ua\Bigr\}\Bigl\{\frac ub\Bigr\}\frac{du}{u^2},
$$

and $M_N^+=M_N+\mathbf u_N\mathbf u_N^\top$ with $(\mathbf u_N)_a=\bigl(\lfloor N/a\rfloor-\kappa_N/a\bigr)/\sqrt{N(N+1)}$, where $\kappa_m=m(m+1)\ln(1+\frac1m)$. Thus $c^\top Gc=\int_0^\infty g_c^2u^{-2}du$. For symmetric $A$ and positive definite $B$, $\lambda_{\max}(A,B)$ and $\lambda_{\min}(A,B)$ denote the extreme eigenvalues of $B^{-1}A$, that is, the extreme values of $c^\top Ac/c^\top Bc$. Put

$$
\Lambda_N=\lambda_{\max}(G,M_N),\qquad \mathcal T(c)=c^\top(G-M_N)c=\lVert g_c\rVert^2,\qquad \lVert f\rVert^2:=\int_N^\infty f(u)^2\,\frac{du}{u^2}.
$$

The book writes the head identity below as $U_N^\top\Lambda_NU_N$ with a diagonal matrix $\Lambda_N$. In this note $\Lambda_N$ always denotes the largest generalized eigenvalue.

Arithmetic notation: $\mu$ is the Möbius function, $M(x)=\sum_{n\le x}\mu(n)$, $\check m(x)=\sum_{n\le x}\mu(n)/n$, and for real $T>0$, $\check m_T=\sum_{e<T}\mu(e)/e$ (strict inequality). The accent keeps this function apart from the index $m$.

For $c\in\mathbb R^N$ and integers $j\ge1$, $m\ge0$ let

$$
\alpha=\sum_{a=1}^N\frac{c_a}{a},\qquad J_j=\sum_{a\le N,\ a\mid j}c_a,\qquad S_m=\sum_{j\le m}J_j=\sum_{a=1}^Nc_a\Bigl\lfloor\frac ma\Bigr\rfloor .
$$

**Proposition 1 (head identity; derivation, as in the book).** For every integer $m\ge0$, $g_c(u)=\alpha u-S_m$ on $(m,m+1)$, and

$$
c^\top M_Nc=\Delta_N\alpha^2+\sum_{m=1}^{N-1}\frac{z_m^2}{m(m+1)},\qquad z_m=S_m-\alpha\kappa_m,\qquad \Delta_N=1+\sum_{m=1}^{N-1}\Bigl(1-m(m+1)\ln^2\bigl(1+\tfrac1m\bigr)\Bigr).
$$

*Proof.* No multiple of any $a\le N$ lies in $(m,m+1)$. So $\lfloor u/a\rfloor=\lfloor m/a\rfloor$ there, and $g_c=\sum_ac_a(u/a-\lfloor m/a\rfloor)=\alpha u-S_m$. The interval $(0,1)$ contributes $\int_0^1\alpha^2\,du=\alpha^2$. For $m\ge1$ put $\ell_m=\ln(1+\frac1m)$ and $w_m=\frac1{m(m+1)}$. Since $\ell_m/w_m=\kappa_m$,

$$
\int_m^{m+1}(\alpha u-S_m)^2\frac{du}{u^2}=\alpha^2-2\alpha S_m\ell_m+S_m^2w_m=w_m\bigl(S_m-\alpha\kappa_m\bigr)^2+\alpha^2\bigl(1-m(m+1)\ell_m^2\bigr).
$$

Summing over $0\le m\le N-1$ gives the identity. $\square$

Each term $1-m(m+1)\ln^2(1+\frac1m)$ is positive, because $\ln(1+x)<x/\sqrt{1+x}$ for $x>0$. Hence $\Delta_N\ge1$.

*Coordinates.* For $j<N$, $J_j$ involves only $c_1,\dots,c_{N-1}$. So Möbius inversion recovers $c_a=\sum_{d\mid a}\mu(a/d)J_d$ for $a<N$, and then $c_N=N\bigl(\alpha-\sum_{a<N}c_a/a\bigr)$. Hence $c\mapsto(\alpha,J_1,\dots,J_{N-1})$ is a linear bijection, and so is $c\mapsto\nu$ with

$$
\nu_0=\sqrt{\Delta_N}\,\alpha,\qquad \nu_m=\frac{z_m}{\sqrt{m(m+1)}}\quad(1\le m\le N-1),\qquad c^\top M_Nc=\lvert\nu\rvert^2 .
$$

In particular $M_N\succ0$. Let $w_0,\dots,w_{N-1}$ be the vectors with $\nu(w_i)=e_i$. They form an $M_N$-orthonormal basis.

*The refinements.* On $(N,N+1)$ also $g_c=\alpha u-S_N$, and the computation in the proof gives

$$
\int_N^{N+1}g_c^2\frac{du}{u^2}=\frac{(S_N-\alpha\kappa_N)^2}{N(N+1)}+s_N\alpha^2,\qquad s_N=1-N(N+1)\ln^2(1+\tfrac1N)>0 .
$$

Since $\mathbf u_N^\top c=(S_N-\kappa_N\alpha)/\sqrt{N(N+1)}$,

$$
M_N^{\mathrm{full}}=M_N^++s_N\,\mathbf d\mathbf d^\top,\qquad \mathbf d_a=\frac1a,\qquad M_N\preceq M_N^+\preceq M_N^{\mathrm{full}} .
$$

Therefore $\lambda_{\max}(G,M_N)\ge\lambda_{\max}(G,M_N^+)\ge\lambda_{\max}(G,M_N^{\mathrm{full}})$, and every upper bound for $\Lambda_N$ holds for the two refinements. The same ordering holds for $\lambda_{\min}$.

*The lower end (the book's argument).* Suppose $g_c=0$ almost everywhere on $(0,\infty)$. Then $\alpha=0$ from $(0,1)$, every $S_m$ and every $J_j$ vanishes, and $c=0$. So $G\succ0$. Moreover $c^\top(G-M_N^{\mathrm{full}})c=\int_{N+1}^\infty g_c^2u^{-2}du$, and $g_c$ has period $\operatorname{lcm}(1,\dots,N)$. If this integral vanishes, then $g_c=0$ almost everywhere on $(0,\infty)$ and $c=0$. Hence $M_N\preceq M_N^+\preceq M_N^{\mathrm{full}}\prec G$, and $\lambda_{\min}(G,M_N)\ge\lambda_{\min}(G,M_N^+)>1$.

## 2. The Möbius window: Theorem A and Corollary A′

The zero-slope Möbius vector of appendix N is

$$
c^{\mathrm{M\ddot ob}}_a=\mu(a)\quad(a<N),\qquad c^{\mathrm{M\ddot ob}}_N=-N\sum_{a<N}\frac{\mu(a)}a .
$$

Its slope is $\alpha=\sum_{a<N}\mu(a)/a+c_N/N=0$.

**Lemma 1 (classical; derivation).** $\lvert \check m(x)\rvert\le1$ for all $x\ge1$, and $\lvert \check m_T\rvert\le1$ for all $T>0$.

*Proof.* For an integer $x\ge1$, $\sum_{n\le x}\mu(n)\lfloor x/n\rfloor=\sum_{k\le x}\sum_{n\mid k}\mu(n)=1$. Hence

$$
x\,\check m(x)-1=\sum_{n\le x}\mu(n)\Bigl(\frac xn-\Bigl\lfloor\frac xn\Bigr\rfloor\Bigr)=\sum_{2\le n\le x}\mu(n)\Bigl\{\frac xn\Bigr\},
$$

which has absolute value at most $x-1$. So $\frac2x-1\le \check m(x)\le1$. The function $\check m$ is constant between consecutive integers, $\check m_T=\check m(\lceil T\rceil-1)$, and $\check m(0)=0$. $\square$

**Lemma A (derivation; exact computation for $N\le200$ and at $N=256,\dots,4096$).** For $c=c^{\mathrm{M\ddot ob}}$:

1. $S_m=1$ for $1\le m\le N-1$. So $g_c=0$ on $(0,1)$, $g_c=-1$ on $(1,N)$, and $c^\top M_Nc=1-\frac1N$.
2. $g_c=M(m)-\beta_N$ on $(m,m+1)$ for $N\le m\le2N-1$, where $\beta_N=M(N)-N\,\check m(N)+1$.
3. $g_c=E_N:=N\,\check m(N)-1$ on $(N,N+1)$, and $\lvert E_N\rvert\le N-1$.

*Proof.* (1) For $m<N$, $\lfloor m/N\rfloor=0$ and $S_m=\sum_{a\le m}\mu(a)\lfloor m/a\rfloor=1$. Then Proposition 1 gives $c^\top M_Nc=\sum_{m=1}^{N-1}\frac1{m(m+1)}=1-\frac1N$.

(2) Let $N\le m<2N$. For $N\le a\le m$, $\lfloor m/a\rfloor=1$, so $\sum_{a<N}\mu(a)\lfloor m/a\rfloor=1-\bigl(M(m)-M(N-1)\bigr)$. Also $\lfloor m/N\rfloor=1$, so $S_m=1-M(m)+M(N-1)+c_N$. Since $c_N=-N\bigl(\check m(N)-\mu(N)/N\bigr)=\mu(N)-N\,\check m(N)$ and $M(N-1)+\mu(N)=M(N)$, this gives $S_m=\beta_N-M(m)$. By Proposition 1, $g_c=-S_m=M(m)-\beta_N$.

(3) Put $m=N$ in (2): $g_c=M(N)-\beta_N=N\,\check m(N)-1$. The bound on $E_N$ is the inequality $\lvert x\,\check m(x)-1\rvert\le x-1$ from the proof of Lemma 1. $\square$

The replay checks (1) and (2) in exact arithmetic. It checks the rational identities $\alpha=0$ and $\beta_N-c_N=1+M(N-1)$ for every $2\le N\le200$. At the same $N$ and at $N=256,512,1024,2048,4096$ it checks the integer identities $\sum_{a<N}\mu(a)\lfloor m/a\rfloor=1$ for every $m<N$ and $\sum_{a<N}\mu(a)\lfloor m/a\rfloor=1+M(N-1)-M(m)$ for every $m\in[N,2N)$.

**Theorem A (derivation).** For $N\ge2$,

$$
\Lambda_N\ \ge\ 1+\frac{N}{N-1}\sum_{m=N}^{2N-1}\frac{(M(m)-\beta_N)^2}{m(m+1)}\ \ge\ 1+\frac1{4N^2}\sum_{m=N}^{2N-1}\bigl(M(m)-\beta_N\bigr)^2 .
$$

Moreover $\lambda_{\max}(G,M_N^+)\ge\lambda_{\max}(G,M_N^{\mathrm{full}})\ge1+\frac1{8N^2}\sum_{m=N+1}^{2N-1}\bigl(M(m)-\beta_N\bigr)^2$.

*Proof.* Take $c=c^{\mathrm{M\ddot ob}}$. Then $\Lambda_N\ge c^\top Gc/c^\top M_Nc=1+\mathcal T(c)/c^\top M_Nc$. By Lemma A(2), $\mathcal T(c)\ge\int_N^{2N}g_c^2u^{-2}du=\sum_{m=N}^{2N-1}\frac{(M(m)-\beta_N)^2}{m(m+1)}$, and $c^\top M_Nc=\frac{N-1}N$. The second inequality uses $m(m+1)\le(2N-1)2N<4N^2$ and $\frac N{N-1}\ge1$.

For $M_N^{\mathrm{full}}$, Lemma A(3) gives $c^\top M_N^{\mathrm{full}}c=1-\frac1N+\frac{E_N^2}{N(N+1)}<2$. The tail satisfies $c^\top(G-M_N^{\mathrm{full}})c\ge\sum_{m=N+1}^{2N-1}\frac{(M(m)-\beta_N)^2}{m(m+1)}\ge\frac1{4N^2}\sum_{m=N+1}^{2N-1}(M(m)-\beta_N)^2$. Since $\alpha=0$, $c^\top M_N^+c=c^\top M_N^{\mathrm{full}}c$, so the same vector gives the bound for $M_N^+$. $\square$

The bound is weak in value. At $N=512$ it gives $1.0185$, while the Rayleigh quotient of the same vector is $1.0356$ (floating point, replay). What it is good for is the following corollary.

**Corollary A′ (derivation).** Let $0\le\theta<1$. Suppose there are $C$ and $N_0\ge2$ with $\Lambda_N\le CN^\theta$ for all $N\ge N_0$. Then $\zeta(s)\ne0$ for $\operatorname{Re}s>\frac{1+\theta}2$. The same holds with $\lambda_{\max}(G,M_N^+)$ in place of $\Lambda_N$. In particular, $\Lambda_N=N^{o(1)}$ implies the Riemann hypothesis.

*Proof.* By Theorem A, for $N\ge N_0$,

$$
\sum_{m=N}^{2N-1}\bigl(M(m)-\beta_N\bigr)^2\le4N^2(\Lambda_N-1)\le4CN^{2+\theta}. \tag{A1}
$$

*Step 1 (neighbouring windows).* Let $N\ge N_0$ and $N'=\lfloor3N/2\rfloor$. The windows $[N,2N)$ and $[N',2N')$ share the integers of $[N',2N)$, at least $N/2$ of them. For each shared $m$, $(\beta_N-\beta_{N'})^2\le2(M(m)-\beta_N)^2+2(M(m)-\beta_{N'})^2$. Summing over the shared $m$ and using (A1) for $N$ and for $N'\le\frac32N$,

$$
\frac N2(\beta_N-\beta_{N'})^2\le8CN^{2+\theta}+8C\Bigl(\frac32N\Bigr)^{2+\theta}\le35\,CN^{2+\theta},\qquad\text{so}\qquad\lvert\beta_N-\beta_{N'}\rvert\le\sqrt{70C}\,N^{\frac{1+\theta}2}.
$$

*Step 2 (the chain).* Let $N_{k+1}=\lfloor3N_k/2\rfloor$, starting from $N_0$. Then $\frac54N_k\le N_{k+1}\le\frac32N_k$. By Step 1, $\lvert\beta_{N_k}\rvert\le\lvert\beta_{N_0}\rvert+\sqrt{70C}\sum_{i<k}N_i^{(1+\theta)/2}$. The $N_i$ grow geometrically, so $\lvert\beta_{N_k}\rvert\le C_1N_k^{(1+\theta)/2}$ for a constant $C_1$.

*Step 3 (mean square of $M$).* For $m\in[N_k,2N_k)$, $M(m)^2\le2(M(m)-\beta_{N_k})^2+2\beta_{N_k}^2$. By (A1) and Step 2, $\sum_{m=N_k}^{2N_k-1}M(m)^2\le C_2N_k^{2+\theta}$. The windows $[N_k,2N_k)$ cover $[N_0,\infty)$, because $N_{k+1}<2N_k$. Let $X\ge N_0$ be an integer. The interval $[X,2X)$ meets only windows with $N_k\in(X/2,2X)$, and there are at most eight of them because $N_{k+1}\ge\frac54N_k$. Hence $\sum_{m=X}^{2X-1}M(m)^2\le C_3X^{2+\theta}$. Since $M(t)=M(\lfloor t\rfloor)$, it follows that $\int_X^{2X}M(t)^2t^{-2}dt\le C_3X^\theta$.

*Step 4 (analytic continuation).* Let $s=\sigma+i\tau$ with $\sigma>\frac{1+\theta}2$, and let $X\ge N_0$ be an integer. By Cauchy–Schwarz,

$$
\Bigl\lvert\int_X^{2X}M(t)\,t^{-s-1}dt\Bigr\rvert\le\Bigl(\int_X^{2X}\frac{M(t)^2}{t^2}dt\Bigr)^{1/2}\Bigl(\int_X^{2X}t^{-2\sigma}dt\Bigr)^{1/2}\le C_4X^{\frac{1+\theta}2-\sigma}.
$$

Summing over $X=2^jN_0$ shows that $\int_1^\infty M(t)t^{-s-1}dt$ converges uniformly on compact subsets of $\{\sigma>\frac{1+\theta}2\}$. So $F(s)=s\int_1^\infty M(t)t^{-s-1}dt$ is analytic there.

*Step 5.* For $\sigma>1$, partial summation gives $F(s)=\sum_n\mu(n)n^{-s}=1/\zeta(s)$. The set $\Omega=\{\sigma>\frac{1+\theta}2\}\setminus\{1\}$ is connected, $\zeta$ and $F$ are analytic on $\Omega$, and $\zeta F=1$ for $\sigma>1$. By the identity theorem, $\zeta F=1$ on $\Omega$, so $\zeta$ has no zero in $\Omega$. At $s=1$ it has a pole.

For $M_N^+$ the same proof runs with the windows $[N+1,2N)$, with $8$ in place of $4$ in (A1), and with at least $N/4$ shared integers in Step 1 when $N\ge3$ (there are none when $N=2$), so the chain starts at $\max(N_0,3)$. If $\Lambda_N=N^{o(1)}$, the hypothesis holds for every $\theta>0$, so $\zeta$ has no zero with real part above $\frac12$. $\square$

## 3. An unconditional upper bound: Theorem U

**Theorem U (derivation).** For $N\ge3$,

$$
\Lambda_N\ \le\ 1+\operatorname{tr}\bigl(M_N^{-1}(G-M_N)\bigr)\ \le\ 1+24N(\ln N)^2+118N\ln N+350N .
$$

By Section 1 the same bound holds for $\lambda_{\max}(G,M_N^+)$ and $\lambda_{\max}(G,M_N^{\mathrm{full}})$. Throughout this section $L=\ln N$.

### 3.1 Reduction to a trace

Since $G-M_N\succeq0$, the eigenvalues of $M_N^{-1/2}(G-M_N)M_N^{-1/2}$ are nonnegative. The largest of them, $\Lambda_N-1$, is therefore at most their sum. In the $M_N$-orthonormal basis of Section 1 this sum is $\sum_{i=0}^{N-1}\mathcal T(w_i)$. So it suffices to bound each $\mathcal T(w_i)$.

### 3.2 Dilated Möbius vectors and the basis

For $1\le d\le N-1$ define $c^{(d)}$ by $c^{(d)}_a=\mu(a/d)$ if $a<N$ and $d\mid a$, $c^{(d)}_a=0$ for the other $a<N$, and $c^{(d)}_N=-\frac Nd\,\check m_{N/d}$. For $j<N$,

$$
J_j(c^{(d)})=\sum_{a\mid j,\ d\mid a}\mu(a/d)=[d\mid j]\sum_{e\mid j/d}\mu(e)=[j=d],
\qquad
\alpha(c^{(d)})=\frac1d\,\check m_{N/d}-\frac1d\,\check m_{N/d}=0,
$$

and

$$
g_{c^{(d)}}=\varphi_d:=\sum_{e<N/d}\mu(e)\Bigl\{\frac u{de}\Bigr\}-\frac Nd\,\check m_{N/d}\Bigl\{\frac uN\Bigr\}.
$$

A vector is determined by $(\alpha,J_1,\dots,J_{N-1})$. The vector $w_0$ has $\alpha=\Delta_N^{-1/2}$ and $z=0$, that is, $S_m=\alpha\kappa_m$. For $1\le m\le N-1$, $w_m$ has $\alpha=0$ and $S_j=\sqrt{m(m+1)}\,\delta_{jm}$. So $J=\sqrt{m(m+1)}(\delta_m-\delta_{m+1})$, with no $\delta_N$ term when $m=N-1$. Since $c\mapsto(\alpha,J)$ is linear and injective,

$$
w_m=\sqrt{m(m+1)}\bigl(c^{(m)}-c^{(m+1)}\bigr)\quad(1\le m\le N-2),\qquad w_{N-1}=\sqrt{(N-1)N}\;c^{(N-1)}.
$$

Hence $\mathcal T(w_m)=m(m+1)\lVert\varphi_m-\varphi_{m+1}\rVert^2$ and $\mathcal T(w_{N-1})=(N-1)N\lVert\varphi_{N-1}\rVert^2$.

**Lemma 2 (decomposition; derivation).** For $1\le m\le N-2$ let $\mathcal E_m=\{e\ge1:e<\frac N{m+1}\}$ and $\mathcal U_m=\{e\ge1:\frac N{m+1}\le e<\frac Nm\}$, and put

$$
D_{m,e}=\Bigl\{\frac u{me}\Bigr\}-\Bigl\{\frac u{(m+1)e}\Bigr\},\qquad B_A=\Bigl\{\frac uA\Bigr\}-\frac NA\Bigl\{\frac uN\Bigr\}.
$$

Then

$$
\varphi_m-\varphi_{m+1}=\sum_{e\in\mathcal E_m}\mu(e)D_{m,e}+\sum_{e\in\mathcal U_m}\mu(e)B_{me}-\frac{N\,\check m_{N/(m+1)}}{m(m+1)}\Bigl\{\frac uN\Bigr\}.
$$

*Proof.* The sum in $\varphi_m$ runs over $e<N/m$, that is, over $\mathcal E_m\cup\mathcal U_m$. The sum in $\varphi_{m+1}$ runs over $\mathcal E_m$. Pairing the terms with $e\in\mathcal E_m$ gives the first sum. Since $\check m_{N/m}=\check m_{N/(m+1)}+\sum_{e\in\mathcal U_m}\mu(e)/e$,

$$
\frac Nm\,\check m_{N/m}-\frac N{m+1}\,\check m_{N/(m+1)}=\sum_{e\in\mathcal U_m}\mu(e)\frac N{me}+\frac{N\,\check m_{N/(m+1)}}{m(m+1)}.
$$

So the $\{u/N\}$ terms combine with the terms of $\varphi_m$ for $e\in\mathcal U_m$ into $\sum_{\mathcal U_m}\mu(e)B_{me}$, and what remains is the last term. $\square$

Each integer $e$ with $1\le e<N$ lies in exactly one set $\mathcal U_m$ with $m\ge1$ (defined by the same formula for every $m$), namely $m=\lceil N/e\rceil-1$; for $e=1$ this is $m=N-1$. For $e\in\mathcal U_m$ the number $A=me$ satisfies $\frac N2\le\frac{mN}{m+1}\le A<N$. The number $r=N-A$ satisfies $1\le r\le\frac N{m+1}$.

### 3.3 Two tail estimates

**Lemma 3 (derivation).** Let $m,e\ge1$, $P=me$, $Q=(m+1)e$ and $X=m(m+1)e$. Then

$$
\lVert D_{m,e}\rVert^2\le\frac{5+2\ln^+(X/N)}{X}.
$$

*Proof.* Since $\frac1P-\frac1Q=\frac1X$, $D=\frac uX-k(u)$ with $k(u)=\lfloor u/P\rfloor-\lfloor u/Q\rfloor$. Also $\lvert D\rvert<1$, because $D$ is a difference of two fractional parts. Let $0\le u<X$ and $i=\lfloor u/Q\rfloor\in\{0,\dots,m-1\}$. Then $u/P\in[\,i+\frac im,\ i+1+\frac{i+1}m)$. So $\lfloor u/P\rfloor\in\{i,i+1\}$, with the value $i+1$ exactly when $u\ge(i+1)P$. Hence, on $[0,X)$, $k$ is the indicator function of $\bigcup_{j=1}^m[jP,jQ)$, and

$$
\int_{jP}^{jQ}\frac{du}{u^2}=\frac1{jP}-\frac1{jQ}=\frac1{jX}.
$$

If $X\le N$, then $\lVert D\rVert^2\le\int_N^\infty u^{-2}du=\frac1N\le\frac1X$. If $X>N$, use $D^2\le2u^2/X^2+2k^2$ on $[N,X)$ and $D^2<1$ beyond $X$:

$$
\lVert D\rVert^2\le\frac{2(X-N)}{X^2}+2\sum_{j=j_0}^m\frac1{jX}+\frac1X.
$$

Here $j_0=\lfloor N/Q\rfloor+1$ is the first $j$ with $jQ>N$; an interval cut at $N$ only loses mass. Since $j_0>N/Q$, $\sum_{j=j_0}^m\frac1j\le\frac1{j_0}+\ln\frac m{j_0}\le1+\ln\frac{mQ}N=1+\ln\frac XN$. The total is at most $\frac{5+2\ln(X/N)}X$. $\square$

**Lemma 4 (derivation).** Let $\frac N2\le A<N$ and $r=N-A$. Then

$$
\lVert B_A\rVert^2\le\frac r{NA}\Bigl(10+2\ln^+\frac Ar\Bigr).
$$

*Proof.* Let $k=\lfloor u/N\rfloor$ and $j=\lfloor u/A\rfloor$. Then $B_A=\frac NAk-j=\frac rAk-(j-k)$. Also $B_A\in(-2,1)$, because $\{u/A\}\in[0,1)$ and $\frac NA\{u/N\}\in[0,2)$. Let $n=\lfloor A/r\rfloor\ge1$ and $Y=nN$. For $u\in[iN,(i+1)N)$ with $0\le i\le n-1$, $u/A\in[\,i+\frac{ir}A,\ i+1+\frac{(i+1)r}A)$ and $\frac{(i+1)r}A\le1$. So $j\in\{i,i+1\}$, with the value $i+1$ exactly when $u\ge(i+1)A$. Hence, on $[N,Y)$, $j-k$ is the indicator function of $\bigcup_{i=2}^n[iA,iN)$; the interval $[A,N)$ lies below $N$. On $[N,Y)$ use $B_A^2\le2(\frac rAk)^2+2(j-k)^2$ and $k\le u/N$:

$$
\int_N^Y2\Bigl(\frac rA\Bigr)^2\frac{u^2}{N^2}\frac{du}{u^2}\le\frac{2r^2Y}{A^2N^2}=\frac{2r^2n}{A^2N}\le\frac{2r}{AN},\qquad
2\sum_{i=2}^n\int_{iA}^{iN}\frac{du}{u^2}=\frac{2r}{AN}\sum_{i=2}^n\frac1i\le\frac{2r}{AN}\ln\frac Ar .
$$

Beyond $Y$, $B_A^2<4$, and $Y\ge\frac A{2r}N$ because $n\ge\frac A{2r}$ when $\frac Ar\ge1$. So $\int_Y^\infty B_A^2u^{-2}du\le\frac4Y\le\frac{8r}{AN}$. The three parts add up to $\frac r{AN}(10+2\ln^+\frac Ar)$. $\square$

### 3.4 Assembly and the constants

*The columns $1\le m\le N-2$.* By Lemma 2 and Minkowski's inequality, $\lVert\varphi_m-\varphi_{m+1}\rVert\le\xi_m+\upsilon_m+\rho_m$ with

$$
\xi_m=\sum_{e\in\mathcal E_m}\lVert D_{m,e}\rVert,\qquad \upsilon_m=\sum_{e\in\mathcal U_m}\lVert B_{me}\rVert,\qquad \rho_m=\frac{N\lvert \check m_{N/(m+1)}\rvert}{m(m+1)}\Bigl\lVert\Bigl\{\frac uN\Bigr\}\Bigr\rVert .
$$

By $(x+y+z)^2\le3(x^2+y^2+z^2)$, $\mathcal T(w_m)\le3m(m+1)(\xi_m^2+\upsilon_m^2+\rho_m^2)$. The three parts are bounded separately. The bounds use $\sum_{e<x}e^{-1/2}\le2\sqrt x$, $H_n=\sum_{j\le n}\frac1j\le1+\ln n$, Lemma 1 and $L=\ln N$.

- *E-terms.* For $e\in\mathcal E_m$, $X=m(m+1)e<mN$, so $\ln^+(X/N)\le L$. Lemma 3 gives $\lVert D_{m,e}\rVert^2\le\frac{5+2L}{m(m+1)e}$. Then $\xi_m\le\sqrt{\frac{5+2L}{m(m+1)}}\cdot2\sqrt{\frac N{m+1}}$ and $3m(m+1)\xi_m^2\le\frac{12(5+2L)N}{m+1}$. Summed over $m$, this is at most $12(5+2L)N(H_{N-1}-1)\le12(5+2L)NL=24NL^2+60NL$.
- *U-terms, $m\le\sqrt N$.* For $e\in\mathcal U_m$, $r\le\frac N{m+1}$, $A\ge\frac N2$ and $\ln^+\frac Ar\le L$. So Lemma 4 gives $\lVert B_{me}\rVert^2\le\frac{10+2L}{(m+1)A}\le\frac{2(10+2L)}{(m+1)N}$. Also $\lvert\mathcal U_m\rvert\le\frac N{m(m+1)}+1\le\frac{2N}{m^2}$. So $3m(m+1)\upsilon_m^2\le3m(m+1)\cdot\frac{4N^2}{m^4}\cdot\frac{2(10+2L)}{(m+1)N}=\frac{24(10+2L)N}{m^3}$. Summed, this is at most $24\zeta(3)(10+2L)N=240\zeta(3)N+48\zeta(3)NL$.
- *U-terms, $m>\sqrt N$.* Now $\mathcal U_m$ is an interval of length $\frac N{m(m+1)}<1$. It holds at most one integer $e$, and $e<\frac Nm<\sqrt N$. Then $3m(m+1)\upsilon_m^2\le3m(m+1)\frac{10+2L}{(m+1)me}=\frac{3(10+2L)}e$. Distinct $m$ have distinct $e$, so the sum is at most $3(10+2L)\sum_{e<\sqrt N}\frac1e\le3(10+2L)(1+\frac L2)=30+21L+3L^2$.
- *$\{u/N\}$-terms.* $\lVert\{u/N\}\rVert^2\le\int_N^\infty u^{-2}du=\frac1N$ and $\lvert \check m_{N/(m+1)}\rvert\le1$, so $3m(m+1)\rho_m^2\le\frac{3N}{m(m+1)}$. Summed, this is at most $3N$.

*The column $w_{N-1}$.* For $N\ge3$, $\frac N{N-1}<2$, so $\check m_{N/(N-1)}=1$ and $\varphi_{N-1}=\{\frac u{N-1}\}-\frac N{N-1}\{\frac uN\}=B_{N-1}$. Lemma 4 with $A=N-1$ and $r=1$ gives $\mathcal T(w_{N-1})=N(N-1)\lVert B_{N-1}\rVert^2\le10+2\ln(N-1)\le10+2L$.

*The column $w_0$.* Here $J_j=\alpha(\kappa_j-\kappa_{j-1})=\alpha(1+\varepsilon_j)$, with $\kappa_0=0$ and $\varepsilon_j=\kappa_j-\kappa_{j-1}-1$. By linearity, $w_0=\sum_{d<N}J_dc^{(d)}+N\alpha e_N$: both sides have slope $\alpha$ and the same $J_1,\dots,J_{N-1}$. Moreover $\sum_{d<N}c^{(d)}=e_1-Ne_N$. Indeed, the coordinates $a<N$ give $\sum_{d\mid a}\mu(a/d)=[a=1]$, and the last coordinate is $-N\sum_{de<N}\frac{\mu(e)}{de}=-N\sum_{n<N}\frac1n\sum_{e\mid n}\mu(e)=-N$. Hence

$$
w_0=\alpha\Bigl(e_1+\sum_{d<N}\varepsilon_d\,c^{(d)}\Bigr).
$$

Each $c^{(d)}$ has at most $(N-1)/d$ nonzero entries below $N$, each $\pm1$, and a last entry of size at most $N/d$ by Lemma 1. So $\lVert c^{(d)}\rVert_1<2N$. The expansion

$$
\kappa_j=j(j+1)\ln\Bigl(1+\frac1j\Bigr)=j+\frac12+\sum_{k\ge1}\frac{(-1)^k}{(k+1)(k+2)\,j^k}=j+\frac12-\frac1{6j}+\vartheta_j,\qquad0<\vartheta_j\le\frac1{12j^2},
$$

follows from $\ln(1+x)=\sum_{n\ge1}(-1)^{n-1}x^n/n$. The bound on $\vartheta_j$ holds because its series alternates with decreasing terms. So $\varepsilon_1=2\ln2-1$, and $\varepsilon_j=\frac1{6j(j-1)}+\vartheta_j-\vartheta_{j-1}$ for $j\ge2$. Hence

$$
\sum_{j\ge1}\lvert\varepsilon_j\rvert\le(2\ln2-1)+\frac16+\frac{\zeta(2)-1}{12}+\frac{\zeta(2)}{12}=0.74378\ldots<0.75 .
$$

With $\alpha=\Delta_N^{-1/2}\le1$ this gives $\lVert w_0\rVert_1\le1+2N\cdot0.75=1+1.5N$. Hence $\lvert g_{w_0}\rvert\le1+1.5N$ and $\mathcal T(w_0)\le\frac{(1+1.5N)^2}N\le10N$.

*The ledger.*

| part | bound for one column | sum over the columns |
| --- | --- | --- |
| E-terms, $1\le m\le N-2$ | $12(5+2L)N/(m+1)$ | $24NL^2+60NL$ |
| U-terms, $m\le\sqrt N$ | $24(10+2L)N/m^3$ | $240\zeta(3)N+48\zeta(3)NL$ |
| U-terms, $m>\sqrt N$ | $3(10+2L)/e$ | $30+21L+3L^2$ |
| $\{u/N\}$-terms | $3N/(m(m+1))$ | $3N$ |
| $w_0$ | $10N$ | $10N$ |
| $w_{N-1}$ | $10+2L$ | $10+2L$ |

The total is

$$
24NL^2+\bigl(60+48\zeta(3)\bigr)NL+\bigl(240\zeta(3)+13\bigr)N+40+23L+3L^2
=24NL^2+117.699\ldots NL+301.494\ldots N+40+23L+3L^2 .
$$

The coefficient $24$ comes from the E-terms alone. The coefficient $118$ covers $60$ from the E-terms and $48\zeta(3)=57.70$ from the U-terms. The coefficient $350$ covers $240\zeta(3)=288.49$ from the U-terms, $3$ from the $\{u/N\}$-terms and $10$ from $w_0$. The difference between $24NL^2+118NL+350N$ and the total is $0.301\ldots NL+48.506\ldots N-40-23L-3L^2$. It equals $77.6$ at $N=3$ and increases with $N$. This proves Theorem U. $\square$

The replay evaluates the column bounds $3m(m+1)(\xi_m^2+\upsilon_m^2+\rho_m^2)$ with the bounds of Lemmas 3 and 4 at the actual $X$, $A$ and $r$ and with the actual $\check m_{N/(m+1)}$. It checks that every computed $\mathcal T(w_m)$ lies below its column bound. The largest ratio is $0.097$ for $N\le512$ and $0.112$ at $N=4096$. It also checks that these column bounds sum to less than the right side of Theorem U, and that the sum of the rows of the ledger above is at most $24NL^2+118NL+350N$ for $3\le N\le10^6$. The constants of Theorem U are checked only as this ledger arithmetic: at the computed sizes the column bounds sum to less than a quarter of the bound, and the trace is less than $0.2\%$ of it.

The bound is far from the true values. At $N=512$ it is $1.03\times10^6$, while $\Lambda_{512}=13.21$. At the eight computed sizes the trace itself is about $0.43N\ln N$ to $0.58N\ln N$ ($0.4285$ at $N=64$, $0.5820$ at $N=4096$; Section 5). So at these sizes no bound on the trace can be much better than order $N\ln N$.

## 4. A superpolylogarithmic lower bound: Theorem S

For $2\le k\le N$ let $v_k=ke_k-(k-1)e_{k-1}$. Then $\alpha(v_k)=0$ and

$$
g_{v_k}=\Delta_k:=(k-1)\Bigl\lfloor\frac u{k-1}\Bigr\rfloor-k\Bigl\lfloor\frac uk\Bigr\rfloor=A_k-D_k,\qquad A_k=(k-1)\Bigl(\Bigl\lfloor\frac u{k-1}\Bigr\rfloor-\Bigl\lfloor\frac uk\Bigr\rfloor\Bigr)\ge0,\qquad D_k=\Bigl\lfloor\frac uk\Bigr\rfloor\ge0 .
$$

Appendix N uses $v_N$ for its logarithmic lower bound on $\Lambda_N$. At $N=256$, $512$, $1024$ and $2048$ the span of $v_k$, $N/2<k\le N$, already carries $84\%$ to $88\%$ of $\Lambda_N$ (Section 5). In the proof below, the tail energy of a combination of the $v_k$ comes from short intervals just below the common multiples of two periods $k_i$ and $k_j$, where both $A_{k_i}$ and $A_{k_j}$ are large.

In Lemmas S1 and S2, $k_1<\dots<k_t$ are integers in $[\frac N3+1,N]$ and $\omega_1,\dots,\omega_t\ge0$ are weights. Put $\lvert\omega\rvert_1=\sum_j\omega_j$, $\lVert\omega\rVert^2=\sum_j\omega_j^2$, $c=\sum_j\omega_jv_{k_j}$ and $g=g_c$. Write $K_{ij}=\gcd(k_i,k_j)/\max(k_i,k_j)$ and $\ell_{ij}=\operatorname{lcm}(k_i,k_j)$.

**Lemma S1 (head; derivation).** For $N\ge9$, $c^\top M_Nc\le\bigl(4.5(1+\frac3N)+\frac{24t}N\bigr)\lVert\omega\rVert^2$.

*Proof.* For $u<3k-3$, $\Delta_k$ takes the values $0,\ k-1,\ -1,\ k-2,\ -2$ on the intervals $[0,k-1)$, $[k-1,k)$, $[k,2k-2)$, $[2k-2,2k)$, $[2k,3k-3)$. Since $k\ge\frac N3+1$, $[0,N)\subset[0,3k-3)$, and $g=0$ on $[0,\frac N3)$. For distinct $k$ the intervals $[k-1,k)$ are disjoint, and so are the intervals $[2k-2,2k)$. So each $u$ lies in at most one interval of each of these two kinds, say for $k_a$ and $k_b$, and $\lvert g(u)\rvert\le\omega_ak_a+\omega_bk_b+2\lvert\omega\rvert_1$. By $(x+y+z)^2\le3(x^2+y^2+z^2)$,

$$
\int_0^Ng^2\frac{du}{u^2}\le3\sum_j\omega_j^2k_j^2\Bigl(\frac1{k_j(k_j-1)}+\frac1{2k_j(k_j-1)}\Bigr)+12\lvert\omega\rvert_1^2\int_{N/3}^N\frac{du}{u^2}.
$$

Here $k^2\cdot\frac3{2k(k-1)}=1.5\bigl(1+\frac1{k-1}\bigr)\le1.5(1+\frac3N)$, the last integral is $\frac2N$, and $\lvert\omega\rvert_1^2\le t\lVert\omega\rVert^2$. $\square$

**Lemma S2 (tail; derivation).** If $N\le X\le N^2/9$, then

$$
\int_N^\infty g^2\frac{du}{u^2}\ \ge\ \Bigl(1-\frac3N\Bigr)^2\sum_{i,j}\omega_i\omega_jK_{ij}\ln^+\frac{X}{4\ell_{ij}}\;-\;\frac{18X\lvert\omega\rvert_1^2}{N^2}.
$$

*Proof.* Let $g_+=\sum_j\omega_jA_{k_j}$ and $g_-=\sum_j\omega_jD_{k_j}$. Then $g=g_+-g_-$ and $g^2\ge g_+^2-2g_+g_-$. All the products $A_{k_i}A_{k_j}$ are nonnegative, so it suffices to bound $\int_N^XA_kA_{k'}u^{-2}du$ from below and $\int_N^XA_kD_{k'}u^{-2}du$ from above.

*Main term.* If $u\in[n(k-1),nk)$ for an integer $n\ge1$, then $A_k\ge k-1$. Fix $k$ and $k'$, possibly equal, and put $\ell=\operatorname{lcm}(k,k')$ and $h=\max(k,k')$. For an integer $j\ge1$ let $I_j=[\,j\ell-j\ell/h,\ j\ell)$. This interval lies in $[n(k-1),nk)$ with $n=j\ell/k$, and in the corresponding interval for $k'$. So $A_kA_{k'}\ge(k-1)(k'-1)$ on $I_j$, and $\int_{I_j}u^{-2}du=\frac1{j\ell(h-1)}\ge\frac1{j\ell h}$. The $I_j$ with $j\le h$ are pairwise disjoint. Let $j_1=\lfloor X/\ell\rfloor$; then $j_1\le N^2/(9h)<h-1$, because $h(h-1)>N^2/9$. Moreover $I_j\subset[N,X]$ for $j_0\le j\le j_1$, where $j_0=\lceil N/(\ell(1-1/h))\rceil\le3$ because $\ell(1-\frac1h)\ge h-1\ge\frac N3$. If $X\ge4\ell$, then $j_1\ge4>j_0$ and $\sum_{j=j_0}^{j_1}\frac1j\ge\ln\frac{j_1+1}{j_0}\ge\ln\frac X{3\ell}$. Since $\frac{(k-1)(k'-1)}{\ell h}=\frac{\gcd(k,k')}{h}(1-\frac1k)(1-\frac1{k'})$ and $\frac1k<\frac3N$,

$$
\int_N^XA_kA_{k'}\frac{du}{u^2}\ge\Bigl(1-\frac3N\Bigr)^2\frac{\gcd(k,k')}{\max(k,k')}\ln^+\frac X{4\ell}.
$$

*Cross term.* For $u<k(k-1)$, $\lfloor\frac u{k-1}\rfloor-\lfloor\frac uk\rfloor\in\{0,1\}$, by the proof of Lemma 3 with $m=k-1$ and $e=1$. Since $X\le N^2/9<k(k-1)$, on $[N,X]$ the function $A_k$ equals $k-1$ times the indicator function of $\bigcup_n[n(k-1),nk)$. On each interval $[n(k-1),nk)$, $\int u^{-1}du=\ln\frac k{k-1}\le\frac1{k-1}$, so the interval contributes at most $1$ to $\int A_ku^{-1}du$. At most $X/(k-1)$ of these intervals meet $[N,X]$. So $\int_N^XA_ku^{-1}du\le\frac X{k-1}$. With $D_{k'}\le u/k'$ and $k',\,k-1\ge\frac N3$,

$$
\int_N^XA_kD_{k'}\frac{du}{u^2}\le\frac X{k'(k-1)}\le\frac{9X}{N^2},\qquad 2\int_N^Xg_+g_-\frac{du}{u^2}\le\frac{18X\lvert\omega\rvert_1^2}{N^2}. \qquad\square
$$

**Lemma S3 (a quadratic form of GCD type; derivation).** Let $y\ge2$, $P_y=\prod_{p\le y}p$, $\mathcal D$ the set of divisors of $P_y$, and $\mathcal K(m,m')=\gcd(m,m')/\max(m,m')$ on $\mathcal D$. Let $R=2.9$ and $C_R=1+\frac{2R}{\sqrt R-1}=9.251\ldots$

(a) With $Z=\prod_{p\le y}(1+p^{-1/2})$ and $V=\sum_{p\le y}p^{-1/2}\ln^2p$,

$$
\frac1{\lvert\mathcal D\rvert}\sum_{m,m'\in\mathcal D}\mathcal K(m,m')\ \ge\ Z\,e^{-\sqrt V/2}.
$$

(b) Split $\mathcal D$ into the windows $\mathcal W_i=\mathcal D\cap[R^i,R^{i+1})$, with $t_i=\lvert\mathcal W_i\rvert$ and $q_{ij}=\sum_{m\in\mathcal W_i,\,m'\in\mathcal W_j}\mathcal K(m,m')$. Then $q_{ij}\le R^{1-\lvert i-j\rvert/2}\sqrt{q_{ii}q_{jj}}$ for $i\ne j$, $\sum_{i,j}q_{ij}\le C_R\sum_iq_{ii}$, and some window satisfies

$$
\frac{q_{ii}}{t_i}\ \ge\ \frac1{C_R}\cdot\frac1{\lvert\mathcal D\rvert}\sum_{m,m'\in\mathcal D}\mathcal K(m,m').
$$

*Proof.* (a) For $m,m'\in\mathcal D$ let $\Delta$ be the set of primes that divide exactly one of them, and $\Xi=\sum_{p\in\Delta}\epsilon_p\ln p$ with $\epsilon_p=+1$ if $p\mid m$ and $\epsilon_p=-1$ if $p\mid m'$. Put $a=m/\gcd(m,m')$ and $b=m'/\gcd(m,m')$. Then $ab=\prod_{p\in\Delta}p$, $\mathcal K(m,m')=1/\max(a,b)$ and $1/\max(a,b)=(ab)^{-1/2}e^{-\lvert\ln(a/b)\rvert/2}$. So

$$
\mathcal K(m,m')=\prod_{p\in\Delta}p^{-1/2}\cdot e^{-\lvert\Xi\rvert/2}.
$$

For fixed $m$, the map $m'\mapsto\Delta$ is a bijection onto the subsets of the primes up to $y$. Choose $m$ uniformly from $\mathcal D$ and, independently, $\Delta$ with probability $\prod_{p\in\Delta}p^{-1/2}/Z$; that is, each prime is put in $\Delta$ independently with probability $\pi_p=p^{-1/2}/(1+p^{-1/2})$. Then the average in (a) equals $Z\,\mathbb E\,e^{-\lvert\Xi\rvert/2}$. By Jensen's inequality twice, this is at least $Z\,e^{-\mathbb E\lvert\Xi\rvert/2}\ge Z\,e^{-\sqrt{\mathbb E\Xi^2}/2}$. Given $\Delta$, the signs $\epsilon_p$ are independent and uniform, since each prime divides a uniform $m\in\mathcal D$ with probability $\frac12$. So $\mathbb E\Xi^2=\sum_p\pi_p\ln^2p\le V$.

(b) Write $\mathcal K=\mathcal G\circ\Gamma$ entrywise, with $\mathcal G(m,m')=\gcd(m,m')/\sqrt{mm'}$ and $\Gamma(m,m')=\sqrt{\min(m,m')/\max(m,m')}$. The matrix $\mathcal G$ is positive semidefinite, because $\gcd(m,m')=\sum_{d\mid m,\,d\mid m'}\varphi(d)$ makes the GCD matrix a Gram matrix, and $\mathcal G\ge0$ entrywise. Inside a window $\Gamma>R^{-1/2}$. For $m\in\mathcal W_i$ and $m'\in\mathcal W_j$ with $j=i+d$, $d\ge1$, $\Gamma<R^{(1-d)/2}$. Write $\mathbf 1_i$ for the indicator vector of $\mathcal W_i$. By the Cauchy–Schwarz inequality for $\mathcal G$,

$$
q_{ij}\le R^{\frac{1-d}2}\,\mathbf 1_i^\top\mathcal G\mathbf 1_j\le R^{\frac{1-d}2}\sqrt{\mathbf 1_i^\top\mathcal G\mathbf 1_i\ \mathbf 1_j^\top\mathcal G\mathbf 1_j}\le R^{1-\frac d2}\sqrt{q_{ii}q_{jj}},
$$

where the last step uses $\mathbf 1_i^\top\mathcal G\mathbf 1_i\le R^{1/2}q_{ii}$. With $\sqrt{q_{ii}q_{jj}}\le\frac12(q_{ii}+q_{jj})$, $\sum_{i,j}q_{ij}\le\sum_iq_{ii}\bigl(1+2\sum_{d\ge1}R^{1-d/2}\bigr)=C_R\sum_iq_{ii}$. Finally $\max_iq_{ii}/t_i\ge\sum_iq_{ii}/\sum_it_i$. $\square$

**Theorem S (derivation, using the prime number theorem).** As $N\to\infty$,

$$
\Lambda_N\ \ge\ \exp\Bigl((\sqrt2+o(1))\frac{\sqrt{\ln N}}{\ln\ln N}\Bigr).
$$

The same lower bound holds for $\lambda_{\max}(G,M_N^+)$ and $\lambda_{\max}(G,M_N^{\mathrm{full}})$. In particular $\Lambda_N/(\ln N)^C\to\infty$ for every $C$.

*Proof.* Let $N$ be large and let $y$ be the largest prime with $P_y\le\sqrt N$. Take the window $\mathcal W_i$ of Lemma S3(b), so that $1\le R^i\le P_y$, and let $t=t_i\le2^{\pi(y)}$. Put

$$
\Pi=\Bigl\lfloor\frac{NR^i}{P_y}\Bigr\rfloor P_y,\qquad k_m=\frac\Pi m\ \ (m\in\mathcal W_i),\qquad \omega_m=1,\qquad X=\frac{N^2}{9t}.
$$

Then $X\le N^2/9$, and $X\ge N$ as soon as $t\le N/9$, which holds for large $N$ by the bound on $t$ below. Moreover $NR^i-P_y<\Pi\le NR^i$, and every $m\in\mathcal D$ divides $\Pi$. The $k_m$ are distinct integers with $k_m\le\Pi/R^i\le N$ and

$$
k_m>\frac{\Pi}{R^{i+1}}>\frac N{2.9}-\frac{P_y}{2.9}\ge\frac N{2.9}-\frac{\sqrt N}{2.9}\ge\frac N3+1\qquad(N\ge1067).
$$

Since $m,m'\mid\Pi$, $\gcd(k_m,k_{m'})=\Pi/\operatorname{lcm}(m,m')$, $\max(k_m,k_{m'})=\Pi/\min(m,m')$ and $\operatorname{lcm}(k_m,k_{m'})=\Pi/\gcd(m,m')\le NR^i$. Hence $K_{mm'}=\mathcal K(m,m')$ and $\ln^+\frac X{4\ell_{mm'}}\ge\ln\frac N{36tR^i}$. Lemma S2 (with $18Xt^2/N^2=2t$) and Lemma S1 give, with $\bar q=q_{ii}/t$,

$$
\Lambda_N-1\ \ge\ \frac{\int_N^\infty g^2u^{-2}du}{c^\top M_Nc}\ \ge\ \frac{(1-\frac3N)^2\ln\frac N{36tR^i}\cdot\bar q-2}{4.5(1+\frac3N)+\frac{24t}N}.
$$

By the prime number theorem, $\ln P_y=\theta(y)=(\frac12+o(1))\ln N$, so $y=(\frac12+o(1))\ln N$ and $t\le2^{\pi(y)}=N^{o(1)}$. With $R^i\le P_y\le\sqrt N$ this gives $\ln\frac N{36tR^i}\ge(\frac12-o(1))\ln N$ and $\frac{24t}N\to0$. By Lemma S3, $\bar q\ge C_R^{-1}Z\,e^{-\sqrt V/2}$. Partial summation from the prime number theorem gives $\ln Z=\sum_{p\le y}p^{-1/2}+O\bigl(\sum_{p\le y}\frac1p\bigr)=(2+o(1))\frac{\sqrt y}{\ln y}$ and $V=O(\sqrt y\ln y)$. So $\bar q\ge\exp\bigl((2+o(1))\sqrt y/\ln y\bigr)\to\infty$ and

$$
\Lambda_N\ \ge\ \Bigl(\frac19-o(1)\Bigr)\ln N\cdot\exp\Bigl((2+o(1))\frac{\sqrt y}{\ln y}\Bigr)=\exp\Bigl((\sqrt2+o(1))\frac{\sqrt{\ln N}}{\ln\ln N}\Bigr).
$$

The last step uses $2\sqrt y/\ln y=(\sqrt2+o(1))\sqrt{\ln N}/\ln\ln N$; the factor $\ln N$ is absorbed in the $o(1)$.

For $M_N^{\mathrm{full}}$ use the same vector. On $[N,N+1)$ each $\Delta_k$ takes one of the values $-1$, $-2$, $k-2$, $k-3$, and each of the two large values occurs at a given $u$ for at most one $k$. So $\lvert g\rvert\le2N+2t$ there, and $\int_N^{N+1}g^2u^{-2}du\le\frac{(2N+2t)^2}{N^2}=4(1+\frac tN)^2\le5t$ for large $N$. This adds at most $5$ to the constant $4.5(1+\frac3N)+\frac{24t}N$ in the head, which changes only the factor $\frac19$ above. The tail now starts at $N+1$. In the proof of Lemma S2 this changes only $j_0\le\lceil(N+1)/(N/3)\rceil\le4$, which the factor $4$ in $\ln^+\frac X{4\ell}$ already covers. The cross term is unchanged. Finally, $\lambda_{\max}(G,M_N^+)\ge\lambda_{\max}(G,M_N^{\mathrm{full}})$ by Section 1. $\square$

At $y=7$ and $N=200000$ the construction gives $P_y=210$, the window $\mathcal W_1=\{3,5,6,7\}$ with $R^1=2.9$, $t=4$, $\Pi=579810$ and $k_m=193270,115962,96635,82830$. The piecewise integrals give a head of $6.00$, below the bound $18.00$ of Lemma S1, and a tail on $[N,X]$ of $53.70$, above the bound $40.22$ of Lemma S2. The assembled bound gives $\Lambda_N-1\ge1.81$, while the vector itself gives $\Lambda_N-1\ge8.95$ (floating point, replay). The theorem is asymptotic and gives no useful constant at moderate $N$.

## 5. Numerical values

All values are floating point. $\operatorname{RQ}(c)=c^\top Gc/c^\top M_Nc$ is the Rayleigh quotient, $c^{\mathrm{M\ddot ob}}$ is the vector of Section 2 and $v_N=Ne_N-(N-1)e_{N-1}$. The trace is $\operatorname{tr}=\operatorname{tr}(M_N^{-1}(G-M_N))=\sum_i(\lambda_i-1)$.

| $N$ | $\lambda_{\min}(G,M_N)$ | $\Lambda_N$ | $\lambda_{\max}(G,M_N^+)$ | $\Lambda_N/(\ln N)^2$ | $\operatorname{tr}/(N\ln N)$ | $\operatorname{RQ}(c^{\mathrm{M\ddot ob}})$ | $\operatorname{RQ}(v_N)$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 1.000969598 | 6.511390681 | 6.506344530 | 0.3765 | 0.4285 | 1.053292 | 3.968049 |
| 128 | 1.000429766 | 8.158922717 | 8.156884202 | 0.3466 | 0.4693 | 1.046760 | 4.631462 |
| 256 | 1.000151780 | 10.892851730 | 10.890039091 | 0.3543 | 0.5023 | 1.042013 | 5.307201 |
| 512 | 1.000045261 | 13.212444070 | 13.196676362 | 0.3395 | 0.5281 | 1.035618 | 5.990340 |
| 1024 | 1.000012700 | 16.733535092 | 16.730645347 | 0.3483 | 0.5493 | 1.033689 | 6.677820 |
| 2048 | 1.000003554 | 21.181705692 | 21.179933106 | 0.3644 | 0.5672 | 1.040310 | 7.367799 |
| 3072 | 1.000001699 | 23.928024787 | 23.923858168 | 0.3711 | 0.5762 | 1.035125 | 7.772115 |
| 4096 | 1.000001013 | 26.468334257 | 26.468150427 | 0.3826 | 0.5820 | 1.039192 | 8.059194 |

*Method.* $G$ comes from the closed form

$$
G_{ab}=\frac{C(a+b)+(a-b)\ln\frac ba-\pi d\,\bigl(V(p,q)+V(q,p)\bigr)}{2ab},\qquad V(p,q)=\sum_{k<q}\Bigl\{\frac{kp}q\Bigr\}\cot\frac{\pi k}q,
$$

with $d=\gcd(a,b)$, $p=a/d$, $q=b/d$ and $C=\ln2\pi-\gamma$. It is quoted from appendix N, which attributes it to Vasyunin (literature, from memory). $M_N$ is assembled interval by interval. The eigenvalues are those of $I+W^\top(G-M_N)W$, where the columns of $W$ are the $M_N$-orthonormal vectors $w_i$ of Section 1, built from $\nu$ by the inverse map of Section 1. $M_N^+$ is handled by one rank-one congruence. The replay reproduces the rows $N\le512$, and `--rows` reproduces the other rows.

*Second route at $N=512$ (replay).* For coprime $p,q$, periodicity and $\sum_{n\ge0}(x+n)^{-2}=\psi_1(x)$ give $G_{pq}=\frac1{pq}\int_0^1\{qt\}\{pt\}\psi_1(t)\,dt$, and $G_{dp,dq}=G_{pq}/d$. Writing $\{x\}=x-\lfloor x\rfloor$ and summing by parts against $\psi=(\ln\Gamma)'$ evaluates this integral in closed form. The result involves $\int_0^1t^2\psi_1(t)\,dt$, the values of $\psi$ and $\ln\Gamma$ at the points $l/q$ and $k/p$, and floor sums. The constant $\int_0^1t^2\psi_1(t)\,dt$ agrees with $G_{11}=\ln2\pi-\gamma$ to 30 digits. This route uses a separately assembled $M_N$ and the generalized eigensolver `scipy.linalg.eigh(G, M)`, which does not use $W$. It agrees with the first route to within $4.5\times10^{-14}$ in every entry of $G$, and to within $4\times10^{-11}$ in $\lambda_{\min}$ and $\lambda_{\max}$ relative to both $M_N$ and $M_N^+$.

*Observations.*

- At $N=512$, $\kappa_2(G,M_N^+)=\lambda_{\max}/\lambda_{\min}=13.1961$. This is the value $13.20$ quoted in the book. For $M_N$ itself, $\kappa_2=13.2118$.
- $\lambda_{\min}(G,M_N)-1$ is positive at every computed $N$, as the book proves. It decreases from $9.7\times10^{-4}$ at $N=64$ to $1.0\times10^{-6}$ at $N=4096$. Over the rows from $N=512$ on it behaves roughly like $N^{-1.8}$.
- Least-squares fits of $\ln\Lambda_N$ over the six rows from $N=256$ to $N=4096$ give $(\ln N)^{2.22}$, $N^{0.324}$ and $e^{1.70\sqrt{\ln N}}$. Their root-mean-square residuals are $0.025$, $0.010$ and $0.017$. These rows do not separate polylogarithmic from small-power growth. The effect in Theorem S needs $\sqrt{\ln N}/\ln\ln N$ to be large, and that quantity is only $1.36$ at $N=4096$. The local exponent $\Delta\ln\Lambda_N/\Delta\ln\ln N$ between neighbouring rows lies between $1.46$ and $2.47$ up to $N=3072$, and is $2.87$ from $N=3072$ to $N=4096$.
- Between the rows $N$ and $2N$ of the table, $\operatorname{RQ}(v_N)$ grows by $0.663$ to $0.691$, approaching $\ln2$, as the book's asymptotics $\ln N+1-C$ for this vector predict. At every computed $N$, $\operatorname{RQ}(c^{\mathrm{M\ddot ob}})$ lies between $1.03$ and $1.06$.
- On the span of $v_k$, $N/2<k\le N$, the restricted pencil has largest eigenvalue $9.2739$, $11.4486$, $14.0992$ and $18.5921$ at $N=256$, $512$, $1024$ and $2048$. These are $85.1\%$, $86.7\%$, $84.3\%$ and $87.8\%$ of $\Lambda_N$. The replay checks $N=256$ and $512$, and `--rows` checks $1024$ and $2048$.

## 6. Scope

- Not proved: $\Lambda_N=N^{o(1)}$, with or without the Riemann hypothesis. The book uses the classical Riemann hypothesis as a frozen Lean theorem. By Corollary A′, any proof of $N^{o(1)}$, or of $CN^\theta$ with $\theta<1$, also proves the corresponding zero-free half-plane. With the Riemann hypothesis available this is no obstruction, but no bound $O(N^\theta)$ with $\theta<1$ is proved here, even when the Riemann hypothesis is used. The two known sides are $\exp\bigl((\sqrt2+o(1))\sqrt{\ln N}/\ln\ln N\bigr)\le\Lambda_N\le1+24N(\ln N)^2+118N\ln N+350N$.
- Theorem S is asymptotic. It gives no useful explicit bound at moderate $N$, and its constant $\sqrt2$ is not claimed to be optimal. It rules out polylogarithmic growth for $M_N$, $M_N^+$ and $M_N^{\mathrm{full}}$. The problem item also allows a different explicit preconditioner with condition number $O((\ln N)^C)$. Such a preconditioner is not treated here.
- Theorem U is an order-of-magnitude bound. Its constants are far from the computed values, and the replay checks them only as ledger arithmetic.
- Literature, from memory, used only for orientation:
  - Vasyunin's closed form for $G$, as quoted in appendix N, used only in the numerics and compared there with an independent evaluation;
  - the theory of GCD sums (Gál 1949; Aistleitner, Berkes and Seip 2015; Bondarenko and Seip 2015; de la Bretèche and Tenenbaum 2019), which studies related quadratic forms such as $\sum\gcd(m,m')/\sqrt{mm'}$. Lemma S3 is proved here directly and does not use these results.
- All numbers are floating point without interval enclosures.
- None of the results is formalized in Lean. This note does not treat the formalization asked for in the first item, or the second item of the problem.
