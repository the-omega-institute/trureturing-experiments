# Wide kernels of the truncated explicit formula: a lower bound for supremum-times-mass certificates, per-zero certificates and an explicit $N_0$

Appendix M of *Geometric Intuition of Quantum Computing* uses the smooth explicit formula and the first $K$ zeros of $\zeta$ to decide whether each integer of $[2,N]$ is a prime power. Its wide-kernel certificate uses $K=\frac12N\log N-\frac12(1+\log2)N+O(\sqrt N\log^{3/2}N)$ zeros. This note proves three results about it.

1. **Lower bound.** Suppose that the kernel vanishes at every integer other than the node and that $\int_1^\infty x^{-3/2}\lvert\varphi(x)\rvert\,dx\le1$. Then every supremum-times-mass certificate needs $K\ge91$ at the node $100$ and $K\ge2247$ at the node $1000$. At a node $N$ with $100\le N\le1344$ it needs $\gamma_K>\pi N-\sqrt{8\pi N\log N}$. An asymptotic form holds for all large $N$, so within this class of certificates the number of zeros above cannot be improved even in its second term.
2. **Per-zero certificate.** Bounding the first $K'$ zeros one at a time lowers the threshold to $5$ on $[2,10]$, to $161$, $157$ or $154$ on $[2,100]$ for three ways of bounding, and to $2693$ on $[2,1000]$. For the eight kernel parameter sets used, $154$ is the true threshold.
3. **Explicit $N_0$.** A frozen theorem of trureturing that counts zeros in unit windows makes the $N_0$ of Appendix M explicit without any unproved assumption. On the RH track $N_0=94278$ for $c=16$ and $N_0=24392$ for $c=24$; on the unconditional track $N_0=204483941$ for $c=8$ and $N_0=32345971$ for $c=16$. Assuming the much stronger counting bound (H) below, the values drop, for example to $N_0=5849$ for $c=3$ and $N_0=1547$ for $c=8$ on the RH track.

On the RH track the mass bound can be replaced by one proved from the frozen explicit formula; this lowers $N_0$ to $1547$ for $c=8$ without (H) and, with a per-zero certificate on $[2,1546]$, closes the range $1000<N<N_0$ on that track. See [the companion note](guinand-weil-mass-bound-under-rh.md); the program has the modes `--gw` and `--gap` for it, and for these the assumption (Z) is used with $K'=5200$.

On the unconditional track the same replacement is possible without the Riemann hypothesis; this lowers $N_0$ to $5303$ for $c=16$ and, with a per-interval certificate on $[2,5302]$ under assumption (Z) with $K'=20400$, closes the range $1000<N<N_0$ on that track as well. See [the second companion note](guinand-weil-mass-bound-unconditional.md), which comes with its own programs.

The companion program is `explicit-truncation-per-zero-and-n0-certificate.py` in this directory.

## Evidence and assumptions

Each statement below names its evidence.

- **Frozen theorem**: a declaration of kind `theorem` of trureturing at commit `ed7705139e2027b78d8804afbffca46c0d5c41bc`, whose Lean statement was read at that commit. The frozen states of the three theorems cited below, their source files and the definitions of `zetaZeroConfig` are unchanged at commit `e78d18abeb42afef1730f0297e7b085a430fff39`.
- **Manual derivation**: a proof written out in this note.
- **Ball arithmetic**: an enclosure computed by the companion program with python-flint 0.9.0 (Arb). Every comparison is decided by the enclosures; an undecided comparison counts as a failure.
- **Assumption**: (Z) or (H) below. Neither is proved here.
- **Textbook result**: a standard theorem used without checking a source.

**(Z)** The first $K'$ ordinates returned by Arb's `acb.zeta_zeros` ($K'\le3200$) belong to simple zeros on the critical line, and these zeros exhaust $0<\operatorname{Im}\rho\le\gamma_{K'}$. Appendix M makes the same assumption for its first $K$ zeros.

**(H)** Write $\mathcal N(t)$ for the number of nontrivial zeros with $0<\operatorname{Im}\rho\le t$, counted with multiplicity, and $F(t)=\frac t{2\pi}\log\frac t{2\pi e}+\frac78$. For every $t\ge900$,

$$\lvert\mathcal N(t)-F(t)\rvert\le q(t):=0.224\log t+0.556\log\log t+5.020 .$$

This note gives no proof of (H), and no checked source supports it. Every result that uses (H) says "assuming (H)". The program checks only that (H) agrees with the first $620$ zeros.

## Statements

**Notation.** $\log$ is the natural logarithm and $h_0=\frac12\log2$. A node $n\ge2$ is an integer. A function $\varphi$ is an **admissible kernel** at the node $n$ if it is real and continuously differentiable, $\varphi'$ is absolutely continuous, $\varphi''$ is integrable, its support is a compact interval $[A,B]\subset(1,\infty)$, $\varphi(n)=1$, and $\varphi(k)=0$ for every integer $k\ne n$. Write

$$\psi(v)=e^{-v/2}\varphi(e^v),\qquad\widehat\psi(\gamma)=\int\psi(v)e^{i\gamma v}\,dv=Z(\tfrac12+i\gamma),\qquad\lVert\psi\rVert_1=\int_1^\infty x^{-3/2}\lvert\varphi(x)\rvert\,dx,$$

$$\mathsf S(T)=\sup_{\lvert\gamma\rvert\ge T}\bigl(\tfrac14+\gamma^2\bigr)\lvert\widehat\psi(\gamma)\rvert .$$

Since $\varphi$ is real, $\widehat\psi(-\gamma)=\overline{\widehat\psi(\gamma)}$, and $\mathsf S(T)$ agrees with the definition in Appendix M. The remaining spectral mass is $R(T)=\sum_{\lvert\operatorname{Im}\rho\rvert>T}\operatorname{Re}\frac1{\rho(1-\rho)}$, summed over the nontrivial zeros with multiplicity; by the frozen RH it equals $\sum_{\lvert\gamma\rvert>T}(\frac14+\gamma^2)^{-1}$. Finally $C(T)=\sqrt{1+T^{-2}}$.

**Class $\mathcal C$.** At the node $n$, the truncation $K$ and $T=\gamma_K$, the supremum-times-mass certificate of the RH track has the value $n\,\mathsf S'R(T)$ for some upper bound $\mathsf S'\ge\mathsf S(T)$; on the unconditional track the value is $n\,\mathsf S_U'C(T)R(T)$ with $\mathsf S_U'\ge\mathsf S_U(T)$. Taking $\beta=\frac12$ in the $\mathsf S_U$ of Appendix M gives $\mathsf S_U(T)\ge\mathsf S(T)$, and $C\ge1$, so on both tracks the value is at least $n\,\mathsf S(T)R(T)$. A certificate passes when its value is below $h_0$.

**Theorem A' (any support; manual derivation).** Let $0<\varepsilon<\pi$ and $\kappa'\ge0$, and let $\varphi$ be an admissible kernel at the node $n$ with $\lVert\psi\rVert_1\le e^{\kappa'n}$. Put $P_{\max}=1.924\,n+1.373\sqrt n+5.18/\varepsilon$. Then for every $0<T\le(\pi-\varepsilon)n$

$$\mathsf S(T)\ge\frac{\pi}{\sqrt2}\cdot\frac Tn\cdot f_n,\qquad f_n=\frac{1-\frac{4P_{\max}}{\varepsilon}\,e^{-(\varepsilon^2/(4\pi)-\kappa')n}}{1+3e^{-2\pi n}} .$$

**Theorem A (short support; manual derivation).** Let $0<\varepsilon<\pi$, and let $\varphi$ be an admissible kernel at the node $n$ with $d=\frac12\log(B/A)<d^\ast=\varepsilon^{3/2}/(2\sqrt2\,\pi^{3/2})$. Put $\kappa=\frac{\varepsilon^2}{4\pi}-\frac{2\pi^2d^2}{\varepsilon}$. Then for every $0<T\le(\pi-\varepsilon)n$

$$\mathsf S(T)\ge\frac{\pi}{\sqrt2}\cdot\frac Tn\cdot\frac1{1+\delta_n},\qquad\delta_n=3e^{-2\pi n}+\frac{4\sqrt2\,\pi}{\varepsilon}\Bigl(1.924+\frac{1.373}{\sqrt n}+\frac{5.18}{\varepsilon n}\Bigr)e^{-\kappa n}.$$

Neither theorem contains the other. Theorem A' allows any support but limits the mass; Theorem A allows any mass but needs a support that is short on the logarithmic scale ($B/A<1.135$ for $\varepsilon=1$). The wide kernels of Appendix M satisfy the mass condition of Theorem A' (Corollary A4, item 5), so Theorem A' is the main tool below.

**Corollary A4.** Write $m_X=\min_{K\le X}\gamma_KR(\gamma_K)$ and $r^\ast=h_0/(\frac{\pi}{\sqrt2}m_{600})$.

1. (Ball arithmetic, under (Z).) $m_{600}=m_{3200}=\gamma_1R(\gamma_1)=0.5115843301\ldots$, attained only at $K=1$, and $r^\ast<0.304961$. Assuming (H) (manual derivation and ball arithmetic), $\gamma_KR(\gamma_K)\ge1.879$ for every $K>600$, so $m_{600}$ is the infimum over all $K$.
2. (Manual derivation and ball arithmetic, under (Z).) Let $\varphi$ be an admissible kernel at the node $n$ with $\lVert\psi\rVert_1\le1$ and $f_n>r^\ast$ (with $\kappa'=0$). Then every certificate of class $\mathcal C$ fails at every truncation $K\le3200$ with $\gamma_K\le(\pi-\varepsilon)n$; assuming (H), at every truncation with $\gamma_K\le(\pi-\varepsilon)n$. For $\varepsilon=\frac12,1,\frac32,2$ the condition $f_n>r^\ast$ holds for every $n\ge n_0(\varepsilon)$ with $n_0=467,88,32,15$, and $f_n<r^\ast$ at $n=n_0-1$. Every truncation with $\gamma_K\le(\pi-\varepsilon)n$ has $K\le600$ when $n\le355,438,572,822$ and $K\le3200$ when $n\le1412,1742,2272,3268$. So without (H) the conclusion covers every truncation for $n_0(\varepsilon)\le n\le1412,1742,2272,3268$.
3. (Ball arithmetic, under (Z).) At the node $100$ take $\varepsilon=0.95$: the certificate can pass only if $\gamma_K>219.159$, that is $K\ge91$. At the node $1000$ take $\varepsilon=0.37$: it needs $\gamma_K>2771.593$, that is $K\ge2247$. Only $K\le90$ and $K\le2246$ are involved, so these bounds use only $m_{600}$ and $m_{3200}$.
4. (Manual derivation and ball arithmetic, under (Z).) With $\varepsilon_N=\sqrt{8\pi\log N/N}$ one has $f_N(\varepsilon_N)>r^\ast$ for every $N\ge100$. Hence at the node $N$ every certificate of class $\mathcal C$ fails at every truncation $K\le3200$ with $\gamma_K\le\pi N-\sqrt{8\pi N\log N}$. All such truncations have $K\le600$ when $100\le N\le374$ and $K\le3200$ when $100\le N\le1344$, so for these $N$ the statement covers every truncation; assuming (H), it covers every truncation for every $N\ge100$. An asymptotic form needs no explicit count (manual derivation from the textbook results of item 10 of the next section): the least $K_0$ such that the certificate passes for every $K\ge K_0$ satisfies $K_0\ge\frac12N\log N-\frac12(1+\log2)N-O(\sqrt N\log^{3/2}N)$.
5. (Manual derivation.) The wide kernels of Appendix M satisfy $\lVert\psi\rVert_1<1$ at every node $n\ge2$. The $60$ parameter sets of the wide-kernel certificate ($\kappa\le1.2$, the eight sets of this note among them) give $\lVert\psi\rVert_1\le2.4/n$ for $n\ge3$ and $\lVert\psi\rVert_1<0.2651$ for $n=2$; the kernels of Theorem C give $\lVert\psi\rVert_1\le\max(1.59/n,\,0.52/\sqrt n)$. Together with the upper bound of Appendix M: within class $\mathcal C$, for kernels at the node $N$ that vanish at the other integers and have $\lVert\psi\rVert_1\le1$, the least $K_0$ such that the certificate passes for every $K\ge K_0$ is $\frac12N\log N-\frac12(1+\log2)N+O(\sqrt N\log^{3/2}N)$.

**Proposition B (per-zero certificate; manual derivation, under (Z)).** Let $\varphi$ be an admissible kernel at the node $n$ that satisfies the tail bound of Appendix M, $\lvert\rho(1-\rho)\rvert\lvert Z(\rho)\rvert\le W(\gamma)e^{-\gamma\theta}A(\theta)+\varepsilon_E$, for every zero $\rho=\beta+i\gamma$ with $\gamma>0$ and every $\theta\in(0,\pi/4)$. Write $Z_j=Z(\frac12+i\gamma_j)$ and $\Lambda_K(n)=n\bigl[\int(\frac1x-\frac1{x^2(x^2-1)})\varphi-\sum_{\lvert\gamma\rvert\le\gamma_K}Z(\rho)\bigr]$. Then for $0\le K\le K'$

$$\lvert\Lambda(n)-\Lambda_K(n)\rvert\le n\bigl[D(K)+\tau(K')\bigr].$$

On the RH track $\tau(K')=(\mathsf S^\ast+\varepsilon_E)R(\gamma_{K'})$ with $\mathsf S^\ast\ge\sup_{\gamma\ge\gamma_{K'}}(\frac14+\gamma^2)\min_\theta e^{-\gamma\theta}A_{\mathrm{RH}}(\theta)$; on the unconditional track $W$, $A$ and $\varepsilon_E$ take their unconditional form and the result is multiplied by $C(\gamma_{K'})$. $D(K)$ is one of

- termwise moduli: $D=2\sum_{K<j\le K'}\lvert Z_j\rvert$;
- real parts only: $D=2\sum_{K<j\le K'}\lvert\operatorname{Re}Z_j\rvert$;
- exact partial sum: $D=\bigl\lvert\sum_{K<j\le K'}2\operatorname{Re}Z_j\bigr\rvert$.

The three do not increase in this order. For $K\ge K'$ the certificate of Appendix M is used.

**Thresholds (ball arithmetic, under (Z)).** The eight parameter sets of the wide kernel of Appendix M are listed in Section 6 of the proofs; each node may choose its own parameter set and certificate. The table gives the least $K_0$ such that every node of $[2,N]$ passes for every $K\ge K_0$, with $b_j$, $\mathsf S^\ast$ and $\varepsilon_E$ replaced by the upper bounds that the program computes. At $K_0-1$ the node $N$ fails for all eight parameter sets, both for the certificate of Appendix M and for the per-zero certificate.

| Interval | Bound | RH track | Unconditional track | $K'$ |
| :--- | :--- | ---: | ---: | ---: |
| $[2,10]$ | termwise moduli | $5$ | $5$ | $200$ |
| $[2,100]$ | termwise moduli | $161$ | $171$ | $214$ |
| $[2,100]$ | termwise moduli | $161$ | $161$ | $226$ |
| $[2,100]$ | real parts only | $157$ | $157$ | $226$ |
| $[2,100]$ | exact partial sum | $154$ | $155$ | $226$ |
| $[2,100]$ | exact partial sum | | $154$ | $600$ |
| $[2,1000]$ | termwise moduli | $2693$ | $2693$ | $3200$ |

The per-node thresholds on $[2,10]$ (termwise moduli, $K'=200$, the same on both tracks) are $1,1,1,1,2,3,4,5,5$ for $n=2,\dots,10$. For the eight parameter sets, the threshold $154$ of the exact partial sum is the true one: at $K=153$ the true truncation error at the node $100$ exceeds $0.3534>h_0$ for every parameter set (ball arithmetic, under (Z), with the frozen RH for the zeros above $\gamma_{600}$).

**Theorem C (explicit $N_0$).** Write $\lambda=\log N$. On the RH track let $g_N=\sqrt{2\pi N(\lambda+\log\lambda+c)}$, on the unconditional track $g_N=\sqrt{4\pi N(\lambda+\frac12\log\lambda+c)}$, and let $T_N=\pi N+g_N$. A node $n\ge46\lambda$ takes $\sigma^2=n/\pi$ and $\theta_0=g_N/(2\pi N)$; a node $n<46\lambda$ takes $\sigma=(n-1)/\beta$ with $\beta=2(2\sqrt\lambda+1)$, and $\theta=\frac1{10}$; both take $n_r-n=n-n_l=2\sigma\sqrt\lambda$ and the transition width $\sigma$. Then for each $c$ below, every integer $N\ge N_0$ and every $\gamma_K\ge T_N$, the supremum-times-mass certificate of Appendix M is below $h_0$ at every node of $[2,N]$.

| Mass bound | Track | $c$ | $N_0$ |
| :--- | :--- | :--- | :--- |
| frozen count | RH | $16,\ 17,\ 18,\ 20,\ 24$ | $94278,\ 39498,\ 30947,\ 26161,\ 24392$ |
| frozen count | unconditional | $8,\ 9,\ 10,\ 12,\ 16$ | $204483941,\ 53650428,\ 38339836,\ 33065467,\ 32345971$ |
| assuming (H) | RH | $3,\ 4,\ 5,\ 6,\ 8$ | $5849,\ 2451,\ 1917,\ 1710,\ 1547$ |
| assuming (H) | unconditional | $1.5,\ 2,\ 3,\ 4,\ 6$ | $16286,\ 8674,\ 6223,\ 5654,\ 5389$ |

Evidence: the rows "frozen count" use the frozen theorem `zetaZeroConfig_large_count_explicit` (item 6 of the next section), Lemma C0 and the rest of Section 7 (manual derivation), and ball arithmetic; they need no assumption. The rows "assuming (H)" replace Lemma C0 by Lemma C1. The frozen count is about $256\pi\approx804$ times larger than the true density of zeros, so its rows need a larger $c$ and give a larger $N_0$; see Section 7.

## Results used

1. **Smooth explicit formula** (first section of Appendix M). The book derives it from the frozen declarations `U`, `actual_integrated_explicit_formula` and `actual_complex_pairWeight_hasSum`, with a proof in the book.
2. **Tail bound of the wide kernel**: the inequality $\lvert\rho(1-\rho)\rvert\lvert Z\rvert\le We^{-\gamma\theta}A(\theta)+\varepsilon_E$ of the wide-kernel section of Appendix M, proved in the book.
3. **A Phragmén-Lindelöf type lemma**: if $\lvert H(z)\rvert\le M_1e^{d\lvert\operatorname{Im}z\rvert}$, and $\lvert H(x)\rvert\le m$ on the real axis for $\lvert x\rvert\ge T$, then $\lvert H(x)\rvert\le me^{d\sqrt{T^2-x^2}}$ for $\lvert x\rvert<T$ (narrow-kernel section of Appendix M). Proved in the book; used only for Theorem A.
4. **Total spectral mass** (frozen theorem): `D5/S3/Weil/ZeroData/ActualReciprocalSquareBounds.actual_complex_pairWeight_hasSum` gives $\sum_\rho\frac1{\rho(1-\rho)}=2+\gamma-\log4\pi$, summed over the nontrivial zeros with multiplicity. Under (Z), $R(\gamma_K)=2+\gamma-\log4\pi-2\sum_{j\le K}(\frac14+\gamma_j^2)^{-1}$.
5. **Riemann hypothesis** (frozen theorem): `D5/S3/Zeros/GRH.riemannHypothesis`. The RH track uses it.
6. **Unit-window zero count** (frozen theorem): `D5/S3/Weil/ZeroData/ExplicitLargeHeightZeroCount.zetaZeroConfig_large_count_explicit`, with the Lean statement `(t : ℝ) (ht : 4 ≤ |t|) : (zetaZeroConfig.N t (t + 1) : ℝ) ≤ 128 * Real.log (|t| + 3)`. By the definitions at the same commit, the carrier of `zetaZeroConfig` is the set of $\rho$ with $\zeta(\rho)=0$ and $0<\operatorname{Re}\rho<1$; the multiplicity of $\rho$ is the order of vanishing of $\zeta$ at $\rho$; and `N t (t + 1)` is the sum of the multiplicities over the window $t<\operatorname{Im}\rho\le t+1$, a finite set by a field of the configuration. So the theorem says: for every real $t$ with $\lvert t\rvert\ge4$, the nontrivial zeros with $t<\operatorname{Im}\rho\le t+1$, counted with multiplicity, number at most $128\log(\lvert t\rvert+3)$. The parameter $t$ is an ordinate, the window is half open, and $t$ may be negative, so the windows below $-4$ need no symmetry argument. The theorem gives no lower bound for the count.
7. **Fourier inversion**: if $\psi$ is continuous, $\psi\in L^1$ and $\widehat\psi\in L^1$, the inversion formula holds at every point. Textbook result.
8. **Fejér's theorem**: the Cesàro means of the Fourier series of a continuous periodic function converge to it uniformly. Hence a continuous periodic function with absolutely summable Fourier coefficients equals its Fourier series. Textbook result.
9. **The first $K'$ zeros**: computed by Arb's `acb.zeta_zeros`; assumption (Z). The program checks that the ordinates are strictly increasing. It builds each zero as $\frac12+i\gamma_j$ itself, so it does not test the real part. Section 22.4 of the book cites a published numerical verification of the zeros up to a large height; neither that source nor Arb's documentation was checked here.
10. **The Riemann-von Mangoldt formula** $\mathcal N(T)=\frac T{2\pi}\log\frac T{2\pi e}+O(\log T)$ and $R(T)\sim\frac{\log T}{\pi T}$. They are used only for the asymptotic forms of Corollary A4, items 4 and 5. Appendix M takes them from the literature cited in Section 22.4 of the book; textbook results, not checked here.
11. **Numerical integration**: the program treats the enclosures of `acb.integral` as rigorous, which is how Arb presents them; Arb's documentation was not checked. The program checks three integrals independently with Gauss-Legendre quadrature and the Chebyshev coefficient bound $\lvert a_k\rvert\le2M\rho^{-k}$ on a Bernstein ellipse (a textbook result).

## Proofs

### 1 Duality identity (Lemma A1)

**Lemma A1.** Let $\varphi$ be an admissible kernel at the node $n$, and let $(c_k)_{k\ge1}$ be complex numbers with $\sum_k\lvert c_k\rvert k^{1/2}<\infty$. Put $\ell(\gamma)=\sum_kc_kk^{1/2-i\gamma}$. Then

$$c_n=\frac1{2\pi}\int_{\mathbb R}\widehat\psi(\gamma)\,\ell(\gamma)\,d\gamma .$$

*Proof.* The support of $\psi$ lies in $[\log A,\log B]\subset(0,\infty)$; $\psi$ is continuously differentiable, $\psi'$ is absolutely continuous and $\psi''$ is integrable. Integrating by parts twice, with vanishing boundary terms, gives $\widehat\psi(\gamma)=-\gamma^{-2}\int\psi''e^{i\gamma v}\,dv$ for $\gamma\ne0$, so $\lvert\widehat\psi(\gamma)\rvert\le\min(\lVert\psi\rVert_1,\lVert\psi''\rVert_1\gamma^{-2})$ and $\widehat\psi$ is integrable. By Fourier inversion, $\psi(v)=\frac1{2\pi}\int\widehat\psi(\gamma)e^{-i\gamma v}\,d\gamma$ for every $v$. Take $v=\log k$; since $\psi(\log k)=k^{-1/2}\varphi(k)$,

$$\varphi(k)=\frac{1}{2\pi}\int\widehat\psi(\gamma)\,k^{1/2-i\gamma}\,d\gamma\qquad(k\ge1).$$

For $k=1$ both sides vanish because the support lies in $(1,\infty)$. Multiply by $c_k$ and sum over $k$. Since $\sum_k\lvert c_k\rvert k^{1/2}\int\lvert\widehat\psi\rvert<\infty$, sum and integral may be exchanged. The left side is $\sum_kc_k\varphi(k)=c_n$. $\square$

### 2 High and low frequencies

By Lemma A1 with $c_n=1$, for every $T>0$

$$2\pi\le\int_{\lvert\gamma\rvert\ge T}\lvert\widehat\psi\rvert\lvert\ell\rvert+\int_{\lvert\gamma\rvert<T}\lvert\widehat\psi\rvert\lvert\ell\rvert .\tag{1}$$

**High frequencies.** For $\lvert\gamma\rvert\ge T$, $\lvert\widehat\psi(\gamma)\rvert\le\mathsf S(T)/(\frac14+\gamma^2)$ and $\lvert\ell\rvert\le\Sigma:=\sum_k\lvert c_k\rvert k^{1/2}$. Since $\int_{\lvert\gamma\rvert\ge T}\frac{d\gamma}{1/4+\gamma^2}=4\arctan\frac1{2T}\le\frac2T$, the high frequencies contribute at most $2\Sigma\,\mathsf S(T)/T$.

**Low frequencies, mass form (for Theorem A').** Since $\lvert\widehat\psi\rvert\le\lVert\psi\rVert_1$, the low frequencies contribute at most $\lVert\psi\rVert_1\int_{\lvert\gamma\rvert<T}\lvert\ell\rvert$.

**Low frequencies, support form (Corollary A2, for Theorem A).** Put $c=\frac12\log(AB)$. The function $H(z)=e^{-izc}\widehat\psi(z)$ is entire with $\lvert H(z)\rvert\le\lVert\psi\rVert_1e^{d\lvert\operatorname{Im}z\rvert}$, and on the real axis $\lvert H(x)\rvert\le m:=\mathsf S(T)/(\frac14+T^2)$ for $\lvert x\rvert\ge T$. If $m=0$, then $\widehat\psi$ vanishes on a ray, hence identically, which contradicts $\varphi(n)=1$. So $m>0$, and by item 3 of the results used, $\lvert\widehat\psi(\gamma)\rvert\le me^{d\sqrt{T^2-\gamma^2}}$ for $\lvert\gamma\rvert<T$. Together,

$$2\pi\le\mathsf S(T)\Bigl[I_{\mathrm{hi}}+\frac{I_{\mathrm{lo}}}{\frac14+T^2}\Bigr],\qquad I_{\mathrm{hi}}\le\frac{2\Sigma}T,\qquad I_{\mathrm{lo}}=\int_{\lvert\gamma\rvert<T}e^{d\sqrt{T^2-\gamma^2}}\lvert\ell(\gamma)\rvert\,d\gamma .$$

### 3 A Gaussian alternating sequence (Lemma A3)

Take $s^2=n/\pi$ and $c_k=(-1)^{k-n}e^{-(k-n)^2/(2s^2)}$ for $k\ge1$. The $c_k$ are real, so $\ell(-\gamma)=\overline{\ell(\gamma)}$, and it suffices to consider $\gamma\ge0$.

**Lemma A3.** For $0\le\gamma<\pi n$ put $\tau=\frac{\pi n-\gamma}{2\pi n}\in(0,\frac12]$, $r_0=\frac{n}{\cos\tau+\sin\tau}$ and $\alpha=\frac{\pi\cos2\tau}{2n}$. Then

$$\lvert\ell(\gamma)\rvert\le2P(\tau)\,e^{-(\pi n-\gamma)^2/(4\pi n)},\qquad P(\tau)=r_0^{1/2}\Bigl(\sqrt{\frac\pi\alpha}+\frac1{\alpha r_0}\Bigr)+\frac{1}{2\pi\sin\tau}\Bigl(\sqrt{\frac2{r_0}}\sqrt{\frac\pi\alpha}+\sqrt{2r_0}\,e^{-\alpha r_0^2/4}\Bigr),$$

and $P(\tau)\le1.924\,n+1.373\sqrt n+0.824/\tau$.

*Proof.* **Poisson summation.** Let $f(x)=x^{1/2-i\gamma}e^{-(x-n)^2/(2s^2)}e^{i\pi(x-n)}$ for $x>0$ and $f(x)=0$ for $x\le0$. $f$ is continuous, $f(0)=0$, and $f$ decays like a Gaussian, so $F(x)=\sum_{k\in\mathbb Z}f(x+k)$ is a continuous $1$-periodic function with Fourier coefficients $\widehat f(2\pi m)=\int f(x)e^{-2\pi imx}\,dx$. The estimates below show $\sum_m\lvert\widehat f(2\pi m)\rvert<\infty$. By Fejér's theorem $F$ equals its Fourier series, and $\ell(\gamma)=F(0)=\sum_m\widehat f(2\pi m)$.

**Rotating the contour.** The integrand of $\widehat f(2\pi m)$ is $g_m(z)=z^{1/2-i\gamma}e^{-(z-n)^2/(2s^2)}e^{i\pi(1-2m)z}e^{-i\pi n}$ (principal branch). Since $\tau<\pi/4$, $\operatorname{Re}z^2\ge\lvert z\rvert^2\cos2\tau$ in the sector $\lvert\arg z\rvert\le\tau$; the Gaussian factor dominates the other factors, and the contributions of the large arc and of a small arc near the origin tend to zero. For $m\le0$ rotate the path to the ray $z=re^{i\tau}$, for $m\ge1$ to the ray $z=re^{-i\tau}$.

On the ray $z=re^{i\tau}$, $\lvert z^{-i\gamma}\rvert=e^{\gamma\tau}$, $\lvert e^{i\pi(1-2m)z}\rvert=e^{-\pi(1-2m)r\sin\tau}$, and the Gaussian factor has modulus $\exp(-\frac{\pi}{2n}(r^2\cos2\tau-2nr\cos\tau+n^2))$. For $m=0$, $\log\lvert g_0\rvert-\frac12\log r=-\alpha r^2+\pi(\cos\tau-\sin\tau)r+\gamma\tau-\frac{\pi n}2$. Its maximum is at $r_0$ and equals

$$E=\gamma\tau-\pi n\frac{\tan\tau}{1+\tan\tau}\le\gamma\tau-\pi n(\tau-\tau^2)=-\frac{(\pi n-\gamma)^2}{4\pi n}.$$

The inequality uses that $\frac{u}{1+u}$ increases, that $\tan\tau\ge\tau$, and that $\frac{\tau}{1+\tau}-(\tau-\tau^2)=\frac{\tau^3}{1+\tau}\ge0$; the last step substitutes the value of $\tau$. Hence $\lvert g_0\rvert=r^{1/2}e^{E-\alpha(r-r_0)^2}$. With $r^{1/2}\le r_0^{1/2}(1+\lvert r-r_0\rvert/r_0)$ and $\int_{\mathbb R}(1+\lvert t\rvert/r_0)e^{-\alpha t^2}\,dt=\sqrt{\pi/\alpha}+\frac1{\alpha r_0}$ this gives $\lvert\widehat f(0)\rvert\le e^Er_0^{1/2}(\sqrt{\pi/\alpha}+\frac1{\alpha r_0})$.

For $m=-j\le-1$ the modulus on the ray carries an extra factor $e^{-2\pi jr\sin\tau}$ compared with $\lvert g_0\rvert$. Since $\sum_{j\ge1}e^{-jx}=\frac1{e^x-1}\le\frac1x$,

$$\sum_{m\le-1}\lvert\widehat f(2\pi m)\rvert\le\frac{e^E}{2\pi\sin\tau}\int_0^\infty r^{-1/2}e^{-\alpha(r-r_0)^2}\,dr\le\frac{e^E}{2\pi\sin\tau}\Bigl(\sqrt{\frac2{r_0}}\sqrt{\frac\pi\alpha}+\sqrt{2r_0}\,e^{-\alpha r_0^2/4}\Bigr).$$

The last step splits the integral at $r_0/2$: for $r\ge r_0/2$, $r^{-1/2}\le\sqrt{2/r_0}$; for $r<r_0/2$ the Gaussian factor is at most $e^{-\alpha r_0^2/4}$, and $\int_0^{r_0/2}r^{-1/2}dr=\sqrt{2r_0}$. So $\sum_{m\le0}\lvert\widehat f(2\pi m)\rvert\le e^EP(\tau)$.

For $m\ge1$, on the ray $z=re^{-i\tau}$ the modulus equals $\lvert g_0(re^{i\tau})\rvert$ times $e^{-2\gamma\tau-2\pi(m-1)r\sin\tau}\le e^{-2\pi(m-1)r\sin\tau}$. The same summation gives $\sum_{m\ge1}\lvert\widehat f(2\pi m)\rvert\le e^EP(\tau)$. Adding the two sides gives the first inequality of the lemma, and shows that the Fourier coefficients are absolutely summable.

**The explicit bound for $P$.** For $\tau\in(0,\frac12]$, $1\le\cos\tau+\sin\tau\le\sqrt2$, so $n/\sqrt2\le r_0\le n$, and $\cos2\tau\ge\cos1$. Term by term:

- $r_0^{1/2}\sqrt{\pi/\alpha}=\sqrt{2nr_0/\cos2\tau}\le n\sqrt{2/\cos1}=1.92395\ldots\,n$;
- $\frac{r_0^{1/2}}{\alpha r_0}=\frac{2\sqrt n}{\pi}\cdot\frac1{(\cos\tau-\sin\tau)\sqrt{\cos\tau+\sin\tau}}$. With $a=\cos\tau-\sin\tau$ and $b=\cos\tau+\sin\tau$, $\frac{d}{d\tau}(ab^{1/2})=\frac{a^2-2b^2}{2\sqrt b}=\frac{-1-3\sin2\tau}{2\sqrt b}<0$, so the maximum is at $\tau=\frac12$ and the term is at most $1.3726\sqrt n$;
- $\sqrt{2/r_0}\sqrt{\pi/\alpha}=2/\sqrt{\cos\tau-\sin\tau}\le3.1696$;
- $\alpha r_0^2/4=\frac{\pi n}8\cdot\frac{\cos\tau-\sin\tau}{\cos\tau+\sin\tau}\ge0.11522\,n$, so $\sqrt{2r_0}e^{-\alpha r_0^2/4}\le\sqrt{2n}\,e^{-0.11522n}\le1.79$ (the maximum is near $n\approx4.34$);
- $\sin$ is concave on $[0,\frac12]$, so $\sin\tau\ge2\sin\frac12\cdot\tau=0.95885\,\tau$.

So the second group is at most $\frac{3.1696+1.79}{2\pi\cdot0.95885\,\tau}<\frac{0.824}\tau$. $\square$

**The bound for $\Sigma$.** $\Sigma=\sum_{k\ge1}e_kk^{1/2}$ with $e_k=e^{-(k-n)^2/(2s^2)}$. Since $\sqrt k$ is concave, $\sqrt k\le L(k):=\frac{k+n}{2\sqrt n}$. For $-n<k\le0$, $L(k)>0$, so adding these terms only increases the sum; for $k\le-n$, $L(k)\le0$. Hence

$$\Sigma\le\sum_{k>-n}L(k)e_k=\sum_{k\in\mathbb Z}L(k)e_k+\sum_{k\le-n}\lvert L(k)\rvert e_k .$$

Since $\sum_{\mathbb Z}(k-n)e_k=0$ and $\sum_{\mathbb Z}e_k=\sqrt{2\pi s^2}\sum_me^{-2\pi^2s^2m^2}=\sqrt{2n}\,(1+2\sum_{m\ge1}e^{-2\pi nm^2})$ (Poisson summation of a Gaussian), the first sum is at most $\sqrt2\,n(1+2.0001e^{-2\pi n})$. In the second sum put $u=-k-n\ge0$; then $(k-n)^2=(u+2n)^2\ge4n^2+4nu$, and the sum is at most $\frac{e^{-2\pi n}}{2\sqrt n}\sum_uue^{-2\pi u}<\frac{0.0019}{2\sqrt n}e^{-2\pi n}$, less than $2.4\times10^{-4}e^{-2\pi n}$ times $\sqrt2n$. Together,

$$\Sigma\le\sqrt2\,n\,(1+3e^{-2\pi n}).$$

### 4 Proofs of Theorems A' and A

**Theorem A'.** For $T\le(\pi-\varepsilon)n$ and $\lvert\gamma\rvert<T$ we have $\tau\ge\frac{\varepsilon}{2\pi}$, so $P(\tau)\le P_{\max}$. By Lemma A3 and the Mills-type bound $\int_a^\infty e^{-u^2/(4\pi n)}du\le\frac{2\pi n}ae^{-a^2/(4\pi n)}$ with $a=\varepsilon n$,

$$\int_{\lvert\gamma\rvert<T}\lvert\ell\rvert\le2\cdot2P_{\max}\int_{\varepsilon n}^\infty e^{-u^2/(4\pi n)}\,du\le\frac{8\pi P_{\max}}{\varepsilon}e^{-\varepsilon^2n/(4\pi)} .$$

Insert this in (1): $2\pi\le2\Sigma\,\mathsf S(T)/T+e^{\kappa'n}\frac{8\pi P_{\max}}{\varepsilon}e^{-\varepsilon^2n/(4\pi)}$. Solving for $\mathsf S(T)$ and using the bound for $\Sigma$ gives the theorem. $\square$

**Theorem A.** Write $\gamma=T-u$ with $0<u\le T$. Then $\sqrt{T^2-\gamma^2}\le\sqrt{2Tu}\le\sqrt{2\pi nu}$ and $\pi n-\gamma\ge\varepsilon n+u$, so the exponent of the integrand of $I_{\mathrm{lo}}$ is at most

$$d\sqrt{2\pi nu}-\frac{(\varepsilon n+u)^2}{4\pi n}\le-\frac{\varepsilon^2n}{4\pi}+d\sqrt{2\pi nu}-\frac{\varepsilon u}{2\pi}\le-\frac{\varepsilon^2n}{4\pi}+\frac{2\pi^2d^2n}{\varepsilon}-\frac{\varepsilon u}{4\pi}.$$

The last step is $A\sqrt u\le\frac{A^2}{4B}+Bu$ with $A=d\sqrt{2\pi n}$ and $B=\frac\varepsilon{4\pi}$. Integration gives $\int_0^Te^{\dots}du\le\frac{4\pi}\varepsilon e^{-\kappa n}$; the two signs of $\gamma$ give another factor $2$, so $I_{\mathrm{lo}}\le\frac{16\pi P_{\max}}\varepsilon e^{-\kappa n}$. Insert this in the inequality of Corollary A2, solve for $\mathsf S(T)$ and use $\frac{T}{1/4+T^2}\le1$:

$$\mathsf S(T)\ge\frac{2\pi T}{2\sqrt2\,n(1+3e^{-2\pi n})+\frac{16\pi P_{\max}}{\varepsilon}e^{-\kappa n}}\ge\frac{\pi}{\sqrt2}\cdot\frac Tn\cdot\frac1{1+\delta_n}.\qquad\square$$

### 5 Proof of Corollary A4

**Item 1.** For $K\le600$ ($K\le3200$ in the `--n1000` mode) the program computes $\gamma_KR(\gamma_K)$ in ball arithmetic from item 4 of the results used and takes the exact minimum of the lower end points. The minimum is at $K=1$ and equals $[0.5115843301\pm2.34\times10^{-11}]$; every other ball lies entirely to its right, so the minimum is attained only at $K=1$. Over $600<K\le3200$ the minimum is $1.9106430$, at $K=601$. Assuming (H), the lower bound of Lemma C1 (Section 7) gives, for $T\ge900$,

$$R(T)\ge\frac{\log\frac T{2\pi}+1}{\pi T(1+\frac1{4T^2})}-\frac{E(T)}{T^2}.$$

$TR_{\mathrm{lower}}(T)$ increases: the first term increases; the derivative of $-E/T$ is $(E-TE')/T^2$, and $E-TE'=4aL+4b\log L+4c_0-3a-3b/L+b/L^2>0$ for $L=\log T\ge1$ (with $a,b,c_0$ of Lemma C1). So $\gamma_KR(\gamma_K)\ge\gamma_{600}R_{\mathrm{lower}}(\gamma_{600})=1.87928\ldots$ for every $K>600$, consistent with the direct minimum $1.91064$ over $600<K\le3200$.

**Item 2.** The certificate is at least $n\,\mathsf S(\gamma_K)R(\gamma_K)\ge\frac{\pi}{\sqrt2}\gamma_KR(\gamma_K)f_n$. For $K\le3200$ this is at least $\frac{\pi}{\sqrt2}m_{3200}f_n=\frac{\pi}{\sqrt2}m_{600}f_n>h_0$; assuming (H), item 1 gives the same for every $K$. To compute $n_0(\varepsilon)$: the logarithmic derivative of $\frac{4P_{\max}}\varepsilon e^{-\varepsilon^2n/(4\pi)}$ is $\frac{1.924+0.6865/\sqrt n}{1.924n+1.373\sqrt n+5.18/\varepsilon}-\frac{\varepsilon^2}{4\pi}<\frac1n-\frac{\varepsilon^2}{4\pi}$, so the subtracted term decreases and $f_n$ increases for $n\ge4\pi/\varepsilon^2$. The program checks $n=2,3,\dots$ until it has passed both $4\pi/\varepsilon^2$ and the last $n$ that fails, and it checks that the ball of $f_n$ at $n_0-1$ lies entirely below $r^\ast$. The ranges of $n$ come from $(\pi-\varepsilon)n\le\gamma_{600}$ or $\le\gamma_{3200}$: then every $K$ with $\gamma_K\le(\pi-\varepsilon)n$ is among the computed zeros. With $600$ zeros the range is empty for $\varepsilon=\frac12$, since $355<467$.

**Item 3.** The program finds the least $\varepsilon$ on the grid $0.01\mathbb Z$ with $f_N>r^\ast$, counts the zeros with $\gamma_j\le(\pi-\varepsilon)N$, and checks that no ball of a zero straddles this height. Here every truncation has $\gamma_K\le(\pi-\varepsilon)N<\gamma_{600}$ (node $100$) or $<\gamma_{3200}$ (node $1000$), so item 2 needs only $m_{600}$ or $m_{3200}$.

**Item 4.** For $\varepsilon=\varepsilon_N$ one has $e^{-\varepsilon_N^2N/(4\pi)}=N^{-2}$, and the subtracted term is

$$\frac{4P_{\max}}{\varepsilon_N}N^{-2}=\frac{7.696}{\sqrt{8\pi N\log N}}+\frac{5.492}{N\sqrt{8\pi\log N}}+\frac{20.72}{8\pi N\log N}.$$

All three terms decrease in $N$, so $f_N\ge f_{100}=0.92157\ldots>r^\ast$. Hence the certificate needs $\gamma_K>(\pi-\varepsilon_N)N=\pi N-\sqrt{8\pi N\log N}$. The left side $h(N)=\pi N-\sqrt{8\pi N\log N}$ increases for $N\ge100$: $h'(N)=\pi-\sqrt{8\pi}\frac{\log N+1}{2\sqrt{N\log N}}$, the subtracted term decreases for $\log N\ge1$, and the program checks $h'(100)>0$. Bisection gives $h(N)<\gamma_{600}$ exactly for $100\le N\le374$ and $h(N)<\gamma_{3200}$ exactly for $100\le N\le1344$. For the asymptotic count, put $T=\pi N-\delta$ with $\delta=\sqrt{8\pi N\log N}$; then

$$\frac T{2\pi}\log\frac T{2\pi e}=\frac12N\log N-\frac12(1+\log2)N-\frac{\delta}{2\pi}\log\frac N{2e}-\frac\delta{2\pi}+O\Bigl(\frac{\delta^2}N\Bigr),$$

and $\frac\delta{2\pi}\log N=\sqrt{2/\pi}\,\sqrt N\log^{3/2}N$.

The asymptotic form needs no explicit count. Let $K_1$ be the largest $K$ with $\gamma_K\le\pi N-\delta$. As $N\to\infty$, $\gamma_{K_1}\to\infty$, so $\gamma_{K_1}R(\gamma_{K_1})\to\infty$ by $R(T)\sim\frac{\log T}{\pi T}$, while $f_N(\varepsilon_N)\ge0.92$. So for large $N$ the certificate fails at $K_1$, the $K_0$ of the statement exceeds $K_1$, and the Riemann-von Mangoldt formula gives the bound.

**Item 5.** $\lvert\varphi\rvert=\chi\lvert Q\rvert\le(x/n)^2e^{-(x-n)^2/(2\sigma^2)}$, so $\lVert\psi\rVert_1\le n^{-2}\sqrt b\,\sqrt{2\pi}\,\sigma$ for a support in $[a,b]$. The parameter grid of the wide-kernel certificate of Appendix M is $\kappa\in\{0.8,0.9,1.0,1.1,1.2\}$, $\ell\in\{3,3.5,4,4.5\}$, $\delta\in\{1,1.5,2\}$, with the scaling rule of Section 6; so $\sigma\le1.2\sqrt{n/\pi}$ and $b\le n+0.98(n-1)<2n$, which gives $2.4/n$. At $n=2$ every set has $(\ell+\delta)\kappa\sqrt{2/\pi}\ge4\cdot0.8\sqrt{2/\pi}>0.98$, so $\sigma$ is reduced to $0.98/(\ell+\delta)\le0.245$, the support lies in $[1.02,2.98]$, and $\lVert\psi\rVert_1\le\frac14\sqrt{2.98}\sqrt{2\pi}\cdot0.245<0.2651$. The wide branch of Theorem C has $\sigma=\sqrt{n/\pi}$ and support in $[0.75n,1.25n]$ (Section 7), which gives $\sqrt{1.25}\sqrt2/n<1.59/n$; the narrow branch has $\sigma\le n/6$ and $b\le1.5n$, which gives $\sqrt{1.5}\sqrt{2\pi}/(6\sqrt n)<0.52/\sqrt n$. For the upper side, Theorem C shows that $\gamma_K\ge\pi N+g_N$ suffices, with $g_N=O(\sqrt{N\log N})$; insert this in the zero-counting formula as well. $\square$

### 6 Per-zero certificate (Proposition B)

**Splitting the error.** By the smooth explicit formula and $\varphi(n)=1$, $\Lambda(n)-\Lambda_K(n)=-n\sum_{\lvert\gamma\rvert>\gamma_K}Z(\rho)$. Under (Z) the first $K'$ zeros are simple and lie on the critical line, none is missing, and $\varphi$ is real, so $\rho_j$ and $\bar\rho_j$ together contribute $2\operatorname{Re}Z_j$:

$$\Lambda(n)-\Lambda_K(n)=-n\Bigl[\sum_{K<j\le K'}2\operatorname{Re}Z_j+\sum_{\lvert\gamma\rvert>\gamma_{K'}}Z(\rho)\Bigr].$$

The modulus of the second sum is at most $\sup_{\lvert\gamma\rvert>\gamma_{K'}}(\lvert\rho(1-\rho)\rvert\lvert Z\rvert)\cdot\sum_{\lvert\gamma\rvert>\gamma_{K'}}\lvert\rho(1-\rho)\rvert^{-1}$. On the RH track the latter sum is $R(\gamma_{K'})$ and the former is at most $\mathsf S^\ast+\varepsilon_E$ by the tail bound; the unconditional track is as in Appendix M, with an extra factor $C(\gamma_{K'})$. Bounding the first sum in the three ways gives Proposition B. For $K\ge K'$ the certificate of Appendix M at $\gamma_K$ is at most its value at $\gamma_{K'}$, because $\mathsf S^\ast$, $R$ and $C$ do not increase with the height.

**Each $Z_j$.** Put $b_j=e^{-\gamma_j\theta_j}A_{\mathrm{RH}}(\theta_j)+\varepsilon_E^{\mathrm{RH}}/(\frac14+\gamma_j^2)$, with $\theta_j$ a near-optimal value in $(0,0.78)$ found by golden-section search (every $\theta$ gives a valid bound). The tail bound of the RH track gives $\lvert Z_j\rvert\le b_j$. Both tracks use this $b_j$, because under (Z) the first $K'$ zeros lie on the critical line; the tracks differ only in $\tau(K')$. When $2nb_j>10^{-7}$ the program encloses $Z_j$ with `acb.integral` and checks $\lvert Z_j\rvert\le b_j$; otherwise it uses $b_j$ directly: termwise moduli and real parts use $b_j$ in place of the term, and the exact partial sum uses the ball $[\pm2b_j]$ in place of $2\operatorname{Re}Z_j$. The integral is computed after the substitution $x=e^v$, with $v$ an affine function of $u\in[0,1]$ on each of the three pieces of $\varphi$; the integrand is an entire function of $u$.

**The supremum $\mathsf S^\ast$.** From $\gamma_{K'}$ on, the program takes the geometric cells $[g,1.002g]$. Each cell takes $\theta=\theta(g)$ and is covered by $W(1.002g)e^{-g\theta}A(\theta)$. For fixed $\theta$, $W(\gamma)e^{-\gamma\theta}$ decreases for $\gamma\ge2/\theta$; so once a cell starts at $g\ge2/\theta$ and $W(g)e^{-g\theta}A(\theta)$ is below the current maximum, the rest of the half-line is covered too, and the program stops. The first cell starts at a double below the lower end point of $\gamma_{K'}$, which the program checks. The current maximum is the exact maximum of the upper end points of the cell enclosures. Every cell value, every cell of $\varepsilon_E$ and every integral enclosure is checked to be finite first; a non-finite enclosure makes the program fail, never skip a cell.

**Wide kernel and parameters.** The kernel at the node $n$ is the $\varphi=\chi Q$ of Appendix M. A parameter set $(\kappa,\ell,\delta)$ gives $\sigma=\kappa\sqrt{n/\pi}$, $n-n_l=n_r-n=\ell\sigma$ and $n_l-a=b-n_r=\delta\sigma$. If $(\ell+\delta)\sigma>0.98(n-1)$, $\sigma$ is reduced to $0.98(n-1)/(\ell+\delta)$, so that the support stays in $(1,\infty)$. The break points are the nearest doubles, used exactly afterwards. The eight parameter sets are $(1.0,4.0,1.5)$, $(0.9,3.5,1.0)$, $(1.0,3.5,1.0)$, $(1.1,4.0,1.0)$, $(0.9,4.0,1.5)$, $(1.0,4.5,1.5)$, $(0.8,3.5,1.0)$ and $(1.2,4.0,1.5)$. For every kernel used, the program checks $\varphi(n)=1$ and $\lvert\varphi(k)\rvert<2^{-90}$ at the other integers; $\sin\pi(x-n)$ vanishes exactly at the integers, so the latter is only a numerical check.

**$\varepsilon_E$.** $\varepsilon_E=\int_0^\infty w\lvert((1-\chi)Q)''\rvert\,dx$ is summed over small cells: in each cell, second-order automatic differentiation on balls encloses the second derivative, which is multiplied by the weight at the right end point and by the cell width; beyond $b+40\sigma$ a closed-form bound by Gaussian moments is used.

**Deciding the threshold.** For the node $n$ and the parameter set $p$, the value $B_p(n;K)$ is computed from $K=K'$ downwards to the first $K$ that fails. The threshold $K_0$ of $[2,N]$ is defined as follows: each node either passes the certificate of Appendix M at $K_0$, or the per-zero certificate of some parameter set passes on all of $[K_0,K']$; and each node passes the certificate of Appendix M at $K'$. A value of the certificate of Appendix M at some $K$ also covers every larger truncation, because $\mathsf S$, $R$ and $C$ do not increase with the height, so every $K\ge K_0$ is covered. The exact partial sum is not monotone in $K$, so it is judged on the whole range $[K_0,K']$. The program also checks that at $K_0-1$ the **lower end points** of the values of both certificates of the node $N$ are strictly above $h_0$ for all eight parameter sets; an undecided comparison counts as a failed check. So at $K_0-1$ the node $N$ passes for no parameter set and no certificate, and $K_0$ is the least value defined above even if different $K$ may use different parameter sets. The per-node thresholds are checked in the same way.

**A lower bound for the true error.** For the exact partial sum, the program computes at $K_0-1$ the quantity $E_{\mathrm{low}}=N\bigl(\lvert\sum_{K_0-1<j\le600}2\operatorname{Re}Z_j\rvert-\tau_{\mathrm{RH}}(600)\bigr)$. By the splitting above it is a lower bound for the true error $\lvert\Lambda(N)-\Lambda_{K_0-1}(N)\rvert$. On $[2,100]$, $K_0=154$, and the minimum of $E_{\mathrm{low}}$ over the eight parameter sets is $0.3534>h_0$. So for these eight kernels the half-gap condition $\lvert\Lambda(100)-\Lambda_{153}(100)\rvert<h_0$ fails at $K=153$, and no certificate can pass there. The sign of the error is not determined, so this does not say on which side $\Lambda_{153}(100)$ lies. The program also computes the same lower bound at $K_0$ for the best parameter set at the node $N$ and checks that it does not exceed $h_0$: a pass means that the true error is below $h_0$, so a lower bound above $h_0$ would expose a wrong pass criterion.

### 7 Explicit $N_0$ (Theorem C)

Theorem C needs an upper bound for the remaining mass $R(T)$ at $T\ge T_N$. Lemma C0 gives one from the frozen count; Lemma C1 gives a much better one assuming (H).

**Lemma C0 (mass bound from the frozen count; frozen theorem and manual derivation).** For every $T\ge4$, without RH,

$$R(T)\le\sum_{\lvert\operatorname{Im}\rho\rvert>T}\frac1{\lvert\rho(1-\rho)\rvert}\le256\Bigl[\frac{\log(T+4)}{T}+\frac{\log(T+4)}{T^2}+\frac14\log\Bigl(1+\frac4T\Bigr)\Bigr]=:\bar R_{\mathrm F}(T).$$

*Proof.* For a nontrivial zero $\rho=\beta+i\gamma$, $\lvert\rho\rvert\ge\lvert\gamma\rvert$ and $\lvert1-\rho\rvert\ge\lvert\gamma\rvert$, so $\operatorname{Re}\frac1{\rho(1-\rho)}\le\frac1{\lvert\rho(1-\rho)\rvert}\le\gamma^{-2}$. Cover $\gamma>T$ by the windows $(T+k,T+k+1]$ and $\gamma<-T$ by the windows $(-T-k-1,-T-k]$, $k\ge0$. Apply the frozen count at $t=T+k$ and at $t=-T-k-1$; both have $\lvert t\rvert\ge4$, and in both windows $\lvert\gamma\rvert\ge T+k$. So

$$R(T)\le128\sum_{k\ge0}\frac{\log(T+k+3)+\log(T+k+4)}{(T+k)^2}\le256\sum_{k\ge0}f(T+k),\qquad f(x)=\frac{\log(x+4)}{x^2}.$$

For $x\ge1$, $x^3f'(x)=\frac x{x+4}-2\log(x+4)<1-2\log5<0$, so $f$ decreases and $\sum_{k\ge0}f(T+k)\le f(T)+\int_T^\infty f$. Integration by parts gives $\int_T^\infty f=\frac{\log(T+4)}T+\frac14\log(1+\frac4T)$. $\square$

$\bar R_{\mathrm F}(T)\sim256\frac{\log T}T$, while $R(T)\sim\frac{\log T}{\pi T}$: the bound is about $256\pi\approx804$ times too large, because the frozen count allows $128\log t$ zeros in a unit window where the true density is $\frac1{2\pi}\log\frac t{2\pi}$. The program checks only that $R(\gamma_K)<\bar R_{\mathrm F}(\gamma_K)$ for $K\le620$; the smallest ratio $\bar R_{\mathrm F}/R$ is $1050.5$.

**Lemma C1 (mass bounds from (H); manual derivation, assuming (H)).** Let $(a,b,c_0)=(0.224,0.556,5.020)$, so that $q(t)=a\log t+b\log\log t+c_0$ is the bound of (H), and put $E(T)=2q(T)+a(2\log T+1)+b(2\log\log T+1/\log T)+2c_0$. Assuming (H), for every $T\ge900$

$$R(T)\le\frac{\log\frac T{2\pi}+1}{\pi T}+\frac{E(T)}{T^2},$$

and, with RH,

$$R(T)\ge\frac{\log\frac T{2\pi}+1}{\pi T(1+\frac1{4T^2})}-\frac{E(T)}{T^2}.$$

*Proof.* The zeros are symmetric under complex conjugation, so the zeros with $\operatorname{Im}\rho<-T$ mirror those with $\operatorname{Im}\rho>T$. For the upper bound, $\operatorname{Re}\frac1{\rho(1-\rho)}\le\gamma^{-2}$ as in Lemma C0, so $R(T)\le2\int_T^\infty\frac{d\mathcal N(t)}{t^2}$; this side needs no RH. For the lower bound, RH gives $\operatorname{Re}\frac1{\rho(1-\rho)}=\frac1{1/4+\gamma^2}$, so $R(T)=2\int_T^\infty\frac{d\mathcal N(t)}{1/4+t^2}$. Integrate by parts and write $\mathcal N=F+(\mathcal N-F)$. The $F$ part of the first integral is $\frac1\pi\int_T^\infty\frac{\log(t/2\pi)}{t^2}dt=\frac{\log(T/2\pi)+1}{\pi T}$, and that of the second lies between this value divided by $1+\frac1{4T^2}$ and this value. In both integrals the remainder is at most $2[\frac{q(T)}{T^2}+\int_T^\infty\frac{2q(t)}{t^3}dt]$ in modulus; then use $\int_T^\infty\frac{2\log t}{t^3}dt=\frac{2\log T+1}{2T^2}$ and $\int_T^\infty\frac{2\log\log t}{t^3}dt\le\frac{\log\log T}{T^2}+\frac1{2T^2\log T}$. $\square$

**Definition of $\Phi(\lambda)$.** Put $N=e^\lambda$; on the RH track $\Lambda=\lambda+\log\lambda+c$ and $h=\Lambda/2$, on the unconditional track $\Lambda=\lambda+\frac12\log\lambda+c$ and $h=\Lambda$. Here $h=g_N^2/(4\pi N)$; the program writes $h$ directly in terms of $\lambda$, without dividing an interval for $g_N^2$ by one for $N$, so that the correlation of the two does not widen the enclosure. Write $T=\pi N+g_N$, $\theta=g_N/(2\pi N)$, $\bar R$ for the mass bound in use ($\bar R_{\mathrm F}(T)$ of Lemma C0, or the upper bound of Lemma C1 assuming (H)), $\bar W=T^2+\frac14$ (RH) or $T^2+\frac34$ (unconditional), $\bar C=C(T)$ (unconditional) or $1$ (RH), $\mathrm{co}=\cos\theta$, $\mathrm{si}=\sin\theta$, $n_{\mathrm{lo}}=46\lambda$, $n_{\mathrm{hi}}=46\lambda+1$, $u=2\sqrt\lambda$ and $M_k(u)=\int_u^\infty s^ke^{-s^2/2}ds$. Then $\Phi=M_w+E_w+M_n+E_n$ with

$$M_w=\frac{\bar R\,\bar W\sqrt2\,\mathrm{br}}{\pi N\,\mathrm{si}}e^{-h(1-3\theta)}\ (\text{RH}),\qquad M_w=\frac{\bar R\,\bar C\,\bar W\sqrt2\,\mathrm{br}}{\pi\sqrt N\,\mathrm{si}\sqrt{\mathrm{co}-\mathrm{si}}}e^{-h(1-3\theta)}\ (\text{unconditional}),$$

$$\mathrm{br}=\frac1{\sqrt{\mathrm{co}-\mathrm{si}}\sqrt{\cos2\theta}}+\frac{\sqrt2}{\pi\sqrt{n_{\mathrm{lo}}}\sqrt{\mathrm{co}-\mathrm{si}}\,(\mathrm{co}+\mathrm{si})};$$

$$E_w=\bar R\,\frac2{\sqrt\pi}N^2\sum_kc_kM_k(u)\ (\text{RH}),\qquad E_w=\bar R\,\bar C\,\frac2{\sqrt\pi}N^{5/2}\sum_kc_k'M_k(u)\ (\text{unconditional}),$$

where $c_k$ and $c_k'$ are the coefficients of $P_{n_{\mathrm{lo}}}(s)(1+\frac{\kappa_w}2s)$ and $P_{n_{\mathrm{lo}}}(s)(1+\kappa_ws)$, $\kappa_w=1/\sqrt{\pi n_{\mathrm{lo}}}$, with $P$ defined below;

$$M_n=n_{\mathrm{hi}}\,\bar R\,\bar C\,\bar W\,e^{-T/10}A_pe^{E_{\max}},\qquad E_{\max}=\frac{(2\beta)^2\sin^2\frac1{10}+\pi\sin\frac15\,n_{\mathrm{hi}}+\pi^2\sin^2\frac1{10}\,(n_{\mathrm{hi}}/6)^2}{2\cos\frac15},$$

where $A_p=r_0^{b}J/m^2$ is taken at $\theta=\frac1{10}$ and $\sigma=m/6$, with $r_0=(m\cos\frac1{10}+\pi(m/6)^2\sin\frac1{10})/\cos\frac15$ and $J=\frac m6\sqrt{2\pi/\cos\frac15}+\frac m{18\cos(1/10)}$; on the RH track $r_0^b=\sqrt{r_0}$ and $m=2$, on the unconditional track $r_0^b=r_0$ and $m=n_{\mathrm{hi}}$;

$$E_n=\bar R\,\frac{2n_{\mathrm{hi}}^{5/2}}\beta\sum_kc_k''M_k(u)\ (\text{RH}),\qquad E_n=\bar R\,\bar C\,\frac{2n_{\mathrm{hi}}^3}\beta\sum_kc_k'''M_k(u)\ (\text{unconditional}),$$

where $c_k''$ and $c_k'''$ are the coefficients of $P^{(n)}(s)(1+\frac{s}{2\beta})$ and $P^{(n)}(s)(1+\frac s\beta)$.

**The cutoff polynomial $P$.** For $\lvert t\rvert\ge L$ ($t=x-n$, $s=t/\sigma$), $\lvert((1-\chi)Q)''\rvert\le e^{-s^2/2}P(\lvert s\rvert)$. This follows from $Q=pG\,q_\pi$ with $p=(1+t/n)^2$, $G=e^{-t^2/(2\sigma^2)}$, $q_\pi=\frac{\sin\pi t}{\pi t}$, the bounds $\lvert q_\pi\rvert\le1$, $\lvert q_\pi'\rvert\le\frac\pi2$, $\lvert q_\pi''\rvert\le\frac{\pi^2}3$ (differentiate $\frac{\sin y}y=\int_0^1\cos(yt)dt$), and $\lvert\chi'\rvert\le\frac{15}{8\Delta}$, $\lvert\chi''\rvert\le\frac{10}{\sqrt3\,\Delta^2}$:

$$\lvert Q''\rvert\le G\Bigl[p''+2\lvert p'\rvert\Bigl(\frac{\lvert t\rvert}{\sigma^2}+\frac\pi2\Bigr)+p\Bigl(\frac{t^2}{\sigma^4}+\frac1{\sigma^2}+\frac{\pi\lvert t\rvert}{\sigma^2}+\frac{\pi^2}3\Bigr)\Bigr],\qquad\lvert Q'\rvert\le G\Bigl[\lvert p'\rvert+\frac{p\lvert t\rvert}{\sigma^2}+\frac{\pi p}2\Bigr],$$

and $\lvert((1-\chi)Q)''\rvert\le\lvert Q''\rvert+2\lvert\chi'\rvert\lvert Q'\rvert+\lvert\chi''\rvert\lvert Q\rvert$. Insert $p\le(1+k_s\lvert s\rvert)^2$, $\lvert p'\rvert\le2i_n(1+k_s\lvert s\rvert)$, $p''=2/n^2\le2i_n^2$ and $\Delta=\sigma$, where $i_n\ge1/n$, $i_s\ge1/\sigma$ and $k_s\ge\sigma/n$. The wide branch takes $(i_n,i_s,k_s)=(1/n_{\mathrm{lo}},\sqrt{\pi/n_{\mathrm{lo}}},1/\sqrt{\pi n_{\mathrm{lo}}})$, which gives $P_{n_{\mathrm{lo}}}$; the narrow branch takes $(\frac12,\beta,\frac1\beta)$, which gives $P^{(n)}$. All coefficients in $s$ are nonnegative.

**$\Phi$ covers every node.** Let $N=e^\lambda$ and $\gamma_K\ge T_N$.

1. *Supremum of the tail.* The $\theta$ of both branches satisfy $T>2/\theta$ (one of the conditions), so $\sup_{\gamma\ge\gamma_K}W(\gamma)e^{-\gamma\theta}=W(\gamma_K)e^{-\gamma_K\theta}\le\bar We^{-T\theta}$. Moreover $R(\gamma_K)\le R(T)\le\bar R$.
2. *Main term of the wide branch.* For $\sigma^2=n/\pi$, $A(\theta)e^{-E_{\max}(n)}\le\frac{\sqrt2\,\mathrm{br}(n)}{\pi n^2\sin\theta}$ (from $\min(1,x)\le x$), and $\mathrm{br}(n)$ decreases in $n$. $E_{\max}(n)=\pi n\frac{\tan\theta}{1-\tan\theta}$. The Taylor coefficients of $\frac{\tan\theta}{1-\tan\theta}$ are all positive, and the coefficient of $\theta^3$ is $\frac43$, so for $\theta\le\frac1{10}$ it is at most $\theta+\theta^2+3\theta^3$; hence $-T\theta+E_{\max}(N)\le-h(1-3\theta)$. $e^{E_{\max}(n)}/n$ is a log-convex function of $n$, so its maximum on $[46\lambda,N]$ is at an end point; the condition $\log\frac N{46\lambda}<\frac{g_N}2(1-\frac{46\lambda+1}N)$ ensures that $n=N$ is not smaller than $n=46\lambda$. The unconditional track has the extra factors $\sqrt{r_0}=\sqrt{n/(\mathrm{co}-\mathrm{si})}$ and $C$, handled in the same way.
3. *Cutoff term of the wide branch.* The weight satisfies $\sqrt x\le\sqrt n(1+\frac{\sigma}{2n}\lvert s\rvert)$ (unconditional: $\max(1,x)\le n(1+\frac\sigma n\lvert s\rvert)$), so $\varepsilon_E\le2\sigma\sqrt n\sum_kc_kM_k(u)$, and the contribution of the node is $n\varepsilon_ER\le\frac2{\sqrt\pi}n^2R\sum c_kM_k(u)$. The coefficients are largest at $n=n_{\mathrm{lo}}$.
4. *Narrow branch.* For $\sigma=(n-1)/\beta$, $L+\Delta=(n-1)/2$ and the support is $[\frac{n+1}2,\frac{3n-1}2]\subset(1,\infty)$. Since $\beta\ge6$, $\sigma\le n/6$; also $n/\sigma\le2\beta$ and $n<n_{\mathrm{hi}}$. So $E_{\max}=\frac{(n/\sigma)^2\sin^2\theta+\pi n\sin2\theta+\pi^2\sigma^2\sin^2\theta}{2\cos2\theta}$ is at most the expression above. $A_p$ bounds $r_0$, $\sqrt{\pi/\alpha}$ and $1/(\alpha r_0)\le2\sigma^2/(n\cos\theta)$ with $\sigma\le n/6$; on the RH track $A_p$ decreases in $n$ and is taken at $n=2$, on the unconditional track it does not decrease and is taken at $n=n_{\mathrm{hi}}$.
5. *Support of the wide branch.* For $n\ge46\lambda$, $\sigma(2\sqrt\lambda+1)/n=(2\sqrt\lambda+1)/\sqrt{\pi n}\le(2+\lambda^{-1/2})/12.02<\frac14$, so the support lies in $[0.75n,1.25n]$.

The certificate of each node is at most the main term plus the cutoff term of its branch, so $\max_nB_n\le\Phi$. The program also checks the conditions $\lambda>1$, $\theta<\frac1{10}$, $T>2/\theta$, $T>20$, $n_{\mathrm{hi}}<N$ and the log-convexity condition above.

**The grid.** Starting from $\lambda=60$ and going down, the program encloses $\Phi$ on the balls covering $[\frac m{500},\frac{m+1}{500}]$ until the first piece on which the enclosure does not lie entirely below $h_0$ or some condition is not established. The right end point of that piece is $\lambda_0$, and $N_0=\lceil e^{\lambda_0}\rceil$. An enclosure in ball arithmetic holds for every $\lambda$ of its piece, so $[\lambda_0,60]$ is covered without gaps.

**$\lambda\ge60$.** $\Phi$ itself increases with $\lambda$ towards a limit, so evaluating it at $\lambda=60$ alone would not suffice. Instead each term gets a majorant that does not increase on $[60,\infty)$, and the majorants are evaluated at $\lambda=60$. Both mass bounds satisfy $\bar R(T)\le\mathrm{Rfac}\cdot\pi/T\le\mathrm{Rfac}/N$, with $\mathrm{Rfac}$ at most $\lambda+b$ times a constant for some fixed $b$; this is the only property of the mass bound that the majorants use.

- *Mass bound assuming (H).* $T=\pi N(1+2\theta)$ and $\log\frac T{2\pi}+1\le\lambda+1-\log2+2\theta$. For $T<1.2\pi N$, $E(T)\le E(1.2\pi N)\le1.45\lambda$ ($E(1.2\pi N)/\lambda$ decreases; the program checks this at $\lambda=60$). So $\mathrm{Rfac}=(\lambda+1-\log2+2\theta)(1+\rho)/\pi^2$ with $\rho=1.45/N$, and $\bar R\bar W\le N(1+2\theta)(\lambda+1-\log2+2\theta)(1+\rho)(1+\frac1{4\pi^2N^2})$.
- *Mass bound from the frozen count.* $T\ge\pi N$, $\log(T+4)\le\lambda+\log\pi+2\theta+\frac4{\pi N}$, and $\frac T4\log(1+\frac4T)\le1$, so $T\bar R_{\mathrm F}(T)\le256L_{\mathrm F}$ with $L_{\mathrm F}=(\lambda+\log\pi+2\theta+\frac4{\pi N})(1+\frac1{\pi N})+1$. So $\mathrm{Rfac}=256L_{\mathrm F}/\pi$, and $\bar R_{\mathrm F}\bar W\le256\pi L_{\mathrm F}N(1+2\theta)(1+\frac1{4\pi^2N^2})$.
- *Main term, RH track.* With $\mathrm{co}-\mathrm{si}\ge1-2\theta$, $\cos2\theta\ge1-2\theta^2$, $\mathrm{co}+\mathrm{si}\ge1$, $\sin\theta\ge\theta(1-\theta^2/6)$, $\frac{\sqrt2}{\pi\theta}=2\sqrt{N/(\pi\Lambda)}$ and $e^{-\Lambda/2}=e^{-c/2}/\sqrt{N\lambda}$,
  $$M_w\le\frac2{\sqrt\pi}e^{-c/2}\cdot\mu\cdot\mathrm{Br}\cdot X,\qquad X=\frac{(1+2\theta)\,\eta\,(1+\frac1{4\pi^2N^2})\,\mathrm{brh}\,e^{3\theta\Lambda/2}}{1-\theta^2/6},$$
  with $\mathrm{brh}=(1-2\theta)^{-1/2}(1-2\theta^2)^{-1/2}+\sqrt2/(\pi\sqrt{46\lambda}(1-2\theta)^{1/2})$. Assuming (H): $\mu=1$, $\eta=1+\rho$ and $\mathrm{Br}=(\lambda+1-\log2+2\theta)/\sqrt{\lambda\Lambda}$. Frozen count: $\mu=256\pi$, $\eta=1$ and $\mathrm{Br}=L_{\mathrm F}/\sqrt{\lambda\Lambda}$. In both cases write the numerator of $\mathrm{Br}$ as $\lambda+b(\lambda)$ with $b$ decreasing on $[60,\infty)$; then $\mathrm{Br}\le1$ is equivalent to $2b+b^2/\lambda\le\log\lambda+c$, whose left side decreases and right side increases, so the program checks it at $\lambda=60$. At $\lambda=60$ the left side is below $0.62$ assuming (H), and below $4.37$ with the frozen count, while the right side is $4.09+c$; every $c$ in the tables satisfies the check. $\theta=\sqrt{\Lambda/(2\pi N)}$, $\theta\Lambda=\Lambda^{3/2}/\sqrt{2\pi N}$, $\rho$ and $\mathrm{brh}$ all decrease in $\lambda$, so $X(\lambda)\le X(60)$.
- *Main term, unconditional track.* In the same way $M_w\le\sqrt{2/\pi}\,e^{-c}\,\mu\,\mathrm{Br}_UX_U$, where $X_U$ has the extra factors $C\le\sqrt{1+1/(\pi^2N^2)}$ and $(1-2\theta)^{-1/2}$, the exponential $e^{3\theta\Lambda}$, and $1+\frac3{4\pi^2N^2}$ in place of $1+\frac1{4\pi^2N^2}$. $\mathrm{Br}_U\le1$ becomes $2b+b^2/\lambda\le\frac12\log\lambda+c$, with right side $2.04+c$ at $\lambda=60$.
- *$E_w$ and $E_n$.* $M_k(u)\le\kappa_ku^{k-1}e^{-u^2/2}=\kappa_ku^{k-1}N^{-2}$ with $\kappa_0=\kappa_1=1$ and $\kappa_k=u^2/(u^2-(k-1))$ for $k\ge2$ (from $M_k=u^{k-1}e^{-u^2/2}+(k-1)M_{k-2}$ and $M_{k-2}\le M_k/u^2$). The coefficients of the wide branch do not increase with $n_{\mathrm{lo}}$, so their values at $\lambda=60$ are used. The coefficients of the narrow branch contain $\beta$. $P^{(n)}$ comes from $(i_n,i_s,k_s)=(\frac12,\beta,\frac1\beta)$, and $\beta$ enters only through $i_s$ and $k_s$: $i_s$ appears at most squared in the bound for $Q''$, the coefficient $\frac{15}{8}i_s$ of $\chi'$ multiplies the bound for $\lvert Q'\rvert$, which is at most linear in $i_s$, and the coefficient of $\chi''$ is $i_s^2$; $k_s$ appears only with negative powers of $\beta$. All terms add with positive coefficients, and so do the weight factors $1+\frac s{2\beta}$ and $1+\frac s\beta$. So each coefficient in $s$ is $c_k(\beta)=\sum_{a\le2}\alpha_{k,a}\beta^a$ with $\alpha_{k,a}\ge0$, and $c_k(\beta)/\beta^2$ does not increase with $\beta$. $\beta=2(2\sqrt\lambda+1)$ increases with $\lambda$, so for $\lambda\ge60$, $c_k(\beta)\le\frac{c_k(\beta_{60})}{\beta_{60}^2}\beta^2$. Then $E_w$ becomes $(\lambda+b)\,\mathrm{poly}(\lambda)e^{-\lambda}$ (unconditional: $e^{-\lambda/2}$) and $E_n$ becomes $(\lambda+b)\,\mathrm{poly}(\lambda)e^{-3\lambda}$, with polynomials of degree below $10$; these decrease on $\lambda\ge60$.
- *$M_n$.* $\bar R\bar W\le\mathrm{Rfac}\,\pi^2N(1+2\theta)(1+\frac3{4\pi^2N^2})$ and $e^{-T/10}\le e^{-\pi N/10}$, while $E_{\max}$ is a quadratic polynomial in $\lambda$; so $M_n\le(\lambda+b)\,\mathrm{poly}(\lambda)\,N\,e^{E_{\max}(\lambda)-\pi N/10}$, which decreases on $\lambda\ge60$.
- *Conditions.* The margins of $\theta<\frac1{10}$, $\pi N\theta>2$, $46\lambda+1<N$ and the log-convexity condition all increase with $\lambda$; the program checks them at $\lambda=60$.

At $\lambda=60$ the factor is $X=1.0085686\ldots$ in every row. The other three terms together are at most $2.7\times10^{-23}$ (RH) and $3.1\times10^{-10}$ (unconditional) with the frozen count, and $3.2\times10^{-26}$ and $3.7\times10^{-13}$ assuming (H). The majorant decreases in $c$: the main term carries $e^{-c/2}$ or $e^{-c}$, while $X$ and the other three terms depend on $c$ only through $\theta<10^{-12}$ at $\lambda=60$. As $\lambda\to\infty$ the main-term majorant tends to $\frac2{\sqrt\pi}\mu e^{-c/2}$ (RH) or $\sqrt{2/\pi}\,\mu e^{-c}$ (unconditional).

- Assuming (H) ($\mu=1$), the limits equal $h_0$ at $c=2.361$ (RH) and $c=0.834$ (unconditional), the values of Appendix M, which only ensure that some $N_0$ exists. With $X>1$ the majorant is below $h_0$ from $c=2.38$ and $c=0.85$ on, on the grid $0.01\mathbb Z$; the program checks the values $0.34621834$ and $0.34394991$ there.
- With the frozen count ($\mu=256\pi$), the limits equal $h_0$ at $c=2\log(512\sqrt\pi/h_0)=15.7407\ldots$ and $c=\log(256\sqrt{2\pi}/h_0)=7.5237\ldots$; with $X$ the majorant is below $h_0$ from $c=15.76$ and $c=7.54$ on, and the program checks the values $0.34618626$ and $0.34391804$ there.

The parameter $c$ enters only $g_N$, the second-order term of $T_N$, so a larger $c$ does not change the first two terms of the number of zeros needed. On the unconditional track the frozen-count $N_0$ hardly moves for large $c$: from $c=12$ to $c=16$ it goes from $33065467$ to $32345971$, because at $\lambda_0$ almost all of $\Phi$ is the cutoff term $E_w$ of the wide branch, which contains $\bar R$ and $\bar C$ and so depends on $c$ only through $T$: at $c=16$, $\Phi(\lambda_0)=0.344677$, with $M_w=6.2\times10^{-5}$ and $E_n=3.6\times10^{-8}$. On the RH track at $c=24$ the cutoff terms $E_n=0.274$ and $E_w=0.062$ dominate in the same way, with $M_w=0.0088$.

## Output of the certificates

The program uses the ball arithmetic of python-flint 0.9.0 at a working precision of $128$ bits; the zeros are computed at $200$ bits. The numbers below are printed by the default run, except in the rows marked `--n1000` (the first $3200$ zeros) and in the columns marked `--verbose`.

**Theorem A' and Corollary A4.**

| Quantity | Value |
| :--- | :--- |
| $\max_{2\le n\le200}\Sigma/(\sqrt2n)$ | $0.999801$ |
| largest ratio of $\lvert\ell\rvert$ to its bound in the spot checks of Lemma A3 ($n=20,100$; $\gamma/(\pi n)\in\{0,0.25,0.5,0.75,0.9,0.97\}$) | $0.372$ |
| $\min_{K\le600}\gamma_KR(\gamma_K)$ (at $K=1$) | $[0.5115843301\pm2.34\times10^{-11}]$ |
| $\min_{600<K\le3200}\gamma_KR(\gamma_K)$ (`--n1000`, at $K=601$) | $1.9106430$ |
| $\frac{\pi}{\sqrt2}m_{600}$ and its ratio to $h_0$ | $1.1364546$, $3.27911$ |
| assuming (H): lower bound for $K>600$ | $\gamma_KR(\gamma_K)\ge1.87928$ |
| $r^\ast$ | $0.304960$ |
| $n_0(\varepsilon)$ for $\varepsilon=0.5,1,1.5,2$ | $467,\ 88,\ 32,\ 15$ |
| largest $n$ with $(\pi-\varepsilon)n<\gamma_{600}$, the same $\varepsilon$ | $355,\ 438,\ 572,\ 822$ |
| largest $n$ with $(\pi-\varepsilon)n<\gamma_{3200}$ (`--n1000`) | $1412,\ 1742,\ 2272,\ 3268$ |
| node $100$ | $\varepsilon=0.95$, $\gamma_K>219.159$, $K\ge91$ |
| node $1000$ (`--n1000`) | $\varepsilon=0.37$, $\gamma_K>2771.593$, $K\ge2247$ |
| $f_{100}(\varepsilon_{100})$, $\varepsilon_{100}=1.0758$ | $0.92157$ |
| largest $N$ with $\pi N-\sqrt{8\pi N\log N}<\gamma_{600}$; with $\gamma_{3200}$ (`--n1000`) | $374$; $1344$ |
| $\lVert\psi\rVert_1$ for the parameters $(1.0,4.0,1.5)$ at $n=10,100,1000$ | $\le0.1267,\ 0.01414,\ 0.001414$ |

How to read the table: the first two rows are numerical spot checks of the bound for $\Sigma$ and of Lemma A3, with margins $2\times10^{-4}$ and about $2.7$. The middle rows give the constants of Corollary A4. The last row shows that the wide kernels of the book lie far inside the mass condition.

**Per-zero certificate.** Each row gives, at the threshold $K_0$, the value of the certificate at the node $N$ for the best parameter set, and at $K_0-1$ the smallest value at the node $N$ over the eight parameter sets. The values are the centers of balls of radius below $5\times10^{-9}$. In parentheses, where it differs in the printed digits, stands the lower end point used for the minimality check: $b_j$, $\mathsf S^\ast$ and $\varepsilon_E$ fixed, $\lvert Z_j\rvert$, $\operatorname{Re}Z_j$ and $R$ at their lower end points, and a zero that is not integrated contributing $0$. The three last columns come from a default run with `--verbose`. The mode `--n1000 --verbose` was not run, so the rows for $[2,1000]$ give the thresholds alone.

| Interval | Bound | Track | $K'$ | $K_0$ | Best set at $K_0$ | Value at $K_0$ | Smallest value at $K_0-1$ |
| :--- | :--- | :--- | ---: | ---: | :--- | ---: | ---: |
| $[2,10]$ | termwise moduli | RH | $200$ | $5$ | $(1.0,4.0,1.5)$ | $0.34224253$ | $0.60741397$ ($0.60740805$) |
| $[2,10]$ | termwise moduli | unconditional | $200$ | $5$ | $(1.0,4.0,1.5)$ | $0.34226106$ | $0.60744871$ ($0.60744279$) |
| $[2,100]$ | termwise moduli | RH | $214$ | $161$ | $(1.0,4.0,1.5)$ | $0.34495125$ | $0.38082985$ |
| $[2,100]$ | termwise moduli | unconditional | $214$ | $171$ | $(1.0,4.0,1.5)$ | $0.33338875$ | $0.34661611$ |
| $[2,100]$ | termwise moduli | RH | $226$ | $161$ | $(1.0,4.0,1.5)$ | $0.32520769$ | $0.36108755$ |
| $[2,100]$ | termwise moduli | unconditional | $226$ | $161$ | $(1.0,4.0,1.5)$ | $0.34465805$ | $0.38007774$ |
| $[2,100]$ | real parts only | RH | $226$ | $157$ | $(1.0,4.0,1.5)$ | $0.34125502$ | $0.36128772$ |
| $[2,100]$ | real parts only | unconditional | $226$ | $157$ | $(1.1,4.0,1.0)$ | $0.34316155$ | $0.38645202$ |
| $[2,100]$ | exact partial sum | RH | $226$ | $154$ | $(1.0,4.0,1.5)$ | $0.33329944$ | $0.35728572$ |
| $[2,100]$ | exact partial sum | unconditional | $226$ | $155$ | $(1.0,4.0,1.5)$ | $0.29683044$ | $0.35102083$ |
| $[2,100]$ | exact partial sum | unconditional | $600$ | $154$ | $(1.0,4.0,1.5)$ | $0.33164526$ | $0.35383793$ ($0.35380369$) |
| $[2,1000]$ | termwise moduli | RH | $3200$ | $2693$ (`--n1000`) | | | |
| $[2,1000]$ | termwise moduli | unconditional | $3200$ | $2693$ (`--n1000`) | | | |

How to read the table: every value at $K_0$ lies below $h_0=0.34657359$, the closest by $1.6\times10^{-3}$ (termwise moduli, RH track, $K'=214$). Every value at $K_0-1$ lies above $h_0$, the closest by $4.3\times10^{-5}$ (termwise moduli, unconditional track, $K'=214$), which is far more than the radii of the balls. So no threshold depends on the last digits of an enclosure. The best set is the first of the eight sets, in the order of Section 6, whose own threshold at the node $N$ is smallest; another set with the same threshold may give a smaller value there.

**Soundness checks.** The default run makes five checks at the nodes $10$ and $100$ (parameters $(1.0,4.0,1.5)$, $K'=214$) and compares both mass bounds with the first $620$ zeros.

| Check | Node $10$ ($n=9,10$) | Node $100$ ($n=97,100$) |
| :--- | :--- | :--- |
| enclosures of Gauss-Legendre and `acb.integral` overlap | zeros $1,33,64$; radius $\le4.8\times10^{-26}$ | zeros $1,145,288$; radius $\le3.5\times10^{-27}$ |
| $(\frac14+\gamma_j^2)\lvert Z_j\rvert\le\mathsf S^\ast+\varepsilon_E$ for $j=215,\dots,234$ | holds on both tracks | holds on both tracks |
| $\min_{K\le214}B/E_{\mathrm{low}}$ | $\ge1.406$ | $\ge1.880$ |
| $\tau(K')$ is at least the value from an independently computed $R(\gamma_{K'})$ (with the factor $C$ on the unconditional track) | holds on both tracks | holds on both tracks |
| explicit-formula residual against the allowed value $n\tau(600)$ | $[\pm9.12\times10^{-6}]$ against $3.23\times10^{-6}$; $[\pm8.68\times10^{-6}]$ against $2.96\times10^{-6}$ | $[\pm1.74\times10^{-5}]$ against $2.82\times10^{-5}$; $[\pm1.73\times10^{-5}]$ against $2.81\times10^{-5}$ |
| frozen count: $\min_{K\le620}\bar R_{\mathrm F}(\gamma_K)/R(\gamma_K)$ | $\ge1050.5$ | |
| (H): $\min_{K\le620}R_{\mathrm{upper}}/R$ | $\ge1.0166$ | |

How to read the table: the first row shows that two quadratures give the same $Z_j$ independently. The second shows that the supremum of the tail covers the zeros above $\gamma_{K'}$. The third shows that the certificate is not below the lower bound $E_{\mathrm{low}}$ of the true error. The fourth recomputes the mass factor $R(\gamma_{K'})$ of $\tau(K')$ from the zeros with separate code, which detects a shifted index. The fifth tests the explicit formula itself: the program asserts that the enclosure of the residual meets $[-n\tau,n\tau]$. At $n=97,100$ the radius of the enclosure is below $n\tau$, so the whole enclosure lies in the allowed range. At $n=9,10$ the radius exceeds $n\tau$, because the zeros that are not integrated enter as $[\pm2b_j]$; there the test detects only deviations above about $1.2\times10^{-5}$, about four times the allowed value. The last two rows show only that the two mass bounds agree with the first $620$ zeros; the frozen-count bound is more than $1000$ times larger than the remaining mass there.

**Explicit $N_0$ with the frozen count.**

| Track | $c$ | $\lambda_0$ | $N_0$ | $\Phi(\lambda_0)$ | $T_{N_0}$ | majorant for $\lambda\ge60$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| RH | $16$ | $5727/500$ | $94278$ | $0.344356$ | $300390.13$ | $0.307040$ |
| RH | $17$ | $5292/500$ | $39498$ | $0.344505$ | $126811.97$ | $0.186229$ |
| RH | $18$ | $5170/500$ | $30947$ | $0.345048$ | $99662.081$ | $0.112954$ |
| RH | $20$ | $5086/500$ | $26161$ | $0.345652$ | $84496.135$ | $0.0415533$ |
| RH | $24$ | $5051/500$ | $24392$ | $0.344894$ | $78991.305$ | $0.00562363$ |
| unconditional | $8$ | $9568/500$ | $204483941$ | $0.344524$ | $6.4267639\times10^{8}$ | $0.217110$ |
| unconditional | $9$ | $8899/500$ | $53650428$ | $0.344473$ | $1.6868577\times10^{8}$ | $0.0798702$ |
| unconditional | $10$ | $8731/500$ | $38339836$ | $0.344632$ | $1.2056613\times10^{8}$ | $0.0293826$ |
| unconditional | $12$ | $8657/500$ | $33065467$ | $0.344575$ | $1.0399124\times10^{8}$ | $0.00397651$ |
| unconditional | $16$ | $8646/500$ | $32345971$ | $0.344677$ | $1.0173665\times10^{8}$ | $7.28325\times10^{-5}$ |

**Explicit $N_0$ assuming (H).**

| Track | $c$ | $\lambda_0$ | $N_0$ | $\Phi(\lambda_0)$ | $T_{N_0}$ | $K\le$ | majorant for $\lambda\ge60$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| RH | $3$ | $4337/500$ | $5849$ | $0.344248$ | $19087.722$ | $21333$ | $0.253933$ |
| RH | $4$ | $3902/500$ | $2451$ | $0.344587$ | $8160.029$ | $8022$ | $0.154018$ |
| RH | $5$ | $3779/500$ | $1917$ | $0.344802$ | $6438.286$ | $6088$ | $0.0934167$ |
| RH | $6$ | $3722/500$ | $1710$ | $0.344592$ | $5778.185$ | $5365$ | $0.0566601$ |
| RH | $8$ | $3672/500$ | $1547$ | $0.344373$ | $5270.194$ | $4817$ | $0.0208441$ |
| unconditional | $1.5$ | $4849/500$ | $16286$ | $0.344277$ | $52749.581$ | $67470$ | $0.179558$ |
| unconditional | $2$ | $4534/500$ | $8674$ | $0.344353$ | $28399.573$ | $33531$ | $0.108907$ |
| unconditional | $3$ | $4368/500$ | $6223$ | $0.344750$ | $20551.237$ | $23209$ | $0.0400647$ |
| unconditional | $4$ | $4320/500$ | $5654$ | $0.345629$ | $18747.661$ | $20899$ | $0.0147390$ |
| unconditional | $6$ | $4296/500$ | $5389$ | $0.345085$ | $17958.083$ | $19896$ | $0.00199470$ |

How to read the tables: $\Phi(\lambda_0)$ is the value at $\lambda_0$, below $h_0=0.346574$ in every row, and the enclosure on every piece of $[\lambda_0,60]$ lies entirely below $h_0$. The enclosure on the piece just below $\lambda_0$ has a width of about $0.013$ and does not lie entirely below $h_0$, so the grid stops there. This does not show that $\Phi$ exceeds $h_0$ there: $N_0$ is the value this grid gives, and a finer grid may give a smaller one. The column $K\le$ bounds the number of zeros needed at $N=N_0$: the least $K$ with $\gamma_K\ge T_{N_0}$ is at most $\mathcal N(T_{N_0})+1\le F+q+1$, so it also assumes (H); the frozen count gives no useful bound of this kind. The last column is the majorant for $\lambda\ge60$, far below $h_0$ in every row; the main-term factor $X$ is $1.0085686$ in every row.

## Control runs

A changed input should make the program fail. Each change below is switched on by `--mutate NAME` and alters one input or formula; the program does not know which change is expected to be caught. Each was run with `--quick --keep-going --mutate NAME`. The `--quick` mode runs every soundness check, the numbers of Corollary A4, the per-node and uniform thresholds on $[2,10]$ and the threshold on $[2,100]$ for termwise moduli on the RH track with $K'=214$; it skips the other thresholds on $[2,100]$ and the $N_0$ tables. With `--keep-going` the program continues after the first failure, and any failure makes the exit code $1$. The first two changes were also run in full.

| Name | What changes | Exit code | First failing step | Failure lines per step | Thresholds on $[2,10]$ and $[2,100]$ | Wall / CPU |
| :--- | :--- | ---: | :--- | :--- | :--- | :--- |
| `mass_shift` | the mass of $\tau(K')$ is taken as $R(\gamma_{K'+1})$ | $1$ | tail mass: $\tau(214)$ at $n=10$ is below the value from the recomputed $R(\gamma_{K'})$ | tail mass $4$ | $5,5$; $161$ (unchanged) | $132$ s / $46$ s |
| `loose_criterion` | a certificate passes when it is below $1.05h_0$ | $0$ | not rejected | none | $5,5$; $161$ (unchanged) | $103$ s / $39$ s |
| `sigma_mismatch` | the integrals $Z_j$ use $0.97\sigma$, the analytic bounds $\sigma$ | $1$ | expected threshold: $162$ on $[2,100]$, expected $161$ | threshold $1$ | $5,5$; $162$ | $111$ s / $40$ s |
| `sinc_freq` | the frequency of the $\operatorname{sinc}$ factor of the kernel is multiplied by $1.002$ | $1$ | interpolation: the kernel at $n=10$ does not vanish at $2$ | interpolation $4892$, explicit formula $4$, threshold $1$ | $5,5$; $162$ | $138$ s / $44$ s |
| `drop_conj` | the factor $2$ of a conjugate pair is dropped | $1$ | true error: at $n=10$, $B(13)$ is below the lower bound of the true error | true error $9$, per-node $2$, threshold $3$ | $4,4$; $155$ | $120$ s / $38$ s |
| `theta_scale` | $b_j$ uses $e^{-1.1\gamma\theta}$ | $1$ | $b_j\ge\lvert Z_j\rvert$: $n=10$, zero $22$ | $b_j\ge\lvert Z_j\rvert$ $1765$, true error $1$, threshold $1$ | $5,5$; $155$ | $104$ s / $35$ s |
| `drop_eps` | $b_j$ omits $\varepsilon_E/(\frac14+\gamma^2)$ | $1$ | $b_j\ge\lvert Z_j\rvert$: $n=2$, zero $16$ | $b_j\ge\lvert Z_j\rvert$ $112$ | $5,5$; $161$ | $42$ s / $15$ s |
| `index_slip` | $Z_j$ is integrated at $\gamma_{j+1}$, and the Gauss-Legendre check uses the same wrong index | $1$ | explicit formula: residual $-0.6157$ at $n=9$ against $n\tau(600)=3.2\times10^{-6}$ | explicit formula $4$, per-node $2$, threshold $3$ | $4,4$; $160$ | $93$ s / $38$ s |
| `mass_shift`, full run | as above | $1$ | tail mass | tail mass $4$, threshold $1$ (unconditional, $K'=214$: $170$, expected $171$) | the other nine thresholds on $[2,100]$ unchanged | $242$ s / $93$ s |
| `loose_criterion`, full run | as above | $1$ | expected threshold: termwise moduli, unconditional, $K'=214$ gives $169$, expected $171$ | threshold $6$, true-error consistency $2$ | six thresholds on $[2,100]$ drop by $1$ or $2$ | $279$ s / $114$ s |

How to read the table: the first failing step is the step of the first `FAIL` line. The expected thresholds are the archived results written into the program; they show only that a result changed. The other steps are independent checks, which show what is wrong. Seven of the eight changes are rejected under `--quick`, six of them by an independent check. `sigma_mismatch` is caught only by the expected value: the two kernels differ little, $b_j$ still covers the integrals, and the explicit formula uses the same changed kernel, so every independent check passes; the threshold rises to $162$, so mixing the two kernels is formally invalid but numerically more conservative. `loose_criterion` is invisible under `--quick`, because the values at $K_0-1$ there ($0.607$ and $0.381$) exceed $1.05h_0=0.364$, so no threshold changes. In the full run two independent consistency checks reject it: the exact partial sum passes at $K=153$ on the RH track with $K'=226$ and on the unconditional track with $K'=600$, where the lower bounds $0.353449$ and $0.362004$ of the true error at the node $100$ exceed $h_0$. The recomputation of the tail mass and the true-error consistency at the threshold were designed for `mass_shift` and `loose_criterion`, so their rejection of these two changes is not a blind test; without them both changes are caught only by the expected values of a full run. `theta_scale` and `drop_conj` lower the threshold to $155$, which makes the certificate unreliable, and independent checks reject both.

## Running

```sh
python3 -B explicit-truncation-per-zero-and-n0-certificate.py
python3 -B explicit-truncation-per-zero-and-n0-certificate.py --n1000
python3 -B explicit-truncation-per-zero-and-n0-certificate.py --n0
python3 -B explicit-truncation-per-zero-and-n0-certificate.py --quick --keep-going --mutate index_slip
```

The first line is the default run, the second covers $[2,1000]$ with the first $3200$ zeros, the third computes only the two $N_0$ tables, and the fourth is one control run. Every mode accepts `--verbose`. A run that establishes every item prints one line `[ok] ...` per item and ends with `RESULT: as stated`; a failed check prints `FAIL [step] ...` and `RESULT: failed`, and the exit code is $1$.

Timings: CPU time is taken from the shell's `times`; wall time includes waiting, since the runs shared a machine with four cores and a load of about $16$ with other jobs.

| Run | Wall | CPU (one core) |
| :--- | ---: | ---: |
| default run | $254$ s | $90$ s |
| default run with `--verbose` | $308$ s | $139$ s |
| `--n1000` | $751$ s | $307$ s |
| one `--quick` control run | $42$ to $138$ s | $15$ to $46$ s |
| the two full control runs | $242$ s and $279$ s | $93$ s and $114$ s |

How to read the table: the CPU time measures the computation itself; the wall time also contains the waiting for a share of the processors and varies with the load.

## What is not covered

- Kernels that vanish only at prime powers: Lemma A1 needs the kernel to vanish at every integer other than $n$, so these kernels lie outside the lower bound.
- Kernels whose mass $\lVert\psi\rVert_1$ grows exponentially with $n$ and whose support is not short: neither Theorem A' nor Theorem A applies.
- Certificates that use the positions of the zeros: the lower bound concerns only class $\mathcal C$. The thresholds of Proposition B lie below the wide-kernel threshold of class $\mathcal C$, which is consistent with the lower bound. How many zeros an arbitrary decision procedure needs is not addressed.
- The least threshold of class $\mathcal C$ on finite intervals has not been computed: on $[2,100]$ the lower bound is $91$ and the wide-kernel certificate gives $199$.
- The per-zero certificate depends on assumption (Z). The true threshold has been established only for the eight parameter sets, on $[2,100]$ and for the exact partial sum; on $[2,10]$ and $[2,1000]$ only termwise moduli were computed.
- The minimality of the thresholds is decided relative to the upper bounds $\mathsf S^\ast$ and $\varepsilon_E$ that the program computes, and for the exact partial sum also relative to the $b_j$ of the zeros that are not integrated. Other choices of these bounds, for example other $\theta_j$ or a finer grid, may lower the thresholds. The value $154$ of the exact partial sum on $[2,100]$ also has the lower bound for the true error and does not depend on these choices.
- The `--n1000` mode recomputes only the zeros, the constants of Corollary A4 and the thresholds on $[2,1000]$; it runs no soundness checks. Its thresholds use the same code as the default run.
- The explicit $N_0$ is not a minimum: $\Phi$ is only an upper bound for the certificates, the grid step is $\frac1{500}$, and the enclosure below $\lambda_0$ merely fails to lie entirely below $h_0$. The range $1000<N<N_0$ is covered neither by the finite thresholds nor by Theorem C.
- Without an assumption, only the frozen-count rows of Theorem C are available, and their $N_0$ are large: the frozen count exceeds the true density of zeros by a factor of about $256\pi\approx804$, so the smallest $N_0$ in the table are $24392$ (RH track) and $32345971$ (unconditional track).
- Three conclusions need a lower bound for the remaining mass beyond the computed zeros, and the frozen count, an upper bound for the number of zeros, cannot provide one. They keep the assumption (H): $\gamma_KR(\gamma_K)\ge1.879$ for $K>3200$ (Corollary A4, item 1; for $600<K\le3200$ the direct minimum $1.9106430$ of `--n1000` needs no assumption); item 2 for $n$ beyond the ranges covered by the computed zeros; and item 4 for $N>1344$. Subtracting the frozen-count bound for the mass between $\gamma_{3200}$ and $T$ from $R(\gamma_{3200})$ gives a positive lower bound only for $T-\gamma_{3200}$ below about $\gamma_{3200}/804\approx4.6$. The column $K\le$ of the (H) table also keeps (H): it needs an upper bound for $\mathcal N(T)$ close to $F(T)$, and summed over unit windows the frozen count bounds $\mathcal N(T)$ only by about $804$ times its true size.
- The following have not been independently re-derived or recomputed. In Theorem C: the coefficients of the cutoff polynomial, $E_{\max}$ and the prefactor of the narrow branch, and the monotonicity of each majorant for $\lambda\ge60$; the structure of $\Phi$, its main terms, Lemma C1 and the gapless grid have been. The guarantees of Arb's `acb.zeta_zeros` (isolation, simplicity, completeness) and the published verification cited in Section 22.4 of the book have not been checked. The threshold $2693$ on $[2,1000]$ comes from this program only; the bound $K\ge2247$ at the node $1000$ and $m_{3200}$ have been recomputed independently. The true error has been computed independently only at the nodes $97$ to $100$. Theorem A has been checked only in its statement and main line, and Lemma A3 numerically only at $28$ points.
- Known blind spots of the checks: at $n=9,10$ the explicit-formula test detects only deviations above about four times the allowed value; the program builds each zero as $\frac12+i\gamma_j$, so it does not test the real part; a missing zero high up, for example the $590$th, changes no residual at the nodes up to $100$ and goes unnoticed, while a missing $150$th zero is detected; halving $\varepsilon_E$ changes no output, since $\varepsilon_E$ has a single implementation (a floating-point check by another method in $16$ cases found the program's bound above the computed value, which supports it but proves nothing); the stopping rule of the supremum grid is not exercised, because every certificate that decides a threshold has $T>\pi n$, where the supremum is attained at the start of the grid.
- The frozen-count mass bound $\bar R_{\mathrm F}$ is checked numerically only for consistency at the first $620$ zeros; its proof is Lemma C0.
- The constants of Theorems A and A' have not been optimized.
