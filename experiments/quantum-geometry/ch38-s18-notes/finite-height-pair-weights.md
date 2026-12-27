# Weights of pairs of zeta zeros at a fixed or a shrinking height difference

Section 38.18.4 weights ordered pairs of zeta zeros near the height $2T$ by a test function of their height difference and asks how the two gate names of a pair are distributed. This note proves the two finite-height statements of the section: the error $O(1/L)$ for the test $R_*$ at a fixed difference $b$, and, for the test with the twelfth power, the errors $O((b+L^{-1})^{h-1}/L)$ uniformly in $0\le b\le\frac12$ together with the count of zero pairs. The program `finite-height-pair-weights.py` checks the finite ingredients: the Fourier supports and moments of the tests, admissible values of $A$, the resonance cases of Lemma 1, the Haar masses and the box minorant.

## 0. Setting and results used

Let $T$ be large, $L=\log T$, $\ell=KT/L^2$ with a fixed $K>0$, and $B=(2T-\ell,2T]$. Zeros are counted with multiplicity. The phases of an ordinate $\gamma$ are $x(\gamma)=(\gamma\log p\bmod 2\pi)_{p}$ for the six primes $p\in P=\lbrace2,3,5,7,11,13\rbrace$. The gate name of $\gamma$ has the bit $\operatorname{sgn}\cos(\gamma\log p)$ at $p$, positive at $0$. So the bit tells which of the two half circles $I_+=[-\frac\pi2,\frac\pi2]$ and $I_-$ (the open complement) contains the phase. Write $\vartheta=(\log p)_p$.

Fix $0\le b\le\frac12$ and $A>0$, put $s=b-\frac{4\pi A}L$, and give an ordered pair of zeros the weight $R(u)$ with $u=u(\gamma,\gamma')=\frac{(\gamma'-\gamma-s)L}{2\pi}$. For names $\alpha,\beta$ let
$$\Omega(\alpha,\beta)=\sum_{\gamma,\gamma'\in B}R(u)\,\mathbf 1[\text{$\gamma$ has the name $\alpha$ and $\gamma'$ the name $\beta$}],\qquad \Omega=\sum_{\gamma,\gamma'\in B}R(u),$$
and $\omega(\alpha,\beta)=\Omega(\alpha,\beta)/\Omega$. Let $F$ be the set of primes at which $\alpha$ and $\beta$ differ and $h=|F|$. For $|d|\log13\le\pi$ put
$$H_d(\alpha,\beta)=\prod_{p\in F}\frac{|d|\log p}{2\pi}\prod_{p\notin F}\frac{\pi-|d|\log p}{2\pi}.$$
A half circle meets a half circle shifted by $\delta$, $|\delta|\le\pi$, in one arc of length $\pi-|\delta|$ if both are equal and $|\delta|$ otherwise. So $H_d(\alpha,\beta)$ is the probability that a uniform point $x$ of the torus has the name $\alpha$ and $x+d\vartheta$ the name $\beta$. For fixed $b$ this is the limit law of section 38.18.4: uniform early bits and independent flips with the shares $\frac{b\log p}\pi$.

**Results used.** They are results from the literature, except (E1). None of them is proved here.

- (E1) All non-trivial zeros have real part $\frac12$. This is the frozen Lean declaration `D5/S3/Zeros/GRH.riemannHypothesis` of the formalization repository. So all ordinates $\gamma$ are real.
- (E2) Riemann–von Mangoldt: $N(t)=\frac t{2\pi}\log\frac t{2\pi}-\frac t{2\pi}+O(\log t)$ (E. C. Titchmarsh, *The Theory of the Riemann Zeta-Function*, 2nd ed., Oxford 1986, chapter IX). In particular every interval of length $1$ in $[0,3T]$ contains $O(L)$ ordinates.
- (E3) Gonek's uniform version of Landau's formula: for $x,X>1$, $\sum_{0<\gamma\le X}x^\rho=-\frac X{2\pi}\Lambda(x)+O(x\log(2xX)\log\log3x)+O(\log x\,\min(X,\frac x{\langle x\rangle}))+O(\log 2X\min(X,\frac1{\log x}))$, where $\Lambda(x)=0$ unless $x$ is a prime power and $\langle x\rangle$ is the distance from $x$ to the nearest prime power other than $x$ (S. M. Gonek, "An explicit formula of Landau and its applications to the theory of the zeta-function", *Contemp. Math.* 143, 1993, 395–413).
- (E4) Weil's explicit formula: let $h$ be analytic in $|\operatorname{Im}t|\le\frac12+\varepsilon$ with $h(t)\ll(1+|t|)^{-2}$ there, and $g(y)=\frac1{2\pi}\int h(t)e^{-ity}\,dt$. Then $\sum_\rho h(\gamma)=h(\frac i2)+h(-\frac i2)+\frac1{2\pi}\int h(t)\bigl(\operatorname{Re}\psi(\frac14+\frac{it}2)-\log\pi\bigr)dt-\sum_{k\ge2}\frac{\Lambda(k)}{\sqrt k}\bigl(g(\log k)+g(-\log k)\bigr)$, where $\psi=\Gamma'/\Gamma$ (H. Iwaniec and E. Kowalski, *Analytic Number Theory*, AMS 2004, chapter 5, on the explicit formula). Stirling's formula gives $\operatorname{Re}\psi(\frac14+\frac{it}2)=\log\frac{1+|t|}2+O(\frac1{1+|t|})$.
- (E5) Von Koch: since (E1) holds, $\psi(x)=x+O(\sqrt x\log^2x)$ (H. von Koch, *Acta Math.* 24, 1901, 159–182). By partial summation, and because prime powers $p^j$ with $j\ge2$ contribute $O(\sqrt x\log^2x)$, $\sum_{k\le x}\Lambda(k)^2=x\log x-x+O(\sqrt x\log^3x)$.
- (E6) Selberg's polynomials: for an arc $I$ of length $\lambda\ge0$ and $M\ge1$ there are real trigonometric polynomials $s^\pm_I$ of degree at most $M$ with $s^-_I\le\mathbf 1_I\le s^+_I$ and mean values $\frac\lambda{2\pi}\pm\frac1{M+1}$ (H. L. Montgomery, *Ten Lectures on the Interface between Analytic Number Theory and Harmonic Analysis*, AMS 1994, chapter 1).

**Weights.** $\widehat W(\xi)=\int W(u)e^{-2\pi iu\xi}du$ and $\sigma=\frac1{32}$. A real function $W$ is *admissible* if $\widehat W$ vanishes outside $[-\sigma,\sigma]$ and is Lipschitz, and if $W$ is entire with $|W(u+iv)|\le C_We^{2\pi\sigma|v|}(1+|v|)^2(1+|u|)^{-2}$. Put $\lVert\widehat W\rVert_{C^1}=\sup|\widehat W|+\sup|\widehat W'|$ and
$$Z(W)=\widehat W(0)+\int|\alpha|\,\widehat W(\alpha)\,e^{-isL\alpha}\,d\alpha .$$
For real even $W$ the integral is $\int|\alpha|\widehat W(\alpha)\cos(sL\alpha)\,d\alpha$, the cosine term of the section. Since $|\alpha|=1-(1-|\alpha|)_+$ on the support and $(1-|\alpha|)_+$ is the transform of $(\frac{\sin\pi u}{\pi u})^2$, Parseval gives $Z(W)=W(-s')+\int W(u)\bigl(1-(\frac{\sin\pi(u+s')}{\pi(u+s')})^2\bigr)du$ with $s'=\frac{sL}{2\pi}$. This is Montgomery's pair correlation with its diagonal.

**The tests.** $\frac{\sin(\pi u/c)}{\pi u/c}$ has the transform $c\,\mathbf 1_{[-1/2c,1/2c]}$. So $K_*(u)=(\frac{\sin(\pi u/96)}{\pi u/96})^6$ and $K_\sharp(u)=(\frac{\sin(\pi u/192)}{\pi u/192})^{12}$ have transforms supported in $[-\frac6{192},\frac6{192}]=[-\frac{12}{384},\frac{12}{384}]=[-\sigma,\sigma]$. They are splines of class $C^4$ and $C^{10}$. Put $R_*=(1-\frac{u^2}{A^2})K_*$ and $R_\sharp=(1-\frac{u^2}{A^2})K_\sharp$, and $\widetilde R=(1+\frac{u^2}{A^2})K$ for the corresponding $K$. All four are admissible. $|R|\le\widetilde R$, $|R_*(u)|\ll(1+|u|)^{-4}$ and $|R_\sharp(u)|\ll(1+|u|)^{-10}$. On $|u|<A$ we have $0<R\le1$, and $|u|<A$ means $\gamma'-\gamma\in(b-\frac{6\pi A}L,b-\frac{2\pi A}L)$.

## 1. One twisted pair sum

**Lemma 1.** Let $W$ be admissible and $q=a/c$ in lowest terms with $1\le a,c\le T^{1/128}$. Put $\mathcal S(q;W)=\sum_{\gamma\in B}q^{i\gamma}\sum_{\gamma'}W(u)$, where $\gamma'$ runs through all ordinates. Then
$$\mathcal S(1;W)=\frac{\ell L}{2\pi}Z(W)+O\bigl(\ell\lVert\widehat W\rVert_{C^1}\bigr),\qquad \mathcal S(q;W)=O\Bigl(\ell\lVert\widehat W\rVert_\infty\frac{\log^2(2ac)}{\sqrt{ac}}\Bigr)+O\bigl((\lVert\widehat W\rVert_\infty+C_W)T^{1/10}\bigr)\ (q\ne1).$$
The implied constants are absolute.

*Proof.* **The inner sum.** Fix $\gamma\in B$ and apply (E4) to $h(t)=W(\frac{(t-\gamma-s)L}{2\pi})$. Then $g(y)=\frac1Le^{-iy(\gamma+s)}\widehat W(\frac yL)$, which vanishes for $|y|>\sigma L$, so only $k\le T^{1/32}$ occur. At $t=\pm\frac i2$ the imaginary part of the argument of $W$ is $\pm\frac L{4\pi}$ and the real part has size about $TL$, so $h(\pm\frac i2)\ll C_WT^{1/64}L^2(TL)^{-2}$. In the gamma term replace $\log(1+|t|)$ by $\log\gamma$. For $|u|\le TL/8$ the error is $\ll(1+|u|/L)/T$, and further out $W$ is $\ll C_Wu^{-2}$. Together with the $O(\frac1{1+|t|})$ term this costs $O(C_WL/T)$. Hence
$$\sum_{\gamma'}W(u)=\frac{\widehat W(0)}L\log\frac\gamma{2\pi}-\frac1L\sum_k\frac{\Lambda(k)}{\sqrt k}\Bigl(k^{-i\gamma}e^{-is\log k}\widehat W(\tfrac{\log k}L)+k^{i\gamma}e^{is\log k}\widehat W(-\tfrac{\log k}L)\Bigr)+O\Bigl(\frac{C_WL}T\Bigr).$$

**The outer sums.** For a positive rational $y$ put $G(y)=\sum_{\gamma\in B}y^{i\gamma}$. By (E2), $G(1)=\frac\ell{2\pi}(L-\log\pi)+O(L)$. For $y\ne1$ let $x=\max(y,1/y)=m/v$ in lowest terms. By (E1) $G(y)$ is $G(x)$ or its complex conjugate, and $x^{i\gamma}=x^{-1/2}x^\rho$. Apply (E3) at $X=2T$ and $X=2T-\ell$. If $v\ge2$, the distance from $x$ to every integer is at least $\frac1v$, so $\frac x{\langle x\rangle}\le xv$, and $\frac1{\log x}\le2v$. All $y$ below have numerator and denominator at most $T^{5/128}$. So
$$G(y)=-\frac\ell{2\pi}\frac{\Lambda(x)}{\sqrt x}+O(T^{1/12}).$$
The factor $\log\frac\gamma{2\pi}$ is removed by partial summation: with $G_t(y)=\sum_{2T-\ell<\gamma\le t}y^{i\gamma}$,
$$\sum_{\gamma\in B}y^{i\gamma}\log\frac\gamma{2\pi}=G(y)\log\frac{2T}{2\pi}-\int_{2T-\ell}^{2T}G_t(y)\,\frac{dt}t .$$
The formula for $G$ holds for $G_t$ with $t-(2T-\ell)\le\ell$ in place of $\ell$. So the integral is $\ll\frac\ell T\bigl(\ell\frac{\Lambda(x)}{\sqrt x}+T^{1/12}\bigr)$ for $y\ne1$ and $\ll\frac\ell T\,\ell L$ for $y=1$. For $y\ne1$ a bound by absolute values would lose the factor $\frac{\Lambda(x)}{\sqrt x}$, which Lemma 2 needs when it sums over many modes.

**The case $q=1$.** The first term gives $\frac{\widehat W(0)}L\bigl((L-\log\pi)G(1)+O(\frac{\ell^2L}T)\bigr)=\frac{\ell L}{2\pi}\widehat W(0)+O(\ell|\widehat W(0)|)$. In the second term $G(k)$ and $G(1/k)$ equal $-\frac\ell{2\pi}\frac{\Lambda(k)}{\sqrt k}+O(T^{1/12})$, so it is $\frac\ell{2\pi L}\sum_k\frac{\Lambda(k)^2}k\Phi(\log k)+O(\lVert\widehat W\rVert_\infty T^{1/12+1/64})$ with $\Phi(v)=e^{-isv}\widehat W(\frac vL)+e^{isv}\widehat W(-\frac vL)$. By (E5) and partial summation,
$$\sum_k\frac{\Lambda(k)^2}k\Phi(\log k)=\int_0^\infty v\,\Phi(v)\,dv+O\Bigl(\lVert\widehat W\rVert_{C^1}\int_1^\infty\frac{\sqrt x\log^3x}{x^2}dx\Bigr),$$
because $|\Phi|+|\Phi'|\le4\lVert\widehat W\rVert_{C^1}$ for $s\le\frac12$. Substituting $v=\pm L\alpha$ gives $\int_0^\infty v\Phi(v)\,dv=L^2\int|\alpha|\widehat W(\alpha)e^{-isL\alpha}d\alpha$. Together this is the first claim.

**The case $q\ne1$.** The first term is $\frac{\widehat W(0)}L\sum_{\gamma\in B}q^{i\gamma}\log\frac\gamma{2\pi}$. It has a main part only if $q$ or $1/q$ is a prime power, which is then $ac$, and the partial summation bounds it by $O\bigl(|\widehat W(0)|(\ell\frac{\Lambda(ac)}{\sqrt{ac}}+T^{1/12})\bigr)$ in all cases. In the second term the sums $G(q/k)$ and $G(qk)$ have main parts only at resonances, where the value is $1$ or $n^{\pm1}$ for a prime power $n$. They are, for prime powers $k,n$:

- $q/k=1$: $c=1$, $k=a$. $\ qk=1$: $a=1$, $k=c$. Here $G=\frac{\ell L}{2\pi}+O(\ell)$, and the contribution is $O(\ell\lVert\widehat W\rVert_\infty\Lambda(ac)/\sqrt{ac})$.
- $q/k=n$: $c=1$, $a=kn$. $\ 1/(qk)=n$: $a=1$, $c=kn$.
- $k/q=n$, that is $ck=an$: $a\mid k$ since $\gcd(a,c)=1$. Write $k=at$, so $n=ct$. If $t=1$, then $a,c\ge2$, $k=a$ and $n=c$. If $t\ge2$, then $a$ and $t$ are powers of the prime of $k$, and $c$ and $t$ powers of the prime of $n$. These primes coincide, so $a=1$ or $c=1$. This gives $k=an$ with $c=1$, or $n=ck$ with $a=1$, in both cases with a common prime.
- $qk=n$ is the same with $a$ and $c$ exchanged: $k=c$, $n=a$ with $a,c\ge2$; $k=cn$ with $a=1$; $n=ak$ with $c=1$.

Each resonance of the last three kinds contributes $\frac\ell{2\pi L}\lVert\widehat W\rVert_\infty\frac{\Lambda(k)\Lambda(n)}{\sqrt{kn}}$. If $kn=a$ (or $c$), then $\sqrt{kn}=\sqrt{ac}$. A power $p^j$ has $j-1$ such splittings, each with weight $\log^2p$, and a product of powers of two primes has two. In the cases with a common prime, $\sum_{m\ge1}\frac{\log^2p}{\sqrt{ac}\,p^m}\le\frac{2\log^2p}{\sqrt{ac}}$. So all resonances together give $O(\frac\ell L\lVert\widehat W\rVert_\infty\frac{\log^2(2ac)}{\sqrt{ac}})$. The remainders $O(T^{1/12})$ of $G$, summed with the weights $\frac{\Lambda(k)}{L\sqrt k}$ over $k\le T^{1/32}$, give $O(\lVert\widehat W\rVert_\infty T^{1/12+1/64})$. The remainder of the inner sum gives $O(C_W\ell L^2/T)$. $\square$

## 2. Trigonometric weights on the phases

Let $M=\lfloor L/(128\log30030)\rfloor$. A mode $m\in\mathbb Z^6$ with all $|m_p|\le M$ gives $e^{im\cdot x(\gamma)}=(a_m/c_m)^{i\gamma}$ with $a_m=\prod_{m_p>0}p^{m_p}$ and $c_m=\prod_{m_p<0}p^{-m_p}$, both at most $30030^M\le T^{1/128}$. The map $m\mapsto a_m/c_m$ is injective, and
$$C_0=\sum_{m\in\mathbb Z^6}\frac{\log^2(2a_mc_m)}{\sqrt{a_mc_m}}<\infty .$$

**Lemma 2.** Let $\Phi=\sum_m\hat c_me^{im\cdot x}\ge0$ be a real trigonometric polynomial with all $|m_p|\le M$, and let $W$ be admissible. Then
$$\sum_{\gamma\in B}\Phi(x(\gamma))\sum_{\gamma'}W(u)=\frac{\ell L}{2\pi}\hat c_0Z(W)+O\bigl(\hat c_0\,\ell\lVert\widehat W\rVert_{C^1}\bigr)+O\bigl(\hat c_0(\lVert\widehat W\rVert_\infty+C_W)L^6T^{1/10}\bigr).$$

*Proof.* Expand $\Phi$ and apply Lemma 1 to each mode. Since $\Phi\ge0$, $|\hat c_m|\le\hat c_0$. The modes $m\ne0$ give at most $\hat c_0\,\ell\lVert\widehat W\rVert_\infty C_0$, and there are at most $(2M+1)^6\le L^6$ of them. $\square$

**Boxes.** For a box $Q=\prod_pI_p$ of arcs of lengths $\lambda_p$ put $\Phi^+_Q=\prod_ps^+_{I_p}$ and $\Phi^-_Q=\Phi^+_Q-\sum_p(s^+_{I_p}-s^-_{I_p})\prod_{q\ne p}s^+_{I_q}$ with the polynomials of (E6). Then $\Phi^+_Q\ge\mathbf 1_Q\ge\Phi^-_Q$. Indeed
$$\Phi^+_Q-\mathbf 1_Q=\sum_p(s^+_{I_p}-\mathbf 1_{I_p})\prod_{q<p}\mathbf 1_{I_q}\prod_{q>p}s^+_{I_q}\le\sum_p(s^+_{I_p}-s^-_{I_p})\prod_{q\ne p}s^+_{I_q},$$
since all factors are non-negative and $\mathbf 1\le s^+$, $s^-\le\mathbf 1$. The mean values are
$$\operatorname{mean}\Phi^+_Q=\prod_p\Bigl(\frac{\lambda_p}{2\pi}+\frac1{M+1}\Bigr),\qquad \mu_Q:=\operatorname{mean}(\Phi^+_Q-\Phi^-_Q)=\frac2{M+1}\sum_p\prod_{q\ne p}\Bigl(\frac{\lambda_q}{2\pi}+\frac1{M+1}\Bigr).$$
If a coordinate set is a union of two arcs, add the two majorants.

## 3. Weights of name pairs

**Theorem 1.** Let $R$ be real and admissible, $\widetilde R\ge|R|$ admissible, and $|R(u)|\ll(1+|u|)^{-k}$ with $k\ge4$. Let $0\le b\le\frac12$ and $(\alpha,\beta)$ be a pair of names with $h$ flips. Then for $T\ge T_0(K)$
$$\Omega(\alpha,\beta)=\frac{\ell L}{2\pi}\bigl(H_b(\alpha,\beta)Z(R)+O(E)\bigr),\qquad \Omega=\frac{\ell L}{2\pi}\bigl(Z(R)+O(L^{-1})\bigr),$$
with $E=L^{-1}$ in general and $E=L^{-1}(b+L^{-1})^{h-1}$ if $1\le h\le k-3$. The constants depend only on $R$, $\widetilde R$ and $A$.

*Proof.* **Pairs leaving the band.** Let $r$ be the distance of $\gamma\in B$ from the ends of $B$. By (E2) and the decay of $\widetilde R$, $\sum_{\gamma'}\widetilde R(u)\ll L$, and the $\gamma'$ with $|\gamma'-\gamma|\ge r\ge2$ contribute $O(1/r)$. Summing over $\gamma\in B$ shows that the pairs with $\gamma\in B$, $\gamma'\notin B$ have total weight $O(L^2)$. So it suffices to let $\gamma'$ run through all ordinates.

**Exact form.** For $d=\gamma'-\gamma$ we have $x(\gamma')=x(\gamma)+d\vartheta$. So $\gamma$ has the name $\alpha$ and $\gamma'$ the name $\beta$ if and only if $x(\gamma)\in Q(d)=\prod_pI_p(d)$ with $I_p(d)=I_{\alpha_p}\cap(I_{\beta_p}-d\log p)$, whose Haar measure is $H_d$. Split $\mathbf 1_{Q(d)}=\mathbf 1_{Q(b)}+(\mathbf 1_{Q(d)}-\mathbf 1_{Q(b)})$.

**The frozen box.** With $Q=Q(b)$,
$$\sum_{\gamma\in B}\sum_{\gamma'}R(u)\mathbf 1_Q(x(\gamma))=\sum\sum R(u)\Phi^+_Q(x(\gamma))-\sum\sum R(u)(\Phi^+_Q-\mathbf 1_Q)(x(\gamma)),$$
and the last sum is at most $\sum\sum\widetilde R(u)(\Phi^+_Q-\Phi^-_Q)(x(\gamma))$ in absolute value. Lemma 2 evaluates both. Since $\operatorname{mean}\Phi^+_Q=H_b+O(\mu_Q)$, the frozen box gives $\frac{\ell L}{2\pi}(H_bZ(R)+O(\mu_Q+H_b/L))$. The side lengths satisfy $\frac{\lambda_p}{2\pi}\le b$ for $p\in F$. So $\mu_Q\ll\frac1L$, and $\mu_Q\ll\frac1L(b+\frac1L)^{h-1}$ if $h\ge1$. Also $H_b\le b^h$.

**The moving boundary.** For $\delta\le\frac1{10}$ let $J_q=I_{\alpha_q}\cap(I_{\beta_q}-b\log q)^{+\delta\log q}$, the arc enlarged by $\delta\log q$ on both sides, and let $N_p$ be the set of points of $I_{\alpha_p}$ within $\delta\log p$ of an end of $I_{\beta_p}-b\log p$. $J_q$ is at most two arcs of total length at most $\min(\pi,\lambda_q+2\delta\log q)$, and $N_p$ at most two arcs of total length at most $4\delta\log p$. If $|d-b|\le\delta$, then $Q(d)$ and $Q(b)$ lie in $\prod_qJ_q$, and a point of $Q(d)\triangle Q(b)$ has some coordinate in $N_p$. So
$$Q(d)\triangle Q(b)\subset S(\delta)=\bigcup_p\Bigl(N_p\times\prod_{q\ne p}J_q\Bigr).$$
Let $\Psi_\delta$ be the sum over $p$ of the products of the majorants (E6) of these arcs. Then $\Psi_\delta\ge\mathbf 1_{S(\delta)}$, $\Psi_\delta\ge0$, and $\operatorname{mean}\Psi_\delta\ll\delta+\frac1M$, and $\ll(\delta+\frac1M)(b+\delta+\frac1M)^{h-1}$ if $h\ge1$. When $p\notin F$ the product has $h$ factors of size $b+\delta+\frac1M\le1$. For $\delta>\frac1{10}$ take $\Psi_\delta=1$.

If $u\in[j,j+1)$, then $|d-b|=\frac{2\pi}L|u-2A|\le\delta_j=\frac{2\pi}L(|j|+1+2A)$. Let $V(u)=c_V(\frac{\sin\pi\sigma(u-1/2)}{\pi\sigma(u-1/2)})^2$ with $c_V$ chosen so that $V\ge1$ on $[0,1]$. Then $V(\cdot-j)$ is admissible with $\lVert\widehat{V(\cdot-j)}\rVert_{C^1}\ll1+|j|$, $|Z(V(\cdot-j))|\ll1$ and $C_{V(\cdot-j)}\ll(1+|j|)^2$. The number $N_j$ of pairs with $\gamma\in B$, $u\in[j,j+1)$ and $x(\gamma)\in S(\delta_j)$ is at most $\sum_{\gamma\in B}\Psi_{\delta_j}(x(\gamma))\sum_{\gamma'}V(u-j)$. By Lemma 2, $N_j\ll\ell L(1+|j|/L)\operatorname{mean}\Psi_{\delta_j}\le\ell L(1+|j|)\operatorname{mean}\Psi_{\delta_j}$ for $|j|\le L^3$. Since $b+\delta_j+\frac1M\ll(b+\frac1L)(1+|j|)$,
$$\operatorname{mean}\Psi_{\delta_j}\ll\frac{1+|j|}L,\qquad\text{and}\qquad\operatorname{mean}\Psi_{\delta_j}\ll\frac{(b+L^{-1})^{h-1}}L(1+|j|)^h\ \ (h\ge1).$$
The moving boundary therefore costs at most $\sum_{|j|\le L^3}\sup_{[j,j+1)}|R|\cdot N_j$, which is $\ll\ell\sum_j(1+|j|)^{2-k}\ll\ell$, and $\ll\ell(b+L^{-1})^{h-1}\sum_j(1+|j|)^{h+1-k}$ if $h\ge1$. The last sum converges for $h\le k-3$. The pairs with $|u|>L^3$ have weight $\ll\ell L\cdot L^{-8}$, because the $\gamma'$ with $|u|>L^3$ contribute $O(L\cdot L^{-9})$ for each $\gamma$.

**The total.** Every pair has exactly one pair of names. So $\Omega=\mathcal S(1;R)+O(L^2)$, and Lemma 1 gives the second formula. The remainders $O(L^2)$ and $O(L^6T^{1/10})$ are smaller than $\ell L^{-7}$ for $T\ge T_0(K)$. $\square$

**Corollary 2.** If $Z(R)\ge c>0$, then $\omega(\alpha,\beta)=H_b(\alpha,\beta)+O(E/c)$.

*Proof.* $\omega-H_b=\bigl(O(E)-H_b\,O(L^{-1})\bigr)/\bigl(Z(R)+O(L^{-1})\bigr)$, and $H_b/L\le b^h/L=O(E)$. $\square$

## 4. The two tests of the section

**(a) $R_*$ at a fixed $b\in(0,\frac12]$.** Let $m_i=\int u^iK_*(u)\,du$. Then $\widehat{R_*}(0)=m_0-m_2/A^2$, which is positive exactly for $A^2>m_2/m_0$, that is for $A>20.602\ldots$ For $L\ge8\pi A/b$ we have $s\ge b/2$, and $\int|\alpha|\widehat{R_*}(\alpha)\cos(sL\alpha)\,d\alpha\to0$ by the Riemann–Lebesgue lemma. So $Z(R_*)\ge\frac12\widehat{R_*}(0)$ for large $T$. Theorem 1 with $k=4$ and Corollary 2 give $\omega(\alpha,\beta)=H_b(\alpha,\beta)+O(1/L)$ for every pair of names. The weight of restoration is the sum of $\omega(\alpha,\beta)$ over the pairs whose bits at $7,11,13$ differ in an odd number of places. This is the rule of the section: a right rotor cycles the three coordinate axes in the direction of the product of its three signs, and two such cycles cancel exactly when the products differ. Hence it also has the error $O(1/L)$, and its limit is $\frac12\bigl(1-\prod_{p\in\lbrace7,11,13\rbrace}(1-\frac{2b\log p}\pi)\bigr)$.

**(b) $R_\sharp$ uniformly in $0\le b\le\frac12$.** Let now $m_i=\int u^iK_\sharp(u)\,du$ and take $A^2\ge3m_2/m_0$, for example $A=51.61$. Then $\lVert R_\sharp\rVert_1\le m_0+m_2/A^2\le2(m_0-m_2/A^2)=2\widehat{R_\sharp}(0)$. Since $|\widehat{R_\sharp}|\le\lVert R_\sharp\rVert_1$ and $\int_{-\sigma}^\sigma|\alpha|\,d\alpha=\sigma^2$,
$$Z(R_\sharp)\ge\widehat{R_\sharp}(0)-\sigma^2\lVert R_\sharp\rVert_1\ge\Bigl(1-\frac2{1024}\Bigr)\widehat{R_\sharp}(0)>0$$
for all $b$ and $T$. Theorem 1 applies with $k=10$, since $h\le6\le k-3$. So, uniformly in $0\le b\le\frac12$,
$$\omega(\alpha,\beta)-H_b(\alpha,\beta)=O(L^{-1})\ (h=0),\qquad O\bigl((b+L^{-1})^{h-1}L^{-1}\bigr)\ (1\le h\le6).$$
For $b\le\frac12$ every factor $\frac{\pi-b\log p}{2\pi}$ is at least $\frac{\pi-\log13/2}{2\pi}$, so $H_b\ge c\,b^h$ with $c>0$. When $bL\to\infty$ the relative error is therefore $O(1/(bL))$.

**Counting pairs.** The weight $R_\sharp(u)$ is positive only for $|u|<A$, that is for $\gamma'-\gamma\in(b-\frac{6\pi A}L,b-\frac{2\pi A}L)$, and there it is at most $1$. The negative weights only decrease $\Omega(\alpha,\beta)$. Hence the number of ordered pairs in $B$ with these names and a height difference in this interval is at least $\Omega(\alpha,\beta)=\frac{\ell L}{2\pi}(H_bZ(R_\sharp)+O(E))\gg b^h\ell L=b^hKT/L$ once $bL$ is large.

**Remarks.** The proof works for every fixed $K>0$, so "sufficiently large" in the section is not needed. For a test of order $u^{-2}$, such as the earlier test of the section, the same binning with $N_j\ll\ell L(1+|j|/L)\operatorname{mean}\Psi_{\delta_j}$ only gives $\ell\sum_{|j|\le L}(1+|j|)^{-1}\asymp\ell\log L$, that is the relative error $O(\log L/L)$. This is why the faster decay of $R_*$ is used.

First posted as discussion comments on the book repository.
