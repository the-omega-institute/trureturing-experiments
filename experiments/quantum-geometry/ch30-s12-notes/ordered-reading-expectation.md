# Expected scores of ordered readings and the sampling cost of the least margin

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the paragraphs on reading the least margin of a layer from the expectation of direction measurements. The note proves the cell bound $p_s$, the strict negative definiteness of $H_s(\lambda_s)-B$ under Robin's inequality, the depth-three example ($0.255579$, gates $1,62,62$, endpoint $17297280$), and the almost-sure limit $3Ca^2/(2\pi^2)$ for the sampled least margin.

## Setting

Let $h=\ln64$, $s\ge3$, $Y=sh$, $C=e^\gamma$, $D(n)=\sigma(n)/n$. An ordered address of depth $s$ is $q\in[64^s,2\cdot64^s)$; it corresponds to exactly one odd integer $m=\operatorname{odd}q<2\cdot64^s$, and every such odd integer occurs once. Put $X(q)=2D(\operatorname{odd}q)$ and $M_s=\max_qX(q)$. With the common tail $k_s=\lceil2\log_{64}(s+1)\rceil$ the reading of $q$ is the integer $n=64^{k_s}q$ and its margin $U_s(q)=C\ln\ln n-D(n)$.

For a direction cell $q$ let $E_q$ be its effect operator, $B=\sum_qE_q$ the effect of the positive octant, and $H_s(\lambda)=\sum_qe^{-\lambda U_s(q)}E_q$. A region with solid angle $\Omega$ and vector moment $V$ has effect $(\Omega I+V\cdot\boldsymbol\sigma)/(4\pi)$, and $|V|<\Omega$ for the octant, so $B$ is positive definite.

## Lemma 1 (common tail)

Uniformly in $q$, $0\le U_s(q)-[C\ln Y-X(q)]\ll\ln Y/Y$.

*Proof.* Write $q=2^am$ with $m$ odd. Then $n=2^{a+6k_s}m$ and $D(n)=X(q)(1-2^{-a-6k_s-1})$, so $0\le X(q)-D(n)\le X(q)/(2\cdot64^{k_s})\le X(q)/(2(s+1)^2)$. Also $X(q)\le2\prod_{p\mid m}p/(p-1)\ll\ln Y$. The logarithm satisfies $Y\le\ln n\le Y+k_sh+\ln2$, so $0\le C\ln\ln n-C\ln Y\ll\ln Y/Y$. Adding the two estimates gives the claim.

## Proposition 2 (strict sign of the expectation matrix)

If $U_s(q)>0$ for every $q$, then $H_s(\lambda)-B\preceq-(1-e^{-\lambda\min_qU_s(q)})B$ is negative definite for every $\lambda>0$. If $H_s(\lambda)\succ B$ for some $\lambda>0$, some $U_s(q)$ is negative.

*Proof.* $H_s(\lambda)-B=\sum_q(e^{-\lambda U_s(q)}-1)E_q$ with every $E_q\succeq0$. If all margins are positive, each coefficient is at most $-(1-e^{-\lambda\min U})<0$, and $\sum_qE_q=B\succ0$. If all margins are nonnegative, every coefficient is at most $0$ and $H_s\preceq B$. $\square$

For $s\ge3$ every reading exceeds $64^4>5040$. Under the classical Riemann hypothesis, frozen in the book as `riemannHypothesis`, Robin's theorem gives $U_s(q)>0$ for all $q$, so $H_s(\lambda_s)-B$ is negative definite for $\lambda_s=s\lceil\sqrt s\rceil$ and for every other positive weight.

## Lemma 3 (every cell is seen, and the normalized logarithm)

For every input state, conditioned on the octant, each depth-$s$ cell has probability at least $p_s=2^{-18s}/(256\pi^2)$. Consequently
$$p_se^{-\lambda m_s}B\preceq H_s(\lambda)\preceq e^{-\lambda m_s}B,\qquad m_s=\min_qU_s(q),$$
and $L_s(\rho,\lambda)=-\lambda^{-1}\ln[\operatorname{Tr}(\rho H_s)/\operatorname{Tr}(\rho B)]$ lies in $[m_s,m_s+\ln(1/p_s)/\lambda]$ for every state $\rho$.

*Proof.* The cells are obtained from the columns of the identity by replacing $(a,b,c)$ with $(a,a+b,a+c)$, $(a+b,b,b+c)$, $(a+c,b+c,c)$ or $(a+b,b+c,c+a)$, three times per frame. The determinant is kept or doubled, so it is at least $1$, and the largest column norm at most doubles, so it is at most $2^{3s}$. All dot products are nonnegative, and the solid-angle formula $\tan(\Omega/2)=\det/(|a||b||c|+(a\cdot b)|c|+(b\cdot c)|a|+(c\cdot a)|b|)$ gives $\tan(\Omega/2)\ge2^{-9s}/4$, hence $\Omega\ge2^{-9s}/4$ because $2\arctan t\ge t$ for $0\le t\le1$. For a pure state with Bloch vector $\mathbf s$ the raw probability of a region $A$ is $(4\pi)^{-1}\int_A(1+\mathbf s\cdot\mathbf n)\,d\Omega$. Among regions of area $\Omega$ this is least for the cap of area $\Omega=2\pi(1-\cos\alpha)$ centred at $-\mathbf s$, where it equals $(4\pi)^{-1}\cdot\pi(1-\cos\alpha)^2=\Omega^2/(16\pi^2)$. Mixed states are averages of pure ones, and conditioning on the octant can only raise the value. This gives $p_s$. For the matrix bounds keep only a minimizing cell on the left and bound every weight by $e^{-\lambda m_s}$ on the right; the bounds on $L_s$ follow by taking $\operatorname{Tr}(\rho\,\cdot)$. $\square$

If $\lambda_s/s^{3/2}\to\infty$, then $\sqrt Y\ln(1/p_s)/\lambda_s\to0$, and Lemma 1 gives $\sqrt Y\,L_s(\rho,\lambda_s)=\sqrt Y(C\ln Y-M_s)+o(1)$ uniformly in $\rho$.

## The depth-three example

At $s=3$ the tail is $k_3=1$, since $64\ge16$. The program computes $\sigma$ exactly on all $262144$ addresses and encloses the margins with 200-bit balls. The least margin is attained only at $q=270270=64^3+64^2\cdot1+64\cdot62+62$, gates $1,62,62$, whose reading is $17297280$; it lies in $(0.25557862158114,0.25557862158116)$, and every other address has margin above $0.27368$. The largest saturated odd-part score of the same layer is $2816/585$, at $405405$, a different address.

## Theorem 4 (near-extreme addresses)

For fixed $d>0$ let $K_s(d)$ be the number of addresses with $M_s-X(q)\le d/\sqrt Y$. Without any hypothesis on the zeros,
$$\ln K_s(d)\sim\pi\sqrt{\frac{2d}{3C}}\,\frac{Y^{3/4}}{\ln Y}.$$

*Tools.* An integer $N$ is colossally abundant with parameter $\varepsilon>0$ if it maximizes $D(n)n^{-\varepsilon}$; for each $\varepsilon$ such $N$ exist, the exponent of $p$ is the number of $j\ge1$ with $\ln[D(p^j)/D(p^{j-1})]\ge\varepsilon\ln p$ (up to ties), and the quotient of consecutive ones is a prime or a product of two primes ([Alaoglu and Erdős 1944](https://doi.org/10.1090/S0002-9947-1944-0011087-2)). The increments $\ln[D(p^j)/D(p^{j-1})]=\ln(1+1/(p+\cdots+p^j))$ decrease in $j$. If $x$ solves $\ln(1+1/x)=\varepsilon\ln x$, the primes up to $x$ divide $N$, those above $x$ do not, exponents are at most one above $(1+o(1))\sqrt{2x}$, and $\ln N\sim x$, $\varepsilon\sim1/(x\ln x)$ by the prime number theorem. In intervals of length $y\ge x^{7/12+\delta}$ near $x$ the number of primes is $(1+o(1))y/\ln x$ ([Huxley 1972](https://doi.org/10.1007/BF01418933)). Finally $\int_0^\infty\ln(1+e^{-u})\,du=\int_0^\infty u/(1+e^u)\,du=\pi^2/12$, and with $r(u)=1/(1+e^u)$ the entropy $-r\ln r-(1-r)\ln(1-r)$ equals $\ln(1+e^{-u})+ur(u)$, whose integral is $\pi^2/6$.

*Upper bound.* Let $n_0$ be the last colossally abundant number not exceeding $e^Y$, with parameter $\varepsilon$ and cut $x\sim Y$. For a counted $q$ put $m=64^{k}q$ with $k=\lceil2\log_{64}Y\rceil$. Distinct $q$ give distinct $m$, $\ln m=Y+O(\ln Y)$, and $D(m)\ge X(q)-O(\ln Y/Y^2)$. Since $\operatorname{odd}n_0<64^s$, some address has $X\ge D(n_0)$, so $D(n_0)\le M_s$. Hence the nonnegative defect $E(m)=[\ln D(n_0)-\varepsilon\ln n_0]-[\ln D(m)-\varepsilon\ln m]$ satisfies $E(m)\le E_{\max}=(d/C+o(1))/(\sqrt Y\ln Y)$, using $\ln n_0=Y+O(\ln Y)$ and $\varepsilon\ln Y=O(1/Y)$.

Fix $b>0$, $\beta=bY^{5/4}$ and $w=Y^2/\beta=Y^{3/4}/b$. Then $K_s(d)\le e^{\beta E_{\max}}\sum_me^{-\beta E(m)}$, the sum over all $m\ge1$. It factors as $\prod_p\sum_{e\ge0}e^{-\beta E_p(e)}$, where $E_p(e)\ge0$ is the loss at $p$ when its exponent $e_p$ in $n_0$ is replaced by $e$. Since $\beta\varepsilon\to\infty$, exponents above $\max(e_p,1)$ add a geometric series whose total over all primes is $o(1)$. Primes $p\le Y^{2/3}$ contribute at most $\ln O(Y)$ each, in total $O(Y^{2/3})$. For $p>Y^{2/3}$ only $e\in\{0,1\}$ remain and the factor is $1+e^{-\beta c_p}$ with $c_p=|\ln(1+1/p)-\varepsilon\ln p|$. For $|p-x|\le Tw$ one has $c_p=(1+o(1))|p-x|/Y^2$, so these primes give $(1+o(1))(w/\ln Y)\cdot2\int_0^T\ln(1+e^{-u})\,du$. Blocks of length $w$ farther away inside $[x/2,2x]$ hold $O(w/\ln Y)$ primes each with weights decaying geometrically in the block index; primes in $(Y^{2/3},x/2)$ have $c_p\gg1/Y$ and weight $e^{-\Omega(Y^{1/4})}$; primes above $2x$ have $c_p\gg\varepsilon\ln p$. Letting $T\to\infty$,
$$\ln K_s(d)\le\Big(\frac{bd}{C}+\frac{\pi^2}{6b}+o(1)\Big)\frac{Y^{3/4}}{\ln Y},$$
and the minimum over $b$ is $\pi\sqrt{2d/(3C)}$.

*Lower bound.* Let $v=\sqrt{Y/\ln Y}$ and $n_1$ the last colossally abundant number not exceeding $e^{Y-v}$, with parameter $\varepsilon_1$ and largest prime $P\sim Y$. For the address $q^*$ attaining $M_s$ and $m^*=64^kq^*$, maximality of $n_1$ gives $\ln D(m^*)-\ln D(n_1)\le\varepsilon_1(\ln m^*-\ln n_1)=O((v+\ln Y)/(Y\ln Y))$, hence $0\le M_s-D(n_1)\ll(v+\ln Y)/Y=o(1/\sqrt Y)$. Take $w=kY^{3/4}$ with $k>0$ fixed and $T>0$. All primes in $[P-Tw,P]$ divide $n_1$ exactly once and none in $(P,P+Tw]$ divides it. Split $[0,T]$ into finitely many narrow bins of the variable $|p-P|/w$; by Huxley's theorem each bin holds asymptotically the same number of primes on both sides. In each bin remove a chosen set of left primes and insert the same number of chosen right primes, the proportion approximating $r(u)$; choices on the two sides are independent. Each exchange raises $\ln n$ by $O_T(w/Y)$, all of them by $O_T(w^2/(Y\ln Y))=o(v)$, so every result $n'$ is below $e^Y$ and its odd part is that of a unique address $q'$ with $X(q')\ge D(n')$. Different choices give different odd parts. An exchange $p\to p'$ changes $\ln D$ by $\ln(1+1/p')-\ln(1+1/p)=-(1+o(1))(p'-p)/Y^2$; multiplied by $D(n_1)\sim C\ln Y$ and summed, the loss tends, after refining the bins and letting $T\to\infty$, to $2C(w/Y)^2\int_0^\infty ur(u)\,du=C(\pi^2/6)k^2/\sqrt Y$. So $M_s-X(q')\le d/\sqrt Y$ for large $s$ whenever $k<\sqrt{6d/C}/\pi$. By Stirling's formula the number of choices has logarithm $(1+o(1))(w/\ln Y)\cdot2\int_0^\infty[\ln(1+e^{-u})+ur(u)]\,du=(\pi^2/3)kY^{3/4}/\ln Y$. Letting $k$ rise to $\sqrt{6d/C}/\pi$ gives the matching lower bound. $\square$

## Corollary 5 (sampling with replacement)

At each depth draw $N_s\ge1$ ordered addresses independently and uniformly; draws at different depths may be dependent. If $(Y-\ln N_s)_+\ln Y/Y^{3/4}\to a\in[0,\infty)$, then almost surely
$$\sqrt Y\Big(\min_{i\le N_s}U_s(q_i)-\min_qU_s(q)\Big)\longrightarrow\frac{3Ca^2}{2\pi^2}.$$
In particular $N_s=\lfloor64^s\exp[-aY^{3/4}/\ln Y]\rfloor$ satisfies the hypothesis.

*Proof.* By Lemma 1 the left side equals $\sqrt Y(M_s-\max_iX(q_i))+O(\ln Y/\sqrt Y)$. One draw lands in the set counted by $K_s(d)$ with probability $K_s(d)e^{-Y}$. Put $d_*=3Ca^2/(2\pi^2)$, so that $\pi\sqrt{2d_*/(3C)}=a$. For $d>d_*$ Theorem 4 gives $\ln(N_sK_s(d)e^{-Y})\ge cY^{3/4}/\ln Y$ for some $c>0$, and the probability of no hit is at most $\exp(-N_sK_s(d)e^{-Y})$, which is summable in $s$. For $d<d_*$ (only when $a>0$) the probability of some hit is at most $N_sK_s(d)e^{-Y}\le\exp(-cY^{3/4}/\ln Y)$, also summable. The first Borel–Cantelli lemma needs no independence between depths. Taking countably many $d$ on both sides of $d_*$ gives the limit. $\square$

A sequence $c_s\to c$ added to a reading changes the logarithmic Fourier average $(\ln N)^{-1}\sum_{s\le N}c_ss^{-1-i\tau}$ only at $\tau=0$, because $(\ln N)^{-1}\sum_{s\le N}s^{-1-i\tau}\to0$ for $\tau\ne0$. So this sampling cost moves the zero-frequency mean by $3Ca^2/(2\pi^2)$ and leaves every positive-frequency coefficient of [Second-order readings of a layer](layer-second-order-readings.md) unchanged.

## What the program checks

`ordered-reading-expectation.py` needs python-flint 0.9.0 and runs in about two seconds. It computes the depth-three margins exactly up to 200-bit logarithms and checks the unique minimizer, its gates, its margin, the gap to the second address and the odd-part maximum $2816/585$. It also evaluates the three integrals $\pi^2/12$, $\pi^2/12$, $\pi^2/6$ numerically and checks the optimization in $b$ and the inverse relation $d_*=3Ca^2/(2\pi^2)$.
