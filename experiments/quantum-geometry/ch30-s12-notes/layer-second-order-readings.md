# Second-order readings of a layer under the Riemann hypothesis

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the relation $(J_sh/(2Y^{3/4}))^2+\sqrt Y(C\ln Y-M_s)/C\to2\sqrt2$ between the shortest record the finite sieve accepts and the extreme score of the layer, and the logarithmic Fourier coefficients of the normalized layer reading (nonzero exactly at the ordinates of zeros, with modulus $Cm_\nu/(1/4+\nu^2)$), including the response of a finite window.

## Setting

Let $h=\ln64$, $Y=sh$, $C=e^\gamma$, $D(n)=\sigma(n)/n$. For an address $q$ of depth $s$ put $X(q)=2D(\operatorname{odd}q)$, let $M_s=\max_qX(q)$ and $A_s=\sqrt Y(C\ln Y-M_s)$. Every odd $m<2\cdot64^s$ is the odd part of exactly one address of depth $s$.

Assume the Riemann hypothesis; the book uses the frozen declaration `riemannHypothesis`. Zeros $\rho=1/2+i\nu$ are counted with multiplicity $m_\nu$. Following [Nicolas 2012](https://arxiv.org/abs/1202.0729), (1.3) and (1.18), put
$$\beta=\sum_\rho\frac1{\rho(1-\rho)}=2+\gamma-\ln(4\pi)=0.0461914179\ldots,\qquad W(x)=\sum_\rho\frac{x^{i\operatorname{Im}\rho}}{\rho(1-\rho)} .$$
Under RH $\rho(1-\rho)=|\rho|^2=1/4+\nu^2$, so $W(e^v)=F(v)=2\Re\sum_{\nu>0}d_\nu e^{i\nu v}$ with $d_\nu=m_\nu/(1/4+\nu^2)$ and $2\sum d_\nu=\beta$. The series converges absolutely and uniformly, so $F$ is real and uniformly continuous and $|F|\le\beta$.

**Input (Nicolas 2012, Proposition 3.1).** Let $N_k=2\cdot3\cdots p_k$ and $c(n)=(n/\varphi(n)-C\ln\ln n)\sqrt{\ln n}$. Under RH, for $10^9\le p_k\le x<p_{k+1}$, $c(N_k)=C(2+W(x))+O(1/\ln x)$.

## Lemma 1 (colossally abundant numbers)

Let $N$ be colossally abundant with parameter $\varepsilon$ and cut $x$, defined by $\ln(1+1/x)=\varepsilon\ln x$. Under RH,
$$\sqrt{\ln N}\,(C\ln\ln N-D(N))=C(2\sqrt2-2-W(x))+o(1).$$

*Proof.* The primes dividing $N$ are those up to $x$; let $N_k$ be their product. A prime has exponent at least two exactly when $\ln(1+1/(p+p^2))\ge\varepsilon\ln p$; with $\varepsilon\sim1/(x\ln x)$ this means $p\le x_2=\sqrt{2x}\,(1+O(1/\ln x))$, and exponents three or more need $p\ll x^{1/3+o(1)}$. Under RH $\theta(y)=y+O(\sqrt y\ln^2y)$, so
$$\ln N=\theta(x)+\theta(x_2)+O(x^{1/3+o(1)}),\qquad \ln\ln N=\ln\ln N_k+\sqrt{2/x}+o(1/\sqrt x).$$
Next $D(N)=\frac{N_k}{\varphi(N_k)}\prod_{p\le x}(1-p^{-e_p-1})$. A prime with exponent $e\ge2$ exceeds the cut $x_{e+1}=x^{1/(e+1)+o(1)}$ for exponent $e+1$ and contributes $p^{-e-1}$; summing over $p>x_{e+1}$ and the $O(\ln x)$ values of $e$, these primes give a factor $1-x^{-2/3+o(1)}$; primes in $(x_2,x]$ give $\exp(-\sum p^{-2})=1-(1+o(1))/(x_2\ln x_2)=1-\sqrt2/(\sqrt x\ln x)+o(1/(\sqrt x\ln x))$. With the input, $\ln\ln N_k=\ln x+o(1)$ and $\sqrt{\ln N_k}=\sqrt x(1+o(1))$,
$$D(N)=C\ln\ln N_k+\frac{C(2+W(x))}{\sqrt x}-\frac{\sqrt2\,C}{\sqrt x}+o(x^{-1/2}).$$
Subtracting from $C\ln\ln N$ and multiplying by $\sqrt{\ln N}=\sqrt x(1+o(1))$ gives the claim. $\square$

Since $\limsup W=\beta$ (Nicolas, after (3.4)), the least limit point is $C(2\sqrt2-2-\beta)=e^\gamma(2\sqrt2-4-\gamma+\ln4\pi)=1.3932\ldots$, Robin's constant for $\limsup(e^\gamma\ln\ln n-\sigma(n)/n)\cdot(-\sqrt{\ln n})$ under RH ([Nicolas, survey](https://arxiv.org/abs/1211.6944)).

## Lemma 2 (the layer reading)

Under RH, $A_s=\mu-CF(\ln Y)+o(1)=\mu-2C\Re\sum_{\nu>0}d_\nu(sh)^{i\nu}+o(1)$ with $\mu=2C(\sqrt2-1)$.

*Proof.* Let $n_s$ be the last colossally abundant number not exceeding $e^Y$, with parameter $\varepsilon$. Consecutive ones differ by a prime or a product of two primes ([Alaoglu and Erdős 1944](https://doi.org/10.1090/S0002-9947-1944-0011087-2)), so $\ln n_s=Y+O(\ln Y)$. Its odd part is below $64^s$, hence $D(n_s)\le M_s$. Conversely, for the address $q^*$ attaining $M_s$ let $m=64^kq^*$ with $k=\lceil2\log_{64}Y\rceil$; then $D(m)\ge M_s-O(\ln Y/Y^2)$, $\ln m=Y+O(\ln Y)$, and maximality of $n_s$ gives $\ln D(m)-\ln D(n_s)\le\varepsilon(\ln m-\ln n_s)=O(1/Y)$. So $M_s=D(n_s)+O(\ln Y/Y)$. Moreover $\ln\ln n_s=\ln Y+O(\ln Y/Y)$ and $\sqrt Y=\sqrt{\ln n_s}(1+O(\ln Y/Y))$, hence $A_s=\sqrt{\ln n_s}(C\ln\ln n_s-D(n_s))+o(1)$. Apply Lemma 1; the cut $x_s$ satisfies $\ln x_s=\ln Y+o(1)$, and $F$ is uniformly continuous. $\square$

## Proposition 3 (frequency coefficients)

Let $b_N(\tau)=(\ln N)^{-1}\sum_{s=3}^NA_ss^{-1}e^{-i\tau\ln s}$. Under RH, $b_N(\tau)\to b(\tau)$ for every real $\tau$, where $b(0)=\mu$, $b(\pm\nu)=-Cd_\nu h^{\pm i\nu}$ for each positive ordinate $\nu$, and $b(\tau)=0$ otherwise. So $|b(\nu)|=Cm_\nu/(1/4+\nu^2)$ at an ordinate and the limit vanishes at every other positive frequency. For fixed $\tau$ and $u$ in a compact set, uniformly,
$$b_N(\tau+u/\ln N)\to b(\tau)\int_0^1e^{-iux}\,dx .$$

*Proof.* By Lemma 2, $A_s=\mu-C\sum_{\nu>0}d_\nu(h^{i\nu}s^{i\nu}+h^{-i\nu}s^{-i\nu})+o(1)$. For a fixed real $\delta\ne0$, $\sum_{s\le N}s^{-1+i\delta}$ differs from $\int_1^Nt^{-1+i\delta}dt=(N^{i\delta}-1)/(i\delta)$ by a bounded amount, because the derivative of $t^{-1+i\delta}$ has integrable modulus; for $\delta=0$ the sum is $\ln N+O(1)$. Hence $(\ln N)^{-1}\sum_{s\le N}s^{-1}s^{i\delta}\to[\delta=0]$. Apply this to finitely many terms; the remaining terms are bounded by $C\sum_{\nu>V}2d_\nu$ times $(\ln N)^{-1}\sum s^{-1}=O(1)$, which tends to zero as $V\to\infty$, and the $o(1)$ term contributes $o(1)$ in the same way. Different ordinates give a linear combination of distinct frequencies, so no independence of the ordinates is needed.

For the shifted frequency, the resonant term gives $(\ln N)^{-1}\sum_ss^{-1}e^{-iu\ln s/\ln N}$, a Riemann sum for $\int_0^1e^{-iux}dx$ in $x=\ln s/\ln N$; the non-resonant terms keep a frequency difference bounded away from zero and vanish as before. $\square$

So inside a window of $N$ depths a frequency is resolved only to within $O(1/\ln N)$: at offset $u/\ln N$ from a resonance the coefficient is multiplied by $\int_0^1e^{-iux}dx$, whose modulus is $|2\sin(u/2)/u|$.

By Lemma 3 of [Expected scores of ordered readings](ordered-reading-expectation.md), when $\lambda_s/s^{3/2}\to\infty$ the normalized reading $V_s=\sqrt Y\,L_s(\rho,\lambda_s)$ equals $A_s+o(1)$ uniformly in the input state, so Proposition 3 holds with $V_s$ in place of $A_s$.

## Proposition 4 (shortest accepted record)

Let $H_0=1,H_1=3,H_2=15,\ldots$ be the products of consecutive odd primes, $n$ the last $H_i\le64^s$, $E(m)=2\prod_{p\mid m,\,p>2}p/(p-1)$ and $U(z)=E(\max\{H_i\le z\})$. For a missing window of $w$ frames let $Z=64^w-1$, $G=\lfloor\sqrt{nZ}\rfloor$, $T=(2\cdot64^s-1)n$ and
$$B_{s,w}=\max_{H_i\le\min(G,n)}\frac{E(H_i)\,U(\lfloor T/H_i\rfloor)}{E(n)} .$$
The sieve accepts when $B_{s,w}<a_s$, a rational lower bound for $C\ln Y$ with error $O(s^{-2})$. Let $J_s=s-w$ for the largest accepted $w$. Under RH,
$$\Big(\frac{J_sh}{2Y^{3/4}}\Big)^2+\frac{A_s}{C}\longrightarrow2\sqrt2 .$$

*Proof.* (i) *The maximum is the edge term.* If $H_{i+1}\le\min(G,n)$ is admissible, then $T/H_i\ge n^2/H_i\ge H_{i+1}$, so the index $\ell$ of $U(\lfloor T/H_i\rfloor)$ is at least $i+1$. Replacing $i$ by $i+1$ multiplies $E(H_i)$ by $p_{i+1}/(p_{i+1}-1)$ and divides the bound $T/H_i$ by $p_{i+1}\le p_\ell$, which loses at most the prime $p_\ell$, a factor $(p_\ell-1)/p_\ell$. Since $p\mapsto p/(p-1)$ decreases, the product does not decrease. So $B$ is the term with the largest admissible $H_i$, and it is nondecreasing in $w$.

(ii) *Expansion.* Write $J=s-w$ and $\Delta=Jh/2$, with $Jh/Y^{3/4}$ in a fixed compact subset of $(0,\infty)$. Then $\ln(2H_i)$, $\ln(2H_\ell)$, $\ln(2n)$ equal $Y-\Delta$, $Y+\Delta$, $Y$ up to $O(\ln Y)$, and $E(H)=N/\varphi(N)$ for the primorial $N=2H$. By the input each factor is $C[\ln\ln N+(2+W(p))/\sqrt{\ln N}]+O(1/(\sqrt Y\ln Y))$, and the three values of $W$ differ from $F(\ln Y)$ by $o(1)$. With $r=\Delta/Y$,
$$\frac{\ln(Y-\Delta)\ln(Y+\Delta)}{\ln Y}=\ln Y-r^2\Big(1+\frac1{\ln Y}\Big)+O(r^4),$$
and the second-order terms enter twice with a plus sign and once with a minus sign. Hence
$$\sqrt Y\Big[\frac{B_{s,s-J}}C-\ln Y\Big]=2+F(\ln Y)-\Big(\frac{Jh}{2Y^{3/4}}\Big)^2+o(1).$$

(iii) *Threshold.* Since $2+F\ge2-\beta>0$, for $Jh/Y^{3/4}\ge2\sqrt{2+F(\ln Y)}+\delta$ the bracket is eventually below $-\delta'/\sqrt Y$ and the sieve accepts; for $\delta\le Jh/Y^{3/4}\le2\sqrt{2+F(\ln Y)}-\delta$ it is above $\delta'/\sqrt Y$ and the sieve rejects, and by monotonicity in $w$ so does every smaller $J$. Thus $J_sh/Y^{3/4}=2\sqrt{2+F(\ln Y)}+o(1)$, i.e. $(J_sh/(2Y^{3/4}))^2=2+F(\ln Y)+o(1)$. Adding $A_s/C=2\sqrt2-2-F(\ln Y)+o(1)$ from Lemma 2 cancels the oscillation. $\square$

## What the program checks

`layer-second-order-readings.py` needs python-flint 0.9.0 and runs in under a second. With exact rational arithmetic it checks that $B_{s,w}$ is attained at the edge for $3\le s\le64$, $1\le w\le s$, that $B_{64,w}$ is nondecreasing in $w$, and the depth-64 instance $B_{64,21}<9.944<9.945<2733863992457/274877906944\le C\ln(64\ln64)$ with $B_{64,22}>9.969$. It also evaluates $\beta$, $\mu$ and Robin's constant $1.3932\ldots$, and tests the second-order expansion of the three logarithms numerically.
