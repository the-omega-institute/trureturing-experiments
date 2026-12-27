# Euler–Maclaurin at low height

This note supports the choice $N_{\mathrm{EM}}=\lceil2(\lvert t\rvert+B_\zeta)\rceil$, $K_{\mathrm{EM}}=\lceil B_\zeta\rceil$ in item 3 of the remark on the Mellin–Plancherel solver in Appendix N of *Geometric Intuition for Quantum Computing*, the low-height route of the weight precomputation.

## Result

Let $s=\tfrac12+it$ with real $t$, $B>0$, $n=\lceil2(\lvert t\rvert+B)\rceil$, $k=\lceil B\rceil$ and $q=2k+1$. In the expansion
$$
\zeta(s)=\sum_{j=1}^{n-1}j^{-s}+\frac{n^{1-s}}{s-1}+\frac{n^{-s}}2+\sum_{m=1}^{k}\frac{B_{2m}}{(2m)!}(s)_{2m-1}\,n^{1-s-2m}+R,
$$
the remainder satisfies
$$
\lvert R\rvert\le\frac{8n^{-1/2}}{2\pi-\frac12}\Bigl(\frac{\lvert t\rvert+2k+\frac12}{2\pi n}\Bigr)^{2k+1}<2^{-2k}\le2^{-B-1}.
$$
This holds for every real $t$, including $t=0$. Here $(s)_r=s(s+1)\cdots(s+r-1)$. This is DLMF (25.2.9) with the $n$th term moved into $\frac12n^{-s}$.

## Proof

*Remainder.* Write $\widetilde B_q$ for the periodic Bernoulli function. Carrying the Euler–Maclaurin formula one order further than the last Bernoulli term gives
$$
R=-\frac{(s)_q}{q!}\int_n^\infty\widetilde B_q(x)\,x^{-s-q}\,dx .
$$
For $q\ge2$ the Fourier series $\widetilde B_q(x)/q!=-\sum_{h\ne0}e^{2\pi ihx}/(2\pi ih)^q$ converges absolutely, with total mass $2\zeta(q)/(2\pi)^q<4/(2\pi)^q$, so it may be integrated term by term.

*One mode.* For $h\ne0$ the integrand is $x^{-q-1/2}e^{i\varphi(x)}$ with $\varphi(x)=2\pi hx-t\log x$. On $x\ge n\ge2\lvert t\rvert$ we have $\lvert t/x\rvert\le\frac12$, so $\varphi'=2\pi h-t/x$ has fixed sign and $\lvert\varphi'\rvert\ge2\pi\lvert h\rvert-\frac12$. The quotient $g=x^{-q-1/2}/\lvert\varphi'\rvert=x^{-q+1/2}/\lvert2\pi hx-t\rvert$ decreases to zero, since the numerator decreases and the denominator $2\pi\lvert h\rvert x-\operatorname{sign}(h)t$ increases. Writing $e^{i\varphi}=(e^{i\varphi})'/(i\varphi')$ and integrating by parts gives $\bigl\lvert\int_n^\infty x^{-q-1/2}e^{i\varphi}\bigr\rvert\le g(n)+\int_n^\infty\lvert g'\rvert=2g(n)\le2n^{-q-1/2}/(2\pi\lvert h\rvert-\frac12)$.

*Sum.* With $\lvert(s)_q\rvert\le(\lvert t\rvert+q-\frac12)^q$ and $2\pi\lvert h\rvert-\frac12\ge2\pi-\frac12$,
$$
\lvert R\rvert\le(\lvert t\rvert+q-\tfrac12)^q\cdot\frac4{(2\pi)^q}\cdot\frac{2n^{-q-1/2}}{2\pi-\frac12},
$$
which is the stated bound because $q-\frac12=2k+\frac12$.

*Numerical step.* Put $r=(\lvert t\rvert+2k+\frac12)/n$. If $0<B\le1$, then $k=1$ and $n\ge\max(1,2\lvert t\rvert)$, so $r\le3$: for $\lvert t\rvert\le\frac12$ use $n\ge1$, and otherwise $r\le\frac12+\frac54\lvert t\rvert^{-1}<3$. If $B>1$, then $k\le B+1$ and $n\ge2\lvert t\rvert+2B$, so $r\le(\lvert t\rvert+2B+\frac52)/(2\lvert t\rvert+2B)$, which decreases in $\lvert t\rvert$ and is below $\frac94$ at $t=0$. With $\pi>\frac{333}{106}$ we have $8/(2\pi-\frac12)<1.4$, $1.4(3/2\pi)^3<\frac14$ and, for $k\ge2$, $1.4(\frac94/2\pi)^{2k+1}<4^{-k}$ because $1.4(\frac94/2\pi)^3<\frac14$ and $(\frac94/2\pi)^2<\frac14$. Hence $\lvert R\rvert<2^{-2k}$. Finally $2^{-2k}\le2^{-B-1}$: for $B\le1$ because $k=1$, and for $B>1$ because $2k\ge2B\ge B+1$.

*Cost.* The bound leaves half of the error budget $2^{-B}$ for ball arithmetic. There are $O(n+k)=O(1+\lvert t\rvert+B)$ terms, and the scaled rising factorials $(s)_{2m-1}n^{-2m+1}$ update with a constant number of operations per term, with Bernoulli numbers shared by all nodes.

## What the program checks

[euler-maclaurin-remainder.py](euler-maclaurin-remainder.py) needs python-flint 0.9.0. It checks the ratio bounds and the numerical step in exact rationals. At 1100 bits it evaluates the bound for eight values of $B$ from $\frac18$ to $128$ and ten heights from $0$ to $10^{12}$ in absolute value, and checks that it lies below $2^{-B-1}$. For the 56 cases with $\lvert t\rvert\le100$ it also computes the actual remainder $\zeta(s)$ minus the expansion and checks that it lies below the bound. This is a written proof with a computer check, not a Lean verification.
