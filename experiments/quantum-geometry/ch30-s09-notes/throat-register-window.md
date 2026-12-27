# Sixty-three letters that agree, and the next one that separates

This note supports the paragraphs "Same window, separated one lap later (MODEL)" in Section 30.9.3 of *Geometric Intuition for Quantum Computing*.

## 1. Setting

Put $\lambda=4-\sqrt{15}$, so $\lambda+\lambda^{-1}=8$. The fixed word of $S\mapsto S^7M$, $M\mapsto S^6M$ starting with $S$ has at depth $d\ge0$ the letter $M$ if $\lfloor(d+1)\lambda\rfloor-\lfloor d\lambda\rfloor=1$ and $S$ otherwise.

*Proof.* The floor word starts with $S$. Its $m$-th $M$ stands at the depth $\lceil m/\lambda\rceil-1$. The image of its first $m$ letters has the length $8m-\lfloor m\lambda\rfloor=\lceil m(8-\lambda)\rceil=\lceil m/\lambda\rceil$. Each image block ends with its only $M$. So the $m$-th $M$ of the image also stands at depth $\lceil m/\lambda\rceil-1$. The floor word is fixed by the substitution, and the fixed word starting with $S$ is unique. $\square$

Let $x=\gamma\log3/(2\pi)$, $\{x\}\in[\frac12,1)$, $r=\lfloor x\rfloor+1$ with 2-adic valuation $\nu_2(r)\in\{9,10,11\}$. The one-turn route starts at the depth $d_1=r-1$, the two-turn route at $d_2=2r-1$. The record of a slot consists of the depth modulo 512, the sign $(-1)^d$, and the 63 letters and colours at the depths $d,\dots,d+62$. The colour at depth $k$ is $\nu_2(3k-1)\bmod2$.

## 2. Equal parts of the records

As $512$ divides $r$, both depths are $511$ modulo 512, and both signs are $-1$. For the colours, $3(d_i+j)-1=3ir+3j-4$. For $0\le j\le63$ the number $3j-4$ lies in $[-4,185]$ and is not zero, so it is not a multiple of 512. Hence both valuations equal $\nu_2(3j-4)$, and all colours at the offsets 0 to 63 agree.

So the two records differ only if the letter windows differ. If the letter windows agree, exchanging the two slots does not change the record.

## 3. The phases that separate at the next letter

Let $\theta=\{r\lambda\}$. The letter at the offset $j$ is

$$
\lfloor\theta+j\lambda\rfloor-\lfloor\theta+(j-1)\lambda\rfloor
$$

for the first route, and the same expression with $\{2\theta\}$ in place of $\theta$ for the second.

**Claim.** The letters at the offsets 0 to 62 agree and those at the offset 63 differ exactly for $\theta\in[1-\delta,1-\frac\delta2)$ with $\delta=63\lambda-8=244-63\sqrt{15}$.

*Proof.* As functions of $\theta\in[0,1)$, all 128 letters are constant between consecutive points of the set of $\theta$ with $\theta\equiv-j\lambda$ or $2\theta\equiv-j\lambda$ modulo 1, $-1\le j\le63$. The cells are closed on the left and open on the right. All points have the form $p+q\lambda$ with rational $p,q$, and the sign of such a number is decided by comparing integers. The program evaluates both windows at the left end of all 163 cells. The cells with the stated property are consecutive and fill the stated interval. $\square$

**Example.** $r=487936=2^9\cdot953$. The depths are $487935$ and $975871$. Both windows contain $M$ exactly at the offsets $1,8,16,24,32,40,48,56$. The letters at the offset 63 are $M$ for the first route and $S$ for the second. After both windows move on by one, the last letters tell the two slot assignments apart. This is a symbolic address. Whether an ordinate has its $x$ in $[487935.5,487936)$ is not checked here.

## 4. Sampling from the zeros

By the classical Riemann hypothesis (frozen as `D5/S3/Zeros/GRH.riemannHypothesis`), $X^{i\gamma}=X^\rho/\sqrt X$ for every fixed $X>1$. Draw an ordinate uniformly, with multiplicity, from $(T,2T]$. Consider the point $(x/4096,\lambda x)$ on the torus. A character $(h,k)\ne0$ takes the value $e^{iu\gamma}$ with $u=(\frac h{4096}+k\lambda)\log3\ne0$, since $\lambda$ is irrational. The frozen estimate `D5/S3/Weil/ZetaExplicit/LandauUniformCutoff.actual_cutoff_landau_envelope`, taken at $2T$ and $T$, bounds the sum of these values by $O_{h,k}(T)$. For $u<0$ take the complex conjugate. The number of ordinates is asymptotic to $T\log T/(2\pi)$. By Weyl's criterion the points become equidistributed.

Put $v=x\bmod4096$. The condition on $r$ means $r\equiv r_0\pmod{4096}$ with $r_0\in\{512,1024,\dots,3584\}$. Together with $\{x\}\ge\frac12$ it means $v\in[r_0-\frac12,r_0)$ for one of these seven values. The limiting probability of this event is $\frac{7/2}{4096}=\frac7{8192}$. On it, $r=x+(r_0-v)$, so $\theta$ is the second coordinate plus $\lambda(r_0-v)$ modulo 1. For fixed $v$ it is uniform. The boundaries of all events have measure zero. Hence, conditional on the event, the limiting fraction of zeros whose records agree at first and separate after one common lap is the length $\frac\delta2$ of the interval in section 3.

## 5. Checks

`python3 experiments/quantum-geometry/ch30-s09-notes/throat-register-window.py` uses exact arithmetic in $\mathbb Q(\sqrt{15})$. It also expands the substitution to 30744 letters and compares them with the floor formula.

First posted as a discussion comment on the book repository.
