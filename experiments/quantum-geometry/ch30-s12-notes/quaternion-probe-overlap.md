# One integer quaternion probe for gates 1 and 63

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the paragraph on how large a single integer quaternion probe must be to tell the known gates $1$ and $63$ apart. It states $\mu(T)\sim1/(2T)$, the example $x=(3,0,4,-4)$ with overlap $1/82$ at $T=41$, the least error $\sim1/(16T^2)$ for a forced answer and the least inconclusive rate $\sim1/(2T)$ for unambiguous identification.

## Setting

The gates of §39.11 are the bilateral products $U_d:x\mapsto p_lx\bar p_r/4$ on quaternions $x\in\mathbb R^4$, with $p=(1,\pm1,\pm1,\pm1)$ and $d=8l+r$, in the order of `../replay/robin-hurwitz-products.py`. Each $U_d$ is orthogonal. One of the two gates $1$ and $63$, equally likely, acts once on a probe $x/\|x\|$ with $0\neq x\in\mathbb Z^4$, and a final measurement names the gate. The budget is $\|x\|^2\le T$. Put

$$
S=U_1^\top U_{63}+U_{63}^\top U_1,\qquad Q(x)=x^\top Sx,\qquad B(x,y)=x^\top Sy .
$$

The program checks that $S$ has rows $(1,1,0,-1),(1,-1,1,0),(0,1,1,1),(-1,0,1,-1)$. The two outputs have inner product $\langle U_1x,U_{63}x\rangle/\|x\|^2=Q(x)/(2\|x\|^2)$. Let $\mu(T)$ be the least absolute value of this overlap over $0<\|x\|^2\le T$.

## Theorem

$T\mu(T)\to1/2$. With equal priors, the least error of a measurement that must name a gate is $\sim1/(16T^2)$, and the least inconclusive rate of a measurement that never names the wrong gate is $\sim1/(2T)$. At $T=41$, $\mu(41)=1/82$, attained by $x=(3,0,4,-4)$.

### Lower bound

A nonzero integer vector is $x=cx'$ with $c\in\mathbb Z\setminus\{0\}$ and $x'$ primitive, so $x'$ has an odd coordinate and $Q(x)=c^2Q(x')$. The program checks that $Q$ is nonzero modulo $8$ on all $3840$ residue vectors modulo $8$ with an odd coordinate. Hence $Q(x')\neq0$, so $|Q(x)|\ge1$ and the overlap is at least $1/(2\|x\|^2)\ge1/(2T)$. Thus $\mu(T)\ge1/(2T)$. For $x=(3,0,4,-4)$, $\|x\|^2=41$ and $|Q(x)|=1$, so $\mu(41)=1/82$.

### Integer vectors with $Q=1$ and prescribed size

Let $e=(1,0,0,0)$, $w_2=(1,0,1,-1)$ and $w_4=(1,1,1,-2)$. Then $Q(e)=Q(w_2)=Q(w_4)=1$ and $B(e,w_s)=s$. For $Q(w)=1$ the map $R_w=I-2ww^\top S$, that is $R_wx=x-2B(w,x)w$, is an integer involution with $R_w^\top SR_w=S$. Put $M_s=R_{w_s}R_e$. It preserves $Q$, so every $M_2^nM_4^me$ is an integer vector with $Q=1$.

*Spectrum.* On the plane spanned by $e$ and $w=w_s$, $M_se=-e+2sw$ and $M_sw=-2se+(4s^2-1)w$. This $2\times2$ block has trace $4s^2-2$ and determinant $1$, so its eigenvalues are $\lambda_s^{\pm1}$ with $\lambda_s=k_s^2$, $k_s=s+\sqrt{s^2-1}$. The eigenvectors are $u_s^+=w-e/k_s$ and $u_s^-=w-k_se$, and $e=(u_s^+-u_s^-)/(k_s-k_s^{-1})$. The Gram matrix of $B$ on the plane has determinant $1-s^2\neq0$, so $\mathbb R^4$ is the plane plus its $B$-orthogonal complement, and both reflections fix the complement. So $M_s$ has eigenvalues $\lambda_s,\lambda_s^{-1},1,1$.

Since $M_s$ preserves $B$, two eigenvectors with eigenvalues $\alpha,\beta$ satisfy $B(x,y)=\alpha\beta B(x,y)$, so $B(x,y)=0$ unless $\alpha\beta=1$. Hence the projection onto $u_2^+$ along the other eigenspaces is $Pv=B(v,u_2^-)\,u_2^+/B(u_2^+,u_2^-)$, with $B(u_2^+,u_2^-)=-6$. For $Pv\neq0$,

$$
\|M_2^nv\|^2=\lambda_2^{2n}\|Pv\|^2\,(1+o(1))\qquad(n\to\infty).
$$

*The phases are dense.* Let $a_m=\|PM_4^me\|^2$. Since $B(u_4^+,u_2^-)=2-4k_2+(k_2-2)/k_4<0$ and $e$ has a nonzero $u_4^+$ component, $a_m=c\,\lambda_4^{2m}(1+o(1))$ with $c>0$. The ratio $\ln\lambda_4/\ln\lambda_2$ is irrational. Indeed, if $\lambda_4^p=\lambda_2^q$ with positive integers $p,q$, the common value lies in $\mathbb Q(\sqrt{15})\cap\mathbb Q(\sqrt3)=\mathbb Q$. But the conjugate of $\lambda_2^q=(7+4\sqrt3)^q$ is $\lambda_2^{-q}$, and a rational number equals its conjugate, so $\lambda_2^{2q}=1$, which is impossible. By Kronecker's theorem the numbers $\ln a_m$ are dense modulo $L=2\ln\lambda_2$.

*Choice of $x$.* Fix $0<\varepsilon<L$. Choose finitely many $m$ such that every arc of length $\varepsilon$ of the circle $\mathbb R/L\mathbb Z$ contains some $\ln a_m$. For these finitely many $m$ there is $N$ with $\bigl|\ln\|M_2^nM_4^me\|^2-(nL+\ln a_m)\bigr|<\varepsilon$ for all $n\ge N$. Given $T$, pick $m$ with $\ln a_m$ in the arc $[\ln T-2\varepsilon,\ln T-\varepsilon]$ modulo $L$, and the integer $n$ with $nL+\ln a_m$ in that interval. For large $T$, $n\ge N$, and $x=M_2^nM_4^me$ satisfies $Te^{-3\varepsilon}\le\|x\|^2\le T$ and $Q(x)=1$. So $\mu(T)\le e^{3\varepsilon}/(2T)$ for all large $T$. With the lower bound and $\varepsilon\downarrow0$, $T\mu(T)\to1/2$. $\square$

### Error rates

For two equally likely pure states with overlap $\mu$, the least error of a two-outcome measurement is $(1-\sqrt{1-\mu^2})/2$ (Helstrom) and the least inconclusive probability of an unambiguous measurement is $\mu$ (Ivanovic–Dieks–Peres). Both decrease as $\mu$ decreases, so the best probe within the budget minimizes $\mu$. With $\mu=\mu(T)\sim1/(2T)$ they are $\sim\mu^2/4\sim1/(16T^2)$ and $\sim1/(2T)$.

## Computation

The program `quaternion-probe-overlap.py` rebuilds gates $1$ and $63$, checks $S$ and the overlap formula, the residues modulo $8$, the example $(3,0,4,-4)$, the reflections, the eigenvalues of $M_2$ and $M_4$, the sign of $B(u_4^+,u_2^-)$, and that $1681$ vectors $M_2^nM_4^me$ with $n,m\le40$ have $Q=1$. The asymptotic statements rest on the proof above, not on the computation. The convergence of the chosen sizes is slow; for $T=10^{4j}$ with $j\le19$ the best vector of the orbit with $n,m<120$ has $T/\|x\|^2$ between about $1.005$ and $9.5$.

## Sources

C. W. Helstrom, *Quantum Detection and Estimation Theory* (1976), for the minimum-error bound. I. D. Ivanovic (1987), D. Dieks (1988) and A. Peres (1988) for unambiguous discrimination of two pure states. Neither was checked against the original here; both are standard.

First posted as a discussion comment on the book repository.
