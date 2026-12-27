# The uniform constant of the panel quadrature

This note supports the constant $C_1=5.86\times10^8$ in item 2 of the remark on the Mellin–Plancherel solver for the Nyman–Beurling Gram matrix in Appendix N of *Geometric Intuition for Quantum Computing*. The setting is that of the remark: $s=\tfrac12+iz$, the weight
$$
w(z)=\frac{\zeta(s)\zeta(1-s)}{s(1-s)},
$$
which equals $\lvert\zeta(\tfrac12+it)\rvert^2/(\tfrac14+t^2)$ for real $z=t$, panels of width $H=T/M\le\min(\tfrac12,1/\log N)$, and $p$ Gauss–Legendre nodes on each panel.

## Result

For $\lvert\Im z\rvert\le\frac3{16}$ write $u=\lvert\Re z\rvert$. Then
$$
\lvert w(z)\rvert\le(28e)^2\Bigl(1+\frac2{a_0}\Bigr)\frac{1+a_0}{a_0}(1+u)^{-3/2}\log^2(2+u),\qquad a_0=\frac{55}{256},
$$
and the quadrature matrix $\widehat A_N$ satisfies $\lVert A^{(T)}_N-\widehat A_N\rVert_2\le C_1N4^{-p}$ with
$$
C_1=\frac8\pi e^{3/8}(28e)^2\Bigl(1+\frac2{a_0}\Bigr)\frac{1+a_0}{a_0}\Bigl(\frac{25}{16}\Bigr)^{3/2}\bigl(16+8c_0+2c_0^2\bigr),\qquad c_0=\log\frac{41}{16}.
$$
This number is less than $6.1835\times10^7$, so the constant $5.86\times10^8$ of the book is valid uniformly in $T$.

## Proof

*Boundary estimates.* Put $F(s)=(s-1)\zeta(s)/(s+1)$, which is holomorphic for $0\le\Re s\le1$. DLMF (25.2.8) with cutoff $n$ reads $\zeta(s)=\sum_{k\le n}k^{-s}+n^{1-s}/(s-1)-s\int_n^\infty(x-\lfloor x\rfloor)x^{-s-1}\,dx$. On $s=1+iu$ with $u\ge1$ and $n=\lceil u\rceil$ this gives $\lvert F\rvert\le H_n+1/u+\lvert s\rvert/n\le\log(2+u)+1+1+\sqrt2\le7\log(2+u)$, since $\lvert s+1\rvert\ge u$ and $6\log3>3.42$. For $0\le u<1$, take $n=1$ and multiply by $s-1$ before estimating, so that the pole cancels: $\lvert(s-1)\zeta(s)\rvert\le u+1+\lvert s\rvert u\le3.42$ and $\lvert F\rvert\le1.71<7\log2$. On $s=iu$ we have $\lvert F(iu)\rvert=\lvert\zeta(iu)\rvert=\lvert\chi(iu)\rvert\lvert\zeta(1+iu)\rvert$ with $\lvert\chi(iu)\rvert^2=u\tanh(\pi u/2)/(2\pi)$, and $\lvert\zeta(1+iu)\rvert=\lvert F(1+iu)\rvert\sqrt{4+u^2}/u$. Since $\tanh(\pi u/2)(4+u^2)/(2\pi u)\le1+u$ (use $\tanh x\le x$ for $u\le4$ and $\tanh x\le1$ for $u\ge4$), we get $\lvert F(iu)\rvert\le7(1+u)^{1/2}\log(2+u)$. Both estimates hold for negative $u$ by conjugation.

*Three lines.* Fix $t_0$ and apply the three-lines theorem to $G(s)=F(s)e^{(s-it_0)^2}$, which is bounded in the strip. At height $t_0+v$ the boundary factors grow at most by $(1+\lvert v\rvert)^{3/2}$, because $1+\lvert t_0+v\rvert\le(1+\lvert t_0\rvert)(1+\lvert v\rvert)$ and $\log(2+\lvert t_0\rvert+\lvert v\rvert)\le\log(2+\lvert t_0\rvert)+\lvert v\rvert/2\le\log(2+\lvert t_0\rvert)(1+\lvert v\rvert)$. Moreover $(1+\lvert v\rvert)^2e^{-v^2}\le(1+\lvert v\rvert)^2/(1+v^2)\le2$. Since $\lvert e^{(\sigma+iv)^2}\rvert=e^{\sigma^2-v^2}$ and $e^{\sigma^2}\ge1$, this gives
$$
\lvert F(\sigma+it)\rvert\le28e\,(1+\lvert t\rvert)^{(1-\sigma)/2}\log(2+\lvert t\rvert)\qquad(0\le\sigma\le1),
$$
with room to spare in the constant.

*Majorant of $w$.* In $\lvert\Im z\rvert\le\frac3{16}$ we have $\sigma=\Re s\in[\frac5{16},\frac{11}{16}]$, hence $\sigma(1-\sigma)\ge a_0$, and $\Re\,s(1-s)=\sigma(1-\sigma)+u^2$ gives $\lvert s(1-s)\rvert\ge a_0+u^2\ge a_0(1+u)^2/(1+a_0)$, because the difference of the last two sides times $1+a_0$ is $(u-a_0)^2$. From $\zeta(s)=F(s)(s+1)/(s-1)$ and $\zeta(1-s)=F(1-s)(2-s)/(-s)$,
$$
w(z)=F(s)F(1-s)\,\frac{(1+s)(2-s)}{s(1-s)}\cdot\frac1{s(1-s)},\qquad\frac{(1+s)(2-s)}{s(1-s)}=1+\frac2{s(1-s)} .
$$
The product of the two three-line bounds is $(28e)^2(1+u)^{1/2}\log^2(2+u)$, which gives the majorant.

*Panels.* A panel of width $H$ maps to $[-1,1]$, and the Bernstein ellipse with $\rho=2$ has semi-axes $\frac{5H}8$ and $\frac{3H}8\le\frac3{16}$. The phase $e^{iz\log(b/a)}$ has modulus at most $e^{3H\log N/8}\le e^{3/8}$. For $z$ on the ellipse and $x$ in the panel, $\lvert\Re z-x\rvert\le\frac{9H}8\le\frac9{16}$, so $1+\lvert x\rvert\le\frac{25}{16}(1+u)$ and $\log(2+u)\le\log(1+\lvert x\rvert)+c_0$. Hence the supremum $B_m$ of the integrand on the ellipse of panel $m$ is at most $K\,f(x)$ for every $x$ in that panel, where $f(x)=(1+\lvert x\rvert)^{-3/2}(\log(1+\lvert x\rvert)+c_0)^2$ and $K=e^{3/8}(28e)^2(1+2/a_0)(1+a_0)a_0^{-1}(25/16)^{3/2}$. Therefore $\sum_mHB_m\le K\int_{\mathbb R}f=2K\int_0^\infty e^{-y/2}(y+c_0)^2\,dy=2K(16+8c_0+2c_0^2)$ after $y=\log(1+x)$.

*Quadrature error.* The Chebyshev coefficients of a function bounded by $B$ on the $\rho$-ellipse satisfy $\lvert a_k\rvert\le2B\rho^{-k}$. Gauss–Legendre with $p$ nodes integrates polynomials of degree $2p-1$ exactly and has positive weights of sum $2$, so the error on $[-1,1]$ is at most $\sum_{k\ge2p}4\lvert a_k\rvert\le16B4^{-p}$ for $\rho=2$, that is $8HB_m4^{-p}$ on a panel of width $H$. With the factor $\frac1{2\pi}$ of the Mellin representation and $\lVert X\rVert_2\le N\max\lvert X_{ab}\rvert$,
$$
\lVert A^{(T)}_N-\widehat A_N\rVert_2\le\frac{4N}\pi4^{-p}\sum_mHB_m\le C_1N4^{-p}.
$$

## What the program checks

[gauss-legendre-constant.py](gauss-legendre-constant.py) needs python-flint 0.9.0. It checks the elementary identities used above in exact rationals and bounds $C_1$ with rational upper bounds for $e$, $e^{3/8}$ and $\log(41/16)$ and the lower bound $\pi>333/106$. It prints $C_1\le6.182506\times10^7$. It also evaluates both boundary estimates and the three-line bound in ball arithmetic at sample heights. This is a written proof with a computer check of the arithmetic, not a Lean verification.
