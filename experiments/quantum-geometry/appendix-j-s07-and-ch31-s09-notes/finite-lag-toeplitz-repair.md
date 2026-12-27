# Repairing a finite Toeplitz record within a per-lag error budget

Supports §31.9.1 of *Geometric Intuition for Quantum Computing*: the paragraphs on the finite-lag noise test, on errors in the raw Li coefficients, and on the first unrepairable lag of one off-line quartet, of two quartets and of a cluster described by a polynomial $P$.

A finite record of moments $a_0,\dots,a_L$ comes from a positive measure on the unit circle only if its Toeplitz matrix is positive semidefinite (PSD). If every lag may carry an error of size at most $\eta$, the right question is whether some correction within the budget makes the matrix PSD. Section 2 gives an exact test for this. Section 3 compares two orders of centred differences of the same raw coefficients. Sections 4 and 5 add synthetic off-line zeros to a PSD background and find the first lag at which no correction works. The answer is $(t^2/\delta)(2r\log t+m\log\log t)+O(t^2)$ in the worst case, where $m$ is the largest multiplicity of a root of $P$ on the unit circle.

## 1. Definitions

For $a=(a_0,\dots,a_L)\in\mathbb R^{L+1}$ let $T_L(a)$ be the $(L+1)\times(L+1)$ matrix with entries $a_{|i-j|}$. For $v\in\mathbb R^{L+1}$ put $c_k(v)=\sum_{i=0}^{L-k}v_iv_{i+k}$ and $d(v)=(c_0(v),2c_1(v),\dots,2c_L(v))$. Then $v^{\mathsf T}T_L(a)v=d(v)\cdot a$.

For a real symmetric $Y$ of size $L+1$ put $d_k(Y)=\sum_{i=0}^{L-k}Y_{i,i+k}$ and $\tilde d(Y)=(d_0(Y),2d_1(Y),\dots,2d_L(Y))$. Then $\operatorname{tr}(Y\,T_L(a))=\tilde d(Y)\cdot a$.

A *correction set* is a compact convex set $E\subset\mathbb R^{L+1}$. The record $a$ is *repairable within* $E$ if $T_L(a+u)\succeq0$ for some $u\in E$. Write $h_E(x)=\max_{u\in E}x\cdot u$ for its support function. The per-lag box is $E_\eta=\lbrace u:\lvert u_k\rvert\le\eta\rbrace$, with $h_{E_\eta}(x)=\eta\lVert x\rVert_1$.

## 2. The exact test

**Theorem 1.** The record $a$ is repairable within $E$ if and only if $d(v)\cdot a+h_E(d(v))\ge0$ for every $v\in\mathbb R^{L+1}$. For the box $E_\eta$ the condition reads
$$
v^{\mathsf T}T_L(a)v+\eta\Bigl[c_0(v)+2\sum_{k=1}^L\lvert c_k(v)\rvert\Bigr]\ge0 .
$$

*Proof.* The set $S=\lbrace T_L(a+u):u\in E\rbrace$ is compact and convex, and the PSD cone $\mathcal K$ is closed and convex. If $S$ meets $\mathcal K$ at $T_L(a+u)$, then $\operatorname{tr}(Y\,T_L(a+u))\ge0$ for every $Y\succeq0$, so $\tilde d(Y)\cdot a+h_E(\tilde d(Y))\ge0$. If $S$ misses $\mathcal K$, strict separation gives a symmetric $Y$ and a real $\gamma$ with $\operatorname{tr}(YX)<\gamma<\operatorname{tr}(YK)$ for all $X\in S$ and $K\in\mathcal K$. Because $\mathcal K$ is a cone containing $0$, $\gamma<0$ and $\operatorname{tr}(YK)\ge0$ on $\mathcal K$, so $Y\succeq0$. The maximum over the compact set $S$ is then negative: $\tilde d(Y)\cdot a+h_E(\tilde d(Y))<0$. So repairability is equivalent to the inequality for all $Y\succeq0$.

It remains to replace $Y$ by $vv^{\mathsf T}$. The inequality depends on $Y$ only through $\tilde d(Y)$. For $Y\succeq0$ the cosine polynomial $f(\theta)=d_0(Y)+2\sum_{k\ge1}d_k(Y)\cos k\theta$ equals $x(\theta)^*Y\,x(\theta)$ with $x(\theta)_j=e^{ij\theta}$, so $f\ge0$. By the Fejér–Riesz theorem for real cosine polynomials, $f(\theta)=\lvert\sum_{j=0}^Lv_je^{ij\theta}\rvert^2$ for some real $v$. Comparing coefficients gives $d_k(Y)=c_k(v)$ for all $k$. Conversely every $vv^{\mathsf T}$ is PSD. For the box, $h_{E_\eta}(d(v))=\eta(c_0(v)+2\sum_k\lvert c_k(v)\rvert)$, using $c_0(v)\ge0$. $\square$

The Fejér–Riesz theorem is classical (Fejér 1916, Riesz 1916; see Pólya and Szegő, *Problems and Theorems in Analysis II*, Part VI, Problem 40; original not checked here).

**Example.** Take $a=(1,3/4,-3/4)$. Both two-point minors $a_0^2-a_k^2$ are positive. The witness $v=(1,-1,1)$ has $c=(3,-2,1)$, so $v^{\mathsf T}T_2(a)v=-3/2$ and the bracket equals $9$. Every admissible budget satisfies $\eta\ge1/6$. The correction $u=(1/6,-1/6,1/6)$ gives $T_2(a+u)=\tfrac74(I-vv^{\mathsf T}/3)$, which is $7/4$ times an orthogonal projection. So the least budget is exactly $1/6$.

## 3. Raw coefficients and adjacent orders

Let $\lambda_1,\dots,\lambda_N$ be raw coefficients, put $\lambda_0=0$ and $\lambda_{-j}=\lambda_j$. For $r\ge1$ define
$$
(D_r\lambda)_n=-\sum_{h=-r}^{r}(-1)^h\binom{2r}{r+h}\lambda_{\lvert n+h\rvert},\qquad n\ge0,
$$
which is the formula $(-1)^{r+1}\sum_h(-1)^{r-h}\binom{2r}{r+h}\lambda_{\lvert n+h\rvert}$ of the book. Moments up to lag $L$ need $N=L+r$. The same formula at $n=-1$ gives $(D_r\lambda)_{-1}=(D_r\lambda)_1$, because the coefficients are even in $h$.

If each raw coefficient has error at most $\eta$, the moment corrections form $E=D_r(\lbrace e:\lVert e\rVert_\infty\le\eta\rbrace)$, which is compact and convex. Its support function is $h_E(x)=\eta\lVert D_r^{\mathsf T}x\rVert_1$. Theorem 1 applies unchanged: contributions of overlapping rows to one raw coordinate are added before the absolute value is taken.

**Example.** For $r=2$ and $L=1$ the two rows of $D_2$ on $(\lambda_1,\lambda_2,\lambda_3)$ are $(8,-2,0)$ and $(-7,4,-1)$. For $v=(1,1)$, $d(v)=(2,2)$ and $D_2^{\mathsf T}d(v)=(2,4,-2)$. The record $(5/8,-7/8)$ has $v^{\mathsf T}T_1v=-1/2$, so the raw radius is at least $(1/2)/8=1/16$. The raw correction $(1,1,-1)/16$ changes the moments by $(3/8,-1/8)$ and gives $(1,-1)$, which is PSD. So the radius is exactly $1/16$.

**Proposition 2.** For every raw record, $(D_{r+1}\lambda)_n=2(D_r\lambda)_n-(D_r\lambda)_{n+1}-(D_r\lambda)_{n-1}$ for $n\ge0$. Consequently
$$
T_L(D_{r+1}\lambda)=G^{\mathsf T}\,T_{L+1}(D_r\lambda)\,G,
$$
where $G$ is the $(L+2)\times(L+1)$ matrix with columns $e_j-e_{j+1}$. Both sides use $\lambda_1,\dots,\lambda_{L+r+1}$.

*Proof.* Pascal's rule applied twice gives $\binom{2r+2}{r+1+h}=\binom{2r}{r+h-1}+2\binom{2r}{r+h}+\binom{2r}{r+h+1}$. Multiply by $-(-1)^h\lambda_{\lvert n+h\rvert}$ and sum over $h$. Shifting the summation index in the two outer terms gives the first identity. The entry $(i,j)$ of $G^{\mathsf T}T_{L+1}(m)G$ is $2m_{\lvert i-j\rvert}-m_{\lvert i-j-1\rvert}-m_{\lvert i-j+1\rvert}$, and with $m=D_r\lambda$ this is $(D_{r+1}\lambda)_{\lvert i-j\rvert}$ by the first identity and evenness. $\square$

So if one raw correction makes $T_{L+1}(D_r\lambda)$ PSD, the same raw correction makes $T_L(D_{r+1}\lambda)$ PSD. When both orders use the same raw coefficients, the same admissible raw corrections and the same truncation, rejection at order $r+1$ implies rejection at order $r$.

## 4. One off-line quartet

Fix $0<\delta<1/2$ and an integer $r\ge1$. For a height $\tau>0$ let $\rho=1/2-\delta+i\tau$, $z(\rho)=1-1/\rho$ and $w(\rho)=[\rho(1-\rho)]^{-r}$. The quartet $\lbrace\rho,1-\rho,\bar\rho,1-\bar\rho\rbrace$ has moments $q_n=\sum w(\rho')z(\rho')^n$.

**Lemma 3.** $z(1-\rho)=1/z(\rho)$, $w(1-\rho)=w(\rho)$, and $q_n=2\operatorname{Re}[w(z^n+z^{-n})]$ with $w=w(\rho)$, $z=z(\rho)$. Write $z=Re^{i\phi}$. Then $R>1$ and, as $\tau\to\infty$,
$$
\log R=\frac{\delta}{\tau^2}+O(\tau^{-4}),\qquad \phi=\frac1\tau+O(\tau^{-3}),\qquad \lvert w\rvert=\tau^{-2r}\bigl(1+O(\tau^{-2})\bigr).
$$
The derivatives satisfy $(\log R)'=O(\tau^{-3})$, $\phi'=-\tau^{-2}+O(\tau^{-4})$, $\phi''=O(\tau^{-3})$ and $w'/w=O(\tau^{-1})$.

*Proof.* $z(1-\rho)=-\rho/(1-\rho)=1/z(\rho)$, and $w$ is symmetric in $\rho$ and $1-\rho$. Conjugation conjugates $z$ and $w$. With $\sigma=1/2-\delta$, $\lvert z\rvert^2=((1-\sigma)^2+\tau^2)/(\sigma^2+\tau^2)=1+2\delta/(\sigma^2+\tau^2)$ and $\tan\phi=\tau/(\tau^2+\sigma^2-\sigma)$. Also $\rho(1-\rho)=\tau^2+1/4-\delta^2+2i\delta\tau$. Expanding these closed forms gives the claims. $\square$

The record is $a_n=b_n+q_n$, where the *background* $b$ satisfies $T_L(b)\succeq0$ for every $L$ and $b_0\le M$, so $\lvert b_n\rvert\le b_0$. Let $L_*$ be the least $L$ at which $T_L(a)$ is not repairable within $E_\eta$. A principal submatrix of a PSD matrix is PSD, so the record is repairable at every $L<L_*$.

**Theorem 4.** With $\delta,r,\eta>0,M$ fixed and $t\to\infty$, $L_*=(2r/\delta)t^2\log t+O(t^2)$, uniformly in the backgrounds.

*Proof.* Lower bound. Since $\lvert q_n\rvert\le2\lvert w\rvert(R^n+R^{-n})\le4\lvert w\rvert R^L$ for $n\le L$, the correction $u=-q$ is admissible whenever $4\lvert w\rvert R^L\le\eta$, and then $T_L(a+u)=T_L(b)\succeq0$. So $L_*>\log(\eta/(4\lvert w\rvert))/\log R$, which is $(2r/\delta)t^2\log t+O(t^2)$ by Lemma 3.

Upper bound. Write $w=\lvert w\rvert e^{i\psi}$. The outer part of $q_m$ is $2\lvert w\rvert R^m\cos(m\phi+\psi)$ and the inner part has absolute value at most $2\lvert w\rvert R^{-m}$. The identity $\cos^2x+\cos^2(x+y)=1+\cos y\cos(2x+y)$ gives $\max(\lvert\cos x\rvert,\lvert\cos(x+y)\rvert)^2\ge(1-\lvert\cos y\rvert)/2$. Hence for $n\ge0$ and $k\ge1$,
$$
\max(\lvert q_n\rvert,\lvert q_{n+k}\rvert)\ge2\lvert w\rvert\Bigl(R^n\sqrt{(1-\lvert\cos k\phi\rvert)/2}-R^{-n}\Bigr).
$$
Take $k$ the nearest integer to $\pi/(2\phi)$, so $k=\pi t/2+O(1)$ and $\lvert\cos k\phi\rvert\le\sin(\phi/2)$; the square root is then at least $1/2$ for large $t$. A PSD corrected matrix has $\lvert a_m+u_m\rvert\le a_0+u_0$, and $a_0+u_0\le M+\lvert q_0\rvert+\eta$ while $\lvert a_m+u_m\rvert\ge\lvert q_m\rvert-M-\eta$. Let $n$ be the least integer with $\lvert w\rvert R^n\ge K=2M+2\eta+3$. Then one of $q_n,q_{n+k}$ has absolute value at least $K-2\lvert w\rvert>2M+2\eta+\lvert q_0\rvert$, since $\lvert q_0\rvert\le4\lvert w\rvert\to0$. So the record is not repairable at $L=n+k$, and $n+k=(2r/\delta)t^2\log t+O(t^2)$. $\square$

## 5. Clusters of quartets

Let $P(z)=\sum_{j=0}^Jc_jz^j$ be a nonzero polynomial with nonnegative integer coefficients, so $P(1)>0$. Put $c_j$ quartets at the height $t+jb$, with the same $\delta$ and $r$, and let $s_n$ be the moments of the whole cluster. The record is $a_n=b_n+s_n$ with a background as above. Let $m$ be the largest multiplicity of a root of $P$ on the unit circle, and $m=0$ if there is none. Write $z,w,R,\phi,\psi$ for the values at height $t$ and $\Delta=\phi(t+b)-\phi(t)$.

**Lemma 5.** Fix $A>0$ and $B>0$. Uniformly for $0\le b\le B$ and $0\le n\le At^2\log t$,
$$
s_n=2\operatorname{Re}\bigl[wz^n\bigl(P(e^{in\Delta})+E_n\bigr)\bigr]+O(t^{-2r}),\qquad \lvert E_n\rvert\le C\frac{\log t}{t}.
$$
Moreover $\Delta=-(b/t^2)(1+O(1/t))$.

*Proof.* The inner terms $w_jz_j^{-n}$ contribute $O(P(1)t^{-2r})$. For the outer terms, Lemma 3 gives $\lvert\log R_j-\log R\rvert=O(1/t^3)$, $\lvert\phi_j-\phi-j\Delta\rvert=O(1/t^3)$ by Taylor's theorem with $\phi''=O(t^{-3})$, and $w_j/w=1+O(1/t)$. Multiplying by $n\le At^2\log t$ shows $w_jz_j^n=wz^ne^{ijn\Delta}(1+O(\log t/t))$. Summing with weights $c_j$ gives the claim. The formula for $\Delta$ follows from $\phi'=-\tau^{-2}+O(\tau^{-4})$. $\square$

Put $L_0=\lfloor(t^2/\delta)(2r\log t+m\log\log t)\rfloor$. By Lemma 3, $\lvert w\rvert R^{L_0+yt^2}=(\log t)^me^{\delta y}(1+o(1))$ uniformly for bounded $y$, and $\lvert w\rvert R^{L_0+yt^2}\le2(\log t)^me^{\delta y}$ for all $y\le Y_0$ and large $t$.

**Theorem 6.** Fix $\delta,r,\eta>0,M,B>0$ and $P$. As $t\to\infty$,
$$
\max_{0\le b\le B}L_*(b)=\frac{t^2}{\delta}\bigl(2r\log t+m\log\log t\bigr)+O(t^2),
$$
uniformly in the backgrounds. Every $b\in[0,B]$ satisfies the upper bound. If $b\ge b_{\min}>0$ is fixed, then $L_*(b)=(2r/\delta)t^2\log t+O(t^2)$.

*Proof of the lower bound.* First let $m\ge1$, and let $e^{i\vartheta}$ be a root of multiplicity $m$, with $0<\vartheta<2\pi$ because $P(1)\ne0$. By Lemma 5, $b\mapsto L_0\Delta(b)$ is continuous, vanishes at $b=0$ and reaches $\vartheta-2\pi$ at some $b_*\sim(2\pi-\vartheta)\delta/(2r\log t)$, which lies in $[0,B]$ for large $t$. At the lag $n=L_0-xt^2$ with $x\ge0$, the phase is $n\Delta=\vartheta-2\pi-xt^2\Delta$ and $\lvert xt^2\Delta\rvert\le C_1x/\log t$. There is a constant $C_P$ with $\lvert P(e^{i\theta})\rvert\le C_P\lvert\theta-\vartheta\rvert^m$ for all real $\theta$. So
$$
\lvert s_n\rvert\le4(\log t)^me^{-\delta x}\Bigl(C_P\bigl(C_1x/\log t\bigr)^m+C\frac{\log t}{t}\Bigr)+O(t^{-2r})\le C_2x^me^{-\delta x}+o(1)
$$
uniformly in $x\ge0$. Choose $X$ with $C_2x^me^{-\delta x}\le\eta/2$ for $x\ge X$. For large $t$ every lag $n\le L_0-Xt^2$ has $\lvert s_n\rvert\le\eta$, so the correction $u=-s$ is admissible up to that lag and leaves $T(b)\succeq0$. Hence $L_*(b_*)\ge L_0-Xt^2$. If $m=0$, use $\lvert P\rvert\le P(1)$ instead; the same argument applies to every $b$.

If the zero-lag reading must stay exact, keep $u_0=0$ and $u_n=-s_n$ for $n\ge1$. The corrected record is $b+(s_0,0,0,\dots)$, which is $T(b)+s_0I$. It is PSD because $s_0=4\sum_jc_j\operatorname{Re}w_j>0$ for large $t$: by Lemma 3 the argument of $\rho(1-\rho)$ tends to $0$. This is the uniform circle measure of mass $s_0$ added to the background.

*Proof of the upper bound.* Factor $P(z)=H(z)\prod_k(z-\zeta_k)^{m_k}$ over its distinct unit-circle roots, with $\lvert H\rvert\ge h_0>0$ on the circle. Let $\sigma_P>0$ be the least circular distance between two distinct roots or between a root and $1$ ($\sigma_P=\pi$ if there is no root). Put $\kappa=\sigma_P/2$, so $\lvert P(e^{i\theta})\rvert\ge c_0>0$ when $\lvert\theta\rvert\le\kappa$. Choose $S>0$ with $4SB\le\sigma_P/3$. Let $L=L_0+Yt^2$, with $Y$ fixed below, and write $\theta_n=n\Delta$.

Case A: $L\lvert\Delta\rvert\le\kappa$. Then $\lvert P(e^{i\theta_n})\rvert\ge c_0$ for all $n\le L$. Put $n_*=L$.

Case B: $L\lvert\Delta\rvert>\kappa$. Then $t^2\lvert\Delta\rvert\ge c_3/\log t$. Compare $n_1=L$ and $n_2=L-\lfloor St^2\rfloor$. Their phases differ by $\gamma=\lfloor St^2\rfloor\lvert\Delta\rvert$, with $c_4/\log t\le\gamma\le\sigma_P/3$. Suppose both phases lie within $\gamma/2$ of some root. The two roots cannot be equal, since then the phases would be less than $\gamma$ apart. They cannot be distinct, since then they would be at most $2\gamma<\sigma_P$ apart. So one of the two lags, call it $n_*$, has phase at distance at least $\gamma/2$ from every root, and at distance at least $\sigma_P/3$ from all roots but one. Using $\lvert e^{i\theta}-\zeta\rvert\ge(2/\pi)\operatorname{dist}(\theta,\arg\zeta)$,
$$
\lvert P(e^{i\theta_{n_*}})\rvert\ge h_0\Bigl(\frac{2\sigma_P}{3\pi}\Bigr)^{\sum_km_k}\Bigl(\frac\gamma\pi\Bigr)^m\ge\frac{c_5}{(\log t)^m}.
$$

In both cases look at the window $W=[n_*-\lceil3\pi t\rceil,n_*]$. Over $W$ the phase $\theta_n$ moves by $O(B/t)$, so with $F_n=P(e^{i\theta_n})+E_n$ Lemma 5 gives $\lvert F_n-F_{n_*}\rvert=O(\log t/t)=o(\lvert F_{n_*}\rvert)$. Thus $\lvert F_n\rvert\ge\lvert F_{n_*}\rvert/2$ and $\arg F_n$ varies by $o(1)$ on $W$. The angle $n\phi+\psi+\arg F_n$ advances by $\phi=1/t+O(t^{-3})$ per lag, so it sweeps more than a full turn on $W$ in steps of size $o(1)$. Some $n\in W$ therefore has $\cos(n\phi+\psi+\arg F_n)\ge1/2$, and
$$
\lvert s_n\rvert\ge\tfrac12\lvert w\rvert R^n\lvert F_{n_*}\rvert-O(t^{-2r})\ge\frac{\min(c_0,c_5)}{8}\,e^{\delta(Y-S-1)}
$$
for large $t$, because $n\ge L_0+(Y-S-1)t^2$. Choose $Y$ so that the right side exceeds $2M+2\eta+1$. As in Theorem 4 the $2\times2$ minor at lags $0,n$ then rejects every correction, since $s_0\to0$. So $L_*(b)\le L_0+Yt^2$ for every $b\in[0,B]$.

If $b\ge b_{\min}$, then $\gamma\ge c_6>0$, so Case B gives $\lvert P(e^{i\theta_{n_*}})\rvert\ge c_7$ and the same argument works with $L_0$ replaced by $\lfloor(2r/\delta)t^2\log t\rfloor$. The lower bound with $\lvert P\rvert\le P(1)$ completes the claim. $\square$

**Examples.** Two quartets are $P=1+z$, with the simple root $-1$, so $m=1$. With fourth weights ($r=2$) the choice above is $b_*\sim\pi\delta/(4\log t)$. The polynomial $1+z+z^2$ has the two simple roots $e^{\pm2\pi i/3}$, so again $m=1$, while $(1+z+z^2)^2$ has $m=2$. The polynomial $1+2z$ has its root at $-1/2$, so $m=0$.

The constants depend on $P,\delta,r,\eta,M,B$ and, in the last statement, on $b_{\min}$. All clusters here are synthetic test data. For the actual zeros of $\zeta$ the book uses the frozen Riemann hypothesis to put them on the critical line.

## Program

`finite-lag-toeplitz-repair.py` checks both examples exactly, the identity of Proposition 2 on 40 random raw records, the expansions of Lemma 3 and of $\Delta$ at sample heights, the trigonometric identity of Theorem 4, and the root multiplicities in the examples. It ends with `PASS 18 checks`.

First posted as a discussion comment on the book repository.
