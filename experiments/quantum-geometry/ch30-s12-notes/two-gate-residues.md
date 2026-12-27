# Residues reached with the two gates 4 and 8

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the paragraph on choosing gate $4$ or $8$ at every frame (every residue of an odd modulus within $O((\ln q)^2)$ frames, $23$ frames for $370861$ with four residues missing at $22$, the strictly positive rays reached through $h_t\equiv M_t\pmod{3M_t}$, the dense $G_\delta$ set of probability zero, and the bound $z_t<(71/63)64^{u+s}$ for eventually periodic records).

## Setting

A record writes $h\gets64h+g$ with $g\in\{4,8\}$, starting from a prefix address $H$. Write $g=4+4\epsilon$ with $\epsilon\in\{0,1\}$. After $s$ further frames $h_s=64^sH+4\sum_{i<s}64^i+4\sum_{i<s}\epsilon_i64^i$, the indices $i$ counted from the last frame. For $x$ real, $\|x\|$ is the distance to the nearest integer.

## Proposition 1 (mixing)

Let $q>1$ be odd, $B=\lceil\log_{64}q\rceil+1$ and $\rho=\cos(\pi/65)$. If the $\epsilon_i$ are independent and fair, then for every start $H$ and residue $a$,
$$\big|\Pr(h_s\equiv a\bmod q)-1/q\big|\le(1-1/q)\rho^{\lfloor s/B\rfloor}.$$
Hence every residue is reachable from every prefix once $(q-1)\rho^{\lfloor s/B\rfloor}<1$, which holds for some $s=O((\ln q)^2)$.

*Proof.* For $1\le l<q$ the Fourier coefficient $\mathbb E\,e^{2\pi ilh_s/q}$ has modulus $\prod_{i<s}|\cos(\pi\cdot4l64^i/q)|$; the start and the constant part only change the phase. Put $y_i=4l64^i/q$. Since $q$ is odd, $q\nmid4l64^i$ and $\|y_i\|\ge1/q$. If $\|y_i\|<1/65$ and $\|y_{i+1}\|<1/65$, then $\|y_{i+1}\|=64\|y_i\|$: writing $y_i=n+\delta$ with $|\delta|<1/65$ gives $|64\delta|<64/65$, and $1-64|\delta|<1/65$ is impossible. So a block of $B$ consecutive indices with all distances below $1/65$ would end with $\|y\|\ge64^{B-1}/q\ge1$, which is absurd. Each block therefore contains a factor at most $\rho$, and Fourier inversion gives the bound. Since $-\ln\rho\asymp1$ and $B\asymp\ln q$, the required $s$ is $O((\ln q)^2)$. $\square$

## The modulus 370861

The set $S_s=\{4\sum_{i<s}\epsilon_i64^i\bmod q\}$ satisfies $S_{s+1}=S_s\cup(S_s+4\cdot64^s)$, and the residues reached from any start are a translate of $S_s$. So the number of reachable residues does not depend on the start and does not decrease in $s$. For $q=370861$ the sizes at $21,22,23$ frames are $369489$, $370857$, $370861$: twenty-three frames are necessary and sufficient. From the sentinel $1$ the four residues missing at $22$ frames are $98521$, $218938$, $320903$, $367417$.

## Strictly positive rays through the sieve

For $t\ge512$ let $z_t=\lfloor8\lfloor\log_2t\rfloor^3/27\rfloor$ and $M_t$ the odd part of $\operatorname{lcm}(1,\ldots,z_t)$, as in the divisibility sieve later in §30.12.1. If $h\equiv M_t\pmod{3M_t}$, then $M_t\mid h$ and $v_3(h)=v_3(M_t)=a$.

**Lemma 2.** If $h$ has depth $t\ge512$ and $v_3(h)=a$, then $R(64^kh)>e^\gamma/(16(\ln t)^2)$ for every $k\ge0$.

*Proof.* Let $n=64^kh$, $C=e^\gamma$, $\ell=\ln t$, $y=\ln\ln n$, $y'=\ln\ln3n$. Then $D(3n)=(1+u)D(n)$ with $u=2/(3(3^{a+1}-1))\le1/3$. As $\ln2>2/3$, $3^a\le z_t\le\ell^3$, so $u\ge2/(9\ell^3)$. Also $y\ge\ln(t\ln64)=\ell+c$ with $c=\ln\ln64>1.425$, and $\ell\ge\ln512>6.2$. Axler's bound $D(N)<C\ln\ln N\,\bigl(1+0.1209/(\ln\ln N)^3\bigr)$ for $N>5040$ ([Axler 2017, Theorem 1.1](https://doi.org/10.1017/S0004972717000624); the exceptional set, as corrected in the remark after (3.6) of [arXiv:2110.13478](https://arxiv.org/abs/2110.13478), lies in $[1,5040]$) applied to $3n$ gives
$$\frac{\ell^2R(n)}C>\frac{u y\ell^2-(y'-y)\ell^2-0.1209\,\ell^2/y'^2}{1+u}.$$
The numerator increases with $u$, and $y'-y\le(\ln3)/\ln n=(\ln3)e^{-y}$ and $y'>y$. So at $u=2/(9\ell^3)$ the numerator is at least
$$g=\frac{2y}{9\ell}-(\ln3)\ell^2e^{-y}-0.1209\,\frac{\ell^2}{y^2},$$
and $g$ increases with $y$. At $y=\ell+c$, $2y/(9\ell)=2/9+2c/(9\ell)$ and $\ell^2/y^2=(1-c/y)^2\le1-c/y$, so $g\ge2/9-0.1209+2c/(9\ell)-(\ln3)\ell^2e^{-\ell-c}$. Since $\ell^3e^{-\ell}$ decreases for $\ell>3$, $(\ln3)\ell^3e^{-\ell-c}\le(\ln3)6.2^3e^{-7.625}<2c/9$, hence $g>2/9-0.1209>0.1013$. As $1+u\le4/3$, $\ell^2R(n)/C>(3/4)\cdot0.1013>1/16$. $\square$

Since $\ln(3M_t)\asymp(\ln t)^3$, Proposition 1 reaches the residue $M_t$ modulo $3M_t$ from any prefix within $O((\ln t)^6)$ frames, so at every sufficiently large depth such strictly positive rays exist.

## Infinite two-gate streams

Let $G=\bigcap_T\bigcup_{t\ge T}\{h_t\equiv M_t\pmod{3M_t}\}$ in the space $\{4,8\}^{\mathbb N}$ with the product topology. Each event depends on finitely many frames, so each union is open. It is dense: a prefix of length $u$ can be completed to depth $t$ with the required residue as soon as $t-u$ exceeds the $O((\ln t)^6)$ frames of Proposition 1. By Baire's theorem $G$ is a dense $G_\delta$. Under fair independent choices, Proposition 1 at modulus $3M_t$ gives $\Pr(h_t\equiv M_t)\le1/(3M_t)+\rho^{\lfloor t/B_t\rfloor}$ with $B_t\asymp(\ln t)^3$, which is $\ll\exp(-c(\ln t)^3)$ and summable. By Borel–Cantelli, $\Pr(G)=0$.

## Proposition 3 (eventually periodic records)

Suppose a record consists of a prefix of $u$ frames with sentinel address $H$ followed by a word of $s\ge1$ frames with value $B$, repeated. Let $D=64^s-1$, $A=DH+B$, and for depth $t\ge u$ let $r=(t-u)\bmod s$ and $B_r$ the value of the word rotated left by $r$ frames. Then

(a) $Dh_t=64^{t-u}A-B_r$;

(b) after dividing by $g=\gcd(A,B_r)$, some odd prime $p$ divides exactly one of $A/g$, $B_r/g$;

(c) if $M_t\mid h_t$ then $z_t<p^{e+1}\le A<(71/63)64^{u+s}$, where $e=v_p(g)-v_p(D)=v_p(h_t)$ is the same for all depths of the phase $r$ and for all zero-gate descendants.

*Proof.* (a) Write $t-u=ks+r$ and the word as a first part $P_r$ of $r$ frames followed by a second part $S$, so $B=P_r64^{s-r}+S$ and $B_r=S64^r+P_r$. The digits after the prefix have value $B64^r(64^{ks}-1)/D+P_r$, and multiplying $h_t=64^{t-u}H+B64^r(64^{ks}-1)/D+P_r$ by $D$ gives $64^{t-u}A-(B64^r-DP_r)=64^{t-u}A-B_r$.

(b) Put $\xi=A/(64^uD)=H/64^u+B/(64^uD)$, the value of the infinite record, and $\alpha=B_r/D$, the value of the rotated word repeated. Every digit is $4$ or $8$, so $\xi\in[67/63,71/63]$ and $\alpha\in[4/63,8/63]$. If $A/g$ and $B_r/g$ were both powers of $2$, then $\xi/\alpha=A/(64^uB_r)$ would be a power of $2$ in $[67/8,71/4]$, hence $16$. Then $4\xi=64\alpha=d+\alpha'$ with first digit $d\in\{4,8\}$ and $\alpha'\in[4/63,8/63]$. As $4\xi<8$, $d=4$, but $4\xi-4\ge16/63>8/63$, a contradiction.

(c) By (a), $v_p(Dh_t)=v_p(g)+v_p(64^{t-u}A/g-B_r/g)=v_p(g)$ because $64$ is a unit modulo $p$ and $p$ divides exactly one of the two terms. A zero gate multiplies $h_t$ by $64$ and keeps $v_p$. If $p^{e+1}\le z_t$ then $p^{e+1}\mid M_t$, contradicting $v_p(h_t)=e$. Finally $p^{e+1}\le p^{v_p(g)+1}$ divides $A$ or $B_r$, both at most $A=64^uD\xi\le(71/63)(64^s-1)64^u$. $\square$

As $z_t\to\infty$, every eventually periodic stream eventually fails the sieve $M_t\mid h_t$, so every path of $G$ is not eventually periodic.

## What the program checks

`two-gate-residues.py` uses only the Python standard library and runs in about three seconds. It computes the reachable sets for $370861$ with integer bit sets and checks the sizes at $21$, $22$, $23$ frames and the four missing residues, compares the bookkeeping with direct enumeration for modulus $4097$ up to eight frames, and checks the block lemma of Proposition 1 for five moduli. For all $7998$ combinations of prefixes ($u\le4$), words ($s\le5$) and phases it checks the identity (a) and the bound $A<(71/63)64^{u+s}$; for $u,s\le3$ it checks that an odd prime survives and that its valuation is the same at four depths of each phase.
