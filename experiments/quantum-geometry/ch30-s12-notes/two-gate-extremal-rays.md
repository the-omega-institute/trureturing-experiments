# Extremal rays completed with the gates 4 and 8

Supports three paragraphs of §30.12.1 of *Geometric Intuition for Quantum Computing*: completing any prefix of $t-\lfloor t/\ln t\rfloor$ frames with the gates $4,8$ so that the whole zero-gate ray stays positive while $D(64^kh)/(C\ln\ln(64^kh))$ tends to $1-2^{-(6k+a+1)}$, with the ray minimum at $k_*=\log_{64}(t\ln t)+O(1)$ and margin between $C/(16(\ln t)^2)$ and $3C\ln\ln t+O(1)$; the near-linear covering bound $O(\ln q\ln\ln(3q))$ behind it; and the limit $1-\alpha$ when only $s=t^{\alpha+o(1)}$ frames are free.

## Setting

$C=e^\gamma$, $D(n)=\sigma(n)/n$, $R(n)=C\ln\ln n-D(n)$, $\operatorname{odd}(n)$ the odd part of $n$. An address of depth $t$ is $64^t\le h<2\cdot64^t$; each frame writes $h\gets64h+g$. The last gate is $e\in\{4,8\}$ and $a=v_2(e)$. The explicit sieve of §30.12.1 uses $z_t=\lfloor8\lfloor\log_2t\rfloor^3/27\rfloor$ and $M_t$, the odd part of $\operatorname{lcm}(1,\dots,z_t)$. By Lemma 2 of [two-gate-residues.md](two-gate-residues.md), every $h$ of depth $t\ge512$ with $v_3(h)=v_3(M_t)$ has $R(64^kh)>C/(16(\ln t)^2)$ for all $k\ge0$; this holds in particular when $M_t\mid h$ and $3M_t\nmid h$.

## 1. Near-linear covering with two gates

**Lemma 1.** Let $q>1$ be odd, $B=\lceil\log_{64}q\rceil$, $\rho=\cos(\pi/128)$, and let $m$ satisfy $64B\rho^m<\ln2$. From any start, $mB$ frames with gates in $\{4,8\}$ reach every residue modulo $q$. So $O(\ln q\,\ln\ln(3q))$ frames suffice.

*Proof.* With $g=4+4\epsilon$ and independent fair $\epsilon_i$, the Fourier coefficient of $h$ at $l\not\equiv0$ has modulus $\prod_i|\cos(\pi\,4l64^i/q)|$ (the start and the constant part change only the phase). Group the $mB$ frames into $m$ blocks of $B$ and put $F(l)=\prod_{j<B}|\cos(\pi\,4l64^j/q)|$; block $\beta$ contributes $F(64^{\beta B}l)$. By Hölder's inequality and since $l\mapsto64^{\beta B}l$ permutes the nonzero residues,
$$\sum_{l\ne0}\prod_{\beta<m}F(64^{\beta B}l)\le\prod_{\beta<m}\Bigl(\sum_{l\ne0}F(64^{\beta B}l)^m\Bigr)^{1/m}=\sum_{l\ne0}F(l)^m.$$
Let $r_j\in(-1/2,1/2]$ be the centered residue of $4l64^j/q$ and $c_j=64r_j-r_{j+1}$. Then $c_j$ is an integer, as $64r_j\equiv r_{j+1}\pmod1$, and $|c_j|\le32$. The code $(c_0,\dots,c_{B-1})$ determines $l$: $r_0=\sum_{j<B}c_j64^{-j-1}+r_B64^{-B}$ lies in a half-open interval of length $64^{-B}<1/q$, which contains at most one multiple of $1/q$, and $4$ is invertible modulo $q$. The zero code belongs only to $l=0$. If $c_j\ne0$ then $64|r_j|\ge1-|r_{j+1}|\ge1/2$, so $|\cos(\pi r_j)|\le\rho$. Counting codes by their nonzero entries, each with $64$ choices,
$$\sum_{l\ne0}F(l)^m\le\sum_{k=1}^B\binom Bk64^k\rho^{mk}=(1+64\rho^m)^B-1\le e^{64B\rho^m}-1<1.$$
By Fourier inversion every residue has probability more than $0$. Since $-\ln\rho$ is a positive constant, $m=O(\ln(3B))$ works. $\square$

The earlier bound $O((\ln q)^2)$ of [two-gate-residues.md](two-gate-residues.md) is not enough below: the moduli have $\ln q\asymp x$ with $x$ close to $t$.

## 2. Completions that approach the threshold

**Theorem 2.** For all large $t$ and every prefix $P$ of $t-\lfloor t/\ln t\rfloor$ frames there is an address $h$ that starts with $P$, uses only the gates $4,8$ afterwards and ends with $e$, such that, uniformly in $P$:

1. $M_t\mid h$, $3M_t\nmid h$, and $R(64^kh)>C/(16(\ln t)^2)$ for every $k\ge0$;
2. for each fixed $k$, $D(64^kh)/(C\ln\ln(64^kh))\to1-2^{-(6k+a+1)}$, and no address ending with $e$ has a larger limit superior;
3. $\min_kR(64^kh)\le3C\ln\ln t+O(1)$, and every minimizing $k$ is $\log_{64}(t\ln t)+O(1)$.

*Construction.* Let $x=\lfloor t/(\ln t)^3\rfloor$, $b=\lfloor\log_3z_t\rfloor=v_3(M_t)$, and $N$ the odd part of $\operatorname{lcm}(1,\dots,x)$ with the power of $3$ replaced by $3^b$. Fill the frames after $P$ with gate $4$, then use Lemma 1 for the modulus $3N$ to reach $h'\equiv64^{-1}(N-e)\pmod{3N}$, and append $e$. Then $h=64h'+e\equiv N\pmod{3N}$, so $N\mid h$ and $v_3(h)=b$. Since $\ln(3N)=O(x)$, Lemma 1 uses $O(x\ln x)=o(t/\ln t)$ frames. For large $t$, $x\ge z_t$, so $M_t\mid N\mid h$ and $3M_t\nmid h$. Item 1 follows from the Lemma 2 quoted in the setting.

*Item 2.* Write $h=2^au$ with $u$ odd; then $D(64^kh)=(2-2^{-a-6k})D(u)$. Mertens' theorem gives $\prod_{3\le p\le x}(1-1/p)^{-1}=\frac C2\ln x\,(1+O(1/\ln x))$. The truncation to prime powers $p^{a_p}\le x<p^{a_p+1}$ loses a relative $O(x^{-1/2})$: for $p\le\sqrt x$ each factor $1-p^{-a_p-1}$ exceeds $1-1/x$, and for $p>\sqrt x$ the factors $1-p^{-2}$ multiply to $1-O(x^{-1/2})$; cutting $3$ to $3^b$ loses at most $1/z_t$. So $D(u)\ge D(N)=\frac C2\ln x+O(1)=\frac C2\ln t\,(1-o(1))$. For the upper bound, Gronwall's theorem $\limsup D(n)/\ln\ln n=C$ applied to $2^ju$ gives $D(u)\le(1+o(1))C\ln\ln u/(2-2^{-j})$ for each fixed $j$, hence $D(u)\le(\frac12+o(1))C\ln\ln u$, for every odd $u$. As $\ln\ln(64^kh)=\ln t+O(1)$ for fixed $k$, the ratio tends to $(2-2^{-a-6k})/2=1-2^{-(6k+a+1)}$, and the same Gronwall bound shows that no address ending with $e$ does better.

*Item 3.* At $k=\lceil\ln\ln t\rceil$, $\ln\ln(64^kh)=\ln t+\ln\ln64+o(1)$, $2^{-a-6k}D(u)=O((\ln t)^{1-\ln64})=o(1)$ and $\ln x=\ln t-3\ln\ln t+o(1)$, so $R(64^kh)\le C\ln t-C\ln x+O(1)=3C\ln\ln t+O(1)$. For the location put $T=\log_{64}h=t+O(1)$. From $k$ to $k+1$ the divisor ratio grows by $\frac{63}{64}2^{-a}64^{-k}D(u)$ and the ruler $C\ln\ln$ by $C\ln(1+1/(T+k))$. The first shrinks by the factor $64$ per step and the second by a factor less than $2$, so the margin decreases while the first is larger and increases afterwards. With $D(u)\asymp\ln t$, the two are equal at $64^k\asymp t\ln t$, so every minimizer is $\log_{64}(t\ln t)+O(1)$. $\square$

## 3. Short free suffixes

Fix $0<\alpha<1$ and $s=t^{\alpha+o(1)}$. For a prefix $H$ of $t-s$ frames (all $64$ gates allowed) let $\mathcal A_t(H)$ be the addresses that complete $H$ with gates $4,8$, end with $e$, and satisfy $M_t\mid h$, $3M_t\nmid h$, and put
$$V_t(H)=\min_{h\in\mathcal A_t(H)}\min_{k\ge0}\frac{R(64^kh)}{C\ln t}.$$

**Theorem 3.** For large $t$ every $\mathcal A_t(H)$ is nonempty and all its rays are strictly positive, and $\max_HV_t(H)\to1-\alpha$. For an independent uniform stream of the $64$ gates with prefixes $H_t$, almost surely $V_t(H_t)\to1-\alpha$.

*Upper bound, uniform in $H$.* Repeat the construction of Theorem 2 with $x=\lfloor s/(\ln s)^2\rfloor$; Lemma 1 needs $O(x\ln x)=o(s)$ frames, and $x\ge z_t$ for large $t$. Then $2D(u)\ge C\ln x+O(1)=(\alpha-o(1))C\ln t$, and at $k=\lceil\ln\ln t\rceil$ we get $R(64^kh)\le C\ln t-(\alpha-o(1))C\ln t$. So $V_t(H)\le1-\alpha+o(1)$, and $\mathcal A_t(H)\ne\varnothing$. Positivity is item 1 of Theorem 2.

*Lower bound, almost surely.* Let $f(n)=D(\operatorname{odd}(n))$ and $X=2\cdot64^t$. For an integer $r\ge1$, $f^r=\sum_{d\mid n}g_r(d)$ with $g_r$ multiplicative, $g_r(2^i)=0$ for $i\ge1$ and $g_r(p^i)=D(p^i)^r-D(p^{i-1})^r\ge0$ for odd $p$. Hence
$$\frac1X\sum_{n\le X}f(n)^r\le\sum_dg_r(d)/d=\prod_{p\ge3}\sum_{i\ge0}g_r(p^i)p^{-i}.$$
By summation by parts the local factor is $(1-1/p)\sum_iD(p^i)^rp^{-i}\le(1-1/p)^{-r}$, and it is also at most $1+((1-1/p)^{-r}-1)/p$, which is $1+O(r/p^2)$ for $p>r$. So the average is at most $\prod_{3\le p\le r}(1-1/p)^{-r}\exp(O(r\sum_{p>r}p^{-2}))\le\bigl(\frac C2\ln r\,(1+o(1))\bigr)^r$ by Mertens' theorem. Fix $\alpha<\eta<\beta<1$ and $r=\lfloor t^\eta\rfloor$. By Markov's inequality the proportion of addresses of depth $t$ with $f(h)>\beta\frac C2\ln t$ is at most $2\bigl((\eta+o(1))/\beta\bigr)^r\le e^{-ct^\eta}$ for some $c>0$. Each exceptional address has one prefix, so the proportion of prefixes with some exceptional completion is at most $64^se^{-ct^\eta}$, which is summable in $t$. By the Borel–Cantelli lemma, almost surely from some depth on, all $64^s$ completions of $H_t$ have $f(h)\le\beta\frac C2\ln t$. Since $D(64^kh)\le2f(h)$ and $\ln\ln(64^kh)\ge\ln t$, $V_t(H_t)\ge1-\beta$. Letting $\beta\downarrow\alpha$ along a sequence gives $V_t(H_t)\to1-\alpha$ almost surely, and since $\max_HV_t(H)\ge V_t(H_t)$, also $\max_HV_t(H)\to1-\alpha$. $\square$

For example $s=\lfloor\sqrt t\rfloor$ gives the limit $1/2$.

## What the program checks

`two-gate-extremal-rays.py` uses only the Python standard library and runs in under a second. For thirteen odd moduli it checks that the codes $c_j$ are integers in $[-32,32]$, determine $l$, vanish only for $l=0$, and force $|r_j|\ge1/128$; it checks $\sum_{l\ne0}F(l)^m\le(1+64\rho^m)^B-1$ for four moduli and four values of $m$, and that $mB$ frames reach every residue for five moduli by bit-set enumeration ($B=4$ for $370861$). It checks the residue construction for $N\mid h$, $3N\nmid h$ with a prescribed last gate, the identity $D(64^k2^au)=(2-2^{-a-6k})D(u)$, the Mertens approximation for $x=10^3,5\cdot10^3,2\cdot10^4$, the ratio of consecutive ruler increments, and the local factors of the moment bound with exact rationals. It prints `PASS 12 checks`.
