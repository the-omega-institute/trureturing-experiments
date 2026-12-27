# Moment limits along one direction, and calibrating the gate table

Supports two passages of §30.12.1 of *Geometric Intuition for Quantum Computing*:

- **sibling channels.** "for every fixed Bloch input and almost every measured direction, if $s\ne v$, the mean of the products up to layer $T$ tends to $6\sum_{d\mid\operatorname{odd}(|s-v|)}d^{-3}$ ... gates $8,26$ give $1514/243$, gates $1,8$ give $6(1+7^{-3})$. If the $64$ channels were shuffled by one unknown permutation, the means of $W_s$ identify the zero gate and the number of trailing binary zeros of every other gate, and the product means with the zero gate determine the odd parts. This recovers all gate numbers, even if every reading has an error of absolute value at most $2^{-22}$";
- **finite certification.** "record only the names of the gates actually passed, and from frame $3$ on an independent rational reading of the margin of the actual address with error at most $1/1024$ ... the reader recomputes the actual address from the sentinel $1$ for every candidate table and excludes a table only when the rational interval of its margin is strictly incompatible with the reading; for every fixed Bloch input, almost surely only the true table remains."

Lemma numbers refer to [the lemma note](direction-ergodic-lemmas.md); Proposition A is in [the running-maximum note](running-divisor-maximum.md).

## Setting

$C=e^\gamma$, $D(n)=\sigma(n)/n$, $R(n)=C\ln\ln n-D(n)$, $H(n)=2D(\operatorname{odd}n)$, $\mu=\pi^2/4$, $A_t=C\ln(t\ln64)$. The address after $t$ frames is $q_t$, from $q_0=1$. For a bijection $\pi$ of $\{0,\dots,63\}$, $q^\pi_t=64q^\pi_{t-1}+\pi(g_t)$ is the address recomputed with the gate numbers relabelled by $\pi$; $\pi=\mathrm{id}$ gives $q_t$. Write $Z$ for a Haar-random element of $\prod_{p\text{ odd}}\mathbb Z_p$, and read $D(\operatorname{odd}(aZ+b))$ prime by prime from $v_p(aZ_p+b)$.

## 1. A moment limit theorem

**Theorem M.** Fix $\pi$, a word length $\ell\ge0$, an arithmetic word $w$ of length $\ell$ (empty if $\ell=0$), and $m$ pairs $(k_i,u_i)$ of non-negative integers with exponents $e_i\ge1$; put $e=\sum_ie_i$ and $y^{(i)}_t=64^{k_i}q^\pi_{t-\ell}+u_i$. Almost surely the frames $t$ at which frames $t-\ell+1,\dots,t$ read $w$ have a positive frequency, and along them
$$\frac1{N_T}\sum_{t\le T}\prod_iH(y^{(i)}_t)^{e_i}\longrightarrow\mathbb E\prod_i\bigl(2D(\operatorname{odd}(64^{k_i}Z+u_i))\bigr)^{e_i},$$
where $N_T$ counts those frames up to $T$. Here "almost surely" refers to $\lambda$, and hence, as in Lemma 4, to the conditioned Born law of every fixed qubit state. Countably many such statements hold on one full-measure set.

*Proof.* *Truncated statement.* For $B,a\ge1$ let $H_{B,a}(y)=2\prod_{2<p\le B}D(p^{\min(v_p(y),a)})$, a function of $y$ modulo $M=\prod_{2<p\le B}p^{a+1}$. By Lemma 4(c), at frame boundaries the register (offset, $q^\pi\bmod M$) is equidistributed jointly with the next frames. The word $w$ is read from offset $o$ by one blueprint word, so the frequency of $\{q^\pi_{t-\ell}\equiv x\pmod M,\ w\text{ follows}\}$ is $\frac1M\cdot\frac13\sum_o\mu(\text{that blueprint word})$, the same for every $x$. Birkhoff's theorem gives the limit with $H_{B,a}$, and letting $a\to\infty$ costs a factor at most $\prod_{p\le B}(1-p^{-a-1})^{-1}\to1$, uniformly.

*Removing the truncation.* With $H_B=H_{B,\infty}$, write $H(y)=H_B(y)\Phi_B(y)$, where $\Phi_B(y)=\prod_{p\mid y,\ p>B}D(p^{v_p(y)})\le\exp\sum_{p\mid y,\ p>B}\frac1{p-1}$. Split these primes at $z_t=(\ln t)^2$.

- Above $z_t$: the bound of Lemma 6 holds for $d\mid y^{(i)}_t$, with the same proof. Hiding the choice between gates $0$ and $1$ at $J$ positions of a block of $r$ frames leaves the offsets unchanged, and two choices change $q^\pi$ at the end of the block by $(\pi(1)-\pi(0))\sum_j\epsilon_j64^{j}$ with $\epsilon_j\in\{-1,0,1\}$ not all zero; this is nonzero and of absolute value at most $63(64^r-1)/63<d$. So the choices are distinct modulo $d$, and the later map $x\mapsto64^{k_i}(64^{l}x+c)+u_i$ is invertible modulo odd $d$. If $r$ exceeds $t-\ell$, use the first $t-\ell\ge r-k_i-1$ frames instead, which changes only the constant. Hence the proof of Proposition A applies to $y^{(i)}_t$: these primes contribute at most $\varepsilon$ to the exponent for all large $t$.
- In $(B,z_t]$: let $Z_t=\exp\bigl(e\sum_i\sum_{p\mid y^{(i)}_t,\,B<p\le z_t}\frac1{p-1}\bigr)$, which is $O((\ln\ln t)^{em})$ by Mertens.

Then, for large $t$ and with $K_B=\prod_i(2\prod_{2<p\le B}\frac p{p-1})^{e_i}$,
$$0\le\prod_iH(y^{(i)}_t)^{e_i}-\prod_iH_B(y^{(i)}_t)^{e_i}\le K_B\bigl(e^{em\varepsilon}Z_t-1\bigr)=K_B\bigl[(e^{em\varepsilon}-1)Z_t+(Z_t-1)\bigr].$$
We show $\limsup_TT^{-1}\sum_{t\le T}(Z_t-1)\le\eta(B)$ almost surely, with $\eta(B)=O(B^{-\alpha/m})$; since $K_B=O((\ln B)^e)$ by Mertens, $K_B\eta(B)\to0$. Then the error average along the frames with $w$ is at most $(T/N_T)\cdot K_B[(e^{em\varepsilon}-1)(1+\eta)+\eta]$; let $\varepsilon\to0$, then $B\to\infty$, and use monotone convergence on the right side.

*Conditional bound.* Let $\tau$ be a frame boundary with $\kappa\le5$, $t-\ell-\tau=n$, and $G$ the event of Lemma 5 for these $n$ frames. Expanding the product over primes, $e^{e/(p-1)}-1\le4e/p$ for $p>B\ge2e$, and each term is indexed by squarefree $d_i\mid y^{(i)}_t$ with primes in $(B,z_t]$, so $\ln d_i=O(z_t\ln z_t)$. When $n\ge N^{1/5}$ for $t\in[N,2N)$ this is below $cn/2$, and Lemma 6 bounds $\Pr(G,\ d_i\mid y^{(i)}_t\ \forall i\mid\text{cell at }\tau)$ by $C_0(\max_id_i)^{-\alpha}\le C_0\prod_id_i^{-\alpha/m}$. Hence
$$\mathbb E[\mathbf1_G(Z_t-1)\mid\text{cell at }\tau]\le C_0\Bigl[\prod_{p>B}\Bigl(1+\frac{4e}{p^{1+\alpha/m}}\Bigr)^m-1\Bigr]=:\eta(B)=O(B^{-\alpha/m}),$$
and $\mathbb E[\mathbf1_{G^c}Z_t\mid\text{cell at }\tau]=O((\ln\ln t)^{O(1)}\ln n/n)$ by Lemma 5.

*Blocks.* For $N=2^j$, cut $[N,2N)$ into blocks of $\lfloor N^{4/5}\rfloor$ frames. In block $b$ let $\tau_b$ be the first frame boundary with $\kappa\le5$, and keep the frames $t\ge\tau_b+\lceil N^{1/5}\rceil+\ell$ of the block; let $S_b$ be the sum of $Z_t-1$ over them. The conditional bound gives $\mathbb E[S_b\mid\mathcal F_{\tau_b}]\le N^{4/5}(\eta(B)+o(1))$. The differences $S_b-\mathbb E[S_b\mid\mathcal F_{\tau_b}]$ form a martingale (block $b$ ends before $\tau_{b+1}$), bounded by $N^{4/5}(\ln N)^{O(1)}$, over $O(N^{1/5})$ blocks. Kolmogorov's maximal inequality bounds the probability that a partial sum exceeds $\epsilon N$ by $O(N^{-1/5}(\ln N)^{O(1)})$, which is summable over $j$. By Lemma 2, a segment longer than $N^{3/5}$ substeps meets the substeps $[3N,6N]$ with probability $O(N\cdot N^{-6/5})$, also summable; so eventually $\tau_b$ is within $N^{3/5}$ frames of the block start, and the skipped frames number $O(N^{4/5})$, each contributing $(\ln\ln N)^{O(1)}$. Altogether $N^{-1}\sum_{t\in[N,2N)}(Z_t-1)\le\eta(B)+o(1)$ for all large $j$, which gives the claim. $\square$

**The limits are explicit.** Expanding $D(\operatorname{odd}x)=\sum_{a\mid x,\ a\text{ odd}}1/a$, and using that $a\mid64^kZ+u$ and $b\mid64^{k'}Z+u'$ for odd $a,b$ have joint probability $1/\operatorname{lcm}(a,b)$ when $\gcd(a,b)$ divides $64^{k'}u-64^ku'$ and $0$ otherwise, write $a=ga'$, $b=gb'$ with $\gcd(a',b')=1$:
$$\mathbb E\bigl[H(64^kZ+u)H(64^{k'}Z+u')\bigr]=4\sum_{g\mid\operatorname{odd}(64^{k'}u-64^ku')}g^{-3}\sum_{\substack{a',b'\text{ odd}\\ \gcd(a',b')=1}}\frac1{(a'b')^2}=6\sum_{g\mid\operatorname{odd}(64^{k'}u-64^ku')}g^{-3},$$
since the inner sum is $\zeta_{\rm odd}(2)^2/\zeta_{\rm odd}(4)=(\pi^2/8)^2/(\pi^4/96)=3/2$. (If the difference is $0$, read the sum over all odd $g$, giving the second moment.) Similarly $\mathbb E[H(64^kZ+u)]=2\zeta_{\rm odd}(2)=\mu$. Write $F(u)=6\sum_{g\mid\operatorname{odd}(u)}g^{-3}$ for $u>0$.

## 2. Sibling channels

Fix the actual parent $b=q_{t-1}$ and its $64$ possible children $q_s=64b+s$. By §0 of the running-maximum note, $X_s=A_t-\min_kR(64^kq_s)=H(q_s)+O((\ln t)/t)$, and $W_s=A_t-R(q_s)=D(q_s)+O(1/t)$. Theorem M with $\pi=\mathrm{id}$ and $\ell=0$, applied at depth $t-1$ with the pairs $(1,s),(1,v)$, gives, almost surely,
$$\overline{X_s}\to\mu,\qquad\overline{X_sX_v}\to F(|s-v|)\quad(s\ne v),$$
the corrections averaging to $0$ because $H=O(\ln t)$. For example $F(18)=6(1+3^{-3}+3^{-6})=1514/243$ and $F(7)=6(1+7^{-3})$.

*Recovering shuffled gate numbers.* For $s>0$, $v_2(q_s)=v_2(s)=a$, so $D(q_s)=2(1-2^{-a-1})D(\operatorname{odd}q_s)$ and $\overline{W_s}\to\mu(1-2^{-a-1})$. For $s=0$, $v_2(q_0)\ge6$, so the mean of $W_0$ has lower limit at least $127\mu/128$ and upper limit at most $\mu$. Neighbouring levels differ by at least $\mu/128$, so the $W$ means identify the zero gate and the valuation $a$ of every other gate. Then $\overline{X_0X_s}\to F(s)=F(\operatorname{odd}s)$; the $32$ values $F(h)$, $h$ odd, are distinct, the closest being $h=59,61$ with gap $129612/46617130799$. So the odd part, and hence $s=2^a\operatorname{odd}(s)$, is recovered.

With additive errors of absolute value at most $\varepsilon$ in every reading, the product means move by at most $\varepsilon(\overline{X_0}+\overline{X_s})+\varepsilon^2\to2\mu\varepsilon+\varepsilon^2$ in the limit. For $\varepsilon=2^{-22}$ this is below $1.17655\cdot10^{-6}$, less than half the least gap ($1.39017\cdot10^{-6}$); the $W$ levels move by at most $\varepsilon$. So the identification is eventually correct. No bound on the first correct depth is claimed.

## 3. Certifying the gate table from one path

The instrument reports the name of each actual gate and, from frame $3$ on, a rational $\widehat R_t$ with $|\widehat R_t-R(q_t)|\le\delta=1/1024$. A candidate table assigns gate numbers to names; relative to the true table it is a relabelling $\pi$, and the reader computes $q^\pi_t$. It excludes $\pi$ once interval arithmetic proves $|R(q^\pi_t)-\widehat R_t|>\delta$. The true table is never excluded.

**An identification rule.** Let $\widehat W_t=A_t-\widehat R_t$.

1. By Theorem M with $\ell=1$, the word of that name and the pair $(1,g)$, $g$ its true number, the mean of $\widehat W_t$ over the frames carrying a given name tends to within $\delta$ of $\mu(1-2^{-a-1})$, $a$ the valuation of its number, or for the zero gate stays within $\delta$ of $[127\mu/128,\mu]$. The levels are $\mu/128>2\delta$ apart, so eventually the names are sorted into the zero gate and the six valuation groups; $32$ is the only gate of valuation five.
2. From the groups, $a_t=v_2(q_t)$ follows frame by frame (a nonzero gate sets it, a zero gate adds $6$), and $\widehat H_t=\widehat W_t/(1-2^{-a_t-1})$ satisfies $|\widehat H_t-H(q_t)|\le2\delta+O(1/t)$.
3. For $a=4,3,2,1,0$ in turn, and for each name in group $a$ with candidate number $s$, compare the means of $\widehat H_{t-1}\widehat H_t$ over the one-frame word $s$, and of $\widehat H_{t-2}\widehat H_t$ over the two-frame words $(h,s)$ and $(s,h)$ for every already identified $h$ (the zero gate and the higher groups), with the template $F(s),F(64h+s),F(64s+h)$. By Theorem M with $\ell=1,2$ and the pairs $(0,0),(\ell,u)$, the noiseless means tend to these values. Within each group, distinct candidates have templates whose largest coordinate difference is at least $0.22689$, $0.06847$, $0.04801$, $0.02466$, $0.02642$ for $a=4,3,2,1,0$. The closest pair overall is $2,62$, with separation $243604035036/9875424261703>0.0246676$. The noise moves each product mean by at most $4\mu\delta+4\delta^2<0.009643$ in the limit, less than half of that. So matching each name to the nearest template is eventually correct.

**Every wrong table is excluded.** Fix $\pi\ne\mathrm{id}$. Theorem M holds for $q^\pi$ as well as for $q$, on a common full-measure set for all $64!$ relabellings. If $\pi$ were never excluded, then $|R(q^\pi_t)-\widehat R_t|\le\delta$ for all $t$, so $\widehat R_t$ would also be an admissible noisy reading for the address sequence $q^\pi_t$. The rule above, applied to the same record, would then eventually output the true table (from $q$) and also the table relabelled by $\pi$ (from $q^\pi$), which differ. So some frame gives a strict violation, and refining the intervals proves it in finite time. Hence, almost surely, after finitely many frames exactly one table remains. As in the book, this gives no uniform bound on the number of frames or the computing time. $\square$

## What the program checks

`channel-moment-calibration.py` uses only the Python standard library and runs in a few seconds. It checks:

- for all $2016$ pairs of gates, that averaging the truncated divisor sums of $64b+s$ and $64b+v$ over $b\bmod315$ equals the divisor double sum with the condition $\gcd(a,c)\mid s-v$;
- the constant $6$, and a partial sum of the coprime double sum near $3/2$;
- the examples $1514/243$ and $6(1+7^{-3})$;
- that the $32$ values $F(h)$ are distinct, with the gap at $59,61$, and the error budget for $2^{-22}$;
- the $W$ levels and their spacing $\mu/128$;
- the template separations for the five groups, the closest pair $2,62$, and the budget $4\mu\delta+4\delta^2<0.009643$;
- that $32$ is the only gate of valuation five.

It prints `PASS 11 checks`.
