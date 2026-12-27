# Robin score peaks of three labels under independent frames

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the paragraph on one stream of frames, each prepared independently in $I_8/8$ and read with the three initial cyclic labels. For each label one counts the depths at which the Robin score of the current address is maximal on its two-sided zero-padding chain. For fixed $\alpha>1$ the three counts on $T\le t<T^\alpha$ converge jointly to independent Poisson variables of mean $\ln\alpha/\ln2$, so on $[T,T^2)$ one label hits with probability tending to $1-e^{-1}$ and some label with probability tending to $1-e^{-3}\approx95.02\%$; and along almost every stream each label's count up to $T$ is asymptotic to $\ln\ln T/\ln2$.

## Setting

Each frame is three base-4 subdigits. Each subdigit is, with probability $1/4$ each, the centre, read as $3$ by every label, or one of three corners, read by the labels $0,1,2$ as a cyclic permutation of $(0,1,2)$. All subdigits are independent. Label $i$ updates $q\mapsto4q+d_i$ from the sentinel $1$, so $q_i(t)=64^t+\sum_{j\le t}g_{i,j}64^{t-j}$, and for each label the low $6t$ bits of $q_i(t)$ are uniform. At one subdigit two different labels never both read $0$.

Write $h=\ln64$, $y=\ln n$, $a=v_2(n)$ and $T(n)=\sigma(n)/(e^\gamma n\ln\ln n)$. The page shows (the paragraph "Finding score peaks with six levels of trailing zeros") that $T(64n)>T(n)$ exactly when $2^{a+1}<F(y)$, with
$$F(y)=1+\frac{63\ln y}{64\ln(1+h/y)},$$
that $2^{a+1}/F(y)$ grows along the chain, so the score is unimodal, and that for $t\ge16$ the address is a peak exactly when $F(y)\le2^{a+1}\le64F(y-h)$. If the depth window $[F(th-h),F(th+\ln2)]$ contains no power of $2$, put $b_t=\lceil\log_2F(th)\rceil$ and $L_t=b_t-1$: the peaks of layer $t$ are exactly the addresses with $L_t\le a\le L_t+5$. Up to depth $T$ at most $O(\ln T)$ depths are exceptional, and at those the peaks still lie among the same six levels.

## Lemma 1 (one label)

At a non-exceptional depth $p_t:=\Pr(q_i(t)\text{ is a peak})=\frac{63}{64}2^{-L_t}$, the same for each label, and $p_t\asymp1/(t\ln t)$. At an exceptional depth the probability is at most $2^{-L_t+1}$.

*Proof.* The event is "the low $L_t$ bits are $0$ and the next six are not all $0$", on uniform bits. $F(th)=\frac{63}{64}t\ln(th)(1+o(1))$ gives the size. $\square$

## Lemma 2 (means)

$\sum_{T\le t<T^\alpha}p_t\to\ln\alpha/\ln2$ and $\sum_{t\le T}p_t\sim\ln\ln T/\ln2$.

*Proof.* Let $t_m$ be the depth with $F(t_mh)=2^m$. The depths with $b_t=m$ fill $(t_{m-1},t_m]$, of length $\frac{t_m}2(1+O(1/m))$ because $t\ln t$ doubles there. They contribute $\frac{63}{32}2^{-m}\frac{t_m}2(1+O(1/m))=\frac1{\ln t_m}(1+O(1/m))=\frac{1+O(1/m)}{m\ln2}$, using $t_m\ln t_m\sim\frac{64}{63}2^m$. Exceptional depths change this by $O(1/(t_m\ln t_m))$. Summing over $m$ from $\log_2T+O(\ln\ln T)$ to $\alpha\log_2T+O(\ln\ln T)$ gives $\ln\alpha/\ln2+o(1)$, and from $O(1)$ to $\log_2T$ gives $\ln\ln T/\ln2+O(1)$. $\square$

## Lemma 3 (two events)

Let $t<t'=t+\Delta$ with $L_t=L_{t'}=L$, put $g=6\Delta$ and let $E_i(t)$ be the peak event of label $i$ at depth $t$.

1. $E_i(t)\cap E_j(t)=\varnothing$ for $i\ne j$ and $L\ge2$.
2. If $g<L$: $E_i(t)\cap E_i(t')=\varnothing$; for $i\ne j$, $E_i(t)\cap E_j(t')=\varnothing$ when $L-g\ge2$, and $\Pr(E_i(t)\cap E_j(t'))\le\frac{128}{63}p_tp_{t'}$ when $L-g=1$.
3. If $g\ge L$: $\Pr(E_i(t)\cap E_j(t'))\le\frac{64}{63}p_tp_{t'}$; the events are independent once $g\ge L+6$.

*Proof.* $q(t')=64^\Delta q(t)+(\text{the }g\text{ new bits})$, and the new bits are independent of $E_i(t)$. (1) Both labels would read $0$ at the last subdigit. (2) For the same label, the six bits $L,\ldots,L+5$ of $q(t')$ are bits $L-g,\ldots,L-g+5\le L-1$ of $q(t)$, all $0$. For different labels with $L-g\ge2$, both would read $0$ at the last subdigit of depth $t$. With $L-g=1$, label $j$ must read $0$ at all $g/2$ new subdigits, so the joint probability is at most $p_t2^{-g}=p_t2^{1-L}=\frac{128}{63}p_tp_{t'}$. (3) Label $j$ must read $0$ at the low $L$ new bits: $p_t2^{-L}=\frac{64}{63}p_tp_{t'}$; for $g\ge L+6$ the event $E_j(t')$ depends on new bits only. $\square$

Since $L_t$ changes only $O(1)$ times in each $[2^k,2^{k+1})$, the same bounds hold with the constants doubled for pairs straddling a change.

## Theorem 1 (joint Poisson limit)

$(N_0,N_1,N_2)$, the counts on $T\le t<T^\alpha$, converge in distribution to independent Poisson variables of mean $\ln\alpha/\ln2$.

*Proof.* Cut $[T,T^\alpha)$ into blocks of length $\lfloor\sqrt T\rfloor$ and delete the first $c_\alpha\ln T$ depths of each block, so that the events in different blocks depend on disjoint subdigits and are independent. The deleted depths have total mean $\sum_{\text{blocks}}O(\ln T)\max_{\text{block}}p_t=O(\ln T/\sqrt T)\sum_tp_t\to0$. In a block with means $\mu_{B,i}$ and $\mu_B=\sum_i\mu_{B,i}=O(1/(\sqrt T\ln T))$, Lemma 3 bounds the second factorial moment by $O(\mu_B^2)$, so $\Pr(\text{one hit, label }i)=\mu_{B,i}+O(\mu_B^2)$ and $\Pr(\text{no hit})=1-\mu_B+O(\mu_B^2)$. The generating function of the block is $1+\sum_i\mu_{B,i}(z_i-1)+O(\mu_B^2)$ for $|z_i|\le1$, and $\sum_B\mu_B^2\le\max_B\mu_B\sum_B\mu_B\to0$. Multiplying over blocks and using Lemma 2 for each label gives $\exp\big(\frac{\ln\alpha}{\ln2}\sum_i(z_i-1)\big)$. $\square$

For $\alpha=2$: $1-e^{-1}$ for one label and $1-e^{-3}=0.950213\ldots$ for at least one of three.

## Theorem 2 (strong law)

Almost surely, for each label, $N_i(T)=\#\{t\le T:E_i(t)\}\sim\ln\ln T/\ln2$.

*Proof.* Covariances vanish for $g\ge L+6$, are negative for the same label when $g<L$, and are at most $\frac{128}{63}p_tp_{t'}$ otherwise, with $t'-t=O(\ln t)$. So $\operatorname{Var}N_i(T)\le\sum_tp_t+O(\sum_t\ln t\,p_t^2)=O(1+\ln\ln T)$. At $T_k=\lceil\exp(\exp(k^2))\rceil$, Chebyshev's inequality gives $\Pr(|N_i(T_k)-\mathbb EN_i(T_k)|>\varepsilon k^2)=O(1/(\varepsilon^2k^2))$, which is summable, and Borel–Cantelli gives $N_i(T_k)/k^2\to1/\ln2$. As $N_i$ is monotone and $\ln\ln T_{k+1}/\ln\ln T_k\to1$, the limit holds for all $T$. $\square$

## What the program checks

`independent-frame-peaks.py` needs python-flint 0.9.0 and runs in under a second. It checks that each label reads a uniform subdigit and that two labels never both read $0$; it enumerates the boundary case $L=7$, $\Delta=1$ (ten subdigits): $p_t=126/4^7=\frac{63}{64}2^{-7}$, and the double hits for cyclic differences $0,1,2$ number $0,0,126$, so the bound $\frac{128}{63}p_tp_{t'}$ is attained; and it checks $F(16h)>64$, the mean $1/(2\ln2)$ of $2^{-u}$ and $1-e^{-3}$.
