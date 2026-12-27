# Sieve addresses of 512 frames near the six minimal paths

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: "with $512$ frames in total, an address passing the divisibility sieve shares at most its first $462$ frames with the six geometric minimal paths; exactly $22$ addresses reach this length, and a finite integer check gives $R>47/15$ for each of them and all its zero-gate descendants."

## Setting

An address of $t$ frames is $h=64^t+\sum_{i=1}^tO_i64^{t-i}$ with frames $O_i\in\{0,\dots,63\}$ and sentinel $1$. The six geometric minimal paths of §30.7 repeat one gate $d\in\{6,9,18,24,33,36\}$. For $t=512$ the divisibility sieve of §30.12.1 uses $z=\lfloor8\lfloor\log_2512\rfloor^3/27\rfloor=216$ and $M$, the odd part of $\operatorname{lcm}(1,\dots,216)$; an address passes when $M\mid h$. Write $D(n)=\sigma(n)/n$, $C=e^\gamma$ and $R(n)=C\ln\ln n-D(n)$.

## 1. The longest shared prefix

The addresses whose first $512-s$ frames equal $d$ fill the integer interval $[L,L+64^s)$ with $L=H\,64^s$ and $H=64^{512-s}+d(64^{512-s}-1)/63$. Those passing the sieve are the multiples of $M$ in it. For $s=49$ none of the six intervals contains a multiple of $M$, so no sieve address shares $463$ frames with a path (a longer shared prefix lies in the same interval). For $s=50$ the six intervals contain $4,4,4,4,3,3$ multiples, $22$ in all, and for each of them the $463$rd frame differs from $d$.

## 2. A margin bound on the 22 rays

**Proposition.** For each of the $22$ addresses $h$ and every $k\ge0$, $R(64^kh)>47/15$.

*Proof.* Remove from $h$ all prime factors up to $10^4$; let $D_0$ be the product of $D(p^e)$ over the odd prime powers $p^e\parallel h$ removed, and $v$ the remaining cofactor. Choose $J$ with $10001^J\le v<10001^{J+1}$. All prime factors of $v$ exceed $10^4$, so $v$ has at most $J$ prime factors counted with multiplicity, and each prime power $p^e\parallel v$ has $D(p^e)<p/(p-1)\le10001/10000$. Zero gates multiply by powers of $2$, and $D(2^m)<2$. Since $D$ is multiplicative,
$$D(64^kh)<2D_0(10001/10000)^J<97/10,$$
the last inequality checked for each address with exact rationals. On the other side $\ln(64^kh)\ge512\ln64=3072\ln2>2048$, so $\ln\ln(64^kh)>11\ln2>22/3$, and $C>7/4$ gives $C\ln\ln(64^kh)>77/6$. Hence $R(64^kh)>77/6-97/10=47/15$. $\square$

The check never factors the large cofactors completely.

## What the program checks

`sieve-rays-512.py` uses only the Python standard library and runs in under a second. It recomputes $z=216$ and the $299$-bit modulus $M$, the empty windows for $s=49$, the counts $4,4,4,4,3,3$ for $s=50$, the frame strings of the $22$ addresses, the bound $2D_0(10001/10000)^J<97/10$ for each, and the final constants. It prints `PASS 10 checks`.
