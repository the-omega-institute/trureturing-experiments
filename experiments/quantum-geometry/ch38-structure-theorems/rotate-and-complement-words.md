# Words that survive a turn and a complement

Cut a binary word into $m$ slots of $b$ bits. Turn it by one slot, then complement every bit. Which words come back unchanged, and how long do the others take to return? If $m$ is even, exactly $2^b$ words are unchanged, and as numbers they are the first $2^b$ positive multiples of one integer. If $m$ is odd, no word is unchanged and every return time is even. This note gives the number of words with each return time. It then replaces the complement by the addition of any given word, the turn by one slot by a turn by any number of bits, and the complement by arbitrary maps of an arbitrary alphabet. One rule covers all these cases: follow a letter once around the ring and look at the map it has undergone.

## 1. The question

[Section 38.31.2](https://github.com/the-omega-institute/trureturing-books/blob/22b334f264b1183e96ff3a58799ca02dc5283899/books/quantum-geometry/en/ch38-s31-no-sphere-no-time-nested-klein-and-temporary-binary-definitions.md) of *Geometric Intuition for Quantum Computing* cuts the low 60 bits of a 64-bit word into ten slots of six bits. Its zoom operator rotates these 60 bits left by 6 and complements them (equation (38.31.3)). The word $W_\ast=\mathtt{0x0A95A95A95A95A95}$, whose slots alternate between $21$ and the complement $42$, is unchanged by the zoom. The section reads it as a structure without time.

The Lean library trureturing proves three statements about this operator on 64-bit words.

- [`fixed_word_iff`](https://github.com/the-omega-institute/trureturing/blob/1590d03294793a9d482e37f543c1dd3b0af0b4e4/D5/S3/Quantum/AURICOmega/Klein64/NestedKleinWord.lean#L70): the unchanged words are exactly the words whose ten slots alternate between a six-bit seed and its complement, with zeros in the four high bits.
- [`all_iterations_fixed`](https://github.com/the-omega-institute/trureturing/blob/1590d03294793a9d482e37f543c1dd3b0af0b4e4/D5/S3/Quantum/AURICOmega/Klein64/NestedKleinWord.lean#L66): these words stay unchanged under any number of steps.
- [`zoom_ten`](https://github.com/the-omega-institute/trureturing/blob/1590d03294793a9d482e37f543c1dd3b0af0b4e4/D5/S3/Quantum/AURICOmega/Klein64/NestedKleinWord.lean#L47): ten steps give back the low 60 bits.

The book adds three derivations by hand. There are 64 unchanged words, one for each seed. For a ring of $N$ slots of $b$ bits it gives the periods and the number of words with each period, for even and for odd $N$. And in a closed loop whose edges either keep a label or apply one involution without fixed labels, a consistent labelling exists exactly when the number of flipping edges is even.

Four questions remain.

1. Which numbers are the unchanged words?
2. Do they owe their existence to the 60-bit window or to the ten slots? What happens if the same 60 bits are turned by another number of bits?
3. What if another given word is added instead of $11\dots1$, or if every slot has a letter map of its own?
4. The 64-bit operator forgets the four high bits, so it is not a permutation. Do the counts hold for it?

The short answers for the book's word are these. The unchanged words are $K,2K,\dots,64K$ with $K=(2^{60}-1)/65$, and $W_\ast=43K$. On the same 60 bits a turn by $r$ bits has unchanged words exactly when $4$ does not divide $r$. If a given word $t$ is added instead of $11\dots1$, unchanged words exist exactly when the slots of $t$ add up to zero. The counts hold for the 64-bit operator from the first step on.

## 2. Definitions and results

**Words.** Let $b,m\ge1$ and $V=\mathbb F_2^b$. A *word* is a function $w\colon\mathbb Z/m\to V$, and $w_k$ is its *slot* $k$. Addition in $V$ is bitwise addition modulo 2. Read as a number below $2^{bm}$, the word is $\sum_{k=0}^{m-1}w_k2^{bk}$, so slot $k$ holds the bits $bk,\dots,bk+b-1$. The map

$$
(\rho w)_k=w_{k-1}
$$

is the rotation of the $bm$ bits to the left by $b$ bits. We write $\mathbf 1$ for the element $11\dots1$ of $V$ and also for the word with $\mathbf 1$ in every slot. Then $\bar s=s+\mathbf 1$ is the complement of $s$.

**Periods.** The *period* of a word under a map $F$ is the least $d\ge1$ with $F^dw=w$, if there is one. A word is *fixed* if its period is 1. For a set $X$ and a map $F\colon X\to X$ let $\mathrm{Fix}(F)=\lbrace x:F(x)=x\rbrace$. The *order* of a permutation $F$ is the least $d\ge1$ for which $F^d$ is the identity.

**Arithmetic.** $\mu$ is the Möbius function, $\varphi$ is Euler's function, and $v_2(r)$ is the exponent of 2 in $r$, with $v_2(0)=\infty$. We use $\gcd(0,n)=n$ and put

$$
M_q(e)=\sum_{c\mid e}\mu(e/c)q^c .
$$

**Theorem 1 (turn and complement).** Let $Z(w)=\rho w+\mathbf 1$.

1. For $d\ge0$, $Z^d(w)=\rho^dw+(d\bmod2)\mathbf 1$. The order of $Z$ is $\mathrm{lcm}(2,m)$.
2. For $d\ge0$, $\lvert\mathrm{Fix}(Z^d)\rvert=2^{b\gcd(d,m)}$ if $dm$ is even, and $\mathrm{Fix}(Z^d)$ is empty if $dm$ is odd.
3. If $m$ is odd, no word is fixed. If $m$ is even, the fixed words are exactly the $2^b$ words $W_s=(s,\bar s,s,\bar s,\dots,s,\bar s)$ with $s\in V$ in slot 0. As numbers, $W_s=(2^b-s)K$ with

   $$
   K=\frac{2^{bm}-1}{2^b+1}.
   $$

   So they are the first $2^b$ positive multiples of the integer $K$.
4. If $m$ is even and $a$ is a fixed word, then $Z(a+u)=a+\rho u$ for all $u$. If $m$ is odd, $Z^m$ is the complement $\kappa(w)=w+\mathbf 1$ and $Z^{m+1}=\rho$, and the group generated by $Z$ is the direct product $\langle\rho\rangle\times\langle\kappa\rangle$.
5. Let $r(u)$ be the period of $u$ under $\rho$. The period of $w$ under $Z$ is $r(w+a)$ for even $m$, where $a$ is any fixed word, and $2r(w)$ for odd $m$. For each divisor $e$ of $m$ exactly $M_{2^b}(e)>0$ words have period $e$ if $m$ is even, and period $2e$ if $m$ is odd. There are no other periods. The number of orbits is $\frac1m\sum_{e\mid m}\varphi(m/e)2^{be}$ for even $m$ and half of this for odd $m$.

**Theorem 2 (any twist).** For a word $t$ let $Z_t(w)=\rho w+t$, and let $\tau=\sum_kt_k\in V$ be its *slot sum*. Let $d\ge0$ and $g=\gcd(d,m)$.

1. If $\tau=0$ or $d/g$ is even, $\mathrm{Fix}(Z_t^d)$ is a coset of the linear space $\mathrm{Fix}(\rho^d)$ and has $2^{bg}$ elements. Otherwise it is empty.
2. In particular, $Z_t$ has a fixed word if and only if $\tau=0$. This holds for exactly $2^{b(m-1)}$ twists. Every word $w$ is fixed by exactly one $Z_t$, the one with $t=w+\rho w$.
3. If $\tau=0$ and $a$ is a fixed word, then $Z_t(a+u)=a+\rho u$ for all $u$. So $Z_t$ has order $m$, the periods are the divisors $e$ of $m$, and $M_{2^b}(e)$ words have period $e$. The number of orbits is $\frac1m\sum_{e\mid m}\varphi(m/e)2^{be}$.
4. Let $\tau\ne0$ and $m=2^sm'$ with $m'$ odd. Then $Z_t^m$ adds $\tau$ to every slot, and $Z_t$ has order $2m$. The periods are exactly the numbers $2^{s+1}e$ with $e\mid m'$, and $M_{2^{b2^s}}(e)>0$ words have period $2^{s+1}e$. The number of orbits is

   $$
   \frac1{2m}\sum_{c\mid m,\ c\text{ odd}}\varphi(c)2^{bm/c}.
   $$

5. Let $t'$ be another word with slot sum $\tau'$. A translation $w\mapsto w+a$ conjugates $Z_t$ into $Z_{t'}$ for some $a$ if and only if $\tau=\tau'$. The maps have the same cycle type if and only if $\tau$ and $\tau'$ are both zero or both nonzero, and then an affine bijection conjugates one into the other.

The complement is the twist $t=\mathbf 1$. Its slot sum is $m\mathbf 1$, which is zero exactly for even $m$. The condition "$dm$ even" of Theorem 1(2) does not carry over to other twists. For $b=1$, $m=2$ and $t=(1,0)$ the four words form a single orbit $00\to10\to11\to01\to00$ (slot 0 first). So $Z_t^2$ has no fixed word, although $dm=4$.

**Theorem 3 (any step).** Let $n\ge1$, let $r$ be an integer, $g=\gcd(n,r)$ and $N=n/g$. Let $R_r$ rotate a word of $n$ bits to the left by $r$ bits and then complement it.

1. A permutation of the bit positions conjugates $R_r$ into the map $Z$ of Theorem 1 with slot width $g$ and $N$ slots. So the periods and the numbers of words are those of Theorem 1 with $(b,m)=(g,N)$.
2. $R_r$ has a fixed word if and only if $N$ is even, that is, $v_2(r) < v_2(n)$. The fixed words are then the numbers $j(2^n-1)/(2^g+1)$ with $1\le j\le2^g$. They depend on $r$ only through $g$.

**Theorem 4 (one turn decides).** Let $I$ be a finite set, $\pi$ a permutation of $I$, $A$ any set, and $\sigma_i\colon A\to A$ any maps for $i\in I$. They need not be bijective. Define $F\colon A^I\to A^I$ by

$$
(Fw)_{\pi(i)}=\sigma_i(w_i).
$$

For a cycle $C$ of $\pi$ of length $\ell$ choose $i\in C$ and let $h_C=\sigma_{\pi^{\ell-1}(i)}\circ\dots\circ\sigma_{\pi(i)}\circ\sigma_i$ be the map that a letter undergoes in one full turn. Then for every $d\ge0$ there is a bijection

$$
\mathrm{Fix}(F^d)\ \cong\ \prod_C\mathrm{Fix}\bigl(h_C^{d/g_C}\bigr)^{g_C},\qquad g_C=\gcd(d,\lvert C\rvert).
$$

In particular $F$ has a fixed word if and only if every $h_C$ fixes a letter. For finite $A$ the number of words with $F^dw=w$ is the product of the numbers $\lvert\mathrm{Fix}(h_C^{d/g_C})\rvert^{g_C}$.

**Corollary 5 (the same letter map in every slot).** Let $h\colon A\to A$ be any map, $m\ge1$, and $(Z_hw)_{k+1}=h(w_k)$ on $A^m$.

1. If $A$ is finite and $d\ge1$, then $\lvert\mathrm{Fix}(Z_h^d)\rvert=\lvert\mathrm{Fix}(h^{\mathrm{lcm}(m,d)})\rvert^{\gcd(m,d)}$.
2. $w\mapsto w_0$ is a bijection from $\mathrm{Fix}(Z_h)$ onto $\mathrm{Fix}(h^m)$. So $Z_h$ has a fixed word if and only if $h$ has a cycle whose length divides $m$.
3. Let $A$ be nonempty and let $h$ have finite order $p$, and suppose that no power $h^j$ with $p\nmid j$ fixes a letter. Then $Z_h$ has a fixed word if and only if $p\mid m$, and in that case there is exactly one for each letter in slot 0.

The complement has $p=2$, and this is why the answer in Theorem 1 is a parity. A letter map that permutes three letters cyclically has fixed words if and only if $3\mid m$. If $h$ itself fixes letters, no condition on $m$ is left. For example, the involution $\kappa_6$ of [Section 38.56](https://github.com/the-omega-institute/trureturing-books/blob/22b334f264b1183e96ff3a58799ca02dc5283899/books/quantum-geometry/en/ch38-s56-layerless-timeless-coinductive-ontology-and-finite-window-projections.md) of the book acts on every base-4 digit by exchanging 0 and 3 and fixing 1 and 2. If every slot holds one digit and this exchange is applied at each step, 4 words are fixed for even $m$ and 2 for odd $m$.

**Corollary 6 (the 64-bit operator).** Let $\mathrm{zoom}$ be the operator of the book on 64-bit words. It rotates the low 60 bits left by 6, complements them, and sets the four high bits to 0. For every $d\ge1$, $\mathrm{Fix}(\mathrm{zoom}^d)$ consists of the numbers below $2^{60}$ that are fixed by $Z^d$ with $(b,m)=(6,10)$, and

$$
\lvert\mathrm{Fix}(\mathrm{zoom}^d)\rvert=2^{6\gcd(d,10)}.
$$

The operator is 16-to-1 onto the numbers below $2^{60}$, and $\mathrm{zoom}^{10}$ keeps the low 60 bits and clears the others.

**What Lean checks.** Three clauses are covered, all for $(b,m)=(6,10)$ only. `fixed_word_iff` is the description of the fixed words as the alternating words $W_s$ in Theorem 1(3), without their number and without the multiples of $K$. `all_iterations_fixed` says that these words lie in $\mathrm{Fix}(\mathrm{zoom}^d)$ for every $d$. `zoom_ten` is the last clause of Corollary 6. All other statements of this note, and all other values of $b$ and $m$, rest on the written proofs below.

## 3. Words with a given rotation period

**Lemma 1.** (a) Let $d\ge0$ and $g=\gcd(d,m)$. The words with $\rho^dw=w$ form a linear space of dimension $bg$.

(b) Let $A$ be a set of $q\ge2$ letters and $e\mid m$. Exactly $M_q(e)$ words in $A^m$ have period $e$ under the rotation $\rho$, and $M_q(e)>0$. No word has a period that does not divide $m$.

*Proof.* (a) The condition is $w_k=w_{k-d}$ for all $k$. It says that $w$ is constant on the cosets of the subgroup of $\mathbb Z/m$ generated by $d$. This is the subgroup generated by $g$. It has $g$ cosets, and the $b$ bits on each of them are free.

(b) Since $\rho^mw=w$, every period divides $m$. For $e\mid m$ the words with $\rho^ew=w$ are determined by the slots $0,\dots,e-1$, which are free. There are $q^e$ of them. They are the words whose period divides $e$. So if $N(c)$ is the number of words of period $c$, then $q^e=\sum_{c\mid e}N(c)$ for every $e\mid m$, and Möbius inversion gives $N(e)=M_q(e)$. To see that $N(e)>0$, take two letters $x\ne y$ and put $x$ in the slots $k$ with $e\mid k$ and $y$ in all others. Then $\rho^e$ keeps this word. If $\rho^c$ keeps it, then slot $c$ holds $x$, so $e\mid c$. Hence its period is $e$. ∎

## 4. One turn of a cycle: Theorem 4 and Corollary 5

*Proof of Theorem 4.* Let $\sigma_i^{(d)}=\sigma_{\pi^{d-1}(i)}\circ\dots\circ\sigma_{\pi(i)}\circ\sigma_i$, and let $\sigma_i^{(0)}$ be the identity. By induction on $d$, $(F^dw)_{\pi^d(i)}=\sigma_i^{(d)}(w_i)$. Hence $F^dw=w$ if and only if

$$
w_{\pi^d(i)}=\sigma_i^{(d)}(w_i)\qquad\text{for all }i\in I. \tag{1}
$$

Each equation links two places in the same cycle of $\pi^d$. So (1) splits into independent systems, one for each cycle of $\pi^d$.

Let $C$ be a cycle of $\pi$ of length $\ell$ and $g=\gcd(d,\ell)$. Under $\pi^d$ it splits into $g$ cycles of length $\ell/g$. Consider the one that contains $i$ and put $x=w_i$. The equations at $i,\pi^d(i),\dots,\pi^{(\ell/g-2)d}(i)$ determine the letters at all other places of this cycle from $x$. The remaining equation, at $\pi^{(\ell/g-1)d}(i)$, reads $x=\sigma_i^{(d\ell/g)}(x)$. Since $d\ell/g=(d/g)\ell$ is a number of full turns, $\sigma_i^{(d\ell/g)}=h_i^{d/g}$ with $h_i=\sigma_i^{(\ell)}$. So $w\mapsto w_i$ is a bijection from the solutions on this cycle of $\pi^d$ onto $\mathrm{Fix}(h_i^{d/g})$.

It remains to see that the choice of the starting place in $C$ does not matter. Let $e=d/g$. For $e=0$ the set $\mathrm{Fix}(h_i^e)$ is $A$ for every $i$. Let $e\ge1$, and let $u$ be the composite of the other $\ell-1$ maps of the turn, so that

$$
h_i=u\circ\sigma_i,\qquad h_{\pi(i)}=\sigma_i\circ u .
$$

Then $\sigma_ih_i=h_{\pi(i)}\sigma_i$ and $uh_{\pi(i)}=h_iu$. So $\sigma_i$ maps $\mathrm{Fix}(h_i^e)$ into $\mathrm{Fix}(h_{\pi(i)}^e)$, and $v=uh_{\pi(i)}^{e-1}$ maps $\mathrm{Fix}(h_{\pi(i)}^e)$ into $\mathrm{Fix}(h_i^e)$. On these sets the two maps are inverse to each other, because $v\sigma_i=u(\sigma_iu)^{e-1}\sigma_i=h_i^e$ and $\sigma_iv=\sigma_iu(\sigma_iu)^{e-1}=h_{\pi(i)}^e$.

The product over the $g_C$ cycles of $\pi^d$ inside each $C$, and over all $C$, gives the theorem. For $d=1$ every $g_C$ is 1, and the product is nonempty if and only if every $\mathrm{Fix}(h_C)$ is nonempty. ∎

*Proof of Corollary 5.* (1) There is one cycle, of length $m$, and $h_C=h^m$. With $g=\gcd(m,d)$ we have $m\cdot d/g=\mathrm{lcm}(m,d)$.

(2) $Z_hw=w$ means $w_{k+1}=h(w_k)$ for all $k\in\mathbb Z/m$. So $w_k=h^k(w_0)$ for $0\le k < m$, and the one remaining equation is $w_0=h^m(w_0)$. A letter satisfies $h^m(x)=x$ if and only if it lies on a cycle of $h$ whose length divides $m$.

(3) If $p\mid m$, then $h^m$ is the identity and fixes every letter. If $p\nmid m$, it fixes none. Apply (2). ∎

## 5. Every twist: Theorem 2

*Proof of Theorem 2.* (1) Theorem 4 applies with $I=\mathbb Z/m$, $\pi(k)=k+1$, $A=V$ and $\sigma_k(x)=x+t_{k+1}$. There is one cycle, and one full turn adds all slots of $t$, so $h_C(x)=x+\tau$. Then $h_C^{d/g}(x)=x+(d/g)\tau$. If $\tau=0$ or $d/g$ is even, this is the identity and there are $\lvert V\rvert^g=2^{bg}$ words with $Z_t^dw=w$. Otherwise there is none. The map $Z_t^d$ is affine with linear part $\rho^d$. So if $Z_t^da=a$, then $Z_t^d(a+u)=a+\rho^du$, and $a+u$ is fixed by $Z_t^d$ exactly when $\rho^du=u$.

(2) Take $d=g=1$ in (1). The map $t\mapsto\tau$ is linear and maps onto $V$, so its kernel has $2^{bm-b}$ elements. The equation $Z_tw=w$ is $t=w+\rho w$.

(3) The formula is $Z_t(a+u)=\rho a+t+\rho u=a+\rho u$. So the translation by $a$ conjugates $\rho$ into $Z_t$, and Lemma 1(b) gives the rest. The order is $m$ because a word of period $m$ exists.

(4) Iterating gives $Z_t^dw=\rho^dw+\sum_{j=0}^{d-1}\rho^jt$. For $d=m$ the slot $k$ of the sum is $\sum_{j=0}^{m-1}t_{k-j}=\tau$. So $Z_t^m$ adds $\tau$ to every slot, and $Z_t^{2m}$ is the identity.

Let $p$ be the period of a word. Then $p\mid2m$, and by (1) $p/\gcd(p,m)$ is even. The exponent of 2 in this quotient is $\max(v_2(p)-s,0)$. So $v_2(p)\ge s+1$, and $p\mid2^{s+1}m'$ gives $p=2^{s+1}e$ with $e\mid m'$.

Conversely let $e\mid m'$. Then $\gcd(2^{s+1}e,m)=2^se$ and the quotient is 2, so by (1) exactly $q^e$ words, with $q=2^{b2^s}$, are fixed by $Z_t^{2^{s+1}e}$. These are the words whose period is $2^{s+1}c$ for some $c\mid e$. Möbius inversion over the divisors of $e$ gives $M_q(e)$ words of period $2^{s+1}e$. This number is positive by Lemma 1(b). For $e=m'$ the period is $2m$, so the order of $Z_t$ is $2m$.

The number of orbits is the average of $\lvert\mathrm{Fix}(Z_t^j)\rvert$ over $1\le j\le2m$ (Burnside's lemma for the group generated by $Z_t$). Only the multiples $j=2^{s+1}i$ with $1\le i\le m'$ contribute, because every period is a multiple of $2^{s+1}$. For them $\gcd(j,m)=2^s\gcd(i,m')$, and $\gcd(i,m')=e$ holds for $\varphi(m'/e)$ values of $i$. The sum is $\sum_{e\mid m'}\varphi(m'/e)2^{b2^se}$. With $c=m'/e$ we have $2^se=m/c$, which gives the formula. In the same way the number of orbits in (3) is $\frac1m\sum_{j=1}^m2^{b\gcd(j,m)}=\frac1m\sum_{e\mid m}\varphi(m/e)2^{be}$.

(5) Conjugating $Z_t$ by the translation by $a$ gives $w\mapsto\rho(w+a)+t+a$, which is $Z_{t'}$ with $t'=t+a+\rho a$. The slot sum of $a+\rho a$ is 0. The linear map $a\mapsto a+\rho a$ has the kernel $\mathrm{Fix}(\rho)$ of dimension $b$, so its image has dimension $bm-b$. This is the dimension of the space of all words with slot sum 0, so the image is that space. This proves the first claim.

If $\tau=0\ne\tau'$, only one of the two maps has a fixed word, so the cycle types differ. If $\tau=\tau'$, use the first claim. Let $\tau\ne\tau'$ both be nonzero. They are linearly independent over $\mathbb F_2$, so some linear form $\lambda$ on $V$ satisfies $\lambda(\tau)=\lambda(\tau')=1$. The map $L(x)=x+\lambda(x)(\tau+\tau')$ satisfies $L^2=1$, since $\lambda(\tau+\tau')=0$, and it exchanges $\tau$ and $\tau'$. Applied to every slot, $L$ commutes with $\rho$. So it conjugates $Z_t$ into $Z_{Lt}$, whose slot sum is $L\tau=\tau'$, and a translation leads on to $Z_{t'}$. Conjugate maps have the same cycle type. ∎

**The twist can be moved to one seam.** Put $T_k=t_1+\dots+t_k$ for $0\le k < m$, so $T_0=0$, and $v_k=w_k+T_k$. In the new letters $Z_t$ moves $v_{k-1}$ to slot $k$ without change for $1\le k < m$, and slot 0 receives $v_{m-1}+\tau$. With $s_i=v_{m-1-i}$ this is the ring

$$
(s_0,\dots,s_{m-1})\mapsto(s_1,\dots,s_{m-1},s_0+\tau)
$$

of the neighbouring note [on clocks of a twisted ring](twisted-ring-clock-periods.md). There a letter that passes the seam is replaced by its partner under an involution $\kappa$, here $\kappa(x)=x+\tau$, which has no fixed letter if $\tau\ne0$. That note asks how long a reading of a few neighbouring letters can serve as a clock. The present note counts all words with a given period, and it treats step sizes and letter maps that are not bijective.

## 6. The complement: Theorem 1

*Proof of Theorem 1.* (1) Since $\rho\mathbf 1=\mathbf 1$, the formula follows by induction on $d$. If $Z^d$ is the identity, then $Z^d(0)=0$ shows that $d$ is even. So $\rho^d$ is the identity, and a word with exactly one nonzero slot shows $m\mid d$. Conversely $Z^d$ is the identity if $2\mid d$ and $m\mid d$.

(2) Apply Theorem 2(1) with $t=\mathbf 1$ and $\tau=m\mathbf 1$. There are $2^{bg}$ fixed words if $(d/g)m$ is even and none otherwise. If $(d/g)m$ is even, then so is $dm=g\cdot(d/g)m$. If $(d/g)m$ is odd, then $m$ is odd, so its divisor $g$ is odd, and $d=g\cdot(d/g)$ and $dm$ are odd.

(3) For odd $m$ use (2) with $d=1$. Let $m$ be even. The residue $k\bmod2$ is well defined for $k\in\mathbb Z/m$, and $(W_s)_k=s+(k\bmod2)\mathbf 1$. So $(ZW_s)_k=s+((k-1)\bmod2)\mathbf 1+\mathbf 1=(W_s)_k$. By (2) there are only $2^b$ fixed words, so the words $W_s$ are all of them. For the numbers let $B=2^b$. The complement $\bar s$ is the number $B-1-s$, so two neighbouring slots contribute $s+B(B-1-s)=(B-1)(B-s)$ and

$$
W_s=(B-1)(B-s)\sum_{j=0}^{m/2-1}B^{2j}=(B-1)(B-s)\frac{B^m-1}{B^2-1}=(B-s)\frac{B^m-1}{B+1}.
$$

Here $B+1$ divides $B^m-1$ because $B\equiv-1$ modulo $B+1$ and $m$ is even. As $s$ runs from $0$ to $B-1$, the factor $B-s$ runs from $B$ down to 1.

(4) The case of even $m$ is Theorem 2(3). For odd $m$, (1) gives $Z^m=\kappa$ and $Z^{m+1}=\rho$. So $\rho$ and $\kappa$ lie in the group generated by $Z$, and $Z=\kappa\rho$. They commute, $\rho$ has the odd order $m$ and $\kappa$ has order 2. So the product is direct.

(5) For even $m$ the period of $a+u$ under $Z$ is the period of $u$ under $\rho$ by (4). For odd $m$, $Z^dw=w$ is possible only for even $d$ by (2), and for even $d$ it says $\rho^dw=w$, that is, $r(w)\mid d$. Since $r(w)$ divides $m$, it is odd, and the two conditions together say $2r(w)\mid d$. The numbers of words now follow from Lemma 1(b), and the numbers of orbits from Theorem 2 with $s=0$ in the odd case. ∎

**A second proof of (3).** Modulo $2^{bm}-1$ the rotation is multiplication by $2^b$ and the complement is multiplication by $-1$. So $Z(w)\equiv-2^bw$, and a fixed word satisfies $(2^b+1)w\equiv0$ modulo $2^{bm}-1$. For odd $m$, $2^{bm}-1\equiv-2$ modulo the odd number $2^b+1$, so the two numbers are coprime. Then $w\equiv0$, which leaves only the words $0$ and $2^{bm}-1$, and $Z$ exchanges them. For even $m$, $w=jK$ with $0\le j\le2^b+1$. The two ends are again $0$ and $2^{bm}-1$. For $1\le j\le2^b$ the numbers $Z(jK)$ and $jK$ are congruent and both lie strictly between $0$ and $2^{bm}-1$, so they are equal.

## 7. Any step, and the 64-bit operator

*Proof of Theorem 3.* (1) The residue $r$ generates the subgroup $g\mathbb Z/n$ of $\mathbb Z/n$. It has $N$ elements, and its cosets are represented by $0,\dots,g-1$. So $(j,k)\mapsto j+kr$ is a bijection from $\lbrace0,\dots,g-1\rbrace\times\mathbb Z/N$ onto the bit positions $\mathbb Z/n$. Collect the bits $j+kr$ with $0\le j < g$ in a slot $k$ of width $g$. The rotation by $r$ bits moves slot $k$ to slot $k+1$, and the complement stays the complement.

(2) By Theorem 1(3) there are $2^g$ fixed words if $N$ is even and none otherwise. Since $v_2(N)=v_2(n)-\min(v_2(n),v_2(r))$, $N$ is even if and only if $v_2(r) < v_2(n)$. Let $N$ be even and $r=ug$. Then $u$ is coprime to $N$, so $u$ is odd. If $R_g(w)=w$, the rotation by $g$ bits complements $w$. The rotation by $ug$ bits complements it $\lvert u\rvert$ times, that is, once in effect, so $R_r(w)=w$. Both maps have $2^g$ fixed words, so their fixed words agree. Those of $R_g$ are given by Theorem 1(3) with $(b,m)=(g,N)$. ∎

*Proof of Corollary 6.* Let $p$ take the low 60 bits of a 64-bit word, and let $\iota$ be the inclusion of the 60-bit words as the numbers below $2^{60}$. Then $p\iota$ is the identity, and $\mathrm{zoom}=\iota Zp$ with $(b,m)=(6,10)$. So $\mathrm{zoom}^d=\iota Z^dp$ for $d\ge1$. If this map fixes $w$, then $w=\iota v$ with $v=p(w)$ and $Z^dv=v$. Conversely it fixes $\iota v$ if $Z^dv=v$. The number of fixed words is $2^{6\gcd(d,10)}$ by Theorem 1(2). Since $Z$ is a bijection and $p$ is 16-to-1, $\mathrm{zoom}$ is 16-to-1 onto the numbers below $2^{60}$. By Theorem 1(1), $Z^{10}$ is the identity, so $\mathrm{zoom}^{10}=\iota p$. ∎

## 8. The 60 bits of the book

**The unchanged words.** For $b=6$ and $m=10$,

$$
K=\frac{2^{60}-1}{65}=17737253917028415,\qquad W_\ast=(64-21)K=43K=762701918432221845 .
$$

The 64 words $K,2K,\dots,64K$ are the unchanged ones. Their number is $2^b$ for every even number of slots, because one slot determines the word. The book also works with 64 addresses of six bits each. That the two numbers agree says only that both count the values of six bits.

**Return times.** The numbers of words with a given period are already in the book. The number of orbits is not given there.

| Period | 1 | 2 | 5 | 10 | orbits |
| --- | ---: | ---: | ---: | ---: | ---: |
| Words | 64 | 4032 | 1073741760 | 1152921503533101120 | 115292150568060544 |

**Other steps on the same 60 bits.** By Theorem 3 only $g=\gcd(60,r)$ matters. If 4 does not divide $r$, which holds for 45 of the 60 residues, the unchanged words are the first $2^g$ positive multiples of $(2^{60}-1)/(2^g+1)$. If 4 divides $r$, there is none.

| $g$ | 1 | 2 | 3 | 5 | 6 | 10 | 15 | 30 | 4, 12, 20, 60 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| slots $60/g$ | 60 | 30 | 20 | 12 | 10 | 6 | 4 | 2 | 15, 5, 3, 1 |
| unchanged words | 2 | 4 | 8 | 32 | 64 | 1024 | 32768 | $2^{30}$ | 0 |

If the step is one hexadecimal digit, $r=4$, there are 15 slots and the periods are 2, 6, 10 and 30, for 16, 4080, 1048560 and $2^{60}-2^{20}-2^{12}+2^4$ words. So unchanged words exist because the number of slots is even. The length of the window alone does not decide it.

**Other keys.** Let the complement be replaced by the addition of a 60-bit key $t$, while the step remains one slot. Unchanged words exist if and only if the ten slots of $t$ add up to zero. This holds for one key in 64. All other keys give the same cycle type: $\tau\ne0$, $m=10=2\cdot5$, so the periods are 4 and 20, for $2^{12}$ and $2^{60}-2^{12}$ words.

## 9. Literature and what is new

The results are elementary, and much of their content is classical.

- S. W. Golomb, *Shift Register Sequences*, Holden-Day, San Francisco 1967. For $b=1$, $Z_t$ with $\tau=0$ and $\tau=1$ has the cycle structure of the pure and of the complemented cycling shift register. The two orbit counts are the sequences [A000031](https://oeis.org/A000031) and [A000016](https://oeis.org/A000016) of the OEIS, which refers to pp. 120 and 172 of this book for them. We did not consult the book itself.
- G. Petrides, *A number theoretic view on binary shift registers*, Cryptography and Communications 14 (2022), 1067–1080, [doi:10.1007/s12095-022-00562-x](https://doi.org/10.1007/s12095-022-00562-x). The book *Geometric Intuition for Quantum Computing* cites §§3.1–3.2 for the numbers of words with each period under these two registers. We know the paper only through this citation.
- W. Y. C. Chen and R. P. Stanley, *Derangements on the n-cube*, Discrete Mathematics 115 (1993), 65–75, [doi:10.1016/0012-365X(93)90479-D](https://doi.org/10.1016/0012-365X(93)90479-D). Corollary 2.3 says that a symmetry of the cube, that is, a permutation of the coordinates combined with complementations, fixes a vertex if and only if every cycle carries an even number of complementations. This is the case $A=\mathbb F_2$, $d=1$, bijective $\sigma_i$, of Theorem 4.
- W. Y. C. Chen, *Induced cycle structures of the hyperoctahedral group*, SIAM Journal on Discrete Mathematics 6 (1993), 353–362, [doi:10.1137/0406028](https://doi.org/10.1137/0406028). According to its abstract, it determines the cycle structures of these symmetries on the vertices and on the edges of the cube by counting fixed vertices and fixed edges of their powers. We did not read the full text.
- B. Elspas, *The theory of autonomous linear sequential networks*, IRE Transactions on Circuit Theory 6 (1959), 45–60, [doi:10.1109/TCT.1959.1086506](https://doi.org/10.1109/TCT.1959.1086506), and K. C. Wang, *Transition graphs of affine transformation on vector spaces over finite fields*, Journal of the Franklin Institute 283 (1967), 55–72, [doi:10.1016/0016-0032(67)90115-9](https://doi.org/10.1016/0016-0032(67)90115-9). They determine the cycle structure of every linear and of every affine map over a finite field. We know them through the summary in E. Bach and A. Bridy, *On the number of distinct functional graphs of affine-linear transformations over finite fields*, Linear Algebra and its Applications 439 (2013), 1312–1320, [arXiv:1208.3229](https://arxiv.org/abs/1208.3229), Proposition 9. The cycle types in Theorem 2 are special cases. The proof above needs only the slot sum and does not use the structure of the linear part.
- E. M. Palmer and R. W. Robinson, *Enumeration under two representations of the wreath product*, Acta Mathematica 131 (1973), 123–143, [doi:10.1007/BF02392038](https://doi.org/10.1007/BF02392038). For bijective $\sigma_i$ the map $F$ of Theorem 4 is an element of a wreath product acting on functions, which is the setting of this paper. We did not check whether the formula of Theorem 4 is stated there.

Compared with the book, the following is added: the unchanged words as multiples of one integer, the count $2^{b\gcd(d,m)}$ for every number of steps and the number of orbits, the classification of all twists by their slot sum, the criterion $v_2(r) < v_2(n)$ for every step, the formula for arbitrary letter maps, and the count for the 64-bit operator itself. We did not find these statements in this form, with slots, steps and maps that are not bijective. The search was limited, and no priority is claimed.

## 10. Finite checks

The proofs do not use a computer. The program compares the statements with brute force on finite ranges: it builds the full table of a map, walks along its orbits and enumerates words. For words of 60 and 64 bits it counts fixed words by exact elimination over $\mathbb F_2$. All arithmetic is exact. The program needs only the Python standard library and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/rotate-and-complement-words.py
```

It prints one line per check and ends with `56 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 3 seconds of processor time.

| Statement | Range checked |
| --- | --- |
| Theorem 1 | All 50 pairs $(b,m)$ with $bm\le16$: order, number of fixed words of $Z^d$ for $0\le d\le2m$, the fixed words themselves, all periods, orbits. For $bm\le12$ also the formula for $Z^d$ and the period of every single word. $W_s=(2^b-s)K$ for all $s$ with $b\le10$ and even $m\le30$ |
| Second proof of Theorem 1(3) | $Z(w)\equiv-2^bw$ for every word with $bm\le16$. Coprimality for $b\le40$ and odd $m\le39$ |
| Theorem 2 | Every twist for the 23 pairs with $bm\le9$, 3210 twists in all. The coset property for $bm\le8$. All conjugations by translations, explicit affine conjugations and the ring with one seam for $bm\le6$. Consistency of the closed formulas for $b\le6$, $m\le60$ |
| Theorem 3 | All $n\le13$ and all $r$ modulo $n$, for $n\le9$ also negative and large $r$. The regrouping of the bits for $n\le10$ |
| Theorem 4 | All permutations and all letter maps, bijective or not, for $(\lvert A\rvert,\lvert I\rvert)=(0,0)$, $(2,0)$, $(0,1)$, $(0,2)$, $(1,3)$, $(2,1)$, $(2,2)$, $(2,3)$, $(3,1)$, $(3,2)$ and $d\le3$ to $8$. All letter maps for $(2,4)$ and the three permutations $(0123)$, $(01)(23)$, $(012)(3)$. A sample of 300 cases with at most 4 letters and 5 places, $d\le12$ |
| Corollary 5 | All maps of at most 4 letters and all permutations of 5 letters, $m\le5$ with $\lvert A\rvert^m\le256$, $d\le8$ |
| Corollary 6 and Section 8 | The 64-bit operator for $1\le d\le60$, its rank and its tenth power. On 60 bits every step $r$ with $d\le8$, and a sample of 200 keys $t$ with $d\le20$. All numbers of Section 8 |

The checks do not cover other lengths, larger alphabets or infinite alphabets. For these the statements rest on the proofs.
