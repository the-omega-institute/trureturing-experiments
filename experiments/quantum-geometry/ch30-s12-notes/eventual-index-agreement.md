# When do two streams eventually share the endpoint index?

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the two paragraphs on how long the true first-lowest indices of two ordered streams differ. For limits $u<v$ the disagreeing depths have lower density $(v/u-1)/63$, upper density $64(1-u/v)/63$ and logarithmic density $\log_{64}(v/u)$; the two index sequences eventually agree iff $u=v$; one flip of the reference stream $21,21,\ldots$ to $42$ at frame $n$ gives lower density exactly $1/(4\cdot64^n)$; deciding eventual agreement is $\Pi^0_1$-complete even for digit programs with an explicit polynomial time bound; markers of the true rows report a flip with certainty, but no reader that stops almost surely on the unflipped stream has error below $1/2$ on every stream.

Notation is that of [crossing-clock-decoder.md](crossing-clock-decoder.md): $q_t$ is the address after $t$ frames, $u=\lim q_t/64^t\in[1,2]$, $J(L_{q_t})$ the first lowest frame of the endpoint ray, $\tau_j(u)$ the first depth with index above $j$, $a=128/63$, and Lemma 1 there: $T_j(u)-\tfrac1{200}<\tau_j(u)<T_j(u)+1+\tfrac1{200}$ with $T_j(u)=a64^j/u-\log_{64}u$. It rests on explicit prime estimates under the Riemann hypothesis, which the book takes from the frozen theorem `D5.S3.Zeros.GRH.riemannHypothesis`; the book also notes that the densities follow unconditionally from the prime number theorem and Mertens' product, but the proof below uses the explicit window.

## Lemma 1 (disagreement windows)

Let two streams first differ at frame $n$, the second with the larger digit, so $u\le v$. For $t\ge n$ the second address is the larger one at every depth, because a larger first differing base-$64$ digit outweighs any later digits. Within the band $64^j<6t\le64^{j+1}$ both indices lie in $\{j,j+1\}$, the index does not decrease with the address ([frame-switch note](../ch22-s04-notes/lcm-endpoint-frame-switch.md), Theorem 2), and once a stream has crossed $j$ it stays crossed in the band (proof of Lemma 1 of the decoder note). So for every $j\ge1$ the disagreeing depths in band $j$ are exactly the integers in $[\tau_j(v),\tau_j(u))$.

## Theorem 2 (densities)

If $u<v$, write $b=a/v$, $c=a/u$ and $M=64^j$; then $c<64b$. The $j$-th window is $[bM+O(1),cM+O(1))$, of length $(c-b)M+O(1)$. The count $N(T)$ of disagreements up to $T$ grows only inside windows, so $N(T)/T$ attains its local minima at window starts and its local maxima at window ends:

* at a start, $N\approx(c-b)(M-1)/63$ and $T\approx bM$, giving $\liminf N(T)/T=(c-b)/(63b)=(v/u-1)/63$;
* at an end, $N\approx(c-b)M/63+(c-b)M$ and $T\approx cM$, giving $\limsup N(T)/T=\tfrac{64}{63}(1-b/c)=\tfrac{64}{63}(1-u/v)$;
* window $j$ contributes $\sum1/t=\ln(c/b)+O(1/M)=\ln(v/u)+O(1/M)$, a partial window at most $\ln(c/b)$, and $\ln T=j\ln64+O(1)$, so the logarithmic density is $\log_{64}(v/u)$.

The errors $O(1)$ per window add up to $O(j)$, which is negligible against $M$. $\square$

## Theorem 3 (eventual agreement iff $u=v$)

If $u<v$, the lower density is positive, so the indices differ infinitely often. If $u=v$ and the streams differ, they are the two expansions of one base-$64$ fraction in $(1,2)$: one ends in zeros and the other in the digit $63$ (the values $1$ and $2$ have only the expansions $0,0,\ldots$ and $63,63,\ldots$). From some depth on their addresses are $m_t=u\,64^t$ and $m_t-1$. Here $m_t$ is even, and it has an odd prime factor since otherwise $u$ would be a power of $2$ in $(1,2)$. So $m_t$ is not a prime power, $L_{m_t}=L_{m_t-1}$, and the indices agree from that depth on. $\square$

## Theorem 4 (one flip, and $\Pi^0_1$-completeness)

The unordered slot $\{2,5\}$ has the digits $21=8\cdot2+5$ (row $2$) and $42=8\cdot5+2$ (row $5$). The reference stream writes $21$ in every frame, so $u=1+21/63=4/3$. A stream that writes $42$ at frame $n$ instead has $v=u+21\cdot64^{-n}$, and Theorem 2 gives the lower density $(v/u-1)/63=1/(4\cdot64^n)$. At layer $j=n$ the window is exactly the $24$ depths from $\lfloor32\cdot64^n/21\rfloor-23$ on; for $n=2$ these are $6218,\ldots,6241$.

*Membership.* By Theorem 3, eventual agreement means $u=v$. This holds iff the integer addresses at every depth differ by at most $1$: each address $q_t$ satisfies $u-64^{-t}\le q_t/64^t\le u$, so equal limits give $|q_t-q'_t|\le1$, and conversely $|u-v|\le3\cdot64^{-t}$ for every $t$. For computable digit streams this is a $\Pi^0_1$ condition.

*Hardness.* Given a Turing machine, let the second stream copy the reference stream, except that if the machine halts at step $s$ it writes $42$ at frame $s+1$. Computing digit $t$ simulates at most $t$ steps. (For a time bound polynomial in the bit length of $t$, put the flip at frame $2^s$ instead and simulate only at powers of two.) The machine never halts iff the streams coincide, iff the indices eventually agree; if it halts, $u<v$ and they disagree with positive density. So the halting problem's complement reduces to eventual agreement. $\square$

## Proposition 5 (readers of row markers)

Rows $2=010$ and $5=101$ are complementary, so their cube markers are antipodal pure states. Measuring each arriving frame's marker along that axis detects the first flip with certainty, so divergence is semi-decided with zero error.

Now consider any reader that sees frames in order (with any randomness, quantum memory and joint operations on the markers it has received) and must stop almost surely on the reference stream with an answer "eventually equal" or "not". Suppose its error on the reference stream is below $1/2$. Then it answers "eventually equal" with probability above $1/2$, so for some finite depth $N$ it has already stopped with that answer with probability above $1/2$. Flip the stream at frame $N+1$. Up to depth $N$ the reader receives exactly the same markers, so it stops with "eventually equal" by depth $N$ with the same probability, above $1/2$, and that answer is wrong for the flipped stream. Hence every such reader has error at least $1/2$ on some stream. $\square$

## What the program checks

`eventual-index-agreement.py` (python-flint 0.9.0, under a second) certifies the crossing frames and checks, for flips at frames $n=2,\dots,6$, that the window at layer $n$ is the $24$ depths from $\lfloor32\cdot64^n/21\rfloor-23$ on, the values $6218$ and $6242$ for $n=2$, and the lower density $1/(4\cdot64^n)$; for the flip at frame $1$ it computes the windows of layers $1$ to $9$, checks that each lies in its band, and checks that the ratios at the window starts and ends of layers $4$ to $9$ are within $10^{-6}$ and $10^{-5}$ of the two densities. It prints `PASS 54 checks`.
