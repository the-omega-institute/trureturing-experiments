# What the outside learns about the private word of a Feistel cell

A 12-bit reversible cell has six public bits, which everyone sees, and six private bits, which steer the next steps. This note measures how private the private bits are. As long as the owner does not rewrite them, an observer who chooses the input can determine all of them in at most four ticks. With a constant input nearly all states can still be told apart, and the exceptions are described completely. If the private bits are scrambled by fresh random masks, the public record gives away about 3 of the 6 bits per tick. Wherever possible the statements are proved for a ring of $d\ge2$ axes. The cell of the book is the case $d=3$.

## 1. The question

[Section 38.53](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch38-s53-pure-binary-12bit-feistel-dynamics-3plus3plus6-dof-and-observer-gauge-bills.md) of *Geometric Intuition for Quantum Computing* splits 12 bits into a public pair $(p,n)$ of 3-bit words and a private 6-bit word $u$. One tick sends $(p,n,u)$ to $(n, p\oplus F(n,u)\oplus E, R(u\oplus\Delta))$ (equation (38.53.4)). Here $E$ is a flux that comes from outside and $\Delta$ is a mask that the owner of the cell may choose. The mask has no effect on the public words of the same tick. The section calls the rewriting of private bits a gauge transformation. Two examples show what happens one tick later. From one starting state the 64 masks lead to the 8 possible public words with the multiplicities $4,4,4,4,12,12,12,12$, from another with $8,\dots,8$ (equations (38.53.6) and (38.53.7)). [Section 38.54](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch38-s54-multi-observer-96bit-reversible-simulation-firewalls-and-throat-drivers.md) couples eight such cells at the corners of a cube. The flux into a cell is computed from the public words of its three neighbours.

This raises precise questions. Is there any relabelling of the private word that the outside can never notice? How many ticks does an observer need to find $u$? What remains hidden if the flux cannot be varied? How many bits per tick does the public record reveal if the masks are random? Are the two examples typical?

Short answers for the 12-bit cell. The first three are for a cell whose masks are all 0.

- Different states can always be told apart by a suitable flux, so no relabelling of $u$ goes unnoticed.
- An observer who controls the flux finds $u$ in 3 ticks if $n=000$ and in 4 ticks otherwise. Fewer ticks do not suffice.
- Under a constant flux $E$ there are 4033, 4066, 4087 or 4096 distinguishable states if $E$ has 0, 1, 2 or 3 ones.
- The two examples show the only two patterns of multiplicities. Fresh random masks reveal exactly 3 bits or about 2.811 bits per tick.

## 2. Definitions and results

**The cell.** Bits are added modulo 2. Let $d\ge2$. The *axes* are the elements $k$ of $\mathbb Z/d$, and $V=\mathbb F_2^d$. A state is $(p,n,u)$ with *public words* $p,n\in V$ and a *private word* $u=(m_k)_k$ of codes $m_k\in\lbrace0,1,2,3\rbrace$. The *reading* of axis $k$ is

$$
g_k(n,u)=\begin{cases}0&m_k=0\\1&m_k=1\\n_{k+1}&m_k=2\\1+n_{k+1}n_{k+2}&m_k=3\end{cases}
\qquad F(n,u)=(g_k(n,u))_k .
$$

$R$ moves every code of $u$ by $0\to1\to3\to0$ and fixes the code 2. So $R^3=1$. For a *flux* $E\in V$ one *tick* is

$$
\Phi_E(p,n,u)=(n, p+F(n,u)+E, Ru),\qquad\text{with output }(p,n).
$$

For $d=3$ these are the 4096 states of the book with mask 0. A *mask* $\Delta$ is a word of $d$ codes. A tick with mask $\Delta$ has $R(u+\Delta)$ in place of $Ru$, where $+$ adds the two bits of each code separately. Words are written as $n_0n_1n_2$, so $n=100$ has $n_0=1$.

Along a run let $n_{-1}=p$, $n_0=n$ and $u_t=R^tu$ (without masks). The rule is

$$
n_{t+1}=n_{t-1}+F(n_t,u_t)+E_t\qquad(t\ge0). \tag{1}
$$

An observer who knows the public words up to time $L$ and the flux knows the readings $F(n_t,u_t)$ for $0\le t < L$, and conversely.

**Flux words.** A strategy of $L$ ticks fixes the flux $E_0,\dots,E_{L-1}$. It is *preset* if the flux depends only on $(p,n)$, and *adaptive* if $E_t$ may also depend on $n_1,\dots,n_t$. The last flux $E_{L-1}$ never matters and is written $\ast$. Two states are *indistinguishable* if every flux word produces the same outputs from both. A machine is *minimal* if different states are distinguishable.

**Phases.** For $a\in\mathbb Z/3$ let $w_a(t)=0$ if $t\equiv a\pmod3$ and $w_a(t)=1$ otherwise. The codes 0, 1, 3 are called *cyclic*. Let $c_a$ be the cyclic code which, placed on an axis at time 0, is 0 at times $a$, 1 at times $a+1$ and 3 at times $a+2$ modulo 3. So $c_0=0$, $c_1=3$ and $c_2=1$.

**Entropy.** Entropies are in bits. $H(1/4)=2-\tfrac34\log_23=0.811278\dots$ is the entropy of a bit that is 0 with probability $1/4$.

**Theorem A (every state can be recognised).**

1. Let $V$ be any abelian group, $U$ a set, $R:U\to U$ and $f_u:V\to V$ for $u\in U$. Consider the machine $\Phi_E(p,n,u)=(n,p+f_u(n)+E,Ru)$ with inputs $E\in V$ and output $(p,n)$. The states $(p,n,u)$ and $(p',n',u')$ are indistinguishable if and only if $(p,n)=(p',n')$, $f_u(n)=f_{u'}(n)$, and $f_{R^tu}=f_{R^tu'}$ for all $t\ge1$. If $U$ is finite and $R$ is bijective, the machine is minimal if and only if the map $u\mapsto(f_{R^tu})_{t\ge0}$ is injective.
2. For the ring cell with any $d\ge2$, any two different states are separated by some flux word within 2 ticks. In particular the cell is minimal.
3. Let $\alpha$ be any map of the state set to itself, not assumed bijective, that preserves $(p,n)$ and commutes with $\Phi_E$ for all $E$. Then $\alpha$ is the identity.

**Theorem B (how long it takes to find $u$).** Let $(p,n)$ be known and consider the least number of ticks after which some strategy determines $u$ in every case.

1. For $d=3$ it is 3 if $n=000$ and 4 for the other 56 public states. This holds for preset and for adaptive flux. The word $(p+111,111,\ast)$ achieves 3 ticks if $n=000$. The word $(p,000,n,\ast)$ achieves 4 ticks for every $(p,n)$.
2. For $d\ge4$ and every $n$ it is exactly 4 with adaptive flux.
3. For every $d\ge2$ and every $(p,n)$ the preset word $(p,0,n,0,\ast)$ determines $u$ in 5 ticks. So with preset flux the number is 4 or 5 for $d\ge4$.

**Theorem C (constant flux).** Let the flux be the same word $E$ at all times. A run is then periodic and extends to all $t\in\mathbb Z$. For a state $s=(p,n,u)$ let $A(s)$ be the set of axes $k$ for which some $a\in\mathbb Z/3$ satisfies the three conditions

$$
n_{k+1}(t)=w_a(t)\text{ for all }t;\qquad n_{k+2}(t)=0\text{ for all }t\equiv a-1\pmod 3;\qquad m_k\in\lbrace2,c_a\rbrace . \tag{2}
$$

1. The states with the same output as $s$ at all times are exactly the states obtained from $s$ by exchanging the codes 2 and $c_a$ on the axes of an arbitrary subset of $A(s)$. $A(s)$ depends only on the public orbit and contains no two cyclically neighbouring axes. So the class of $s$ has $2^{\lvert A(s)\rvert}$ elements.
2. For $d=3$ every class has one or two elements, and there are 4033, 4066, 4087 and 4096 classes if $E$ contains 0, 1, 2 and 3 ones.
3. For every $d\ge2$, all $16^d$ states are distinguishable under the constant flux $E$ if and only if $E=1^d$. Equivalently, a map other than the identity that preserves $(p,n)$ and commutes with the single map $\Phi_E$ exists if and only if $E\ne1^d$.

The third condition in (2) cannot be left out. Take $d=3$, $E=000$ and the state $p=101$, $n=011$, codes $(0,1,3)$. Its run has period 3:

$$
(101,011,(0,1,3))\to(011,110,(1,3,0))\to(110,101,(3,0,1))\to(101,011,(0,1,3)).
$$

So $n_0=w_0$, $n_1=w_2$ and $n_2=w_1$ as functions of time. The first two conditions in (2) hold on axis 0 with $a=2$, on axis 1 with $a=1$ and on axis 2 with $a=0$. The codes 0, 1, 3 are not among $\lbrace2,c_2\rbrace=\lbrace2,1\rbrace$, $\lbrace2,c_1\rbrace=\lbrace2,3\rbrace$, $\lbrace2,c_0\rbrace=\lbrace2,0\rbrace$. So $A(s)=\emptyset$, and the state can be told apart from all others.

**Theorem D (what random masks reveal).** Let $n\in V$ contain $b$ cyclic blocks 10, that is, $b$ axes $k$ with $n_k=1$, $n_{k+1}=0$.

1. As $u$ runs over all $4^d$ private words, $F(n,u)$ takes every value in $V$. For $0\le i\le b$ there are $2^{d-b}\binom bi$ values with multiplicity $2^{d-b}3^{b-i}$. From any state $(p,n,u)$ with next public word $n'$, the public word after $n'$ as a function of the $4^d$ masks has the same multiplicities with $n'$ in place of $n$. For $d=3$ they are $8$ eight times if $n'\in\lbrace000,111\rbrace$, and otherwise $4$ four times and $12$ four times.
2. Let the masks $\Delta_0,\Delta_1,\dots$ be independent and uniformly distributed, and independent of the initial state. Let each $E_t$ depend only on $p,n_0,\dots,n_t$ and on auxiliary randomness that is independent of the masks and the initial state. The *public past* at time $t$ consists of $p,n_0,\dots,n_t$ and the auxiliary randomness, so the observer knows the flux. Then for every $t\ge1$ the public word $n_{t+1}$ has, given the public past at time $t$, the conditional entropy $\ell(n_t)=d-b(n_t)(1-H(1/4))$. This is also all the information that the entire public record, past and future, ever carries about the private word $u_t$. The information that $n_1,\dots,n_{T+1}$ carry about the whole private history up to time $T$, given the public past at time 0, is the conditional entropy of $n_1$ plus the sum of the expected values of $\ell(n_t)$ for $1\le t\le T$. For $d=3$, $\ell=3$ if $n_t$ is constant and $\ell=2+H(1/4)=2.811278\dots$ otherwise.
3. If moreover the flux is a schedule chosen independently of masks and states, the expected value of $\ell(n_t)$ tends to $d(3+H(1/4))/4$ as $t\to\infty$, and so does the average of these values over a growing number of ticks. For $d=3$ this is $\tfrac{15}4-\tfrac9{16}\log_23=2.858459\dots$ bits per tick.

**Theorem E (the cube of Section 38.54).** Let every mask be 0 and let each of the eight cells of the cube start in $(p,n)=(000,010)$ with $u=37$ or $u=38$, chosen independently. All $2^8$ world states obtained in this way have the same public record of all eight cells at all times, of period 3. So neither the paths of the neighbours nor the complete public record determine a private word in general.

Here $u=\sum_k4^km_k$, so 37 has the codes $(1,1,2)$ and 38 has $(2,1,2)$.

## 3. A lemma on readings

**Lemma 1.** Let $W$ be a set of times that contains three consecutive integers. Let two private words $u,u'$ produce the same public words at the times in $W$ and the same readings at the times in $W$. Then on each axis $k$ the codes at time 0 are equal, or they are 2 and $c_a$ for exactly one $a$, and in this case, with $y=n_{k+1}$ and $z=n_{k+2}$,

$$
y(t)=w_a(t)\text{ for }t\in W,\qquad z(t)=0\text{ for }t\in W, t\equiv a-1\pmod3. \tag{3}
$$

Conversely, if (3) holds, then the codes 2 and $c_a$ both give the reading $w_a(t)$ at every $t\in W$.

*Proof.* The code $c_a$ gives the readings $0$, $1$, $1+yz$ at times $a$, $a+1$, $a+2$ modulo 3. Consider two different cyclic codes $c_a$ and $c_b$. After exchanging them if necessary, $b=a+1$. At a time $t\equiv a+1$ in $W$ the first gives 1 and the second 0. So they do not agree on $W$. The code 2 gives $y$. It agrees with $c_a$ at time $t$ if and only if $y(t)=0$ for $t\equiv a$, $y(t)=1$ for $t\equiv a+1$, and $y(t)=1+y(t)z(t)$ for $t\equiv a+2$. The last equation means $y(t)=1$ and $z(t)=0$. These conditions together are (3). Since $W$ contains all residues modulo 3, $y$ determines $a$. ∎

**When a strategy fails.** Let two private words belong to the same $(p,n)$. If their readings agree up to some time, then by (1) their public words agree up to the next time, because the strategy uses only public words. So a strategy of $L\ge3$ ticks fails to determine $u$ if and only if

> for some private word $u$ and some axis $k$ with $m_k=2$, condition (3) holds along the run of $u$ with $W=\lbrace0,\dots,L-1\rbrace$ and some $a$.

Indeed, if it fails, two words with equal readings differ on some axis. There the codes are 2 and $c_a$, and one takes the word that has the 2. Conversely, replace the 2 by $c_a$. By induction on $t$ the run does not change.

## 4. Proof of Theorem A

*Part 1.* Suppose that the outputs agree under all flux words. Then $(p,n)=(p',n')$, and the first tick gives $f_u(n)=f_{u'}(n)$. Suppose that $f_{R^tu}\ne f_{R^tu'}$ for some $t\ge1$. Take the least such $t$ and let the two functions differ at $x\in V$. Choose $E_0,\dots,E_{t-2}$ arbitrarily. The readings agree at times $0,\dots,t-1$, so the public words agree up to time $t$. Choose $E_{t-1}=x-n_{t-2}-f_{R^{t-1}u}(n_{t-1})$. Then $n_t=x$ in both runs, and the next outputs differ. This is a contradiction. Conversely, if the stated equalities hold, induction on $t$ shows that the public words agree under every flux word.

Let $U$ be finite and $R$ bijective. Then $R^T=1$ for some $T\ge1$. So the condition for all $t\ge1$ is the same as the condition for all $t\ge0$, and it implies $f_u(n)=f_{u'}(n)$. This is the criterion.

*Part 2.* As $d\ge2$, the bits $y=n_{k+1}$ and $z=n_{k+2}$ belong to different axes, and $0$, $1$, $y$, $1+yz$ are four different functions of them. So $u\ne u'$ implies $F(\cdot,u)\ne F(\cdot,u')$. $R$ is bijective, so $F(\cdot,Ru)\ne F(\cdot,Ru')$ as well. Either the first readings differ, or the argument of part 1 works with $t=1$. That takes 2 ticks. States with different $(p,n)$ differ in the first output.

*Part 3.* Since $\alpha$ preserves the output and commutes with all $\Phi_E$, the states $s$ and $\alpha(s)$ give the same outputs under every flux word. By part 2, $\alpha(s)=s$. ∎

The same proof works if the owner of the cell uses masks that the observer knows, with $R(\cdot+\Delta_t)$ in place of $R$.

## 5. Proof of Theorem B

### 5.1 Five preset ticks suffice, and four suffice for $d=3$

Use $E_0=p$, $E_1=0$, $E_2=n$, and also $E_3=0$ if there are 5 ticks. Suppose that this fails. Take $u,k,a$ as in Section 3, and $y=n_{k+1}$, $z=n_{k+2}$. By (1) the readings of axis $k+1$ are

$$
g(0)=y(1),\quad g(1)=y(2)+y(0),\quad g(2)=y(3)+y(1)+y(0),\quad g(3)=y(4)+y(2),
$$

because $p$ cancels in the first equation. On the window $y=w_a$. This gives the following table.

| $a$ | $y(0),\dots,y(4)$ | $g(0),g(1),g(2),g(3)$ on axis $k+1$ | $z(t)=0$ required at |
| --- | --- | --- | --- |
| 0 | 0 1 1 0 1 | 1 1 1 0 | $t=2$ |
| 1 | 1 0 1 1 0 | 0 0 0 1 | $t=0,3$ |
| 2 | 1 1 0 1 1 | 1 1 1 1 | $t=1,4$ |

With 4 ticks the window is $0\le t\le3$, and the entries $y(0),\dots,y(3)$, $g(0),g(1),g(2)$ and $z(0),\dots,z(3)$ can be used. With 5 ticks all entries can be used. A cyclic code gives a 0 and a 1 among any three consecutive readings. But $g(0),g(1),g(2)$ are equal, so axis $k+1$ has the code 2, and its readings are $g(t)=z(t)$. For $a=0$ this gives $z(2)=1$ and for $a=2$ it gives $z(1)=1$. Both contradict the last column. For $a=1$ and 5 ticks it gives $z(3)=1$, again a contradiction. So 5 ticks suffice for every $d\ge2$. This is Theorem B(3).

There remains the case of 4 ticks and $a=1$. The readings give $z(0)=z(1)=z(2)=0$ and the last column $z(3)=0$. By (1) the readings of axis $k+2$ are $z(1)=0$, $z(2)+z(0)=0$ and $z(3)+z(1)+z(0)=0$. Again they are equal, so axis $k+2$ has the code 2, and $n_{k+3}(t)=0$ for $t=0,1,2$. For $d=3$, $n_{k+3}=n_k$. By (1) the first reading of axis $k$ is $n_k(1)=0$. But axis $k$ has the code 2, so its first reading is $y(0)=1$. This is a contradiction. So for $d=3$ the word $(p,000,n,\ast)$ determines $u$ in 4 ticks.

### 5.2 Four adaptive ticks suffice for every $d\ge2$

Use $E_0=p$ and $E_1=0$. After two ticks $n_0,n_1,n_2$ are known. For each axis $k$ let $y=n_{k+1}$, $z=n_{k+2}$ and choose the bit of $E_2$ on axis $k+1$ as follows.

| $y(0),y(1),y(2)$ | bit $k+1$ of $E_2$ |
| --- | --- |
| 0 1 1 | 0 |
| 1 0 1 | $z(2)$ |
| 1 1 0 | 1 |
| otherwise | arbitrary |

Suppose that this fails. Then for some $u$, some $k$ with $m_k=2$ and some $a$, condition (3) holds for $0\le t\le3$. As before the first two readings of axis $k+1$ are $y(1)$ and $y(2)+y(0)$. By (1), $y(3)=y(1)+g(2)+(E_2)_{k+1}$, where $g(2)$ is the third reading of axis $k+1$.

- $a=0$, $y=0 1 1$, $z(2)=0$. The first two readings are 1, 1. The code is not 0, which reads 0 first, and not 3, which reads 0 second. The code 1 reads 0 at time 2, and the code 2 reads $z(2)=0$. So $y(3)=1+0+0=1$, but $w_0(3)=0$.
- $a=1$, $y=1 0 1$, $z(0)=0$. The first two readings are 0, 0. The code is not 0, which reads 1 second, not 1, which reads 1 first, and not 3, which reads $1+z(0)n_{k+3}(0)=1$ first. So it is 2 and reads $z(2)$ at time 2. Hence $y(3)=0+z(2)+z(2)=0$, but $w_1(3)=1$.
- $a=2$, $y=1 1 0$, $z(1)=0$. The first two readings are 1, 1. The code is not 0 and not 3 as above, and not 2, which reads $z(1)=0$ second. So it is 1 and reads 0 at time 2. Hence $y(3)=1+0+1=0$, but $w_2(3)=1$.

Every case contradicts (3) at $t=3$. So the strategy determines $u$ in 4 ticks.

### 5.3 Three ticks suffice for $d=3$, $n=000$

Take $E_0=p+111$ and $E_1=111$. Then $n_1=111+F(n_0,u_0)$ and $n_2=111+F(n_1,u_1)$. Suppose that this fails on axis $k$. Since $y(0)=0$, we have $a=0$, $y=0 1 1$ and $z(2)=0$. Axis $k$ reads $w_0(0)=0$ at time 0, so $n_k(1)=1$. From $y(1)=y(2)=1$ axis $k+1$ reads 0, 0. From $z(2)=0$ axis $k+2$ reads 1 at time 1.

On axis $k+1$ the code 0 reads 1 at time 1, the code 1 reads 1 at time 0, and the code 3 reads $1+0=1$ at time 0. So the code is 2, and it reads $z(1)=0$ at time 1. Since $z(1)=1+g_{k+2}(0)$, axis $k+2$ reads 1 at time 0.

So axis $k+2$ reads 1, 1. Its gate uses $n_{k+3}=n_k$ and $n_{k+4}=n_{k+1}$. The code 0 reads 0 first. The code 3 reads 0 second. The code 2 reads $n_k(0)=0$ first. The code 1 reads $1+n_k(1)n_{k+1}(1)=1+1=0$ second. So no code is possible.

### 5.4 Three ticks do not suffice if $d\ge4$, or if $d=3$ and $n\ne000$

Fix an adaptive strategy. $E_0$ is a constant, and $E_1$ is a function of $n_1$. We construct a word $u$ with $m_k=2$ that satisfies (3) for $W=\lbrace0,1,2\rbrace$. Two facts are used for an axis $i$.

(F) The codes 0 and 1 read 0 and 1 at time 0. So, whatever $E_0$ is, $n_i(1)$ can be given either value by choosing $m_i\in\lbrace0,1\rbrace$.

(G) Suppose that $n_{i+1}(0)=0$ and $n_{i+1}(1)=0$. Then for each value $v$ there are two codes $m_i$ with the first reading $v$ and with different second readings. For $v=0$ they are 2 (second reading $n_{i+1}(1)=0$) and 0 (second reading 1). For $v=1$ they are 3 (first reading $1+0=1$, second reading 0) and 1 (second reading $1+0=1$). The same is true if $n_{i+1}(0)=n_{i+2}(0)=1$ and $n_{i+1}(1)=0$. For $v=0$ the codes are 3 (first $1+1=0$, second 0) and 0 (second 1). For $v=1$ they are 2 (first 1, second 0) and 1 (second $1+0=1$). The two codes lead to the same $n_1$, hence to the same $E_1$, and to different values $n_i(2)$.

*Case 1: $n_0$ is not constant.* Choose $k$ with $n_{k+1}(0)=1$ and $n_{k+2}(0)=0$. As $d\ge3$, the axes $k,k+1,k+2$ are different. Put $m_k=2$. By (F) choose $m_{k+2}$ with $n_{k+2}(1)=0$. Give all axes other than $k,k+1,k+2$ the code 0. By (G) in its first form, with $i=k+1$, choose $m_{k+1}$ with $n_{k+1}(1)=0$ and $n_{k+1}(2)=1$. Then $y=1 0 1$ and $z(0)=0$, which is (3) with $a=1$.

*Case 2: $n_0=1^d$.* Put $m_k=2$, choose $m_{k+2}$ with $n_{k+2}(1)=0$ by (F), and by (G) in its second form choose $m_{k+1}$ with $n_{k+1}(1)=1$ and $n_{k+1}(2)=0$. The other axes get the code 0. Then $y=1 1 0$ and $z(1)=0$, which is (3) with $a=2$.

*Case 3: $n_0=0^d$ and $d\ge4$.* Put $m_k=2$. The axis $k+3$ is different from $k,k+1,k+2$. By (F) choose $m_{k+3}$ with $n_{k+3}(1)=0$, and give the remaining axes the code 0. (G) in its first form with $i=k+2$ allows $n_{k+2}(1)=0$ together with either value of $n_{k+2}(2)$. Then (G) with $i=k+1$ allows $n_{k+1}(1)=1$ together with either value of $n_{k+1}(2)$. All these choices lead to the same $n_1$, hence to one $E_1$. Choose $n_{k+2}(2)=0$ and $n_{k+1}(2)=1$. Then $y=0 1 1$ and $z(2)=0$, which is (3) with $a=0$.

By Section 3 the strategy fails. Strategies of fewer ticks can be extended to three ticks, so they fail as well.

### 5.5 Two ticks never suffice for $d\ge3$

By (F) choose $m_{k+1},m_{k+2}\in\lbrace0,1\rbrace$ with $n_{k+1}(1)=1$ and $n_{k+2}(1)=0$. On axis $k$ the codes 0, 1, 2 have the second readings $1$, $1+1\cdot0=1$ and $1$. Two of these three codes have the same first reading. The two private words with these two codes on axis $k$, and equal codes elsewhere, lead to the same $n_1$ and the same $E_1$. All their readings at times 0 and 1 agree.

Sections 5.1, 5.3, 5.4 and 5.5 give Theorem B(1). Sections 5.2 and 5.4 give B(2). Sections 5.1 and 5.4 give B(3). ∎

## 6. Constant flux: proof of Theorem C(1)

$\Phi_E$ is a bijection of a finite set. So every orbit is periodic and can be extended to all $t\in\mathbb Z$. For functions $s$ of time let $(Ts)(t)=s(t+1)$ and $D=T+T^{-1}$. Then (1) becomes

$$
Dn_k=g_k+E_k\qquad\text{on }\mathbb Z\text{, for every axis }k. \tag{4}
$$

Three consecutive values of $w_a$ add up to $0+1+1=0$, so

$$
Dw_a=w_a. \tag{5}
$$

*The third condition.* Suppose that the first two conditions in (2) hold for $k$ and $a$. By Lemma 1 the codes 2 and $c_a$ read $w_a$. The other cyclic codes $c_b$ read 0 at $t\equiv b$, where $w_a$ is 1. So $m_k\in\lbrace2,c_a\rbrace$ is equivalent to $g_k=w_a$, and by (4) to

$$
n_k(t+1)+n_k(t-1)=w_a(t)+E_k\quad\text{for all }t .
$$

All three conditions are therefore conditions on the public orbit alone. States with the same public orbit have the same set $A(s)$.

*The class of $s$.* Let $s'$ have the same output as $s$ for all $t\ge0$. By periodicity this holds for all $t\in\mathbb Z$, and the readings agree at all times. By Lemma 1 with $W=\mathbb Z$ the private words differ only on axes where the codes are 2 and $c_a$ and (3) holds for all $t$. These axes belong to $A(s)$. Conversely, on each axis of $A(s)$ the codes 2 and $c_a$ can be exchanged without changing any reading, by the last statement of Lemma 1. The exchanges on different axes do not influence each other, because the public orbit stays the same. So the class of $s$ has $2^{\lvert A(s)\rvert}$ elements.

*No neighbours.* Let $k$ and $k+1$ belong to $A(s)$, with $a$ and $a'$. From $n_{k+1}=w_a$, (4) and (5) we get $g_{k+1}=w_a+E_{k+1}$. The third condition for $k+1$ gives $g_{k+1}=w_{a'}$. So $w_{a'}=w_a+E_{k+1}$. Since $1+w_a$ is 1 only at one residue and $w_{a'}$ is 1 at two, $E_{k+1}=0$ and $a'=a$. The first condition for $k+1$ gives $n_{k+2}=w_a$, which is 1 at $t\equiv a-1$. This contradicts the second condition for $k$. ∎

## 7. The count for $d=3$: proof of Theorem C(2)

By C(1) no two axes of $A(s)$ are neighbours. For $d=3$ all axes are neighbours, so $\lvert A(s)\rvert\le1$ and the number of classes is 4096 minus the number of classes with two elements. Call these *pairs*. A pair has a well-defined axis $k$ and phase $a$. $\Phi_E$ maps the pairs with $(k,a)$ bijectively to the pairs with $(k,a-1)$, because time is shifted by one. Rotating the axes rotates $E$. So

$$
\text{number of pairs}=3\sum_{k}N(E_k,E_{k+1},E_{k+2}), \tag{6}
$$

where $N(E_0,E_1,E_2)$ is the number of pairs with $k=0$ and $a=0$ under the flux $(E_0,E_1,E_2)$. The result will be

| $E_0E_1E_2$ | 000 | 001 | 100 | 101 | 010 | 011 | 110 | 111 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $N$ | 7 | 3 | 4 | 0 | 3 | 3 | 0 | 0 |

For $E=000$ this gives $3(7+7+7)=63$ pairs. For $E=100$ it gives $3(4+3+3)=30$, from the arguments 100, 001 and 010. For $E=110$ it gives $3(0+0+3)=9$, from 110, 101 and 011. For $E=111$ it gives 0. So there are 4033, 4066, 4087 and 4096 classes.

*The equations for $N$.* Write $w=w_0$, $x=n_0$ and $s=n_2$ as functions of time. By (2) $n_1=w$. "Class $i$" means the times $t\equiv i\pmod3$. A pair is given by $x$, $s$ and the codes $m_1,m_2$ at time 0, with $s=0$ on class 2 and

$$
Dx=w+E_0,\qquad g_1=w+E_1,\qquad Ds=g_2+E_2 .
$$

These are (4) for the axes 0, 1, 2. In the first, $g_0=w$. In the second, $Dw=w$ was used. The gate of axis 1 uses $(s,x)$ and the gate of axis 2 uses $(x,w)$.

*Axis 0.* By (5) $x=w+h$ with $Dh=E_0$, that is, $h(t+2)=h(t)+E_0$. There are four solutions $h$. If $E_0=0$, $h$ has period 1 or 2, and it is constant on a class only if it is constant. If $E_0=1$, then $h(t+6)=h(t)+1$, and $h$ is constant on no class.

*Axis 2.* Let $t$ run through class 0. As $s$ vanishes on class 2, the equation $Ds=g_2+E_2$ at $t$, $t+1$, $t+2$ reads

$$
s(t+1)=g_2(t)+E_2,\qquad s(t)=g_2(t+1)+E_2,\qquad s(t+3)+s(t+1)=g_2(t+2)+E_2 . \tag{7}
$$

So $s$ is determined by $g_2$, which depends only on $m_2$, $x$ and $w$. Such an $s$ exists if and only if

$$
g_2(t)+g_2(t+2)+g_2(t+4)=E_2\qquad\text{for all }t\text{ in class }0. \tag{8}
$$

Let $\mathcal M(E_0,E_2)$ be the number of pairs $(x,m_2)$ that satisfy (8).

- $m_2=2$. Then $g_2=x=w+h$. The three times lie in the classes 0, 2, 1, so the values of $w$ add up to 0. The values of $h$ add up to $h(t)+E_0$. If $E_0=0$, $h$ must be the constant $E_2$. This is one solution. If $E_0=1$ there is none.
- $m_2=c_i$. Among the three times there is one in each class. The sum in (8) is $0+1+(1+xw)=xw$, taken at the time in class $i+2$. As $t$ runs through class 0, this time runs through all of class $i+2$. So (8) says that $xw=E_2$ on class $i+2$. For $i=1$ this is class 0, where $w=0$. All four $x$ are solutions if $E_2=0$, and none if $E_2=1$. For $i=0$ and $i=2$ it is class 2 and class 1, where $w=1$ and $x=1+h$. So $h=1+E_2$ on this class. If $E_0=0$ this gives one $h$ for each $i$, and if $E_0=1$ none.

So $\mathcal M(0,0)=1+4+2=7$, $\mathcal M(0,1)=1+0+2=3$, $\mathcal M(1,0)=0+4+0=4$ and $\mathcal M(1,1)=0$.

*Axis 1 with $E_1=0$.* We need $g_1=w$. The code 2 would give $s=w$, which is 1 on class 2, where $s=0$. A cyclic code must read 0 on class 0 only, so it is $c_0$. It reads 0 on class 0, 1 on class 1 and $1+sx=1$ on class 2. So $m_1$ is unique, and $N(E_0,0,E_2)=\mathcal M(E_0,E_2)$.

*Axis 1 with $E_1=1$.* We need $g_1=1+w$, that is, the readings 1, 0, 0 on the classes 0, 1, 2. The code $c_0$ reads 0 on class 0 and $c_1$ reads 1 on class 2. So $m_1$ is 2 or $c_2$. The code 2 requires $s=1+w$. The code $c_2$ reads 0 on class 2 and 1 on class 0, and it requires $1+sx=0$ on class 1. These are two disjoint cases.

*(I) $m_1=2$, so $s$ is 1 on class 0 and 0 on the classes 1 and 2.* By (7) $g_2$ is $E_2$ on class 0 and $1+E_2$ on class 1, and by (8) it is $1+E_2$ on class 2. So $g_2=w+E_2$. If $m_2=2$, then $x=w+E_2$, so $h$ is the constant $E_2$. This is one solution if $E_0=0$ and none if $E_0=1$. If $m_2$ is cyclic and $E_2=0$, then $g_2=w$ forces $c_0$ and $1+xw=1$ on class 2, so $x=0$ and $h=1$ there. If $m_2$ is cyclic and $E_2=1$, then $g_2=1+w$ forces $c_2$ and $1+xw=0$ on class 1, so $x=1$ and $h=0$ there. In both cases there is one $h$ if $E_0=0$ and none if $E_0=1$. So case (I) contributes 2 if $E_0=0$ and 0 if $E_0=1$, for each $E_2$.

*(II) $m_1=c_2$ and $s=x=1$ on class 1.* From $x=1+h$ on class 1 we get $h=0$ on class 1. This is impossible if $E_0=1$. If $E_0=0$, then $h=0$ and $x=w$. By (7) $s=1$ on class 1 means $g_2=1+E_2$ on class 0.

- $m_2=2$. By the first bullet above $h=E_2$, so $E_2=0$. But $g_2=w=0\ne1$ on class 0.
- $m_2=c_0$. By the second bullet $0=h=1+E_2$, so $E_2=1$. And $g_2=0=1+E_2$ on class 0. This is a solution.
- $m_2=c_1$. By the second bullet $E_2=0$. On class 0 the code $c_1$ reads $1+xw=1=1+E_2$. This is a solution.
- $m_2=c_2$. By the second bullet $E_2=1$. But $c_2$ reads $1\ne1+E_2$ on class 0.

So case (II) contributes 1 if $E_0=0$ and 0 if $E_0=1$, for each $E_2$.

Together $N(0,1,E_2)=3$ and $N(1,1,E_2)=0$. This completes the table. ∎

## 8. When a constant flux suffices: proof of Theorem C(3)

### 8.1 For $E\ne1^d$ there are two states with one output

Choose $k$ with $E_k=0$ and let $w=w_0$. Put

$$
n_{k+1}=w,\qquad n_i=1+w\quad(i\ne k+1),\qquad m_i=\begin{cases}2&E_i=1\\c_0&E_i=0\end{cases}\quad(i\ne k),\qquad m_k\in\lbrace2,c_0\rbrace .
$$

By (5) $Dw=w$ and $D(1+w)=w$. So (4) requires $g_i=w+E_i$ for all $i$.

- $i=k$. Here $E_k=0$. The code 2 reads $n_{k+1}=w$. The code $c_0$ reads 0 on class 0, 1 on class 1 and $1+n_{k+1}n_{k+2}=1$ on class 2, because $n_{k+2}=1+w$ is 0 there. Note that $k+2\ne k+1$.
- $i\ne k$, $E_i=1$. The code 2 reads $n_{i+1}=1+w$, because $i+1\ne k+1$.
- $i\ne k$, $E_i=0$. The code $c_0$ reads 0 on class 0, 1 on class 1 and $1+n_{i+1}n_{i+2}=1$ on class 2, because $n_{i+1}=1+w$ is 0 there.

So this is an orbit under the flux $E$. The two choices of $m_k$ give two different states with the same output at all times.

### 8.2 For $E=1^d$ every set $A(s)$ is empty

Put $Q=1+T^2+T^{-2}$. Modulo 2 we have $QD=T^3+T^{-3}$, $Q$ maps the constant 1 to 1, and $Qw_a=0$, because $t$, $t+2$, $t-2$ lie in three different classes and $0+1+1=0$.

Call a function $s:\mathbb Z\to\mathbb F_2$ *good* if it has a period $3\cdot2^m$ with $m\ge1$ and if for all $r\ge0$ and all classes $c$ modulo 3 the function $Q^rs$ is not constant on $c$.

Suppose that $A(s)$ is not empty. After a rotation of the axes and a shift of time, axis 0 belongs to it with $a=0$. So $n_1=w$ with $w=w_0$, $n_2=0$ on class 2 and $g_0=w$. By (4) $Dn_0=w+1$.

*$n_0$ is good.* By (5) $n_0=w+h$ with $Dh=1$, that is, $h(t+2)=h(t)+1$. So $h$ has period 4 and $n_0$ has period 12. Next, $Qh=h+(h+1)+(h+1)=h$ and $Qw=0$, so $Q^rn_0=h$ for $r\ge1$. On a class $w$ is constant and $h$ is not, because $h(t+6)=h(t)+1$. So no $Q^rn_0$ is constant on a class.

*Claim. Let $2\le i\le d-1$, let $n_{i+1}$ be good, and let $n_{i+2}$ have a period $3\cdot2^m$ with $m\ge1$. Then $n_i$ is good.*

*Period.* The codes repeat after 3 ticks, so $g_i$ has a period $P=3\cdot2^m$ with $m\ge1$. By (4) $(T^2+1)n_i=T(g_i+1)$. As $P$ is even, $T^2+1$ divides $T^P+1$, so $(T^P+1)n_i=KT(g_i+1)$ for a polynomial $K$ in $T$. Applying $T^P+1$ once more gives $(T^{2P}+1)n_i=(T^P+1)^2n_i=0$. So $n_i$ has the period $2P$.

*Not constant on a class.* Suppose that $Q^rn_i$ is constant on a class $c$. The operators $T^3$ and $T^{-3}$ map $c$ to itself. So on $c$

$$
0=(T^3+T^{-3})Q^rn_i=Q^{r+1}Dn_i=Q^{r+1}(g_i+1)=Q^{r+1}g_i+1 .
$$

So $Q^{r+1}g_i=1$ on $c$. If $m_i=2$, then $g_i=n_{i+1}$, and this contradicts the goodness of $n_{i+1}$.

Let $m_i=c_e$. Then $g_i$ is 0 on class $e$, 1 on class $e+1$, and $v=1+n_{i+1}n_{i+2}$ on class $e+2$. Write $Q^{r+1}=A_0+A_1+A_2$, where $A_l$ collects the monomials $T^m$ with $m\equiv l\pmod3$. Let $q_l\in\mathbb F_2$ be the number of monomials in $A_l$ modulo 2. Substituting $T=1$ gives $q_0+q_1+q_2=1$. Substituting an element $\omega\in\mathbb F_4$ of order 3 gives $q_0+q_1\omega+q_2\omega^2=(1+\omega^2+\omega)^{r+1}=0$. The only linear relation between $1,\omega,\omega^2$ over $\mathbb F_2$ is $1+\omega+\omega^2=0$, so $q_0=q_1=q_2$, and all of them are 1.

Let $t\in c$ and $l\equiv e+2-c$. The value of $Q^{r+1}g_i$ at $t$ is 0 from the terms in class $e$, plus 1 from the terms in class $e+1$, because there are an odd number of them, plus $(A_lv)(t)$. So

$$
Q^{r+1}g_i=1+A_lv\qquad\text{on }c, \tag{9}
$$

and $A_lv=0$ on $c$. Let $S=T^3$ and write $A_l=T^lB(S)$ with a Laurent polynomial $B$ and $B(1)=q_l=1$. On class $e+2$ the function $v$ has a period $3\cdot2^m$. So $S^{2^m}$ acts as the identity on it and $(S+1)^{2^m}=S^{2^m}+1$ as 0. Since $B(1)=1$, $B(S)=1+(S+1)C(S)$ with a Laurent polynomial $C$. So $B(S)$ is 1 plus a nilpotent operator, and it is invertible. From $B(S)v=0$ on class $e+2$ we get $v=0$ there. But $v=1+n_{i+1}n_{i+2}$, so $n_{i+1}=1$ on class $e+2$. This contradicts the goodness of $n_{i+1}$ with $r=0$. The claim is proved.

*Conclusion.* Apply the claim for $i=d-1,d-2,\dots,2$. The start is possible, because $n_d=n_0$ is good and $n_{d+1}=n_1=w$ has the period 6. For smaller $i$ the functions $n_{i+1}$ and $n_{i+2}$ are good by the steps before. The result is that $n_2$ is good. For $d=2$ this is immediate, because $n_2=n_0$. But $n_2=0$ on class 2. This is a contradiction, so $A(s)=\emptyset$ for all $s$, and by C(1) all states are distinguishable.

### 8.3 Maps that commute with one $\Phi_E$

Let $\alpha$ preserve $(p,n)$ and commute with $\Phi_E$. Then $s$ and $\alpha(s)$ have the same output at all times under the constant flux $E$. For $E=1^d$ it follows that $\alpha$ is the identity. For $E\ne1^d$ let $\alpha$ exchange, in every state $s$, the codes 2 and $c_a$ on every axis of $A(s)$, where $a$ is the phase of this axis, and leave everything else unchanged. The public orbit does not change. After one tick the axis belongs to $A(\Phi_E(s))$ with the phase $a-1$, and $R$ maps $c_a$ to $c_{a-1}$ and 2 to 2. So $\alpha$ commutes with $\Phi_E$. By Section 8.1 it is not the identity. ∎

## 9. Random masks: proof of Theorem D

*Part 1.* For $(n_{k+1},n_{k+2})=(0,0)$ or $(0,1)$ the four codes read 0, 1, 0, 1. For $(1,1)$ they read 0, 1, 1, 0. For $(1,0)$ they read 0, 1, 1, 1. So both values are taken twice, except on the $b$ axes with $(n_{k+1},n_{k+2})=(1,0)$, where 0 is taken once and 1 three times. The codes on different axes are chosen independently, so the multiplicity of a value $v\in V$ is the product over the axes. If $i$ of the $b$ special axes have $v_k=0$, it is $2^{d-b}3^{b-i}$, and there are $2^{d-b}\binom bi$ such values $v$. All multiplicities are positive.

From $(p,n,u)$ a tick with mask $\Delta$ leads to $(n,n',R(u+\Delta))$, and $\Delta\mapsto R(u+\Delta)$ is a bijection onto the private words. The next public word is $n+F(n',R(u+\Delta))+E'$. Adding a constant does not change multiplicities. For $d=3$ a cyclic word that is not constant contains exactly one block 10. This gives the multiplicities $2^2\cdot3=12$ and $2^2=4$, four times each. A constant word contains none and gives $2^3=8$ eight times.

*Part 2.* Let $H_t$ stand for the public past at time $t$, that is, $p,n_0,\dots,n_t$ and the auxiliary randomness. Let $t\ge1$. Then $u_t=R(u_{t-1}+\Delta_{t-1})$. The data $H_t,u_0,\dots,u_{t-1}$ are functions of the initial state, the auxiliary randomness and $\Delta_0,\dots,\Delta_{t-2}$. The mask $\Delta_{t-1}$ is uniform and independent of all of these. So $u_t$ is uniform and independent of $(H_t,u_0,\dots,u_{t-1})$.

Given $H_t$, the public word $n_{t+1}$ is $F(n_t,u_t)$ plus a known word. By part 1 its bits are independent. The bit on a special axis has the entropy $H(1/4)$, and every other bit has the entropy 1. So its conditional entropy is $(d-b)+bH(1/4)=\ell(n_t)$, with $b=b(n_t)$.

Since $n_{t+1}$ is a function of $H_t$ and $u_t$, the information that $n_{t+1}$ carries about $u_t$ given $H_t$ is also $\ell(n_t)$. The past $H_t$ alone carries none. The later record is a function of $H_{t+1},u_{t+1},u_{t+2},\dots$, and the last words are independent of $(H_{t+1},u_t)$. So the later record adds nothing about $u_t$.

More is true. Given $H_0$ and $u_0$, the words $u_1,\dots,u_T$ are independent and uniform. A given record occurs exactly if every $F(n_t,u_t)$ has the value that the record prescribes. So given the record, the words $u_1,\dots,u_T$ are still independent, and each $u_t$ is uniform on the set of words $u$ with $F(n_t,u)$ equal to the observed value.

For the whole history, the public words $n_1,\dots,n_{T+1}$ are functions of $H_0$, $u_0$ and $\Delta_0,\dots,\Delta_{T-1}$. By the chain rule the information they carry about $(u_0,\Delta_0,\dots,\Delta_{T-1})$ given $H_0$ is their conditional entropy given $H_0$, which is the conditional entropy of $n_1$ given $H_0$ plus the sum of the expected values of $\ell(n_t)$ for $1\le t\le T$.

*Part 3.* Fix the schedule. For $t\ge1$ the pairs $(n_{t-1},n_t)$ form a Markov chain on $V\times V$. In one step $(p,n)$ goes to $(n,p+F(n,u)+E_t)$ with $u$ uniform. For each $u$ this map is a bijection of $V\times V$, so the uniform law is preserved. By part 1 every value of $F(n,\cdot)$ has probability at least $4^{-d}$. So two steps lead from any pair to any given pair with probability at least $4^{-2d}$. There are $4^d$ pairs. By Doeblin's argument the total variation distance to the uniform law shrinks at least by the factor $1-4^d4^{-2d}=1-4^{-d}$ in every two steps. So the law of $n_t$ tends to the uniform law. Under it each axis is special with probability $1/4$, the expected value of $b$ is $d/4$, and the expected value of $\ell$ is

$$
d-\frac d4\bigl(1-H(1/4)\bigr)=\frac{d(3+H(1/4))}4 .
$$

∎

**A word is not a mask.** The values above are the information about the private word $u_t$, or about the whole private history per tick. A single mask is better hidden. It satisfies $\Delta_t=u_t+R^{-1}u_{t+1}$, and for $t\ge1$, by part 2, the record leaves both words uniform on known sets, independently of each other. In the stationary regime $n_t$ and $n_{t+1}$ are independent and uniform. On each axis the remaining entropy of the mask depends on the two readings and on the four bits $n_{k+1},n_{k+2}$ at the times $t$ and $t+1$. Averaging over them gives the information about one mask as $(214-93\log_23)/256$ bits per axis. For $d=3$ this is 0.7805 of 6 bits. The average was evaluated by the program, in exact arithmetic.

## 10. The cube: proof of Theorem E

Let $i\in\lbrace0,\dots,7\rbrace$ number the corners of the cube in binary. By equation (38.54.1) the flux into cell $i$ is the sum of the public words $n$ of the cells $i\oplus1$, $i\oplus2$, $i\oplus4$ after the coordinate permutations $(n_1,n_0,n_2)$, $(n_0,n_2,n_1)$ and $(n_2,n_0,n_1)$. If all cells have the same $n$, the flux is

$$
E=(n_0+n_1+n_2, n_2, n_2)
$$

for every cell. All cells start with $(p,n)=(000,010)$ and codes $(1,1,2)$ or $(2,1,2)$. The following table shows one period. On axis 0 the first entry is for the code sequence 1, 3, 0 and the second for the code 2.

| $t$ | $n_{t-1}$ | $n_t$ | $E$ | reading of axis 0 | axis 1 (codes 1, 3, 0) | axis 2 (code 2, reads $n_0$) | $n_{t+1}$ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 000 | 010 | 100 | 1 or $n_1=1$ | 1 | 0 | 010 |
| 1 | 010 | 010 | 100 | $1+n_1n_2=1$ or $n_1=1$ | $1+n_2n_0=1$ | 0 | 000 |
| 2 | 010 | 000 | 000 | 0 or $n_1=0$ | 0 | 0 | 010 |

After 3 ticks the public pair is $(000,010)$ again, and $R^3=1$. In every row the two codes on axis 0 read the same bit. So all cells have the public words of the table, for each of the $2^8$ choices. ∎

## 11. Literature and what is new

- E. F. Moore, *Gedanken-experiments on sequential machines*, in Automata Studies, Annals of Mathematics Studies 34, Princeton University Press, 1956, 129–153, [doi:10.1515/9781400882618-006](https://doi.org/10.1515/9781400882618-006). Indistinguishable states, minimal machines and experiments that identify the state.
- D. Lee and M. Yannakakis, *Testing finite-state machines: state identification and verification*, IEEE Trans. Comput. 43 (1994), 306–320, [doi:10.1109/12.272431](https://doi.org/10.1109/12.272431). Preset and adaptive distinguishing sequences for general machines. Theorem B is a question of this type for one family of machines.
- D. Cheng and H. Qi, *Controllability and observability of Boolean control networks*, Automatica 45 (2009), 1659–1667, [doi:10.1016/j.automatica.2009.03.006](https://doi.org/10.1016/j.automatica.2009.03.006); E. Fornasini and M. E. Valcher, *Observability, reconstructibility and state observers of Boolean control networks*, IEEE Trans. Automat. Control 58 (2013), 1390–1401, [doi:10.1109/TAC.2012.2231592](https://doi.org/10.1109/TAC.2012.2231592); K. Zhang and L. Zhang, *Observability of Boolean control networks: a unified approach based on finite automata*, IEEE Trans. Automat. Control 61 (2016), 2733–2738, [doi:10.1109/TAC.2015.2501365](https://doi.org/10.1109/TAC.2015.2501365). General theory and algorithms for observability of networks of Boolean gates with inputs. The ring cell is such a network.
- H. Feistel, *Cryptography and computer privacy*, Scientific American 228 (1973), no. 5, 15–23, [doi:10.1038/scientificamerican0573-15](https://doi.org/10.1038/scientificamerican0573-15); T. Toffoli and N. Margolus, *Invertible cellular automata: a review*, Physica D 45 (1990), 229–253, [doi:10.1016/0167-2789(90)90185-R](https://doi.org/10.1016/0167-2789(90)90185-R). The invertible step $(p,n)\mapsto(n,p+F(n))$.

Known are the notions of Section 2, the reduction of a machine by its indistinguishable states behind Theorem A(1), the chain rule for entropy and Doeblin's contraction argument in Theorem D, and partition refinement, which the program uses. The statements about the ring cell itself were not found in the literature: the numbers of ticks and explicit flux words in Theorem B, the description of the classes, the counts and the criterion $E=1^d$ in Theorem C, the multiplicities in Theorem D, and the example in Theorem E. The search was limited, and no priority is claimed.

Not settled here are the following points.

- For which $n$ and $d\ge4$ do four preset ticks suffice? The program finds that they do for all $n$ if $d=4$. For $d=5$ they do not exactly for the rotations of 10000, 11000 and 11100.
- Is there a closed formula for the number of classes under constant flux for $d\ge4$?
- From which world states of the cube can the private word of a cell be found from the paths of its neighbours?

## 12. Finite checks

The proofs above do not use a computer, except for the averaged value for a single mask in Section 9. The program tests the statements directly on the definition of the cell in Section 2. It needs only the Python standard library and reads no files. Entropies are computed exactly in the form $x-y\log_23$ with rational $x,y$. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/feistel-cell-private-word-observability.py
```

It prints one line per check and ends with `40 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 11 seconds of processor time.

| Statement | Range checked |
| --- | --- |
| Theorem A | All pairs of private words for all $n$ with $d=2,3$. For $d=3$, 13952 pairs separate after one tick and 2176 after two. Part 1 for all 1728 machines with $V=\mathbb Z/2$ and three private states |
| Theorem B, lower bounds | $d=2,3$: all strategies. $d=4,5$: no adaptive strategy of 3 ticks, one $n$ from each rotation class |
| Theorem B, upper bounds | The words $(p,0,n,\ast)$ for $d=2,3$ and $(p,0,n,0,\ast)$ for $2\le d\le6$, and the adaptive strategy of Section 5.2 for $2\le d\le6$, all $n$ |
| Theorem C(1) | Complete partition into classes for $d=2,3,4$ and all $E$, compared with $A(s)$ for every state. For $d=3$, $E=000$ the first two conditions of (2) alone hold on a wrong axis for 102 states |
| Theorem C(2) | Class numbers and the number of pairs for each $E$, $k$ and $a$ |
| Theorem C(3) | The pair of Section 8.1 for $2\le d\le7$ and all $E\ne1^d$. No axis in any $A(s)$ for $E=1^d$, $2\le d\le6$ |
| Theorem D | Multiplicities for all states with $d=3$ and all $n$ with $d\le6$. Exact entropies for $d\le6$. The law of the private history given the record for $d=2$ (four ticks) and $d=3$ (two ticks), with one flux rule each that depends on the public past |
| Theorem E | All 256 world states |

The following results were computed only. They are not proved here.

- For $d=2$ the least numbers of ticks are 3, 4, 4, 2 for $n=00,01,10,11$, with preset and with adaptive flux.
- With preset flux 4 ticks suffice for all $n$ if $d=4$. For $d=5$ the least number is 5 for the rotations of 10000, 11000, 11100 and 4 for the other $n$. If $n=10000$, the best preset word of 4 ticks separates 1022 of the 1024 private words.
- For $d=3$ the public words of the first 12, 15, 15, 12 ticks already separate all distinguishable states if $E$ has 0, 1, 2, 3 ones.
- The numbers of classes for $d=2$ are 250, 253, 253, 256 for $E=00,01,10,11$. For $d=4$ they are 64426 (0000), 65110 (1000), 65422 (1100), 65347 (1010), 65494 (1110), 65536 (1111), and the same for rotations of these words. For $d=4$ and $E=0000$ there are classes with four elements.

The checks do not cover larger $d$, infinite horizons for random masks, or the long-run limit in Theorem D(3), of which only the invariant law and the mean value are computed.
