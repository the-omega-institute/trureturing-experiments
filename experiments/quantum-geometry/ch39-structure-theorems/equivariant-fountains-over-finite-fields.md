# Six-beat fountains and symmetry: why three beats in, three beats out cannot treat the three axes alike

Section 39.18.1 of the book *Geometric Intuition for Quantum Computing* defines a reversible map on 4096 pairs of six-bit words, the "fountain" $\mathcal F_{4096}$. A single excitation runs three beats in the inner layer, passes the resting word $42$, runs three beats in the outer layer and returns. The rule that decides when it passes reads the axes in the order $z,y,x$, so it prefers one axis. This note asks whether that preference can be avoided while every loop keeps three beats inside and three outside. It cannot. If the fountain is to commute with the cyclic exchange of the three axes and all its 21 loops are to have six beats, then on two of these loops the excitation must pass $42$ at every beat, six times per loop instead of twice. The reason is that on these two loops turning the axes is the same as turning the phase. On the other 19 loops the three-in, three-out pattern can be kept, even with full symmetry under all six axis permutations, and an explicit rule is given. The general law covers every finite field and every group of symmetries: over $\mathbb F_q^n$ a fountain that crosses once per turn on every fibre and commutes with the cyclic exchange of the $n$ axes exists exactly when $\gcd(n,q-1)=1$.

## 1. The question

The section writes a six-bit word $w\in\lbrace0,\dots,63\rbrace$ in base 4 as $w=q_x+4q_y+16q_z$ and uses the offsets $\delta_i=q_i\oplus2$ from the word $42=(2,2,2)_4$, where $\oplus$ is bitwise XOR. Three maps act on words.

- The three-phase rotation $\mathcal R_\omega$ changes every offset by $0\mapsto0$, $1\mapsto2\mapsto3\mapsto1$. It fixes $42$ only.
- The cyclic axis exchange is $\mathcal C_{XYZ}(q_x,q_y,q_z)=(q_z,q_x,q_y)$.
- The Klein flip $\neg_{\mathcal K}$ exchanges the digits $0\leftrightarrow3$ and fixes $1$ and $2$. It satisfies $\neg_{\mathcal K}\mathcal R_\omega=\mathcal R_\omega^{-1}\neg_{\mathcal K}$.

The leading relative digit $\ell_{42}(w)$ is the first nonzero entry of $(\delta_z,\delta_y,\delta_x)$. The state $h=64w_{\rm out}+w_{\rm in}$ is a pair of an outer and an inner word. Formula (39.18.2) defines $\mathcal F_{4096}$ as follows. The pair $(42,42)$ is fixed. If neither word is $42$, both are rotated by $\mathcal R_\omega$. If exactly one word $u$ differs from $42$, it is rotated, and it also changes its layer when $\ell_{42}(u)=3$. The section finds that the map is a bijection with one fixed state, 21 cycles of length 6 and 1323 cycles of length 3. The 21 cycles have the form

$$
(42,u_1)\to(42,u_2)\to(42,u_3)\to(u_1,42)\to(u_2,42)\to(u_3,42)\to(42,u_1).
$$

It reads a change of layer as a passage through the throat $42$. That reading is a model. The statements of this note concern only the permutation.

The section also shows that $42$ is the only word fixed by all three maps $\neg_{\mathcal K}$, $\mathcal C_{XYZ}$ and $\mathcal R_\omega$. So the resting point is as symmetric as possible. The fountain around it is not, because its crossing rule looks at the $z$ axis first. This raises four questions.

1. Which maps have the same form as $\mathcal F_{4096}$, and which choice is free?
2. Is there a choice that commutes with $\mathcal C_{XYZ}$ and keeps the pattern "three beats inside, three beats outside" on every loop?
3. What decides this for another number of axes, another field and another group of symmetries?
4. The Klein flip reverses the rotation $\mathcal R_\omega$. Does it reverse the fountain?

The formulas quoted here are those of the English and Chinese editions at commit [`a30b1708`](https://github.com/the-omega-institute/trureturing-books/tree/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry).

## 2. Definitions

**Space, rotation, fibres.** Let $q$ be a prime power, $n\ge1$ and $V=\mathbb F_q^n$. Fix a generator $\gamma$ of the cyclic group $\mathbb F_q^\times$ and put $R(u)=\gamma u$. The *fibre* of $u\ne0$ is $\mathbb F_q^\times u=\lbrace\gamma^ju:0\le j<q-1\rbrace$. It has $q-1$ elements and is the $R$-orbit of $u$. The fibres are the lines through $0$ without the point $0$. They partition $V\setminus\lbrace0\rbrace$, and there are $N=(q^n-1)/(q-1)$ of them. $\mathcal P$ is the set of fibres.

**Fountains.** A *fountain* is a bijection $\Phi$ of $V\times V$ with the following three properties.

- (F0) $\Phi(0,0)=(0,0)$.
- (F1) $\Phi(a,b)=(\gamma a,\gamma b)$ if $a\ne0$ and $b\ne0$.
- (F2) For $u\ne0$ both $\Phi(0,u)$ and $\Phi(u,0)$ lie in $\lbrace(\gamma u,0),(0,\gamma u)\rbrace$.

The first entry of a state is the outer slot and the second is the inner slot. A state with exactly one nonzero entry is a *single state*, a state with two nonzero entries is a *double state*. A step from a single state *crosses* if the vector changes its slot.

**Crossing sets.** For $A\subseteq V\setminus\lbrace0\rbrace$ let $\Phi_A$ be the map with (F0), (F1) and

$$
\Phi_A(0,u)=\begin{cases}(\gamma u,0),&u\in A,\\ (0,\gamma u),&u\notin A,\end{cases}\qquad
\Phi_A(u,0)=\begin{cases}(0,\gamma u),&u\in A,\\ (\gamma u,0),&u\notin A.\end{cases}
$$

Write a single state as $(\varepsilon,u)$ with $\varepsilon\in\mathbb Z/2$, where $\varepsilon=0$ stands for $(0,u)$ and $\varepsilon=1$ for $(u,0)$. Let $\mathbf 1_A$ be the indicator function of $A$. Then both cases read

$$
\Phi_A(\varepsilon,u)=(\varepsilon+\mathbf 1_A(u),\gamma u). \tag{2.1}
$$

**Patterns.** A *turn* is a run of $q-1$ consecutive steps from a single state. A fountain $\Phi_A$ is *single-crossing* if $\lvert A\cap F\rvert=1$ for every fibre $F$. It is *long-loop* if every single state lies on a cycle of length $2(q-1)$. For $q=4$, $n=3$ a long-loop fountain is called a *six-beat fountain*. It has 21 loops of six beats, as $\mathcal F_{4096}$ does.

**Symmetries.** Let $G$ be a group of bijections of $V$ that fix $0$ and commute with $R$. It acts on states by $g(a,b)=(ga,gb)$, the same map on both layers. $\Phi$ is *$G$-equivariant* if $g\Phi=\Phi g$ for all $g\in G$. Every $\mathbb F_q$-linear automorphism of $V$ is an admissible $g$, but $G$ need not consist of linear maps. For a bijection $g$ an *eigenvalue* is a $\lambda\in\mathbb F_q^\times$ with $g(x)=\lambda x$ for some $x\ne0$. $E(G)$ is the least common multiple of the orders of all eigenvalues of all elements of $G$. It divides $q-1$.

**The book's case.** Here $q=4$ and $n=3$. Let $\mathbb F_4=\lbrace0,1,\omega,\omega^2\rbrace$ with $\omega^2=\omega+1$, and identify the offsets $0,1,2,3$ with $0,1,\omega,\omega^2$. The offset $b_0+2b_1$ is then $b_0+b_1\omega$, so addition is XOR of offsets. The map $w\mapsto u(w)=(\delta_x,\delta_y,\delta_z)$ is a bijection from the 64 words to $\mathbb F_4^3$ that sends $42$ to $0$. Under it

- $\mathcal R_\omega$ is multiplication by $\omega$, so $R=\mathcal R_\omega$ with $\gamma=\omega$;
- $\mathcal C_{XYZ}$ is the linear map $C(u_x,u_y,u_z)=(u_z,u_x,u_y)$, because XOR with $2$ commutes with permuting the digits;
- $\neg_{\mathcal K}$ is $u\mapsto\omega u^{[2]}$, where $u^{[2]}=(u_x^2,u_y^2,u_z^2)$, because $x\mapsto\omega x^2$ sends $0,1,\omega,\omega^2$ to $0,\omega,1,\omega^2$, and in digits this is $0\leftrightarrow3$ with $1$ and $2$ fixed;
- $\ell_{42}(w)$ is the first nonzero coordinate of $u(w)$ in the order $z,y,x$.

Words and vectors are used interchangeably. For $c\in\mathbb F_4^\times$ let $A_c$ be the set of $u\ne0$ whose first nonzero coordinate in the order $z,y,x$ is $c$. Then $A_c=cA_1$.

## 3. Results

**Theorem 1 (structure).**

- (a) A map $\Phi$ with (F0), (F1), (F2) is bijective if and only if $\lbrace u\ne0:\Phi(0,u)=(\gamma u,0)\rbrace=\lbrace u\ne0:\Phi(u,0)=(0,\gamma u)\rbrace$. So $A\mapsto\Phi_A$ is a bijection from the subsets of $V\setminus\lbrace0\rbrace$ onto the fountains, and there are $2^{q^n-1}$ fountains. $\Phi_A$ and $\Phi_B$ differ on exactly $2\lvert A\mathbin\triangle B\rvert$ states.
- (b) Every double state lies on a cycle of length $q-1$, and there are $(q^n-1)^2/(q-1)$ such cycles. For a fibre $F$ the $2(q-1)$ single states with vector in $F$ form one cycle of length $2(q-1)$ if $\lvert A\cap F\rvert$ is odd and two cycles of length $q-1$ if it is even. Every turn on $F$ contains exactly $\lvert A\cap F\rvert$ crossings.
- (c) Exactly $2^{(q-2)N}$ fountains are long-loop, and exactly $(q-1)^N$ are single-crossing.

For $q=4$ a six-beat loop has $\lvert A\cap F\rvert=1$ or $3$. For $1$ it runs three beats inside and three outside, with two crossings per loop. The fountain is then called *three-in, three-out* on the fibre $F$. For $3$ it changes its slot at every beat, with six crossings per loop.

**Lemma 2.** Let $G$ be as in Section 2.

- (a) For $h\in G$, $h\Phi_Ah^{-1}=\Phi_{h(A)}$. So $\Phi_A$ is $G$-equivariant if and only if $h(A)=A$ for all $h\in G$. Every $h\in G$ permutes the fibres.
- (b) Let $K$ be a group of bijections of $V\setminus\lbrace0\rbrace$ that maps fibres onto fibres, and let $\mathcal S\subseteq\mathcal P$ contain exactly one fibre from each $K$-orbit. Write $K_p$ for the stabilizer of the fibre $p$. Then $A\mapsto(A\cap p)_{p\in\mathcal S}$ is a bijection from the $K$-invariant sets $A$ onto the families $(T_p)_{p\in\mathcal S}$ of $K_p$-invariant sets $T_p\subseteq p$. Moreover $\lvert A\cap k(p)\rvert=\lvert T_p\rvert$ for $k\in K$ and $p\in\mathcal S$.

**Theorem 3 (equivariant fountains for any symmetry group).** Let $G$ be a group of bijections of $V$ that fix $0$ and commute with $R$, and let $\mathcal S$ contain one fibre from each $G$-orbit on $\mathcal P$.

- (a) The stabilizer $G_p$ of a fibre $p$ acts on $p$ by $g(x)=\chi_p(g)x$ with a homomorphism $\chi_p:G_p\to\mathbb F_q^\times$. Its image $H_p$ is cyclic, its order $e_p$ divides $q-1$, and $e_p$ is constant on $G$-orbits. $E(G)$ is the least common multiple of the numbers $e_p$.
- (b) The $G$-equivariant fountains correspond bijectively to the families $(T_p)_{p\in\mathcal S}$ in which $T_p$ is a union of some of the $(q-1)/e_p$ cosets $H_px\subseteq p$. In particular $\lvert A\cap p\rvert$ is constant on $G$-orbits and divisible by $e_p$.
- (c) Let $k:\mathcal P\to\lbrace0,\dots,q-1\rbrace$ be constant on $G$-orbits. The number of $G$-equivariant fountains with $k(p)$ crossings per turn on every fibre $p$ is

$$
\prod_{p\in\mathcal S}\binom{(q-1)/e_p}{k(p)/e_p}
$$

  if $e_p$ divides $k(p)$ for all $p$, and $0$ otherwise.
- (d) A $G$-equivariant single-crossing fountain exists if and only if no element of $G$ has an eigenvalue other than $1$. Then there are exactly $(q-1)^{\lvert\mathcal P/G\rvert}$ of them. A $G$-equivariant long-loop fountain exists if and only if no element of $G$ has an eigenvalue of even order. Then there are exactly $\prod_{p\in\mathcal S}2^{(q-1)/e_p-1}$ of them. For $0\le k\le q-1$ a $G$-equivariant fountain with exactly $k$ crossings per turn on every fibre exists if and only if $E(G)$ divides $k$.

**Theorem 4 (linear groups).** Let $G\le GL(V)$ and $d=\gcd(\lvert G\rvert,q-1)$. Write $\operatorname{rad}(d)$ for the product of the primes dividing $d$. Then $\operatorname{rad}(d)\mid E(G)\mid d$. Consequently

- a $G$-equivariant single-crossing fountain exists if and only if $d=1$;
- a $G$-equivariant long-loop fountain exists if and only if $d$ is odd, so always when $q$ is even.

$E(G)$ can be smaller than $d$. The four diagonal matrices with entries $\pm1$ in $GL_2(\mathbb F_5)$ form a group with $E=2$ and $d=4$.

**Corollary 5 (cyclic exchange of the axes).** Let $(Cu)_i=u_{i-1}$ with indices $i\in\mathbb Z/n$, and $g_0=\gcd(n,q-1)$. Then $E(\langle C\rangle)=g_0$.

- (a) A $C$-equivariant fountain that crosses exactly once per turn on every fibre exists if and only if $\gcd(n,q-1)=1$.
- (b) For $0\le k\le q-1$ a $C$-equivariant fountain with exactly $k$ crossings per turn on every fibre exists if and only if $g_0$ divides $k$. A $C$-equivariant long-loop fountain exists if and only if $g_0$ is odd.
- (c) $C$ maps exactly $g_0$ fibres to themselves, one for each $\lambda\in\mathbb F_q$ with $\lambda^{g_0}=1$. It is the fibre of $x_\lambda=(1,\lambda,\dots,\lambda^{n-1})$, and $Cx_\lambda=\lambda^{-1}x_\lambda$. On this fibre turning the axes is the phase rotation by $\lambda^{-1}$, and the number of crossings per turn of a $C$-equivariant fountain is a multiple of the order of $\lambda$.

**Corollary 6 (other groups).**

- (a) For the group $S_n$ of all axis permutations, $n\ge2$, an equivariant single-crossing fountain exists if and only if no prime $\ell\le n$ divides $q-1$. For $q$ odd not even an equivariant long-loop fountain exists.
- (b) For the scalar group $\langle R\rangle$ and for the phase rotation $\operatorname{diag}(\gamma,1,\dots,1)$ of one axis there is no equivariant single-crossing fountain if $q>2$. The $\langle R\rangle$-equivariant fountains are the $\Phi_A$ for which $A$ is a union of whole fibres. On each fibre they cross at every beat or never.
- (c) If $\lvert G\rvert$ is a power of the characteristic of $\mathbb F_q$, for example if $G$ is generated by the shear $I+E_{12}$, then an equivariant single-crossing fountain exists.
- (d) Over $\mathbb F_4$ a group $G\le GL_n(\mathbb F_4)$ admits an equivariant single-crossing fountain if and only if $3\nmid\lvert G\rvert$. Every such group admits an equivariant long-loop fountain.

**Theorem 7 (the book's case).** Let $V=\mathbb F_4^3$, $R=\mathcal R_\omega$ and $C=\mathcal C_{XYZ}$.

- (a) $\mathcal F_{4096}=\Phi_{A_{\omega^2}}$. It is single-crossing.
- (b) There are $2^{63}$ fountains. Exactly $4^{21}$ are six-beat fountains, and exactly $3^{21}$ are single-crossing.
- (c) $\mathcal F_{4096}$ does not commute with $C$. The maps $C\mathcal F_{4096}C^{-1}$ and $\mathcal F_{4096}$ differ on exactly 40 states, and so do $\mathcal F_{4096}C$ and $C\mathcal F_{4096}$. No axis permutation except the identity maps $A_{\omega^2}$ to itself, so $\mathcal F_{4096}$ commutes with none of the other five.
- (d) $C$ maps exactly three fibres to themselves. On $p_1=\mathbb F_4^\times(1,1,1)$, the words $\lbrace0,21,63\rbrace$, it is the identity. On $h_+=\mathbb F_4^\times(1,\omega,\omega^2)$, the words $\lbrace19,52,13\rbrace$, it equals $R^{-1}$. On $h_-=\mathbb F_4^\times(1,\omega^2,\omega)$, the words $\lbrace7,28,49\rbrace$, it equals $R$. The other 18 fibres form six orbits of three.
- (e) Every $C$-equivariant fountain crosses on $h_+$ at all three phases or at none, and the same holds on $h_-$. So every $C$-equivariant six-beat fountain crosses at every beat on $h_+$ and $h_-$, and no $C$-equivariant fountain is three-in, three-out on all 21 fibres. Exactly $4^7=16384$ six-beat fountains commute with $C$. Exactly $3^7=2187$ of these are three-in, three-out on the other 19 fibres. They are the $C$-equivariant six-beat fountains with the fewest crossing vectors, which is 25. A single-crossing fountain has 21.
- (f) Among the six subgroups of the axis permutations $S_3$ the trivial group and the three groups generated by one transposition admit an equivariant single-crossing fountain, and the other two do not. The numbers are $3^{21}$ for the trivial group and $3^{13}$ for each transposition.

**Proposition 8 (reversal).** For $\mu\in\mathbb F_4^\times$ let $N_\mu(u)=\mu u^{[2]}$. So $\neg_{\mathcal K}=N_\omega$.

- (a) $N_\mu$ is an additive involution, $N_\mu RN_\mu=R^{-1}$, and $N_\mu$ commutes with no fountain.
- (b) Let $q$ and $n$ be arbitrary, and let $N$ be a bijection of $V$ with $N(0)=0$ and $N(\gamma u)=\gamma^{-1}N(u)$. Then $N\Phi_AN^{-1}=\Phi_A^{-1}$ if and only if $N(A)=\gamma A$.
- (c) $\neg_{\mathcal K}$ reverses $\Phi_A$, that is $\neg_{\mathcal K}\Phi_A\neg_{\mathcal K}=\Phi_A^{-1}$, if and only if $A$ is invariant under $u\mapsto u^{[2]}$. The map $N_\mu$ reverses $\Phi_{A_c}$ if and only if $\mu=\omega c^2$. So $\neg_{\mathcal K}$ does not reverse $\mathcal F_{4096}$. The map $N_{\omega^2}$, which exchanges the digits $1\leftrightarrow3$ and fixes $0$ and $2$, does. The set $A_1$ consists of the 21 words $43,\dots,63$ with $\ell_{42}=1$, which the section calls the ray heads. The fountain $\Phi_{A_1}$ is single-crossing and is reversed by $\neg_{\mathcal K}$.
- (d) Exactly $128$ of the $16384$ $C$-equivariant six-beat fountains are reversed by $\neg_{\mathcal K}$. Exactly $9$ of these are three-in, three-out on the 19 fibres other than $h_+$ and $h_-$.

**Proposition 9 (a fountain that treats all axes alike).** For $u=(x,y,z)\in\mathbb F_4^3$ put $s=x+y+z$ and $e=xy+yz+zx$, and let $v(u)=s$ if $s\ne0$ and $v(u)=e^2$ if $s=0$.

- (a) $v(cu)=cv(u)$ for $c\in\mathbb F_4$, $v(u^{[2]})=v(u)^2$, and $v$ does not change under axis permutations. The nonzero $u$ with $v(u)=0$ are the six vectors of $h_+\cup h_-$.
- (b) Let $A_\ast=\lbrace u\ne0:v(u)\in\lbrace0,1\rbrace\rbrace$. Then $\Phi_{A_\ast}$ is a six-beat fountain that commutes with all six axis permutations and is reversed by $\neg_{\mathcal K}$. It is three-in, three-out on 19 fibres and crosses at every beat on $h_+$ and $h_-$. By Theorem 7(e) no $C$-equivariant six-beat fountain has fewer crossing vectors.
- (c) Exactly $4^6=4096$ six-beat fountains commute with all six axis permutations. Exactly $3^6=729$ of them are three-in, three-out on the 19 fibres other than $h_+$ and $h_-$.

## 4. Proof of Theorem 1

(a) The map $(a,b)\mapsto(\gamma a,\gamma b)$ is a bijection of the set of double states. By (F0), (F1) and (F2), $\Phi$ maps $\lbrace(0,0)\rbrace$, the double states and the single states into themselves. The set of single states is finite, so $\Phi$ is bijective if and only if it is injective on single states. The image of a single state with vector $u$ has vector $\gamma u$, and $u\mapsto\gamma u$ is injective. So the only possible collisions are $\Phi(0,u)=\Phi(u,0)$. Call the two sets in the statement $A_{\rm in}$ and $A_{\rm out}$. By (F2) both images equal $(\gamma u,0)$ exactly when $u\in A_{\rm in}\setminus A_{\rm out}$, and both equal $(0,\gamma u)$ exactly when $u\in A_{\rm out}\setminus A_{\rm in}$. Hence $\Phi$ is injective if and only if $A_{\rm in}=A_{\rm out}$.

If $\Phi$ is a fountain and $A=A_{\rm in}=A_{\rm out}$, then $\Phi=\Phi_A$ by definition. Conversely $\Phi_A$ has (F0), (F1), (F2) and both its sets are $A$, so it is a fountain and determines $A$. There are $2^{q^n-1}$ subsets of $V\setminus\lbrace0\rbrace$. $\Phi_A$ and $\Phi_B$ agree on $(0,0)$ and on double states. By (2.1) they differ at $(\varepsilon,u)$ exactly when $u\in A\mathbin\triangle B$, for both values of $\varepsilon$.

(b) On a double state $\Phi_A^k(a,b)=(\gamma^ka,\gamma^kb)$, which equals $(a,b)$ if and only if $\gamma^k=1$, that is $(q-1)\mid k$. There are $(q^n-1)^2$ double states. For single states, iterating (2.1) gives

$$
\Phi_A^k(\varepsilon,u)=\Bigl(\varepsilon+\sum_{j=0}^{k-1}\mathbf 1_A(\gamma^ju),\ \gamma^ku\Bigr).
$$

This equals $(\varepsilon,u)$ if and only if $(q-1)\mid k$ and the sum is even. Any $q-1$ consecutive vectors $\gamma^ju$ run through the fibre $F$ of $u$ exactly once. So for $k=m(q-1)$ the sum is $m\lvert A\cap F\rvert$. The period of every single state over $F$ is therefore $q-1$ if $\lvert A\cap F\rvert$ is even and $2(q-1)$ if it is odd. The $2(q-1)$ single states over $F$ are permuted among themselves, so they form two cycles or one. The step from the state with vector $\gamma^ju$ crosses if and only if $\gamma^ju\in A$, so a turn contains $\lvert A\cap F\rvert$ crossings.

(c) A set $A$ is the same as a family of independent choices $A\cap F$ for $F\in\mathcal P$. By (b) the fountain is long-loop if and only if all $\lvert A\cap F\rvert$ are odd. A set with $q-1\ge1$ elements has $2^{q-2}$ subsets of odd size and $q-1$ subsets of size 1. $\square$

## 5. Proof of Lemma 2

(a) $h$ preserves $\lbrace(0,0)\rbrace$, the double states and the single states, and it commutes with $(a,b)\mapsto(\gamma a,\gamma b)$. For a single state (2.1) gives

$$
h\Phi_Ah^{-1}(\varepsilon,u)=\bigl(\varepsilon+\mathbf 1_A(h^{-1}u),\ h(\gamma h^{-1}u)\bigr)=\bigl(\varepsilon+\mathbf 1_{h(A)}(u),\ \gamma u\bigr)=\Phi_{h(A)}(\varepsilon,u).
$$

So $\Phi_A$ commutes with $h$ if and only if $\Phi_{h(A)}=\Phi_A$, and by Theorem 1(a) this means $h(A)=A$. Finally $h(\gamma^ju)=\gamma^jh(u)$, so $h$ maps the fibre of $u$ onto the fibre of $h(u)$.

(b) Let $A$ be $K$-invariant and $T_p=A\cap p$. For $k\in K$, $k(T_p)=k(A)\cap k(p)=A\cap k(p)$. For $k\in K_p$ this shows that $T_p$ is $K_p$-invariant. Every fibre has the form $k(p)$ with $p\in\mathcal S$, so $A$ is the union of the sets $k(T_p)$. Hence the map is injective, and $\lvert A\cap k(p)\rvert=\lvert T_p\rvert$.

For surjectivity take $K_p$-invariant sets $T_p\subseteq p$ and let $A$ be the union of all $k(T_p)$ with $k\in K$, $p\in\mathcal S$. It is $K$-invariant. To compute $A\cap k(p)$, note that $k'(T_{p'})$ lies in the fibre $k'(p')$. This fibre equals $k(p)$ only if $p'=p$ and $k^{-1}k'\in K_p$, and then $k'(T_p)=k(k^{-1}k'(T_p))=k(T_p)$. So $A\cap k(p)=k(T_p)$, and in particular $A\cap p=T_p$. $\square$

## 6. Proof of Theorem 3

(a) Let $g\in G_p$ and $x\in p$. Then $g(x)=cx$ for a unique $c\in\mathbb F_q^\times$. For another element $x'=\gamma^jx$ of $p$, $g(x')=\gamma^jg(x)=cx'$. So $c$ does not depend on $x$, and we put $\chi_p(g)=c$. If $\chi_p(g')=\gamma^j$, then $gg'(x)=g(\gamma^jx)=\gamma^jg(x)=\chi_p(g)\chi_p(g')x$. So $\chi_p$ is a homomorphism. Its image is a subgroup of the cyclic group $\mathbb F_q^\times$, hence cyclic of order dividing $q-1$. For $g\in G$ the stabilizer of $g(p)$ is $gG_pg^{-1}$, and for $g'\in G_p$ we have $(gg'g^{-1})(gx)=g(\chi_p(g')x)=\chi_p(g')\cdot gx$, because $g$ commutes with $R$ and hence with all scalars. So $H_{g(p)}=H_p$ and $e_{g(p)}=e_p$.

If $\lambda$ is an eigenvalue of $g$ with $g(x)=\lambda x$, then $g$ fixes the fibre $p$ of $x$ and $\lambda=\chi_p(g)\in H_p$, so the order of $\lambda$ divides $e_p$. Conversely every element of $H_p$, in particular a generator of order $e_p$, is an eigenvalue of an element of $G$. Therefore the least common multiple of the orders of the eigenvalues equals that of the $e_p$.

(b) By Lemma 2(a) the $G$-equivariant fountains are the $\Phi_A$ with $A$ invariant under $G$, and $G$ permutes the fibres. Lemma 2(b) with $K=G$ describes these sets. An element $g\in G_p$ acts on $p$ as multiplication by $\chi_p(g)$. So a subset of $p$ is $G_p$-invariant if and only if it is a union of cosets $H_px$. Each has $e_p$ elements, since $\lambda x=x$ forces $\lambda=1$, and $p$ is the disjoint union of $(q-1)/e_p$ of them.

(c) By Theorem 1(b) the number of crossings per turn on $p$ is $\lvert A\cap p\rvert$. By (b) it equals $k(p)$ on a whole orbit if and only if the chosen set on the representative is a union of $k(p)/e_p$ of the $(q-1)/e_p$ cosets.

(d) *Single-crossing.* This is the profile $k=1$. It is admissible if and only if all $e_p=1$, that is, if and only if the only eigenvalue is $1$. Then (c) gives the product of the numbers $q-1$ over $\mathcal S$.

*Long-loop.* By Theorem 1(b) every $\lvert A\cap p\rvert$ must be odd. If $e_p$ is even this is impossible on $p$. If $e_p$ is odd, a union of $m$ cosets has the odd size $me_p$ if and only if $m$ is odd, and a set of $(q-1)/e_p$ cosets has $2^{(q-1)/e_p-1}$ subsets of odd size. By (a) all $e_p$ are odd if and only if no eigenvalue has even order.

*Exactly $k$ crossings.* By (c) with a constant profile this is possible if and only if every $e_p$ divides $k$, that is, $E(G)\mid k$. $\square$

The restriction $k\le q-1$ in the last statement is needed. A turn has only $q-1$ steps, although $E(G)$ divides $2(q-1)$ as well.

## 7. Proof of Theorem 4 and of Corollaries 5 and 6

**Theorem 4.** Let $g\in G$ and $g(x)=\lambda x$ with $x\ne0$. From $g^{\lvert G\rvert}=1$ follows $\lambda^{\lvert G\rvert}=1$, and $\lambda^{q-1}=1$ holds anyway, so $\lambda^d=1$. All eigenvalue orders divide $d$, and so $E(G)\mid d$.

Let $\ell$ be a prime that divides $d$. By Cauchy's theorem $G$ contains an element $g$ of order $\ell$. Since $\ell\mid q-1$, the cyclic group $\mathbb F_q^\times$ contains $\ell$ elements $\zeta$ with $\zeta^\ell=1$, and $t^\ell-1$ is the product of the $\ell$ distinct factors $t-\zeta$. The minimal polynomial $m$ of $g$ divides $t^\ell-1$. It is not $t-1$, because $g\ne1$, so it has a root $\zeta\ne1$. Every root of the minimal polynomial is an eigenvalue: write $m=(t-\zeta)r$, choose $w\in V$ with $x=r(g)w\ne0$, which exists because $\deg r<\deg m$, and get $(g-\zeta)x=m(g)w=0$. So $g$ has an eigenvalue $\zeta\ne1$ with $\zeta^\ell=1$, which has order $\ell$. Hence $\ell\mid E(G)$, and so $\operatorname{rad}(d)\mid E(G)$.

It follows that $E(G)=1$ if and only if $d=1$, and that $E(G)$ is odd if and only if $d$ is odd. Theorem 3(d) gives the two existence statements. If $q$ is even, $q-1$ is odd and so is $d$.

For the example let $G=\lbrace\operatorname{diag}(\pm1,\pm1)\rbrace\le GL_2(\mathbb F_5)$. All its eigenvalues are $\pm1$, and $-1$ occurs. So $E(G)=2$, while $d=\gcd(4,4)=4$. $\square$

**Corollary 5.** The equation $Cx=\lambda x$ with $x\ne0$ says $x_{i-1}=\lambda x_i$ for all $i\in\mathbb Z/n$. So $x_i=\lambda^{-i}x_0$ with $x_0\ne0$, and going once around gives $\lambda^n=1$. Conversely, for $\lambda^n=1$ the vector with $x_i=\lambda^{-i}x_0$ satisfies the equation. Together with $\lambda^{q-1}=1$ the condition is $\lambda^{g_0}=1$. Replacing $\lambda$ by $\lambda^{-1}$, the fibres fixed by $C$ are those of $x_\lambda=(1,\lambda,\dots,\lambda^{n-1})$ with $\lambda^{g_0}=1$, and $Cx_\lambda=\lambda^{-1}x_\lambda$. Different $\lambda$ give different fibres, because $C$ acts on them by different scalars. (For $n=1$ there is one fibre, and $\lambda=1$.) Since $g_0\mid q-1$ there are $g_0$ such $\lambda$, and one of them has order $g_0$. So $g_0\mid E(\langle C\rangle)$. The group $\langle C\rangle$ has order $n$, so Theorem 4 gives $E(\langle C\rangle)\mid g_0$. This proves $E(\langle C\rangle)=g_0$.

Parts (a) and (b) are Theorem 3(d), with $E=1$, with $E\mid k$ and with $E$ odd. For the last statement of (c), let $p$ be the fibre of $x_\lambda$. Then $\lambda^{-1}\in H_p$, so the order of $\lambda$ divides $e_p$, and $e_p$ divides $\lvert A\cap p\rvert$ by Theorem 3(b). $\square$

**Corollary 6.** (a) The group has order $n!$, and $\gcd(n!,q-1)=1$ if and only if no prime $\ell\le n$ divides $q-1$. If $q$ is odd, $n!$ and $q-1$ are even, so $d$ is even. (b) Both groups have order $q-1$, so $d=q-1>1$ for $q>2$. For $\langle R\rangle$ every fibre is fixed and $\chi_p(R)=\gamma$, so $e_p=q-1$, and by Theorem 3(b) an invariant set contains all or nothing of each fibre. (c) The characteristic does not divide $q-1$, so $d=1$. (d) Here $q-1=3$, so $d$ is $1$ or $3$. $\square$

## 8. Proof of Theorem 7

(a) Read formula (39.18.2) in the coordinates of Section 2. $(42,42)$ is $(0,0)$ and is fixed. Pairs without the word $42$ are multiplied by $\omega$ in both layers. A pair with exactly one word $u\ne42$ goes to the pair with $\omega u$ in the other layer if $\ell_{42}(u)=3$, that is $u\in A_{\omega^2}$, and in the same layer otherwise. This is $\Phi_{A_{\omega^2}}$. For $u\ne0$ let $i$ be its first nonzero position in the order $z,y,x$. The vectors $cu$ with $c\in\mathbb F_4^\times$ have the same first nonzero position, with values $cu_i$, and exactly one $c$ gives $\omega^2$. So every fibre meets $A_{\omega^2}$ once.

(b) This is Theorem 1 with $q=4$ and $N=21$.

(c) Put $A=A_{\omega^2}$. By Lemma 2(a) and Theorem 1(a) the two maps differ on $2\lvert A\mathbin\triangle C(A)\rvert$ states. Since $C$ moves the entry $u_z$ to position $x$, $u_y$ to position $z$ and $u_x$ to position $y$, the set $C(A)$ consists of the vectors whose first nonzero coordinate in the order $x,z,y$ is $\omega^2$. Count $A\cap C(A)$ by the pair $(u_z,u_x)$.

- If both are nonzero, both must be $\omega^2$ and $u_y$ is free. This gives 4 vectors.
- If $u_z\ne0=u_x$, then $u_z=\omega^2$ and $u_y$ is free, since $u_z$ comes before $u_y$ in both orders. This gives 4 vectors.
- If $u_z=0\ne u_x$, then $u_x=\omega^2$, and the order $z,y,x$ requires $u_y\in\lbrace0,\omega^2\rbrace$. This gives 2 vectors.
- If $u_z=u_x=0$, then $u_y=\omega^2$. This gives 1 vector.

So $\lvert A\cap C(A)\rvert=11$, $\lvert A\mathbin\triangle C(A)\rvert=21+21-22=20$, and the maps differ on 40 states. $\mathcal F_{4096}C$ and $C\mathcal F_{4096}$ differ at a state $h$ exactly when $\mathcal F_{4096}$ and $C\mathcal F_{4096}C^{-1}$ differ at $C(h)$, so their number is 40 as well.

An axis permutation $\sigma$ maps $A$ to the set of vectors whose first nonzero coordinate is $\omega^2$ in the order obtained from $z,y,x$ by $\sigma$. If $\sigma$ is not the identity, the two orders differ, and there are two axes $i,j$ with $i$ before $j$ in the order $z,y,x$ and $j$ before $i$ in the other. The vector with $u_i=\omega^2$, $u_j=1$ and $0$ on the third axis lies in $A$ and not in the image.

(d) By Corollary 5(c) with $n=3$, $q=4$ and $g_0=3$, $C$ fixes the fibres of $x_1=(1,1,1)$, $x_\omega=(1,\omega,\omega^2)$ and $x_{\omega^2}=(1,\omega^2,\omega)$ and acts on them by $1$, $\omega^{-1}=\omega^2$ and $\omega$. The words follow from $q_i=\delta_i\oplus2$. For example $(1,\omega,\omega^2)$ has offsets $(1,2,3)$, digits $(3,0,1)$ and is the word $3+0+16=19$. All other $C$-orbits on fibres have three elements, because $C$ has order 3.

(e) By (d), $e_p=3$ for $h_+$ and $h_-$, and $e_p=1$ for $p_1$ and for the 18 fibres with trivial stabilizer. By Theorem 3(b) a $C$-invariant set contains all or nothing of $h_+$, and the same for $h_-$. A six-beat fountain needs an odd number of points on each fibre, so it contains all three. The single-crossing profile is not admissible there. The numbers are products over the nine $C$-orbits on fibres. On each of the seven orbits with $e_p=1$ a three-element set has 4 subsets of odd size and 3 of size 1. On $\lbrace h_+\rbrace$ and $\lbrace h_-\rbrace$ there is one choice of odd size. So there are $4^7$ six-beat fountains that commute with $C$, and $3^7$ of them have one point on each of the other 19 fibres. A $C$-equivariant six-beat fountain has at least one crossing vector on each of these 19 fibres and three on each of $h_+$ and $h_-$, in total at least $19+6=25$. Equality holds exactly for those $3^7$ fountains.

(f) By Corollary 6(d) exactly the subgroups of order 1 and 2 admit an equivariant single-crossing fountain. For the trivial group there are 21 orbits. A transposition $\tau$ has only the eigenvalue $1$, because $\lambda^2=1$ forces $\lambda=1$ in $\mathbb F_4^\times$. So the fibres fixed by $\tau$ are those of the fixed vectors. These form a plane with 15 nonzero vectors and 5 fibres. The other 16 fibres are exchanged in 8 pairs, which gives 13 orbits. Now use the count in Theorem 3(d). $\square$

## 9. Proof of Proposition 8

(a) In characteristic 2 squaring is additive. For $c\in\mathbb F_4^\times$, $N_\mu(cu)=\mu c^2u^{[2]}=c^{-1}N_\mu(u)$, because $c^3=1$. Also $N_\mu^2(u)=\mu\cdot\mu^2u^{[4]}=u$, because $\mu^3=1$ and $x^4=x$ on $\mathbb F_4$. So $N_\mu RN_\mu=R^{-1}$. On a double state $N_\mu\Phi N_\mu(a,b)=(\omega^{-1}a,\omega^{-1}b)\ne(\omega a,\omega b)$ for every fountain $\Phi$, so $N_\mu$ does not commute with $\Phi$.

(b) Both $N\Phi_AN^{-1}$ and $\Phi_A^{-1}$ fix $(0,0)$ and multiply double states by $\gamma^{-1}$. On single states (2.1) gives

$$
N\Phi_AN^{-1}(\varepsilon,u)=\bigl(\varepsilon+\mathbf 1_A(N^{-1}u),\ \gamma^{-1}u\bigr),\qquad
\Phi_A^{-1}(\varepsilon,u)=\bigl(\varepsilon+\mathbf 1_A(\gamma^{-1}u),\ \gamma^{-1}u\bigr).
$$

They agree if and only if $u\in N(A)\Leftrightarrow u\in\gamma A$ for all $u\ne0$.

(c) Here $\gamma=\omega$, and for $N_\mu$ the condition of (b) is $\mu A^{[2]}=\omega A$, where $A^{[2]}=\lbrace u^{[2]}:u\in A\rbrace$. For $\mu=\omega$ this is $A^{[2]}=A$. Squaring keeps the zero coordinates and squares the first nonzero value, so $A_c^{[2]}=A_{c^2}$. The condition for $A_c$ becomes $A_{\mu c^2}=A_{\omega c}$, that is $\mu=\omega c^{-1}=\omega c^2$. For $c=\omega^2$ this gives $\mu=\omega^5=\omega^2$. For $\mu=\omega$ it gives $c=1$. The map $x\mapsto\omega^2x^2$ sends $1,\omega,\omega^2$ to $\omega^2,\omega,1$. It exchanges the offsets $1$ and $3$, so the digits $3$ and $1$, and fixes the digits $0$ and $2$. That $A_1$ is single-crossing follows as in Theorem 7(a). The set $A_1$ is $\lbrace w:\ell_{42}(w)=1\rbrace$, which the section identifies with $\lbrace43,\dots,63\rbrace$: $q_z=3$ gives $48,\dots,63$, then $(q_z,q_y)=(2,3)$ gives $44,\dots,47$, and $(q_z,q_y,q_x)=(2,2,3)$ gives $43$.

(d) By (c) and Lemma 2(a) we count the sets $A$ that are invariant under $K=\langle C,S\rangle$ with $S(u)=u^{[2]}$ and meet every fibre in an odd number of points. $C$ and $S$ commute and have orders 3 and 2, so $K$ is cyclic of order 6. Since $S(cu)=c^2S(u)$, $K$ maps fibres onto fibres, and Lemma 2(b) applies.

*Fibres fixed by $S$.* If $S(x)=\nu x$, then $y=\nu^{-1}x$ satisfies $S(y)=\nu^{-2}\nu x=y$, so $y\in\mathbb F_2^3$. The seven nonzero vectors of $\mathbb F_2^3$ lie on different fibres. So $S$ fixes exactly these seven fibres. On the fibre of such a $y$ it acts by $cy\mapsto c^2y$, with the orbits $\lbrace y\rbrace$ and $\lbrace\omega y,\omega^2y\rbrace$.

*Fibres fixed by $C$.* These are $p_1,h_+,h_-$. Since $S(1,\omega,\omega^2)=(1,\omega^2,\omega)$, $S$ exchanges $h_+$ and $h_-$.

*Stabilizers.* A subgroup of the cyclic group $K$ is trivial or contains $C$ or $S$. So a fibre that is fixed by neither $C$ nor $S$ has trivial stabilizer. The fibre $p_1$ is fixed by both, so $7+3-1=9$ fibres are fixed by $C$ or $S$, and 12 fibres have trivial stabilizer. The orbits are as follows.

| Orbit | Stabilizer | Invariant subsets of odd size | Of size 1 |
| --- | --- | ---: | ---: |
| $\lbrace p_1\rbrace$ | $K$ | 2 | 1 |
| $\lbrace h_+,h_-\rbrace$ | $\langle C\rangle$ | 1 | 0 |
| the fibres of $(1,0,0),(0,1,0),(0,0,1)$ | $\langle S\rangle$ | 2 | 1 |
| the fibres of $(1,1,0),(0,1,1),(1,0,1)$ | $\langle S\rangle$ | 2 | 1 |
| two orbits of six fibres | trivial | 4 each | 3 each |

In the rows with $S$ in the stabilizer the odd invariant sets are $\lbrace y\rbrace$ and the whole fibre. On $h_+$ the only one is the whole fibre. The product of the third column is $2\cdot1\cdot2\cdot2\cdot4\cdot4=128$. With one point on every fibre except $h_+$ and $h_-$ it is $1\cdot1\cdot1\cdot1\cdot3\cdot3=9$. $\square$

## 10. Proof of Proposition 9

(a) $s$ and $e$ are symmetric in $x,y,z$, so $v$ is. For $c\in\mathbb F_4^\times$, $s(cu)=cs(u)$ and $e(cu)^2=c^4e(u)^2=ce(u)^2$, so $v(cu)=cv(u)$ in both cases. For $c=0$ both sides are $0$. Squaring is a field automorphism, so $s(u^{[2]})=s(u)^2$ and $e(u^{[2]})=e(u)^2$, which gives $v(u^{[2]})=v(u)^2$.

Let $u\ne0$ and $v(u)=0$. Then $s=e=0$, so $(t-x)(t-y)(t-z)=t^3-xyz$. Hence $x^3=y^3=z^3=xyz$. If one coordinate were $0$, then $xyz=0$ and all three would be $0$, against $u\ne0$. So all three are nonzero and $xyz=x^3=1$. Then $(t-x)(t-y)(t-z)=t^3-1=(t-1)(t-\omega)(t-\omega^2)$, and $(x,y,z)$ is one of the six orderings of $1,\omega,\omega^2$. These are the six vectors of $h_+\cup h_-$, and for them $s=e=0$.

(b) On a fibre other than $h_+$ and $h_-$, $v$ is nonzero and takes each value of $\mathbb F_4^\times$ exactly once, because $v(cu)=cv(u)$. So $A_\ast$ meets it in one point. $A_\ast$ contains $h_+$ and $h_-$. By Theorem 1(b) all loops have six beats, with the stated patterns, and $\lvert A_\ast\rvert=19+6=25$. $A_\ast$ is invariant under axis permutations because $v$ is, so Lemma 2(a) applies. If $v(u)\in\lbrace0,1\rbrace$, then $v(u^{[2]})=v(u)^2\in\lbrace0,1\rbrace$, so $A_\ast^{[2]}=A_\ast$, and Proposition 8(c) applies.

(c) Apply Theorem 3 to $G=S_3$. Let $g\in S_3$ have the eigenvalue $\lambda\ne1$ on $x$. The order of $\lambda$ is 3, so $g$ is not the identity or a transposition, and $g=C^{\pm1}$. By Theorem 7(d) $x$ lies in $h_+\cup h_-$. So $e_p=1$ on all other fibres. A transposition maps $(1,\omega,\omega^2)$ to a multiple of $(1,\omega^2,\omega)$, so $h_+$ and $h_-$ form one orbit, with $e_p=3$. By the proof of Theorem 7(f) each of the three transpositions fixes 5 fibres, and $C$ and $C^2$ fix 3 each. The number of $S_3$-orbits on fibres is therefore $(21+3\cdot5+2\cdot3)/6=7$ by the orbit-counting lemma. On the orbit $\lbrace h_+,h_-\rbrace$ there is one choice of odd size, and on each of the other six there are 4, of which 3 have size 1. $\square$

## 11. What this means for the book

1. **The resting point is symmetric, the fountain is not.** The statement of Section 39.18.1 that $42$ is the only common fixed point of $\neg_{\mathcal K}$, $\mathcal C_{XYZ}$ and $\mathcal R_\omega$ is about single words and is correct. It does not extend to $\mathcal F_{4096}$. The fountain commutes neither with $\mathcal R_\omega$ (Corollary 6(b)) nor with any axis permutation other than the identity (Theorem 7(c)), and the Klein flip does not reverse it (Proposition 8(c)).
2. **No other crossing rule repairs this completely.** Three beats inside, three beats outside on all 21 loops and symmetry under the cyclic exchange of the axes exclude each other. The conflict sits on two of the 21 fibres, $h_+=\lbrace19,52,13\rbrace$ and $h_-=\lbrace7,28,49\rbrace$, which carry 12 of the 126 single states. On their vectors the three axes carry the three phases $1,\omega,\omega^2$, one each, like the turns of a screw. Moving the axes on by one moves the phase by one step, forwards on the second fibre and backwards on the first. A rule that gives the same answer after the axes have been moved on therefore cannot single out one of the three phases.
3. **What a symmetric fountain looks like.** The rule of Proposition 9 crosses when $v(u)$ is $1$ or $0$. It is symmetric in the three axes, is reversed by the Klein flip and keeps three beats inside and three outside on 19 loops. On the two remaining loops it passes $42$ at every beat, which is six passages per loop instead of two.
4. **A partial symmetry is possible at no cost.** One exchange of two axes is compatible with the pattern on all 21 loops (Theorem 7(f)).
5. **The Klein flip needs a different crossing phase.** If the excitation crosses at the ray heads $43,\dots,63$, that is at $\ell_{42}=1$ instead of $\ell_{42}=3$, the pattern is the same and the Klein flip reverses the fountain. The two fountains are conjugate by a power of $\mathcal R_\omega$, since $A_{\omega^2}=\omega^2A_1$.

The theorems concern maps with the properties (F0), (F1), (F2), in which both layers turn by the same phase, and symmetries that act by the same map on both layers. Fountains of a different form, or an axis exchange that also swaps the layers or acts differently on them, are not covered. The section also pictures the six-beat loops as a circulation through the pinch point of a horn torus, a torus whose hole has shrunk to a point. Nothing is claimed here about that picture or its physical reading.

## 12. Literature and what is new

- The dichotomy of Theorem 1(b) is the lifting rule for a cycle in a double covering. The single states over $F$ form the covering of a cycle of length $q-1$ whose edges carry the voltages $\mathbf 1_A(u)\in\mathbb Z/2$, and a cycle whose total voltage has order $m$ lifts to cycles of $m$ times its length. For voltage graphs see J. L. Gross, *Voltage graphs*, Discrete Mathematics 9 (1974), 239–246, [doi:10.1016/0012-365X(74)90006-5](https://doi.org/10.1016/0012-365X(74)90006-5).
- A single-crossing fountain is a choice of one point on every fibre, a section of the free $\mathbb F_q^\times$-set $V\setminus\lbrace0\rbrace\to\mathcal P$. That a $G$-equivariant section exists exactly when every stabilizer $G_p$ acts trivially on its fibre is the standard orbit argument. The homomorphisms $\chi_p$ are the isotropy representations by which equivariant principal bundles are described. See R. K. Lashof, *Equivariant bundles*, Illinois Journal of Mathematics 26 (1982), 257–271, [doi:10.1215/ijm/1256046796](https://doi.org/10.1215/ijm/1256046796), and T. tom Dieck, *Transformation Groups*, De Gruyter, 1987, Chapter I, [doi:10.1515/9783110858372](https://doi.org/10.1515/9783110858372).
- Theorem 4 combines this with two textbook facts, Cauchy's theorem and the diagonalizability of an element of prime order $\ell\mid q-1$.
- The fibres fixed by the cyclic exchange in Corollary 5(c) are the one-dimensional cyclic codes of length $n$ over $\mathbb F_q$. They correspond to the linear factors of $t^n-1$, and there are $\gcd(n,q-1)$ of them. For cyclic codes see F. J. MacWilliams and N. J. A. Sloane, *The Theory of Error-Correcting Codes*, North-Holland, 1977, Chapter 7.
- Maps that conjugate a permutation to its inverse, as in Proposition 8, are the reversing symmetries of dynamical systems. See J. S. W. Lamb and J. A. G. Roberts, *Time-reversal symmetry in dynamical systems: a survey*, Physica D 112 (1998), 1–39, [doi:10.1016/S0167-2789(97)00199-1](https://doi.org/10.1016/S0167-2789(97)00199-1).
- The number 21 of fibres is the number of points of the projective plane over $\mathbb F_4$. The general count is checked by the Lean kernel as the frozen declaration [`natCard_projectivization`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Combinatorics/FunctionalBatch/ProjectiveOrbit.lean#L121).
- The book contains the definition of $\mathcal F_{4096}$, its cycle census, the form $x\mapsto\omega x^2$ of the Klein flip on each offset, the relation $\neg_{\mathcal K}\mathcal R_\omega=\mathcal R_\omega^{-1}\neg_{\mathcal K}$ and the remark that the Klein flip permutes the 21 fibres. It makes no statement about the symmetries of $\mathcal F_{4096}$.

The general results are therefore elementary consequences of known principles, and no claim of priority is made for them. New here, as far as a limited search found, are the description of all maps of the form (39.18.2) by one crossing set, the gcd law for them, the location of the obstruction on $h_+$ and $h_-$, the counts $4^{21}$, $4^7$, $3^7$, $4^6$, $3^6$, 40, 25, 128 and 9, the criterion for reversal by the Klein flip and the explicit symmetric rule of Proposition 9. None of these results is checked by the Lean kernel. The written proofs above are the evidence.

## 13. Finite checks

The program [equivariant-fountains-over-finite-fields.py](equivariant-fountains-over-finite-fields.py) uses only the Python standard library, reads no files and draws its random examples from one fixed seed. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch39-structure-theorems/equivariant-fountains-over-finite-fields.py
```

It prints one line per check, `ok   <claim>` or `FAIL <claim>: got ..., expected ...`, and ends with `128 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 20 seconds of processor time.

The finite fields are built from explicit irreducible polynomials, and their axioms are tested. The program codes the maps of the section from the printed formulas and, separately, from the step function `fountainStepPair` of the section's interactive page.

| Statement | Range checked |
| --- | --- |
| the coordinates of Section 2 | all 64 words for $\mathcal R_\omega$, $\mathcal C_{XYZ}$ and $\neg_{\mathcal K}$ |
| formula (39.18.2) | all 4096 states: bijection, cycle census, sixth power, both printed trajectories, equality with $\Phi_{A_{\omega^2}}$ |
| Theorem 1(a), the criterion | all 86420 maps with (F0), (F1), (F2) on $\mathbb F_q$ for $q=2,3,4,5,7$ and on $\mathbb F_2^2$, $\mathbb F_2^3$, $\mathbb F_3^2$ |
| Theorem 1(b), cycles, crossings in every turn, and the number of differing states | five crossing sets and three pairs of random sets on each of 15 spaces with $q\le27$ and $q^n\le256$ |
| Theorem 1(c) | all crossing sets on nine spaces with $q^n\le16$ |
| Lemma 2(a) | 144 pairs $(h,A)$ on six spaces, with $h$ linear or not linear |
| Theorem 3 | 426 cases $(q,n,G)$ with $q\in\lbrace2,3,4,5,7,8,9,11,13,16,25,27\rbrace$ and $q^n\le2500$: cyclic exchange, one transposition, all axis permutations, shear, phase rotation of one axis, scalars, random cyclic and monomial groups, and 78 random groups of bijections that commute with $R$, of which 52 contain a map that is not linear. In each case the number of invariant choices is computed for every $k$ from the orbits on vectors and compared with the binomial formula, the existence criteria and the counts |
| Theorem 4 | the 348 cases in which $G$ is given by matrices, with $\lvert G\rvert$ found by listing the group |
| Corollaries 5 and 6 | the cyclic exchange for all 49 pairs $(q,n)$ in this range, including the $g_0$ fixed fibres and the vectors $x_\lambda$, and $S_n$ for 26 pairs |
| Theorem 7 | all parts. For (e) all $2^{23}$ sets that are invariant under $C$ are examined |
| Proposition 8 | (a) and (c) on all states, with 30 crossing sets and all nine pairs $(\mu,c)$; (b) for 48 pairs $(N,A)$ on four spaces over $\mathbb F_5$, $\mathbb F_7$, $\mathbb F_8$, $\mathbb F_9$; (d) among the $2^{23}$ sets |
| Proposition 9 | (a) for all 64 vectors, (b) on all 4096 states, (c) among the $2^{23}$ sets |

The checks do not cover Theorem 1 for larger spaces, Theorems 3 and 4 for other groups or for $q^n>2500$, or Corollary 5 beyond the 49 pairs. The general statements rest on the proofs above.
