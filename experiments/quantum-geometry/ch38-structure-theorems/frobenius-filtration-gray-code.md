# Frobenius-invariant subspaces, the Gray code and nested corner cubes

Squaring is a linear map on the field with $2^n$ elements. This note determines all subspaces that squaring preserves, and more generally all subspaces preserved by a generator of a cyclic Galois group. They form a single chain exactly when the degree is a power of the characteristic. In that case, for characteristic 2, a linear change of coordinates turns squaring into the reflected Gray code $w\mapsto w\oplus(w\gg1)$ and turns the chain into the intervals $\lbrace0,\dots,2^k-1\rbrace$. Applied to three axes, this identifies the nested corner cubes $[2^L-2^k,2^L)^3$ of side $2^k$ with the powers of a chain of subspaces, provided that $L$ is a power of 2. For other $L$ the identification covers only an inner part, and the note says exactly how large that part is.

## 1. The question

[Section 38.42.3](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch38-s42-chair44-stereoscopic-tape-u64-telescoping-addressing-and-8-in-4096-binary-core.md) of *Geometric Intuition for Quantum Computing* finds the number 8 inside $4096=16^3$ in several ways. The first way is geometric. The cube $[0,16)^3$ is peeled into shells between nested corner cubes,

$$
4096=3584+448+56+8, \tag{38.42.9}
$$

and the innermost cube $[14,16)^3$ has 8 cells. The second way is algebraic. In $\mathbb F_{16}^3$ exactly 8 triples satisfy $x^2=x$, $y^2=y$, $z^2=z$ (formula 38.42.11). The cited version of the section presents these as independent derivations. [Section 38.35.2](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch38-s35-fourfold-4096-ouroboros-closure-512-trace-and-fractal-klein-chair44-sponge.md) uses the trace $\mathbb F_{16}\to\mathbb F_2$ on each axis. The zero fibre of the resulting map $\mathbb F_{16}^3\to\mathbb F_2^3$ has 512 elements, the same number as the cube $[8,16)^3$.

Are these coincidences of small numbers? Is there one structure behind both counts, and is it forced or chosen? The address of section 38.42.2 works at depth $L=20$, on a cube of side $2^{20}$. Does the structure persist there? Theorem C answers these questions. It rests on Theorem A, which is classical, and on Theorem B.

## 2. Definitions

**Fields.** $K$ is a field and $L/K$ is a finite Galois extension of degree $n$. If the Galois group is cyclic, $\sigma$ is a generator and $N=\sigma-1$, a $K$-linear map of $L$. A subspace is *invariant* if $\sigma$ maps it into itself. Write $n=\nu m$, where $\nu$ is the largest power of $\mathrm{char}(K)$ that divides $n$, and $\nu=1$ if $\mathrm{char}(K)=0$. For $L=\mathbb F_{p^n}$ and $K=\mathbb F_p$ take $\sigma(z)=z^p$. Then $\mathrm{Tr}(z)=z+z^p+\dots+z^{p^{n-1}}$ is the trace to $\mathbb F_p$.

A *chain* is a set of subspaces any two of which are comparable. A *complete invariant flag* is a chain of invariant subspaces $0=V_0\subset V_1\subset\dots\subset V_n=L$ with $\dim V_i=i$.

**Words.** A word of $n$ bits is an integer $w=\sum_{i<n}w_i2^i$ with $0\le w<2^n$. It is identified with $(w_0,\dots,w_{n-1})\in\mathbb F_2^n$, so that $\oplus$, the bitwise sum without carry, is vector addition. Put $e_i=2^i$ and $W_k=\lbrace0,\dots,2^k-1\rbrace$. The maps

$$
S(w)=w\gg1=\lfloor w/2\rfloor,\qquad G(w)=w\oplus(w\gg1)
$$

are linear, with $Se_i=e_{i-1}$, $Se_0=0$ and $G=1+S$. The map $G$ is the reflected binary Gray code. For a prime $p$ define $S$ on $\mathbb F_p^k$ by the same rule on the unit vectors, and $G=1+S$.

**Corner cubes.** Here and in Theorem C, $L\ge1$ is an integer, the depth, and not a field. For $0\le k\le L$ let $Q_k=[2^L-2^k,2^L)^3$, a cube of $8^k$ cells in the corner of $[0,2^L)^3$. Write $\tilde x=2^L-1-x$. This flips all $L$ bits of $x$.

## 3. Results

**Theorem A (invariant subspaces).** Let $L/K$ be cyclic of degree $n=\nu m$ with generator $\sigma$.

- (a) The map $d\mapsto\ker d(\sigma)$ is an order isomorphism from the monic divisors of $x^n-1$ in $K[x]$, ordered by divisibility, onto the invariant subspaces of $L$, ordered by inclusion. Moreover $\dim\ker d(\sigma)=\deg d$. The number of invariant subspaces is $(\nu+1)^r$, where $r$ is the number of monic irreducible factors of $x^m-1$ over $K$.
- (b) $\dim\ker N^k=\min(k,\nu)$ for every $k\ge0$, and $\ker N^\nu$ is the fixed field of $\sigma^\nu$.
- (c) The invariant subspaces form a chain if and only if $n=\nu$, that is, $n=1$ or $n$ is a power of $p=\mathrm{char}(K)>0$. They are then exactly the spaces $\ker N^k$, $0\le k\le n$.
- (d) $L$ has a complete invariant flag if and only if $x^n-1$ is a product of linear factors over $K$. For $K=\mathbb F_p$ this means $m\mid p-1$. For $K=\mathbb F_2$ it means that $n$ is a power of 2.
- (e) Let $n=p^a$ with $p=\mathrm{char}(K)$. For $1\le k\le n$, $\ker N^k$ is a field if and only if $k$ is a power of $p$. The fields $M_j=\ker N^{p^j}$, $0\le j\le a$, are all intermediate fields, and $\mathrm{Tr}_{L/M_j}=N^{n-p^j}$. In particular $\ker\mathrm{Tr}_{L/K}=\ker N^{n-1}$. For the bilinear form $\mathrm{Tr}_{L/K}(uv)$ we have $(\ker N^k)^\perp=\ker N^{n-k}$ for $0\le k\le n$.
- (f) Now let $L/K$ be any finite Galois extension with group $H$. The $H$-stable subspaces of $L$ form a chain if and only if $H$ is cyclic and either $\lvert H\rvert=1$, or $\mathrm{char}(K)=p>0$ and $\lvert H\rvert$ is a power of $p$.

**Theorem B (Gray code and Frobenius).** Let $\sigma(z)=z^2$ on $\mathbb F_{2^n}$ and $N=\sigma+1$.

- (a) There is a bijection of sets $\varphi:\lbrace0,\dots,2^n-1\rbrace\to\mathbb F_{2^n}$ with $\varphi(G(w))=\varphi(w)^2$ for all $w$ if and only if $n$ is a power of 2.
- (b) Let $n$ be a power of 2. The linear bijections with this property are exactly the maps $\varphi_\theta$ with $\varphi_\theta(e_i)=N^{n-1-i}\theta$, for $\theta$ with $\mathrm{Tr}(\theta)=1$. There are $2^{n-1}$ of them. In other words, $\beta_i=\varphi(e_i)$ runs over the sequences with $\beta_0=1$ and $\beta_i^2+\beta_i=\beta_{i-1}$ for $1\le i<n$, and each such sequence is a basis.
- (c) Every map in (b) satisfies $\varphi(w\gg1)=\varphi(w)^2+\varphi(w)$ and $\varphi(W_k)=\ker N^k$ for $0\le k\le n$.
- (d) Every bijection in (a), linear or not, maps $W_{2^j}$ onto the subfield $\mathbb F_{2^{2^j}}$ for $2^j\le n$. The other layers need not be preserved: for $n=4$ there is one that does not map $W_3$ onto $\ker\mathrm{Tr}$.
- (e) Let $p$ be any prime, $\sigma(z)=z^p$ on $\mathbb F_{p^n}$, $\nu$ the largest power of $p$ dividing $n$, and $0\le k\le n$. There is an injective map $\psi:\mathbb F_p^k\to\mathbb F_{p^n}$ with $\psi(G(w))=\sigma(\psi(w))$ if and only if $k\le\nu$. It can then be chosen linear, and every linear one satisfies $\psi(\ker S^j)=\ker N^j$ for $0\le j\le k$.

The restriction $j\le k$ in (e) cannot be dropped. For $p=2$, $n=4$, $k=2$, $j=3$ the left side has at most 4 elements and the right side has 8.

**Theorem C (corner cubes).** Let $L$ be a power of 2, let $\varphi$ be a map from Theorem B(b) with $n=L$, and put

$$
\Phi(x,y,z)=\bigl(\varphi(\tilde x),\varphi(\tilde y),\varphi(\tilde z)\bigr).
$$

- (a) $\Phi$ is an affine bijection from $[0,2^L)^3$ onto $\mathbb F_{2^L}^3$, a linear map after a translation by $2^L-1$ on each axis.
- (b) $\Phi(Q_k)=(\ker N^k)^3$ for $0\le k\le L$.
- (c) $\Phi$ turns the map $x\mapsto x\oplus(\tilde x\gg1)$ on each axis into squaring on each axis.

For general $L$ let $\nu=2^{v_2(L)}$ be the largest power of 2 dividing $L$.

- (d) Let $0\le k\le L$. On one axis the cells of $Q_k$ are the $x$ with $\tilde x\in W_k$, that is, with only the $k$ lowest bits of $\tilde x$ in use. An injective map $W_k\to\mathbb F_{2^L}$ that turns $G$ into squaring exists if and only if $k\le\nu$.

**The case $L=4$.** Use the coordinates of the book, $\mathbb F_{16}=\mathbb F_2[\zeta]/(\zeta^4+\zeta+1)$, where the number $\sum b_m2^m$ stands for $\sum b_m\zeta^m$. The trace is the bit $b_3$. With $\theta=\zeta^3=8$ the basis of Theorem B(b) is $(\beta_0,\beta_1,\beta_2,\beta_3)=(1,7,4,8)$, and

| $w$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| $\varphi(w)$ | 0 | 1 | 7 | 6 | 4 | 5 | 3 | 2 | 8 | 9 | 15 | 14 | 12 | 13 | 11 | 10 |
| $\varphi(15-w)$ | 10 | 11 | 13 | 12 | 14 | 15 | 9 | 8 | 2 | 3 | 5 | 4 | 6 | 7 | 1 | 0 |

| Corner cube | Cells | Image under $\Phi$ | New cells |
| --- | ---: | --- | ---: |
| $Q_0=[15,16)^3$ | 1 | the zero vector | 1 |
| $Q_1=[14,16)^3$ | 8 | $\mathbb F_2^3$, the solutions of $z^2=z$ | 7 |
| $Q_2=[12,16)^3$ | 64 | $\mathbb F_4^3$ | 56 |
| $Q_3=[8,16)^3$ | 512 | $(\ker\mathrm{Tr})^3$, the zero fibre of the trace on the three axes | 448 |
| $Q_4=[0,16)^3$ | 4096 | $\mathbb F_{16}^3$ | 3584 |

So the shells of (38.42.9) and the solutions of $z^2=z$ belong to one chain of subspaces. The chain is forced, because by Theorem A(c) $\mathbb F_{16}$ has no other invariant subspaces. The map $\varphi$ is one of eight possible linear choices. The innermost shell of the book is $Q_1$, with $1+7=8$ cells. The fields $\mathbb F_2\subset\mathbb F_4\subset\mathbb F_{16}$ alone give the split $4096=8+56+4032$. The remaining step $4032=448+3584$ comes from $\ker\mathrm{Tr}$, the only invariant subspace of $\mathbb F_{16}$ besides 0 that is not a field.

**The case $L=20$.** Here $\nu=4$ and $m=5$. By (d) the identification covers the four lowest bits of $\tilde x,\tilde y,\tilde z$, which is the inner cube $Q_4$ with 4096 cells. It ends at the fifth bit. The cubes $Q_0,\dots,Q_4$ correspond to $(\ker N^k)^3\subseteq\mathbb F_{16}^3$ inside $\mathbb F_{2^{20}}^3$, and $\ker N^k=\mathbb F_{16}$ for all $k\ge4$. By Theorem A, $\mathbb F_{2^{20}}$ has exactly 25 invariant subspaces. They contain no complete flag, and their longest chain has 9 members.

Section 38.42.3 has a third count, of static pairs in a splitting of a $64\times64$ space of superoperators. It is not treated here.

## 4. Cyclic modules

**Lemma 1.** Let $f\in K[x]$ be monic of degree $n\ge1$. Let $V$ be a $K$-space of dimension $n$ with a linear map $T$ and a vector $v_0$ such that $V=K[T]v_0$ and $f(T)=0$.

1. For every monic $d\mid f$, $\ker d(T)$ is $T$-invariant of dimension $\deg d$.
2. Every $T$-invariant subspace equals $\ker d(T)$ for exactly one monic $d\mid f$.
3. For monic divisors $d,d'$ of $f$, $\ker d(T)\subseteq\ker d'(T)$ if and only if $d\mid d'$.
4. $\ker h(T)=\ker\gcd(h,f)(T)$ for every $h\in K[x]$.

*Proof.* The map $g\mapsto g(T)v_0$ from $K[x]$ to $V$ is surjective and vanishes on the ideal $(f)$. So it induces a surjection $K[x]/(f)\to V$ of spaces of the same dimension, which is an isomorphism. It turns multiplication by $x$ into $T$. So let $V=K[x]/(f)$ and let $T$ be multiplication by $x$. The invariant subspaces are the ideals of this ring, and these are $(h)/(f)$ for the monic divisors $h$ of $f$. Put $d=f/h$. Then

$$
\ker d(T)=\lbrace g \bmod f:\ f\mid dg\rbrace=\lbrace g\bmod f:\ h\mid g\rbrace=(h)/(f),
$$

and its dimension is $n-\deg h=\deg d$. This gives 1 and existence in 2. For 3, $\ker d(T)\subseteq\ker d'(T)$ means $(f/d)\subseteq(f/d')$, that is, $f/d'$ divides $f/d$, that is, $d\mid d'$. Uniqueness in 2 follows from 3. For 4 write $c=\gcd(h,f)=uh+vf$. Then $c(T)=u(T)h(T)$, so $\ker h(T)\subseteq\ker c(T)$. The other inclusion holds because $c\mid h$. ∎

**Lemma 2.** Let $f\in K[x]$ be monic of degree $n\ge1$. Its monic divisors form a chain under divisibility if and only if $f$ is a power of one irreducible polynomial. There is a sequence of monic divisors $1=d_0\mid d_1\mid\dots\mid d_n=f$ with $\deg d_i=i$ if and only if $f$ is a product of linear factors.

*Proof.* The divisors of $q^e$ are $1,q,\dots,q^e$. If two different monic irreducible polynomials divide $f$, neither divides the other. For the second claim, the quotients $d_i/d_{i-1}$ are linear and their product is $f$. Conversely, multiply the linear factors one at a time. ∎

**Lemma 3.** Let $n=\nu m$ as in section 2. Then $x^n-1=(x^m-1)^\nu$, the polynomial $x^m-1$ is squarefree, and $\gcd((x-1)^k,x^n-1)=(x-1)^{\min(k,\nu)}$ for every $k\ge0$. The polynomial $x^n-1$ is a power of one irreducible polynomial if and only if $m=1$.

*Proof.* In characteristic $p>0$ the number $\nu$ is a power of $p$, so $g\mapsto g^\nu$ respects sums, and $(-1)^\nu=-1$ in $K$. This gives the first equation. In characteristic 0 there is nothing to prove. Since $m\ne0$ in $K$ and $x$ does not divide $x^m-1$, the polynomial $x^m-1$ has no common factor with its derivative $mx^{m-1}$. So it is squarefree, and $x-1$ divides it exactly once. Hence $x^n-1=(x-1)^\nu g$ with $g$ prime to $x-1$, which gives the gcd. If $x^n-1$ is a power of an irreducible $q$, then $x^m-1$ is squarefree and a power of $q$, so it equals $q$. As $x-1$ divides $q$, we get $q=x-1$ and $m=1$. Conversely, $m=1$ gives $x^n-1=(x-1)^n$. ∎

## 5. Proof of Theorem A

**(a) to (d).** By the normal basis theorem there is $\theta\in L$ whose conjugates $\theta,\sigma\theta,\dots,\sigma^{n-1}\theta$ form a $K$-basis of $L$. So $L=K[\sigma]\theta$, and $\sigma^n=1$. Lemma 1 applies with $T=\sigma$ and $f=x^n-1$ and gives the order isomorphism and the dimensions. By Lemma 3, $x^n-1$ is the $\nu$-th power of a product of $r$ different irreducible polynomials, so it has $(\nu+1)^r$ monic divisors. This is (a).

By Lemma 1(4) and Lemma 3, $\ker N^k=\ker(\sigma-1)^{\min(k,\nu)}$, which has dimension $\min(k,\nu)$. In characteristic $p$ we have $N^\nu=\sigma^\nu-1$, because $\nu$ is a power of $p$. So $\ker N^\nu$ is the fixed field of $\sigma^\nu$. In characteristic 0 this is clear with $\nu=1$. This is (b).

By (a), Lemma 2 and Lemma 3 the invariant subspaces form a chain if and only if $m=1$. In that case the monic divisors of $x^n-1=(x-1)^n$ are the powers $(x-1)^k$, and their kernels are $\ker N^k$. This is (c).

The first claim in (d) is (a) with Lemma 2. For $K=\mathbb F_p$, the polynomial $x^n-1=(x^m-1)^\nu$ splits if and only if the squarefree polynomial $x^m-1$ has $m$ roots in $\mathbb F_p$. The equation $z^m=1$ has $\gcd(m,p-1)$ solutions in the cyclic group $\mathbb F_p^\times$. This number is $m$ if and only if $m\mid p-1$. For $p=2$ this means $m=1$. ∎

**(e).** Let $n=p^a$. As in (b), $\ker N^{p^j}=\ker(\sigma^{p^j}-1)$ is the fixed field of the subgroup generated by $\sigma^{p^j}$. These are all subgroups of a cyclic group of order $p^a$, so by the Galois correspondence the fields $M_j$ are all intermediate fields. If $\ker N^k$ with $1\le k\le n$ is a field, it contains $K=\ker N$. So it is an intermediate field, and its degree, which is $k$, is a power of $p$.

Put $q=p^j$ and $r=p^{a-j}$. The group of $L/M_j$ is generated by $\sigma^q$ and has order $r$, so $\mathrm{Tr}_{L/M_j}=\sum_{i<r}\sigma^{iq}$. In $K[y]$ we have $(y-1)\sum_{i<r}y^i=y^r-1=(y-1)^r$, because $r$ is a power of $p$. Cancel $y-1$, put $y=x^q$ and use $x^q-1=(x-1)^q$. The result is

$$
\sum_{i<r}x^{iq}=(x-1)^{q(r-1)}=(x-1)^{n-q},
$$

and evaluation at $\sigma$ gives $\mathrm{Tr}_{L/M_j}=N^{n-p^j}$.

Let $B(u,v)=\mathrm{Tr}_{L/K}(uv)$. This form is nondegenerate because $L/K$ is separable, and $B(\sigma u,\sigma v)=B(u,v)$. Hence $B(Nu,v)=B(u,\sigma^{-1}v-v)=B(u,-\sigma^{-1}Nv)$. So the adjoint of $N^k$ is $(-1)^k\sigma^{-k}N^k$, which has the same image as $N^k$. For a nondegenerate form the orthogonal space of the kernel of a map is the image of its adjoint. So $(\ker N^k)^\perp$ is the image of $N^k$. This image lies in $\ker N^{n-k}$, because $N^n=\sigma^n-1=0$. Both spaces have dimension $n-k$. ∎

**(f).** Choose $\theta$ with a basis of conjugates. The map $\sum_ha_hh\mapsto\sum_ha_hh(\theta)$ from the group algebra $K[H]$ to $L$ is an isomorphism of left modules, so the $H$-stable subspaces correspond to the left ideals of $K[H]$. If $H$ is cyclic and of order 1 or a power of the characteristic, (c) gives a chain.

Conversely let the left ideals of $K[H]$ form a chain. For a subgroup $A$ of $H$ put $e_A=\sum_{h\in A}h$ and $I_A=K[H]e_A$. For $g\in H$ the element $ge_A$ is the sum over the coset $gA$. So $I_A$ consists of the elements whose coefficients are constant on each coset $gA$. If $A'\subseteq A$, then $I_A\subseteq I_{A'}$. If $I_A\subseteq I_{A'}$, then the coefficients of $e_A$ are constant on $A'$. The coefficient at 1 is 1, so all coefficients on $A'$ are 1 and $A'\subseteq A$. Hence any two subgroups of $H$ are comparable. $H$ is the union of its cyclic subgroups, which form a finite chain, so $H$ is the largest of them and is cyclic. If two primes divided $\lvert H\rvert$, there would be two incomparable subgroups. So $\lvert H\rvert$ is a power of a prime $\ell$.

Suppose $\lvert H\rvert>1$ and $\ell\ne\mathrm{char}(K)$. Then $\lvert H\rvert$ is invertible in $K$ and $\varepsilon=\lvert H\rvert^{-1}e_H$ is an idempotent. The ideals $K[H]\varepsilon$ and $K[H](1-\varepsilon)$ are nonzero, since the first has dimension $1<\lvert H\rvert$, and their sum is direct. So they are not comparable, a contradiction. ∎

**Normal elements.** For $n=\nu$ an element $\theta$ generates $L$ over $K[\sigma]$ if and only if it lies outside the largest proper invariant subspace $\ker N^{n-1}=\ker\mathrm{Tr}_{L/K}$. So in prime-power degree $n=p^a$ over a field of characteristic $p$, the conjugates of $\theta$ form a basis if and only if $\mathrm{Tr}_{L/K}\theta\ne0$. This is a known criterion, see section 8.

**The field $\mathbb F_{2^{20}}$.** Here $x^5-1=(x+1)(x^4+x^3+x^2+x+1)$ over $\mathbb F_2$. A primitive fifth root of unity lies in $\mathbb F_{2^k}$ only if $5\mid2^k-1$, that is, $4\mid k$. So the quartic is irreducible, $r=2$, and there are $(4+1)^2=25$ invariant subspaces. The longest chains of divisors of $(x+1)^4(x^4+x^3+x^2+x+1)^4$ add one irreducible factor at a time and have $4+4+1=9$ members.

## 6. Proof of Theorem B

**Lemma 4.** Let $G=1+S$ on $\mathbb F_p^k$, $k\ge1$.

1. $\ker S^j$ is spanned by $e_0,\dots,e_{j-1}$ for $0\le j\le k$. For $p=2$ it is $W_j$.
2. $G^{p^i}=1+S^{p^i}$, and the fixed vectors of $G^{p^i}$ form $\ker S^{p^i}$.
3. The orbit of $e_{k-1}$ under $G$ has $p^i$ elements, where $p^i$ is the least power of $p$ with $p^i\ge k$.

*Proof.* $S^j$ sends $e_l$ to $e_{l-j}$ for $l\ge j$ and to 0 for $l<j$, which gives 1. Part 2 is the binomial theorem in characteristic $p$. By 2, $G^{p^i}=1$ as soon as $p^i\ge k$, so every orbit length is a power of $p$. The map $G^{p^i}$ fixes $e_{k-1}$ if and only if $S^{p^i}e_{k-1}=0$, that is, $p^i\ge k$. ∎

**(b) and (c).** Let $n$ be a power of 2, and let $\varphi$ be linear and bijective with $\varphi G=\sigma\varphi$. Subtracting $\varphi$ gives $\varphi S=N\varphi$. Put $\theta=\varphi(e_{n-1})$. Then $\varphi(e_i)=\varphi(S^{n-1-i}e_{n-1})=N^{n-1-i}\theta$. Since $\varphi$ is injective, $\varphi(e_0)=N^{n-1}\theta\ne0$. By Theorem A(e) this is $\mathrm{Tr}(\theta)$, so $\mathrm{Tr}(\theta)=1$.

Conversely let $\mathrm{Tr}(\theta)=1$ and define $\varphi_\theta$ as stated. For $i\ge1$ we have $\varphi_\theta(Se_i)=N^{n-i}\theta=N\varphi_\theta(e_i)$. For $i=0$ both sides are 0, because $N^n=\sigma^n-1=0$. So $\varphi_\theta S=N\varphi_\theta$ and $\varphi_\theta G=\sigma\varphi_\theta$. To see that $\varphi_\theta$ is injective, let $\sum_jc_jN^j\theta=0$ with some $c_j\ne0$ and let $j_0$ be the least such $j$. Applying $N^{n-1-j_0}$ leaves $c_{j_0}\mathrm{Tr}(\theta)=0$, a contradiction. Different $\theta$ give different maps, because $\theta=\varphi_\theta(e_{n-1})$. The trace is a nonzero linear form, so it takes the value 1 exactly $2^{n-1}$ times.

The relation $\beta_i^2+\beta_i=\beta_{i-1}$ says $N\beta_i=\beta_{i-1}$. So a sequence with $\beta_0=1$ and these relations is $\beta_i=N^{n-1-i}\theta$ with $\theta=\beta_{n-1}$ and $\mathrm{Tr}(\theta)=N^{n-1}\theta=\beta_0=1$. This proves (b).

From $\varphi S=N\varphi$ we get $\varphi(w\gg1)=\varphi(w)^2+\varphi(w)$ and $\varphi S^k=N^k\varphi$. So $w\in\ker S^k=W_k$ if and only if $\varphi(w)\in\ker N^k$. This proves (c). ∎

**(a).** If $n$ is a power of 2, (b) gives such a bijection. If $\varphi$ is any injective map with $\varphi G=\sigma\varphi$, then $w$ and $\varphi(w)$ have orbits of the same length. By Lemma 4 the orbit of $e_{n-1}$ has $2^i$ elements, where $2^i$ is the least power of 2 with $2^i\ge n$. Since $\sigma^n=1$, orbit lengths under $\sigma$ divide $n$. So $2^i$ divides $n$, hence $2^i\le n$ and $n=2^i$. ∎

**(d).** An equivariant bijection maps the fixed points of $G^t$ onto those of $\sigma^t$. For $t=2^j\le n$ these are $W_{2^j}$ by Lemma 4 and the solutions of $z^{2^{2^j}}=z$, which form $\mathbb F_{2^{2^j}}$.

For the example let $n=4$ and let $\varphi$ be the map of section 3. Squaring has the two cycles $2\to4\to3\to5\to2$ and $8\to12\to15\to10\to8$, which are $\zeta\to\zeta^2\to\zeta^4\to\zeta^8$ and $\zeta^3\to\zeta^6\to\zeta^{12}\to\zeta^9$. Let $\pi$ exchange them term by term, so $2\leftrightarrow8$, $4\leftrightarrow12$, $3\leftrightarrow15$, $5\leftrightarrow10$, and let it fix all other elements. Then $\pi$ commutes with squaring, and $\pi\varphi$ is an equivariant bijection. It maps $W_3$ onto $\lbrace0,1,6,7,8,10,12,15\rbrace$, whereas $\ker\mathrm{Tr}=\lbrace0,\dots,7\rbrace$. ∎

**(e).** The case $k=0$ is trivial. Let $1\le k\le\nu$. By Theorem A(b) there is $\vartheta\in\ker N^\nu$ with $N^{\nu-1}\vartheta\ne0$. Put $\vartheta'=N^{\nu-k}\vartheta$ and $\psi(e_i)=N^{k-1-i}\vartheta'$. Then $N^k\vartheta'=0$ and $N^{k-1}\vartheta'\ne0$. As in (b), $\psi S=N\psi$, so $\psi G=\sigma\psi$, and $\psi$ is injective.

Conversely let $\psi$ be injective and equivariant with $k\ge1$. By Lemma 4 the orbit of $e_{k-1}$ has $p^i$ elements with $p^i\ge k$. Its image has an orbit of the same length, and this length divides $n$. So $p^i$ divides $n$, hence $k\le p^i\le\nu$.

If $\psi$ is linear, injective and equivariant, then $\psi S^j=N^j\psi$, so $\psi(\ker S^j)\subseteq\ker N^j$. For $j\le k\le\nu$ both sides have dimension $j$ by Lemma 4 and Theorem A(b), so they are equal. ∎

## 7. Proof of Theorem C

Flipping all bits is $x\mapsto x\oplus(2^L-1)$, a translation of $\mathbb F_2^L$, so (a) holds. We have $x\ge2^L-2^k$ if and only if $\tilde x<2^k$, that is, $\tilde x\in W_k$. So (b) is Theorem B(c) on each axis. For (c) let $x'=x\oplus(\tilde x\gg1)$. Then $\tilde{x'}=\tilde x\oplus(\tilde x\gg1)=G(\tilde x)$, and $\varphi(\tilde{x'})=\varphi(\tilde x)^2$. Part (d) is Theorem B(e) for $p=2$ and $n=L$. ∎

For the table of the case $L=4$: $\mathrm{Tr}(1)=\mathrm{Tr}(\zeta)=\mathrm{Tr}(\zeta^2)=0$ and $\mathrm{Tr}(\zeta^3)=1$, so the trace is the bit $b_3$ and $\theta$ may be any of $8,\dots,15$. With $\theta=8$ the equations are $8^2+8=4$, $4^2+4=7$ and $7^2+7=1$ in this field. For $L=20$, an element with five significant bits has a Gray orbit of length 8, and 8 does not divide 20. This is where the identification stops.

## 8. Literature and what is new

- Theorem A(a) to (e) is classical. It combines the normal basis theorem with the submodules of a cyclic module over $K[x]$. See S. Lang, *Algebra*, third edition, Springer, 2002, chapter VI, section 13, [doi:10.1007/978-1-4613-0041-0](https://doi.org/10.1007/978-1-4613-0041-0), and, for the language of linearized polynomials over finite fields, R. Lidl and H. Niederreiter, *Finite fields*, Cambridge University Press, 1997, section 3.4, [doi:10.1017/CBO9780511525926](https://doi.org/10.1017/CBO9780511525926). The proofs above assume the normal basis theorem and the Galois correspondence.
- Theorem A(f) is a statement about group algebras with a chain of left ideals. That the group algebra of a cyclic $p$-group in characteristic $p$ has this property is standard, see P. Webb, *A course in finite group representation theory*, Cambridge University Press, 2016, [doi:10.1017/CBO9781316677216](https://doi.org/10.1017/CBO9781316677216).
- The trace criterion for normal elements in degree $p^a$ is attributed to S. Perlis, *Normal bases of cyclic fields of prime-power degree*, Duke Mathematical Journal 9 (1942), 507–517, [doi:10.1215/S0012-7094-42-00938-4](https://doi.org/10.1215/S0012-7094-42-00938-4), by T. Hyde, *Normal elements in finite fields*, [arXiv:1809.02155](https://arxiv.org/abs/1809.02155).
- The bases in Theorem B(b) are due to D. G. Cantor, *On arithmetical algorithms over finite fields*, Journal of Combinatorial Theory, Series A 50 (1989), 285–300, [doi:10.1016/0097-3165(89)90020-4](https://doi.org/10.1016/0097-3165%2889%2990020-4). S. Gao and T. Mateer, *Additive fast Fourier transforms over finite fields*, IEEE Transactions on Information Theory 56 (2010), 6265–6272, [doi:10.1109/TIT.2010.2079016](https://doi.org/10.1109/TIT.2010.2079016), construct them in section IV from an element of trace 1. Lemma 1(c) of their appendix states that the span of the first $k$ basis elements is the set of roots of the $k$-fold iterate of $x^2+x$. This is $\varphi(W_k)=\ker N^k$ in Theorem B(c).

The content added here is the reading of squaring in a Cantor basis as the Gray code, the exact range $k\le\nu$ for maps of sets in Theorem B(a) and (e), the behaviour of nonlinear bijections in (d), and the identification of the corner cubes in Theorem C. All of it follows quickly from the classical facts. A short literature search found no source for these statements. The search was limited, and no claim of priority is made.

## 9. Finite checks

The program [frobenius-filtration-gray-code.py](frobenius-filtration-gray-code.py) uses only the Python standard library and exact arithmetic, and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/frobenius-filtration-gray-code.py
```

It prints one line per check and ends with `105 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 15 seconds of processor time. The letter at the start of a line names the theorem.

| Statement | Range checked |
| --- | --- |
| Theorem A(a) to (d) | all invariant subspaces, found by closing one-vector submodules under sums, for $\mathbb F_{2^n}$ with $n\le9$, $\mathbb F_{3^n}$ with $n\le6$, $\mathbb F_{5^n}$ with $n\le4$, $\mathbb F_{7^n}$ with $n\le3$ |
| $\mathbb F_{2^{20}}$ | the 25 kernels, the longest chain, the absence of a complete flag, $\dim\ker N^k$ for $k\le6$ |
| Theorem A(c) over a larger field | $K=\mathbb F_4$ and $n\le5$ |
| Theorem A(e) | traces for $p^a=1,2,4,8,16$ with $p=2$, $3,9$ with $p=3$, 5 and 7; the field criterion, the orthogonal spaces for the same cases except 16; the normal elements for the cases with at most 7000 field elements |
| Theorem A(f) | group algebras over $\mathbb F_2$ of 17 groups of order at most 12, over $\mathbb F_3$ of 16 groups of order at most 9 |
| Theorem B(a) | cycle types for $n\le12$ and $n=16$ |
| Theorem B(b), (c) | all linear maps for $n\le4$; all $\theta$ for $n=2,4,8$ |
| Theorem B(d) | the example, and all equivariant bijections for $n=4$ |
| Theorem B(e) | orbit counts for every $k\le n$ and one linear map for every $k\le\nu$, with $n\le24$, 13, 11, 8 for $p=2,3,5,7$; all linear maps for a few small cases |
| Theorem C | every cell for $L=1,2,4$; every value on one axis for $L=8,16$; the inner four bits and the obstruction at the fifth bit for $L=20$ |

For $n=4$ the program finds 1536 equivariant bijections. Of these, 512 map $W_3$ onto $\ker\mathrm{Tr}$, 768 fix 0 and 8 are linear. The numbers 1536, 512 and 768 rest on this computation and are not used elsewhere. For $\mathbb F_{2^{20}}$ the program checks that the 25 kernels are distinct and invariant. That there are no others follows from Theorem A(a) and is not tested separately. The theorems are proved above for all stated fields, degrees and depths, and the checks only test them.
