# Local rules that look the same at every scale

Enlarge every cell of a grid to a block of side $b$, run a local rule for $b$ steps, and compare with one step of the same rule on the original grid. For which rules is the enlarged picture always exactly the same? This note answers the question for three kinds of rules. A rule that lights all neighbours in a fixed set has the property exactly if the set is a box. For linear rules there is a complete algebraic criterion over fields and over $\mathbb Z/n$. For two-colour rules on a line the outcome is rigid: a rule that passes the test for two essentially different block sides, one of them even, for example 2 and 3, is constant or a maximum or a minimum over an interval, and passes it for all $b$. In two dimensions there are further exact rules, and we determine an infinite family of them.

## 1. The question

[Section 39.16](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch39-s46-discrete-infinitely-nested-unit-cell-universe-gr-qm-selfref-synthesis.md) of *Geometric Intuition for Quantum Computing* describes a world of cells nested in larger cells. Two ticks on the finer level are to match one tick on the coarser level, so that the signal speed in Eq. (39.16.2) is the same on all levels. [Section 38.48](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch38-s48-fractal-isomorphic-hierarchy-and-1to2-spatiotemporal-renormalization.md) examines this law on finite grids of blocks, in two forms. In the weak form the fine picture is read block by block, and a block counts as lit if all its cells are lit. In the strong form the fine picture itself has to be the enlarged coarse picture. For the six-neighbour step, in which a cell lights itself and its face neighbours, the weak form holds in a window of two blocks per axis and fails in general from three blocks per axis on. For the king step, in which a cell lights itself and all cells that touch it, also over an edge or a corner, the strong form is proved for every block side. The section then says that keeping the equality at every level requires the king step.

This note studies the strong form on the infinite grid, for arbitrary local rules. There are four questions.

- Is the king step really the only possibility, and what is the reason?
- Which rules of a different kind satisfy the law, for example rules that add modulo 2?
- If a rule satisfies the law for one block side, for which other block sides does it hold?
- Does a rule that satisfies the law on all scales have to be of a simple type?

## 2. Definitions

Let $d\ge1$ and let $A$ be a set, the *alphabet*. A *configuration* is a function $x:\mathbb Z^d\to A$. For $b\ge1$ put $B_b=\lbrace0,\dots,b-1\rbrace^d$. The *inflation* $I_b$ enlarges each cell to a block:

$$
(I_bx)(v)=x(\lfloor v/b\rfloor),
$$

with the floor taken in every coordinate. For $A=\lbrace0,1\rbrace$ a configuration is the same as the set $X\subset\mathbb Z^d$ of its ones, and $I_bX=bX+B_b$. The shift by $p$ is $(\sigma^px)(v)=x(v-p)$.

A *cellular automaton*, here also called a *rule*, is a map $F$ of the form $(Fx)(v)=f\bigl((x(v+u))_{u\in U}\bigr)$ with a finite set $U\subset\mathbb Z^d$, the *window*. Every rule commutes with shifts. The *scale law* for the block side $b$ is

$$
F^bI_b=I_bF.\qquad(L_b)
$$

In words: $b$ fine steps after enlarging equal one coarse step before enlarging, for every configuration. The set of exact scales is $S(F)=\lbrace b\ge1:(L_b)\text{ holds}\rbrace$. Always $1\in S(F)$.

Two integers $\alpha,\beta\ge2$ are *multiplicatively independent* if $\alpha^m=\beta^n$ with integers $m,n$ holds only for $m=n=0$. For example 2 and 3 are independent, and so are 2 and 6, but 4 and 8 are not.

The following facts are used throughout.

- $I_bI_c=I_{bc}$, because $\lfloor\lfloor v/b\rfloor/c\rfloor=\lfloor v/(bc)\rfloor$. The map $I_b$ is injective, and $I_b\sigma^p=\sigma^{bp}I_b$.
- If $F$ satisfies $(L_b)$, then so does $\sigma^pF$, since $(\sigma^pF)^bI_b=\sigma^{bp}F^bI_b=\sigma^{bp}I_bF=I_b\sigma^pF$.
- For $A=\lbrace0,1\rbrace$ let $\neg$ be the exchange of 0 and 1 in every cell. Then $\neg I_b=I_b\neg$, so $F$ and its *dual* $\neg F\neg$ satisfy the law for the same $b$. The dual of a maximum is a minimum.

## 3. Results

**Theorem 0 (the set of exact scales).** Let $F$ be a rule over any alphabet and in any dimension.

- (a) If $b,c\in S(F)$, then $bc\in S(F)$. If $b,bc\in S(F)$, then $c\in S(F)$.
- (b) $S(F)$ is $\lbrace1\rbrace$, or $\lbrace g^k:k\ge0\rbrace$ for one integer $g\ge2$, or it contains two multiplicatively independent integers.

**Theorem A (sums of sets).** Let $N\subset\mathbb Z^d$ be finite or infinite and $F_N(X)=X+N$. For all $b$ and $X$ we have $I_bF_N(X)\subset F_N^bI_b(X)$. Let $b\ge2$. Equality holds for all $X$ if and only if $N$ is empty or a product $N_1\times\dots\times N_d$ of nonempty intervals of $\mathbb Z$, which may be unbounded.

The condition does not depend on $b$. So one block side $b\ge2$ decides all others.

**Theorem B (linear rules).** Let $R$ be a commutative ring with 1. For a Laurent polynomial $p=\sum_vc_vx^v\in R[\mathbb Z^d]$ let $F_p$ be multiplication by $p$ on the functions $\mathbb Z^d\to R$, that is $(F_pf)(w)=\sum_vc_vf(w-v)$. Then $F_p$ satisfies $(L_b)$ if and only if

$$
p(x)^b=p(x^b),\qquad p(x^b)=\sum_vc_vx^{bv}.
$$

Let $R=k$ be an integral domain and $b\ge2$.

1. If $\mathrm{char}k=0$, or if $b$ is not a power of $\mathrm{char}k$, this holds exactly for $p=0$ and $p=cx^v$ with $c^{b-1}=1$.
2. If $\mathrm{char}k=\ell>0$ and $b=\ell^e$ with $e\ge1$, it holds if and only if every coefficient $c$ of $p$ satisfies $c^b=c$. For $k=\mathbb F_\ell$ this is every $p$.

**Theorem B′ (linear rules modulo $n$).** Over $\mathbb Z/n$ the law holds if and only if it holds modulo each prime power that exactly divides $n$. Let $R=\mathbb Z/\ell^k$ with $\ell$ prime and $k\ge1$, and let $b\ge2$.

1. If $b$ is not a power of $\ell$, then $F_p$ satisfies $(L_b)$ if and only if $p=0$ or $p=cx^v$ with $c^{b-1}=1$.
2. If $b=\ell^e$ with $e\ge1$, then $F_p$ satisfies $(L_b)$ if and only if $p=0$ or $p=x^ag(x)^{\ell^{k-1}}$ with $a\in\mathbb Z^d$ and $g\in R[\mathbb Z^d]$.

For example, over $\mathbb Z/4$ the rule $(1+x)^2=1+2x+x^2$ satisfies $(L_2)$, and $1+x$ does not.

**Theorem C (two colours on a line).** Let $F$ be a rule on $\lbrace0,1\rbrace^{\mathbb Z}$. Exactly one of the following holds.

1. $S(F)$ is the set of all positive integers. Then $F$ is constant, or $F(x)_i=\max_{u\in K}x_{i+u}$, or $F(x)_i=\min_{u\in K}x_{i+u}$, with a nonempty finite interval $K\subset\mathbb Z$. For one-point intervals these are the shifts.
2. $S(F)$ is the set of odd positive integers. Then $F=\neg\sigma^p$ for some $p$.
3. $S(F)=\lbrace g^k:k\ge0\rbrace$ for one integer $g\ge2$.
4. $S(F)=\lbrace1\rbrace$.

All rules named in 1 and 2 have the stated $S(F)$. In particular, if $(L_\alpha)$ and $(L_\beta)$ hold for multiplicatively independent $\alpha,\beta$, then $F$ is one of the rules in 1 and 2, and one of the rules in 1 if $\alpha$ or $\beta$ is even.

**Theorem D (nested maxima and minima).** Let $W_1,\dots,W_d$ be nonempty finite intervals of $\mathbb Z$, $Q_1,\dots,Q_d\in\lbrace\max,\min\rbrace$ and $a(1),\dots,a(d)$ an order of the axes. On $\lbrace0,1\rbrace^{\mathbb Z^d}$ let

$$
(Fx)(v)=\mathop{Q_1}_{i_1\in W_1}\ \mathop{Q_2}_{i_2\in W_2}\cdots\mathop{Q_d}_{i_d\in W_d}\ x\bigl(v+i_1e_{a(1)}+\dots+i_de_{a(d)}\bigr).
$$

Delete the axes with $\lvert W_k\rvert=1$. Call the longest initial run of equal operations among the remaining ones the *first block*. For each $b\ge2$ the law $(L_b)$ holds if and only if $\lvert W_k\rvert=2$ for every remaining axis outside the first block.

If no axis is left outside the first block, the condition is empty and the law holds. Then $F$ is a shift, or a maximum or minimum over a box. For $d\ge2$ there are infinitely many other rules that satisfy the law for all $b$, for instance $\max_{0\le i\le h}\min_{0\le j\le1}x(u+i,v+j)$ with $h\ge1$.

**Theorem E (windows of four cells in the plane).** For a two-colour rule on $\mathbb Z^2$ with window $\lbrace0,1\rbrace^2$ write

$$
a=x(u,v),\quad b=x(u+1,v),\quad c=x(u,v+1),\quad d=x(u+1,v+1).
$$

The following are equivalent: $(L_2)$ and $(L_3)$ hold; $(L_b)$ holds for all $b\ge1$; the rule is one of the following 24. These are the 2 constants, the 4 shifts $a,b,c,d$, the OR and the AND over each of $ab$, $cd$, $ac$, $bd$, $abcd$, and the 8 rules

$$
ac\lor bd\lor\varepsilon,\qquad ab\lor cd\lor\varepsilon,\qquad\varepsilon\in\lbrace0,\ bc,\ ad,\ bc\lor ad\rbrace,
$$

where products are ANDs. That the 24 rules satisfy the law for all $b$ is proved below. That no other rule satisfies $(L_2)$ and $(L_3)$ is an exhaustive computation over all 65536 rules.

**Corollary F.**

1. Let $F$ be a map on subsets of $\mathbb Z^d$ that commutes with shifts, with arbitrary unions (including the empty union) and with all permutations and reflections of the axes, and let $F(\lbrace0\rbrace)\subset\lbrace-1,0,1\rbrace^d$. Then $F$ satisfies $(L_b)$ for one $b\ge2$, equivalently for every $b\ge2$, if and only if $F$ is constantly empty, the identity, or the king step $X\mapsto X+\lbrace-1,0,1\rbrace^d$. For $d\ge2$ the step to the $2d$ face neighbours, with or without the cell itself, fails for every $b\ge2$.
2. Let $F$ be a rule on $\lbrace0,1\rbrace^{\mathbb Z^d}$ that satisfies the law for two multiplicatively independent block sides. For each axis, the rule that $F$ induces on the configurations that depend only on this coordinate is one of the rules in parts 1 and 2 of Theorem C.

So the reason behind the king step is that its neighbourhood is a box. Among steps of radius 1 with the symmetry of the cube the king step is the only nontrivial one with the law. Without the symmetry every box works.

## 4. Proof of Theorem 0

(a) From $F^bI_b=I_bF$ we get $F^{bc}I_b=I_bF^c$ by applying it $c$ times. Hence $F^{bc}I_{bc}=F^{bc}I_bI_c=I_bF^cI_c$. If $c\in S(F)$, this equals $I_bI_cF=I_{bc}F$, so $bc\in S(F)$. If instead $bc\in S(F)$, then $I_bF^cI_c=I_{bc}F=I_bI_cF$, and $c\in S(F)$ because $I_b$ is injective.

(b) Suppose $S=S(F)\ne\lbrace1\rbrace$ and any two elements of $S\setminus\lbrace1\rbrace$ are multiplicatively dependent. Let $g=\min(S\setminus\lbrace1\rbrace)$ and $s\in S\setminus\lbrace1\rbrace$. There are $m,n$, not both 0, with $s^m=g^n$. Then both are nonzero and have the same sign, so we may take $m,n\ge1$. Let $k\ge0$ be the largest integer with $g^k\le s$, and $\rho=s/g^k$, so $1\le\rho<g$. Then $\rho^m=g^{n-km}$ is at least 1, so $n-km\ge0$ and $\rho^m$ is an integer. A rational number with an integral power is an integer, so $\rho$ is an integer. By (a), $g^k\in S$, and from $g^k\rho=s\in S$ it follows that $\rho\in S$. Since $\rho<g$, we get $\rho=1$. So $S\subset\lbrace g^k\rbrace$, and equality holds by (a). ∎

**Lemma 1 (scales that are close together).** Let $S$ be a set of positive integers that contains 1, is closed under multiplication and contains two multiplicatively independent integers $\alpha,\beta$. For all $\delta>0$, $h\ge1$ and $M\ge1$ there are $b<b'$ in $S$ with $b\ge M$, $b'\equiv b\bmod h$ and $b'<(1+\delta)b$.

*Proof.* The quotient $\log\alpha/\log\beta$ is irrational, so the numbers $m\log\alpha+n\log\beta$ with $m,n\in\mathbb Z$ are dense in $\mathbb R$. Choose $\theta=\alpha^m\beta^n$ with $\theta>1$ and $\theta^h<1+\delta$. Collecting positive and negative exponents we write $\theta=u/v$ with $u,v\in S$. Choose $w\in S$ with $w\ge M$, for example a power of $\alpha$. The $h+1$ numbers $wu^iv^{h-i}$ with $0\le i\le h$ are in $S$, are at least $M$, and increase strictly with $i$. Two of them, for $i<i'$, are congruent modulo $h$. Their quotient is $\theta^{i'-i}\le\theta^h<1+\delta$. ∎

## 5. Proof of Theorem A

Write $N^{(b)}=N+\dots+N$ with $b$ terms. Then

$$
F_N^bI_b(X)=bX+B_b+N^{(b)},\qquad I_bF_N(X)=bX+bN+B_b.
$$

Since $bn=n+\dots+n$, we have $bN\subset N^{(b)}$, which gives the inclusion. Taking $X=\lbrace0\rbrace$ for one direction we see that $(L_b)$ is equivalent to

$$
N^{(b)}+B_b=bN+B_b. \tag{1}
$$

For empty $N$ this is clear. Let $N$ be nonempty.

**Boxes satisfy (1).** Let $K\subset\mathbb Z$ be a nonempty interval with infimum $\lambda$ and supremum $\mu$, possibly infinite. Then $K^{(b)}$ is the interval from $b\lambda$ to $b\mu$. So $K^{(b)}+\lbrace0,\dots,b-1\rbrace$ is the interval from $b\lambda$ to $b\mu+b-1$, and this equals $bK+\lbrace0,\dots,b-1\rbrace$. For $N=\prod N_i$ we have $N^{(b)}=\prod N_i^{(b)}$, and $B_b$ is a product as well. So (1) holds in each coordinate.

**Sets with (1) are boxes.** Let $b\ge2$ and assume (1). Every $z\in\mathbb Z^d$ is $b\lfloor z/b\rfloor+c$ with a unique $c\in B_b$. So $z\in bN+B_b$ if and only if $\lfloor z/b\rfloor\in N$.

*Step 1.* Let $n,m\in N$ and $\Delta=m-n$. For $c\in B_b$ the vector $(b-1)n+m+c=bn+(\Delta+c)$ is in $N^{(b)}+B_b$, so $n+\lfloor(\Delta+c)/b\rfloor\in N$. As $c_i$ runs through $0,\dots,b-1$, the number $\lfloor(\Delta_i+c_i)/b\rfloor$ takes the values $\lfloor\Delta_i/b\rfloor$ and $\lceil\Delta_i/b\rceil$. The coordinates are independent. Hence

$$
n+\prod_i\lbrace\lfloor\Delta_i/b\rfloor,\lceil\Delta_i/b\rceil\rbrace\subset N. \tag{2}
$$

*Step 2: $N$ contains with two points the box between them.* For $n,m\in\mathbb Z^d$ let $[n,m]$ be the set of all $p$ such that each $p_i$ lies between $n_i$ and $m_i$. We show by induction on $D=\sum_i\lvert m_i-n_i\rvert$ that $n,m\in N$ implies $[n,m]\subset N$. If all $\lvert\Delta_i\rvert\le1$, then $\lbrace\lfloor\Delta_i/b\rfloor,\lceil\Delta_i/b\rceil\rbrace=\lbrace0,\Delta_i\rbrace$ because $b\ge2$, and (2) is the claim. Otherwise $\lvert\Delta_j\rvert\ge2$ for some $j$. Let $q_i=n_i+\lceil\Delta_i/b\rceil$ if $\Delta_i\ge0$ and $q_i=n_i+\lfloor\Delta_i/b\rfloor$ if $\Delta_i<0$. Then $q\in N$ by (2), $q\in[n,m]$, and $0<\lvert q_j-n_j\rvert<\lvert\Delta_j\rvert$, since $1\le\lceil t/b\rceil\le\lceil t/2\rceil<t$ for integers $t\ge2$. So the distances from $n$ to $q$ and from $q$ to $m$ are smaller than $D$, and by induction $[n,q]\subset N$ and $[q,m]\subset N$.

Let $p\in[n,m]$. Define $p^-$ and $p^+$ in each coordinate. If $p_i$ lies between $n_i$ and $q_i$, let $p_i^-=p_i$, otherwise $p_i^-=q_i$. If $p_i$ lies between $q_i$ and $m_i$, let $p_i^+=p_i$, otherwise $p_i^+=q_i$. Then $p^-\in[n,q]\subset N$ and $p^+\in[q,m]\subset N$. As $q_i$ lies between $n_i$ and $m_i$, at least one of the two cases with $p_i$ occurs. So $p_i$ lies between $p_i^-$ and $p_i^+$, that is $p\in[p^-,p^+]$, and

$$
\sum_i\lvert p_i^+-p_i^-\rvert\le\sum_i\lvert p_i-q_i\rvert\le\sum_i\max(\lvert q_i-n_i\rvert,\lvert m_i-q_i\rvert)<\sum_i\lvert\Delta_i\rvert=D.
$$

The last inequality is strict because of the $j$-th term. By induction $p\in N$.

*Step 3: $N$ is a product of intervals.* If $n,n'\in N$, then the coordinatewise minimum and maximum of $n$ and $n'$ are in $[n,n']\subset N$. Let $N_i$ be the $i$-th projection of $N$ and $p\in\prod N_i$. Choose $n^{(i)}\in N$ with $i$-th coordinate $p_i$. The coordinatewise minimum $l$ and maximum $u$ of $n^{(1)},\dots,n^{(d)}$ are in $N$, and $l_i\le p_i\le u_i$. So $p\in[l,u]\subset N$, and $N=\prod N_i$. If $s<t<s'$ with $s,s'\in N_i$, take $n,n'\in N$ with $i$-th coordinates $s,s'$. Replacing the $i$-th coordinate of $n$ by $t$ gives a point of $[n,n']\subset N$. So $N_i$ is an interval. ∎

**Proof of Corollary F.1.** Since $F$ commutes with shifts and arbitrary unions, $F=F_N$ with $N=F(\lbrace0\rbrace)$, a subset of $\lbrace-1,0,1\rbrace^d$ that is invariant under permutations and reflections of the axes. If $N$ is nonempty and $(L_b)$ holds, then $N=\prod N_i$, all $N_i$ are equal, and $N_i=-N_i$ is an interval in $\lbrace-1,0,1\rbrace$. So $N_i$ is $\lbrace0\rbrace$ or $\lbrace-1,0,1\rbrace$. Conversely these are boxes. For $d\ge2$ the set of face neighbours, with or without 0, is neither of the two. ∎

## 6. Proof of Theorem B

We identify a function $f$ with finite support with the polynomial $\sum f(v)x^v$. Then $I_bf=f(x^b)q_b$ with $q_b=\prod_i(1+x_i+\dots+x_i^{b-1})$. So

$$
F_p^bI_bf=p^bf(x^b)q_b,\qquad I_bF_pf=p(x^b)f(x^b)q_b.
$$

If $p^b=p(x^b)$, these agree for all $f$ with finite support. Then they agree for all $f$, because the value at a cell depends on finitely many values of $f$. Conversely $f=1$ gives $(p^b-p(x^b))q_b=0$. Order $\mathbb Z^d$ lexicographically, which is compatible with addition. The highest coefficient of $q_b$ is 1, so the product of $q_b$ with a nonzero polynomial is nonzero. Hence $p^b=p(x^b)$. This holds over every commutative ring.

Now let $k$ be an integral domain and $b\ge2$. If $\mathrm{char}k=\ell$ and $b=\ell^e$, then $p^b=\sum c_v^bx^{bv}$, and part 2 follows by comparing coefficients.

For part 1 put $q=1$ and $m=b$ if $\mathrm{char}k=0$. If $\mathrm{char}k=\ell$, write $b=qm$ with $q$ a power of $\ell$ and $\ell\nmid m$. By assumption $m\ge2$. In both cases $m\ne0$ in $k$ and $p^q=\sum c_v^qx^{qv}$. Suppose $p^b=p(x^b)$ and $p$ has at least two terms. Let $v>w$ be the two largest exponents, and consider the exponent $z=q((m-1)v+w)$ in $p^b=(p^q)^m$. A product of terms of $p^q$ with the exponents $qu_1,\dots,qu_m$ contributes to $z$ if $\sum u_i=(m-1)v+w$. If all $u_i=v$, the sum is too large. If two or more $u_i$ differ from $v$, they are at most $w$, and the sum is at most $(m-2)v+2w<(m-1)v+w$. So exactly one $u_i$ is different from $v$, and it equals $w$. The coefficient of $x^z$ in $p^b$ is therefore $mc_v^{q(m-1)}c_w^q\ne0$. So $z=bu=qmu$ for some exponent $u$ of $p$, that is $mu=(m-1)v+w$. Then $mw<mu<mv$ and $w<u<v$, but there is no exponent of $p$ between $w$ and $v$. So $p=0$ or $p=cx^v$. In the second case $c^bx^{bv}=cx^{bv}$ means $c^{b-1}=1$. The converse is clear. ∎

*Remark.* Let $k$ have characteristic $\ell$ and let $p$ have at least two terms. By Theorem B, $S(F_p)$ consists of the powers of $\ell^e$ if $\mathbb F_{\ell^e}$ is the field generated by the coefficients of $p$, and $S(F_p)=\lbrace1\rbrace$ if this field is infinite. So every prime power $g$ occurs in the second case of Theorem 0(b) for a suitable finite alphabet.

## 7. Proof of Theorem B′

The first sentence is the Chinese remainder theorem, applied to the equation $p^b=p(x^b)$. Let $R=\mathbb Z/\ell^k$. A bar denotes reduction modulo $\ell$. We use the standard fact

$$
P\equiv Q\bmod\ell\ \Longrightarrow\ P^{\ell^i}\equiv Q^{\ell^i}\bmod\ell^{i+1}\qquad(P,Q\in\mathbb Z[\mathbb Z^d]), \tag{3}
$$

which follows by induction from $(Q+\ell^iT)^\ell\equiv Q^\ell\bmod\ell^{i+1}$ for $i\ge1$. We say that $p$ satisfies $(L_b)$ if $p^b=p(x^b)$.

**Uniqueness.** *If $p_1,p_2\in R[\mathbb Z^d]$ satisfy $(L_b)$ for the same $b=\ell^e$ with $e\ge1$, and $\bar p_1=\bar p_2$, then $p_1=p_2$.* Take a multiple $M$ of $e$ with $M\ge k-1$. By Theorem 0(a), $p_i^{\ell^M}=p_i(x^{\ell^M})$, and by (3), $p_1^{\ell^M}=p_2^{\ell^M}$ in $R[\mathbb Z^d]$. The substitution $x\mapsto x^{\ell^M}$ is injective, so $p_1=p_2$.

**Part 2, the condition is sufficient.** Over $\mathbb F_\ell$ we have $\bar g^b=\bar g(x^b)$ for $b=\ell^e$. By (3) with $i=k-1$ it follows that $(g^b)^{\ell^{k-1}}=g(x^b)^{\ell^{k-1}}$ in $R[\mathbb Z^d]$. So $g^{\ell^{k-1}}$ satisfies $(L_b)$. So does $x^a$, and products of solutions are solutions.

**Part 2, the condition is necessary.** Let $p$ satisfy $(L_b)$ with $b=\ell^e$. Both $p^\ell$ and $p(x^\ell)$ satisfy $(L_b)$, and they have the same reduction. By uniqueness they are equal, so $p$ satisfies $(L_\ell)$, and hence $(L_{\ell^i})$ for all $i$. If $\bar p=0$, then $p=0$ by uniqueness. Let $\bar p\ne0$.

*Claim: the exponents of $\bar p$ lie in one class of $\mathbb Z^d$ modulo $\ell^{k-1}$.* Let $j\le k-1$ be maximal such that they lie in one class modulo $\ell^j$, and suppose $j<k-1$. After multiplying $p$ by a monomial we may assume that this class is $\ell^j\mathbb Z^d$. So $\bar p=\bar h(x^{\ell^j})$ for some $h\in R[\mathbb Z^d]$. As $j$ is maximal, the exponents of $\bar h$ do not lie in one class modulo $\ell$. So there are two of them, $u$ and $u'$, and an index $i$ with $u_i\not\equiv u_i'\bmod\ell$. Let $D=x_i\partial/\partial x_i$, that is $Dx^v=v_ix^v$. This is a derivation, and $D(P(x^t))=t(DP)(x^t)$. Comparing the coefficients at $u$ and $u'$ we see that $D\bar h$ is not of the form $c\bar h$ with $c\in\mathbb F_\ell$.

First we work modulo $\ell^{j+1}$. There $h^{\ell^j}$ satisfies $(L_\ell)$ by the sufficient condition, and its reduction is $\bar h^{\ell^j}=\bar h(x^{\ell^j})=\bar p$. By uniqueness $p\equiv h^{\ell^j}\bmod\ell^{j+1}$, so

$$
Dp\equiv\ell^jh^{\ell^j-1}Dh\bmod\ell^{j+1}. \tag{4}
$$

Now we work over $R$. Since $p\equiv h(x^{\ell^j})\bmod\ell$, (3) gives $p(x^{\ell^{k-1}})=p^{\ell^{k-1}}=h(x^{\ell^j})^{\ell^{k-1}}$. Put $Q=\ell^{k-1-j}$. Both sides arise by the injective substitution $x\mapsto x^{\ell^j}$, so $p(x^Q)=h(x)^{\ell^{k-1}}$. Apply $D$. This gives $Q(Dp)(x^Q)=\ell^{k-1}h^{\ell^{k-1}-1}Dh$. Insert (4). The error term is divisible by $Q\ell^{j+1}=\ell^k$, so $\ell^{k-1}(h^{\ell^j-1}Dh)(x^Q)=\ell^{k-1}h^{\ell^{k-1}-1}Dh$ in $R[\mathbb Z^d]$. Over $\mathbb F_\ell$ this means

$$
(\bar h^{\ell^j-1}D\bar h)(x^Q)=\bar h^{\ell^{k-1}-1}D\bar h.
$$

The left side is $(\bar h^{\ell^j-1}D\bar h)^Q=\bar h^{\ell^{k-1}-Q}(D\bar h)^Q$. Since $\mathbb F_\ell[\mathbb Z^d]$ is an integral domain, we may cancel and get $(D\bar h)^Q=\bar h^{Q-1}D\bar h$. Here $Q$ is a power of $\ell$ and $Q\ge\ell$, so $T^Q-TS^{Q-1}=\prod_{c\in\mathbb F_Q}(T-cS)$. As $\mathbb F_Q[\mathbb Z^d]$ is an integral domain, $D\bar h=c\bar h$ for some $c\in\mathbb F_Q$. Comparing a nonzero coefficient of $\bar h$ gives $c\in\mathbb F_\ell$, a contradiction. This proves the claim.

By the claim $\bar p=x^a\bar g(x^{\ell^{k-1}})=x^a\bar g^{\ell^{k-1}}$ for some $g\in R[\mathbb Z^d]$. The polynomial $x^ag^{\ell^{k-1}}$ satisfies $(L_b)$ and has the same reduction as $p$. By uniqueness it equals $p$.

**Part 1.** Let $b\ge2$ be no power of $\ell$ and $p^b=p(x^b)$. If $\bar p=0$, then $p(x^{b^i})=p^{b^i}=0$ as soon as $b^i\ge k$, so $p=0$. Otherwise Theorem B over $\mathbb F_\ell$ gives $\bar p=\bar cx^v$ with $\bar c\ne0$. Write $p=cx^v+n$, where $c$ is a unit, $n$ has no term $x^v$, and all coefficients of $n$ are divisible by $\ell$. Suppose $n\ne0$. Let $s$ be maximal such that $\ell^s$ divides $n$. Then $1\le s<k$ and $n=\ell^sr$ with $\bar r\ne0$, where $r$ has no term $x^v$. As $2s\ge s+1$, we have modulo $\ell^{s+1}$

$$
p^b\equiv c^bx^{bv}+bc^{b-1}x^{(b-1)v}\ell^sr,\qquad p(x^b)\equiv cx^{bv}+\ell^sr(x^b).
$$

In neither expression does the second summand contain $x^{bv}$. So over $\mathbb F_\ell$ we get $\bar r(x^b)=\bar b\bar c^{b-1}x^{(b-1)v}\bar r$. The left side is not 0. Comparing the largest exponent $w$ of $\bar r$ on both sides gives $bw=(b-1)v+w$, so $w=v$, a contradiction. Hence $p=cx^v$ and $c^b=c$. The converse is clear. ∎

## 8. Proof of Theorem C

**The rules in 1 and 2.** Constants satisfy all $(L_b)$. The maximum over $K$ is $F_N$ with the interval $N=-K$, so Theorem A applies, and the minimum is its dual. For $F=\neg\sigma^p$ we have $F^bI_b=\neg^b\sigma^{pb}I_b=I_b\neg^b\sigma^p$. This equals $I_b\neg\sigma^p$ if and only if $b$ is odd. By Theorem 0(b) it remains to show the following.

> (∗) If $S=S(F)$ contains two multiplicatively independent integers, then $F$ is one of the rules in 1 or 2.

**Notation.** Fix $r\ge1$ such that $F(x)_i$ depends only on $x_{i-r},\dots,x_{i+r}$. We say that $F$ has radius $r$. Then $F^t$ has radius $rt$. Let $\mathbf 0,\mathbf 1$ be the constant configurations. Let $s$ be the configuration with ones exactly on $[0,\infty)$, and $s'=\neg s$. A *wall* of $y$ is a $P\in\mathbb Z$ with $y_{P-1}\ne y_P$. A *run* is a maximal interval on which $y$ is constant. We have $I_bs=s$ and $I_bs'=s'$. If $y$ has the walls $P_1<P_2<\dots$, then $I_by$ has the walls $bP_1<bP_2<\dots$, so different walls of $I_by$ have distance at least $b$.

**Step 1: constant configurations.** $F$ maps the constant configuration with value $a$ to the one with value $\varphi(a)$ for some $\varphi:\lbrace0,1\rbrace\to\lbrace0,1\rbrace$. By $(L_b)$ we have $\varphi^b=\varphi$ for $b\in S$. So $\varphi$ is constant, or the identity, or the exchange of 0 and 1, and in the last case all elements of $S$ are odd.

**Step 2: one wall.** *Let $w\in\lbrace s,s'\rbrace$. If $\varphi$ is constant with value $\alpha$, then $F(w)$ is constant with value $\alpha$. If $\varphi$ is injective, then $F(w)$ has exactly one wall.*

For $t\ge1$ the configuration $F^t(w)$ has the value $\varphi^t(w_{-1})$ on $(-\infty,-rt-1]$ and $\varphi^t(w_0)$ on $[rt,\infty)$, so its walls lie in $[-rt,rt]$. By Lemma 1 there are $b<b'$ in $S$ such that $t=b'-b$ satisfies $4rt<b$. For $y=F(w)$ we have

$$
F^t(I_by)=F^tF^b(w)=F^{b'}(w)=I_{b'}y. \tag{5}
$$

*Case $\varphi\equiv\alpha$.* The value of $y$ near $\pm\infty$ is $\alpha$. Suppose $y$ is not constant. Then it has a finite run $[P,P')$ with the value $1-\alpha$, and $\lvert P\rvert,\lvert P'\rvert\le r$. The configuration $I_by$ has the value $1-\alpha$ on $[bP,bP')$, so $F^t(I_by)$ has the value $\varphi^t(1-\alpha)=\alpha$ on $[bP+rt,bP'-rt)$. By (5) this is the value of $I_{b'}y$ there. But $I_{b'}y$ has the value $1-\alpha$ on $[b'P,b'P')$. We have $b'P\le bP+rt$ and $b'P'\ge bP'-rt$. The cell $bP+rt$ lies in both intervals, because $b(P'-P)\ge b>2rt$. This is a contradiction.

*Case $\varphi$ injective.* The values of $y$ near $-\infty$ and $+\infty$ differ, so $y$ has a wall. Let $P$ be its first wall, and let $w^\ast\in\lbrace s,s'\rbrace$ be the configuration whose value on the left is $y_{P-1}=\varphi(w_{-1})$. So $w^\ast=w$ if $\varphi$ is the identity, and $w^\ast=\neg w$ if $\varphi$ is the exchange. On $[bP-b,bP+b-1]$ the configuration $I_by$ coincides with $\sigma^{bP}w^\ast$. By (5), $I_{b'}y$ coincides with $\sigma^{bP}F^t(w^\ast)$ on $[bP-b+rt,bP+b-1-rt]$. All walls of $\sigma^{bP}F^t(w^\ast)$ lie in $[bP-rt,bP+rt]$. As $b>4rt$, the interval $[bP-rt-1,bP+rt]$ is contained in the interval of coincidence, so they are walls of $I_{b'}y$. Different walls of $I_{b'}y$ have distance at least $b'>2rt$. So $F^t(w^\ast)$ has at most one wall, and it has exactly one because $\varphi^t$ is injective. If $\varphi$ is the exchange, $b$ and $b'$ are odd and $t$ is even. So $\varphi^t$ is the identity in both cases, and $F^t(w^\ast)=\sigma^ew^\ast$ for some $e$. Hence $F^{nt}(w^\ast)=\sigma^{ne}w^\ast$ for all $n\ge0$.

Now take $\beta\in S$ with $\beta>2rt$, and write $\beta=nt+\rho$ with $0\le\rho<t$. Then $I_\beta F(w^\ast)=F^\beta(w^\ast)=F^\rho(\sigma^{ne}w^\ast)$. All its walls lie in $[ne-r\rho,ne+r\rho]$, an interval of length less than $\beta$, and different walls have distance at least $\beta$. So $F(w^\ast)$ has at most one wall, and exactly one because $\varphi$ is injective. As $w$ runs through $\lbrace s,s'\rbrace$, so does $w^\ast$. This proves Step 2.

**Step 3: long runs.** If all runs of $x$ have length at least $2r$, then each window $x_{i-r},\dots,x_{i+r}$ contains at most one change of value. Such a word also occurs in $\mathbf 0$, $\mathbf 1$, $s$ or $s'$. Hence:

> (∗∗) If a rule $G$ of radius $r$ agrees with $F$ on $\mathbf 0,\mathbf 1,s,s'$, then $F(x)=G(x)$ for every $x$ all of whose runs have length at least $2r$.

*Case $\varphi\equiv\alpha$.* By Step 2, $F$ agrees on the four configurations with the constant rule of value $\alpha$. Let $b\in S$ with $b\ge2r$ and let $x$ be arbitrary. By (∗∗), $F(I_bx)$ is constant with value $\alpha$, so $I_bF(x)=F^b(I_bx)$ is as well. Hence $F(x)$ is constant with value $\alpha$, and $F$ is a constant rule.

*Case $\varphi$ the exchange.* By Step 2, $F(s)=\sigma^ps'$ and $F(s')=\sigma^qs$ with $\lvert p\rvert,\lvert q\rvert\le r$. Let $b\in S$ with $b>1$. It is odd. We have $F^2(s)=\sigma^{p+q}s$, so $\sigma^{bp}s'=I_bF(s)=F^b(s)=\sigma^{(p+q)(b-1)/2+p}s'$. Hence $(b-1)(q-p)/2=0$ and $p=q$. The rule $G=\neg\sigma^p$ has radius $r$ and agrees with $F$ on the four configurations. It preserves the lengths of runs. So for $b\in S$ with $b\ge2r$ repeated use of (∗∗) gives $F^b(I_bx)=G^b(I_bx)=I_bG(x)$, since $b$ is odd. So $I_bF(x)=I_bG(x)$ and $F=G$.

*Case $\varphi$ the identity.* By Step 2, $F(s)=\sigma^ps$ and $F(s')=\sigma^qs'$ with $\lvert p\rvert,\lvert q\rvert\le r$. Passing to the dual rule exchanges $p$ and $q$, keeps $S(F)$ and exchanges maxima and minima. So we may assume $p\le q$. Put $h=q-p$, so $0\le h\le2r$. Let $G(X)=X+[p,q]$ on subsets of $\mathbb Z$. This is a maximum over an interval and has radius $r$. We have $G(s)=\sigma^ps$, and $G(s')$ is the set $(-\infty,q-1]$, that is $\sigma^qs'$. So $G$ agrees with $F$ on the four configurations. We show that $F=G$. If $h=0$, then $G=\sigma^p$ preserves the lengths of runs, and $F^b(I_bx)=G^b(I_bx)=I_bG(x)$ for $b\in S$ with $b\ge2r$. So $F=G$. From now on let $h\ge1$.

**Step 4: a short gap closes.** For $L\ge0$ let $z_L$ be the configuration whose zeros are exactly the cells of $[0,L)$, so $z_0=\mathbf 1$. The zeros of $G(z_L)$ are the $i$ with $[i-q,i-p]\subset[0,L)$, that is the cells of $[q,L+p)$. So by (∗∗)

$$
F(z_L)=\sigma^qz_{L-h}\qquad\text{for }L\ge2r. \tag{6}
$$

*Claim: $F(z_l)=\mathbf 1$ for $1\le l\le h$.* By Lemma 1 there are $b<b'$ in $S$ with $b\ge4r$, $b'\equiv b\bmod h$ and $(b'-b)h\le b/2$. Write $b'-b=\kappa h$ with $\kappa\ge1$. We apply $F$ repeatedly to $z_{b'l}$. Formula (6) can be used $\kappa l$ times, because the length before each of these steps is at least $bl+h\ge2r$, and $b'l-h\kappa l=bl$. So $F^{\kappa l}(z_{b'l})=\sigma^{q\kappa l}z_{bl}$. Let $y=F(z_l)$. As $I_bz_l=z_{bl}$ and $b'-\kappa l=b+\kappa(h-l)$, we get

$$
I_{b'}y=F^{b'}(z_{b'l})=\sigma^{q\kappa l}F^{\kappa(h-l)}F^b(z_{bl})=\sigma^{q\kappa l}F^{\kappa(h-l)}(I_by).
$$

The configuration $y$ has the value 1 outside a finite set, because $\varphi(1)=1$. Let $n$ be the number of its zeros. The runs of $I_by$ have length at least $b$. As long as all runs have length at least $2r$, $F$ acts as $G$, which shortens every run of zeros by $h$ and lengthens the runs of ones. In $\kappa(h-l)$ steps the total shortening is at most $\kappa h\cdot h=(b'-b)h\le b/2$, so all runs keep a length of at least $b/2\ge2r$. Hence the number of zeros does not increase. Comparing both sides gives $b'n\le bn$, so $n=0$. This proves the claim.

**Step 5: closing takes bounded extra time.** Let $b\in S$ with $b\ge2r$ and $1\le l\le h$. Let $\tau$ be the least integer with $bl-h\tau<2r$. Then $1\le\tau\le b$, because $bl\ge2r$ and $bl-hb\le0$. By (6), $F^\tau(z_{bl})=\sigma^{q\tau}z_L$ with $L=bl-h\tau$ and $2r-h\le L\le2r-1$. By Step 4, $F^b(z_{bl})=I_bF(z_l)=\mathbf 1$, so $F^{b-\tau}(z_L)=\mathbf 1$. Let $\Lambda$ be the finite set of all $L$ that arise in this way from some such $b$ and $l$. For each $L\in\Lambda$ there is a $t$ with $F^t(z_L)=\mathbf 1$. Since $F(\mathbf 1)=\mathbf 1$, there is one $T$, depending only on $F$, with $F^t(z_L)=\mathbf 1$ for all $t\ge T$ and $L\in\Lambda$. Put $M=2rT$.

*Claim.* Let $b\in S$ with $b\ge2r$. Let $\zeta$ be a configuration whose zeros form one interval $[P,P')$ of length $bl$, where $l\ge1$ is an integer or $l=\infty$. In the latter case $P=-\infty$ or $P'=\infty$ or both. For $0\le t\le b$ the set $Z(t)$ of zeros of $F^t(\zeta)$ satisfies

$$
Z(t)\subset[P+qt-M,\ P'+pt+M).
$$

Moreover $Z(b)=\emptyset$ if $l\le h$, and $Z(b)=[P+qb,P'+pb)$ if $l>h$.

*Proof.* Let $l>h$. Before each of the first $b$ steps the run of zeros has length at least $bl-h(b-1)\ge b(h+1)-h(b-1)\ge2r$, and all other runs are infinite. So (∗∗) applies at each step, and $Z(t)=[P+qt,P'+pt)$ for $t\le b$. The case $l=\infty$ is the same with infinite ends. Now let $l\le h$, and let $\tau$ and $L$ be as above. For $t\le\tau$ again $Z(t)=[P+qt,P'+pt)$. For $\tau\le t\le\tau+T$ we use $F(\mathbf 1)=\mathbf 1$ and the fact that $F^{t-\tau}$ has radius $r(t-\tau)\le rT$. So $Z(t)\subset[P+q\tau-rT,P'+p\tau+rT)$, and $Z(t)=\emptyset$ if $L=0$. As $\lvert q\tau-qt\rvert$ and $\lvert p\tau-pt\rvert$ are at most $rT$, the inclusion follows. For $t\ge\tau+T$ we have $Z(t)=\emptyset$. Finally $\zeta=\sigma^PI_bz_l$, so $F^b(\zeta)=\mathbf 1$ by Step 4. ∎

**Step 6: different gaps do not influence each other.** Let $b\in S$ with $b\ge2M+2r$, and let $x$ be arbitrary. Let the runs of zeros of $x$ be $[\gamma_j,\alpha_j)$, numbered from left to right, with lengths $l_j\le\infty$. The runs of zeros of $I_bx$ are $[b\gamma_j,b\alpha_j)$, and $b\gamma_{j'}-b\alpha_j\ge b$ for $j<j'$. Let $\zeta_j$ be the configuration whose zeros are exactly $[b\gamma_j,b\alpha_j)$, and $Z_j(t)$ the set of zeros of $F^t(\zeta_j)$. For $j<j'$, $0\le t\le b$, $u\in Z_j(t)$ and $u'\in Z_{j'}(t)$ Step 5 gives

$$
u'-u\ge(b\gamma_{j'}+qt-M)-(b\alpha_j+pt+M-1)\ge b+ht-2M+1>2r. \tag{7}
$$

*Claim: for $0\le t\le b$ the set of zeros of $F^t(I_bx)$ is the union of the $Z_j(t)$.* This is true for $t=0$. Suppose that it holds for some $t<b$. By (7) the window $[i-r,i+r]$ of a cell $i$ meets at most one of the sets, say $Z_{j_0}(t)$. If it meets none, let $j_0$ be arbitrary. Then $F^t(I_bx)$ and $F^t(\zeta_{j_0})$ coincide on the window, so $F^{t+1}(I_bx)_i=F^{t+1}(\zeta_{j_0})_i$. For $j\ne j_0$ the configuration $F^t(\zeta_j)$ has the value 1 on the window, so $F^{t+1}(\zeta_j)_i=\varphi(1)=1$. Hence $i$ is a zero of $F^{t+1}(I_bx)$ if and only if $i\in\bigcup_jZ_j(t+1)$. If $x=\mathbf 1$, there is no run of zeros and nothing to show.

For $t=b$ Step 5 shows that the set of zeros of $I_bF(x)=F^b(I_bx)$ is

$$
\bigcup_{l_j>h}[b(\gamma_j+q),b(\alpha_j+p))=I_b\Bigl(\bigcup_{l_j>h}[\gamma_j+q,\alpha_j+p)\Bigr).
$$

The zeros of $G(x)$ are the $i$ for which $[i-q,i-p]$ is contained in a run of zeros of $x$. They form the same union $\bigcup_{l_j>h}[\gamma_j+q,\alpha_j+p)$. So $I_bF(x)=I_bG(x)$ and $F(x)=G(x)$. This proves (∗) and Theorem C. ∎

**Proof of Corollary F.2.** Let $\pi_i$ be the $i$-th coordinate. For $x\in\lbrace0,1\rbrace^{\mathbb Z}$ the configuration $F(x\circ\pi_i)$ is invariant under shifts along the other axes. So $F(x\circ\pi_i)=F_i(x)\circ\pi_i$ for a rule $F_i$ on $\lbrace0,1\rbrace^{\mathbb Z}$. As $I_b(x\circ\pi_i)=(I_bx)\circ\pi_i$, we have $S(F)\subset S(F_i)$, and Theorem C applies to $F_i$. ∎

**One scale is not enough.** The condition on two independent scales cannot be replaced by one scale, nor by all powers of one scale. The rule $x_i+x_{i+1}\bmod2$ has $S(F)=\lbrace2^k\rbrace$ by Theorem B. There are also nonlinear examples. Let $F(x)_i=1$ if there is exactly one change of value in the word $x_i,x_{i+1},x_{i+2},x_{i+3}$, and $F(x)_i=0$ otherwise. This rule satisfies $(L_2)$, which is a check of 16 words, but not $(L_3)$, and it is not affine over $\mathbb F_2$. By Theorem C its set of exact scales is $\lbrace g^k\rbrace$ with $2=g^k$, so it is exactly the set of powers of 2.

## 9. Proof of Theorem D

Moving $W_k$ changes $F$ by a shift, which does not affect the law. So let $W_k=\lbrace0,\dots,\omega_k\rbrace$. An axis with $\omega_k=0$ contributes the displacement 0 on both sides of the law, and we delete it. Rename the axes such that $a(k)=k$. Let the first block consist of the axes $1,\dots,m$. Passing to the dual we may assume $Q_1=\dots=Q_m=\max$. If no axis is left, $F$ is a shift, and the law holds.

We read $F$ as a game. In the *coarse game* the axes are visited in the order $1,\dots,d$. At axis $k$ the player Max, if $Q_k=\max$, or the player Min, if $Q_k=\min$, chooses $f_k\in W_k$ and knows $f_1,\dots,f_{k-1}$. At the end Min pays $x(v+f)$ to Max. The value of this game is $(Fx)(v)$. In the same way $(F^by)(v)$ is the value of the *fine game* with $b$ rounds. In each round $t$ the axes are visited in the order $1,\dots,d$, the owner of axis $k$ chooses $i_{t,k}\in W_k$ and knows all earlier choices, and the payment is $y(v+\sum_ti_t)$.

**The condition is sufficient.** Let $\omega_k=1$ for all $k>m$. Since both sides of the law commute with shifts by $b\mathbb Z^d$ in the same way, it is enough to show $(F^bI_bx)(c)=(Fx)(0)$ for all $x$ and $c\in B_b$. The payment in the fine game is $x(f)$ with $f_k=\lfloor(c_k+\sum_ti_{t,k})/b\rfloor$. Since $0\le c_k+\sum_ti_{t,k}\le b-1+b\omega_k$, we have $f\in\prod W_k$.

*Waiting.* The owner of an axis $k>m$ can play such that the position $c_k+\sum_{t'\le t}i_{t',k}$ after round $t$ is $\max(c_k,t)$ for $t=0,\dots,b-1$. The steps needed are 0 or 1, and $c_k\le b-1$. After round $b-1$ the position is $b-1$. In round $b$ the choice $i_{b,k}=0$ gives $f_k=0$, and $i_{b,k}=1$ gives $f_k=1$. So the owner can postpone the choice of $f_k$ to the last round.

*Max can secure $(Fx)(0)$.* Fix an optimal strategy of Max in the coarse game. Its choices $f_1^0,\dots,f_m^0$ in the first block do not depend on Min, because all axes there belong to Max. On axis $k\le m$ Max plays $f_k^0$ in every round. This gives $f_k=\lfloor(c_k+bf_k^0)/b\rfloor=f_k^0$. On the axes $k>m$ that belong to Max, Max waits. In round $b$, when axis $k$ is visited, the moves on the axes $1,\dots,k-1$ are finished, so $f_1,\dots,f_{k-1}$ are known. Max chooses for $f_k$ the answer of the coarse strategy to them. The resulting $f$ is a play of the coarse game in which Max follows the optimal strategy, so the payment is at least $(Fx)(0)$.

*Min can secure $(Fx)(0)$.* All axes of Min satisfy $k>m$. Min waits on them and answers $f_1,\dots,f_{k-1}$ in round $b$ by an optimal strategy of the coarse game. So the payment is at most $(Fx)(0)$. Hence the value of the fine game is $(Fx)(0)$.

**The condition is necessary.** Let $b\ge2$, and let $k>m$ be an axis with $\omega=\omega_k\ge2$. There is an axis $l<k$ with $Q_l\ne Q_k$ and $\omega_l\ge1$. If $Q_k\ne Q_1$, take $l=1$. If $Q_k=Q_1$, some axis between the first block and $k$ has the other operation. Passing to the dual we may assume $Q_l=\max$ and $Q_k=\min$. On configurations that depend only on the coordinates $(u,v)$ along the axes $l$ and $k$, the rule $F$ acts as $\max_{0\le i\le\omega_l}\min_{0\le j\le\omega}x(u+i,v+j)$. Let $x$ be 0 exactly at $(0,0)$ and at $(i,\omega)$ with $1\le i\le\omega_l$. Then $(Fx)(0,0)=0$. We show that $(F^bI_bx)(b-1,0)=1$. Since $(b-1,0)$ lies in the block of $(0,0)$, the law $(L_b)$ then fails.

In the fine game that starts at $(b-1,0)$, Max plays 0 in the rounds $1,\dots,b-1$. Let $s$ be the sum of the moves of Min in these rounds. In round $b$ Max moves first and knows $s$. If $s\ge b$, Max plays 0. The final position has the first coordinate $b-1$ and a second coordinate of at least $b$. So it lies in the block of a cell $(0,f)$ with $f\ge1$, where $x=1$. If $s\le b-1$, Max plays 1. Then the first coordinate is $b$, and the second is at most $b-1+\omega<b\omega$, because $(b-1)(\omega-1)>0$. So the final position lies in the block of a cell $(1,f)$ with $f<\omega$, where $x=1$. ∎

## 10. Proof of Theorem E

**No other rules.** The value of $F^bI_bx$ on the block $\lbrace0,\dots,b-1\rbrace^2$ depends only on $x$ on $\lbrace0,1\rbrace^2$. A cell of the block plus a displacement in $\lbrace0,\dots,b\rbrace^2$ stays in $\lbrace0,\dots,2b-1\rbrace^2$. So $(L_b)$ is a finite condition with 16 coarse patterns and $b^2$ cells. The program in Section 13 evaluates it for all 65536 rules. For $b=2$ it leaves 294 rules, for $b=3$ it leaves 28, and exactly the 24 rules of the theorem satisfy both.

**The 24 rules satisfy the law for all $b$.** For the constants, the shifts, and OR and AND over boxes this follows from Theorem A and duality. Exchanging the two axes exchanges the inputs $b$ and $c$ and turns the rules $ab\lor cd\lor\varepsilon$ into the rules $ac\lor bd\lor\varepsilon'$. So we consider the latter. Put

$$
P=ac\lor bd=\max_i\min_jx(u+i,v+j),\qquad P^+=(a\lor b)(c\lor d)=ac\lor bd\lor bc\lor ad=\min_j\max_ix(u+i,v+j).
$$

Both satisfy the law by Theorem D. They differ only on the two patterns whose ones are exactly $\lbrace b,c\rbrace$ or exactly $\lbrace a,d\rbrace$. Indeed, if $b=c=1$ and $ac=bd=0$, then $a=d=0$, and similarly for $a=d=1$. The two remaining rules are $P\lor bc$ and $P\lor ad$. The reflection $(\rho x)(u,v)=x(-1-u,v)$ satisfies $\rho I_b=I_b\rho$ and exchanges $a$ with $b$ and $c$ with $d$ up to a shift, so it turns one of the two rules into a shift of the other. So it is enough to consider $G=P\lor bc$.

The rules $P$ and $P^+$ are monotone and $P\le G\le P^+$. By induction $P^t\le G^t\le(P^+)^t$ in every cell, since $G^{t+1}x=G(G^tx)\ge P(G^tx)\ge P(P^tx)$, and similarly for the upper bound. On a block whose coarse pattern is neither $\lbrace b,c\rbrace$ nor $\lbrace a,d\rbrace$ both $P^bI_bx$ and $(P^+)^bI_bx$ equal the common value of $P$, $P^+$ and $G$ on this pattern. So $G^bI_bx$ does as well. For the two diagonal patterns only the values of $x$ on $\lbrace0,1\rbrace^2$ matter. So we may replace the four coarse cells by the four quadrants of $\mathbb Z^2$ with corner $(b,b)$. Let $(u,v)$ be fine coordinates and $m=b-t$. Note that $G(E)$ contains $(u,v)$ if and only if one of three conditions holds: $(u,v)$ and $(u,v+1)$ are in $E$; or $(u+1,v)$ and $(u+1,v+1)$ are in $E$; or $(u+1,v)$ and $(u,v+1)$ are in $E$.

*The pattern $\lbrace b,c\rbrace$, where $G=1$.* We claim that for $0\le t\le b$ the ones after $t$ steps are

$$
E_t=\lbrace v\ge b,\ u<b\rbrace\cup\lbrace m\le v<b,\ m\le u<b\rbrace\cup\lbrace v<m,\ u\ge m\rbrace.
$$

For $t=0$ this is the initial configuration. Let $t<b$, so $m\ge1$. We compute the ones of $G(E_t)$ in each row $v$ from the rows $v$ and $v+1$ of $E_t$.

- $v\ge b$. Both rows are $u<b$, and the result is $u<b$.
- $m\le v\le b-2$. Both rows are $[m,b)$. The first two conditions give $[m-1,b)$, the third gives $[m,b-1)$.
- $v=b-1$ and $t\ge1$. Row $v$ is $[m,b)$ and row $v+1$ is $u<b$. The three conditions give $[m,b)$, $[m-1,b-1)$ and $[m-1,b-1)$, together $[m-1,b)$.
- $v=m-1$ and $t\ge1$. Row $v$ is $[m,\infty)$ and row $v+1$ is $[m,b)$. The conditions give $[m,b)$, $[m-1,b-1)$ and $[m,b)$, together $[m-1,b)$.
- $v=b-1$ and $t=0$. Row $v$ is $[b,\infty)$ and row $v+1$ is $u<b$. The first two conditions give nothing, the third gives $u=b-1$. This is $[m-1,b)$ because $m=b$.
- $v\le m-2$. Both rows are $[m,\infty)$, and the result is $[m-1,\infty)$.

This is $E_{t+1}$. The set $E_b$ contains $\lbrace0,\dots,b-1\rbrace^2$, so the block has the value 1, as required.

*The pattern $\lbrace a,d\rbrace$, where $G=0$.* We claim that the ones after $t$ steps are

$$
H_t=\lbrace v\ge b,\ u\ge m\rbrace\cup\lbrace v<m,\ u<b\rbrace.
$$

This is true for $t=0$. Each of the three conditions needs a one in row $v$ and a one in row $v+1$. Let $t<b$.

- $v\ge b$. Both rows are $[m,\infty)$, and the result is $[m-1,\infty)$.
- $m\le v<b$. Row $v$ is empty, and so is the result.
- $v=m-1$. If $t\ge1$, row $v+1$ is empty. If $t=0$, row $v$ is $u<b$ and row $v+1$ is $[b,\infty)$. They have no column in common, and the third condition would need $u+1<b$ and $u\ge b$. The result is empty in both cases.
- $v\le m-2$. Both rows are $u<b$, and the result is $u<b$.

This is $H_{t+1}$. The set $H_b$ does not meet $\lbrace0,\dots,b-1\rbrace^2$, so the block has the value 0, as required. ∎

## 11. Consequences and scope

**For sections 38.48 and 39.16.** On a grid without walls the law $F^bI_b=I_bF$ holds for the king step because the neighbourhood of a cell is a box. It fails for the six-neighbour step for every $b\ge2$. The sentence that equality at every level requires the king step is correct in the following sense. It holds for the strong form of the law and for steps of radius 1 that commute with unions and have the symmetry of the cube, apart from the identity and the empty step. Without the symmetry every box is possible, for example a step to the right and upwards only. The factor 2 between the levels plays no special role for steps of this kind, since by Theorem A the law for one block side implies it for all. For rules that add modulo 2 the factor 2 is essential. They satisfy the law for powers of 2 and for no other block side $b\ge2$, unless they are shifts or zero.

**The weak form is weaker.** Let $d\ge2$ and let $F_N$ be the step in which a cell lights itself and its $2d$ face neighbours. Suppose we inflate a configuration $X$, take $rb$ fine steps and mark the blocks that are full. For $r=1$ the marked blocks are $F_N(X)$ for all $X$ if and only if $b$ is odd. For $r\ge2$ they are $F_N^r(X)$ for all $X$ if and only if $b=1$, or $d=2$ and $b$ is odd.

To see this, note first that all blocks of $F_N^r(X)$ are full, by the inclusion in Theorem A applied $r$ times. So the question is whether the block of a cell $w\notin F_N^r(X)$ always has a dark cell. We measure distances by the sum of the coordinate differences. The cells of $X$ have a distance of at least $r+1$ from $w$. Take a cell with the coordinates $c_i\in\lbrace0,\dots,b-1\rbrace$ in the block of $w$, and the block of $w+k$ with $k\in\mathbb Z^d$. Their distance is $\sum_{k_i\ne0}(\lvert k_i\rvert b-s_i)$ with $s_i=c_i$ for $k_i>0$ and $s_i=b-1-c_i$ for $k_i<0$. A cell is lit after $rb$ fine steps exactly if it has a distance of at most $rb$ from a block of $X$.

- *Let $b$ be odd, and $r=1$ or $d=2$.* For the middle cell all $s_i$ are $\frac{b-1}2$. Let $D=\sum\lvert k_i\rvert\ge r+1$, and let $j$ be the number of nonzero $k_i$. The distance is $Db-j\frac{b-1}2$. If $d=2$, then $j\le2$, and the distance is at least $(r+1)b-(b-1)=rb+1$. If $r=1$, then $j\le D$ and $D\ge2$, and the distance is at least $D\frac{b+1}2\ge b+1$. So the middle cell stays dark.
- *Let $b$ be even.* Let $X$ consist of all cells at a distance of at least $r+1$ from $w$. For each cell of the block of $w$ and each axis one of the two directions has $s_i\ge\frac b2$. Choose $k$ with these directions on two axes, zeros elsewhere and $\sum\lvert k_i\rvert=r+1$. The distance is at most $(r+1)b-b=rb$. So the block of $w$ is full although $w\notin F_N^r(X)$.
- *Let $b\ge3$ be odd, $d\ge3$ and $r\ge2$.* Take the same $X$. For each axis one direction has $s_i\ge\frac{b-1}2$. With three nonzero $k_i$ and $\sum\lvert k_i\rvert=r+1$ the distance is at most $(r+1)b-\frac{3(b-1)}2\le rb$, because $b\ge3$. So the block of $w$ is full again.

For $b=1$ there is nothing to show. The weak form can therefore hold where the strong form fails. In three dimensions it holds for one coarse step if $b$ is odd, and for no $b\ge2$ if there are two or more coarse steps. Section 38.48 gives an example with three blocks per axis and two coarse steps for every $b\ge2$.

**Two block sides decide.** For two colours on a line the law for 2 and 3 implies the law for all $b$, although Theorem 0 gives directly only the numbers $2^i3^j$. Theorem E shows the same for the window of four cells in the plane, there with the help of a computation.

**Not covered.**

- For $d\ge2$ there is no classification of all rules that satisfy the law for all $b$. Theorem D gives an infinite family with an exact criterion, Theorem E settles one window, and Corollary F.2 is a necessary condition.
- It is open here which integers $g$ occur in part 3 of Theorem C. For windows of at most four cells and $b\le10$ the program finds only $g=2$.
- The weak form is treated only in the remark above.
- Finite grids with walls, the setting of Section 38.48, are not treated. The failure of (1) for a neighbourhood that is not a box is visible in finitely many blocks. So it also occurs in every sufficiently large region without walls.

The theorems are written proofs, with the one exhaustive computation named in Theorem E. They are not machine-checked.

## 12. Literature and what is new

- The identity $p(x)^b=p(x^b)$ is known as the $b$-Fermat property. It was studied by J.-P. Allouche, F. von Haeseler, H.-O. Peitgen and G. Skordev, *Linear cellular automata, finite automata and Pascal's triangle*, Discrete Appl. Math. 66 (1996), 1–22, [doi:10.1016/0166-218X(94)00132-W](https://doi.org/10.1016/0166-218X%2894%2900132-W). Lemmas 1 and 2 in Section 4 of that paper contain the sufficient conditions in part 2 of Theorem B and part 2 of Theorem B′, namely that the identity holds if $c^b=c$ for all coefficients in characteristic $\ell$, and that $g^{\ell^{k-1}}$ has the property over $\mathbb Z/\ell^k$. The case of a field is the Frobenius identity with a simple argument about leading terms and should be considered known. The necessary conditions over $\mathbb Z/\ell^k$, with the uniqueness statement in Section 7, and the equivalence with the scale law were not found there.
- That linear rules modulo a prime reproduce their pattern on enlarged grids is the basis of S. J. Willson, *Cellular automata can generate fractals*, Discrete Appl. Math. 8 (1984), 91–99, [doi:10.1016/0166-218X(84)90082-9](https://doi.org/10.1016/0166-218X%2884%2990082-9).
- Coarse descriptions of cellular automata by cellular automata were studied by N. Israeli and N. Goldenfeld, *Computational irreducibility and the predictability of complex physical systems*, Phys. Rev. Lett. 92 (2004), 074105, [doi:10.1103/PhysRevLett.92.074105](https://doi.org/10.1103/PhysRevLett.92.074105), and *Coarse-graining of cellular automata, emergence, and the predictability of complex systems*, Phys. Rev. E 73 (2006), 026203, [doi:10.1103/PhysRevE.73.026203](https://doi.org/10.1103/PhysRevE.73.026203). E. Edlund and M. Nilsson Jacobi, *Renormalization of cellular automata and self-similarity*, J. Stat. Phys. 139 (2010), 972–984, [doi:10.1007/s10955-010-9974-z](https://doi.org/10.1007/s10955-010-9974-z), [arXiv:1108.3982](https://arxiv.org/abs/1108.3982), search for rules that are fixed by such a map. These papers use a projection from blocks to single cells that has to commute with the dynamics on all fine configurations. The law of this note uses the inflation from cells to blocks and concerns only fine configurations made of full blocks. The two conditions are different.
- Lemma 1 is a form of the fact that the elements of a semigroup with two multiplicatively independent generators have consecutive quotients tending to 1. See H. Furstenberg, *Disjointness in ergodic theory, minimal sets, and a problem in Diophantine approximation*, Math. Systems Theory 1 (1967), 1–49, [doi:10.1007/BF01692494](https://doi.org/10.1007/BF01692494).
- That two multiplicatively independent scales force a simple structure is also the content of A. Cobham, *On the base-dependence of sets of numbers recognizable by finite automata*, Math. Systems Theory 3 (1969), 186–192, [doi:10.1007/BF01746527](https://doi.org/10.1007/BF01746527). Theorem C has a similar form. It does not follow from Cobham's theorem, and the proof is different.

Theorem A and part 1 of Corollary F have short proofs and may be known in discrete morphology. Theorems C, D and E were not found in the literature. The search was short, and no claim of priority is made.

## 13. Finite checks

The program [exact-block-scale-laws.py](exact-block-scale-laws.py) uses only the Python standard library and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch39-structure-theorems/exact-block-scale-laws.py
```

It prints one line per check and ends with `103 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 7 seconds of processor time. All arithmetic is exact, and nothing is chosen at random.

| Statement | Range checked |
| --- | --- |
| Theorem 0(a) | all 19683 rules with three colours and window $\lbrace0,1\rbrace$ on a line, $b\le9$ |
| Theorem A | all nonempty $N$ in $\lbrace0,\dots,7\rbrace$, $\lbrace-1,0,1\rbrace^2$, $\lbrace0,1\rbrace\times\lbrace0,\dots,3\rbrace$ and $\lbrace0,1\rbrace^3$; two to five values of $b$ each; 508 cases of a finite set with a half-line, compared up to a cutoff |
| Theorem B | all polynomials of degree at most 6, 4, 3, 3 over $\mathbb F_2,\mathbb F_3,\mathbb F_5,\mathbb F_4$, and with coefficients from $-2$ to 2 and degree at most 3 over $\mathbb Z$; $b\le6$ |
| Theorem B′ | all polynomials of degree at most 5, 4, 3 over $\mathbb Z/4,\mathbb Z/8,\mathbb Z/9$, and of degree at most 3, 2 over $\mathbb Z/6,\mathbb Z/12$; $b\le5$ |
| Theorem C, windows of 1 to 4 cells | all rules, $2\le b\le10$ |
| Theorem C, windows of 5, 6 and 7 cells | all $2^{32}$, $2^{64}$ and $2^{128}$ rules by a branching search, $b=2$ and 3 together; for 5 and 6 cells also $b=3$ and $b=2$ alone |
| Theorem D | 1216 cases with $d\le3$, windows of at most 12 cells, $b\le5$ |
| Theorem E | all 65536 rules, $2\le b\le7$; the sets $E_t$ and $H_t$ for $b\le8$ |
| Corollary F.1 | all nonempty neighbourhoods with the symmetry of the cube, $d\le3$, $b=2,3$ |
| the remark on the weak form | $d=2$ with $r\le3$ and $d=3$ with $r=1$ for $2\le b\le6$; $d=3$ with $r=2$ for $2\le b\le5$ |

For windows of at most four cells and $2\le b\le10$ a rule is exact for all these $b$, for the odd ones only, for the powers of 2 only, or for none of them. The table counts these rules.

| Cells in the window | rules | exact for all $b\le10$ | for odd $b$ only | for powers of 2 only |
| --- | --- | --- | --- | --- |
| 1 | 4 | 3 | 1 | 0 |
| 2 | 16 | 6 | 2 | 2 |
| 3 | 256 | 11 | 3 | 7 |
| 4 | 65536 | 18 | 4 | 20 |

Of the 20 rules in the last entry all but two are affine over $\mathbb F_2$. The two are the rule with exactly one change of value from Section 8 and its negation. For five and six cells there are 8 and 32 rules that satisfy $(L_2)$ and are neither affine nor in part 1 of Theorem C.

In the branching search a rule is a table with $2^k$ entries for windows of $k$ cells. The entries are left open and are fixed only when the evolution of a pattern first needs them. Every branch ends with a violated condition or with a completely fixed table. So the search is exhaustive, although the largest of these searches evaluates patterns only about 550000 times.

The checks cover finitely many windows, coefficients and block sides. The statements for all windows, all polynomials and all $b$ rest on the proofs above. Only the statement in Theorem E that there is no further rule rests on the computation.
