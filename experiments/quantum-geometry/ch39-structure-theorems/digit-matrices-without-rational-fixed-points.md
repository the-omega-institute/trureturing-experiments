# Digit matrices without a rational fixed point, and the primes that detect them

Six fractional maps $x\mapsto\frac{ax+b}{cx+d}$ have coefficients in $\lbrace0,1\rbrace$ and $ad\ne bc$. The point $\infty$ is counted as a rational point here; it is the only fixed point of $x+1$. Then exactly two of the six, $1+\frac1x$ and $\frac1{x+1}$, have no rational fixed point. *Geometric Intuition for Quantum Computing* calls these two "live" and builds an argument on their being the only ones. This note explains the number two and asks what happens for other coefficients. Modulo 2 the six matrices are the group of all invertible $2\times2$ matrices over the field with two elements, and the two live ones are its elements of order 3. They act as multiplication by the two primitive cube roots of unity on the field with four elements. For the digits $0,\dots,p-1$ with $p$ prime, a matrix whose characteristic polynomial is irreducible modulo $p$ is always live. The converse holds only for $p=2$. The note counts both kinds of matrices for every $p$. It then separates the modulus from the digits. A prime $q$ decides a set of digits if, for matrices with these digits, live means the same as irreducible modulo $q$. The digits $\lbrace0,1\rbrace$ are decided by the primes $q\equiv\pm2\pmod5$, the digits $\lbrace0,1,2\rbrace$ by infinitely many primes of which 163 is the least, and larger digit sets by no prime at all.

## 1. The question

[Section 38.1](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch39-s01-substrate-free-self-reference.md) of *Geometric Intuition for Quantum Computing* (source file `ch39-s01`) feeds a number back into a fractional map and asks for a solution of $x=\frac{ax+b}{cx+d}$ with $a,b,c,d\in\lbrace0,1\rbrace$. Clearing the denominator gives $cx^2+(d-a)x-b=0$, with discriminant $D=(a-d)^2+4bc$. [Section 24.3](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch24-s03-golden-self-reference.md#sec-ch24-3) lists the six maps with $ad\ne bc$ in a table. Each of them receives one of four "fates".

| name | matrix $(a,b;c,d)$ | map | $(c,d-a,-b)$ | $D$ | fate |
| --- | --- | --- | --- | ---: | --- |
| $I$ | $(1,0;0,1)$ | $x$ | $(0,0,0)$ | 0 | empty |
| $T$ | $(1,1;0,1)$ | $x+1$ | $(0,0,-1)$ | 0 | dead |
| $X$ | $(0,1;1,0)$ | $\frac1x$ | $(1,0,-1)$ | 4 | collapse |
| $L$ | $(1,0;1,1)$ | $\frac x{x+1}$ | $(1,0,0)$ | 0 | collapse |
| $F$ | $(1,1;1,0)$ | $1+\frac1x$ | $(1,-1,-1)$ | 5 | live |
| $G$ | $(0,1;1,1)$ | $\frac1{x+1}$ | $(1,1,-1)$ | 5 | live |

In the definition of the book *empty* means $(c,d-a,-b)=(0,0,0)$, *dead* means $(0,0,-1)$, *live* means $D=5$, and *collapse* means $D\in\lbrace0,4\rbrace$ in the remaining cases. The Lean theorem [`self_application_four_fates`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S0/Diagonal/SelfApplicationFates.lean#L65) proves by going through the matrices that each of the six has exactly one fate, that the live ones are exactly $F$ and $G$, and that a live one has the coefficients $(1,-1,-1)$ or $(1,1,-1)$ and $D=5$. The book concludes that golden self-reference is "the sole binary recursion in this $\lbrace0,1\rbrace$ table" that stays alive.

Three questions remain.

1. Is there a reason for exactly two live matrices, and do the four fates have a meaning that does not depend on the table?
2. What happens for the digits $0,\dots,p-1$ with another prime $p$? How many matrices are live, and can one see it modulo $p$?
3. Is there anything special about the pair "digits $\lbrace0,1\rbrace$, modulus 2"?

Theorem 1 answers the first question, Theorems 2 and 3 the second, and Theorems 4 and 5 the third. Theorem 6 treats the digits $-1,0,1$, which the book uses in [Section 24.3.1.2](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch24-s03-golden-self-reference.md#sec-ch24-3-1-2-balanced-ternary-classification).

These are statements about integer matrices. They say nothing about the interpretation that the book attaches to the words "live" and "dead".

## 2. Definitions

**Matrices and maps.** $M=(a,b;c,d)$ is the $2\times2$ matrix with rows $(a,b)$ and $(c,d)$. It acts on column vectors. For an integer matrix put

$$
\chi_M(x)=x^2-(a+d)x+(ad-bc),\qquad D(M)=(a-d)^2+4bc=(a+d)^2-4\det M .
$$

$\chi_M$ is the characteristic polynomial and $D(M)$ its discriminant. If $\det M\ne0$, then $M$ acts on the projective line $\mathbb P^1(\mathbb Q)=\mathbb Q\cup\lbrace\infty\rbrace$ by $x\mapsto\frac{ax+b}{cx+d}$. Here $x\in\mathbb Q$ is the line spanned by $(x,1)^t$ and $\infty$ the line spanned by $(1,0)^t$. In the same way an invertible matrix over the field $\mathbb F_q$ with $q$ elements, $q$ prime, permutes the $q+1$ points of $\mathbb P^1(\mathbb F_q)$.

**Live.** An integer matrix is *live* if $\chi_M$ has no rational root. For $\det M\ne0$ this means that the map has no fixed point on $\mathbb P^1(\mathbb Q)$. Indeed a fixed point is a line of $\mathbb Q^2$ that $M$ maps to itself, and such a line exists exactly when $M$ has a rational eigenvalue. If $\det M=0$, then 0 is a root and $M$ is not live. For the six matrices of Section 1 this is the word of the book, by the table and Lemma 1. If all entries are $\ge0$, then $D\ge0$ and the fixed points of a live matrix are real and irrational. For negative entries $D$ can be negative. The book then reserves "live" for $D>0$ and calls $D<0$ "elliptic". Here both are live.

**Irreducible modulo $q$.** $M$ is *irreducible mod $q$* if $\chi_M$ has no root in $\mathbb F_q$. For a polynomial of degree 2 this is the usual irreducibility.

**Digits.** $\mathcal A_n=\lbrace0,1,\dots,n-1\rbrace$. A matrix *over* $\mathcal A_n$ has all four entries in $\mathcal A_n$. A prime $q$ *decides* $\mathcal A_n$ if for every matrix $M$ over $\mathcal A_n$: $M$ is live if and only if $M$ is irreducible mod $q$.

**The sum $W(n)$.** For $n\ge1$

$$
W(n)=\sum_{b=1}^{n-1}\sum_{c=1}^{n-1}\ \sum_{\substack{u,v\ge1\\ uv=bc}}\max(0,\,n-\lvert u-v\rvert).
$$

**Residues.** For an odd prime $q$ an integer is a *non-residue* mod $q$ if it is not a square modulo $q$. In particular $q$ does not divide it. $\left(\frac aq\right)\in\lbrace0,1,-1\rbrace$ is the Legendre symbol, which is $-1$ exactly for non-residues. Throughout, $\log$ is the natural logarithm.

**The field with four elements.** $\mathbb F_4=\mathbb F_2[\omega]$ with $\omega^2=\omega+1$, so $\omega^3=1$.

**Lemma 1.** Let $M$ be an integer matrix and $q$ a prime.

- (a) $M$ is live if and only if $D(M)$ is not the square of an integer. If it is a square, $\chi_M$ has an integer root.
- (b) If $M$ is irreducible mod $q$, then $M$ is live, $bc\ne0$, and $q$ does not divide $\det M$.
- (c) If $q$ is odd, $M$ is irreducible mod $q$ if and only if $D(M)$ is a non-residue mod $q$. $M$ is irreducible mod 2 if and only if $D(M)\equiv5\pmod 8$. In particular $M$ is reducible mod 2 if $D(M)$ is even.

*Proof.* (a) If $r\in\mathbb Q$ is a root, then $D=(2r-(a+d))^2$ is the square of a rational number. An integer that is a rational square is the square of an integer. Conversely let $D=m^2$ with $m\in\mathbb Z$. From $m^2=(a+d)^2-4\det M$ we get $m\equiv a+d\pmod2$, and $\frac{(a+d)+m}2$ is an integer root.

(b) If $M$ is not live, $\chi_M$ has an integer root by (a), and its residue is a root mod $q$. If $bc=0$, then $\chi_M=(x-a)(x-d)$. If $q\mid\det M$, then 0 is a root mod $q$. Each case contradicts irreducibility.

(c) For odd $q$ we have $4\chi_M(x)=(2x-(a+d))^2-D$, and $x\mapsto2x-(a+d)$ is a bijection of $\mathbb F_q$. So $\chi_M$ has a root mod $q$ if and only if $D$ is a square mod $q$, where 0 counts as a square. For $q=2$ the only irreducible polynomial of degree 2 is $x^2+x+1$. So $M$ is irreducible mod 2 if and only if $a+d$ and $\det M$ are odd. If $a+d$ is even, $D\equiv0\pmod4$. If $a+d$ is odd, $D\equiv1-4\det M\pmod8$, which is 5 for odd $\det M$ and 1 for even $\det M$. ∎

## 3. Results

**Theorem 1 (the digits 0 and 1).**

1. Reduction mod 2 is a bijection from $\lbrace I,T,X,L,F,G\rbrace$ onto the group $GL_2(\mathbb F_2)$, which is the group of all permutations of $\mathbb P^1(\mathbb F_2)=\lbrace\infty,0,1\rbrace$. $T$, $X$, $L$ are the three transpositions and fix $\infty$, $1$, $0$ respectively. $F$ and $G$ are the two 3-cycles.
2. $GL_2(\mathbb F_2)$ has the three conjugacy classes $\lbrace I\rbrace$, $\lbrace T,X,L\rbrace$, $\lbrace F,G\rbrace$. The four fates $\lbrace I\rbrace$, $\lbrace T\rbrace$, $\lbrace X,L\rbrace$, $\lbrace F,G\rbrace$ are exactly the orbits of conjugation by the stabiliser $\lbrace I,T\rbrace$ of $\infty$.
3. For the six matrices the following are equivalent: (i) $M$ is live; (ii) $D(M)=5$; (iii) $a+d$ is odd; (iv) $\chi_M\equiv x^2+x+1\pmod2$; (v) $M$ is irreducible mod 2; (vi) $M$ mod 2 has order 3; (vii) $M$ mod 2 has no fixed point on $\mathbb P^1(\mathbb F_2)$; (viii) $M$ mod 2 is the matrix of multiplication by $\omega$ or by $\omega^2$ on $\mathbb F_4$ in the basis $(1,\omega)$. More precisely $G$ is multiplication by $\omega$ and $F$ is multiplication by $\omega^2$, and in every other $\mathbb F_2$-basis the two matrices are again $F$ and $G$ in some order. The clauses (i), (ii), (iv), (v), (viii) are equivalent for all sixteen matrices over $\lbrace0,1\rbrace$.

**Theorem 2 (counts).** Let $p$ be a prime.

1. Every matrix over $\mathcal A_p$ that is irreducible mod $p$ is live and has $bc\ne0$ and $\det M\ne0$.
2. Each of the $\frac{p(p-1)}2$ irreducible monic polynomials of degree 2 over $\mathbb F_p$ is $\chi_M$ mod $p$ for exactly $p(p-1)$ matrices over $\mathcal A_p$. So exactly $\frac{(p^2-p)^2}2$ matrices over $\mathcal A_p$ are irreducible mod $p$. This is half of the matrices with $bc\ne0$.
3. Let $p$ be odd and $b,c\in\lbrace1,\dots,p-1\rbrace$. Then exactly $\frac p2\left(p-\left(\frac{-bc}p\right)\right)$ pairs $(a,d)$ of digits give a matrix that is irreducible mod $p$.
4. For every integer $n\ge1$ the number of live matrices over $\mathcal A_n$ is $n^2(n-1)^2-W(n)$.
5. So exactly $\frac{(p^2-p)^2}2-W(p)$ matrices over $\mathcal A_p$ are live but reducible mod $p$.

| $p$ | 2 | 3 | 5 | 7 | 11 | 13 | 17 | 19 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $W(p)$ | 2 | 14 | 118 | 426 | 2142 | 3890 | 9768 | 14160 |
| live | 2 | 22 | 282 | 1338 | 9958 | 20446 | 64216 | 102804 |
| irreducible mod $p$ | 2 | 18 | 200 | 882 | 6050 | 12168 | 36992 | 58482 |
| live, reducible mod $p$ | 0 | 4 | 82 | 456 | 3908 | 8278 | 27224 | 44322 |

**Theorem 3 (the converse fails for odd $p$).** Let $p$ be a prime.

1. Every live matrix over $\mathcal A_p$ is irreducible mod $p$ if and only if $p=2$. For every odd $p$ the matrix $R_p=(2,p-1;1,0)$, that is $x\mapsto2+\frac{p-1}x$, is a counterexample. Its fixed points are $1\pm\sqrt p$, its discriminant is $4p$, and $\chi_{R_p}\equiv(x-1)^2\pmod p$.
2. There is a live matrix over $\mathcal A_p$ with determinant divisible by $p$ if and only if $p\ge5$. For $p\ge5$ the matrix $Q_p=(\frac{p+1}2,1;1,2)$ is one.
3. All live matrices over $\mathcal A_p$ have the same discriminant if and only if $p=2$.
4. $n\le W(n)\le8n^3(1+\log n)$ for all $n\ge2$. So among the live matrices over $\mathcal A_p$ the share of those that are irreducible mod $p$ is larger than $\frac12$ for every $p$, equals 1 only for $p=2$, and tends to $\frac12$ as $p\to\infty$.

**Proposition 1.** $W(n)\ge\frac{n^3}{64}\log\frac n2$ for all $n\ge2$. So the upper bound in Theorem 3 has the right order $n^3\log n$.

**Theorem 4 (which prime decides which digits).** Let $q$ be a prime.

1. $q$ decides $\lbrace0,1\rbrace$ if and only if $q\equiv\pm2\pmod5$: $q=2,3,7,13,17,23,\dots$
2. $q$ decides $\lbrace0,1,2\rbrace$ if and only if $q$ is odd and $2,3,5,17$ are all non-residues mod $q$. Equivalently

   $$
   q\equiv\pm5\ (\mathrm{mod}\ 24),\qquad q\equiv\pm2\ (\mathrm{mod}\ 5),\qquad q\equiv\pm3,\pm5,\pm6,\pm7\ (\mathrm{mod}\ 17).
   $$

   These are 32 of the 512 classes of units modulo 2040. There are infinitely many such primes, and they have Dirichlet density $\frac1{16}$ among all primes. The least is 163, followed by 173, 197, 283, 317.
3. For $n\ge4$ no prime decides $\mathcal A_n$.
4. A prime $p$ decides its own digits $\mathcal A_p$ if and only if $p=2$.

**Theorem 5 (some prime always works).** An integer $2\times2$ matrix is live if and only if it is irreducible modulo some prime. A live matrix is irreducible modulo infinitely many primes.

For Theorem 6 let $R$ be the *standard* digits $\lbrace0,\dots,p-1\rbrace$, or for odd $p$ the *balanced* digits $\lbrace-h,\dots,h\rbrace$ with $h=\frac{p-1}2$. In both cases every residue mod $p$ has exactly one digit.

**Theorem 6 (digit matrices that fill the whole group).**

1. Let $k\ge1$. Reduction mod $p$ is a bijection from the $k\times k$ matrices over $R$ with nonzero determinant onto $GL_k(\mathbb F_p)$ if and only if $k=1$, or $k=2$ and $R=\lbrace0,1\rbrace$, or $k=2$ and $R=\lbrace-1,0,1\rbrace$.
2. For $R=\lbrace-1,0,1\rbrace$ and $k=2$ there are 48 such matrices. The 24 pairs $\lbrace M,-M\rbrace$ correspond bijectively to $PGL_2(\mathbb F_3)$, which is the group $S_4$ of all permutations of the four points of $\mathbb P^1(\mathbb F_3)$. The discriminants sort into the conjugacy classes of $S_4$ as follows. The number of pairs is given in brackets.

| class in $S_4$ | size | discriminants of the integer matrices |
| --- | ---: | --- |
| identity | 1 | $D=0$, scalar matrix [1] |
| 3-cycles | 8 | $D=0$, not scalar [4]; $D=-3$ [4] |
| transpositions | 6 | $D=4$ [6] |
| double transpositions | 3 | $D=8$ [2]; $D=-4$ with $\lvert\det M\rvert=1$ [1] |
| 4-cycles | 6 | $D=5$ [4]; $D=-4$ with $\lvert\det M\rvert=2$ [2] |

3. A matrix over $\lbrace-1,0,1\rbrace$ is irreducible mod 3 if and only if $D\in\lbrace-4,5,8\rbrace$ (18 matrices). It is live if and only if $D\in\lbrace-4,-3,5,8\rbrace$ (26 matrices). The only live matrices that are reducible mod 3 are the eight with $D=-3$.
4. For balanced digits and every odd $p$ there is a live matrix that is reducible mod $p$: $(1,2;h,-1)$ for $p\ge5$ and $(1,1;-1,0)$ for $p=3$.

Of these statements the Lean kernel has checked one part of Theorem 1(3), in the theorem [`self_application_four_fates`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S0/Diagonal/SelfApplicationFates.lean#L65) of Section 1: for the six matrices, $D=5$ holds exactly for $F$ and $G$. It uses the axioms `propext`, `Classical.choice` and `Quot.sound`. Everything else rests on the proofs below.

## 4. Proof of Theorem 1

*Part 1.* For entries in $\lbrace0,1\rbrace$ the products $ad$ and $bc$ are 0 or 1. So $\det M\in\lbrace-1,0,1\rbrace$, and $\det M\ne0$ holds if and only if $\det M$ is odd. Reduction maps the sixteen matrices over $\lbrace0,1\rbrace$ bijectively onto all $2\times2$ matrices over $\mathbb F_2$, hence the nonsingular ones bijectively onto $GL_2(\mathbb F_2)$. This group has $(4-1)(4-2)=6$ elements, and the six matrices of the table have determinant $\pm1$.

The lines of $\mathbb F_2^2$ correspond to the three nonzero vectors $\infty=(1,0)^t$, $0=(0,1)^t$, $1=(1,1)^t$. A matrix that fixes all three is $I$, so $GL_2(\mathbb F_2)$ embeds into the group of the six permutations and is equal to it. The first column of $M$ is the image of $\infty$, the second is the image of $0$, and their sum is the image of $1$. Reading off the columns, $T$ fixes $\infty$ and exchanges $0,1$; $X$ fixes $1$ and exchanges $\infty,0$; $L$ fixes $0$ and exchanges $\infty,1$. Finally $F:\infty\to1\to0\to\infty$ and $G:\infty\to0\to1\to\infty$.

*Part 2.* The conjugacy classes of the group of permutations of three points are the cycle types. The stabiliser of $\infty$ consists of $I$ and the transposition $T=(0\thinspace 1)$. Conjugation by $T$ renames $0$ and $1$. It fixes $I$ and $T$, exchanges $X=(\infty\thinspace 0)$ with $L=(\infty\thinspace 1)$, and exchanges $F=(\infty\thinspace 1\thinspace 0)$ with $(\infty\thinspace 0\thinspace 1)=G$. These are the four fates of the table.

*Part 3.* Let $M$ be one of the six. *If $a+d$ is odd*, then $ad=0$, and $\det M\ne0$ gives $b=c=1$. So $D=1+4=5$, which is not a square, and $M$ is live. Also $\chi_M=x^2-x-1\equiv x^2+x+1\pmod2$, which has no root in $\mathbb F_2$. *If $a+d$ is even*, then $a=d$ and $D=4bc\in\lbrace0,4\rbrace$ is a square, so $M$ is not live and $D\ne5$. The polynomial $\chi_M$ differs from $x^2+x+1$ in the trace, and it is reducible mod 2 by Lemma 1(c). So (i) to (v) are equivalent, and they hold exactly for $F$ and $G$. By Part 1 these are the elements of order 3 and also the elements without a fixed point, which gives (vi) and (vii).

For (viii), $\omega\cdot1=\omega$ and $\omega\cdot\omega=1+\omega$. So multiplication by $\omega$ has the columns $(0,1)^t$, $(1,1)^t$ in the basis $(1,\omega)$, and this is $G$. Multiplication by $\omega^2=1+\omega$ maps $1$ to $1+\omega$ and $\omega$ to $\omega^3=1$. It has the columns $(1,1)^t$, $(1,0)^t$, and this is $F$. Another basis conjugates both matrices by the same element of $GL_2(\mathbb F_2)$. The results are two different elements of order 3, hence $F$ and $G$ in some order.

Now let $M$ be a singular matrix over $\lbrace0,1\rbrace$. It is not live, $D=(a+d)^2\ne5$, 0 is a root of $\chi_M$ mod 2, and $M$ mod 2 is not invertible. So (i), (ii), (iv), (v), (viii) are all false. ∎

Clause (iii) needs $\det M\ne0$: the matrix $(1,0;0,0)$ has odd trace.

## 5. Proof of Theorem 2

*Part 1* is Lemma 1(b).

*Part 2.* There are $p^2$ monic polynomials of degree 2 over $\mathbb F_p$, and $p+\binom p2$ of them are products of two monic linear factors. This leaves $\frac{p(p-1)}2$ irreducible ones. Reduction is a bijection from the matrices over $\mathcal A_p$ onto all $2\times2$ matrices over $\mathbb F_p$, so we count there. Let $f=x^2-tx+m$ be irreducible. If $\chi_M=f$, then $c\ne0$, since otherwise $a$ is a root. For each $c\in\mathbb F_p\setminus\lbrace0\rbrace$ and each $a\in\mathbb F_p$ there is exactly one $M$ with $\chi_M=f$, given by $d=t-a$ and $b=(ad-m)/c$. That makes $p(p-1)$ matrices for each $f$, and $\frac{p(p-1)}2\cdot p(p-1)$ in total. A digit is zero exactly when its residue is, so $p^2(p-1)^2$ matrices over $\mathcal A_p$ have $bc\ne0$.

*Part 3.* Put $k=4bc$, which is not divisible by $p$. Each residue $t$ of $a-d$ belongs to $p$ pairs $(a,d)$, and by Lemma 1(c) $M$ is irreducible mod $p$ if and only if $t^2+k$ is a non-residue. Among the $p$ values of $t$ let $Z$, $Q$ and $N$ be the numbers of those for which $t^2+k$ is 0, a nonzero square, and a non-residue. The equation $s^2=t^2+k$, or $(s-t)(s+t)=k$, has $p-1$ solutions $(s,t)$, one for each value of $s-t\ne0$. So $Z+2Q=p-1$ and $Z+Q+N=p$, which gives $N=\frac{p+1-Z}2$. Finally $Z=1+\left(\frac{-k}p\right)=1+\left(\frac{-bc}p\right)$.

*Part 4.* By Lemma 1(a) we have to count the matrices for which $D$ is not a square. If $bc=0$, then $D=(a-d)^2$. The other matrices number $n^2(n-1)^2$. Fix $b,c\ge1$ and let $k=d-a$. Suppose $k^2+4bc=m^2$ with $m\ge0$. Then $m>\lvert k\rvert$ and $m\equiv k\pmod2$, so $u=\frac{m-k}2$ and $v=\frac{m+k}2$ are positive integers with $uv=bc$ and $v-u=k$. Conversely, positive integers $u,v$ with $uv=bc$ give $k=v-u$ and $k^2+4bc=(u+v)^2$. The two constructions are inverse to each other. So the integers $k$ for which $k^2+4bc$ is a square correspond to the ordered factorisations $uv=bc$. The number of pairs $(a,d)$ of digits with $d-a=k$ is $\max(0,n-\lvert k\rvert)$. Hence $W(n)$ is the number of matrices over $\mathcal A_n$ with $bc\ne0$ for which $D$ is a square.

*Part 5.* Subtract Part 2 from Part 4, using Part 1. ∎

Since $\sum_c\left(\frac{-bc}p\right)=0$ for each $b$, summing Part 3 over $b$ and $c$ gives the total of Part 2 again.

## 6. Proof of Theorem 3 and Proposition 1

*Part 1.* For $p=2$ this is Theorem 1(3). Let $p$ be odd. Then $2\le p-1$, so the entries of $R_p$ are digits. We have $\det R_p=1-p\ne0$ and $D(R_p)=4+4(p-1)=4p$. This is not a square, so $R_p$ is live. Moreover $\chi_{R_p}=x^2-2x-(p-1)=(x-1)^2-p$. This gives the fixed points and the reduction mod $p$.

*Part 2.* Let $p\ge5$. The entries of $Q_p$ are digits, $\det Q_p=p$, and $D(Q_p)=k^2+4$ with $k=\frac{p-3}2\ge1$. If $k^2+4=m^2$ with $m>k$, then $(m-k)(m+k)=4$ with two factors of equal parity. Both are 2 and $k=0$, a contradiction. So $Q_p$ is live. For $p=2$ a determinant divisible by 2 is 0 by Section 4, and singular matrices are not live. For $p=3$ suppose that $M$ is live and $3\mid ad-bc$. Since $ad,bc\in\lbrace0,1,2,4\rbrace$ and $ad\ne bc$, we have $\lbrace ad,bc\rbrace=\lbrace1,4\rbrace$. If $ad=1$ and $bc=4$, then $a=d=1$ and $D=16$. If $ad=4$ and $bc=1$, then $a=d=2$ and $D=4$. Both are squares, a contradiction.

*Part 3.* For $p=2$ the only value is 5. For $p\ge3$ the matrices $(1,1;1,0)$ and $(2,1;1,0)$ are live with $D=5$ and $D=8$.

*Part 4.* The term $b=c=u=v=1$ contributes $n$, so $W(n)\ge n$. For the upper bound, every weight is at most $n$. So $W(n)\le nN$, where $N$ is the number of quadruples of positive integers with $bc=uv$, $b,c<n$ and $\lvert u-v\rvert<n$. In such a quadruple $\min(u,v)^2\le uv=bc<n^2$. So $\min(u,v)<n$ and $\max(u,v)<2n$. Let $g=\gcd(b,u)$, $b=gx$ and $u=gy$ with $\gcd(x,y)=1$. Then $xc=yv$, so $y\mid c$. With $c=yh$ we get $v=xh$. The quadruple is determined by $(x,y,g,h)$. From $gx<n$ and $yh<n$ we get $x,y<n$. Let $\mu=\max(x,y)$. Since $gx<n$ and $gy<2n$, we have $g<2n/\mu$. Since $hy<n$ and $hx<2n$, we have $h<2n/\mu$. There are at most $2\mu-1$ pairs $(x,y)$ with maximum $\mu$. Therefore

$$
N\le\sum_{\mu=1}^{n-1}(2\mu-1)\frac{4n^2}{\mu^2}\le8n^2\sum_{\mu=1}^{n-1}\frac1\mu\le8n^2(1+\log n).
$$

By Theorem 2 the share of irreducible matrices is

$$
\frac{(p^2-p)^2/2}{(p^2-p)^2-W(p)} .
$$

It is larger than $\frac12$ because $W(p)>0$, and it tends to $\frac12$ because $W(p)/p^4\to0$. It equals 1 if and only if no live matrix is reducible mod $p$, that is, if and only if $p=2$, by Part 1. ∎

*Proof of Proposition 1.* We use the same parametrisation $b=gx$, $c=yh$, $u=gy$, $v=xh$ and restrict to coprime $x,y$ with $\mu=\max(x,y)\le\frac n2$ and to $1\le g,h\le\frac n{2\mu}$. Then $b,c,u,v\le\frac n2\le n-1$, and the weight $n-\lvert u-v\rvert$ is at least $\frac n2$. Different $(x,y,g,h)$ give different $(b,c,u,v)$, because $x/y$ is $b/u$ in lowest terms. The number of admissible $g$ is $\lfloor\frac n{2\mu}\rfloor\ge\frac n{4\mu}$, since $\lfloor z\rfloor\ge\frac z2$ for $z\ge1$. The same holds for $h$. There are at least $\varphi(\mu)$ coprime pairs with maximum $\mu$, where $\varphi$ is Euler's function: one for $\mu=1$ and $2\varphi(\mu)$ for $\mu\ge2$. With $m=\lfloor\frac n2\rfloor$ this gives

$$
W(n)\ \ge\ \frac n2\sum_{\mu=1}^m\varphi(\mu)\,\frac{n^2}{16\mu^2}\ =\ \frac{n^3}{32}\sum_{\mu=1}^m\frac{\varphi(\mu)}{\mu^2} .
$$

From $k=\sum_{\mu\mid k}\varphi(\mu)$ we get

$$
\sum_{k=1}^m\frac1k=\sum_{k=1}^m\frac1{k^2}\sum_{\mu\mid k}\varphi(\mu)=\sum_{\mu=1}^m\frac{\varphi(\mu)}{\mu^2}\sum_{j\le m/\mu}\frac1{j^2}\ \le\ 2\sum_{\mu=1}^m\frac{\varphi(\mu)}{\mu^2} .
$$

Since $\sum_{k\le m}\frac1k\ge\log(m+1)\ge\log\frac n2$, the claim follows. ∎

**Why 2 is exceptional.** The matrix $R_2=(2,1;1,0)$, that is $2+\frac1x$ with the fixed points $1\pm\sqrt2$, is also live and also reducible mod 2. The counterexample is given by the same formula for every prime. It drops out for $p=2$ only because 2 is not one of the digits 0, 1. So Theorem 1(3) is a statement about the digits $\lbrace0,1\rbrace$. It is false for arbitrary integer matrices.

## 7. Proof of Theorem 4

By Lemma 1(b) an irreducible matrix is always live. By Lemma 1(c) an odd prime $q$ therefore decides $\mathcal A_n$ if and only if the discriminants of all live matrices over $\mathcal A_n$ are non-residues mod $q$. If one of these discriminants is even, 2 does not decide $\mathcal A_n$.

*Part 1.* The only live discriminant is 5, by Theorem 1. The prime 2 decides by Theorem 1(3), for all sixteen matrices. The prime 5 does not decide, since it divides 5. For all other $q$ quadratic reciprocity gives $\left(\frac5q\right)=\left(\frac q5\right)$, which is $-1$ if and only if $q\equiv\pm2\pmod5$.

*Part 2.* If $bc\ne0$, then $(a-d)^2\in\lbrace0,1,4\rbrace$ and $bc\in\lbrace1,2,4\rbrace$, so $D\in\lbrace4,8,16,5,9,17,8,12,20\rbrace$. If $bc=0$, $M$ is not live. The non-squares in the list are 5, 8, 12, 17, 20. All of them occur, for the matrices $(1,1;1,0)$, $(1,2;1,1)$, $(2,1;2,0)$, $(1,2;2,0)$, $(2,2;2,0)$. Since 8 is even, 2 does not decide. For odd $q$ a factor 4 does not change whether a number is a non-residue. So the condition is that $5,2,3,17$ are non-residues.

The number 2 is a non-residue if and only if $q\equiv\pm3\pmod8$, and 3 is a non-residue if and only if $q\equiv\pm5\pmod{12}$. Together this means $q\equiv\pm5\pmod{24}$. By reciprocity the other two conditions are $\left(\frac q5\right)=-1$ and $\left(\frac q{17}\right)=-1$. The nonzero squares mod 17 are $\pm1,\pm2,\pm4,\pm8$, so the non-residues are $\pm3,\pm5,\pm6,\pm7$. The moduli 24, 5, 17 are pairwise coprime with product 2040. This gives $2\cdot2\cdot8=32$ classes, and $2040$ has $4\cdot2\cdot4\cdot16=512$ classes of units. By Dirichlet's theorem on primes in arithmetic progressions each class contains infinitely many primes and has Dirichlet density $\frac1{512}$. (By the prime number theorem for arithmetic progressions the same number is the limit of the share among the primes below $N$ as $N\to\infty$.)

*The least one.* The primes $\equiv\pm5\pmod{24}$ up to 163 are 5, 19, 29, 43, 53, 67, 101, 139, 149, 163. The condition mod 5 leaves 43, 53, 67 and 163. Modulo 17 these are $9$, $2$, $-1$ and $-7$, and only $-7$ is a non-residue. The next four values come from the same list continued to 317.

*Part 3.* For $n\ge4$ the matrices $(2,1;1,0)$, $(2,2;1,0)$ and $(0,3;2,0)$ are over $\mathcal A_n$ and live, with the discriminants 8, 12 and 24. Since 8 is even, 2 does not decide. If an odd $q$ decided $\mathcal A_n$, then 8, 12 and 24, and therefore 2, 3 and 6, would be non-residues mod $q$. But the product of the non-residues 2 and 3 is a residue.

*Part 4.* For $p=2$ use Part 1, for $p\ge5$ Part 3. For $p=3$ the live discriminant 12 is divisible by 3. (Theorem 3(1) is a second proof.) ∎

**Remark on 163.** The polynomial $x^2+x+41$ takes prime values for $x=0,1,\dots,39$, an observation that goes back to Euler. Its discriminant is $-163$. If an odd prime $r<41$ divided a value of this polynomial, it would divide the value at some $x\le r-1\le36$, which is a prime $\ge41$. So $-163$ is a non-residue modulo every odd prime $r<41$, and reciprocity turns this into the statement that every odd prime $r<41$ is a non-residue mod 163. The same holds for 2, since $163\equiv3\pmod8$. The four numbers 2, 3, 5, 17 of Theorem 4 are among these primes. That no smaller prime works follows only from the list above.

## 8. Proof of Theorem 5

"If" is Lemma 1(b). Let $M$ be live. Write $D(M)=m^2e$ with $m\ge1$ and $e$ squarefree. Since $D(M)$ is not a square, $e\ne1$. Let $\Sigma$ be a finite set of odd primes that contains all odd prime divisors of $D(M)$. We find an odd prime $q\notin\Sigma$ for which $D(M)$ is a non-residue. By Lemma 1(c) $M$ is irreducible mod $q$. Since $\Sigma$ can be enlarged at will, there are infinitely many such $q$.

By the Chinese remainder theorem there is an integer $P>0$ with the following residues.

- If $e$ has an odd prime factor $\ell$, choose one, and let $s$ be a non-residue mod $\ell$. Take $P\equiv1\pmod8$, $P\equiv s\pmod\ell$, and $P\equiv1\pmod r$ for all other $r\in\Sigma$.
- If $e=\pm2$, take $P\equiv5\pmod8$ and $P\equiv1\pmod r$ for all $r\in\Sigma$.
- If $e=-1$, take $P\equiv7\pmod8$ and $P\equiv1\pmod r$ for all $r\in\Sigma$.

These are all cases, because $e$ is squarefree and $e\ne1$. We show that the Jacobi symbol $\left(\frac eP\right)$ is $-1$. In the first case $\left(\frac{-1}P\right)=\left(\frac2P\right)=1$ because $P\equiv1\pmod8$. For an odd prime $r\mid e$ with $r\ne\ell$ reciprocity gives $\left(\frac rP\right)=\left(\frac Pr\right)=1$, and $\left(\frac\ell P\right)=\left(\frac P\ell\right)=\left(\frac s\ell\right)=-1$. In the second case $\left(\frac{-1}P\right)=1$ and $\left(\frac2P\right)=-1$. In the third case $\left(\frac{-1}P\right)=-1$.

The Jacobi symbol $\left(\frac eP\right)$ is the product of the Legendre symbols $\left(\frac eq\right)$ over the prime factors $q$ of $P$ with multiplicity. So $\left(\frac eq\right)=-1$ for some prime $q\mid P$. Since $P$ is odd and prime to every element of $\Sigma$, the prime $q$ is odd and not in $\Sigma$. In particular $q\nmid m$, and $\left(\frac{D(M)}q\right)=\left(\frac eq\right)=-1$. ∎

So a live matrix always shows itself modulo some prime. What distinguishes $\lbrace0,1\rbrace$ and $\lbrace0,1,2\rbrace$ among the sets $\mathcal A_n$ with $n\ge2$ is that one prime serves all matrices. For $\lbrace0,1\rbrace$ alone this prime can be the number of digits.

## 9. Proof of Theorem 6

*Part 1.* Reduction is a bijection from the $k\times k$ matrices over $R$ onto the $k\times k$ matrices over $\mathbb F_p$. The matrices that reduce into $GL_k(\mathbb F_p)$ have nonzero determinant. So reduction is a bijection as stated if and only if no matrix over $R$ has a nonzero determinant divisible by $p$. If $B$ is a matrix of size $k_0$ over $R$ with nonzero determinant divisible by $p$, then the block matrix with the blocks $B$ and an identity matrix is one of any size $k\ge k_0$.

There is no such matrix in the listed cases. For $k=1$ a nonzero digit is not divisible by $p$. For $k=2$ and $\lbrace0,1\rbrace$ we have $\lvert\det M\rvert\le1$. For $k=2$ and $\lbrace-1,0,1\rbrace$ we have $\lvert ad-bc\rvert\le2$.

In all other cases there is one.

- Standard digits, $p$ odd, $k\ge2$: $(\frac{p+1}2,1;1,2)$ has determinant $p$.
- Standard digits, $p=2$, $k\ge3$: the $3\times3$ matrix with 0 on the diagonal and 1 elsewhere has determinant 2.
- Balanced digits, $p\ge5$, $k\ge2$: $(h,1;-1,2)$ has determinant $2h+1=p$, and 2 is a digit because $h\ge2$.
- Balanced digits, $p=3$, $k\ge3$: the matrix with the rows $(1,1,1)$, $(1,-1,0)$, $(1,0,-1)$ has determinant 3.

*Part 2.* By Part 1 there are $\lvert GL_2(\mathbb F_3)\rvert=(9-1)(9-3)=48$ matrices. The scalar matrices in $GL_2(\mathbb F_3)$ are $\pm I$, so the pairs $\lbrace M,-M\rbrace$ correspond to the 24 elements of $PGL_2(\mathbb F_3)$. A matrix that fixes all four lines of $\mathbb F_3^2$ is scalar, so $PGL_2(\mathbb F_3)$ embeds into the group $S_4$ of permutations of the four points and is equal to it.

Let $M$ mod 3 not be scalar, $t=a+d$. The fixed points correspond to the roots of $\chi_M$ in $\mathbb F_3$. By the formula $4\chi_M(x)=(2x-t)^2-D$ there are one, two or none for $D\equiv0,1,2\pmod3$.

- $D\equiv1$: a permutation of four points with exactly two fixed points is a transposition.
- $D\equiv0$: $M=\lambda(I+N)$ with $\lambda=\pm1$, $N\ne0$ and $N^2=0$. So $M^3=\lambda^3(I+3N+3N^2+N^3)=\lambda^3I$, and the permutation has order 3.
- $D\equiv2$, $t\equiv0$: $M^2=-\det M\cdot I$ is scalar. A permutation of order 2 without fixed points is a double transposition.
- $D\equiv2$, $t\not\equiv0$: from $D=t^2-4\det M\equiv1-\det M$ we get $\det M\equiv-1$, so $M^2=tM+I$. This is not scalar. But $M^4=t^2M^2+2tM+I=(tM+I)+2tM+I=2I$, so the order is 4.

It remains to sort the integer discriminants. We have $(a-d)^2\in\lbrace0,1,4\rbrace$ and $4bc\in\lbrace-4,0,4\rbrace$, so $D\in\lbrace-4,-3,0,1,4,5,8\rbrace$. $D=1$ requires $bc=0$ and $\lvert a-d\rvert=1$, hence $ad=0$ and $\det M=0$. It does not occur.

- $D=8$: $\lvert a-d\rvert=2$ and $bc=1$. So $t=0$ and $\det M=-2$. There are $2\cdot2=4$ matrices.
- $D=5$: $\lvert a-d\rvert=1$ and $bc=1$. One of $a,d$ is 0 and the other is $\pm1$, so $t=\pm1$. There are $4\cdot2=8$ matrices.
- $D=-4$: $a=d$ and $bc=-1$. So $\det M=a^2+1$ and $t=2a$. If $\det M=1$, then $t=0$, with 2 matrices. If $\det M=2$, then $t=\pm2\not\equiv0$, with $2\cdot2=4$ matrices.
- $D=-3$: $\lvert a-d\rvert=1$ and $bc=-1$, with $4\cdot2=8$ matrices.
- Scalar matrices: 2.

Division by 2 gives the numbers of pairs in the table. The classes of $S_4$ have the sizes 1, 8, 6, 3, 6. So $8-4=4$ pairs with $D=0$ are not scalar, and 6 pairs have $D=4$.

*Part 3.* A singular matrix has $D=(a+d)^2$, which is not in either list. It is not live, and it is reducible mod 3 because 0 is a root of $\chi_M$. For the others $D$ is a non-square if and only if $D\in\lbrace-4,-3,5,8\rbrace$, and by Lemma 1(c) $M$ is irreducible mod 3 if and only if $D\equiv2\pmod3$, that is $D\in\lbrace-4,5,8\rbrace$. The numbers are $6+8+4=18$ and $18+8=26$.

*Part 4.* For $p\ge5$ the entries of $(1,2;h,-1)$ are digits because $h\ge2$, and $D=4+8h=4p$ is not a square and is divisible by $p$. For $p=3$ the matrix $(1,1;-1,0)$ has $D=1-4=-3$. ∎

## 10. What this means for the book

- **Why exactly two are live.** Of the six permutations of three points exactly two have no fixed point, and for the digits $\lbrace0,1\rbrace$ having no fixed point modulo 2 is the same as having no rational fixed point. The golden equation $x^2=x+1$ reads modulo 2 as $\omega^2=\omega+1$. In other words, $F$ and $G$ are the matrices of multiplication by $\varphi=\frac{1+\sqrt5}2$ on $\mathbb Z[\varphi]$ in the bases $(\varphi,1)$ and $(1,\varphi)$, and $\mathbb Z[\varphi]/2$ is the field $\mathbb F_4$. The book uses this field in [Section 38.24](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch38-s24-classical-2cubed-in-quantum-4cubed-and-recursive-nesting.md#sec-ch38-24-1) with the same basis $(1,\omega)$ for the four states of an axis. There multiplication by $\omega$ is the map $G$.
- **The four fates are not conjugacy classes.** *Dead* and *collapse* belong to the same class. Already over the integers $XTX=L$, so $x+1$ and $\frac x{x+1}$ are the same map in the coordinates $x$ and $\frac1x$. Modulo 2 each of $T$, $X$, $L$ has exactly one fixed point. For *dead* it is the marked point $\infty$, for *collapse* it is another point. So the fates are the classes modulo 2 for those changes of coordinate that keep $\infty$ in place.
- **The digits $\lbrace0,1\rbrace$ are special only in a limited sense.** For $p=2$ the live matrices can be recognised modulo the number of digits, and for no other prime. Without this coupling $\lbrace0,1\rbrace$ is decided by infinitely many primes and so is $\lbrace0,1,2\rbrace$. With more than two digits there are further live discriminants, already 8, 12, 17 and 20 for the digits 0, 1, 2.
- **The table for the digits $-1,0,1$.** Section 24.3.1.2 lists 24 classes of nonsingular matrices up to sign, by discriminant and determinant. Theorem 6 explains this number as the order of $S_4$ and each row as a part of a conjugacy class. The two families with positive non-square discriminant are the 4-cycles with $D=5$ and the double transpositions with $D=8$. Only the row $D=-3$ is live and invisible modulo 3.

## 11. Earlier work and what is new

- The isomorphisms of $GL_2(\mathbb F_2)$ with $S_3$ and of $PGL_2(\mathbb F_3)$ with $S_4$ are textbook facts. So is the number $\frac{q(q-1)}2$ of conjugacy classes in $GL_2(\mathbb F_q)$ without an eigenvalue in $\mathbb F_q$, each with $q^2-q$ elements: W. Fulton and J. Harris, *Representation Theory: A First Course*, Springer, Section 5.2, [doi:10.1007/978-1-4612-0979-9](https://doi.org/10.1007/978-1-4612-0979-9). This is Theorem 2(2).
- Theorem 5 is the classical fact that an integer that is not a square is a non-residue modulo infinitely many primes, applied to the discriminant. The proof with the Jacobi symbol is the standard one: K. Ireland and M. Rosen, *A Classical Introduction to Modern Number Theory*, second edition, Springer 1990, Chapter 5, Section 2, [doi:10.1007/978-1-4757-2103-4](https://doi.org/10.1007/978-1-4757-2103-4).
- Integer matrices with integer eigenvalues have been counted by G. Martin and E. B. Wong, *The number of 2×2 integer matrices having a prescribed integer eigenvalue*, Algebra & Number Theory 2 (2008), 979–1000, [doi:10.2140/ant.2008.2.979](https://doi.org/10.2140/ant.2008.2.979), [arXiv:0808.1922](https://arxiv.org/abs/0808.1922). For entries of absolute value at most $k$ their Corollary 2 gives $16Ck^3\log k+O(k^3)$ matrices, with an explicit constant $C\approx0.5587$. The matrices over $\mathcal A_n$ that are not live are the corresponding set for entries between 0 and $n-1$. Their number is $n^2(2n-1)+W(n)$ by Theorem 2(4). The bounds of Theorem 3(4) and Proposition 1 show the same order of growth with an elementary argument. They do not give the constant. For matrices of any size see G. Martin and E. B. Wong, *Almost all integer matrices have no integer eigenvalues*, American Mathematical Monthly 116 (2009), 588–597, [doi:10.1080/00029890.2009.11920976](https://doi.org/10.1080/00029890.2009.11920976).
- The numbers of nonsingular $k\times k$ matrices over $\lbrace0,1\rbrace$ and $\lbrace-1,0,1\rbrace$ are the sequences [A055165](https://oeis.org/A055165) and [A056989](https://oeis.org/A056989) of the On-Line Encyclopedia of Integer Sequences.
- Used without proof: quadratic reciprocity with its supplementary laws, for the Legendre and the Jacobi symbol, and the Chinese remainder theorem (Ireland and Rosen, Chapters 3 and 5). Dirichlet's theorem on primes in arithmetic progressions, with density, is used only where Theorem 4(2) and Section 10 say that infinitely many primes decide a digit set, and for the density $\frac1{16}$: J.-P. Serre, *A Course in Arithmetic*, Springer 1973, Chapter VI, [doi:10.1007/978-1-4684-9884-4](https://doi.org/10.1007/978-1-4684-9884-4).

No source was found for the following: the description of the four fates as orbits, which concerns a definition of the book; the formula for the number of live matrices with the sum $W(n)$; the uniform counterexample $R_p$; the list of primes that decide a digit set; and the criterion of Theorem 6(1). They combine standard tools. The search was short, and no claim of priority is made.

Two notes in this repository ask related questions. [When the norm decides a quaternion guard](../ch38-structure-theorems/norm-decided-quaternion-guards.md) determines the primes at which a divisibility test for quaternions depends only on the norm. There the primes that ramify decide. Here the primes that decide are those that stay inert in the fields $\mathbb Q(\sqrt D)$ of all live discriminants. [Groups of the edge-sum subdivision](edge-sum-refinement-groups.md) studies which matrices modulo $q$ are products of three given matrices with integer entries. Here the matrices are not multiplied, and the question is whether a box of digits contains each invertible matrix modulo $p$ once and no other nonsingular matrix.

**What remains open here.** The leading constant of $W(n)$ is not determined. Digit systems other than the standard and the balanced one are not studied. Apart from the part of Theorem 1(3) named in Section 3, the statements are written proofs and not machine-checked.

## 12. Finite checks

The program [digit-matrices-without-rational-fixed-points.py](digit-matrices-without-rational-fixed-points.py) uses only the Python standard library and exact integer and rational arithmetic. It reads no files and uses no random numbers. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch39-structure-theorems/digit-matrices-without-rational-fixed-points.py
```

It prints one line per check and ends with `100 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 3 seconds of processor time.

| Statement | Range checked |
| --- | --- |
| Lemma 1 | (a) all matrices with entries between $-4$ and $4$, with a search for integer roots; (b) and (c) all matrices with entries between $-2$ and $2$ and all primes $q<30$ |
| Theorem 1 | complete: the six permutations, the products, the classes and orbits, all clauses on the six and on the sixteen matrices, all six ordered bases of $\mathbb F_4$ |
| Theorem 2 | all matrices over $\mathcal A_p$ for $p\le19$: each irreducible polynomial, each pair $(b,c)$, the four rows of the table; Part 4 also for every $n\le16$ |
| Theorem 3, Parts 1 to 3 | $R_p$ and $Q_p$ for all primes below 20000; the four exceptions for $p=3$; the live matrices with determinant divisible by $p$ for $p\le7$ |
| Theorem 3(4), Proposition 1 | both bounds for $2\le n\le150$, in the sharper form with $\sum\frac1\mu$ and $\sum\frac{\varphi(\mu)}{\mu^2}$ that the proofs give; the parametrisation of the quadruples for $n=24$, which is one-to-one and reaches all of them |
| Theorem 4 | all primes below 3000 for the digit sets with 2 to 12 digits; root search over all matrices for primes below 60 and for $q=163$; the 32 classes for all primes below 200000, of which 1140 decide $\lbrace0,1,2\rbrace$ (one sixteenth of the 17984 primes would be 1124); the primes $r<41$ modulo 163 |
| Theorem 5 | all 1956 non-square discriminants with $\lvert D\rvert\le2000$ have a prime $q\le37$; the construction of the proof is carried out for the 380 non-square discriminants with $\lvert D\rvert\le400$ |
| Theorem 6 | the number of nonsingular matrices against $\lvert GL_k(\mathbb F_p)\rvert$ for $k\le3$, $p\le5$ and for $k\le2$, $p=7$, both digit systems; the witnesses up to size 6; Parts 2 and 3 completely, with cycle types from the action on four points; Part 4 for all odd primes below 20000 |

For $k=3$ there are 174 nonsingular matrices over $\lbrace0,1\rbrace$ against 168 elements of $GL_3(\mathbb F_2)$, and 11808 over $\lbrace-1,0,1\rbrace$ against 11232 elements of $GL_3(\mathbb F_3)$.

Theorem 1 and Theorem 6(2), (3) are finite statements, and the program checks them completely. All other theorems speak about infinitely many primes, digits or matrices and rest on the proofs. No finite computation can confirm that no prime decides four digits, that infinitely many primes decide three, or that a share tends to $\frac12$.
