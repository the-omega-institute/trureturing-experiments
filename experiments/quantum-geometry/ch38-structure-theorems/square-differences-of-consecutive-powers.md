# When the difference of two consecutive powers is a square

The equation $8^3-7^3=169=13^2$ belongs to the numbers $q^L-(q-1)^L$. When is such a number a perfect square? For $q=2^d$ and $L\ge2$ this happens only once, at $d=L=3$. This note proves that in ordinary notation and then answers the question for every base $q$. At depth $L=3$ the bases are the numbers $1,8,105,1456,20273,\dots$ of a Pell family, and $8$ is the only prime power among them. From depth $L=4$ on there is no square for any base $q\ge2$. Finally the note says what remainders can decide. For odd $L\ge3$ remainders modulo 8 exclude every base that is not $0$ or $1$ modulo 8. For the other bases no single modulus excludes all $L$.

## 1. The question

[Section 38.24.3](https://github.com/the-omega-institute/trureturing-books/blob/6504f8ac3d46b36c7906414aefc8440e3ce7b8c3/books/quantum-geometry/en/ch38-s24-classical-2cubed-in-quantum-4cubed-and-recursive-nesting.md#sec-ch38-24-3) of *Geometric Intuition for Quantum Computing* divides a cube into $4^3=64$ cells, four along each of three axes. The cells form $2^3=8$ groups of eight, and one of these groups, the core, absorbs. The cells of the other seven groups are divided again in the same way, and so on. After $L$ levels the absorbed share is

$$
1-\Bigl(\frac78\Bigr)^L=\frac{8^L-7^L}{8^L},\qquad\text{and for }L=3\text{ it is }\frac{169}{512}=\frac{13^2}{8^3} .
$$

With $d$ axes in place of three there are $2^d$ groups, and the numerator is $(2^d)^L-(2^d-1)^L$. The book states that it is a square for $L\ge2$ only if $d=L=3$, and cites a Lean theorem for this. Two questions remain. How does the proof work, without the formal language? And what is special about the base $8$, compared with all other integers?

The answers concern integers only. They give no reason why a model should use three axes or three levels. Two other notes treat different statements of the same section: the [address layouts](address-layout-group.md) of the $8\times8$ table and the [field structures](swap-compatible-field-structures.md) on it.

## 2. Definitions and results

For integers $q\ge1$ and $L\ge0$ put

$$
N(q,L)=q^L-(q-1)^L ,
$$

with $0^0=1$. A *square* is the square of an integer. We have $N(q,0)=0$ and $N(q,1)=1$, and $N(1,L)=1$ for $L\ge1$. So $L\le1$ and $q=1$ always give squares.

The *Pell pairs* $(X_k,Y_k)$ are defined by $X_k+Y_k\sqrt3=(2+\sqrt3)^k$ for $k\ge0$, that is

$$
(X_0,Y_0)=(1,0),\qquad X_{k+1}=2X_k+3Y_k,\quad Y_{k+1}=X_k+2Y_k .
$$

They begin $(1,0),(2,1),(7,4),(26,15),(97,56),(362,209)$. A *prime power* is a number $p^e$ with $p$ prime and $e\ge1$.

**Theorem 1 (powers of two).** Let $d\ge1$ and $L\ge0$. Then $(2^d)^L-(2^d-1)^L$ is a square if and only if $L\le1$ or $d=L=3$.

**Theorem 2 (depth 3).** For an integer $q\ge1$ the following are equivalent.

- (i) $q^3-(q-1)^3=3q^2-3q+1$ is a square.
- (ii) $q=ab$ with integers $a,b\ge1$ that satisfy $a^2+6ab-3b^2=4$.
- (iii) $q=X_kY_{k+1}$ for some $k\ge0$.

The pairs in (ii) are exactly $(a,b)=(X_k,Y_{k+1})$. Their greatest common divisor is $1$ for even $k$ and $2$ for odd $k$. Every $q>1$ with these properties has at least two different prime factors, except $q=8$. So $8$ is the only prime power for which $q^3-(q-1)^3$ is a square.

The first members are $q=1,8,105,1456,20273,282360$, with $N(q,3)=1^2,13^2,181^2,2521^2,35113^2,489061^2$.

**Theorem 3 (all bases).** Let $q\ge2$ and $L\ge0$. Then $q^L-(q-1)^L$ is a square if and only if one of the following holds.

- $L\le1$.
- $L=2$ and $q=2n(n+1)+1$ for some $n\ge1$.
- $L=3$ and $q=X_kY_{k+1}$ for some $k\ge1$.

In particular there is no square for $L\ge4$.

The proof below is complete for $L\le3$, for $L=6$ and for all $L$ divisible by 4. For the other $L$ it uses a published theorem of Darmon, Merel and Poonen, which is quoted in section 5.3 and not proved here. Theorems 1 and 2 and Proposition 4 do not use it.

**Corollary.** If $q$ is a prime power, $L\ge3$ and $q^L-(q-1)^L$ is a square, then it is $8^3-7^3$.

*Proof.* Theorem 3 leaves $L=3$, and Theorem 2 leaves $q=8$. ∎

Like Theorem 3, the Corollary uses the cited theorem for those $L\ge5$ that are neither $6$ nor divisible by $4$. Powers of two are covered by Theorem 1 without it.

For $L=2$ prime powers do occur, for example $5$, $13$, $25$ and $41$.

**Proposition 4 (what congruences decide).** Let $q\ge2$.

- (a) If $q$ is not $0$ or $1$ modulo $8$, then $N(q,L)$ is not a square modulo $8$ for any odd $L\ge3$.
- (b) If $q$ is $0$ or $1$ modulo $8$, then for every $M\ge1$ there are infinitely many odd $L$ for which $N(q,L)$ is a square modulo $M$. More precisely, let $\lambda(M)$ be the exponent of the group of units modulo $M$ and $e(M)$ the largest exponent in the prime factorization of $M$, with $e(1)=0$. All $L\ge e(M)$ with $L\equiv1$ modulo $2\lambda(M)$ have this property.

So for a base such as $8$, $32$ or $128$ no finite list of congruences rules out all odd $L\ge5$ at once. This does not say that congruences are useless for a single exponent. A positive integer that is not a square is a non-residue modulo infinitely many primes, and for $q=8$ each odd $L$ from $5$ to $401$ is excluded by a prime at most $59$. The prime depends on $L$.

## 3. Powers of two

This section proves Theorem 1. For $L\le1$ the values are $0$ and $1$, and $8^3-7^3=13^2$. Let now $d\ge1$ and $L\ge2$, put $q=2^d$ and $D=2^d-1$, and suppose that $N=q^L-D^L$ is a square. We show $d=L=3$.

### 3.1 Even depth, or one axis

If $L$ is even, $D^L$ is the square of an odd number, hence $1$ modulo $4$. If $d=1$, $D^L=1$. In both cases $4$ divides $2^{dL}$, because $dL\ge2$. So $N\equiv3$ modulo $4$, and $N$ is not a square.

For even $L$ it matters that the base is a power of two: $5^2-4^2=3^2$.

### 3.2 Even $d$ and odd $L\ge3$

Let $d=2e$ and $A=2^{eL}$. Then $D\ge3$ and $N=A^2-D^L=y^2$ with $y\ge0$, so

$$
(A-y)(A+y)=D^L .
$$

Both factors are positive. A common prime factor would divide the odd number $D^L$ and also $2A$, a power of two. So the factors are coprime. Their product is an $L$-th power, and therefore each factor is an $L$-th power: $A-y=\alpha^L$ and $A+y=\beta^L$ with $\alpha,\beta\ge1$ and $\alpha\beta=D$. In particular $\alpha$ and $\beta$ are odd, and

$$
\alpha^L+\beta^L=2A=2^{eL+1} .
$$

Since $L$ is odd, $\alpha^L+\beta^L=(\alpha+\beta)S$ with $S=\sum_{i=0}^{L-1}(-1)^i\alpha^{L-1-i}\beta^i$. This is a sum of $L$ odd numbers, so $S$ is odd. It is positive and divides a power of two, so $S=1$ and $\alpha^L+\beta^L=\alpha+\beta$. Because $t^L>t$ for $t\ge2$, this forces $\alpha=\beta=1$ and $D=1$, a contradiction.

### 3.3 Odd $d\ge3$ and odd $L\ge3$

Let $\omega=\sqrt{-D}$. We calculate in the ring of numbers $x+y\omega$ with integers $x,y$. The norm $x^2+Dy^2$ is multiplicative, and $1+\omega$ has the norm $1+D=2^d$.

**Lemma 3.1.** Let $d\ge3$ and $D=2^d-1$. Let $x,y$ be odd integers with $x\equiv y$ modulo $4$ and $x^2+Dy^2=2^n$, $n\ge0$. Then $n=d+s(d-2)$ for some $s\ge0$, and

$$
2^s(x+y\omega)=\pm(1+\omega)^{s+1} .
$$

*Proof.* We use induction on $n$. Since $x^2+Dy^2\ge1+D=2^d$, we have $n\ge d$. If $n=d$, then $x^2=y^2=1$, and $x\equiv y$ modulo $4$ gives $x=y=\pm1$. So the claim holds with $s=0$.

Let $n>d$. Because $D=2^d-1$,

$$
(x-y)(x+y)=2^n-2^dy^2=2^d\bigl(2^{n-d}-y^2\bigr),
$$

and the last bracket is odd. Now $x+y\equiv2y\equiv2$ modulo $4$, so $x+y$ is divisible by $2$ exactly once. Hence $x-y=2^{d-1}e$ with an odd $e$. Put $y'=-e$ and $x'=2y+e$. Both are odd, and $x'-y'=2(y+e)$ is divisible by $4$. Moreover

$$
(x+y\omega)(1-\omega)=(x+Dy)+(y-x)\omega=(x-y+2^dy)+(y-x)\omega=2^{d-1}(x'+y'\omega) .
$$

Taking norms gives $2^n2^d=2^{2d-2}(x'^2+Dy'^2)$, so $x'^2+Dy'^2=2^{n-(d-2)}$. The exponent is smaller, and the induction hypothesis gives $n-(d-2)=d+s'(d-2)$ and $2^{s'}(x'+y'\omega)=\pm(1+\omega)^{s'+1}$. Multiplying the displayed identity by $1+\omega$ and dividing by $2^{d-1}$ yields $2(x+y\omega)=(x'+y'\omega)(1+\omega)$. So the claim holds for $n$ with $s=s'+1$. ∎

Now let $D\ge1$ be any integer and $\omega=\sqrt{-D}$. Write $(1+\omega)^t=U_t+V_t\omega$ with integers $U_t,V_t$. By the binomial theorem

$$
V_t=\sum_{i\ge0}\binom t{2i+1}(-D)^i=t-\binom t3D+\binom t5D^2-\cdots .
$$

**Lemma 3.2.** Let $D\ge1$ be an integer all of whose prime factors are at least $5$, and let $k,t\ge1$. If $D^k$ divides $V_t$, then $D^k$ divides $t$.

*Proof.* Let $p$ be a prime factor of $D$ and $p^m$ the largest power of $p$ that divides $D^k$. We show by induction on $a$ that $p^a$ divides $t$ for $0\le a\le m$. This is clear for $a=0$. Let $p^a$ divide $t$, with $a<m$, and let $i\ge1$. From

$$
(2i+1)\binom t{2i+1}=t\binom{t-1}{2i}
$$

we see that $p^{a}$ divides $p^{c}\binom t{2i+1}$, where $p^c$ is the largest power of $p$ that divides $2i+1$. Since $p^i\ge5^i>2i+1$, we have $c\le i-1$. So $\binom t{2i+1}D^i$ is divisible by $p^{a-c+i}$ and hence by $p^{a+1}$. This holds for all $i\ge1$, and therefore $V_t\equiv t$ modulo $p^{a+1}$. But $p^{a+1}$ divides $p^m$, which divides $V_t$. So $p^{a+1}$ divides $t$. For $a=m$ we obtain that $p^m$ divides $t$. This holds for every prime factor $p$ of $D$, so $D^k$ divides $t$. ∎

The prime $3$ must be excluded: for $D=3$ we have $(1+\sqrt{-3})^3=-8$, so $V_3=0$ is divisible by $9$, but $3$ is not. This is why even $d$, where $3$ divides $2^d-1$, was treated separately.

*End of the proof of Theorem 1.* Let $d\ge3$ and $L=2k+1$ be odd, $k\ge1$, and let $N=z^2$ with $z\ge1$. For odd $d$ we have $2^d\equiv2$ modulo $3$. So $D$ is not divisible by $3$. It is odd as well, and all its prime factors are at least $5$. From $z^2=2^{dL}-D^{2k+1}$ we get

$$
z^2+D\,(D^k)^2=2^{dL} .
$$

Here $z$ and $D^k$ are odd. Choose $x=z$ or $x=-z$ such that $x\equiv D^k$ modulo $4$. Lemma 3.1 with $n=dL$ gives $dL=d+s(d-2)$ and $2^sD^k=\pm V_{s+1}$. The first equation says

$$
s=\frac{2kd}{d-2} .
$$

By the second one $D^k$ divides $V_{s+1}$. Lemma 3.2 then shows that $D^k$ divides $s+1$, and so $D^k\le s+1$.

- If $d=3$, then $D=7$ and $s=6k$, so $7^k\le6k+1$. For $k\ge2$ we have $7^k=(1+6)^k>1+6k$. Hence $k=1$ and $L=3$.
- If $d\ge5$, then $D\ge31$ and $s=2k+\frac{4k}{d-2}\le\frac{10k}3$. But $D^k\ge(1+30)^k\ge1+30k>\frac{10k}3+1$, a contradiction.

So $d=L=3$. ∎

*Remark (the share itself).* The numerator $N$ is odd for $L\ge1$, so $N/2^{dL}$ is in lowest terms. It is the square of a rational number only if $N$ is a square and $dL$ is even. For $L\ge2$ this never happens, since $dL=9$ in the only case left. The share $\frac{169}{512}$ has a square numerator but is not a square.

## 4. Depth 3

**Lemma 4.1 (classical).** The integer solutions of $X^2-3Y^2=1$ with $X\ge1$ and $Y\ge0$ are exactly the Pell pairs $(X_j,Y_j)$.

*Proof.* The recursion preserves $X^2-3Y^2$, so all Pell pairs are solutions. Let conversely $(X,Y)$ be a solution with $Y\ge1$, and put $(X',Y')=(2X-3Y,\ 2Y-X)$. Then $X'^2-3Y'^2=1$. From $Y^2<X^2=3Y^2+1\le4Y^2$ we get $0\le Y'<Y$. From $4X^2=12Y^2+4>9Y^2$ we get $X'\ge1$. After finitely many such steps $Y=0$ and $X=1$. The step is the inverse of the recursion, because $2X'+3Y'=X$ and $X'+2Y'=Y$. So $(X,Y)$ is a Pell pair. ∎

We use three facts about the Pell pairs. The first two follow from the recursion and the last one from $(2+\sqrt3)^{2k+1}=(2+\sqrt3)^k(2+\sqrt3)^{k+1}$.

1. $X_{j+1}\equiv Y_j$ and $Y_{j+1}\equiv X_j$ modulo $2$. So $X_j$ is even exactly for odd $j$, and $Y_{j+1}$ has the same parity as $X_j$.
2. $X_kY_{k+1}-X_{k+1}Y_k=X_k(X_k+2Y_k)-(2X_k+3Y_k)Y_k=X_k^2-3Y_k^2=1$.
3. $Y_{2k+1}=X_kY_{k+1}+X_{k+1}Y_k$.

Facts 2 and 3 give

$$
Y_{2k+1}=2X_kY_{k+1}-1 .
$$

*Proof of Theorem 2.* We use the identity $4(3q^2-3q+1)=3(2q-1)^2+1$.

*(i) implies (iii).* Let $3q^2-3q+1=y^2$ with $y\ge1$. Then $(2y)^2-3(2q-1)^2=1$, so $(2y,2q-1)=(X_j,Y_j)$ for some $j$. As $X_j$ is even, $j=2k+1$ is odd by fact 1. So $2q-1=Y_{2k+1}=2X_kY_{k+1}-1$ and $q=X_kY_{k+1}$.

*(iii) implies (i).* If $q=X_kY_{k+1}$, then $2q-1=Y_{2k+1}$, and $X_{2k+1}=2y$ is even. The identity gives $4y^2=3(2q-1)^2+1=4(3q^2-3q+1)$.

*(ii) and (iii).* Completing the square,

$$
a^2+6ab-3b^2=(a+3b)^2-12b^2 .
$$

Let $a=X_k$ and $b=Y_{k+1}=X_k+2Y_k$. Then $a+3b=4X_k+6Y_k=2X_{k+1}$, and the expression is $4(X_{k+1}^2-3Y_{k+1}^2)=4$. Conversely let $a,b\ge1$ satisfy $a^2+6ab-3b^2=4$. Then $a+3b$ is even. With $X=\frac{a+3b}2$ we have $X^2-3b^2=1$. So $(X,b)=(X_j,Y_j)$ by Lemma 4.1, with $j\ge1$ because $b\ge1$. The inverse step in that lemma gives $a=2X-3b=X_{j-1}$, so $(a,b)=(X_{j-1},Y_j)$.

*The greatest common divisor.* Let $g=\gcd(a,b)$. Then $g^2$ divides $a^2+6ab-3b^2=4$, so $g$ is $1$ or $2$. By fact 1 both numbers are even for odd $k$ and both are odd for even $k$.

*Prime factors.* Let $q=X_kY_{k+1}>1$. Then $k\ge1$, $a=X_k\ge2$ and $b=Y_{k+1}\ge4$. Suppose $q$ is a power of a prime $p$. Then $p$ divides $a$ and $b$, so $p=g=2$. Two powers of $2$ whose greatest common divisor is $2$ include the number $2$ itself. As $b\ge4$, we get $a=X_k=2$. The $X_k$ increase strictly, so $k=1$ and $q=2\cdot4=8$. ∎

The proof also shows $q-1=X_{k+1}Y_k$ and $\sqrt{N(q,3)}=\frac12X_{2k+1}$. For $k=1$ these are $7=7\cdot1$ and $13=\frac12\cdot26$.

## 5. All bases

*Theorem 3 for $L\le3$.* For $L\le1$ there is nothing to show. For $L=2$ we have $N(q,2)=2q-1$. This is an odd number, and it is the square of $2n+1$ if and only if $q=2n(n+1)+1$. As $q\ge2$, $n\ge1$. For $L=3$ use Theorem 2.

Let now $q\ge2$ and $L\ge4$. We use throughout that $q$ and $q-1$ are coprime and have different parity.

### 5.1 Depth 6

Let $A=q^3-(q-1)^3$ and $B=q^3+(q-1)^3$, so $N(q,6)=AB$. Both are odd. A common prime factor would be odd and divide $A+B=2q^3$ and $B-A=2(q-1)^3$, which is impossible. So $A$ and $B$ are coprime. If $AB$ is a square, both are squares. Put $c=q^2-q+1$. Then

$$
B=(2q-1)\,c,\qquad A=3c-2,\qquad 4c=(2q-1)^2+3 .
$$

By the last equation $\gcd(2q-1,c)$ divides $3$.

- If it is $1$, then both factors of the square $B$ are squares, in particular $c$. But $(q-1)^2<c<q^2$ for $q\ge2$.
- If it is $3$, then $\frac{2q-1}3$ and $\frac c3$ are coprime, and their product $B/9$ is a square. So $c=3t^2$ and $A=9t^2-2$. This is a square $w^2$ only if $9t^2-w^2=2$. But $9t^2-w^2\equiv t^2-w^2$ modulo $4$, and this is $0$, $1$ or $3$.

So $N(q,6)$ is not a square. ∎

### 5.2 Depth divisible by 4

**Lemma 5.1 (Fermat).** There are no coprime integers $X>Y\ge1$ for which $X^2+Y^2$ and $X^2-Y^2$ are both squares.

*Proof.* Suppose there are, and take a pair with the smallest $X$. If $X$ and $Y$ are both odd, $X^2+Y^2\equiv2$ modulo $4$. If $X$ is even and $Y$ is odd, $X^2-Y^2\equiv3$ modulo $4$. So $X$ is odd and $Y$ is even. Let $X^2+Y^2=e^2$ and $X^2-Y^2=f^2$ with $e,f\ge1$. The parametrization of coprime Pythagorean triples, applied to $X^2+Y^2=e^2$ and to $f^2+Y^2=X^2$, gives

$$
X=u^2-v^2,\quad Y=2uv,\qquad X=r^2+s^2,\quad Y=2rs
$$

with positive integers $u,v,r,s$ and $\gcd(u,v)=\gcd(r,s)=1$. Hence $uv=rs$. Let $a=\gcd(u,r)$, $u=ac$ and $r=ab$, so $\gcd(b,c)=1$. Then $cv=bs$, and there is an integer $\delta\ge1$ with $v=b\delta$ and $s=c\delta$. Since $\gcd(r,s)=1$, also $\gcd(a,\delta)=1$. The equation $u^2-v^2=r^2+s^2$ becomes

$$
a^2(c^2-b^2)=\delta^2(b^2+c^2) .
$$

As $a^2$ and $\delta^2$ are coprime, $b^2+c^2=\kappa a^2$ and $c^2-b^2=\kappa\delta^2$ with an integer $\kappa\ge1$. It divides $2b^2$ and $2c^2$, so $\kappa$ is $1$ or $2$.

- If $\kappa=1$, then $c^2+b^2$ and $c^2-b^2=\delta^2$ are squares, $\gcd(b,c)=1$, $c>b\ge1$ and $c\le s<X$.
- If $\kappa=2$, adding and subtracting gives $c^2=a^2+\delta^2$ and $b^2=a^2-\delta^2$. Here $\gcd(a,\delta)=1$, $a>\delta\ge1$ and $a\le r<X$.

In both cases there is a pair with a smaller first member, a contradiction. ∎

Let $L=4m$, $X=q^m$ and $Y=(q-1)^m$. If $N(q,L)=X^4-Y^4=(X^2-Y^2)(X^2+Y^2)$ is a square, then so are both factors. They are odd, because $X$ and $Y$ have different parity, and a common odd prime factor would divide $2X^2$ and $2Y^2$. By Lemma 5.1 this is impossible.

### 5.3 The remaining depths

**Theorem (Darmon and Merel, Poonen).** Let $n$ be $5$, $9$ or a prime $\ge7$. If $x,y,z$ are integers with $x^n+y^n=z^2$ and $\gcd(x,y,z)=1$, then $xyz\in\lbrace0,1,-1\rbrace$.

This is contained in part 2 of the Main Theorem of Darmon and Merel, which treats all $n\ge4$. They prove it for primes $n\ge7$ with modular methods and without unproved hypotheses. The cases $n=5$ and $n=9$ are due to Poonen.

Let $L\ge5$ be neither divisible by $4$ nor equal to $6$. We claim that $L$ is divisible by $9$ or by a prime $p\ge5$. Otherwise $L$ would be $3^\beta$ or $2\cdot3^\beta$ with $\beta\le1$, that is $1$, $2$, $3$ or $6$. Let $n$ be this divisor $9$ or $p$, and let $m=L/n$, $x=q^m$ and $y=-(q-1)^m$. Because $n$ is odd,

$$
x^n+y^n=q^L-(q-1)^L=N(q,L) .
$$

If this were a square $z^2$ with $z\ge1$, then $\gcd(x,y,z)=1$ and $\lvert xyz\rvert\ge x\ge2$, contrary to the theorem. This completes the proof of Theorem 3. ∎

The theorem for exponents $4$ and $6$ speaks of sums $x^4+y^4$ and $x^6+y^6$. With an even exponent the sign of $y$ cannot be used to turn a sum into a difference. This is why sections 5.1 and 5.2 are needed.

For $q=2^d$, sections 5.1 to 5.3 give a second proof that there is no square for $L\ge4$. The proof in section 3 is preferable for these bases, because it is elementary.

## 6. Remainders

*Proof of Proposition 4.* (a) Let $L\ge3$ be odd. The cube of an even number is divisible by $8$, and the square of an odd number is $1$ modulo $8$. For even $q$ therefore $N(q,L)\equiv-(q-1)^L\equiv1-q$ modulo $8$. For odd $q$, $N(q,L)\equiv q^L\equiv q$. In both cases the result is odd. An odd square is $1$ modulo $8$, so $N(q,L)$ can be a square modulo $8$ only if $q\equiv0$ or $q\equiv1$.

(b) Let $q\equiv0$ or $1$ modulo $8$, and let $L\ge e(M)$ and $L=1+2\lambda(M)j$ with $j\ge0$. By the Chinese remainder theorem it is enough to consider the prime powers $p^k$ that divide $M$ exactly. For a number $u$ coprime to $p$ we have $u^{L-1}\equiv1$ modulo $p^k$, because $\lambda(p^k)$ divides $\lambda(M)$, and thus $u^L\equiv u$. For a multiple $u$ of $p$ we have $u^L\equiv0$, because $L\ge k$.

- If $p$ divides neither $q$ nor $q-1$, then $N(q,L)\equiv q-(q-1)=1$.
- If $p$ divides $q-1$, then $N(q,L)\equiv q$. If $p$ divides $q$, then $N(q,L)\equiv1-q$. In both cases the result is $1$ modulo $p$, and for $p=2$ it is $1$ modulo $8$ by the assumption on $q$.

A number that is $1$ modulo an odd prime $p$ is a square modulo $p^k$, and a number that is $1$ modulo $8$ is a square modulo $2^k$. Both are standard consequences of Hensel's lemma. ∎

For $q=2^d$ part (a) covers $d=1$ and $d=2$ and part (b) all $d\ge3$. The second part explains why section 3.3 uses the size of $D^k$ and not only divisibility by fixed numbers.

## 7. Literature and what is new

- **Lean.** Theorem 1, for all $d\ge1$ and $L\ge0$, is checked by the Lean kernel as [`isSquare_two_pow_pow_sub_iff`](https://github.com/the-omega-institute/trureturing/blob/1590d03294793a9d482e37f543c1dd3b0af0b4e4/D5/S3/Factorization/PowerTwoDifferenceSquare.lean#L376), with the three standard axioms `propext`, `Classical.choice` and `Quot.sound`. Section 3 follows the same method. Lemmas 3.1 and 3.2 are the auxiliary statements `odd_solution_eq_pow` and `pow_dvd_index` of that file. Theorems 2 and 3, the Corollary and Proposition 4 are written proofs and have not been checked by a proof assistant.
- **Theorem 1 in the literature.** The equation $x^2+D^m=2^n$ is a generalized Ramanujan–Nagell equation. M. Le and G. Soydan, *A brief survey on the generalized Lebesgue–Ramanujan–Nagell equation*, Surveys in Mathematics and its Applications 15 (2020), 473–523, [arXiv:2001.09617](https://arxiv.org/abs/2001.09617), list in Theorem 2.7 of the arXiv version all odd $D>1$ for which $x^2+D^m=2^{n+2}$ has more than one solution in positive integers $x,m,n$. For $D=2^d-1$ with $d\ge3$ the only solution with $m\ge2$ in that list is $13^2+7^3=2^9$. The book explains how Theorem 1 follows from this.
- **Depth 3.** That consecutive cubes differ by a square along a Pell family is classical. The bases are sequence [A001922](https://oeis.org/A001922) of the OEIS, which also records the product formula $X_kY_{k+1}$, and the square roots are sequence [A001570](https://oeis.org/A001570). So the equivalence of (i) and (iii) is known. The entries refer to J. Brenner and E. P. Starke, *Problem E702*, American Mathematical Monthly 53 (1946), 464, [doi:10.2307/2306254](https://doi.org/10.2307/2306254), and V. Thébault, *Consecutive cubes with difference a square*, American Mathematical Monthly 56 (1949), 174–175, [doi:10.2307/2305033](https://doi.org/10.2307/2305033).
- **Depth 4 and more.** H. Darmon and L. Merel, *Winding quotients and some variants of Fermat's Last Theorem*, Journal für die reine und angewandte Mathematik 490 (1997), 81–100, [doi:10.1515/crll.1997.490.81](https://doi.org/10.1515/crll.1997.490.81), Main Theorem, part 2. B. Poonen, *Some diophantine equations of the form $x^n+y^n=z^m$*, Acta Arithmetica 86 (1998), 193–205, [doi:10.4064/aa-86-3-193-205](https://doi.org/10.4064/aa-86-3-193-205). Lemma 5.1 is Fermat's theorem that the area of a right triangle with integer sides is not a square, in a well-known equivalent form.

Relative to the book and to the Lean file, this note adds the following.

- It proves Theorem 1 in ordinary notation.
- It adds to the known family at depth 3 the quadratic form $a^2+6ab-3b^2=4$ for the two factors, their greatest common divisor, and the conclusion that $8$ is the only prime power.
- It lists all squares $q^L-(q-1)^L$ for every base. For $L\ge5$ not divisible by $4$ and different from $6$ this is a direct application of the cited theorem. Depth 6 is settled by the short elementary argument of section 5.1.
- It shows which bases are excluded by remainders alone.

The new arguments are short. A short search found no source for the prime power statement, for the list in Theorem 3 or for the statement about moduli. No claim of priority is made.

## 8. Finite checks

The program [square-differences-of-consecutive-powers.py](square-differences-of-consecutive-powers.py) uses only the Python standard library and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/square-differences-of-consecutive-powers.py
```

It prints one line per check and ends with `37 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 2 seconds of processor time. All arithmetic is exact, with integers, and nothing is sampled at random.

| Statement | Range checked |
| --- | --- |
| Theorem 1 | all $d\le80$, $0\le L\le200$ |
| The share is not a rational square for $L\ge2$ | $d\le60$, $L\le100$ |
| Section 3.2 | $\alpha^L+\beta^L$ for odd $\alpha\le\beta<400$ and $L=3,5,7,9$ |
| Lemma 3.1 | all 170 solutions with odd $x\equiv y$ modulo $4$, $3\le d\le9$ and $n\le36$ |
| Lemma 3.2 | nine values of $D$ up to $2047$, $t\le1000$, $k\le3$, and the counterexample $D=3$ |
| End of section 3.3 | the inequality $D^k\le s+1$ for odd $d\le61$, $k\le60$ |
| Lemma 4.1 | $Y\le200000$ |
| Theorem 2 | (i) and (iii) for $q\le2000000$; (ii) for all factorizations of $q\le30000$ and for all $b\le200000$; identities, greatest common divisors and prime factors for $k<400$ |
| Theorem 3 | $L=2$ for $q\le100000$; $4\le L\le40$ for $q\le3000$; $41\le L\le200$ for $q\le100$ |
| Section 5.1 | $q\le100000$ directly, the factorizations for $q\le5000$, and $q=X_kY_{k+1}$ for $k<1000$ |
| Lemma 5.1 | $X\le2500$ |
| Section 5.3 | the case distinction for $4\le L\le5000$; the cited theorem for $n=5,7,9,11$ and coprime $\lvert y\rvert\le x\le300$ |
| Corollary | prime powers $q\le3000$, $3\le L\le40$ |
| Proposition 4 | (a) for $q\le400$ and odd $L\le59$; (b) for all $M\le500$, twelve bases and three exponents each, and for five bases and one large modulus, a product of powers of 12 primes |
| Single exponents | $q=8$, odd $5\le L\le401$: a prime at most $59$ excludes each of them |

The checks cover finite ranges. That there is no further square for larger $d$, $L$ or $q$ rests on the proofs in sections 3 to 5. For the depths treated in section 5.3 it also rests on the theorem quoted there, and the small search for that theorem is no substitute for its proof.
