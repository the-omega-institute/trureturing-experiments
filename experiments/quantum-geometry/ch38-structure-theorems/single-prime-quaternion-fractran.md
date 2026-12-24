# Halting times of quaternion FRACTRAN at a single prime

Conway's language FRACTRAN keeps a positive integer and multiplies it by the first fraction in a list that gives an integer again. The quaternion version keeps an integral quaternion and multiplies it on the right by rational quaternions. This note studies the quaternion programs in which only one prime $p$ occurs. For $p=2$ such a program is a trivial counter: it never halts, or it halts within a number of steps that is linear in the size of the input. For every odd prime this is false. There is a program with two rules that halts after exactly $X(X+3)/2$ steps on inputs of size proportional to $X$, and there are programs with two rules whose halting times exceed any given power of the size. The state at an odd prime is a vertex of a regular tree together with one counter, and the note gives the exact rule by which the two interact.

## 1. The question

[Section 38.14](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch38-s14-omega-fractran-observer-rational-isa.md) of *Geometric Intuition for Quantum Computing* introduces the quaternion version under the name Ω-FRACTRAN. Scalar FRACTRAN programs need auxiliary primes that serve as flags, because integers commute and forget the order of their factors. Quaternions do not commute. [Section 38.14.2.2](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch38-s14-omega-fractran-observer-rational-isa.md#sec-ch38-14-2-2) shows this for the prime 5. A table of two rules reads the last factor of $(1+2i)(1+2j)$ and of $(1+2j)(1+2i)$ correctly, although both products have norm 25. The section calls this a stack that the single prime 5 carries, and it says that the quaternion version needs no flag primes.

What kind of machine does a single prime give? If its state were a stack and nothing else, a run that halts would have length at most linear in the height of the stack (Proposition 6), and it would be decidable whether a run halts. The theorems below show how far this picture is right. One prime gives a stack only together with a counter. The counter can hold half of the stack, and this already makes halting times quadratic.

## 2. Definitions

**Quaternions.** $\mathbb D$ is the algebra of rational quaternions $x=x_0+x_1i+x_2j+x_3k$ with $i^2=j^2=k^2=ijk=-1$. The conjugate is $\bar x=x_0-x_1i-x_2j-x_3k$, the norm is $N(x)=x\bar x=\sum x_t^2$, and the trace is $\mathrm{Tr}(x)=x+\bar x=2x_0$. A quaternion is *integral* if its coordinates are all integers or all halves of odd integers. The integral quaternions form the *Hurwitz order* $H$. Its elements with integer coordinates form the subring $L$. A *unit* is an element of $H$ whose inverse is in $H$.

**Programs.** Let $p$ be a prime and $H[1/p]=\lbrace p^{-s}x:x\in H,\ s\ge0\rbrace$. A *program over $p$* is a finite nonempty list $Q=(q_1,\dots,q_m)$ of nonzero elements of $H[1/p]$ with $N(q_i)=p^{e_i}$, $e_i\in\mathbb Z$. The elements $q_i$ are its *rules*. The machine starts at a nonzero $x\in H$. One *step* replaces $x$ by $xq_i$ for the least $i$ with $xq_i\in H$. We say that rule $i$ *fires*. If there is no such $i$, the machine halts. $T_Q(x)\in\mathbb N\cup\lbrace\infty\rbrace$ is the number of steps before it halts. The size of the input is measured by $h(x)=v_p(N(x))\ge0$, the exponent of $p$ in the norm.

**The element $\pi$.** For odd $p$ we use integers $a_0,a_1,a_2$ and $r\in\lbrace1,2\rbrace$ with

$$
a_0^2+a_1^2+a_2^2=p^r,\qquad p\nmid a_0,\qquad(a_1,a_2)\ne(0,0). \tag{1}
$$

They exist for every odd prime (Lemma 2). Put $\pi=a_0+a_1i+a_2j$, so that $\pi\bar\pi=p^r$. Let $\nu\in\lbrace i,j,k\rbrace$ be orthogonal to $a_1i+a_2j$. The choice $\nu=k$ always works. For $p=5$ one can take $\pi=1+2i$ and $\nu=j$ or $\nu=k$, and for $p=3$ one can take $\pi=1+i+j$ and $\nu=k$, both with $r=1$. Powers of $\pi$ and $\bar\pi$ with negative exponents are allowed. They lie in $H[1/p]$, because $\pi^{-1}=\bar\pi/p^r$.

**Contents.** For nonzero $x\in H[1/p]$ the *content* $c(x)$ is the largest integer $c$ with $p^{-c}x\in H$. It exists, because $p^{-c}x\in H$ implies $2c\le v_p(N(x))$. For $x\in H$ it is the exponent of the largest power of $p$ that divides $x$, and in general $x\in H$ if and only if $c(x)\ge0$.

**The tree.** Let $p$ be odd, let $\mathbb Z_p\subset\mathbb Q_p$ be the $p$-adic integers and numbers, and let

$$
\varphi:\ \mathbb D\otimes\mathbb Q_p\to M_2(\mathbb Q_p)
$$

be an isomorphism of $\mathbb Q_p$-algebras that maps $H\otimes\mathbb Z_p$ onto $M_2(\mathbb Z_p)$. An explicit one is given in section 8. A *lattice* is a subgroup $\mathbb Z_pf_1\oplus\mathbb Z_pf_2$ of the row space $\mathbb Q_p^2$ with a basis $f_1,f_2$, and $[\Lambda]$ is the class of all multiples $t\Lambda$, $t\in\mathbb Q_p^\times$. The classes are the vertices of the Bruhat–Tits tree $\mathcal T$. Two classes are joined by an edge if they have representatives with $\Lambda\supsetneq\Lambda'\supsetneq p\Lambda$. We use the following standard facts (J.-P. Serre, *Trees*, Chapter II, §1.1).

- (S1) $\mathcal T$ is a tree in which every vertex has $p+1$ neighbours.
- (S2) If $f_1,f_2$ is a basis of $\Lambda$ and $p^af_1,p^bf_2$ is a basis of $\Lambda'$, then the distance $d([\Lambda],[\Lambda'])$ is $\lvert a-b\rvert$.
- (S3) For $g\in GL_2(\mathbb Q_p)$ the map $[\Lambda]\mapsto[\Lambda g]$ is an automorphism of $\mathcal T$.

Put $o=[\mathbb Z_p^2]$, and for nonzero $x,q\in H[1/p]$ put $v(x)=[\mathbb Z_p^2\varphi(x)]$ and $g_q[\Lambda]=[\Lambda\varphi(q)]$. The matrices $\varphi(x)$ and $\varphi(q)$ are invertible because $x$ and $q$ are, so $v(x)$ is a vertex and $g_q$ is one of the maps in (S3). For vertices $v,a$ let $(v\mid a)$ be the number of edges that the paths from $o$ to $v$ and from $o$ to $a$ have in common at their beginning.

## 3. Results

**Theorem 1 (quadratic halting times).** Let $p$ be an odd prime, let $\pi,r,\nu$ be as in section 2, and put

$$
q_1=\pi^{-1}\bar\pi=\bar\pi^2/p^r,\qquad q_2=\nu\pi^{-1}=\nu\bar\pi/p^r.
$$

Then $N(q_1)=1$ and $N(q_2)=p^{-r}$. Let $y\in H$ with $p\nmid N(y)$, for instance a unit, let $u,w\ge0$, and put $x=y\pi^u\bar\pi^w$ and $n=u+w$. Then $h(x)=rn$, and the machine started at $x$ halts after exactly

$$
T_Q(x)=u+\frac{n(n+1)}2
$$

steps. In particular $T_Q(\pi^X)=X(X+3)/2$ with $h(\pi^X)=rX$. So there is no constant $C$ such that $T_Q(x)\le C(1+h(x))$ for all $x$ from which the machine halts. The same holds if "integral" is replaced by "having integer coordinates" everywhere and $y\in L$.

At $p=5$ the two programs with $\pi=1+2i$ are

$$
\Bigl(\frac{-3-4i}5,\ \frac{j+2k}5\Bigr)\ (\nu=j),\qquad\Bigl(\frac{-3-4i}5,\ \frac{-2j+k}5\Bigr)\ (\nu=k).
$$

At $p=3$ with $\pi=1+i+j$ the program is $\bigl((-1-2i-2j)/3,\ (i-j+k)/3\bigr)$.

**Theorem 2 (no common degree).** Let $p,\pi,r,\nu$ be as before and let $A\ge3$ be odd. The program

$$
q_1=\pi^{-2}\bar\pi^A,\qquad q_2=\nu\pi^{A-1}\bar\pi^{-1}
$$

has $N(q_1)=N(q_2)=p^{r(A-2)}$. For $n\ge0$ it halts from $\pi^{2^n-1}$ after exactly

$$
T_n=\sum_{j=0}^{n-1}A^j2^{n-1-j}+\frac{A^n-1}2\ \ge\ \frac{(1+h/r)^{\log_2A}-1}2
$$

steps, where $h=r(2^n-1)$. For $A=3$ this is $T_n=(3^{n+1}-2^{n+1}-1)/2$. Consequently, for every $\gamma$ there is a program with two rules that violates every bound $T_Q(x)\le C(1+h(x))^\gamma$. Both of its rules increase the norm.

**Theorem 3 (what one odd prime can simulate).** Let $p,\pi,r,\nu$ be as before, and let $y\in H$ with $p\nmid N(y)$.

(a) *FRACTRAN with two primes.* Let $(2^{a_1}3^{b_1},\dots,2^{a_m}3^{b_m})$ be a list of fractions, $a_i,b_i\in\mathbb Z$. The program $(\pi^{a_1}\bar\pi^{b_1},\dots,\pi^{a_m}\bar\pi^{b_m})$ started at $y\pi^u\bar\pi^w$ fires the same rules in the same order as this FRACTRAN program started at $2^u3^w$.

(b) *Maps with one slope.* Let $d\ge1$, $A\ge0$ and $0\le\varrho_0\le d$ be integers, and let $b_\varrho\ge0$ be integers for $\varrho_0\le\varrho<d$. Put $g(X)=A\lfloor X/d\rfloor+b_{X\bmod d}$ for all $X\ge0$ with $X\bmod d\ge\varrho_0$. Consider the program

$$
\bigl(\pi^{-d}\bar\pi^A,\ s_{d-1},\ s_{d-2},\dots,s_{\varrho_0}\bigr),\qquad s_\varrho=\nu\pi^{b_\varrho}\bar\pi^{-\varrho}.
$$

Started at $y\pi^X$, it halts if and only if the orbit $X_0=X$, $X_{t+1}=g(X_t)$ reaches a number $X_n$ with $X_n\bmod d<\varrho_0$. For the first such $n$ it halts after

$$
\sum_{t<n}\Bigl(\Bigl\lfloor\frac{X_t}d\Bigr\rfloor+1\Bigr)+\Bigl\lfloor\frac{X_n}d\Bigr\rfloor
$$

steps.

Theorem 2 is the case $d=2$, $\varrho_0=1$, $b_1=A-1$ of (b).

**Theorem 4 (the prime 2).** Let $Q$ be a program over $p=2$, $N(q_i)=2^{e_i}$. Then rule $i$ can be applied to $x\in H$ if and only if $h(x)+e_i\ge0$. If some $e_i\ge0$, the machine halts from no $x$. If all $e_i<0$, it halts from every $x$, and

$$
T_Q(x)\le\frac{h(x)}{\min_i\lvert e_i\rvert}\le h(x).
$$

So it is decidable whether the machine halts. The answer does not depend on $x$, and the bound $h(x)$ is attained for the program $\bigl((1+i)^{-1}\bigr)$.

**Theorem 5 (a tree and a counter).** Let $p$ be odd. For nonzero $x,q\in H[1/p]$:

1. $c(x)$ is the least $p$-adic valuation of an entry of $\varphi(x)$.
2. $d(o,v(x))=v_p(N(x))-2c(x)$.
3. $v(xq)=g_q(v(x))$, and $g_q(o)=v(q)$.
4. $c(xq)=c(x)+c(q)+(v(x)\mid g_q^{-1}o)$.

Let $Q$ be a program over $p$, and put $a_i=g_{q_i}^{-1}o$, $r_i=e_i-2c(q_i)$, $R=\max_ir_i$ and $M=\max(0,\max_i(-c(q_i)))$. Then $r_i=d(o,a_i)$, and for a state $x\in H$ with vertex $v=v(x)$ and content $c=c(x)$:

5. Rule $i$ can be applied if and only if $c\ge-c(q_i)-(v\mid a_i)$. If it fires, the new vertex is $g_{q_i}v$ and the new content is $c+c(q_i)+(v\mid a_i)$. So the sequence of rules that fire, and with it $T_Q(x)$, depends only on $(v,c)$.
6. Which rule fires, if any, depends only on $\min(c,M)$ and on the first $R$ edges of the path from $o$ to $v$ (on the whole path if it is shorter). If $c\ge\max(0,-c(q_1))$, then rule 1 fires.
7. Let $l=(v\mid a_i)$. The path from $o$ to $g_{q_i}v$ consists of $r_i-l$ new edges followed by the image under $g_{q_i}$ of the path from $o$ to $v$ without its first $l$ edges.

The number $M$ is defined by the contents of the rules, not by their norms. For the program of Theorem 2 with $p=5$, $A=3$ both exponents $e_i$ are 1, but $c(q_1)=-2$, and at $x=1$ no rule applies.

**Pushdown automata.** A *deterministic pushdown automaton without input* has a finite set $S$ of states, a finite stack alphabet $\Gamma$ and a partial map $\delta:S\times\Gamma\to S\times\Gamma^\ast$, where $\Gamma^\ast$ is the set of finite words. A configuration is a pair of a state and a word, and the last letter of the word is the top of the stack. If the state is $s$, the top letter is $\gamma$ and $\delta(s,\gamma)=(s',z)$, one step replaces $\gamma$ by $z$ and $s$ by $s'$. The automaton halts if the stack is empty or $\delta(s,\gamma)$ is undefined. Let $D^\ast$ be the largest number of steps in a halting run that starts with a one-letter stack, and 0 if there is no such run.

**Proposition 6.** From a configuration with $n$ letters on the stack the automaton halts within $nD^\ast$ steps or never.

**Corollary 7.** Let $Q$ be the program of Theorem 1. Let an automaton as above, a constant $\kappa$ and, for every $X\ge0$, a configuration $C_X$ with at most $\kappa(1+X)$ letters be given, and suppose that the automaton halts from every $C_X$. Then for every $\eta>0$ the number of steps from $C_X$ is less than $\eta T_Q(\pi^X)$ for all large $X$. So no automaton of this kind runs through the computations of $Q$ on the inputs $\pi^X$ with a stack of height proportional to $X$ and at least a fixed positive number of steps, on average, for each step of $Q$.

## 4. What this says about Section 38.14, and what is open

The stack is there, but not alone. The path from $o$ to $v(x)$ is the stack, and its top is the end at $o$. By part 7 of Theorem 5 a rule removes some edges at the top, puts new ones there and carries the rest along by an automorphism of the tree. The content $c(x)$ is a counter, and by part 6 a program sees it only below the threshold $M$. The run in Theorem 1 shows what the counter does. From $\pi^X$ the first $X$ steps lead through $\pi^{X-w}\bar\pi^w$, $w=0,1,\dots,X$. The content of this state is $r\min(X-w,w)$ and its distance from $o$ is $r\lvert X-2w\rvert$ (Lemma 4 and part 2). So the stack shrinks to at most $r$ edges while the counter rises to $r\lfloor X/2\rfloor$, and then a stack of the original height is rebuilt while the counter returns to 0. The second rule exchanges the roles of $\pi$ and $\bar\pi$ and removes one factor, and the next round begins. In this way every factor is moved many times. By Corollary 7 a stack without the counter cannot sustain runs of this length.

The table of the book for $p=5$ consists of two rules of norm $1/5$. Each step lowers $h$ by 1, so it halts within $h(x)$ steps from every $x$. In general, a program at any prime in which all exponents $e_i$ are negative halts within $h(x)$ steps. Quadratic halting times need rules that keep or increase the norm.

By Theorem 3(a) one odd prime contains FRACTRAN with two registers, and the rules with the factor $\nu$ can also exchange the registers. FRACTRAN with arbitrary fractions is universal by Conway's theorem. The quaternion machine contains it as the case in which all rules are positive rational numbers and the starting value is a positive integer, because $H\cap\mathbb Q=\mathbb Z$. These programs use several primes. For a single odd prime the following is not settled here.

- Is it decidable whether a program over one odd prime halts? A decision procedure would decide, for every map $g$ of Theorem 3(b), whether a given orbit reaches a residue below $\varrho_0$. Conway's undecidable maps have different slopes on different residue classes, so they are not of this form. We know neither a decision procedure for the maps in Theorem 3(b) nor a proof that there is none.
- Are the programs over one odd prime universal? If they were, the first question would have a negative answer.
- For a fixed program over an odd prime, are the halting times bounded by a polynomial in $h$? Theorem 2 only excludes a degree that works for all programs.

An example shows that Theorem 3(b) meets open questions already for three rules. Take $d=3$, $A=4$, $\varrho_0=1$, $b_1=1$, $b_2=2$. Then $g(X)=\lfloor4X/3\rfloor$ for $3\nmid X$. At $p=5$, with $\pi=1+2i$ and $\nu=j$, the program is

$$
\Bigl(\frac{29-278i}{125},\ \frac{-7j+24k}{25},\ \frac{-3j-4k}5\Bigr),
$$

and from $(1+2i)^X$ it halts if and only if the orbit of $X$ under $X\mapsto\lfloor4X/3\rfloor$ contains a multiple of 3. For $X=1,2$ this is false, since $\lfloor4X/3\rfloor=X$. Carelli (Example 19 of the paper cited in section 10) states that it is open, to the author's knowledge, whether it is true for every $X\ge3$. A direct computation confirms it for $3\le X\le100000$.

## 5. Integrality

**Lemma 1.**

1. $H$ is a ring. If $y\in H$, then $\mathrm{Tr}(y)$ and $N(y)$ are integers, and $N(y)$ is odd if $y$ has half-integral coordinates. The units of $H$ are the 24 elements $\pm1,\pm i,\pm j,\pm k,(\pm1\pm i\pm j\pm k)/2$ of norm 1. $H\cap\mathbb Q=\mathbb Z$.
2. Let $y\in H$ with $p\nmid N(y)$ and $x\in H[1/p]$. Then $yx\in H$ if and only if $x\in H$. The same holds with $L$ and $L[1/p]$ in place of $H$ and $H[1/p]$.

*Proof.* 1. The elements $\omega=(1+i+j+k)/2,i,j,k$ form a basis of $H$ over $\mathbb Z$. Indeed, a quaternion with integer coordinates is $2y_0\omega+(y_1-y_0)i+(y_2-y_0)j+(y_3-y_0)k$, a quaternion with half-integral coordinates is $\omega$ plus one with integer coordinates, and conversely $n\omega$ plus an integral combination of $i,j,k$ has integer or half-integral coordinates according to the parity of $n$. The products of two basis elements lie in $H$: $\omega^2=\omega-1$, the products of $i,j,k$ are $\pm1,\pm i,\pm j,\pm k$, and a product of $\omega$ with one of $i,j,k$, on either side, has the coordinates $\pm1/2$, for example $i\omega=(-1+i-j+k)/2$. So $H$ is a ring. The trace $2y_0$ is an integer. If the coordinates are half-integral, then $4N(y)$ is a sum of four odd squares, hence $4$ modulo $8$, and $N(y)$ is odd. If $\varepsilon$ is a unit, $N(\varepsilon)N(\varepsilon^{-1})=1$ gives $N(\varepsilon)=1$. The elements of norm 1 are those listed, and each has the inverse $\bar\varepsilon\in H$. A rational number in $H$ has the coordinate $x_1=0$, so $x_0$ is an integer.

2. If $yx\in H$, then $N(y)x=\bar yyx\in H$. Also $p^sx\in H$ for some $s\ge0$. Since $N(y)$ and $p^s$ are coprime integers, $x$ is an integral combination of $N(y)x$ and $p^sx$, so $x\in H$. The converse is clear, and the argument for $L$ is the same. ∎

**Lemma 2.** For every odd prime $p$ there are integers with (1).

*Proof.* If $p\equiv1\pmod4$, then $p=a_0^2+a_1^2$ by Fermat's theorem. Both terms are positive because $p$ is not a square. So $0<\lvert a_0\rvert<\sqrt p$, and we take $a_2=0$ and $r=1$.

If $p\equiv3\pmod4$, then $p=b_0^2+b_1^2+b_2^2+b_3^2$ by Lagrange's theorem. Put $b=b_0+b_1i+b_2j+b_3k$. Multiplication gives $bi\bar b=x_1i+x_2j+x_3k$ with

$$
x_1=b_0^2+b_1^2-b_2^2-b_3^2,\quad x_2=2(b_1b_2+b_0b_3),\quad x_3=2(b_1b_3-b_0b_2),
$$

and $x_1^2+x_2^2+x_3^2=N(b)^2N(i)=p^2$. Suppose that only one of the three numbers is nonzero. It is $\pm p$, so it is odd and must be $x_1$. From $b_0^2+b_1^2+b_2^2+b_3^2=p$ and $x_1=\pm p$ we get $b_2=b_3=0$ or $b_0=b_1=0$, and $p$ is a sum of two squares. This is impossible for $p\equiv3\pmod4$. So at least two of the numbers are nonzero, and each of them has absolute value less than $p$. Let $a_0$ be one that is nonzero and $a_1,a_2$ the other two, and take $r=2$. ∎

From now on $p$ is odd until section 7, and $\pi,r,\nu$ are as in section 2.

**Lemma 3.** $z\nu=\nu\bar z$ for every $z$ in the field $\mathbb Q(\pi)=\mathbb Q+\mathbb Q\pi$.

*Proof.* Let $\mu=a_1i+a_2j$. Then $\pi=a_0+\mu$ and $\mathbb Q(\pi)=\mathbb Q+\mathbb Q\mu$. Two orthogonal quaternions without real part anticommute, so $\mu\nu=-\nu\mu$. For $z=s+t\mu$ with rational $s,t$ this gives $z\nu=\nu(s-t\mu)=\nu\bar z$. ∎

**Lemma 4.** Let $y\in H$ with $p\nmid N(y)$.

1. For $s,t\in\mathbb Z$ we have $y\pi^s\bar\pi^t\in H$ if and only if $s\ge0$ and $t\ge0$. The same holds with $L$ in place of $H$ if $y\in L$.
2. For $u,w\ge0$ the content of $y\pi^u\bar\pi^w$ is $r\min(u,w)$.

*Proof.* First we show that $p^{-1}\pi^n$ and $p^{-1}\bar\pi^n$ are not in $H$ for $n\ge0$. Put $t_n=\mathrm{Tr}(\pi^n)=\mathrm{Tr}(\bar\pi^n)$. From $\pi^2=2a_0\pi-p^r$ we get $t_n=2a_0t_{n-1}-p^rt_{n-2}$ for $n\ge2$, with $t_0=2$ and $t_1=2a_0$. So $t_n\equiv(2a_0)^n\pmod p$ for $n\ge1$. Since $p$ is odd and does not divide $a_0$, no $t_n$ is divisible by $p$. The trace $t_n/p$ of $p^{-1}\pi^n$ is not an integer, and Lemma 1 gives the claim.

1. By Lemma 1 we may take $y=1$. If $s,t\ge0$, then $\pi^s\bar\pi^t$ is a product of elements of $L$. Suppose that $s<0$ and $s\le t$. Then $\pi^s\bar\pi^t=(\pi\bar\pi)^s\bar\pi^{t-s}=p^{rs}\bar\pi^{t-s}$. If this were in $H$, then its multiple by the integer $p^{-rs-1}$, which is $p^{-1}\bar\pi^{t-s}$, would be in $H$. The case $t<0$, $t\le s$ is symmetric. An element that is not in $H$ is not in $L$.

2. Again let $y=1$ and by symmetry $u\le w$. Then $p^{-c}\pi^u\bar\pi^w=p^{ru-c}\bar\pi^{w-u}$. This is in $H$ for $c=ru$ and not for $c=ru+1$. ∎

**Lemma 5.** Let $a,b\in\mathbb Z$, $u,w\ge0$, $y\in H$ with $p\nmid N(y)$, and $x=y\pi^u\bar\pi^w$.

1. $x\cdot\pi^a\bar\pi^b=y\pi^{u+a}\bar\pi^{w+b}$, and this is in $H$ if and only if $u+a\ge0$ and $w+b\ge0$.
2. $x\cdot\nu\pi^a\bar\pi^b=(y\nu)\pi^{w+a}\bar\pi^{u+b}$ with $N(y\nu)=N(y)$, and this is in $H$ if and only if $w+a\ge0$ and $u+b\ge0$.

The same holds with $L$ in place of $H$ if $y\in L$.

*Proof.* The products follow from the commutativity of $\mathbb Q(\pi)$ and from Lemma 3, which gives $\pi^u\bar\pi^w\nu=\nu\bar\pi^u\pi^w$. The criterion is Lemma 4. ∎

So on the states $y\pi^u\bar\pi^w$ a program with rules of these two kinds acts on the pair $(u,w)$. A rule of the first kind adds a vector, a rule of the second kind exchanges the entries and adds a vector, and a rule can be applied if the result has no negative entry.

## 6. Proofs of Theorems 1 to 3

*Proof of Theorem 1.* By Lemma 5 the rules act on the pairs $(u,w)$ as follows. Rule 1 leads from $(u,w)$ to $(u-1,w+1)$ and can be applied if $u\ge1$. Rule 2 leads from $(u,w)$ to $(w-1,u)$ and can be applied if $w\ge1$. So the machine moves

- from $(u,w)$ to $(u-1,w+1)$ if $u\ge1$,
- from $(0,w)$ to $(w-1,0)$ if $w\ge1$,

and it halts at $(0,0)$. The first move keeps $n=u+w$ and lowers $u$, and the second lowers $n$. So every run ends. Put $S(u,w)=u+n(n+1)/2$. Then $S(0,0)=0$. For $u\ge1$ we have $S(u,w)=1+S(u-1,w+1)$. For $w\ge1$ we have

$$
1+S(w-1,0)=1+(w-1)+\frac{(w-1)w}2=\frac{w(w+1)}2=S(0,w).
$$

By induction along the run $T_Q(x)=S(u,w)$. The norm of $x$ is $N(y)p^{rn}$, so $h(x)=rn$. Since $X(X+3)/2$ exceeds $C(1+rX)$ for large $X$, no linear bound holds. For integer coordinates the proof is the same, because Lemma 5 holds for $L$ and $\nu\in L$. The coefficients of the examples follow by multiplying out. ∎

The condition $p\nmid a_0$ in (1) cannot be dropped. For $p=5$ and $\pi=3i+4j$, with $r=2$ and $a_0=0$, the first rule is $\pi^{-1}\bar\pi=-1$, and the machine never halts.

*Proof of Theorem 3.* (a) A FRACTRAN program applies the fraction $2^{a_i}3^{b_i}$ to $2^u3^w$ if and only if $u+a_i\ge0$ and $w+b_i\ge0$, and the result is $2^{u+a_i}3^{w+b_i}$. By Lemma 5(1) the rule $\pi^{a_i}\bar\pi^{b_i}$ does the same with the pair $(u,w)$.

(b) By Lemma 5 rule 1 leads from $(u,w)$ to $(u-d,w+A)$ and can be applied if and only if $u\ge d$, because $w+A\ge0$. The rule $s_\varrho$ leads from $(u,w)$ to $(w+b_\varrho,u-\varrho)$ and can be applied if and only if $u\ge\varrho$, because $w+b_\varrho\ge0$. Start at $(X,0)$ and let $\varrho'=X\bmod d$. Rule 1 fires $\lfloor X/d\rfloor$ times and leads to $(\varrho',A\lfloor X/d\rfloor)$. Then it cannot be applied, and the rules $s_{d-1},\dots,s_{\varrho_0}$ are tried in this order. The first with $\varrho\le\varrho'$ is $s_{\varrho'}$ if $\varrho'\ge\varrho_0$. It leads to $(A\lfloor X/d\rfloor+b_{\varrho'},0)=(g(X),0)$, and the round has taken $\lfloor X/d\rfloor+1$ steps. If $\varrho'<\varrho_0$, no rule applies and the machine halts. Repeat the argument for $X_1,X_2,\dots$ ∎

*Proof of Theorem 2.* The norms are $p^{r(-2+A)}$ and $p^{r(A-1-1)}$. The program is that of Theorem 3(b) with $d=2$, $\varrho_0=1$, $b_1=A-1$, since $s_1=\nu\pi^{A-1}\bar\pi^{-1}$. Here $g(X)=A(X-1)/2+A-1=A(X+1)/2-1$ for odd $X$, and the machine halts when an even number is reached. Let $X_0=2^n-1$. By induction $X_t+1=A^t2^{n-t}$ for $t\le n$. For $t<n$ this is even, so $X_t$ is odd, and the round takes $(X_t-1)/2+1=A^t2^{n-1-t}$ steps. $X_n=A^n-1$ is even, and the last round takes $(A^n-1)/2$ steps. This gives $T_n$. For $A=3$ the sum is $3^n-2^n$. Finally $1+h/r=2^n$, so $A^n=(1+h/r)^{\log_2A}$. If $\gamma$ is given, choose an odd $A\ge3$ with $\log_2A>\gamma$. ∎

## 7. The prime 2: proof of Theorem 4

**Lemma 6.** For nonzero $x\in H[1/2]$ we have $x\in H$ if and only if $N(x)\in\mathbb Z$.

*Proof.* If $x\in H$, then $N(x)\in\mathbb Z$ by Lemma 1. For the converse we first show: if $y\in H$ has even norm, then $y(1+i)^{-1}=y(1-i)/2\in H$. By Lemma 1 the coordinates of $y=a+bi+cj+dk$ are integers, and an even number of them is odd. We compute

$$
\frac{y(1-i)}2=\frac{(a+b)+(b-a)i+(c-d)j+(c+d)k}2 .
$$

If $a\equiv b$ and $c\equiv d\pmod2$, all coordinates are integers. Otherwise $a\not\equiv b$ and $c\not\equiv d\pmod2$, because $a+b+c+d$ is even, and all coordinates are halves of odd integers.

Now let $N(x)\in\mathbb Z$ and $x=2^{-s}y$ with $y\in H$ and $s\ge0$. If $s\ge1$, then $N(y)=4^sN(x)$ is divisible by 4. Apply the first step twice. Since $N(1+i)=2$ and $(1+i)^2=2i$, we get $y=y'\cdot2i$ with $y'\in H$. So $x=2^{-(s-1)}y'i$, and $s$ can be lowered until it is 0. ∎

*Proof of Theorem 4.* Let $x\in H$. Then $xq_i\in H[1/2]$, and $N(xq_i)=N(x)2^{e_i}$ is an integer if and only if $h(x)+e_i\ge0$. By Lemma 6 this is the condition under which rule $i$ can be applied. After rule $i$ has fired, $h$ has grown by $e_i$. If some $e_i\ge0$, this rule can be applied to every state, so the machine never halts. If all $e_i$ are negative, every step lowers $h$ by at least $\min_i\lvert e_i\rvert$. Since $h$ never becomes negative, there are at most $h(x)/\min_i\lvert e_i\rvert$ steps. For the program with the single rule $(1+i)^{-1}$ of norm $1/2$ the machine makes exactly $h(x)$ steps. ∎

The theorem depends on the choice of the order. The quaternion $(1+i+j+k)/2$ has norm 1 but no integer coordinates. If a product is accepted only when its coordinates are integers, the program with this single rule halts at $x=1$, although its exponent is 0.

## 8. The tree and the counter: proof of Theorem 5

Let $p$ be odd and write $\mathbb D_p=\mathbb D\otimes\mathbb Q_p$ and $H_p=H\otimes\mathbb Z_p\subset\mathbb D_p$.

**The isomorphism $\varphi$.** There are $\alpha,\beta\in\mathbb Z_p$ with $\alpha^2+\beta^2=-1$. Indeed, modulo $p$ the numbers $\alpha^2$ and the numbers $-1-\beta^2$ take $(p+1)/2$ values each, so there is a common value. One of $\alpha,\beta$ is not divisible by $p$. Keep the other one fixed and lift this one by Hensel's lemma. Define $\varphi$ by

$$
\varphi(1)=E=\begin{pmatrix}1&0\\ 0&1\end{pmatrix},\quad
\varphi(i)=\begin{pmatrix}0&1\\ -1&0\end{pmatrix},\quad
\varphi(j)=\begin{pmatrix}\alpha&\beta\\ \beta&-\alpha\end{pmatrix},\quad
\varphi(k)=\varphi(i)\varphi(j)=\begin{pmatrix}\beta&-\alpha\\ -\alpha&-\beta\end{pmatrix}.
$$

Then $\varphi(i)^2=\varphi(j)^2=-E$ and $\varphi(i)\varphi(j)=-\varphi(j)\varphi(i)$, so $\varphi$ is a homomorphism of algebras. Since 2 is invertible in $\mathbb Z_p$, the elements $1,i,j,k$ form a basis of $H_p$ over $\mathbb Z_p$. The determinant of the four matrices, written as vectors of length 4, is $\pm4(\alpha^2+\beta^2)=\mp4$, which is invertible in $\mathbb Z_p$. So $\varphi$ is an isomorphism and maps $H_p$ onto $M_2(\mathbb Z_p)$.

**Determinant and norm.** For every isomorphism $\varphi$ as in section 2 we have $\det\varphi(x)=N(x)$. For $x\in\mathbb Q_p$ both sides are $x^2$. For $x\notin\mathbb Q_p$ the minimal polynomial of $x$ over $\mathbb Q_p$ is $T^2-\mathrm{Tr}(x)T+N(x)$, because $x$ is a zero of it and not a zero of a polynomial of degree 1. The matrix $\varphi(x)$ has the same minimal polynomial. The characteristic polynomial is a monic multiple of it of degree 2, so the two are equal, and the constant term is $\det\varphi(x)$.

**Lemma 7.** For $x\in H[1/p]$ we have $x\in H$ if and only if $\varphi(x)\in M_2(\mathbb Z_p)$.

*Proof.* The coordinates of $x$ in the basis $\omega,i,j,k$ of $H$ lie in $\mathbb Z[1/p]$. They are integers if and only if they lie in $\mathbb Z_p$, since $\mathbb Z[1/p]\cap\mathbb Z_p=\mathbb Z$. So $x\in H$ is equivalent to $x\in H_p$, and this is equivalent to $\varphi(x)\in M_2(\mathbb Z_p)$. ∎

**Paths in a tree.** Let $v,a$ be vertices, $l=(v\mid a)$, and let $m$ be the vertex at which the common part of the paths from $o$ to $v$ and from $o$ to $a$ ends. After $m$ the two paths continue along different edges, or at least one of them ends at $m$. So the path from $a$ to $m$ followed by the path from $m$ to $v$ does not turn back, and it is the path from $a$ to $v$. Hence

$$
d(a,v)=d(o,a)+d(o,v)-2(v\mid a), \tag{2}
$$

and the path from $a$ to $v$ consists of $d(o,a)-l$ edges from $a$ to $m$ and the path from $o$ to $v$ without its first $l$ edges.

*Proof of Theorem 5.* 1. By Lemma 7, $p^{-c}x\in H$ if and only if all entries of $p^{-c}\varphi(x)$ are in $\mathbb Z_p$, that is, if and only if all entries of $\varphi(x)$ have valuation at least $c$.

2. By the theorem on elementary divisors $\varphi(x)=U\,\mathrm{diag}(p^a,p^b)\,V$ with $U,V\in GL_2(\mathbb Z_p)$ and $a\le b$. The least valuation of an entry is $a$, so $a=c(x)$ by part 1. The valuation of the determinant is $a+b=v_p(N(x))$. The rows $f_1,f_2$ of $V$ form a basis of $\mathbb Z_p^2$, and $\mathbb Z_p^2\varphi(x)=\mathbb Z_pp^af_1\oplus\mathbb Z_pp^bf_2$. By (S2) the distance from $o$ to $v(x)$ is $b-a=v_p(N(x))-2c(x)$.

3. $\mathbb Z_p^2\varphi(xq)=(\mathbb Z_p^2\varphi(x))\varphi(q)$, and $g_q(o)=[\mathbb Z_p^2\varphi(q)]$.

4. Put $v=v(x)$ and $a=g_q^{-1}o$. Since $g_q$ preserves distances, $d(o,v(xq))=d(o,g_qv)=d(a,v)$ and $d(o,a)=d(g_qo,o)=d(o,v(q))$. Now apply part 2 to $xq$, $x$ and $q$, and use (2):

$$
\begin{aligned}
2c(xq)&=v_p(N(x))+v_p(N(q))-d(o,a)-d(o,v)+2(v\mid a)\\
&=2c(x)+2c(q)+2(v\mid a).
\end{aligned}
$$

5. In the same way $d(o,a_i)=d(o,v(q_i))=e_i-2c(q_i)=r_i$. Rule $i$ can be applied if and only if $c(xq_i)\ge0$, and part 4 gives the condition. The new vertex and the new content are given by parts 3 and 4. So $(v,c)$ determines which rule fires and the next pair $(v,c)$.

6. Since $0\le(v\mid a_i)\le r_i\le R$, the number $(v\mid a_i)$ depends only on the first $R$ edges of the path from $o$ to $v$. The threshold $-c(q_i)-(v\mid a_i)$ is at most $-c(q_i)\le M$. So the condition $c\ge-c(q_i)-(v\mid a_i)$ is equivalent to the same condition for $\min(c,M)$. If $c\ge-c(q_1)$, the condition holds for $i=1$.

7. The automorphism $g=g_{q_i}$ maps the path from $a_i$ to $v$ to the path from $o$ to $gv$. The statement about paths after (2) gives the two parts. ∎

## 9. Pushdown automata: proofs of Proposition 6 and Corollary 7

*Proof of Proposition 6.* Let the stack contain $w_1\cdots w_n$, with $w_n$ on top. One step lowers the height of the stack by at most 1. For $0\le m\le n$ let $t_m$ be the first time at which the height is $m$, if there is one, so that $t_n=0$. Before $t_m$ the height was larger than $m$, so the letters $w_1,\dots,w_m$ have not been touched, and at time $t_m$ the stack is $w_1\cdots w_m$. From then on, until the height is $m-1$ for the first time, the automaton makes the same moves as in the run from a one-letter stack $w_m$ in the state it has at time $t_m$. If that run is infinite, the automaton does not halt. Otherwise it has at most $D^\ast$ steps, and after them the automaton halts or $t_{m-1}$ is reached. So a halting run is made of at most $n$ pieces of length at most $D^\ast$. ∎

*Proof of Corollary 7.* By Proposition 6 the number of steps from $C_X$ is at most $\kappa(1+X)D^\ast$. By Theorem 1, $\eta T_Q(\pi^X)=\eta X(X+3)/2$, which is larger for all large $X$. ∎

## 10. Literature and what is new

- FRACTRAN and its universality: J. H. Conway, *FRACTRAN: a simple universal programming language for arithmetic*, in Open Problems in Communication and Computation, Springer, 1987, 4–26, [doi:10.1007/978-1-4612-4808-8_2](https://doi.org/10.1007/978-1-4612-4808-8_2). It is used here only for comparison.
- Undecidable iterations of maps that are linear on residue classes: J. H. Conway, *Unpredictable iterations*, Proceedings of the 1972 Number Theory Conference, University of Colorado, Boulder, 49–52, and S. A. Kurtz and J. Simon, *The undecidability of the generalized Collatz problem*, Theory and Applications of Models of Computation, Lecture Notes in Computer Science 4484, Springer, 2007, 542–553, [doi:10.1007/978-3-540-72504-6_49](https://doi.org/10.1007/978-3-540-72504-6_49). The slope of these maps depends on the residue class.
- Maps with one slope and one forbidden residue class: M. Carelli, *Loop termination and generalized Collatz sequences*, 2026, [arXiv:2605.15094](https://arxiv.org/abs/2605.15094). The paper relates them to the termination of loops with one integer variable and formulates a conjecture that unbounded orbits meet the forbidden class. Its Example 19 is the map $\lfloor4X/3\rfloor$ used in section 4.
- The Hurwitz order: A. Hurwitz, *Vorlesungen über die Zahlentheorie der Quaternionen*, Springer, 1919, [doi:10.1007/978-3-642-47536-8](https://doi.org/10.1007/978-3-642-47536-8). The first part of Lemma 1 is contained there. Lemma 6 is the elementary form of the fact that $H\otimes\mathbb Z_2$ consists of all elements of $\mathbb D\otimes\mathbb Q_2$ with norm in $\mathbb Z_2$. The theorems of Fermat and Lagrange on sums of two and four squares are classical.
- The tree of $PGL_2(\mathbb Q_p)$: J.-P. Serre, *Trees*, Springer, 1980, Chapter II, §1.1, [doi:10.1007/978-3-642-61856-7](https://doi.org/10.1007/978-3-642-61856-7). Facts (S1) to (S3) are quoted from it and not proved here. Only Theorem 5 and the remarks on the tree in section 4 depend on them. The relation between integral quaternions of norm $p^n$ and paths in this tree is used in A. Lubotzky, R. Phillips and P. Sarnak, *Ramanujan graphs*, Combinatorica 8 (1988), 261–277, [doi:10.1007/BF02126799](https://doi.org/10.1007/BF02126799).
- Deterministic pushdown automata: S. Ginsburg and S. Greibach, *Deterministic context free languages*, Information and Control 9 (1966), 620–648, [doi:10.1016/S0019-9958(66)80019-0](https://doi.org/10.1016/S0019-9958%2866%2980019-0). The argument for Proposition 6, which cuts a run at the first times at which the stack reaches a new minimal height, is standard.
- Undecidable problems for products of quaternion matrices in any order: P. Bell and I. Potapov, *Reachability problems in quaternion matrix and rotation semigroups*, Information and Computation 206 (2008), 1353–1361, [doi:10.1016/j.ic.2008.06.004](https://doi.org/10.1016/j.ic.2008.06.004). There the factors can be chosen freely. Here the state and the list determine the next factor.

The ingredients are known. The content added here is specific to the machine with a priority list: the programs of Theorems 1 and 2 with their exact step counts, the simulations in Theorem 3, the complete answer for $p=2$, and the formula for the content in Theorem 5 with its consequences for the rules. A short literature search found no treatment of FRACTRAN over the quaternions. The search was limited, and no claim of priority is made. The theorems are written proofs and have not been checked by a proof assistant.

## 11. Finite checks

The program [single-prime-quaternion-fractran.py](single-prime-quaternion-fractran.py) uses only the Python standard library and exact integer arithmetic, and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/single-prime-quaternion-fractran.py
```

It prints one line per check and ends with `60 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 3 seconds of processor time. The labels at the start of the lines name the lemmas (L), theorems (T) and the proposition (P). Every run of the quaternion machine is a literal simulation: the rules are tried in order, and a product is accepted if twice its coordinates are integers of equal parity.

| Statement | Range checked |
| --- | --- |
| Lemma 1 | the products of basis elements, the 24 units, half-integral elements with small coordinates |
| Lemma 2 | the construction for all 45 odd primes below 200; the formula for $bi\bar b$ as an identity of polynomials |
| Lemmas 3, 4 | seven choices of $(\pi,\nu)$ with six different $\pi$ at $p=3,5,7,11,13$, with $r=1$ and $r=2$; exponents from $-5$ to $5$, all units and sampled $y$ |
| Theorem 1 | all 24 units with $u+w\le12$ at $p=5$ for both $\nu$ and at $p=3$, with $u+w\le6$ in four more cases; $u+w\le4$ for all odd primes below 200; sampled $y$; integer coordinates; $\pi^X$ for $X\le60$ at $p=5$; an example with $p\mid a_0$ that does not halt |
| Theorem 2 | $A=3,5,7,9$ at $p=3,5,7$ with $n\le6,4,3,2$ |
| Theorem 3 | 150 sampled FRACTRAN programs in two primes; 120 sampled maps $g$ with $X<16$; the program for $\lfloor4X/3\rfloor$ for $X\le30$ and the map itself for $X\le100000$ |
| Lemma 6, Theorem 4 | the 16 classes modulo $2H$; all $z/D$ with $\lvert z_t\rvert\le5$ and $D=1,2,4,8$; 300 sampled programs with $h\le12$ |
| Theorem 5 | the identity for the determinant; 2000 sampled pairs $(x,q)$ at $p=3,5,7,13$ with up to 6 common edges; 100 sampled programs at $p=3,5$ with 15000 states for part 6 |
| Proposition 6 | all automata with words of length at most 2 and $(\lvert S\rvert,\lvert\Gamma\rvert)=(1,1),(2,1),(1,2),(3,1)$; 400 sampled automata with 3 states and 2 letters |
| book examples | the table of section 38.14.2.2 and Conway's multiplication program |

In the checks of Theorem 5 the content is computed from the definition of $H$, and the vertices are computed from matrices modulo $p^{40}$. The distance is read off the determinant as in part 2 of the theorem, so facts (S1) to (S3) are not tested. Parts 3 and 7 of the theorem have no check of their own. The checks cover the stated ranges only. The theorems are proved above for all odd primes, all exponents and all programs, and no proof uses the computation. The statement about $\lfloor4X/3\rfloor$ for $X\le100000$ rests on the computation alone.
