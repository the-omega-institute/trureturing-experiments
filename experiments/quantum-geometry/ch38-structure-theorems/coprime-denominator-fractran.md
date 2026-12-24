# FRACTRAN programs whose rule order does not matter

A FRACTRAN program is a list of fractions. At each step the first fraction that keeps the current number an integer is multiplied in, so the order of the list is part of the program. This note determines when the order plays no role. Firing one rule never disables another exactly when the denominators are pairwise coprime. Under this condition every way of choosing the rules gives the same result after the same number of steps, and the number of times each rule fires is the least solution of a system of inequalities. A four-rule program that *Geometric Intuition for Quantum Computing* runs from $2^{17}$ is of this kind: it is a binary counter, and it stops at 22 because 17 is 10001 in base 2. Halting is decidable for these programs. For all inputs together it is one linear program, and for a single input it is NP-complete.

## 1. The question

[Section 38.14.1](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch38-s14-omega-fractran-observer-rational-isa.md#sec-ch38-14-1) of *Geometric Intuition for Quantum Computing* introduces Conway's language FRACTRAN and reads the order of the list as a priority: "the highest-priority resonant rule captures the current comparison tick". [Section 39.8.2.4](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch39-s38-omega-math-recompilation-and-self-referential-atlas-closure.md#sec-ch39-8-2-4) runs the ordered program

$$
\Bigl[\tfrac{11}{49},\ \tfrac{7}{25},\ \tfrac{5}{9},\ \tfrac{3}{4}\Bigr]\quad\text{from}\quad 2^{17}=131072
$$

through sixteen states, the milestones `M1` to `M16`, and stops at $22=2\cdot11$. The section calls the four rules gates and uses the program to close an atlas of the results of the book, so we call it the *atlas program*. Three questions arise.

- Does the priority matter here, and which programs do not depend on it?
- Where do the numbers 16 and 22 come from?
- If the order does not matter, can one decide from the exponents alone whether a program halts?

FRACTRAN as a whole is universal, so no procedure decides halting for all programs. The third question asks whether the independence of the order is strong enough to change this.

## 2. Definitions

$\mathbb N=\lbrace0,1,2,\dots\rbrace$. Vectors are compared coordinate by coordinate, and $\lvert u\rvert$ is the sum of the entries of $u\in\mathbb N^k$.

**Programs and runs.** A *program* is a finite list $P=(a_1/d_1,\dots,a_k/d_k)$ of fractions in lowest terms with $a_i\ge1$ and $d_i\ge2$. (A rule with denominator 1 could always fire, and no run would halt.) Rule $i$ is *enabled* at a positive integer $N$ if $d_i\mid N$. *Firing* it replaces $N$ by $Na_i/d_i$. A *run* from $N$ is a finite or infinite sequence of firings of enabled rules. It is *maximal* if it is infinite or ends at a number at which no rule is enabled. In the second case the run *halts*. The *firing vector* of a finite run is $w\in\mathbb N^k$, where $w_i$ counts the firings of rule $i$. *Conway's semantics* always fires the first enabled rule of the list. The run it produces is one particular maximal run.

**Exponents.** Let $S$ be the finite set of primes that divide some $a_i$ or $d_i$, and let $v_q(N)$ be the exponent of $q$ in $N$. Put

$$
x(N)=(v_q(N))_{q\in S},\quad \alpha_{iq}=v_q(a_i),\quad \delta_{iq}=v_q(d_i),\quad Q_i=\lbrace q\in S:\delta_{iq}>0\rbrace,
$$

and let $M$ be the matrix with rows $q\in S$, columns $i=1,\dots,k$ and entries $M_{qi}=\alpha_{iq}-\delta_{iq}$. The set $Q_i$ is not empty because $d_i\ge2$. Then:

- (E1) rule $i$ is enabled at $N$ if and only if $x(N)_q\ge\delta_{iq}$ for all $q\in Q_i$;
- (E2) a finite run with firing vector $w$ leads from the exponent vector $x$ to $x+Mw$, whatever the order of its firings, and the part of $N$ that is prime to $S$ never changes;
- (E3) $\alpha_{iq}=0$ for $q\in Q_i$, because $a_i/d_i$ is in lowest terms;
- (E4) the $d_i$ are pairwise coprime if and only if the sets $Q_i$ are pairwise disjoint.

So a run depends only on the vector $x=x(N)$, and we say that $x$ *halts* if some run from $N$ halts. Runs are *monotone*: a sequence of firings that is possible from $x$ is possible from every $x'\ge x$, because the state $x'+Mw$ after each part of it is at least $x+Mw$.

**Stabilising vectors.** Let the denominators be pairwise coprime. A vector $u\in\mathbb N^k$ is *stabilising* for $x$ if for every $i$ there is a $q\in Q_i$ with $(x+Mu)_q<\delta_{iq}$. In words: if every rule $i$ is applied $u_i$ times without asking whether it is enabled, then no rule is enabled at the end. Entries of $x+Mu$ may be negative. Define $F:\mathbb N^k\to\mathbb N^k$ by

$$
F(u)_i=\min_{q\in Q_i}\Bigl\lfloor\frac{x_q+\sum_{j\ne i}\alpha_{jq}u_j}{\delta_{iq}}\Bigr\rfloor .\tag{1}
$$

**Selections.** A *selection* is a choice $\sigma(i)\in Q_i$ of one prime of each denominator. The program $P_\sigma$ has the rules $a_i/\sigma(i)^{\delta_{i\sigma(i)}}$: every denominator is cut down to the chosen prime power. If the $d_i$ are pairwise coprime, so are the denominators of $P_\sigma$. Put

$$
L_\sigma(u)_i=\delta_{i\sigma(i)}u_i-\sum_{j\ne i}\alpha_{j\sigma(i)}u_j .\tag{2}
$$

**Size of the input.** In statements about running time a program and its input $N$ are given in one of two ways: as integers $a_i,d_i,N$ in binary, or as exponent vectors with entries in binary. The second form can be exponentially shorter. Factoring integers is not needed to pass from the first form to the second, by the following lemma.

**Lemma 1 (coprime base).** For positive integers $n_1,\dots,n_r$ one can compute in polynomial time a finite set $G$ of pairwise coprime integers greater than 1 such that every $n_j$ is a product of powers of elements of $G$. If $G$ is computed for all $a_i$, $d_i$ and $N$, then (E1) to (E4) hold for every state reachable from $N$ with $S$ replaced by $G$ and $v_q(n)$ replaced by the exponent of $q\in G$ in $n$.

## 3. Results

**Theorem 1 (rules that do not disable each other).** For a program $P$ the following are equivalent.

- (i) $d_1,\dots,d_k$ are pairwise coprime.
- (ii) For all $i\ne j$ and all $N$: if $d_i\mid N$ and $d_j\mid N$, then $d_j\mid Na_i/d_i$.

If $\gcd(d_i,d_j)>1$, then firing rule $i$ at $N=\mathrm{lcm}(d_i,d_j)$ disables rule $j$.

**Theorem 2 (least action).** Let the denominators of $P$ be pairwise coprime, and let $x$ be an exponent vector. A vector $u\in\mathbb N^k$ is stabilising if and only if $u\ge F(u)$, and the following are equivalent.

- (1) Some run from $x$ halts.
- (2) There is a stabilising vector.
- (3) Every maximal run from $x$ halts.

If they hold, there is a least stabilising vector $c$. It satisfies $c=F(c)$. Every maximal run fires rule $i$ exactly $c_i$ times, has $\lvert c\rvert$ steps and ends at $N\prod_i(a_i/d_i)^{c_i}$. The sequence $u^{(0)}=0$, $u^{(t+1)}=F(u^{(t)})$ is nondecreasing and becomes constant with value $c$. If (1) to (3) fail, this sequence never becomes constant.

**Corollary 1 (the order of the list).** If the denominators are pairwise coprime, then for every input either all $k!$ orders of the list halt under Conway's semantics, with the same final number, the same number of steps and the same use of every rule, or none of them halts.

Coprimality is sufficient for this conclusion and not necessary. In $[3/2,\,2/3,\,3/4]$ the denominators 2 and 4 share a prime. But the only state without an enabled rule has $v_2=v_3=0$, and no rule leads there: the first two rules keep $v_2+v_3$, and the third needs $v_2\ge2$ and lowers the sum by 1. So from an $N$ with $v_2+v_3\ge1$ no run halts, from every other $N$ the only run is empty, and the conclusion holds. What coprimality characterises is the property in Theorem 1.

**Theorem 3 (carry chain).** Let $p_0,\dots,p_k$ be distinct primes, $k\ge1$, $b\ge2$, and let $P$ consist of the fractions $p_{i+1}/p_i^{\,b}$ for $0\le i<k$ in any order. Let $n\ge0$ and let $\epsilon_i=\lfloor n/b^i\rfloor\bmod b$ be the digits of $n$ in base $b$. Every maximal run from $p_0^n$ fires the rule $p_{i+1}/p_i^{\,b}$ exactly $\lfloor n/b^{i+1}\rfloor$ times, halts after

$$
T(n)=\sum_{i=1}^k\Bigl\lfloor\frac n{b^i}\Bigr\rfloor
$$

steps and ends at $p_0^{\epsilon_0}p_1^{\epsilon_1}\cdots p_{k-1}^{\epsilon_{k-1}}\,p_k^{\lfloor n/b^k\rfloor}$. If $s_b$ denotes the sum of the digits in base $b$, then

$$
(b-1)\,T(n)=n-\Bigl\lfloor\frac n{b^k}\Bigr\rfloor-s_b(n\bmod b^k),
$$

and $T(n)=(n-s_b(n))/(b-1)$ holds if and only if $n<b^{k+1}$.

**Theorem 4 (halting on every input).** For every program $P$, coprime or not, the following are equivalent.

- (i) Every maximal run from every $N$ halts.
- (ii) There is no $w\in\mathbb Q^k$ with $w\ge0$, $w\ne0$ and $Mw\ge0$.
- (iii) There is a $y\in\mathbb N^S$ with $\sum_qy_qM_{qi}\le-1$ for every rule $i$.

If (iii) holds, every run from $N$ has at most $\sum_qy_qv_q(N)$ steps. Condition (ii) can be decided in polynomial time by one linear program, for both forms of the input.

- (iv) If the denominators are pairwise coprime, then (i) is also equivalent to: Conway's run halts from every $N$, for one order of the list or, equivalently, for every order.
- (v) If $d_i=q_i^{e_i}$ with pairwise distinct primes $q_1,\dots,q_k$, then (i) is also equivalent to $\rho(B)<1$, where $\rho$ is the spectral radius and $B$ is the nonnegative $k\times k$ matrix with entries $B_{ij}=v_{q_i}(a_j)/e_i$.

In (iv) coprimality is needed: $[1/2,\,3/2,\,2/3]$ halts from every $N$ in Conway's order, but $2\to3\to2\to\cdots$ is an infinite run. In (v) the primes must be distinct: for $[3/4,\,15/4,\,2/3]$ the matrix $B$ has spectral radius 1, and yet every run from every $N$ halts within $2v_2(N)+3v_3(N)$ steps.

**Theorem 5 (halting on a given input).** Let the denominators be pairwise coprime and let $x$ be an exponent vector.

1. $P$ halts from $x$ if and only if $P_\sigma$ halts from $x$ for some selection $\sigma$. In terms of (2): if and only if there are a selection $\sigma$ and a $u\in\mathbb N^k$ with $L_\sigma(u)_i\ge x_{\sigma(i)}-\delta_{i\sigma(i)}+1$ for all $i$.
2. Let $h$ be the largest of the numbers $x_q+1$, $\alpha_{iq}$, $\delta_{iq}$. If $x$ halts, every entry of the firing vector $c$ is at most $2k(kh)^{2k+1}$, so every run has at most $2k^2(kh)^{2k+1}$ steps.
3. Whether $x$ halts is decidable. The problem is in NP: a certificate is any $u$ with $u\ge F(u)$. For a fixed number $k$ of rules it is solvable in polynomial time. These statements hold for both forms of the input.
4. If $x$ halts and $x'\le x$, then $x'$ halts, and its firing vector is at most that of $x$. In particular every divisor of a halting $N$ halts.
5. The set of exponent vectors that do not halt consists of all vectors above finitely many minimal ones, and these minimal vectors can be computed from $P$.

**Theorem 6 (hardness).** Deciding whether a program with pairwise coprime denominators halts from a given input is NP-complete, for both forms of the input. It is NP-hard already for programs in which every numerator and denominator is a prime power, every prime divides exactly one denominator and exactly one numerator, and every rule keeps the sum of all exponents.

Hence, unless P = NP, no polynomial algorithm covers all numbers of rules in Theorem 5(3). Theorem 6 is a translation of known results on Petri nets and chip-firing, which section 11 lists. The proof given here is short because Theorem 2 replaces the analysis of runs.

| Question | pairwise coprime denominators | all programs |
| --- | --- | --- |
| halting from a given $N$, Conway's order | decidable, NP-complete | undecidable (Conway) |
| halting from every $N$, Conway's order | polynomial time | $\Pi^0_2$-complete (Endrullis, Grabmayer, Hendriks) |
| all maximal runs halt, every $N$ | polynomial time | polynomial time (Theorem 4) |

By Theorem 5(3), a FRACTRAN program with an undecidable halting problem must contain two denominators with a common prime.

## 4. The program of the book and other examples

**The atlas program.** The denominators 49, 25, 9, 4 are pairwise coprime, and the program is the carry chain with $b=2$, $k=4$ and $(p_0,\dots,p_4)=(2,3,5,7,11)$. The exponents of 2, 3, 5, 7, 11 are the places of a binary counter, and each rule is a carry: two units at one place become one unit at the next. The start $2^{17}$ puts 17 units at the lowest place. Since $17=10001_2<2^5$, Theorem 3 gives:

- the rules $3/4$, $5/9$, $7/25$, $11/49$ fire $8,4,2,1$ times, so there are 15 steps and 16 states;
- $15=17-s_2(17)$;
- the final exponents are the binary digits of 17, lowest first: $(1,0,0,0,1)$, that is $2\cdot11=22$.

By Corollary 1 the priority of the four gates has no influence on the final number, on the number of steps and on the use of each gate. All 24 orders stop at 22 after 15 steps. The intermediate states do depend on the order, and the 24 orders give 4 different sequences. The reversed order, for instance, begins with eight steps of $3/4$ and reaches $2\cdot3^8=13122$, a number that the printed order never takes.

Six of the sixteen values are the same in every run. At $2^{17}$ and at $2^{15}\cdot3$ only $3/4$ is enabled, so `M1`, `M2`, `M3` are $131072,\ 98304,\ 73728$. The second firing of $7/25$ needs all four firings of $5/9$, these need all eight firings of $3/4$, and $11/49$ needs both firings of $7/25$. So the last two steps are always $7/25$ and $11/49$, and `M14`, `M15`, `M16` are $350,\ 98,\ 22$. Each of the values at `M4` to `M13` changes with the order and belongs to the printed one. The number of milestones and the number of firings of each gate do not depend on the order.

From $2^n$ with $n\le31$ the program stops at the product of the primes whose binary digit in $n$ is 1. For $n\ge32$ the last register holds $\lfloor n/16\rfloor\ge2$ units, because no rule carries out of the prime 11. This is where $T(n)=n-s_2(n)$ stops being true.

The rules do not commute as maps that leave a number unchanged when they are not enabled. At 12 the gate $5/9$ does nothing and $3/4$ then gives 9, whereas $3/4$ first gives 9 and $5/9$ then gives 5. Commuting requires in addition that no numerator meets the denominator of another rule. That stronger condition is studied in [commuting-guarded-rules.md](commuting-guarded-rules.md).

**A program whose order matters.** Section 38.14.1 also shows Conway's multiplication program $[455/33,\ 11/13,\ 1/11,\ 3/7,\ 11/2,\ 1/3]$, which leads from $2^2\cdot3^2=36$ to $5^4=625$ in 18 steps. The denominators 33, 11 and 3 are not coprime, and here the priority does the work. Of the 720 orders only 3 end at 625. Of the others, 70 stop at 25 after 12 steps, 570 stop at 1 after 6 steps, and 77 do not stop within 2000 steps.

**Schedules can disagree.** In $[5/2,\,3/2,\,2/3]$ the denominators of the first two rules are equal. From 2 one run is $2\to5$ and halts, and another is $2\to3\to2\to\cdots$.

**Two rules in a cycle.** Let $P=[3^4/2^4,\ 2^6/3^6]$, and let $a,b$ be the exponents of 2 and 3. Both rules keep $a+b$ and the parity of $a$. A state without enabled rule has $a\le3$ and $b\le5$, so $a+b\le8$, and equality holds only for $(3,5)$, where $a$ is odd. Hence no run halts if $a+b\ge9$, or if $a+b=8$ and $a$ is even. In all other cases every run halts. For $a+b=7$ the runs are, in terms of $a$, parts of $4\to0\to6\to2$ and $5\to1\to7\to3$, and for $a+b=8$ with $a$ odd they are parts of $5\to1\to7\to3$. Smaller inputs halt by Theorem 5(4). So the minimal inputs that do not halt have $(a,b)=(0,8),(2,6),(4,4),(6,2),(8,0)$, as the algorithm of Theorem 5(5) also finds. The answer depends on a residue class and not only on the size of the input. The proof of Theorem 6 builds long cycles in which many residue conditions act together.

## 5. Proofs of Lemma 1 and Theorem 1

**Proof of Lemma 1.** Start with the list of those $n_j$ that are greater than 1. As long as two entries $m,n$ at different places of the list have $g=\gcd(m,n)>1$, replace these two entries by $m/g$, $n/g$, $g$ and drop entries equal to 1. Since $m=(m/g)g$ and $n=(n/g)g$, all former entries remain products of powers of entries. Each replacement divides the product of the list by $g\ge2$. So there are at most $\log_2(n_1\cdots n_r)$ replacements, and the list never has more than that many entries, because each entry is at least 2 and the product never grows. This number is at most the total length of the input in binary. At the end the entries are pairwise coprime, and they form $G$.

Let $A=\prod_{g\in G}g^{e_g}$ and $B=\prod_{g\in G}g^{f_g}$. If $A\mid B$, then $g^{e_g}\mid B$, and since $g$ is prime to the other elements of $G$, $g^{e_g}\mid g^{f_g}$, so $e_g\le f_g$. Hence $A\mid B$ if and only if $e_g\le f_g$ for all $g$. In particular the exponents are determined by the number, and $\gcd(A,B)=1$ if and only if no $g$ has $e_g>0$ and $f_g>0$. All states reachable from $N$ are products of powers of elements of $G$, because firing rule $i$ adds the exponents of $a_i$ and subtracts those of $d_i$. This gives (E1) to (E4) with $G$ in place of $S$. ∎

The proofs of Theorems 2 and 5 use only (E1) to (E4), so these theorems hold with $G$ in place of $S$. The exponents over $G$ are at most the binary lengths of the numbers.

**Proof of Theorem 1.** (i) implies (ii). Let $N=d_im$. Since $d_j$ divides $d_im$ and is coprime to $d_i$, it divides $m$, and so it divides $ma_i=Na_i/d_i$.

(ii) implies (i). Suppose $g=\gcd(d_i,d_j)>1$ and put $N=\mathrm{lcm}(d_i,d_j)=d_id_j/g$. Both rules are enabled at $N$, and $Na_i/d_i=(d_j/g)a_i$. If $d_j=g\,(d_j/g)$ divided this number, then $g$ would divide $a_i$. But $g$ also divides $d_i$, and $\gcd(a_i,d_i)=1$. So rule $j$ is not enabled after rule $i$ has fired, and (ii) fails. ∎

Lowest terms are needed for the second implication. The rule $4/2$, not reduced, never disables $1/2$.

## 6. Proof of Theorem 2

Fix $x$ and write $z(u)=x+Mu$. By (E4) and (E3), $\delta_{jq}=0$ for $j\ne i$ and $\alpha_{iq}=0$ whenever $q\in Q_i$. So

$$
z(u)_q=x_q+\sum_{j\ne i}\alpha_{jq}u_j-\delta_{iq}u_i\qquad(q\in Q_i).\tag{3}
$$

Hence for $q\in Q_i$ the number $z(u)_q$ does not decrease when some $u_j$ with $j\ne i$ grows, and $F$ is monotone: $u\le u'$ implies $F(u)\le F(u')$.

**(a) $u$ is stabilising if and only if $u\ge F(u)$.** Let $q\in Q_i$ and $r_q=(x_q+\sum_{j\ne i}\alpha_{jq}u_j)/\delta_{iq}$. By (3), $z(u)_q<\delta_{iq}$ means $r_q<u_i+1$, and for the integer $u_i$ this means $\lfloor r_q\rfloor\le u_i$. So some $q\in Q_i$ has $z(u)_q<\delta_{iq}$ if and only if $u_i\ge\min_q\lfloor r_q\rfloor=F(u)_i$.

**(b) If $w$ is the firing vector of a finite run from $x$, then $w\le F(w)$.** Let $w_i>0$, and let $w'$ be the firing vector just before the last firing of rule $i$. Then $w'_i=w_i-1$ and $w'\le w$. Rule $i$ was enabled, so by (3) for every $q\in Q_i$

$$
\delta_{iq}\le x_q+\sum_{j\ne i}\alpha_{jq}w'_j-\delta_{iq}(w_i-1)\le x_q+\sum_{j\ne i}\alpha_{jq}w_j-\delta_{iq}(w_i-1).
$$

So $\delta_{iq}w_i\le x_q+\sum_{j\ne i}\alpha_{jq}w_j$ for every $q\in Q_i$, which is $w_i\le F(w)_i$.

**(c) If $u$ is stabilising, every finite run from $x$ has a firing vector $\le u$.** Suppose not, and consider the first step after which the firing vector is not $\le u$. Let it fire rule $i$, and let $w$ be the firing vector before this step. Then $w\le u$ and $w_i=u_i$. Since rule $i$ is enabled, (3) gives for every $q\in Q_i$

$$
\delta_{iq}\le z(w)_q=x_q+\sum_{j\ne i}\alpha_{jq}w_j-\delta_{iq}u_i\le z(u)_q .
$$

This contradicts the definition of stabilising at $i$.

**The equivalence.** (1) implies (2): if a run halts with firing vector $c$, no rule is enabled at $z(c)$, so $c$ is stabilising. (2) implies (3): by (c) every finite run has at most $\lvert u\rvert$ steps, so no run is infinite. (3) implies (1), because a maximal run exists.

**The least vector.** Let $c$ be the firing vector of any halting run. It is stabilising, and by (c) it is $\le$ every stabilising vector. So it is the least stabilising vector and does not depend on the run. This gives the number of firings and of steps, and by (E2) the final number. By (a), $c\ge F(c)$, and by (b), $c\le F(c)$.

**The iteration.** From $u^{(0)}=0\le u^{(1)}$ and the monotonicity of $F$ it follows by induction that $u^{(t)}\le u^{(t+1)}$. If $c$ exists, then also $u^{(t)}\le c$ by induction, since $F(u^{(t)})\le F(c)=c$. So the sequence becomes constant with a value $u^\ast=F(u^\ast)\le c$. By (a), $u^\ast$ is stabilising, and so $u^\ast=c$. Conversely, if the sequence becomes constant, its value is stabilising by (a), and (2) holds. ∎

**Proof of Corollary 1.** Conway's run for any order of the list is a maximal run. ∎

## 7. Proof of Theorem 3

The fractions are in lowest terms and the denominators $p_i^{\,b}$ are pairwise coprime. Number the rules by $i=0,\dots,k-1$, so that $Q_i=\lbrace p_i\rbrace$. The start has exponent $n$ at $p_0$ and 0 at the other primes. Formula (1) reads

$$
F(u)_0=\lfloor n/b\rfloor,\qquad F(u)_i=\lfloor u_{i-1}/b\rfloor\quad(1\le i<k).
$$

After $t+1$ iterations the first $t+1$ entries no longer change, so the sequence $u^{(t)}$ becomes constant, and its value is $c_0=\lfloor n/b\rfloor$, $c_i=\lfloor c_{i-1}/b\rfloor=\lfloor n/b^{i+1}\rfloor$. By Theorem 2 this is the firing vector of every maximal run, and the number of steps is $T(n)$. With $c_{-1}=n$ the final exponent of $p_i$ for $i<k$ is $c_{i-1}-bc_i=\lfloor n/b^i\rfloor-b\lfloor n/b^{i+1}\rfloor=\epsilon_i$, and the final exponent of $p_k$ is $c_{k-1}=\lfloor n/b^k\rfloor$.

Every firing changes the sum of all exponents by $1-b$. So $n-(b-1)T(n)=\lfloor n/b^k\rfloor+\sum_{i<k}\epsilon_i$, and $\sum_{i<k}\epsilon_i=s_b(n\bmod b^k)$. This is the formula for $T(n)$. Put $m=\lfloor n/b^k\rfloor$. Then $s_b(n)=s_b(n\bmod b^k)+s_b(m)$, and

$$
(b-1)T(n)=n-s_b(n)-(m-s_b(m)).
$$

For $m=\sum_j\mu_jb^j$ with digits $\mu_j$ we have $m-s_b(m)=\sum_j\mu_j(b^j-1)\ge0$, with equality if and only if $\mu_j=0$ for all $j\ge1$, that is, $m<b$. This is $n<b^{k+1}$. ∎

## 8. Proof of Theorem 4

**(i) implies (ii).** Suppose $w\ge0$, $w\ne0$ and $Mw\ge0$ for a rational $w$. Multiply by a common denominator, so that $w\in\mathbb N^k$. Start from $x_q=\sum_iw_i\delta_{iq}$, and fire rule 1 $w_1$ times, then rule 2 $w_2$ times, and so on. Just before a firing of rule $i$, the earlier firings of this block have taken at most $\sum_jw_j\delta_{jq}-\delta_{iq}$ from coordinate $q$. So at least $\delta_{iq}$ is left, and the firing is possible. After the block the state is $x+Mw\ge x$. By monotonicity the block can be repeated forever, and (i) fails.

**(ii) implies (iii).** By (ii) the system $w\ge0$, $Mw\ge0$, $\sum_iw_i\ge1$ has no rational solution. Farkas' lemma over $\mathbb Q$ gives rational vectors $\lambda,y\ge0$ and a rational $\mu\ge0$ with $\lambda_i+\sum_qy_qM_{qi}+\mu=0$ for all $i$ and $\mu>0$. So $\sum_qy_qM_{qi}\le-\mu$. Multiplying $y$ by a suitable positive integer makes it integral with all these sums $\le-1$.

**(iii) implies (i).** The number $\sum_qy_qv_q(N)$ is a nonnegative integer and drops by at least 1 at every step. This also gives the bound on the length.

**The linear program.** (ii) holds if and only if the maximum of $\sum_iw_i$ subject to $Mw\ge0$ and $0\le w\le1$ is 0, and linear programs with rational data are solved in polynomial time. If the $a_i,d_i$ are given as integers, compute a coprime base $G$ of them by Lemma 1, and let $M_G$ be the matrix of exponents over $G$. A prime $p\in S$ divides exactly one $g\in G$, and row $p$ of $M$ is $v_p(g)$ times row $g$ of $M_G$. Every $g$ is divisible by some $p\in S$. So $Mw\ge0$ if and only if $M_Gw\ge0$, and the linear program can be run with $M_G$.

**(iv)** If one order of the list halts under Conway's semantics from every $N$, then by Theorem 2 every maximal run from every $N$ halts, which is (i). The converse is clear.

**(v)** The rows of $M$ for primes other than $q_1,\dots,q_k$ are nonnegative. Since the $q_i$ are distinct, $q_i$ divides no denominator except $d_i$, and row $q_i$ of $Mw$ is

$$
\sum_jv_{q_i}(a_j)\,w_j-e_iw_i=e_i\bigl((Bw)_i-w_i\bigr).
$$

So (ii) fails if and only if there is a rational $w\ge0$, $w\ne0$, with $Bw\ge w$. This is equivalent to $\rho(B)\ge1$:

- Let $\rho(B)\ge1$. By the theorem of Perron and Frobenius there is a real $w\ge0$, $w\ne0$, with $Bw=\rho(B)w\ge w$. After scaling, $\sum_iw_i\ge1$. The system $w\ge0$, $Bw\ge w$, $\sum_iw_i\ge1$ has rational coefficients and a real solution, so it has a rational solution.
- Let $Bw\ge w$ with $w\ge0$, $w\ne0$. Since $B\ge0$, induction gives $B^nw\ge w$ for all $n$. For the operator norm that belongs to $\lVert w\rVert_1=\sum_i\lvert w_i\rvert$ we get $\lVert B^n\rVert\ge\lVert B^nw\rVert_1/\lVert w\rVert_1\ge1$, and $\rho(B)=\lim\lVert B^n\rVert^{1/n}\ge1$. ∎

**The two counterexamples.** In $[1/2,\,3/2,\,2/3]$ Conway's order removes all factors 2 with the first rule. If then a factor 3 is left, the third rule turns it into a 2, which is removed next. So the order halts from every $N$. The vector $w=(0,1,1)$ has $Mw=0$, so (ii) fails.

For $[3/4,\,15/4,\,2/3]$ the vector $y=(2,3,0)$ on the primes $(2,3,5)$ gives $-4+3=-1$, $-4+3=-1$ and $2-3=-1$, so (iii) holds with the stated bound. With $q=(2,2,3)$ and $e=(2,2,1)$ the matrix of (v) would be

$$
B=\begin{pmatrix}0&0&\frac12\\0&0&\frac12\\1&1&0\end{pmatrix},\qquad\det(\lambda-B)=\lambda^3-\lambda,
$$

with spectral radius 1. The proof of (v) breaks down because two rules consume the prime 2. Then $Mw\ge0$ asks that the production of 2 covers the sum $2w_1+2w_2$, while $Bw\ge w$ asks only for the larger of the two terms.

## 9. Proof of Theorem 5

**Part 1.** The vector $u$ is stabilising for $x$ if and only if for every $i$ some $q=\sigma(i)\in Q_i$ satisfies $(x+Mu)_q\le\delta_{iq}-1$. By (3) this is $L_\sigma(u)_i\ge x_{\sigma(i)}-\delta_{i\sigma(i)}+1$. For the program $P_\sigma$ the set $Q_i$ is $\lbrace\sigma(i)\rbrace$, and (3) at $q=\sigma(i)$ has the same coefficients as for $P$. So $u$ is stabilising for $P$ and $x$ if and only if it is stabilising for $P_\sigma$ and $x$ for some $\sigma$. Now apply Theorem 2 to $P$ and to $P_\sigma$.

**Part 2.** Let $x$ halt with firing vector $c$. By Theorem 2 and part 1 there is a $\sigma$ such that $u=c$ solves the inequalities. With slack variables $s\in\mathbb N^k$ they become $L_\sigma(u)-s=b$, where $b_i=x_{\sigma(i)}-\delta_{i\sigma(i)}+1$. This is a system of $k$ equations for $2k$ unknowns in $\mathbb N$. Its coefficients $\delta$, $-\alpha$, $-1$, $0$ and its right side have absolute value at most $h$: indeed $1-h\le1-\delta_{i\sigma(i)}\le b_i\le x_{\sigma(i)}<h$. A theorem of Papadimitriou says that a system of $m$ equations in $n$ unknowns with integer coefficients and right side of absolute value at most $h$ that has a solution in nonnegative integers has one with all entries at most $n(mh)^{2m+1}$. So there is a stabilising $u'$ with entries at most $2k(kh)^{2k+1}$, and $c\le u'$ because $c$ is the least stabilising vector.

**Part 3.** *Decidability.* Follow any maximal run from $x$ until it halts or two of its states satisfy $x_s\le x_t$ with $s<t$. By Dickson's lemma every infinite sequence of vectors in $\mathbb N^S$ contains such a pair, so one of the two happens. In the second case the part of the run between the two states can be repeated forever by monotonicity, and by Theorem 2 no run halts. The bound of part 2 gives a second procedure: simulate $2k^2(kh)^{2k+1}$ steps.

*NP.* If the input is given as integers, pass to exponents over a coprime base by Lemma 1. By Theorem 2 any $u$ with $u\ge F(u)$ proves that $x$ halts. If $x$ halts, $u=c$ is such a vector, and by part 2 its entries have $O(k\log(2kh))$ binary digits, which is polynomial in the size of the input. The inequality $u\ge F(u)$ is checked with at most $k\lvert S\rvert$ integer divisions.

*Fixed $k$.* There are at most $\lvert S\rvert^k$ selections. For each of them, part 1 asks whether a system of linear inequalities in $k$ unknowns has an integer solution. For fixed $k$ this is solved in polynomial time by Lenstra's algorithm.

**Part 4.** If $x'\le x$, then $x'+Mu\le x+Mu$, so every vector that is stabilising for $x$ is stabilising for $x'$. Theorem 2 gives the claim. If $N'$ divides $N$, then $x(N')\le x(N)$.

**Part 5.** By part 4 the set $U$ of vectors that do not halt contains with $x$ all vectors above $x$. By Dickson's lemma it has finitely many minimal elements, and $U$ consists of the vectors above them. To compute them we first decide whether a whole region halts.

For $v\in(\mathbb N\cup\lbrace\infty\rbrace)^S$ let $\downarrow v=\lbrace x\in\mathbb N^S:x\le v\rbrace$, and for $t\in\mathbb N$ let $v[t]$ be $v$ with every $\infty$ replaced by $t$. For a selection $\sigma$ let $e_i=1$ if $v_{\sigma(i)}=\infty$ and $e_i=0$ otherwise.

*Claim.* All of $\downarrow v$ halts if and only if for some selection $\sigma$ the program $P_\sigma$ halts from $v[0]$ and there is a $w\in\mathbb Q^k$, $w\ge0$, with $L_\sigma(w)\ge e$.

*Proof of the claim.* Let $b_\sigma(x)_i=x_{\sigma(i)}-\delta_{i\sigma(i)}+1$, so that $b_\sigma(v[t])=b_\sigma(v[0])+te$. By part 4 all of $\downarrow v$ halts if and only if all $v[t]$ halt. By part 1, $v[t]$ halts if and only if $L_\sigma(u)\ge b_\sigma(v[t])$ has a solution $u\in\mathbb N^k$ for some $\sigma$.

Let $\sigma$ be as in the claim. Multiply $w$ by a common denominator $D\ge1$. Then $Dw\in\mathbb N^k$ and $L_\sigma(Dw)\ge De\ge e$. If $u_0$ solves $L_\sigma(u_0)\ge b_\sigma(v[0])$, then $u_0+tDw$ solves the inequalities for $v[t]$. So all $v[t]$ halt.

Conversely, let all $v[t]$ halt. For each $t$ some $\sigma$ has a solution $u_t$. A solution for $t$ is also a solution for every smaller $t$. Since there are finitely many selections, one $\sigma$ has a solution for all $t$. For $t=0$ this says that $P_\sigma$ halts from $v[0]$. Suppose that no $w\ge0$ has $L_\sigma(w)\ge e$. By Farkas' lemma there is a rational $\lambda\ge0$ such that the linear form $\sum_i\lambda_iL_\sigma(w)_i$ has only coefficients $\le0$, and $\sum_i\lambda_ie_i>0$. Then for every $t$

$$
0\ge\sum_i\lambda_iL_\sigma(u_t)_i\ge\sum_i\lambda_ib_\sigma(v[0])_i+t\sum_i\lambda_ie_i,
$$

which is false for large $t$. This proves the claim. Its two conditions are decidable, the first by part 3 and the second by linear programming.

*The algorithm.* Keep a finite set $E$ of minimal elements of $U$, at first empty. The vectors that are above no element of $E$ form a finite union of sets $\downarrow v$. Such a list of vectors $v$ is computed by starting with $(\infty,\dots,\infty)$ and treating the elements $f\in E$ one after the other: a vector $v\ge f$ in the list is replaced by the vectors obtained from $v$ by lowering one coordinate $v_q$ with $f_q>0$ to $f_q-1$. Apply the claim to each $v$ in the list. If all these regions halt, then $U$ is the set of vectors above $E$, and $E$ is the set of its minimal elements. Otherwise some region $\downarrow v$ contains a vector that does not halt. Find one among $v[0],v[1],\dots$, and lower its coordinates one at a time as long as the result does not halt. The result is a minimal element of $U$. It lies in $\downarrow v$, so it is not above any element of $E$ and is new. Add it to $E$ and repeat. Since $U$ has finitely many minimal elements, the algorithm stops. ∎

## 10. Proof of Theorem 6

Membership in NP is Theorem 5(3). For the hardness we pass from formulas to residue classes, and from residue classes to programs.

**From formulas to residue classes.** Take a conjunction of $l\ge1$ clauses in the variables $X_1,\dots,X_n$, $n\ge1$, where each clause is a disjunction of one to three literals that belong to different variables. Deciding whether such a formula is satisfiable is NP-complete. Let $q_1=2,q_2=3,\dots$ be the primes in increasing order. Take the following residue classes:

- the class of $r$ modulo $q_j$ for $1\le j\le n$ and $2\le r<q_j$;
- for each clause $C$, with variables $X_j$, $j\in J$, the class modulo $\prod_{j\in J}q_j$ of the numbers $r$ with $r\equiv0\pmod{q_j}$ if $X_j$ occurs in $C$ without negation and $r\equiv1\pmod{q_j}$ if it occurs negated. This is one class by the Chinese remainder theorem.

An integer $z$ lies in none of the classes of the first kind if and only if $z\bmod q_j\in\lbrace0,1\rbrace$ for all $j$. Then it defines the assignment $X_j=(z\bmod q_j)$ with 1 for true, and it lies in the class of $C$ if and only if this assignment makes every literal of $C$ false. By the Chinese remainder theorem every assignment comes from some $z$. So the formula is satisfiable if and only if some integer lies in none of the classes. Since $q_n=O(n\log n)$, there are polynomially many classes, and their moduli, at most $q_n^3$, are polynomially bounded numbers.

**From residue classes to programs.** Let classes $r_i$ modulo $b_i$ be given, $0\le i<m$, $m\ge1$, $0\le r_i<b_i$. Let $W>\max_ib_i$ be prime to all $b_i$. Choose $2m$ distinct primes $p_i,p'_i$, read indices modulo $m$, and let $R$ be the *ring program* with the rules

$$
A_i=\frac{p_i'^{\,b_i}}{p_i^{\,b_i}},\qquad B_i=\frac{p_{i+1}^{\,W}}{p_i'^{\,W}}\qquad(0\le i<m).
$$

Put $\bar r_i=(-r_i)\bmod b_i$ and start at $N_0=\prod_ip_i^{\,\bar r_i}\,p_i'^{\,W-\bar r_i}$. The exponent $W-\bar r_i$ is positive because $\bar r_i<b_i<W$. The denominators are pairwise coprime.

**Proposition 2.** $R$ halts from $N_0$ if and only if some integer lies in none of the classes. In this case let $z^\ast$ be the least $z\ge0$ such that $Wz$ lies in none of them. Then every maximal run fires each $B_i$ exactly $z^\ast$ times and each $A_i$ exactly $\lfloor(\bar r_i+Wz^\ast)/b_i\rfloor$ times.

*Proof.* For $z\in\mathbb N$ let $Y_z$ be the vector with the entry $z$ at every $B_i$ and $\lfloor(\bar r_i+Wz)/b_i\rfloor$ at $A_i$, and put $\rho_i(z)=(\bar r_i+Wz)\bmod b_i$. Then $\rho_i(z)=0$ if and only if $Wz\equiv r_i\pmod{b_i}$, and $0\le\rho_i(z)<b_i<W$.

*If $Wz$ lies in none of the classes, then $Y_z$ is stabilising.* Applying $Y_z$ to $N_0$ gives the exponent

$$
\bar r_i+Wz-b_i\Bigl\lfloor\frac{\bar r_i+Wz}{b_i}\Bigr\rfloor=\rho_i(z)<b_i
$$

at $p_i$, so $A_i$ is not enabled. The exponent at $p'_i$ is $W-\bar r_i+b_i\lfloor(\bar r_i+Wz)/b_i\rfloor-Wz=W-\rho_i(z)$. This is less than $W$ because $\rho_i(z)\ne0$, so $B_i$ is not enabled.

*If some integer $x$ lies in none of the classes, then $R$ halts.* Let $L$ be the least common multiple of the $b_i$. Since $W$ is prime to $L$, there is a $z\ge0$ with $Wz\equiv x\pmod L$. Then $Wz$ lies in none of the classes, $Y_z$ is stabilising, and Theorem 2 applies.

*If $R$ halts, its firing vector is $c=Y_z$ for a $z$ such that $Wz$ lies in none of the classes.* By Theorem 2, $c=F(c)$. Let $y_i$ be the entry of $c$ at $B_i$. Formula (1) gives the entry $\lfloor(\bar r_i+Wy_{i-1})/b_i\rfloor$ at $A_i$, and so

$$
y_i=\Bigl\lfloor\frac{W-\bar r_i+b_i\lfloor(\bar r_i+Wy_{i-1})/b_i\rfloor}W\Bigr\rfloor=\Bigl\lfloor\frac{W+Wy_{i-1}-\rho_i(y_{i-1})}W\Bigr\rfloor .
$$

This is $y_{i-1}+1$ if $\rho_i(y_{i-1})=0$, and $y_{i-1}$ otherwise, because then $0<\rho_i(y_{i-1})<W$. Going once around the ring returns to the same value, so no increase occurs. Hence all $y_i$ are equal to one number $z$, and $\rho_i(z)\ne0$ for all $i$. So $c=Y_z$, and $Wz$ lies in none of the classes.

*Minimality.* In the last situation $z\ge z^\ast$ by the definition of $z^\ast$. Since $Y_{z^\ast}$ is stabilising and $c$ is the least stabilising vector, $c\le Y_{z^\ast}$, so $z\le z^\ast$. ∎

**End of the proof of Theorem 6.** Given a formula, compute the classes, let $W$ be the least prime above $\max_ib_i$, which is less than $2\max_ib_i$ because $\max_ib_i\ge2$ (every clause has a literal), and take the first $2m$ primes as $p_i,p_i'$. The exponents are at most $W$ and polynomially bounded, and the primes are too. So all numbers $a_i,d_i,N_0$ written in binary have polynomial length, and the construction takes polynomial time. By Proposition 2 the program halts from $N_0$ if and only if the formula is satisfiable. In $R$ every numerator and denominator is a prime power, each prime divides one denominator and one numerator, and every rule keeps the sum of the exponents. ∎

**Example.** For the classes 0 mod 2, 1 mod 4, 2 mod 4 and $W=5$, an integer lies in none of them if and only if it is 3 modulo 4. The multiples 0, 5, 10 of 5 are covered and 15 is not, so $z^\ast=3$. The ring program has six rules, each $B_i$ fires 3 times, the $A_i$ fire 7, 4, 4 times, and every maximal run has 24 steps. With 3 mod 4 in place of 2 mod 4 every integer is covered, and no run halts.

## 11. Literature and what is new

- FRACTRAN and its universality: J. H. Conway, *FRACTRAN: a simple universal programming language for arithmetic*, in Open Problems in Communication and Computation, Springer, 1987, 4–26, [doi:10.1007/978-1-4612-4808-8_2](https://doi.org/10.1007/978-1-4612-4808-8_2). Halting on every input under Conway's semantics is $\Pi^0_2$-complete: J. Endrullis, C. Grabmayer and D. Hendriks, *Complexity of Fractran and productivity*, CADE-22, Lecture Notes in Computer Science 5663, Springer, 2009, 371–387, Theorem 2.2, [doi:10.1007/978-3-642-02959-2_28](https://doi.org/10.1007/978-3-642-02959-2_28).
- FRACTRAN without a priority is a vector addition system or Petri net: R. M. Karp and R. E. Miller, *Parallel program schemata*, Journal of Computer and System Sciences 3 (1969), 147–195, [doi:10.1016/S0022-0000(69)80011-5](https://doi.org/10.1016/S0022-0000%2869%2980011-5). Nets in which no transition disables another are called persistent: R. M. Keller, *A fundamental theorem of asynchronous parallel computation*, Parallel Processing, Lecture Notes in Computer Science 24, Springer, 1975, 102–112, [doi:10.1007/3-540-07135-0_113](https://doi.org/10.1007/3-540-07135-0_113), and L. H. Landweber and E. L. Robertson, *Properties of conflict-free and persistent Petri nets*, Journal of the ACM 25 (1978), 352–364, [doi:10.1145/322077.322079](https://doi.org/10.1145/322077.322079). Pairwise coprime denominators mean that each place has at most one consuming transition. Such nets are the choice-free nets of E. Teruel, J. M. Colom and M. Silva, *Choice-free Petri nets: a model for deterministic concurrent systems with bulk services and arrivals*, IEEE Transactions on Systems, Man, and Cybernetics A 27 (1997), 73–83, [doi:10.1109/3468.553226](https://doi.org/10.1109/3468.553226). That they are persistent is standard. This is one half of Theorem 1.
- The independence of the order in Theorem 2 is the abelian property of sandpiles and chip-firing: D. Dhar, *Self-organized critical state of sandpile automaton models*, Physical Review Letters 64 (1990), 1613–1616, [doi:10.1103/PhysRevLett.64.1613](https://doi.org/10.1103/PhysRevLett.64.1613); A. Björner, L. Lovász and P. W. Shor, *Chip-firing games on graphs*, European Journal of Combinatorics 12 (1991), 283–291, [doi:10.1016/S0195-6698(13)80111-4](https://doi.org/10.1016/S0195-6698%2813%2980111-4); A. Björner and L. Lovász, *Chip-firing games on directed graphs*, Journal of Algebraic Combinatorics 1 (1992), 305–328, [doi:10.1023/A:1022467132614](https://doi.org/10.1023/A:1022467132614). The description by a least vector is the least action principle of A. Fey, L. Levine and Y. Peres, *Growth rates and explosions in sandpiles*, Journal of Statistical Physics 138 (2010), 143–159, [doi:10.1007/s10955-009-9899-6](https://doi.org/10.1007/s10955-009-9899-6), and of B. Bond and L. Levine, *Abelian networks I. Foundations and examples*, SIAM Journal on Discrete Mathematics 30 (2016), 856–874, Lemma 4.3 of the preprint [arXiv:1309.3445](https://arxiv.org/abs/1309.3445), [doi:10.1137/15M1030984](https://doi.org/10.1137/15M1030984).
- Chip-firing on a finite directed multigraph without loops is a special case. A vertex $v$ with outdegree $d>0$ becomes a prime $p_v$ and the rule $\prod_wp_w^{m(v,w)}/p_v^{\,d}$, where $m(v,w)$ is the number of edges from $v$ to $w$.
- Halting on all inputs: B. Bond and L. Levine, *Abelian networks II. Halting on all inputs*, Selecta Mathematica 22 (2016), 319–340, [doi:10.1007/s00029-015-0192-z](https://doi.org/10.1007/s00029-015-0192-z), [arXiv:1409.0169](https://arxiv.org/abs/1409.0169). Their Theorem 5.6 says that a finite abelian network halts on all inputs if and only if the largest eigenvalue of its production matrix is less than 1. Theorem 4(v) is this criterion for their toppling networks, a case that they attribute to an unpublished preprint of A. Gabrielov (1994). Section 7 of that paper gives the procedure with Dickson's lemma used for Theorem 5(3).
- Halting on a given input: M. Farrell and L. Levine, *CoEulerian graphs*, Proceedings of the American Mathematical Society 144 (2016), 2847–2860, Corollary 3.2, [doi:10.1090/proc/12952](https://doi.org/10.1090/proc/12952), [arXiv:1502.04690](https://arxiv.org/abs/1502.04690), prove that the problem is NP-complete for chip-firing on strongly connected directed multigraphs with multiplicities in binary. E. Best, R. Devillers, P. Jančar and M. Ošťádal, *Complexity of liveness in ring Petri nets and of halting in chip-firing on simple digraphs*, 2026, [arXiv:2610.23523](https://arxiv.org/abs/2610.23523), prove hardness for polynomially bounded numbers, for ring-shaped Petri nets and for chip-firing on graphs without multiple edges. The passage from formulas to residue classes, the ring program and the statement of Proposition 2 are their Proposition 4.2, Construction 4.3 and Lemma 4.4, and the example with $W=5$ is their Example 4.5. The proof of Proposition 2 given above is different: it reads the result off the equation $c=F(c)$ and does not construct runs. For weighted circuits the description of halting by a stabilising vector is in T. Hujsa, B. Berthomieu, S. Dal Zilio and D. Le Botlan, *Checking marking reachability with the state equation in Petri net subclasses*, 2020, Theorems 6.6 to 6.8, [arXiv:2006.05600](https://arxiv.org/abs/2006.05600).
- Covering the integers by residue classes: L. J. Stockmeyer and A. R. Meyer, *Word problems requiring exponential time*, Proceedings of the 5th ACM Symposium on Theory of Computing, 1973, 1–9, [doi:10.1145/800125.804029](https://doi.org/10.1145/800125.804029), and problem AN2 (Simultaneous Incongruences) in M. R. Garey and D. S. Johnson, *Computers and Intractability*, Freeman, 1979.
- The infinite case is different: H. Cairns, *Some halting problems for abelian sandpiles are undecidable in dimension three*, SIAM Journal on Discrete Mathematics 32 (2018), 2636–2666, [doi:10.1137/16M1091964](https://doi.org/10.1137/16M1091964).
- Computing the minimal elements of an upward closed set by testing regions $\downarrow v$: R. Valk and M. Jantzen, *The residue of vector sets with applications to decidability problems in Petri nets*, Acta Informatica 21 (1985), 643–674, [doi:10.1007/BF00289715](https://doi.org/10.1007/BF00289715).
- Quoted and not proved here: Farkas' lemma and polynomial-time linear programming (A. Schrijver, *Theory of Linear and Integer Programming*, Wiley, 1986, Chapters 7 and 13); C. H. Papadimitriou, *On the complexity of integer programming*, Journal of the ACM 28 (1981), 765–768, [doi:10.1145/322276.322287](https://doi.org/10.1145/322276.322287), used in Theorem 5(2); H. W. Lenstra, *Integer programming with a fixed number of variables*, Mathematics of Operations Research 8 (1983), 538–548, [doi:10.1287/moor.8.4.538](https://doi.org/10.1287/moor.8.4.538), used in Theorem 5(3); L. E. Dickson, *Finiteness of the odd perfect and primitive abundant numbers with $n$ distinct prime factors*, American Journal of Mathematics 35 (1913), 413–422, [doi:10.2307/2370405](https://doi.org/10.2307/2370405); the theorem of Perron and Frobenius and Gelfand's formula (R. A. Horn and C. R. Johnson, *Matrix Analysis*, Cambridge University Press); the NP-completeness of 3-SAT; Bertrand's postulate and $q_n=O(n\log n)$. Coprime bases are studied in E. Bach, J. Driscoll and J. Shallit, *Factor refinement*, Journal of Algorithms 15 (1993), 199–222, [doi:10.1006/jagm.1993.1038](https://doi.org/10.1006/jagm.1993.1038).
- The step count of Theorem 3 without the bound $k$ is Legendre's formula for the exponent of a prime $b$ in $n!$.

The methods are standard, and Theorems 2, 4(v) and 6 are known results in another language. What is added here is the application to FRACTRAN: the criterion by greatest common divisors with an explicit witness, the independence of Conway's semantics from the order of the list, the exact step count of the carry chain with the condition $n<b^{k+1}$ and its use for the program of the book, the reduction to selections in Theorem 5(1), the computation of the minimal inputs that do not halt in Theorem 5(5), and the short proof of Proposition 2. A short literature search found no source that treats FRACTRAN in this way. The search was limited, and no claim of priority is made. The theorems are written proofs and have not been checked by a proof assistant.

## 12. What remains open

- The bound in Theorem 5(2) comes from a general statement on integer programs. In the computed samples the firing vectors stay below a thousandth of it. The right order of growth is not determined here.
- Theorem 5(5) gives an algorithm without a bound on its running time or on the number of minimal vectors.
- Farrell and Levine (2016) list the complexity of halting on a given input as open for chip-firing on Eulerian multigraphs and on bidirected multigraphs. These correspond to subclasses of coprime programs, and nothing is added about them here.

## 13. Finite checks

The program [coprime-denominator-fractran.py](coprime-denominator-fractran.py) uses only the Python standard library and exact integer and rational arithmetic, and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/coprime-denominator-fractran.py
```

It prints one line per check and ends with `104 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 10 seconds of processor time. The labels at the start of the lines name the lemma (L1), the theorems by their numbers and, for example, (2a) and (2c) for the steps (a) and (c) of section 6, (2.1) for Corollary 1 and (5.4) for Theorem 5, part 4. Samples come from a generator with fixed seeds.

| Statement | Range checked |
| --- | --- |
| Lemma 1 | 300 sampled coprime programs with an input, half of them over products of two primes; the base, the number of replacements, and the runs over the base against the runs over the primes |
| Theorem 1 | all 55225 ordered pairs of reduced fractions with $a\le20$, $2\le d\le20$, at multiples of the least common multiple; all $N$ with exponents at most 3 for 2116 pairs |
| Theorem 2, Corollary 1 | 500 sampled coprime programs with 2 or 3 rules, 3 inputs each: 1231 inputs halt and 269 have an infinite run. For 1229 of the halting inputs all runs are explored, and the least stabilising vector is found by complete search in a box. All orders of the list are compared for all 1500 inputs |
| the examples after Corollary 1 and in section 4 | all $N=2^a3^b$ with $a,b\le6$ for $[3/2,2/3,3/4]$; the two runs of $[5/2,3/2,2/3]$; 300 sampled programs with three rules |
| Theorem 3 | all runs and all orders of the list for $b=2,3,4$, $k\le4$, $n\le40$; the formulas for $T(n)$ for $b\le5$, $k\le5$, $n\le2000$ |
| the book | the run from $2^{17}$ with the eleven printed milestone values and their gates, five exponent vectors, all 24 orders and the milestones on which they agree; all 720 orders of the multiplication program from 36 |
| Theorem 4 | 600 sampled programs with 1 to 4 rules over 2, 3, 5, 7, coprime or not: exactly one of the vectors $w$ and $y$ exists. Each block of firings given by $w$ is replayed, and each bound is tested on all inputs with exponents at most 2 |
| Theorem 4(iv), (v) | 62 sampled coprime programs with an infinite run, all orders; 400 sampled programs with powers of distinct primes, where $\rho(B)\ge1$ is decided exactly with a Sturm sequence; the counterexamples |
| Theorem 5, parts 1, 2, 4 | 600 sampled inputs for the inequalities and the bound; the selections for 200 sampled programs; one lowered coordinate for each of 1231 halting inputs |
| Theorem 5, part 5 | 200 sampled programs with at most 4 primes: the computed minimal vectors against all 55800 inputs with exponents at most 4; the two cycles $[81/16,8/27]$ and $[81/16,64/729]$ |
| Theorem 6 | all 1110 lists of at most 3 residue classes with moduli at most 4, with a complete search of the reachable states; all 17901 sets of 1 to 4 clauses in 3 variables against the residue classes; 33 formulas through both steps |

An infinite run is certified by two of its states $x_s\le x_t$ with $s<t$. The existence of $w$ and $y$ in Theorem 4 is decided by enumerating extreme rays and vertices. One check compares $\rho(B)<1$ with the test that all leading principal minors of the matrix with entries $e_i[i=j]-v_{q_i}(a_j)$ are positive. This test is a known property of M-matrices (A. Berman and R. J. Plemmons, *Nonnegative Matrices in the Mathematical Sciences*, SIAM, 1994, Chapter 6, [doi:10.1137/1.9781611971262](https://doi.org/10.1137/1.9781611971262)). It is not used in a proof.

The checks cover only the stated ranges. The theorems are proved above for all programs and all inputs, and no proof uses the computation. The statements on polynomial time and NP are not tested, since no finite computation can test them. In section 4, the counts for the orders of the multiplication program, the number 4 of different sequences and the statement that each of `M4` to `M13` changes with the order rest on the computation alone.
