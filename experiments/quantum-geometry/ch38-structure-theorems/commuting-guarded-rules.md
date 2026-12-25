# When guarded counter rules commute, and what a commuting program computes

A counter rule takes some tokens from a set of registers and puts others back. It fires only when the tokens it takes are there. A program of such rules can depend on the order in which the rules are tried. This note decides exactly when two rules commute, describes every run of a family of commuting rules, and determines which functions such families compute. A commuting program always halts after a number of steps that can be read off the input, in a state given by a formula. Conversely, a program for which that formula is right on all inputs is commuting. The functions it computes are sums of minima of rounded-down quotients with disjoint sets of variables, and little more.

## 1. The question

[Section 38.40.2](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch38-s40-orthogonal-quotient-remainder-computation-theory-oqrc-and-oqr64.md) of *Geometric Intuition for Quantum Computing* describes a machine whose state is a vector of prime exponents and whose instructions are fractions, as in Conway's language FRACTRAN. The fraction $5/2$ removes one factor 2 and adds one factor 5, and it does nothing to a number that is odd. The section notes that two fractions commute if they have no prime in common. It shows that $5/2$ and $3/5$, which share the prime 5, do not commute. [Section 38.41.2](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch38-s41-oqrc-oqr64-engineering-applications-and-three-prototypes.md) builds a scheduler on this. Each instruction gets a bit mask of its primes, and two instructions run in parallel if their masks are disjoint.

Having a prime in common does not by itself prevent commuting. The fractions $5/2$ and $5/3$ share the prime 5 and commute, and the addition program of section 38.40.2 consists of these two. So there are three questions. What is the exact condition? What do the runs of a program look like when all its rules commute? What can such a program compute, and for which functions must a program contain two rules that do not commute?

## 2. Definitions

$\mathbb N=\lbrace0,1,2,\dots\rbrace$. Let $I$ be any set of *registers*. A *state* is a function $s:I\to\mathbb N$ with finite support. $e_i$ is the unit vector at $i$, $\mathrm{supp}(v)=\lbrace i:v_i\ne0\rbrace$, and $\le$, $\min$, $\max$ of vectors are taken in each coordinate.

A *rule* is a pair $r=(a,d)$ of states. Its *displacement* is $\delta=a-d$. It is *enabled* at $s$ if $d\le s$. Its *total map* is

$$
T_r(s)=s+\delta\ \text{ if } d\le s,\qquad T_r(s)=s\ \text{ otherwise.}
$$

If $d\le s$ then $s+\delta\ge a\ge0$, so $T_r$ maps states to states. The rule is *reduced* if $a_id_i=0$ for every $i$. A reduced rule is determined by its displacement, since $a=\max(\delta,0)$ and $d=\max(-\delta,0)$. With $I$ the set of primes, a state is a positive integer and a reduced rule is a fraction in lowest terms with numerator $\prod p^{a_p}$ and denominator $\prod p^{d_p}$. The *trivial rule* is $(0,0)$.

Two rules *commute* if $T_r(T_{r'}(s))=T_{r'}(T_r(s))$ for every state $s$. For a second rule write $r'=(a',d')$ and $\delta'=a'-d'$.

Let $(r_j)_{j\in J}$ be a family of rules, $r_j=(a_j,d_j)$, $\delta_j=a_j-d_j$, with $J$ any set. A finite or infinite word over $J$ is *firable* from $s$ if each letter is enabled when its turn comes, starting from $s$ and adding the displacement at each step. After a finite firable word $w$ the state is $s+\sum_j\lvert w\rvert_j\delta_j$, where $\lvert w\rvert_j$ counts the letter $j$ in $w$. A firable word is a *maximal run* if it is infinite, or if it is finite and no rule is enabled at its end. A *schedule* is a way of choosing an enabled rule at each step, for instance the first enabled one in a priority list. Every schedule produces a maximal run, and it *halts* if this run is finite.

For each $j$ define the *count* $k_j(s)\in\mathbb N\cup\lbrace\infty\rbrace$ by

$$
k_j(s)=\begin{cases}0,& d_j\not\le s,\\ \infty,& d_j\le s\text{ and }\delta_j\ge0,\\ 1+\min\limits_{i:\ \delta_j(i)<0}\Bigl\lfloor\dfrac{s_i-d_j(i)}{-\delta_j(i)}\Bigr\rfloor,&\text{otherwise.}\end{cases}\tag{1}
$$

This is the number of times rule $j$ fires if it is applied alone until it is disabled. If $r_j$ is reduced and $d_j\ne0$, then

$$
k_j(s)=\min_{i\in\mathrm{supp}(d_j)}\Bigl\lfloor\frac{s_i}{d_j(i)}\Bigr\rfloor. \tag{2}
$$

Indeed $\delta_j(i)<0$ holds exactly on $\mathrm{supp}(d_j)$, and $-\delta_j(i)=d_j(i)$ there. If $d_j\le s$, then $1+\lfloor(s_i-d_j(i))/d_j(i)\rfloor=\lfloor s_i/d_j(i)\rfloor$, and otherwise one of the quotients in (2) is 0.

Put $K(s)=\sum_jk_j(s)$ and, when only finitely many counts are nonzero and all are finite, $F(s)=s+\sum_jk_j(s)\delta_j$.

## 3. Results

**Theorem 1 (criterion).** Two rules $r,r'$ commute if and only if at least one of the following holds.

- (i) $\delta=0$ or $\delta'=0$.
- (ii) $\delta=\delta'$, and $d_i=d'_i$ for every $i\in\mathrm{supp}(\delta)$.
- (iii) $d'_i\le\min(a_i,d_i)$ for every $i\in\mathrm{supp}(\delta)$, and $d_i\le\min(a'_i,d'_i)$ for every $i\in\mathrm{supp}(\delta')$.

**Theorem 2 (reduced rules).** Let $r,r'$ be reduced and define the *conflict set*

$$
C(r,r')=(\mathrm{supp}(d)\cap\mathrm{supp}(d'))\cup(\mathrm{supp}(a)\cap\mathrm{supp}(d'))\cup(\mathrm{supp}(a')\cap\mathrm{supp}(d)).
$$

- (a) $r$ and $r'$ commute if and only if $r=r'$ or $C(r,r')=\varnothing$. Nothing is required of $\mathrm{supp}(a)\cap\mathrm{supp}(a')$.
- (b) If $r\ne r'$ and $i\in C(r,r')$, then $s=d+d'-e_i$ is a state with $T_rT_{r'}(s)\ne T_{r'}T_r(s)$.
- (c) For positive integers with $\gcd(A,D)=\gcd(A',D')=1$ let $T_{A/D}(N)=NA/D$ if $D$ divides $N$, and $T_{A/D}(N)=N$ otherwise. The maps $T_{A/D}$ and $T_{A'/D'}$ commute on the positive integers if and only if $A/D=A'/D'$ or $\gcd(D,D')=\gcd(A,D')=\gcd(A',D)=1$. Otherwise they differ at $N=DD'/p$ for every prime $p$ dividing $\gcd(D,D')\gcd(A,D')\gcd(A',D)$.

In words: a denominator must not meet the other denominator or the other numerator. Two numerators may meet.

**Theorem 3 (runs of a commuting family).** (a) Let the rules $r_j$, $j\in J$, commute pairwise and have nonzero, pairwise different displacements. Let $s$ be a state.

- A finite word $w$ is firable from $s$ if and only if $\lvert w\rvert_j\le k_j(s)$ for all $j$.
- If $K(s)<\infty$, the maximal runs from $s$ are exactly the words in which every $j$ occurs $k_j(s)$ times. There are $K(s)!/\prod_jk_j(s)!$ of them. Each has length $K(s)$ and ends in $F(s)$.
- If $K(s)=\infty$, every maximal run from $s$ is infinite.

(b) Let the rules $r_j$ be reduced, pairwise distinct and pairwise commuting, and let every $d_j\ne0$. Then $K(s)\le\sum_is_i$ for every state $s$. So every schedule halts after exactly $K(s)$ steps in $F(s)$, with the counts (2). Moreover:

- For a finite word $w=j_1\cdots j_n$, applying the total maps $T_{r_{j_1}},\dots,T_{r_{j_n}}$ in this order gives $s+\sum_j\min(\lvert w\rvert_j,k_j(s))\delta_j$. This is $F(s)$ if and only if $\lvert w\rvert_j\ge k_j(s)$ for all $j$.
- All rules enabled at $s$ can fire jointly: the sum of their vectors $d_j$ is at most $s$. Firing every enabled rule once in each round halts after exactly $\max_jk_j(s)$ rounds. No strategy that fires each rule at most once per round needs fewer.
- If a family of rules contains a rule with $d_j=0$, no run of it halts.

**Theorem 4 (converse).** Let $(r_j)_{j\in J}$ be reduced rules with every $d_j\ne0$. Repetitions are allowed and $J$ may be infinite. Let $k_j$ be given by (2) and put $S_j=\mathrm{supp}(d_j)$. The following are equivalent.

- (a) The sets $S_j$ are pairwise disjoint, and $S_j\cap\mathrm{supp}(a_t)=\varnothing$ for all $j,t\in J$.
- (b) The rules are pairwise distinct and commute pairwise.
- (c) For every state $s$, the maximal runs from $s$ are exactly the finite words in which each $j$ occurs $k_j(s)$ times.
- (d) For every state $s$, only finitely many $k_j(s)$ are nonzero, and every maximal run from $s$ is finite and ends in $F(s)$.
- (e) For every state $s$, only finitely many $k_j(s)$ are nonzero, $F(s)\ge0$, and no rule is enabled at $F(s)$.

The conditions cannot be relaxed to "all runs from $s$ end in the same state", to "all runs from $s$ have length $K(s)$", or to "in all runs from $s$ each rule fires equally often". Section 6 has examples.

A *commuting program* is a finite family as in Theorem 3(b) on a finite set of registers. It computes $f:\mathbb N^p\to\mathbb N$ if, with $x_1,\dots,x_p$ placed in $p$ fixed distinct registers and fixed constants in the others, a fixed output register $o$ holds $f(x)$ when the program halts. The output register may be an input register.

**Theorem 5 (functions computed).** The functions $\mathbb N^p\to\mathbb N$ computed by commuting programs are exactly the following.

- (N1) $\displaystyle f(x)=g(x)+\sum_{j=1}^{n}b_j\min\Bigl(C_j,\ \min_{i\in I_j}\Bigl\lfloor\frac{x_i}{m_i}\Bigr\rfloor\Bigr)$ with $n\ge0$, nonempty pairwise disjoint sets $I_j\subseteq\lbrace1,\dots,p\rbrace$, integers $b_j,m_i\ge1$ and $C_j\in\mathbb N\cup\lbrace\infty\rbrace$. Here $g(x)=c$ or $g(x)=x_o+c$ with $c\in\mathbb N$ and $o$ in none of the $I_j$.
- (N2) $\displaystyle f(x)=x_o-m\min\Bigl(\Bigl\lfloor\frac{x_o}{m}\Bigr\rfloor,\ C,\ \min_{i\in I'}\Bigl\lfloor\frac{x_i}{m_i}\Bigr\rfloor\Bigr)$ with $m,m_i\ge1$, $C\in\mathbb N\cup\lbrace\infty\rbrace$ and $I'\subseteq\lbrace1,\dots,p\rbrace\setminus\lbrace o\rbrace$, possibly empty. For $C=\infty$ and $I'=\varnothing$ this is the remainder of $x_o$ modulo $m$.
- (N3) $\displaystyle f(x)=c-m\min\Bigl(C,\ \min_{i\in I'}\Bigl\lfloor\frac{x_i}{m_i}\Bigr\rfloor\Bigr)$ with $m,m_i\ge1$, $C,c\in\mathbb N$, $mC\le c$ and $I'\subseteq\lbrace1,\dots,p\rbrace$, possibly empty.

Two consequences say when a program of reduced rules must contain two rules that do not commute. First, every $f$ in the list satisfies $f(x)\le c+B(x_1+\dots+x_p)$ for constants $c,B$. So a program for multiplication or squaring contains such a pair. Second, a family of pairwise commuting reduced rules either contains a rule with $d_j=0$ and never halts, or halts from every state $s$ within $\sum_is_i$ steps. So halting is decidable for finite families of this kind, and every finite program with an undecidable halting problem contains two rules that do not commute. This does not mean that the result must depend on the order. A program can be independent of the schedule without commuting, and such programs compute more. The three rules $X\to Y+Z$, $Y\to O$, $2Z\to O$ compute $x+\lfloor x/2\rfloor$ under every schedule, and this function is not of the form (N1), (N2) or (N3).

## 4. Proof of the criterion

**Lemma 1.** Let $r,r'$ be rules.

1. "$r$ never disables $r'$", that is, $d\le s$ and $d'\le s$ imply $d'\le s+\delta$ for all $s$, holds if and only if $d'_i\le a_i$ for every $i$ with $\delta_i<0$.
2. "$r$ never enables $r'$", that is, $d\le s$ and $d'\le s+\delta$ imply $d'\le s$ for all $s$, holds if and only if $d'_i\le d_i$ for every $i$ with $\delta_i>0$.

Together: $r$ neither enables nor disables $r'$ if and only if $d'_i\le\min(a_i,d_i)$ for every $i\in\mathrm{supp}(\delta)$.

*Proof.* (1) The states with $d\le s$ and $d'\le s$ are those with $s\ge M=\max(d,d')$, and $M$ is one of them. If $d'\le s+\delta$ holds at $s=M$, it holds for all $s\ge M$. So the property says $d'\le M+\delta$. Where $\delta_i\ge0$ this is true because $M_i\ge d'_i$. Let $\delta_i<0$. If $d'_i\le a_i$, then $M_i+\delta_i\ge d_i+\delta_i=a_i\ge d'_i$. If $d'_i>a_i$, then either $M_i=d_i$ and $M_i+\delta_i=a_i<d'_i$, or $M_i=d'_i$ and $M_i+\delta_i<d'_i$. So the inequality at $i$ holds exactly when $d'_i\le a_i$.

(2) Put $t=s+\delta$. When $s$ runs over the states with $s\ge d$, $t$ runs over the states with $t\ge a$, and $s=t-\delta$. The property says that $a\le t$ and $d'\le t$ imply $d'\le t-\delta$. This is property 1 for the reversed rule $(d,a)$, which has displacement $-\delta$. By (1) it holds if and only if $d'_i\le d_i$ whenever $-\delta_i<0$.

For the last claim note that $\min(a_i,d_i)$ is $a_i$ where $\delta_i<0$ and $d_i$ where $\delta_i>0$. ∎

**Proof of Theorem 1.** If $\delta=0$ then $T_r$ is the identity and commutes with everything, and the same holds for $\delta'=0$. Let $\delta\ne0\ne\delta'$. Write $[P]$ for 1 if $P$ is true and 0 if it is false. Compare the two orders at a state $s$.

- Neither rule is enabled. Both orders give $s$.
- Only $r$ is enabled. Then $T_rT_{r'}(s)=s+\delta$ and $T_{r'}T_r(s)=s+\delta+[d'\le s+\delta]\delta'$. They agree if and only if $d'\not\le s+\delta$. The case where only $r'$ is enabled is symmetric.
- Both are enabled. Then $T_{r'}T_r(s)=s+\delta+[d'\le s+\delta]\delta'$ and $T_rT_{r'}(s)=s+\delta'+[d\le s+\delta']\delta$. If both brackets are 1, they agree. If exactly one is 1, they differ by $\pm\delta$ or $\pm\delta'$, which is not zero. If both are 0, they agree if and only if $\delta=\delta'$.

So the rules commute if and only if

- (E) neither rule ever enables the other, and
- (D) at every $s\ge\max(d,d')$ either both brackets are 1, or both are 0 and $\delta=\delta'$.

*Case $\delta\ne\delta'$.* Now (D) says that neither rule ever disables the other. By Lemma 1, (E) and (D) together are condition (iii). Condition (ii) is not available.

*Case $\delta=\delta'$.* Now (D) says that $d\le s+\delta$ and $d'\le s+\delta$ are equivalent for every $s\ge\max(d,d')$. We show that (E) and (D) hold if and only if (ii) holds.

Assume (ii). The vectors $s$ and $s+\delta$ agree outside $\mathrm{supp}(\delta)$, and $d,d'$ agree on $\mathrm{supp}(\delta)$. For (E) let $d\le s$ and $d'\le s+\delta$. On $\mathrm{supp}(\delta)$ we have $d'_i=d_i\le s_i$, and elsewhere $d'_i\le(s+\delta)_i=s_i$. So $d'\le s$, and the other direction is symmetric. For (D) let $s\ge\max(d,d')$. Outside $\mathrm{supp}(\delta)$ both inequalities hold, and on $\mathrm{supp}(\delta)$ they are the same inequality.

Assume (E) and (D) and let $i\in\mathrm{supp}(\delta)$. If $\delta_i>0$, Lemma 1(2) in both directions gives $d_i=d'_i$. Let $\delta_i<0$ and suppose $d_i\ne d'_i$, by symmetry $d_i<d'_i$. Put $s_i=\max(d'_i,d_i-\delta_i)$ and $s_l=d_l+d'_l+\lvert\delta_l\rvert$ for $l\ne i$. This is a state with $s\ge\max(d,d')$. For $l\ne i$ we have $(s+\delta)_l\ge d_l+d'_l$. At $i$ we have $(s+\delta)_i=\max(d'_i+\delta_i,d_i)$, which is at least $d_i$ and less than $d'_i$. So $d\le s+\delta$ and $d'\not\le s+\delta$, against (D).

Finally, if (iii) holds and $\delta=\delta'$, then $d'_i\le d_i$ and $d_i\le d'_i$ on $\mathrm{supp}(\delta)$, which is (ii). So in both cases commuting is equivalent to "(i) or (ii) or (iii)". ∎

**Proof of Theorem 2.** If $r=r'$, the rules commute. If $C(r,r')=\varnothing$, then $d'$ vanishes on $\mathrm{supp}(d)\cup\mathrm{supp}(a)$, which contains $\mathrm{supp}(\delta)$, and $d$ vanishes on $\mathrm{supp}(\delta')$. So Theorem 1(iii) holds. The other direction of (a) follows from (b).

(b) Let $r\ne r'$, $i\in C(r,r')$ and $s=d+d'-e_i$. In each part of $C(r,r')$ at least one of $d_i,d'_i$ is positive, so $s$ is a state. Both rules are nontrivial, so $\delta,\delta'\ne0$. Also $\delta\ne\delta'$, because a reduced rule is determined by its displacement.

Suppose first that $d_i>0$ and $d'_i>0$. Then $a_i=a'_i=0$. Both rules are enabled at $s$, because $s-d=d'-e_i\ge0$ and $s-d'=d-e_i\ge0$. After $r$ fires, register $i$ holds $d'_i-1$, so $r'$ is disabled and $T_{r'}T_r(s)=s+\delta$. In the same way $T_rT_{r'}(s)=s+\delta'\ne s+\delta$.

Otherwise, by symmetry, $a_i>0$ and $d'_i>0$, and then $d_i=0$. Here $s_i=d'_i-1$, so $r'$ is disabled at $s$ and $T_rT_{r'}(s)=T_r(s)$. The rule $r$ is enabled, because $s-d=d'-e_i\ge0$, and $T_r(s)=d'-e_i+a\ge d'$ because $a_i\ge1$. So $r'$ is enabled at $T_r(s)$, and $T_{r'}T_r(s)=T_r(s)+\delta'\ne T_r(s)$.

(c) Take $I$ to be the set of primes and identify $s$ with $N=\prod_pp^{s_p}$. Then $d\le s$ becomes "$D$ divides $N$", two supports meet exactly when the gcd exceeds 1, and $d+d'-e_p$ becomes $DD'/p$. ∎

**Remarks.** The rules $5/2$ and $5/3$ commute although they share a prime, so disjointness of the full supports is sufficient and not necessary. In the bit masks of section 38.41, with $D,A$ and $D',A'$ the masks of the denominators and numerators, the exact test for two different reduced rules is

$$
\bigl(D\wedge(D'\vee A')\bigr)\vee(D'\wedge A)=0 .
$$

Theorem 2 needs reduced rules. The rules $x+c\to y+c$ and $x\to y$ are different and both take from $x$, yet they commute by Theorem 1(ii).

## 5. Proof of Theorem 3

**The main step.** Let the family be as in Theorem 3(a). If $r_j$ is enabled at $s$, then

$$
k_j(s+\delta_j)=k_j(s)-1\quad(\text{with }\infty-1=\infty),\qquad k_t(s+\delta_j)=k_t(s)\ \text{ for every }t\ne j. \tag{3}
$$

*The value for $j$.* If $\delta_j\ge0$, then $d_j\le s\le s+\delta_j$ and both values are $\infty$. Otherwise let $n=k_j(s)-1$ be the minimum in (1). Where $\delta_j(i)\ge0$, the inequality $d_j(i)\le(s+\delta_j)_i$ holds. Where $\delta_j(i)<0$, it says $s_i-d_j(i)\ge-\delta_j(i)$. So $r_j$ is enabled at $s+\delta_j$ if and only if $n\ge1$. If $n\ge1$, passing to $s+\delta_j$ lowers each quotient $(s_i-d_j(i))/(-\delta_j(i))$ by 1, so the new count is $n$. If $n=0$, the new count is 0, which is also $n$.

*The value for $t\ne j$.* The displacements $\delta_j,\delta_t$ are nonzero and different, so condition (iii) of Theorem 1 holds for $r_j$ and $r_t$. By Lemma 1, firing $r_j$ neither enables nor disables $r_t$. If $r_t$ is disabled at $s$, both counts are 0. If it is enabled and $\delta_t\ge0$, both are $\infty$. In the remaining case $k_t$ depends only on the entries $s_i$ with $\delta_t(i)<0$, and $r_j$ does not change them. For if $\delta_t(i)<0$ and $\delta_j(i)\ne0$, then (iii) gives $d_t(i)\le d_j(i)$ and $d_j(i)\le a_t(i)$, while $a_t(i)<d_t(i)$. That is a contradiction. This proves (3). ∎

**Proof of (a).** A rule is enabled at $s$ if and only if its count is at least 1. The first claim is proved by induction on the length of $w$. The empty word is clear. The word $w=jw'$ is firable from $s$ if and only if $k_j(s)\ge1$ and $w'$ is firable from $s+\delta_j$. By induction and (3) the second condition says $\lvert w'\rvert_j\le k_j(s)-1$ and $\lvert w'\rvert_t\le k_t(s)$ for $t\ne j$. Together this is the claim for $w$.

By (3) the counts after a finite firable word $w$ are $k_j(s)-\lvert w\rvert_j$. So $w$ is a maximal run if and only if $\lvert w\rvert_j=k_j(s)$ for all $j$. If $K(s)=\infty$, no finite word satisfies this. If $K(s)<\infty$, every firable finite word has length at most $K(s)$, so there is no infinite run. The words with prescribed letter counts are firable by the first claim, and the multinomial coefficient counts them. ∎

When $K(s)=\infty$, an infinite run may leave out a rule that is enabled all the time. The rules "put one token into $X$" and "take one token from $A$" commute. At $A=1$ the second has count 1, but the first alone can fire forever.

**Proof of (b).** By Theorem 2 the sets $S_j=\mathrm{supp}(d_j)$ are pairwise disjoint, and they are nonempty by assumption. Since $k_j(s)d_j(i)\le s_i$ for $i\in S_j$,

$$
K(s)=\sum_jk_j(s)\le\sum_j\sum_{i\in S_j}k_j(s)d_j(i)\le\sum_is_i<\infty .
$$

Different reduced rules have different displacements, and $d_j\ne0$ makes them nonzero. So (a) applies and gives the first statement.

*Total maps.* Read $w$ from left to right. By (3), a letter $j$ fires if the current count of $j$ is positive. It then lowers this count by 1 and changes no other. If the count is 0, the map does nothing. So $r_j$ fires $\min(\lvert w\rvert_j,k_j(s))$ times. Suppose the result is $F(s)$ and put $n_j=k_j(s)-\min(\lvert w\rvert_j,k_j(s))$. Then $\sum_jn_j\delta_j=0$. At a register $i\in S_t$ all $a_j(i)$ vanish by Theorem 2 and because $r_t$ is reduced, and only $d_t$ is nonzero there. So $n_td_t(i)=0$ and $n_t=0$, for every $t$.

*Rounds.* The vectors $d_j$ have disjoint supports, so the sum of those that are at most $s$ is at most $s$. By (3) a round in which every enabled rule fires once lowers every positive count by exactly 1. So the program halts after $\max_jk_j(s)$ rounds. By (a) every halting run fires rule $j$ exactly $k_j(s)$ times, which takes at least $k_j(s)$ rounds if a rule fires at most once per round.

A rule with $d_j=0$ is enabled at every state, so a family that contains one never halts. ∎

Joint firing needs reduced rules. The rules $2x\to x$ and $x+2y\to x+y$ commute by Theorem 1(iii). At $x=y=2$ both are enabled, but together they ask for three tokens in $x$.

**Equal displacements.** Theorem 3(a) assumes different displacements. In a pairwise commuting family with nonzero displacements, collect the rules with the same $\delta$ into classes. By Theorem 1(ii) the vectors $d_j$ in a class agree on $\mathrm{supp}(\delta)$, so by (1) all enabled members of a class have the same count. Firing one member lowers the count of every enabled member by 1. By (E) it does not enable the disabled ones, and by (3) it does not affect the other classes. So a finite word $w$ is firable from $s$ if and only if every letter $j$ of $w$ has $k_j(s)\ge1$ and every class $\mathcal C$ occurs in $w$ at most $\max_{j\in\mathcal C}k_j(s)$ times in total.

## 6. Proof of Theorem 4

(a)⇔(b) is Theorem 2. For $j=t$ the second condition in (a) says that $r_j$ is reduced, and disjoint nonempty sets $S_j$ force the rules to be distinct.

(b)⇒(c) is Theorem 3, since $K(s)$ is finite by part (b).

(c)⇒(d). A maximal run from $s$ exists, because one can keep firing enabled rules. By (c) it is a finite word with counts $k_j(s)$. So these are finite and almost all zero, and every maximal run ends in $F(s)$.

(d)⇒(e). A maximal run from $s$ exists. By (d) it is finite and ends in $F(s)$, so $F(s)$ is a state at which no rule is enabled.

**(e)⇒(a).** For a state $x$ put $\kappa_j(x)=\min_{i\in S_j}x_i/d_j(i)$. This is 0 unless $S_j\subseteq\mathrm{supp}(x)$, and $k_j(x)=\lfloor\kappa_j(x)\rfloor$. Call $x$ *exact* if every $\kappa_j(x)$ is an integer. Then $k_j(nx)=n\kappa_j(x)$ and $F(nx)=nF(x)$ for every $n\ge1$.

> (Z) If $x$ is exact, every $S_q$ contains a register $l$ with $F(x)_l=0$.

Otherwise $F(x)\ge1$ on the finite set $S_q$, and for $n\ge\max_{l}d_q(l)$ the rule $r_q$ is enabled at $nF(x)=F(nx)$, against (e).

*Step 1: the sets $S_j$ are pairwise disjoint.* Suppose not. Among all pairs $j\ne t$ with $S_j\cap S_t\ne\varnothing$ choose one for which $U=S_j\cup S_t$ has the fewest elements. Fix $i\in S_j\cap S_t$ and let

$$
P=\lbrace p\in J:S_p\subseteq U\setminus\lbrace i\rbrace\rbrace,\qquad Q=\lbrace q\in J:i\in S_q\subseteq U\rbrace .
$$

Then $j,t\in Q$. The sets $S_p$, $p\in P$, are pairwise disjoint, because two that meet would have a union inside $U\setminus\lbrace i\rbrace$, which has fewer elements than $U$. They are nonempty subsets of a finite set, so $P$ is finite.

Call a state $x$ *admissible* if $\mathrm{supp}(x)=U\setminus\lbrace i\rbrace$ and $\kappa_p(x)$ is an integer for every $p\in P$. For an admissible $x$ all other $\kappa_q(x)$ are 0, so $x$ is exact and

$$
F(x)=x+\sum_{p\in P}\kappa_p(x)\delta_p .
$$

Let $x$ be admissible, put $c=d_j(i)d_t(i)$ and $s=nx+c e_i$ with $n$ large. The support of $s$ lies in $U$, so only rules in $P\cup Q$ can have nonzero counts at $s$, and by (e) only finitely many do. We have $k_p(s)=n\kappa_p(x)$ for $p\in P$. For large $n$ the minimum in $k_j(s)$ and in $k_t(s)$ is taken at $i$, so $k_j(s)=d_t(i)$ and $k_t(s)=d_j(i)$. For $q\in Q$ we have $a_q(i)=0$, because $r_q$ is reduced and $d_q(i)>0$.

*First, $F(x)_i>0$.* By (e),

$$
0\le F(s)_i=nF(x)_i+c-\sum_{q\in Q}k_q(s)d_q(i)\le nF(x)_i+c-2c ,
$$

because the terms for $q=j$ and $q=t$ are both equal to $c$. So $nF(x)_i\ge c>0$.

*Second, for every $q\in Q$ there are $p\in P$ and $l\in S_p\cap S_q$ with $F(x)_l=0$ at which the minimum $\kappa_p(x)$ is taken.* By (Z) some $l\in S_q$ has $F(x)_l=0$, and $l\ne i$ by the first point. If $l$ were in no $S_p$ with $p\in P$, then $F(x)_l\ge x_l>0$. So $l\in S_p$ for exactly one $p\in P$, and

$$
0=F(x)_l\ge x_l-\kappa_p(x)d_p(l)\ge0 .
$$

Hence $x_l/d_p(l)=\kappa_p(x)$.

*Third, for every $q\in Q$ some $p\in P$ has $S_p\subseteq S_q$.* Otherwise choose $l_p\in S_p\setminus S_q$ for every $p\in P$. Let $x_{l_p}=d_p(l_p)$, let $x_l=2d_p(l)$ at the other registers $l$ of $S_p$, let $x_l=1$ at the remaining registers of $U\setminus\lbrace i\rbrace$, and $x_l=0$ elsewhere. This is well defined because the $S_p$ are disjoint, and it is admissible with $\kappa_p(x)=1$. The minimum $\kappa_p(x)$ is taken only at $l_p$, which is not in $S_q$. This contradicts the second point.

*Fourth, $S_q=U$ for every $q\in Q$.* Take $p$ with $S_p\subseteq S_q$. Then $p\ne q$, since $i\in S_q\setminus S_p$, and $S_p\cap S_q=S_p\ne\varnothing$. The union of this pair is $S_q\subseteq U$, so $S_q=U$ by the choice of $U$. As the rules are reduced, $a_q$ vanishes on $U$ for every $q\in Q$.

*Conclusion of Step 1.* Take any admissible $x$, for example the one with $x=\sum_{p\in P}d_p$ on $\bigcup_{p\in P}S_p$ and 1 on the rest of $U\setminus\lbrace i\rbrace$. By the second point for $q=j$ there is $l\in S_j$, $l\ne i$, with $F(x)_l=0$. With $s=nx+c e_i$ as above,

$$
F(s)_l=nF(x)_l-\sum_{q\in Q}k_q(s)d_q(l)\le-d_t(i)d_j(l)<0 ,
$$

against (e). So the sets $S_j$ are pairwise disjoint.

*Step 2: no numerator meets a denominator.* Suppose $i\in S_t\cap\mathrm{supp}(a_j)$. Then $j\ne t$, because the rules are reduced. By Step 1 the sets $S_j$ and $S_t$ are disjoint. Let $x$ equal $d_j$ on $S_j$, 1 on $S_t\setminus\lbrace i\rbrace$ and 0 elsewhere. Then $\kappa_j(x)=1$. Also $\kappa_t(x)=0$, because $x_i=0$. Every other $S_q$ is nonempty and disjoint from $S_j\cup S_t$, so $\kappa_q(x)=0$. Hence $x$ is exact and $F(x)=x+a_j-d_j$. This is $a_j(i)>0$ at $i$ and at least 1 at every other register of $S_t$, against (Z) for $q=t$. ∎

**What cannot be weakened.** Rules are written as reactions, so $A\to B$ is $(e_B,e_A)$, and letters also denote the contents of registers.

- *All runs may end in the same state without commuting.* In $\lbrace A\to B,\ B\to C\rbrace$ the number $2A+B$ drops by 1 at each step and $A+B+C$ is constant. A run stops when $A=B=0$, so every run from $s$ ends with all tokens in $C$. The rules do not commute. From $A=1$ the formula predicts $F=(0,1,0)$, where $B\to C$ is still enabled.
- *All runs may have length $K(s)$ without commuting.* In $\lbrace A\to B,\ A\to C,\ B\to\varnothing,\ C\to\varnothing\rbrace$ the number $2A+B+C$ drops by 1 at each step and is 0 exactly when nothing is enabled. So every run has length $2A+B+C=K(s)$. The first two rules do not commute, and $F(e_A)=-e_A+e_B+e_C$ is not a state.
- *Each rule may fire equally often in all runs without commuting.* In $\lbrace A+X\to B,\ A+Y\to C,\ B\to A,\ C\to A\rbrace$ the sum $n=A+B+C$ is constant and $2X+2Y+B+C$ drops by 1 at each step, so all runs are finite. If $n=0$ nothing is enabled. If $n\ge1$, a run stops only when $B=C=0$. Then $A=n\ge1$, and so $X=Y=0$. So for $n\ge1$ the four rules fire $X$, $Y$, $B+X$ and $C+Y$ times, in terms of the initial contents. The first two rules compete for $A$ and do not commute.

What characterises commuting is the value of the counts and of the final state, not the fact that they are unique.

## 7. Proof of Theorem 5

*Every computed function has one of the forms.* By Theorem 3(b) the output is $F(s)_o=s_o+\sum_jk_j(s)(a_j(o)-d_j(o))$. In (2) separate the registers of $S_j$ into inputs and constants. This gives

$$
k_j(s)=\min\Bigl(C_j,\min_{i\in I_j}\Bigl\lfloor\frac{x_i}{m_i}\Bigr\rfloor\Bigr),
$$

where $m_i=d_j(i)$, $I_j$ is the set of inputs in $S_j$, and $C_j$ is the minimum of the quotients in (2) over the constant registers in $S_j$, with $C_j=\infty$ if there are none. The sets $I_j$ are disjoint because the $S_j$ are.

Suppose $o$ lies in no $S_j$. Then all $d_j(o)$ are 0. The rules with $I_j=\varnothing$ contribute constants $a_j(o)C_j$, and here $C_j<\infty$ because $S_j\ne\varnothing$. The rules with $a_j(o)=0$ contribute nothing. The others give the sum in (N1) with $b_j=a_j(o)$. The term $s_o$ is a constant or an input $x_o$ with $o$ in none of the $I_j$.

Suppose $o\in S_t$. Then $t$ is unique and all $a_j(o)$ are 0, by Theorem 4(a). So $f=s_o-d_t(o)k_t(s)$. Put $m=d_t(o)$. If $o$ is an input, this is (N2) with $C$ the minimum of the quotients over the constant registers of $S_t$. If $o$ holds the constant $c$, take $C$ to be the minimum of the quotients over all constant registers of $S_t$ including $o$. Then $C\le\lfloor c/m\rfloor$, and this is (N3).

*Every such function is computed.* For (N1) let the output register be the input $x_o$ if $g=x_o+c$, and a new register holding $c$ if $g=c$. For each $j$ take the rule with $a_j=b_je_o$ and $d_j=\sum_{i\in I_j}m_ie_i$. If $C_j<\infty$ add $e_{h_j}$ to $d_j$, where $h_j$ is a new register holding $C_j$. If $g=x_o+c$, add the rule $h\to o$ for a new register $h$ holding $c$. The sets $\mathrm{supp}(d_j)$ are nonempty, pairwise disjoint and do not contain $o$. By Theorem 2 the rules are distinct and commute, and Theorem 3(b) gives the value.

For (N2) and (N3) take the single rule with $a=0$ and $d=me_o+\sum_{i\in I'}m_ie_i$, and add $e_h$ for a new register $h$ holding $C$ if $C<\infty$. In (N2) $o$ is the input $x_o$. In (N3) it is a register holding $c$, and the entry $\lfloor c/m\rfloor$ does not change the minimum because $mC\le c$. ∎

**The bound.** In (N1) each minimum is at most one of the $x_i$, (N2) is at most $x_o$, and (N3) is at most $c$. This gives $f(x)\le c+B\sum_ix_i$.

**The program for $x+\lfloor x/2\rfloor$.** In $\lbrace X\to Y+Z,\ Y\to O,\ 2Z\to O\rbrace$ the number $3X+Y+Z$ drops at every step, so all runs are finite. A run stops with $X=Y=0$ and $Z\le1$. From $X=x$ it has put $x$ tokens into $O$ through $Y$ and $\lfloor x/2\rfloor$ through $Z$, whatever the schedule. The values at $x=0,1,2$ are $0,1,3$. With $p=1$, (N2) is at most $x$ and (N3) is nonincreasing, so neither can take these values. In (N1), $f(0)=0$ gives $c=0$. If $n=0$, then $f(x)$ is 0 or $x$. If $n\ge1$, then $n=1$ and $I_1=\lbrace1\rbrace$, so $g=0$. Now $f(1)=1$ forces $m_1=b_1=1$, and $f(2)\le2$. So the function has none of the forms.

## 8. Literature and what is new

- FRACTRAN: J. H. Conway, *FRACTRAN: a simple universal programming language for arithmetic*, in Open Problems in Communication and Computation, Springer, 1987, 4–26, [doi:10.1007/978-1-4612-4808-8_2](https://doi.org/10.1007/978-1-4612-4808-8_2). Its programs are priority lists of fractions, and it is universal.
- Guarded rules are the transitions of Petri nets or vector addition systems: R. M. Karp and R. E. Miller, *Parallel program schemata*, Journal of Computer and System Sciences 3 (1969), 147–195, [doi:10.1016/S0022-0000(69)80011-5](https://doi.org/10.1016/S0022-0000%2869%2980011-5). Here they are read as total maps that act as the identity when they are disabled. That transitions on disjoint sets of registers are independent is standard.
- A net in which no transition ever disables another is called persistent: L. H. Landweber and E. L. Robertson, *Properties of conflict-free and persistent Petri nets*, Journal of the ACM 25 (1978), 352–364, [doi:10.1145/322077.322079](https://doi.org/10.1145/322077.322079), and the survey J. Esparza and M. Nielsen, *Decidability issues for Petri nets*, [arXiv:2411.01592](https://arxiv.org/abs/2411.01592). For rules with different nonzero displacements, commuting asks in addition that no transition enables another. This is why each count can be read off the initial state one rule at a time, as in (1).
- Systems whose outcome does not depend on the order of processing are studied in B. Bond and L. Levine, *Abelian networks I. Foundations and examples*, SIAM Journal on Discrete Mathematics 30 (2016), 856–874, [doi:10.1137/15M1030984](https://doi.org/10.1137/15M1030984).
- Reaction programs whose output does not depend on the schedule compute exactly the semilinear functions: H.-L. Chen, D. Doty and D. Soloveichik, *Deterministic function computation with chemical reaction networks*, Natural Computing 13 (2014), 517–534, [doi:10.1007/s11047-013-9393-6](https://doi.org/10.1007/s11047-013-9393-6), [arXiv:1204.4176](https://arxiv.org/abs/1204.4176). Theorem 5 describes the much smaller class obtained when the rules commute pairwise. The cited theorem is quoted for orientation and is not used in a proof.

The content added here is the exact criterion for total maps with arbitrary guards, the converse in Theorem 4, and the class of functions in Theorem 5. The proofs are elementary and the ideas behind Theorems 2 and 3 are standard. A short literature search found no source that states these results. The search was limited, and no claim of priority is made.

## 9. Finite checks

The program [commuting-guarded-rules.py](commuting-guarded-rules.py) uses only the Python standard library and exact integer arithmetic, and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/commuting-guarded-rules.py
```

It prints one line per check and ends with `87 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs less than 10 seconds of processor time. The numbers in parentheses at the start of the lines are the numbers of the theorems.

| Statement | Range checked |
| --- | --- |
| Theorem 1 | all pairs of rules with 1 register and entries at most 9, 2 registers and entries at most 3, 3 registers and entries at most 1, compared with direct simulation |
| Lemma 1 | all ordered pairs with 1 register and entries at most 6, 2 registers and entries at most 2 |
| Theorem 2 | all pairs of reduced rules with 1 register and entries at most 8, 2 registers and entries at most 3, 3 registers and entries at most 2, with every state $d+d'-e_i$; all pairs of reduced fractions with $A,D\le14$ |
| Theorem 3(a) | all pairwise commuting families of 1 to 3 rules with 1 register and entries at most 4, or 2 registers and entries at most 2, on small states; the case of equal displacements for words up to length 6 |
| Theorem 3(b) | all such families of reduced rules with 1, 2, 3 registers and entries at most 5, 3, 1, on small states, with the least number of rounds found by complete search for 3 registers; 500 sampled programs on 3 to 8 registers |
| Theorem 4 | all programs of 1 to 3 reduced rules, repetitions allowed, with 1, 2, 3 registers and entries at most 4, 2, 1; samples of 500 non-commuting programs with 2 to 6 rules on 5 registers and 200 commuting programs on 3 to 8 registers; condition (e) is tested on finite boxes of states |
| section 6 | the three examples, all runs from all states of a small box |
| Theorem 5 | all commuting programs with at most 3 rules on 2 or 3 registers, small entries and constants; 600 sampled functions of each form with random schedules; the exclusion of $x+\lfloor x/2\rfloor$ from its values at 0, 1, 2 |
| book examples | the numerical examples of sections 38.40.2 and 38.41.2 |

For a pair of rules with entries at most $E$ the decision by simulation is exact. In a register holding $2E$ every comparison $d_i\le s_i$ and $d_i\le s_i+\delta_i$ has the same outcome as in a register holding more, so the states with entries at most $2E$ suffice. The other rows cover only the stated ranges of rules and states. The theorems are proved above for all rules, all states and any number of registers, and no proof uses the computation.
