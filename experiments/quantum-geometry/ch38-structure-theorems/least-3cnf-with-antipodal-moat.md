# The least 3-CNF with a unique solution and an antipodal moat

Section 38.29.1 of *Geometric Intuition for Quantum Computing* builds a formula of 32 three-literal clauses on six variables. It has exactly one solution, and the assignment opposite that solution is a trap for local search: every single-bit change from it falsifies more clauses. This note determines how many clauses such a formula needs for every number $n\ge4$ of variables and every depth $d$ of the trap. The answer is $n+4+dn$, and the trap of depth $d$ exists exactly when $d\le n(n-3)/2$. Uniqueness alone already needs $n+4$ clauses, so a trap of depth $d$ costs exactly $dn$ clauses more. Every size between the least and the largest possible one occurs. The proof of the lower bound $n+4$ reduces by hand to 147 small configurations; 92 of them fall to one counting argument, one to a separate argument, and the other 54 to 75 small weighted counting certificates that were found by computer, are listed in the appendix and are checked by the program. For the book's case $n=6$, $d=1$ the least size is 16, and the book's formula contains a 16-clause sub-formula with the same unique solution and the same trap. If the formula must be invariant under the cyclic shift of the six variables, as the book's formula is, the least size is 20.

## 1. The question

[Section 38.29.1](https://github.com/the-omega-institute/trureturing-books/blob/22b334f264b1183e96ff3a58799ca02dc5283899/books/quantum-geometry/en/ch38-s29-p-vs-np-quotient-homomorphism-3sat-moat-and-three-tier-ladder.md#sec-ch38-29-1) contrasts systems of XOR equations, which Gaussian elimination solves, with a formula on which local search stalls. Write a 6-bit word $w$ as bits $w_0,\dots,w_5$ and put $y_i(w)$ is bit $i$ of $w\oplus21$, indices modulo 6. The formula $\Phi_{32}$ consists of

- the 2 clauses $(y_0\lor y_2\lor y_4)$ and $(y_1\lor y_3\lor y_5)$,
- the 12 clauses $(\lnot y_i\lor y_{i+1}\lor y_{i+2})$ and $(\lnot y_i\lor y_{i+3}\lor y_{i+4})$, $i=0,\dots,5$,
- the 18 clauses $(\lnot y_i\lor\lnot y_{i+1}\lor y_{i+2})$, $(\lnot y_i\lor\lnot y_{i+2}\lor y_{i+1})$ and $(\lnot y_i\lor\lnot y_{i+3}\lor y_{i+1})$, $i=0,\dots,5$.

The section reports, and checks by evaluating all 64 words, that $w=42$ is the only word satisfying all 32 clauses, that $w=21$ satisfies 30 of them, and that each of its six neighbours $20,23,17,29,5,53$ satisfies only 29. So a search that flips one bit at a time and keeps the better word never leaves 21. The section calls the drop from 30 to 29 a moat. The 32 clauses and these scores are also recomputed in the ledger replay [`s40.py`](../ch38-s33-s41-ledgers/s40.py), which follows the restatement in §38.40. This note does not repeat that check. It asks what the example depends on.

- Are 32 clauses needed? Which clauses make the solution unique and which make the moat?
- How deep can a moat be, and what does each unit of depth cost?
- What does the symmetry of $\Phi_{32}$ under $y_i\mapsto y_{i+1}$ cost?

Theorem 1 answers the first two questions for every $n$, Theorem 3 separates uniqueness from the moat, and Proposition 5 answers the third for $n=6$.

## 2. Definitions

**Clauses and formulas.** A *clause* is a set of three literals on three distinct variables among $x_1,\dots,x_n$. A *formula* $F$ is a set of clauses, so its clauses are pairwise distinct. An assignment $v\in\lbrace0,1\rbrace^n$ *falsifies* a clause if it makes all three literals false. Let $f(v)$ be the number of clauses of $F$ that $v$ falsifies. The book counts satisfied clauses instead: the *score* of $v$ is $|F|-f(v)$. The complement of $v$ is $\bar v$, and $e_i$ is the $i$-th unit vector, so the neighbours of $v$ are the $n$ assignments $v\oplus e_i$.

**Feasible formulas.** Let $n\ge4$ and $d\ge0$ be integers. $F$ is *$(n,d)$-feasible* if

1. $F$ has exactly one satisfying assignment $w^*$, and
2. $f(\bar w^*\oplus e_i)\ge f(\bar w^*)+d$ for every $i$.

The largest $d$ for which condition 2 holds, $\min_i f(\bar w^*\oplus e_i)-f(\bar w^*)$, is the *depth* of the moat of $F$, so $F$ is $(n,d)$-feasible exactly when it has a unique solution and a moat of depth at least $d$. For $d\ge1$, condition 2 says that the antipode $\bar w^*$ of the solution scores strictly more than each of its neighbours. $M(n,d)$ is the least $|F|$ over $(n,d)$-feasible $F$, and $M(n,d)=\infty$ if there is none. $U(n)$ is the least number of clauses of a formula on $n$ variables that has exactly one satisfying assignment, with no condition on the antipode.

**Flip sets.** Fix $w^*$. An assignment $v$ is described by its *flip set* $Z(v)=\lbrace i: v_i\ne w^*_i\rbrace\subseteq[n]$. This is a bijection, $Z(w^*)=\emptyset$, $Z(\bar w^*)=[n]$, and the neighbours of $\bar w^*$ have the flip sets $[n]\setminus\lbrace i\rbrace$.

**The pair $(P,N)$ of a clause.** For a clause $C$ let $P(C)$ be the set of variables whose literal in $C$ is true at $w^*$, and $N(C)$ the set of the other variables of $C$. Thus $P\cap N=\emptyset$ and $|P|+|N|=3$. We write the clause as $(P,N)$. It *covers* the set $Z$ if $P\subseteq Z$ and $N\cap Z=\emptyset$.

**Types.** The *type* of $(P,N)$ is $|P|$. A clause of type 1, $(\lbrace i\rbrace,N)$, is a *critical clause of $i$*. A clause of type 2, $(P,\lbrace i\rbrace)$, is a *moat clause at $i$*. A clause of type 3, $(T,\emptyset)$, is a *seed*. These names follow the role each type plays below. For a formula $F$ let $t_1,t_2,a$ be the numbers of clauses of type 1, 2, 3. For $i\in[n]$ let $a_i$ be the number of seeds containing $i$ and $b_i$ the number of moat clauses at $i$.

In $\Phi_{32}$ the solution $w=42$ has $y=111111$, so $P$ is the set of positive literals and $N$ the set of negated ones. The 2 positive clauses are the seeds, the 12 clauses with one negation are the moat clauses, and the 18 clauses with two negations are critical clauses.

**Configurations.** For the proof of Theorem 3 it is convenient to forget the literals. A *configuration* on a finite set $V$ is a set of pairs $(P,N)$ of disjoint subsets of $V$ with $|P|\ge1$ and $|P|+|N|=3$ such that every nonempty $Z\subseteq V$ is covered by one of them. By Lemma 1 below, configurations on $[n]$ are exactly the formulas with the unique solution $w^*$, written in the coordinates $(P,N)$.

## 3. Results

**Theorem 1 (least size).** An $(n,d)$-feasible formula exists if and only if

$$
d\le\binom{n-1}2-1=\frac{n(n-3)}2,
$$

and then

$$
M(n,d)=n+4+dn=(d+1)n+4. \tag{1}
$$

An $(n,d)$-feasible formula has exactly $n+4+dn$ clauses if and only if it has exactly one seed $T$, exactly one critical clause of each variable, and exactly $d+[i\in T]$ moat clauses at each variable $i$. Here $[i\in T]$ is 1 if $i\in T$ and 0 otherwise.

For example, $M(4,d)=8,12,16$ for $d=0,1,2$ and no feasible formula exists for $d\ge3$. At $n=6$ the depth can be at most 9 and $M(6,d)=10+6d$. At $n=7$ the depth can be at most 14 and $M(7,3)=32$.

**Theorem 2 (all sizes).** Let $0\le d\le n(n-3)/2$ and put $D=\binom{n-1}2-d$. The sizes of $(n,d)$-feasible formulas are exactly the integers $m$ with

$$
n+4+dn\le m\le 6\binom n3+\Big\lfloor\frac{nD}3\Big\rfloor. \tag{2}
$$

For $d=0$ the upper end is $7\binom n3$, the number of all clauses that $w^*$ satisfies.

**Theorem 3 (uniqueness alone).** $U(n)=n+4$ for every $n\ge4$. Hence

$$
M(n,d)=U(n)+dn
$$

for every feasible $d$: condition 2 with $d=0$ costs no clause, and each unit of depth costs exactly $n$ clauses.

The proof of the lower bound $U(n)\ge n+4$ reduces the question by hand to 147 configurations on at most 9 variables (Section 9.3). In Section 9.4, 92 of them are excluded by a counting lemma and one by a separate argument, all by hand. The other 54 are excluded by explicit weighted counting certificates, two of them after a case split; for $C_5$ the split rests on a further hand lemma (Lemma 8). The certificates were found by computer; each has at most 23 sets, they are listed in the appendix, and the program checks every one of them. Apart from the examples in Section 9.4 they were not checked by hand.

**Proposition 5 (cyclic symmetry, $n=6$).** Let $\rho$ shift the indices, $y_i\mapsto y_{i+1}$ modulo 6. Among $(6,d)$-feasible formulas $F$ with $\rho F=F$ the least size is $14+6d$ for $0\le d\le9$, and there are none for $d\ge10$.

**Facts on $\Phi_{32}$ (checked by evaluating all 64 words).**

- $\Phi_{32}$ has 18 critical clauses, 12 moat clauses and 2 seeds, with $a_i=1$ and $b_i=2$ for all $i$. So $f(21)=2$, each neighbour of 21 has $f=3$, and the depth is $d=1$.
- The following 16 clauses of $\Phi_{32}$ form a $(6,1)$-feasible formula $\Phi_{16}$: the seed $(y_0\lor y_2\lor y_4)$; the moat clauses $(\lnot y_0\lor y_1\lor y_2)$, $(\lnot y_0\lor y_3\lor y_4)$, $(\lnot y_1\lor y_2\lor y_3)$, $(\lnot y_2\lor y_3\lor y_4)$, $(\lnot y_2\lor y_5\lor y_0)$, $(\lnot y_3\lor y_4\lor y_5)$, $(\lnot y_4\lor y_5\lor y_0)$, $(\lnot y_4\lor y_1\lor y_2)$, $(\lnot y_5\lor y_0\lor y_1)$; and the critical clauses $(\lnot y_i\lor\lnot y_{i+1}\lor y_{i+2})$ for $i=0,\dots,4$ and $(\lnot y_0\lor\lnot y_2\lor y_1)$. In $\Phi_{16}$ only 42 scores $16/16$, the word 21 scores $15/16$, and its six neighbours score $14/16$. It has the form of the equality case of Theorem 1, with the seed $\lbrace0,2,4\rbrace$.
- The 2 seeds, the 12 moat clauses and the 6 clauses $(\lnot y_i\lor\lnot y_{i+3}\lor y_{i+1})$ form a $\rho$-invariant $(6,1)$-feasible formula $\Phi_{20}$. Only 42 scores $20/20$, the word 21 scores $18/20$, and its neighbours score $17/20$.

## 4. What this says about §38.29.1

- **Half of the clauses suffice.** The behaviour that §38.29.1 demonstrates, a unique solution 42 and a depth-1 moat around 21, needs exactly $M(6,1)=16$ clauses. The sub-formula $\Phi_{16}$ has it, with the scores 16, 15 and 14 in place of 32, 30 and 29.
- **What uniqueness and the moat each cost.** Ten clauses are needed and enough for uniqueness alone (Theorem 3), and the moat of depth 1 adds six. The moat is decided by the seeds and the moat clauses alone: by Lemma 2 below the depth is the least value of $b_i-a_i$, the number of moat clauses at $i$ minus the number of seeds through $i$, and the critical clauses do not enter. The moat clauses also help to make the solution unique. In $\Phi_{32}$ the two seeds give $a_i=1$, so depth 1 needs $b_i\ge2$ at every variable, which explains the 12 moat clauses.
- **The cost of symmetry.** $\Phi_{32}$ is invariant under $y_i\mapsto y_{i+1}$. With this symmetry the least size at depth 1 is 20 (Proposition 5), and $\Phi_{32}$ contains such a formula, $\Phi_{20}$. So the symmetry costs 4 clauses, and 12 of the 18 two-negation clauses of $\Phi_{32}$ can be removed without losing uniqueness, symmetry or the moat. With 32 symmetric clauses the depth 3 is possible ($14+6\cdot3=32$).
- **XOR planting is free.** The section plants its target by the XOR offset 21, following §38.25.1. Every formula can be transported in this way: by Lemma 1 the counts $f$ depend only on the pairs $(P,N)$ and the flip sets, so replacing $x$ by $x\oplus w^*\oplus t$ gives a formula with unique solution $t$ and the same scores at the corresponding words.
- **No hardness is measured.** The results count clauses. They say nothing about the running time of local search or of any other algorithm on families of formulas, and nothing about P versus NP, which the section treats as open.

## 5. Normalisation

**Lemma 1.** Fix $w^*$.

- (i) $C\mapsto(P(C),N(C))$ is a bijection from clauses onto ordered pairs of disjoint subsets of $[n]$ with $|P|+|N|=3$.
- (ii) An assignment $v$ falsifies $C$ if and only if $(P(C),N(C))$ covers $Z(v)$.
- (iii) $w^*$ satisfies $C$ if and only if $P(C)\ne\emptyset$.

Consequently $F$ has $w^*$ as its only satisfying assignment if and only if

- (U1) $P(C)\ne\emptyset$ for every $C\in F$, and
- (U2) every nonempty $Z\subseteq[n]$ is covered by some clause of $F$.

*Proof.* (i) Given $(P,N)$, the literal on $x_i$ for $i\in P$ is the one true at $w^*$, and for $i\in N$ the one false at $w^*$. This inverts the map. (ii) $v$ falsifies $C$ if and only if each literal of $C$ is false at $v$. For $i\in P$ the literal is true at $w^*$, so it is false at $v$ exactly when $v_i\ne w^*_i$, that is $i\in Z(v)$. For $i\in N$ the literal is false at $w^*$, so it is false at $v$ exactly when $v_i=w^*_i$, that is $i\notin Z(v)$. (iii) is (ii) with $Z=\emptyset$, which is covered exactly when $P=\emptyset$. The consequence: $w^*$ satisfies $F$ by (iii) if (U1) holds, and every $v\ne w^*$ falsifies some clause by (ii) if (U2) holds; conversely both conditions are necessary. $\square$

**Lemma 2.** For every clause $(P,N)$ that $w^*$ satisfies, that is, with $P\ne\emptyset$, and every $i\in[n]$:

- (a) it covers $\lbrace i\rbrace$ if and only if $P=\lbrace i\rbrace$;
- (b) it covers $[n]$ if and only if it is a seed;
- (c) it covers $[n]\setminus\lbrace i\rbrace$ if and only if it is a seed with $i\notin P$, or $N=\lbrace i\rbrace$.

Consequently

$$
f(\bar w^*)=a,\qquad f(\bar w^*\oplus e_i)=a-a_i+b_i, \tag{3}
$$

and condition 2 of feasibility is equivalent to

$$
b_i-a_i\ge d\qquad(i\in[n]). \tag{4}
$$

*Proof.* (a) $\emptyset\ne P\subseteq\lbrace i\rbrace$ forces $P=\lbrace i\rbrace$, and then $N\cap\lbrace i\rbrace=\emptyset$ holds. (b) $N\cap[n]=\emptyset$ forces $N=\emptyset$. (c) We need $P\subseteq[n]\setminus\lbrace i\rbrace$ and $N\subseteq\lbrace i\rbrace$. So either $N=\emptyset$, a seed avoiding $i$, or $N=\lbrace i\rbrace$, and then $|P|=2$ and $i\notin P$ hold automatically. A critical clause has $|N|=2$ and covers no such set. Formula (3) follows by counting with Lemma 1(ii), and (4) is condition 2 rewritten with (3). $\square$

In the book's language, the antipode 21 falsifies exactly the seeds, and its neighbour that differs in bit $i$ falsifies the seeds avoiding $i$ and the moat clauses at $i$. The critical clauses are invisible to the moat. They matter only for uniqueness.

## 6. Proof of Theorem 1

**Lower bound.** Let $F$ be $(n,d)$-feasible.

- By (U2) and Lemma 2(a), each singleton $\lbrace i\rbrace$ is covered by a critical clause of $i$. Critical clauses of different variables are different, so $t_1\ge n$.
- By (U2) and Lemma 2(b), $a\ge1$.
- Every moat clause has $|N|=1$ and every seed has $|P|=3$, so $\sum_ib_i=t_2$ and $\sum_ia_i=3a$. Summing (4) over $i$ gives $t_2\ge3a+dn$.

Hence

$$
|F|=t_1+t_2+a\ge n+(3a+dn)+a=n+4a+dn\ge n+4+dn. \tag{5}
$$

Equality throughout (5) holds if and only if $t_1=n$, $a=1$ and $t_2=3a+dn$. The last condition means equality in every instance of (4), that is $b_i=a_i+d=d+[i\in T]$ for the unique seed $T$. Since each variable needs a critical clause, $t_1=n$ means exactly one critical clause per variable. This proves the description of the formulas of least size.

**The depth is bounded.** Let $T$ be a seed and $i\in T$. A moat clause at $i$ is $(P,\lbrace i\rbrace)$ with $P$ a 2-subset of $[n]\setminus\lbrace i\rbrace$, and clauses are distinct, so $b_i\le\binom{n-1}2$. By (4), $b_i\ge a_i+d\ge1+d$. Hence $d\le\binom{n-1}2-1$.

**Construction.** Let $0\le d\le\binom{n-1}2-1$ and $T=\lbrace1,2,3\rbrace$. The formula $F_{n,d}$ consists of

- the critical clauses $C_t=(\lbrace t\rbrace,T\setminus\lbrace t\rbrace)$ for $t\in T$ and $C_i=(\lbrace i\rbrace,\lbrace1,2\rbrace)$ for $4\le i\le n$;
- the seed $S=(T,\emptyset)$;
- the moat clauses $E_t=(T\setminus\lbrace t\rbrace,\lbrace t\rbrace)$ for $t\in T$;
- for each $i\in[n]$ a set $X_i$ of $d$ further moat clauses at $i$, different from $E_i$ when $i\in T$.

There are $\binom{n-1}2$ moat clauses at $i$, so the sets $X_i$ exist exactly because $d\le\binom{n-1}2-1$. All pairs listed are different, so by Lemma 1(i) they are $n+1+3+dn$ distinct clauses on three distinct variables. Every $P$ is nonempty, so (U1) holds. For (U2) let $Z\ne\emptyset$:

- if $T\subseteq Z$, the seed $S$ covers $Z$;
- if $T\setminus Z=\lbrace t\rbrace$, then $E_t$ covers $Z$, because $T\setminus\lbrace t\rbrace\subseteq Z$ and $t\notin Z$;
- if $Z\cap T=\lbrace t\rbrace$, then $C_t$ covers $Z$;
- if $Z\cap T=\emptyset$, then $Z$ contains some $i\ge4$, and $C_i$ covers $Z$ because $1,2\notin Z$.

Finally $a_i=[i\in T]$ and $b_i=[i\in T]+d$, so (4) holds with equality, and the depth is exactly $d$. With Lemma 1, $F_{n,d}$ is an $(n,d)$-feasible formula for every choice of $w^*$. $\square$

## 7. Proof of Theorem 2

**Upper bound.** There are $n\binom{n-1}2$ critical clauses in all, one for each $i$ and each 2-set $N\not\ni i$, and the same number of moat clauses. As $n\binom{n-1}2=3\binom n3$, this gives $t_1+t_2\le6\binom n3$. The seeds are distinct 3-sets whose degrees satisfy $a_i\le b_i-d\le\binom{n-1}2-d=D$ by (4). So $3a=\sum_ia_i\le nD$ and $a\le\lfloor nD/3\rfloor$.

**Lemma 3 (almost regular triple systems).** For each $0\le q\le\binom n3$ there is a family of $q$ distinct 3-subsets of $[n]$ whose degrees differ pairwise by at most 1.

*Proof.* Among all families of $q$ distinct 3-sets choose $\mathcal S$ with the least value of $\sum_x\deg(x)^2$. Suppose $\deg x\ge\deg y+2$. Let $L_x$ be the set of 2-sets $\pi\subseteq[n]\setminus\lbrace x,y\rbrace$ with $\pi\cup\lbrace x\rbrace\in\mathcal S$, and define $L_y$ in the same way. Triples containing both $x$ and $y$ add equally to both degrees, so $|L_x|-|L_y|=\deg x-\deg y>0$. Pick $\pi\in L_x\setminus L_y$ and replace $\pi\cup\lbrace x\rbrace$ by $\pi\cup\lbrace y\rbrace$, which is not in $\mathcal S$. The new family has $q$ members, $\deg x$ drops by 1 and $\deg y$ rises by 1, so $\sum\deg^2$ changes by $2(\deg y-\deg x)+2\le-2$. This contradicts the choice of $\mathcal S$. $\square$

**Every size occurs.** Put $q^*=\lfloor nD/3\rfloor$. Since $1\le D\le\binom{n-1}2$ and $n\ge4$, we have $1\le q^*\le\binom n3$. By Lemma 3 there is a family $\mathcal S^*$ of $q^*$ triples with degrees differing by at most 1. Its largest degree is $\lceil3q^*/n\rceil$, which is at most $D$ because $3q^*/n\le D$ and $D$ is an integer. Relabel the variables so that $T=\lbrace1,2,3\rbrace\in\mathcal S^*$. Start from $F_{n,d}$ and add clauses one at a time:

1. all missing critical clauses;
2. all missing moat clauses;
3. the seeds of $\mathcal S^*\setminus\lbrace T\rbrace$.

After each addition the formula is still feasible. (U1) holds for each new clause, and (U2) is preserved because adding clauses only enlarges what is covered. In steps 1 and 2 the $a_i$ do not change and the $b_i$ do not decrease, so (4) is preserved. In step 3 every $b_i$ equals $\binom{n-1}2$ and every $a_i$ is at most $D$, so $b_i-a_i\ge d$. The sizes therefore run through every integer from $n+4+dn$ to $6\binom n3+q^*$. $\square$

## 8. The book's formula and cyclic symmetry

The facts on $\Phi_{32}$, $\Phi_{16}$ and $\Phi_{20}$ in Section 3 are finite statements about formulas on six variables. They are verified by evaluating all 64 words, and by Lemma 2 they can also be read off the type counts. For example $\Phi_{16}$ has one seed $\lbrace0,2,4\rbrace$, one critical clause per variable, and $b_i=1+[i\in\lbrace0,2,4\rbrace]$, which is the equality case of Theorem 1 with $d=1$. The program also checks that no clause of $\Phi_{16}$ can be removed, as Theorem 1 predicts.

*Proof of Proposition 5.* Let $\rho F=F$. Then $\rho$ maps the unique solution to a solution, so the solution is fixed by $\rho$ and is $y=000000$ or $y=111111$. Complementing all variables commutes with $\rho$, so we may take $w^*$ with $y=111111$, as in the book. In the coordinates of Section 2, $\rho$ acts on pairs $(P,N)$ by shifting both sets, and $F$ is a union of $\rho$-orbits.

*Seed orbits.* A 3-set fixed by a nontrivial power $\rho^r$ is a union of cosets of the subgroup generated by $r$ in $\mathbb Z/6$. Cosets of $\lbrace0,3\rbrace$ have 2 elements and cannot fill a 3-set, and the cosets of $\lbrace0,2,4\rbrace$ are $\lbrace0,2,4\rbrace$ and $\lbrace1,3,5\rbrace$. So the seed orbits are $\lbrace\lbrace0,2,4\rbrace,\lbrace1,3,5\rbrace\rbrace$ of size 2 and three orbits of size 6. A nonempty invariant set of seeds has $a\ge2$, and by (5) $|F|\ge n+4a+dn\ge6+8+6d$.

*Moat orbits.* A moat clause $(P,\lbrace i\rbrace)$ is moved by every nontrivial shift, because the shift moves $i$. So each orbit of moat clauses has 6 elements, exactly one with $N=\lbrace i\rbrace$ for each $i$, and there are $6\binom52/6=10$ such orbits. Hence $b_i=\beta$, the number of moat orbits in $F$, for every $i$. By invariance all $a_i$ are equal and at least 1, so (4) gives $d\le\beta-1\le9$.

*Construction.* For $0\le d\le9$ take the critical orbit $O_1=\lbrace(\lbrace j\rbrace,\lbrace j-1,j+1\rbrace)\rbrace$, which in the book's notation is the six clauses $(\lnot y_{j-1}\lor\lnot y_{j+1}\lor y_j)$, the two seeds $\lbrace0,2,4\rbrace,\lbrace1,3,5\rbrace$, the moat orbit $R_1=\lbrace(\lbrace i+1,i+2\rbrace,\lbrace i\rbrace)\rbrace$ and $d$ further moat orbits. For (U2) let $Z\ne\emptyset$.

- If $Z=\mathbb Z/6$, a seed covers it.
- If $Z$ has an element $j$ with $j-1,j+1\notin Z$, then $(\lbrace j\rbrace,\lbrace j-1,j+1\rbrace)$ covers it.
- Otherwise $Z\ne\mathbb Z/6$ is a union of cyclic runs of length at least 2. Some run $\lbrace i+1,\dots,i+r\rbrace$, $r\ge2$, has $i\notin Z$, and $(\lbrace i+1,i+2\rbrace,\lbrace i\rbrace)$ covers $Z$.

Here $a_i=1$ and $b_i=1+d$, so the depth is $d$, and the size is $6+2+6(1+d)=14+6d$. $\square$

The formula $\Phi_{20}$ of Section 3 uses another critical orbit, $(\lnot y_i\lor\lnot y_{i+3}\lor y_{i+1})$, both seeds and both moat orbits of $\Phi_{32}$. It has $a_i=1$, $b_i=2$ and depth 1, and it is not of the form used in the construction.

## 9. Proof of Theorem 3

$U(n)\le n+4$ by Theorem 1 with $d=0$. For the lower bound we work with configurations (Section 2). Write $t_1=n+e$. Then $e\ge0$, by Lemma 2(a).

### 9.1 Cases for at most $n+3$ clauses

Suppose a configuration $F$ on $[n]$ has $|F|=t_1+t_2+a\le n+3$, that is $e+t_2+a\le3$, with $a\ge1$ by Lemma 2(b). Let $R$ be the intersection of all seeds. For $i\in R$ the set $[n]\setminus\lbrace i\rbrace$ contains no seed, so by Lemma 2(c) it is covered only by a moat clause at $i$. Different $i$ need different moat clauses, so $t_2\ge|R|$.

- $a=1$: then $|R|=3$ and $t_2\ge3$, so $|F|\ge n+4$. Impossible.
- $a\ge4$: impossible.
- $a=2$, seeds $T_1,T_2$ with $R=T_1\cap T_2$:
  - $|R|=2$ forces $t_2\ge2$. Impossible.
  - $|R|=1$, say $R=\lbrace p\rbrace$: then $t_2=1$, $e=0$, and the moat clause is $(Q,\lbrace p\rbrace)$. **Case A.**
  - $R=\emptyset$: then $e+t_2\le1$. **Case B0** ($e=t_2=0$), **case B1** ($e=1$, $t_2=0$), **case B2** ($e=0$, $t_2=1$).
- $a=3$: then $e=t_2=0$, hence $R=\emptyset$. **Case C**: three distinct seeds with empty common intersection.

### 9.2 Elimination of a variable

Call $o\in V$ *eligible* in a configuration $F$ on $V$ if

- (E1) $o$ lies in no seed and in no moat clause, neither in $P$ nor in $N$, and
- (E2) $o$ has exactly one critical clause, $(\lbrace o\rbrace,\lbrace\alpha,\beta\rbrace)$.

**Lemma 4.** Let $o$ be eligible in a configuration $F$ on $V$. The following set $F'$ is a configuration on $V'=V\setminus\lbrace o\rbrace$:

- delete $(\lbrace o\rbrace,\lbrace\alpha,\beta\rbrace)$;
- delete every critical clause $(\lbrace k\rbrace,\lbrace o,z\rbrace)$ with $k\in\lbrace\alpha,\beta\rbrace$;
- replace every critical clause $(\lbrace k\rbrace,\lbrace o,z\rbrace)$ with $k\notin\lbrace\alpha,\beta\rbrace$ by $(\lbrace k\rbrace,\lbrace\alpha,\beta\rbrace)$, merging duplicates;
- keep all other clauses.

$F'$ has the same seeds and moat clauses as $F$, and $|F'|\le|F|-1$.

In literals: if $\ell_j$ denotes the literal on $x_j$ that is true at $w^*$, the clause of $o$ is $(\ell_o\lor\lnot\ell_\alpha\lor\lnot\ell_\beta)$, and $(\ell_k\lor\lnot\ell_o\lor\lnot\ell_z)$ is replaced by $(\ell_k\lor\lnot\ell_\alpha\lor\lnot\ell_\beta)$. This is not a consequence of $F$; the lemma says only that uniqueness survives.

*Proof.* The new clauses are legitimate: $k\ne o$, $k\notin\lbrace\alpha,\beta\rbrace$ and $o\notin\lbrace\alpha,\beta\rbrace$. By (E1) and (E2) the only clauses of $F$ that mention $o$ are $(\lbrace o\rbrace,\lbrace\alpha,\beta\rbrace)$ and critical clauses with $o\in N$, so $F'$ lives on $V'$, and every $P$ in $F'$ is nonempty. The count $|F'|\le|F|-1$ holds because the clause of $o$ is deleted and the others are kept, deleted or replaced one for one.

Suppose $\emptyset\ne Z'\subseteq V'$ is covered by no clause of $F'$. Put $Z=Z'\cup\lbrace o\rbrace$ if $\lbrace\alpha,\beta\rbrace\cap Z'\ne\emptyset$, and $Z=Z'$ otherwise. We show that no clause of $F$ covers the nonempty set $Z$, contradicting that $F$ is a configuration.

- *Seeds and moat clauses* do not involve $o$. They cover $Z$ exactly when they cover $Z'$, and they belong to $F'$.
- *The clause $(\lbrace o\rbrace,\lbrace\alpha,\beta\rbrace)$* covers $Z$ only if $o\in Z$ and $\alpha,\beta\notin Z$. But $o\in Z$ happens only when $Z$ contains $\alpha$ or $\beta$.
- *A critical clause $(\lbrace k\rbrace,N)$ with $o\notin N$* belongs to $F'$, and since $k\ne o$ it covers $Z$ exactly when it covers $Z'$.
- *A critical clause $(\lbrace k\rbrace,\lbrace o,z\rbrace)$* covers $Z$ only if $k\in Z$, so $k\in Z'$. If $k\in\lbrace\alpha,\beta\rbrace$, then $\lbrace\alpha,\beta\rbrace\cap Z'\ne\emptyset$, so $o\in Z$ and the clause does not cover $Z$. If $k\notin\lbrace\alpha,\beta\rbrace$, then $(\lbrace k\rbrace,\lbrace\alpha,\beta\rbrace)\in F'$ does not cover $Z'\ni k$, so $\lbrace\alpha,\beta\rbrace\cap Z'\ne\emptyset$. Again $o\in Z$, and the clause does not cover $Z$. $\square$

### 9.3 Reduction to at most nine variables

Let $F$ be a configuration on $[n]$ with $|F|\le n+3$. Apply Lemma 4 as long as an eligible variable exists. Each step removes one variable and at least one clause, keeps the seeds and the moat clauses, and does not increase $e=t_1-|V|$, since $t_1$ drops by at least 1. So every intermediate configuration again has at most $|V|+3$ clauses and belongs to the same case of Section 9.1, except that B1 may turn into B0 when $e$ drops to 0. Seed variables are never eliminated, so the process stops at a configuration $F^\circ$ on a set $V^\circ$ in which every variable lies in a seed or a moat clause or has at least two critical clauses. Since $t_1=|V^\circ|+e$ and each variable has at least one critical clause, at most $e\le1$ variables are of the last kind, and only in case B1. After relabelling, $F^\circ$ is one of the following rows. In every row the critical clauses are free: one per variable, except in B1, where every variable has at least one and there are at most $|V^\circ|+1$ in all.

| case | seeds | moat clause | $V^\circ$ | rows |
| --- | --- | --- | --- | ---: |
| A | $\lbrace0,1,2\rbrace$, $\lbrace0,3,4\rbrace$ | $(Q,\lbrace0\rbrace)$ | $\lbrace0,\dots,4\rbrace\cup Q$, 5 to 7 variables | 11 placements of $Q$ |
| B0 | $\lbrace0,1,2\rbrace$, $\lbrace3,4,5\rbrace$ | none | $\lbrace0,\dots,5\rbrace$ | 1 |
| B1 | $\lbrace0,1,2\rbrace$, $\lbrace3,4,5\rbrace$ | none | $\lbrace0,\dots,5\rbrace$ or $\lbrace0,\dots,6\rbrace$ | 2 |
| B2 | $\lbrace0,1,2\rbrace$, $\lbrace3,4,5\rbrace$ | $(Q,\lbrace i\rbrace)$ | $\lbrace0,\dots,5\rbrace\cup Q\cup\lbrace i\rbrace$, 6 to 9 variables | 126 placements |
| C | three triples with empty common intersection | none | union of the seeds, 5 to 9 variables | 7 classes |

The 11 placements in case A are the 2-sets $Q\subseteq\lbrace1,2,\dots\rbrace$ with $\lbrace0,\dots,4\rbrace\cup Q$ an initial segment: 6 inside $\lbrace1,\dots,4\rbrace$, 4 of the form $\lbrace q,5\rbrace$, and $\lbrace5,6\rbrace$. The 126 placements in case B2 are the 3-sets $S=Q\cup\lbrace i\rbrace$ with $\lbrace0,\dots,5\rbrace\cup S$ an initial segment, $20+15+6+1$ of them, each with 3 choices of $i$. A family of three distinct triples with empty common intersection is determined up to relabelling by the sizes of its six Venn regions, up to permuting the triples. This gives seven classes:

$$
C_0=\lbrace012,013,234\rbrace,\ C_1=\lbrace012,013,245\rbrace,\ C_2=\lbrace012,013,456\rbrace,\ C_3=\lbrace012,034,135\rbrace,
$$

$$
C_4=\lbrace012,034,156\rbrace,\ C_5=\lbrace012,034,567\rbrace,\ C_6=\lbrace012,345,678\rbrace .
$$

**Base claim.** None of these 147 rows can be completed by critical clauses to a configuration.

Given the base claim, no configuration has at most $n+3$ clauses, so $U(n)\ge n+4$. $\square$

### 9.4 The base claim

Consider first a row with $e=0$, that is, every row except the two rows B1. Each vertex $v$ then has exactly one critical clause $(\lbrace v\rbrace,N_v)$. Call a nonempty set $Z\subseteq V$ *open* if no seed and no moat clause of the row covers it, and say that $v$ *serves* $Z$ if $v\in Z$ and $N_v\cap Z=\emptyset$, that is, if $(\lbrace v\rbrace,N_v)$ covers $Z$. A *completion* of the row is a choice of the sets $N_v$ such that every open set is served. In the rows B1 every vertex has at least one critical clause and there are at most $|V|+1$ of them.

**Lemma 6 (pairs).** Let $X\subseteq V$ be a 2-set such that $V\setminus X$ is open. Every critical clause that covers $V\setminus X$ is of the form $(\lbrace v\rbrace,X)$. Consequently, if more than $|V|+e$ such sets $X$ exist, the row has no completion.

*Proof.* $(\lbrace v\rbrace,N)$ covers $V\setminus X$ if and only if $v\notin X$ and $N\subseteq X$, and $|N|=2$ forces $N=X$. Different sets $X$ therefore need different critical clauses, and a completion has at most $|V|+e$ of them. $\square$

The count of the sets $X$ is easy in every case.

- *Case A.* $V\setminus X$ contains no seed if and only if $0\in X$, or $X$ meets both $\lbrace1,2\rbrace$ and $\lbrace3,4\rbrace$. The moat clause $(Q,\lbrace0\rbrace)$ covers $V\setminus X$ if and only if $0\in X$ and $X\cap Q=\emptyset$. What remains are the 4 sets $\lbrace a,b\rbrace$ with $a\in\lbrace1,2\rbrace$, $b\in\lbrace3,4\rbrace$ and the 2 sets $\lbrace0,q\rbrace$ with $q\in Q$: 6 sets in every row. This excludes the 6 rows with $|V|=5$.
- *Cases B0 and B1.* $V\setminus X$ contains no seed if and only if $X$ meets both seeds, which gives 9 sets. As $9>6$, $9>6+1$ and $9>7+1$, all three rows are excluded.
- *Case B2.* Of the same 9 sets, the moat clause $(Q,\lbrace i\rbrace)$ removes those with $i\in X$ and $X\cap Q=\emptyset$. If $i$ is a new vertex ($i\ge6$), it removes none, and 9 sets remain. If $i$ lies in a seed and $T'$ is the other seed, it removes the sets $\lbrace i,y\rbrace$ with $y\in T'\setminus Q$, and $6+|Q\cap T'|$ remain. So Lemma 6 excludes the 54 rows with $|V|=6$ in which $Q\cup\lbrace i\rbrace$ is not a seed, and the $15+12$ rows with $|V|=7,8$ in which $i$ is new: 81 rows. In the other rows with $|V|=7,8$ the vertex $i$ is old and $Q$ contains a new vertex, so at most $7\le|V|$ sets remain, and in the three rows with $|V|=9$ the vertex $i$ is new and $9=|V|$ sets remain.
- *Case C.* $V\setminus X$ contains no seed if and only if $X$ meets all three seeds. For $C_0$ these $X$ are the complements of the 7 three-subsets of $\lbrace0,\dots,4\rbrace$ that are not seeds, and $7>5$. For $C_1$ they are $02,04,05,12,14,15,23$, and $7>6$.

So Lemma 6 excludes $6+1+2+81+2=92$ rows. The 55 rows that remain are the four rows of case A with $Q=\lbrace q,5\rbrace$, the row of case A with $Q=\lbrace5,6\rbrace$, 45 rows of case B2, and $C_2,\dots,C_6$. All of them have $e=0$.

**Lemma 7 (counting).** Let a row with $e=0$ be given, for each vertex $v$ a set $\mathcal N_v$ of admissible 2-sets $N\not\ni v$, and positive weights $w_Z$ on a family $\mathcal Z$ of open sets. Put

$$
\operatorname{cap}(v)=\max_{N\in\mathcal N_v}\ \sum\lbrace w_Z : Z\in\mathcal Z,\ v\in Z,\ N\cap Z=\emptyset\rbrace .
$$

If $\sum_{Z\in\mathcal Z}w_Z>\sum_v\operatorname{cap}(v)$, the row has no completion with $N_v\in\mathcal N_v$ for all $v$.

*Proof.* In such a completion every $Z\in\mathcal Z$ is served by at least one vertex, so $\sum_Zw_Z$ is at most the sum over $v$ of the weight of the sets that $v$ serves, and that is at most $\sum_v\operatorname{cap}(v)$. $\square$

We call such a weighted family a *certificate*; unless stated otherwise, $\mathcal N_v$ consists of all 2-subsets of $V\setminus\lbrace v\rbrace$. The appendix gives a certificate for each of the 52 rows other than the row A with $Q=\lbrace5,6\rbrace$, $C_5$ and $C_6$. Each has at most 23 sets and weights 1 or 2, and the appendix lists its total weight and its capacity $\sum_v\operatorname{cap}(v)$. The certificates were found by a computer search; the program with this note recomputes the open sets and the capacities from the definitions and confirms every inequality. Two of them are small enough to check here. A set is written by its elements, so $0135$ means $\lbrace0,1,3,5\rbrace$.

- *Case A, $Q=\lbrace1,5\rbrace$.* The 12 sets $12, 013, 023, 014, 024, 34, 1234, 0135, 0235, 0145, 0245, 2345$, each of weight 1, are open, and the capacities of the vertices $0,\dots,5$ are $2,2,2,2,2,1$. So $12>11$.
- *$C_3=\lbrace012,034,135\rbrace$.* The 7 sets $013, 1234, 125, 0235, 0145, 0245, 345$ are open, and no vertex serves two of them. For instance, vertex 0 lies in $013$, $0235$, $0145$, $0245$, and serving them needs $N_0$ inside $\lbrace2,4,5\rbrace$, $\lbrace1,4\rbrace$, $\lbrace2,3\rbrace$ and $\lbrace1,3\rbrace$ respectively. Any two of these meet in at most one point, so $N_0$ fits into at most one of them. So $7>6$.

**The row A with $Q=\lbrace5,6\rbrace$** (seeds $012$, $034$, moat clause $(\lbrace5,6\rbrace,\lbrace0\rbrace)$, $|V|=7$). Split according to $N_5$, one of the 15 two-subsets of $\lbrace0,1,2,3,4,6\rbrace$. For each choice the appendix gives a certificate for Lemma 7 with $\mathcal N_5=\lbrace N_5\rbrace$. These families need the split: with $N_5$ free, none of them exceeds its capacity.

**The row $C_5=\lbrace012,034,567\rbrace$** ($|V|=8$). Let $G$ be the directed graph on $V$ with an arc $v\to u$ for each $u\in N_v$, so that every vertex has out-degree 2, and call $Y\subseteq V$ *closed* if every vertex of $Y$ has an out-neighbour in $Y$. A closed set is served by no vertex, and $C_5$ has no moat clauses, so in a completion every nonempty closed set contains a seed. Put $A=\lbrace1,2,3,4\rbrace$ and $T=\lbrace5,6,7\rbrace$. A set that avoids 0 and contains at most two elements of $T$ contains no seed.

**Lemma 8.** In a completion of $C_5$ the vertices of $T$ can be relabelled, which preserves the seeds, so that $N_s\cap T\subseteq\lbrace\sigma(s)\rbrace$ for each $s\in T$, where $\sigma(5)=6$, $\sigma(6)=7$, $\sigma(7)=5$.

*Proof.* Let $D'$ be the directed graph on $T$ with an arc $s\to s'$ whenever $G$ has a path from $s$ to $s'$ whose interior vertices all lie in $A$. A path of length 1, that is $s'\in N_s$, counts.

- $D'$ has no loop: a path from $s$ back to $s$ through $A$ is a closed walk, and its vertex set is a closed subset of $A\cup\lbrace s\rbrace$, which contains no seed.
- $D'$ has no 2-cycle: the two paths would form a closed walk inside $A\cup\lbrace s,s'\rbrace$, which contains no seed.
- Every $s\in T$ has an out-neighbour in $D'$. Let $Z$ consist of $s$ and the vertices of $A$ that can be reached from $s$ by a path all of whose vertices after $s$ lie in $A$. The set $Z$ contains no seed, so it is not closed, and some $v\in Z$ has $N_v\cap Z=\emptyset$. Every out-neighbour of $v$ in $A$ lies in $Z$ by construction, and $s\in Z$, so $N_v\subseteq\lbrace0\rbrace\cup(T\setminus\lbrace s\rbrace)$. As $|N_v|=2$, $N_v$ contains some $s'\in T\setminus\lbrace s\rbrace$, and the path from $s$ to $v$ followed by the arc $v\to s'$ gives the arc $s\to s'$ of $D'$.

A directed graph on three vertices without loops and 2-cycles has at most three arcs, one for each pair, and if every vertex has out-degree at least 1 it is a directed triangle. Relabel $T$ so that this triangle is $5\to6\to7\to5$. An element $s'\in N_s\cap T$ gives the arc $s\to s'$ of $D'$, so $s'=\sigma(s)$. $\square$

Take $\mathcal N_v$ to be the 2-sets allowed by Lemma 8: all 2-subsets of $V\setminus\lbrace v\rbrace$ for $v\notin T$, and for $s\in T$ those that do not contain the element of $T\setminus\lbrace s,\sigma(s)\rbrace$. The permutations $(1\thinspace 2)$, $(3\thinspace 4)$, $(1\thinspace 3)(2\thinspace 4)$ and $(5\thinspace 6\thinspace 7)$ preserve the seeds and commute with $\sigma$, so they map completions that satisfy Lemma 8 to completions that satisfy Lemma 8. Under the group they generate, every choice of $N_0$ lies in the orbit of $\lbrace1,3\rbrace$, $\lbrace1,2\rbrace$, $\lbrace1,5\rbrace$ or $\lbrace5,6\rbrace$: the four pairs that meet both $\lbrace1,2\rbrace$ and $\lbrace3,4\rbrace$, the pairs $12$ and $34$, the 12 pairs with one element in $A$ and one in $T$, and the 3 pairs inside $T$. If $N_0=\lbrace1,3\rbrace$, the permutation $(5\thinspace 6\thinspace 7)$ still fixes everything chosen so far, and $N_2$ either meets $\lbrace1,3\rbrace$ (11 choices) or lies in the $(5\thinspace 6\thinspace 7)$-orbit of $\lbrace0,4\rbrace$, $\lbrace0,5\rbrace$, $\lbrace4,5\rbrace$ or $\lbrace5,6\rbrace$ (10 choices). This gives eight branches, and the appendix gives a certificate for Lemma 7 in each branch, with $\mathcal N_v$ restricted by Lemma 8 and by the branch. The smallest is for $N_0=\lbrace5,6\rbrace$: the 9 sets $06, 1256, 3456, 01357, 02457, 123457, 02367, 01467, 123467$ of weight 1 have the capacities $0,1,1,1,1,1,2,1$, and $9>8$. These families need the branch: under Lemma 8 alone, without the branch, none of the eight exceeds its capacity.

**The row $C_6=\lbrace012,345,678\rbrace$** ($V=T_1\sqcup T_2\sqcup T_3$). A *transversal* is a set $S$ with one element in each $T_s$. There are 27, and for each the set $V\setminus S$ contains no seed. So $V\setminus S$ is served: some $v\notin S$ has $N_v\subseteq S$. Say that $v$ *serves the transversal* $S$. If $N_v$ lies inside one triple, $v$ serves nothing. If $N_v=\lbrace p,q\rbrace$ with $p,q$ in different triples, the transversals containing $N_v$ are 3, and $v$ lies outside all of them if $v$ is in the triple of $p$ or of $q$, and outside 2 of them otherwise. So each $v$ serves at most 3 transversals, and exactly 3 if and only if $N_v=\lbrace\sigma(v),\varepsilon(v)\rbrace$ with $\sigma(v)$ in the triple of $v$ and $\varepsilon(v)$ in another triple. Since $27=9\cdot3$, equality holds everywhere:

- every $N_v$ has this form;
- every transversal is served exactly once; as $N_v\subseteq S$ already forces $v\notin S$, every transversal contains exactly one of the sets $N_v$;
- $v\mapsto N_v$ is injective, since two vertices with the same $N$ would serve the same transversals.

On each triple, $\sigma$ has no fixed point. It has no 2-cycle either, because a 2-cycle $\lbrace u,w\rbrace$ of $\sigma$ would be a closed set without a seed. A map of a 3-set to itself without fixed points and 2-cycles is a cyclic permutation, so $\sigma$ permutes each triple cyclically.

Let $E_{st}$ be the set of those $N_v$ that lie in $T_s\cup T_t$. For every $(x,y,z)\in T_1\times T_2\times T_3$ exactly one of $\lbrace x,y\rbrace\in E_{12}$, $\lbrace x,z\rbrace\in E_{13}$, $\lbrace y,z\rbrace\in E_{23}$ holds. For $x\in T_1$ let $A_x=\lbrace y:\lbrace x,y\rbrace\in E_{12}\rbrace$ and $B_x=\lbrace z:\lbrace x,z\rbrace\in E_{13}\rbrace$. They are not both nonempty, since $y\in A_x$ and $z\in B_x$ would put two sets $N_v$ into $\lbrace x,y,z\rbrace$. They are not both empty, because $x=\sigma(v)$ for some $v\in T_1$ and $N_v=\lbrace x,\varepsilon(v)\rbrace$. If $A_x\ne\emptyset$, then $E_{23}$ consists of the pairs $\lbrace y,z\rbrace$ with $y\in T_2\setminus A_x$ and $z\in T_3$; if $B_x\ne\emptyset$, then $E_{23}$ consists of the pairs with $y\in T_2$ and $z\in T_3\setminus B_x$.

- *All $A_x$ nonempty.* Then all $B_x$ are empty, so $E_{13}=\emptyset$, and all $A_x$ equal one set $A'$ because they determine $E_{23}$. So $E_{12}$ consists of the $3|A'|$ pairs $\lbrace x,y\rbrace$ with $x\in T_1$, $y\in A'$. On the other hand $E_{12}$ consists of the three sets $N_v$ with $v\in T_1$, whose $\varepsilon(v)$ cannot lie in $T_3$ because $E_{13}=\emptyset$, and of the sets $N_v$ with $v\in T_2$ and $\varepsilon(v)\in T_1$. For $v\in T_2$ the set $N_v$ lies in $E_{12}$ exactly when $\sigma(v)\in A'$, since otherwise its $T_2$-element is outside $A'$ and it lies in $E_{23}$. As $\sigma$ is a bijection of $T_2$, these are $|A'|$ sets, and by injectivity $3|A'|=3+|A'|$. Impossible.
- *All $B_x$ nonempty.* Symmetric, with $T_2$ and $T_3$ exchanged.
- *Mixed.* The two descriptions of $E_{23}$ agree only if $E_{23}=\emptyset$, so $A_x=T_2$ on a nonempty set $X_2\subseteq T_1$ and $B_x=T_3$ on $X_3=T_1\setminus X_2\ne\emptyset$. Then $E_{12}$ consists of the $3|X_2|$ pairs $\lbrace x,y\rbrace$ with $x\in X_2$, $y\in T_2$. It contains the three sets $N_v$ with $v\in T_2$, whose $\varepsilon(v)$ must lie in $T_1$ because $E_{23}=\emptyset$, and the $|X_2|$ sets $N_v$ with $v\in T_1$ and $\sigma(v)\in X_2$, and no other set. So $3|X_2|=3+|X_2|$. Impossible.

This completes the proof of the base claim, and with it of Theorem 3. $\square$

**Cross-checks.** The program also contains an exact search, independent of Lemmas 6 to 8 and of the certificates. It decides whether critical clauses, one per vertex, or in the rows B1 with one vertex allowed two, can serve every open set of a row. It branches on an open set with the fewest remaining candidate clauses, propagates sets with a single candidate left, and excludes a candidate from later branches once its branch has failed. It finds no completion of any of the 147 rows; for $C_6$ it fixes $N_0$ to one of four representatives of the orbits of the 144 symmetries of $C_6$ that fix 0. The search is validated against brute force on 60 random configurations on five variables, on 20 of the base rows, and on configurations known to be completable. As a check that uses neither Lemma 4 nor the case analysis, the same search confirms $U(n)\ge n+4$ directly for $n=4,5,6,7$: it runs through all choices of seeds and moat clauses, one seed fixed as $\lbrace0,1,2\rbrace$, with at most $n+3$ clauses in all, and finds that none can be completed by critical clauses.

## 10. Literature and what is new

Sources marked † were not consulted. Their content is quoted as it is commonly cited or from their abstracts.

- R. Paturi, P. Pudlák and F. Zane, *Satisfiability coding lemma*, Chicago Journal of Theoretical Computer Science 1999, Article 11, [doi:10.4086/cjtcs.1999.011](https://doi.org/10.4086/cjtcs.1999.011); conference version in Proc. 38th FOCS (1997), 566–574. Section 2 observes that if a satisfying assignment $x$ is isolated in the direction $i$, so that flipping bit $i$ falsifies the formula, then some clause has exactly one true literal and that literal is on $x_i$; such a clause is called critical for $i$ at $x$. The type-1 clauses of this note are these critical clauses, and the first step of (5), $t_1\ge n$, is this observation applied to a unique solution, which is isolated in every direction.
- R. Aharoni and N. Linial, *Minimal non-two-colorable hypergraphs and minimal unsatisfiable formulas*, J. Combin. Theory Ser. A 43 (1986), 196–204, [doi:10.1016/0097-3165(86)90060-9](https://doi.org/10.1016/0097-3165(86)90060-9).† A minimally unsatisfiable formula has more clauses than variables (Tarsi's lemma). Adding to a formula $F$ with the unique solution $w^*$ the clause of $n$ literals that only $w^*$ falsifies gives an unsatisfiable formula; each of its minimally unsatisfiable parts contains the new clause and hence all $n$ variables, so $|F|\ge n$ for formulas of any clause width. Theorem 3 improves this to $n+4$ for three literals per clause.
- D. Achlioptas, H. Jia and C. Moore, *Hiding satisfying assignments: two are better than one*, J. Artificial Intelligence Res. 24 (2005), 623–639, [doi:10.1613/jair.1681](https://doi.org/10.1613/jair.1681), and H. Jia, C. Moore and D. Strain, *Generating hard satisfiable formulas by hiding solutions deceptively*, J. Artificial Intelligence Res. 28 (2007), 107–118, [doi:10.1613/jair.2039](https://doi.org/10.1613/jair.2039). Random formulas with a planted solution $A$, generated from clauses satisfied by $A$, have most literals pointing towards $A$. The first paper hides $A$ together with its complement. The second chooses a clause with $t$ literals true under $A$ with probability proportional to $q^t$, $q<1$, which can make the formula point away from $A$. In the coordinates of this note, $t$ is the type of a clause, and Lemma 2 shows exactly how the types act near the complement of the solution: seeds are falsified at the complement, moat clauses at its neighbours, and critical clauses at neither. The results here are exact and deterministic, and they concern clause counts, not random formulas or running times.
- B. Selman, H. Levesque and D. Mitchell, *A new method for solving hard satisfiability problems*, Proc. AAAI-92 (1992), 440–446.† The GSAT procedure repeatedly flips a variable whose flip gives the largest number of satisfied clauses, even when that number goes down. A moat of depth $d\ge1$ makes the complement of the solution a strict local maximum of this number, so every single flip from it loses at least $d$ satisfied clauses.

We did not find a source for the formulas $M(n,d)=n+4+dn$ and $U(n)=n+4$, the threshold $d\le n(n-3)/2$, the interval of sizes in Theorem 2, or the cyclic minimum $14+6d$. The search was short, and no priority is claimed. All proofs are written proofs. The base claim of Theorem 3 also uses the 75 certificates of the appendix, which were found by computer; the program checks each of them. Each is small enough to check by hand, but apart from the examples in Section 9.4 they were not checked by hand. No statement of this note is checked by the Lean kernel; the trureturing repository has no declaration about clause counts of formulas.

## 11. Finite checks

The program [least-3cnf-with-antipodal-moat.py](least-3cnf-with-antipodal-moat.py) uses only the Python standard library and reads no files; the certificates of the appendix are written out in it. Random samples use fixed seeds. It numbers variables from 0, so the seed of $F_{n,d}$ is $\lbrace0,1,2\rbrace$. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/least-3cnf-with-antipodal-moat.py
```

It prints `ok   <claim>` or `FAIL <claim>: got ..., expected ...` for every check and ends with `191 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 20 seconds on one core.

| Statement | Range checked |
| --- | --- |
| Lemma 1 | every clause and every $w^*$ for $n=4,5$: the map to $(P,N)$ is a bijection, falsification is covering, and $w^*$ satisfies a clause iff $P\ne\emptyset$ |
| Lemma 2 | every clause with $P\ne\emptyset$ for $n=4,\dots,9$; the number $\binom{n-1}2$ of moat clauses at each variable |
| Theorem 1 | $F_{n,d}$ for all 83 pairs with $4\le n\le9$, $0\le d\le n(n-3)/2$: size, unique solution, depth exactly $d$, the profile of the equality case; for $n\le7$ also as literal clauses over all $2^n$ assignments; the table of $M(n,d)$ for $n\le7$, $d\le3$ |
| Theorem 2 | Lemma 3 for $n=4,\dots,8$ and every $q$; the chain through every size for $n=4,5,6$ and every $d$; for $n=4,5$ the largest admissible seed family among all seed families |
| Lemma 4 | all eligible variables of 150 random irredundant configurations with $5\le n\le8$; deleting instead of replacing the clauses $(\lbrace k\rbrace,\lbrace o,z\rbrace)$ is caught |
| Theorem 3, the rows | the 147 rows; the seven classes of case C are pairwise non-isomorphic and are all classes |
| Theorem 3, the proof of the base claim | the counts of Lemma 6 in all 147 rows and the 92 rows they exclude; the 55 remaining rows; all 75 certificates; the coverage of both case splits and the symmetries used for $C_5$; that the families need the splits; a control in which the family of all open sets of a completable row is not accepted |
| Theorem 3, cross-checks | the exact search on all 147 rows; its validation by brute force; $U(n)\ge n+4$ for $n=4,\dots,7$ without Lemma 4 |
| Section 3 facts | $\Phi_{32}$, $\Phi_{16}$, $\Phi_{20}$ over all 64 words; no clause of $\Phi_{16}$ is redundant |
| Proposition 5 | the orbit structure; the construction for $d=0,\dots,9$; the depth bound 9; all invariant formulas with at most $13+6d$ clauses for $d=0,\dots,3$ |

The program does not prove Theorems 1 to 3 or Lemma 4 for general $n$; these rest on the written proofs. It checks the counts and certificates that the proof of the base claim uses, but not the arguments of Lemmas 6, 7 and 8 and of the row $C_6$, which are given in Section 9.4. The exact search is a second, independent confirmation of the base claim, whose correctness rests on the code and on its validation runs. The independent check of $U(n)\ge n+4$ stops at $n=7$.

## Appendix. The certificates

A set is written by its elements, so $0135$ means $\lbrace0,1,3,5\rbrace$; a suffix $*2$ marks weight 2, and all other sets have weight 1. Every set listed is open in its row. *Weight* is the total weight of the family, and *capacity* is $\sum_v\operatorname{cap}(v)$ in Lemma 7, with the admissible sets $\mathcal N_v$ of the row or branch. In every line the weight exceeds the capacity by 1.

### A.1 Rows of case A with $Q=\lbrace q,5\rbrace$

Seeds $012$, $034$; moat clause $(Q,\lbrace0\rbrace)$; $V=\lbrace0,\dots,5\rbrace$.

| $Q$ | family | weight | capacity |
| --- | --- | ---: | ---: |
| 15 | 12 013 023 014 024 34 1234 0135 0235 0145 0245 2345 | 12 | 11 |
| 25 | 12 013 023 014 024 34 1234 0135 0235 0145 0245 1345 | 12 | 11 |
| 35 | 12 013 023 014 024 34 1234 0135 0235 0145 0245 1245 | 12 | 11 |
| 45 | 12 013 023 014 024 34 1234 125 0135 0235 0145 0245 | 12 | 11 |

### A.2 Rows of case B2 left by Lemma 6

Seeds $012$, $345$; moat clause $(Q,\lbrace i\rbrace)$; $V=\lbrace0,\dots,|V|-1\rbrace$.

| $\lvert V\rvert$ | $Q$ | $i$ | family | weight | capacity |
| ---: | --- | ---: | --- | ---: | ---: |
| 6 | 12 | 0 | 134 0134*2 234 0234*2 135 0135*2 235 0235*2 145 0145*2 245 0245*2 | 18 | 17 |
| 6 | 02 | 1 | 034 0134*2 234 1234*2 035 0135*2 235 1235*2 045 0145*2 245 1245*2 | 18 | 17 |
| 6 | 01 | 2 | 034 134 0234*2 1234*2 035 135 0235*2 1235*2 045 145 0245*2 1245*2 | 18 | 17 |
| 6 | 45 | 3 | 014 024 124 0134*2 0234*2 1234*2 015 025 125 0135*2 0235*2 1235*2 | 18 | 17 |
| 6 | 35 | 4 | 013 023 123 0134*2 0234*2 1234*2 015 025 125 0145*2 0245*2 1245*2 | 18 | 17 |
| 6 | 34 | 5 | 013 023 123 014 024 124 0135*2 0235*2 1235*2 0145*2 0245*2 1245*2 | 18 | 17 |
| 7 | 16 | 0 | 12 0134 0234 1234 0135 0235 1235 0145 0245 01346*2 02346*2 01356*2 02356*2 01456*2 2456*2 | 21 | 20 |
| 7 | 06 | 1 | 02 0134 0234 1234 025 0135 1235 0145 1245 01346*2 12346*2 01356*2 2356 12356 01456*2 2456 12456 | 21 | 20 |
| 7 | 26 | 0 | 12 0134 0234 1234 0135 0235 1235 0145 0245 1346 01346 02346*2 1356 01356 02356*2 01456*2 02456*2 | 21 | 20 |
| 7 | 06 | 2 | 01 0134 0234 1234 0135 0235 1235 0245 1245 1346 02346*2 12346 1356 02356*2 12356 02456*2 12456*2 | 21 | 20 |
| 7 | 36 | 0 | 1234 0135 0245 01346 02346 1256 02356 01456 | 8 | 7 |
| 7 | 06 | 3 | 0134 0245 02346 12346 01356 02356 12356 1456 | 8 | 7 |
| 7 | 46 | 0 | 0235 1245 1236 01346 02346 01356 01456 02456 | 8 | 7 |
| 7 | 06 | 4 | 0235 0145 01346 02346 12346 12356 02456 12456 | 8 | 7 |
| 7 | 56 | 0 | 0135 1245 1236 01346 02346 02356 01456 02456 | 8 | 7 |
| 7 | 06 | 5 | 0134 1235 2346 01356 02356 01456 02456 12456 | 8 | 7 |
| 7 | 26 | 1 | 02 0134 0234 1234 025 0135 1235 0145 1245 0346 01346 12346*2 0356 01356 12356*2 01456*2 12456*2 | 21 | 20 |
| 7 | 16 | 2 | 01 0134 0234 1234 0235 1235 0145 0245 1245 0346 02346 12346*2 0356 02356 12356*2 02456*2 12456*2 | 21 | 20 |
| 7 | 36 | 1 | 023 1245 01346 12346 01356 12356 01456 02456 | 8 | 7 |
| 7 | 16 | 3 | 0134 0235 1245 02346 12346 01356 12356 0456 | 8 | 7 |
| 7 | 46 | 1 | 0134 1235 0245 12346 01356 02356 01456 12456 | 8 | 7 |
| 7 | 16 | 4 | 0134 1235 02346 12346 02356 01456 02456 12456 | 8 | 7 |
| 7 | 56 | 1 | 0134 1235 0245 02346 12346 01356 01456 12456 | 8 | 7 |
| 7 | 16 | 5 | 1234 0235 0145 0346 01356 12356 02456 12456 | 8 | 7 |
| 7 | 36 | 2 | 1234 0135 0245 02346 02356 12356 01456 12456 | 8 | 7 |
| 7 | 26 | 3 | 0235 1245 01346 02346 12346 01356 12356 0456 | 8 | 7 |
| 7 | 46 | 2 | 0134 1235 0245 02346 12346 0156 02356 12456 | 8 | 7 |
| 7 | 26 | 4 | 1234 0235 0145 01346 02346 01356 02456 12456 | 8 | 7 |
| 7 | 56 | 2 | 0135 1245 0146 02346 12346 02356 12356 02456 | 8 | 7 |
| 7 | 26 | 5 | 1234 0235 01346 01356 12356 01456 02456 12456 | 8 | 7 |
| 7 | 46 | 3 | 0134 0234 1234 0135 0235 1235 45 045 1245 01346*2 02346*2 12346*2 1256 01356*2 02356*2 12356 | 21 | 20 |
| 7 | 36 | 4 | 0134 0234 1234 0135 0235 1235 0145 0245 1245 01346*2 02346*2 12346*2 1256*2 01456*2 02456*2 | 21 | 20 |
| 7 | 56 | 3 | 0134 0234 1234 0135 0235 1235 45 045 1245 0146 1246 01346 02346*2 12346 01356*2 02356*2 12356*2 | 21 | 20 |
| 7 | 36 | 5 | 34 0134 0234 0135 0235 1235 0145 0245 1245 1246*2 01356*2 02356*2 12356*2 01456*2 02456*2 | 21 | 20 |
| 7 | 56 | 4 | 0134 0234 1234 35 0135 1235 0145 0245 1245 0236*2 01346*2 12346*2 01456*2 02456*2 12456*2 | 21 | 20 |
| 7 | 46 | 5 | 34 134 0234 0135 0235 1235 0145 0245 1245 0136 0236 01356 02356 12356*2 01456*2 02456*2 12456*2 | 21 | 20 |
| 8 | 67 | 0 | 12 0234 0135 0245 01346 12346 1256 02356 01456 01347 12347 02357 12357 01457 013467 023467*2 013567*2 023567 014567 024567*2 | 23 | 22 |
| 8 | 67 | 1 | 02 0134 0135 1245 02346 12346 0256 12356 01456 0237 12347 12357 01457 02457 013467*2 123467 013567*2 123567 014567 124567*2 | 23 | 22 |
| 8 | 67 | 2 | 0234 0135 0235 1245 01346 12346 12356 01456 02456 01347 12347 12357 01457 02457 023467*2 123467 023567*2 123567 024567 124567*2 | 23 | 22 |
| 8 | 67 | 3 | 0134 0235 1235 45 02346 12346 01356 01456 2456 02347 12347 01357 01457 2457 013467*2 023467 123467 013567 023567*2 123567*2 | 23 | 22 |
| 8 | 67 | 4 | 0134 0234 0135 1245 12346 02356 12356 01456 02456 12347 02357 12357 01457 02457 013467*2 023467*2 123467 014567 024567 124567*2 | 23 | 22 |
| 8 | 67 | 5 | 34 0135 0235 1245 02346 12346 12356 01456 02456 0347 12347 12357 01457 02457 013567*2 023567*2 123567 014567 024567 124567*2 | 23 | 22 |
| 9 | 78 | 6 | 12346 02356 01456 01347 12357 023467 013567 024567 124567 12358 013468 023468 013568 024568 124568 0134678 0234678 1234678*2 0235678*2 1235678 0145678*2 0245678 1245678 | 26 | 25 |
| 9 | 68 | 7 | 014 135 0235 02346 12456 123467 013567 024567 12348 02458 023478 013578 124578 0134678*2 0234678 1234678 0235678*2 1235678*2 0145678*2 0245678 1245678 | 25 | 24 |
| 9 | 67 | 8 | 0234 025 145 01346 12356 12347 01357 02458 123468 013568 013478 123578 0134678 0234678*2 1234678 0135678 0235678*2 1235678 0145678*2 0245678 1245678*2 | 25 | 24 |

### A.3 The rows $C_2$, $C_3$, $C_4$

| row | seeds | family | weight | capacity |
| --- | --- | --- | ---: | ---: |
| $C_2$ | 012, 013, 456 | 23 014 015 0245 1245 0345 1345 02345 12345 016 0246 1246 0346 1346 02346 12346 0256 1256 0356 1356 02356 12356 | 22 | 21 |
| $C_3$ | 012, 034, 135 | 013 1234 125 0235 0145 0245 345 | 7 | 6 |
| $C_4$ | 012, 034, 156 | 023 024 34 125 0135 0145 12345 126 0136 0146 12346 56 02356 02456 23456 | 15 | 14 |

### A.4 The row of case A with $Q=\lbrace5,6\rbrace$, by the choice of $N_5$

| $N_5$ | family | weight | capacity |
| --- | --- | ---: | ---: |
| 01 | 12 014 34 0135 0235 0245 12345 1236 0246 01356 02356 01456 | 12 | 11 |
| 02 | 014 34 125 0135 0235 0245 12345 126 01356 02356 01456 02456 | 12 | 11 |
| 03 | 12 014 024 0135 0235 345 12345 1346 01356 02356 01456 02456 | 12 | 11 |
| 04 | 12 0135 0235 0145 0245 345 12345 0136 2346 02356 01456 02456 | 12 | 11 |
| 06 | 12*2 34*2 0135 0235 0145 0245 126 346 01356*2 02356*2 01456*2 02456*2 | 18 | 17 |
| 12 | 12 023 34 0135 0145 0245 12345 0246 12346 01356 02356 01456 | 12 | 11 |
| 13 | 125 345 0136 0246 12346 02356 01456 | 7 | 6 |
| 14 | 125 345 0236 0146 12346 01356 02456 | 7 | 6 |
| 16 | 023 024 34 125 0135 0145 12345 1236 0146 01356 02356 02456 | 12 | 11 |
| 23 | 125 345 0236 0146 12346 01356 02456 | 7 | 6 |
| 24 | 125 345 0136 12346 02356 01456 02456 | 7 | 6 |
| 26 | 013 014 34 125 0235 0245 12345 0236 1246 01356 01456 02456 | 12 | 11 |
| 34 | 12 34 0135 0235 0145 0245 12345 12346 01356 02356 01456 02456 | 12 | 11 |
| 36 | 12 014 024 0135 0235 345 12345 0236 1346 01356 01456 02456 | 12 | 11 |
| 46 | 12 013 023 0145 0245 345 12345 0246 1346 01356 02356 01456 | 12 | 11 |

### A.5 The row $C_5$, by branch

| branch | family | weight | capacity |
| --- | --- | ---: | ---: |
| $N_0=12$ | 023 014 1234 02356 01456 123456 01357 02457 123457 1267 01367 02467 3467 | 13 | 12 |
| $N_0=15$ | 01 05 01356 02356 01456 02456 123456*2 02357 12357 02457 12457 13457 01367 01467 12467 23467 | 17 | 16 |
| $N_0=56$ | 06 1256 3456 01357 02457 123457 02367 01467 123467 | 9 | 8 |
| $N_0=13$, $N_2$ meets $\lbrace1,3\rbrace$ | 01 12*2 03*2 123 014 34*2 01356 01456 123456*2 01357 02357 01457 123457*2 01367 02367 01467 123467*2 | 23 | 22 |
| $N_0=13$, $N_2=04$ | 013 124 0146 02356 01456 123456*2 01357 02357 01457 12457 23457 01367 02367 123467*2 | 16 | 15 |
| $N_0=13$, $N_2=05$ | 34 125 0235 256 01356*2 01456 123456*2 01357 01457*2 23457 123457 02367*2 13467*2 | 18 | 17 |
| $N_0=13$, $N_2=45$ | 013 1234 02356 01456 123456 1257 02357 01457 3457 01367 123467 | 11 | 10 |
| $N_0=13$, $N_2=56$ | 013 34 0235 0145 126 02356 01456 123456 01357 12457 123457 01367 02367 01467 23467 123467 | 16 | 15 |
