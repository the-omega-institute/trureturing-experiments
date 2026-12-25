# Four-valued consequence on one cell

Section 38.59.1.1 of *Geometric Intuition of Quantum Computing* observes that the involution $\kappa_6(g,p)=(1-p,1-g)$, read on each axis of the cell with the assignment $00\mapsto$ false, $11\mapsto$ true and $\{01,10\}\mapsto\{$neither, both$\}$, behaves like the De Morgan negation of Belnap's four-valued lattice. It leaves open how to define on top of these four states a designated-value consequence relation $\models_4$ that is not explosive and is compatible with the Boolean algebra $\mathcal B_8$. This note answers the question on one cell under each of the readings set out in Section 1, and records how far the answer extends when the lattice laws are dropped.

- If conjunction and disjunction are the meet and join of a lattice, the classical digits $0=00$ and $3=11$ form a two-valued Boolean subalgebra, and disjunction is obtained from conjunction and $\kappa_6$ as on $\mathcal B_8$, there is exactly one algebra on the four digits of an axis. It is bitwise AND and OR on the two bits $(g,p)$, with $\kappa_6$ as negation, and $(g,p)\mapsto(g,1-p)$ maps it onto Belnap's lattice. Its conjunction with a classical state $\chi(P)$ on the left is the action $x\mapsto P\star x$ of $\mathcal B_8$ in the monoid of Section 38.58 (Theorem 1 and Proposition 1; derivation, and exhaustive computation for the count).
- On this algebra exactly three designated sets are non-explosive and classical on $\{0,3\}$: $\{01,11\}$, $\{10,11\}$ and $\{01,10,11\}$. The first two are isomorphic. So there are exactly two consequence relations, and $\models_4$ is not unique. One fixed point designated gives first-degree entailment, FDE. Both fixed points designated give the relation known in the literature as the logic of non-falsity, NFL (the name is recalled from memory); its designated set is the one-axis form of the set $\mathcal T_{\mathrm{des}}$ of Section 38.37.3 (Theorem 2; derivation).
- One further condition decides. FDE validates adjunction $p,q\models p\wedge q$ and has no theorems. NFL validates $p\vee\neg p$ and $\neg(p\wedge\neg p)$ and fails adjunction at $p=01$, $q=10$, whose meet is $00$. On this algebra each of adjunction, the failure of excluded middle, the failure of non-contradiction, and "exactly one fixed point is designated" singles out FDE. Taking the designated set $\mathcal T_{\mathrm{des}}$ that Section 38.37.3 already uses singles out NFL (Theorem 2 and Table 1; derivation and exhaustive computation).
- FDE has a calculus with eight axioms and four rules that is sound and complete for this matrix; a set $\Gamma$ entails $\varphi$ exactly when some non-empty finite conjunction of members of $\Gamma$ derives $\varphi$ (Theorem 3; derivation, with exhaustive checks of the semantic steps). No axiomatization of NFL is given here.
- Without the lattice laws the number of relations grows. With only idempotent, commutative and associative operations there are 1364 relations when disjunction is free and 45 when it is the De Morgan dual; with only idempotent and commutative operations, 1525 for the De Morgan dual. FDE stays the only relation with its profile on fourteen standard rules, and between one and four of these rules single it out (Theorem 4, Tables 2 and 3; exhaustive computation).
- On the two orthomodular lattices with 26 and 34 elements of the earlier note on orthocomplements, the order consequence $U\models W\iff U\le W$ is explosive, distributivity fails on 9504 of $26^3$ and 16440 of $34^3$ ordered triples, and every non-explosive upward closed designated set fails adjunction, as in every ortholattice. The only homomorphisms into Belnap's lattice are the two constant maps onto a fixed point. The two structures share $\mathcal B_8$, and their order consequences are incomparable with FDE and with NFL (Theorem 6; derivation and exhaustive computation).

Evidence is stated with each result. *Derivation* means that the proof is written out here. *Exhaustive computation* means a finite search or count done by the replay. *Literature, from memory* means a published result recalled without consulting the original; no result below depends on one. The derivations of Theorems 1, 2, 3 and 6 and of Proposition 1 were reread step by step by a second reader. A separately written program reproduced the count of Theorem 1, the designated sets and the entries of Table 1 for the rules ADJ, SIMP, ADD, LEM, LNC, ECQ, DS, RES, KLE and DIST, the numbers of labelled matrices, of isomorphism classes and of reduced matrices up to isomorphism for the families L-A, L-B, S-A, S-B, S-C, IC-B and IC-C of Table 2, and, for both orthomodular lattices, the numbers of elements, the failures of distributivity and the absence of non-constant homomorphisms. It did not redo the separations of Theorem 4, Table 3 or Theorem 5.

## Replay

From the repository root, run the [standard-library replay](replay/four-valued-consequence-certificate.py) with Python 3.11 or later.

~~~sh
python3 -B experiments/quantum-geometry/replay/four-valued-consequence-certificate.py
~~~

It takes under a minute, prints 94 checks and ends with `RESULT: as stated` and exit status 0. Isomorphism classes are counted in two or more independent ways: by canonical forms under all 24 relabellings, by orbits of the swap of the two non-classical digits, by Burnside's lemma, and, for the layers too large to enumerate, by counting lexicographically least representatives. Every claimed separation of two relations is a rule that the replay evaluates under all valuations; a sample of these rules is evaluated a second time by an independent scalar evaluator.

## 1. Setting

### 1.1 The cell

Each of the three axes of the cell carries a digit $q=2g+p\in\{0,1,2,3\}$ with a forward bit $g$ and a backward bit $p$ (Sections 38.27.1 and 38.56.2.1). A state is $w=q_0+4q_1+16q_2\in\{0,\dots,63\}$. The digits $0=00$ and $3=11$ are the classical ones; $1=01$ and $2=10$ are the others. Write $F=0$, $T=3$.

- $\kappa_6(g,p)=(1-p,1-g)$ swaps $0$ and $3$ and fixes $1$ and $2$; on the cell it acts on every axis and fixes the eight states $\{1,2\}^3=\{21,22,25,26,37,38,41,42\}$ (Section 38.56.2.1).
- The assignment $00\mapsto$ false, $11\mapsto$ true, $\{01,10\}\mapsto\{$neither, both$\}$ is that of Section 38.59.1.1. It does not say which of $01$, $10$ is "both".
- Section 38.37.3 defines $\mathcal T_{\mathrm{des}}=\{w:\ q_k(w)\in\{1,2,3\}\text{ for }k=0,1,2\}$, 27 states, and the consequence that preserves membership in it, with the counter-model $v(P)=42$, $v(Q)=0$ to explosion. It defines no conjunction or disjunction.
- $\mathcal M_{4096}$ consists of the maps $T_H(x)=(a\odot x)\oplus b$ for $H=64a+b$, with $\odot$ the product of $\mathbb F_4=\{0,1,\omega,\omega^2\}$, $\omega=2$, on each digit and $\oplus$ bitwise exclusive or; composition is $(a_2,b_2)\star(a_1,b_1)=(a_2a_1,\ a_2b_1\oplus b_2)$ and $H\star x=T_H(x)$ for $x\in\mathcal I_0=\{0,\dots,63\}$ (Section 38.58.2.1).
- $\mathcal B_8=\{64a:\ a\text{ has digits in }\{0,1\}\}=\{0,64,256,320,1024,1088,1280,1344\}$, with $P\wedge Q=P\star Q$, $\neg(64a)=64(a\oplus21)$ and $P\vee Q=\neg(\neg P\star\neg Q)$ (Section 38.59.1.1). It is isomorphic to the subsets of three axes, $0$ is the bottom and $1344$ the top.

### 1.2 Compatible with $\mathcal B_8$

The text does not say what compatibility means. Four readings are considered; none of them is a statement of the text.

- **A.** The classical states $\{0,3\}^3$, with the restricted operations, are a Boolean algebra isomorphic to $\mathcal B_8$ by $\chi(64a)=3a$. On a single axis this says that $\{0,3\}$ is a two-element Boolean subalgebra with $0$ below $3$. The map $\chi$ sends the bottom and top of $\mathcal B_8$ to the all-false and all-true states, and on a classical digit its inverse is the relabelling $\tilde q=2(g\oplus p)+p$ of Section 38.27.1 ($\tilde q(0)=0$, $\tilde q(3)=1$).
- **B.** A, and disjunction is defined from conjunction as on $\mathcal B_8$: $x\vee y=\neg(\neg x\wedge\neg y)$. This is the reading closest to the wording, which calls $\kappa_6$ a De Morgan negation.
- **C.** B, and conjunction extends the action of $\mathcal B_8$ on $\mathcal I_0$: $\chi(P)\wedge x=P\star x$ for $P\in\mathcal B_8$, $x\in\mathcal I_0$. On one axis: $F\wedge x=F$ and $T\wedge x=x$ for every digit $x$.
- **D.** The masks $a$ themselves, read as states of $\mathcal I_0$ with digits $0$ and $1$, are the classical part. This reading fails: $\kappa_6$ does not preserve these states ($\kappa_6(0)=63$) and differs from the mask complement on all eight. It is not considered further.

Two operations of the text are not candidates for the conjunction of the four digits: $\star$ on $\mathcal I_0$ is the left-zero band $x\star y=x$, so $63\star0=63$ contradicts the classical table; and the $\mathbb F_4$ product gives $3\odot3=\omega=2$, not a classical digit, and $2\odot2=3$, not idempotent.

### 1.3 Matrices and the conditions

A *matrix* is $(V,\neg,\wedge,\vee,D)$ with $V=\{0,1,2,3\}$ and $D\subseteq V$ the designated values. Formulas are built from variables with $\neg,\wedge,\vee$; a valuation sends variables to $V$; $\Gamma\models\varphi$ means that every valuation that designates every member of $\Gamma$ designates $\varphi$. The source of each condition is given in brackets.

1. $\neg=\kappa_6$ [Sections 38.56.2.1 and 38.59.1.1]. As a variant, $\neg$ is any involution that agrees with classical negation on $\{0,3\}$; besides $\kappa_6$ this is only the bitwise complement $(g,p)\mapsto(1-g,1-p)$, which has no fixed point [supplementary reading].
2. Classical part: $\{0,3\}$ is closed under the operations, which are the Boolean ones there, and $3\in D$, $0\notin D$ [the assignment of Section 38.59.1.1; that this is what "restricts to two-valued logic" means is a supplementary reading].
3. Consequence is preservation of designation [Section 38.37.3 uses it; that $\models_4$ is meant this way is a supplementary reading].
4. Non-explosion: $p,\neg p\not\models q$ [the open problem; Section 38.37.3].
5. Compatibility with $\mathcal B_8$: reading A, B or C [supplementary readings, Section 1.2].
6. Laws of $\wedge,\vee$, in layers [supplementary readings; "lattice" is suggested by "Belnap's four-valued lattice" in Section 38.59.1.1]:
   - **L**: meet and join of a lattice order;
   - **S**: each idempotent, commutative and associative;
   - **IC**: each idempotent and commutative;
   - **RAW**: no law beyond conditions 2 and 5.
7. The designated set: free subject to 2 and 4, or $D=\{1,2,3\}$, the one-axis form of $\mathcal T_{\mathrm{des}}$ [Section 38.37.3].

A family is named by layer and reading, for example L-B. A designated set on the cell is taken of product form $D^3$; the product of three copies of a matrix defines the same consequence relation as one copy, because a valuation into the product is a triple of valuations and designation is coordinatewise (derivation). The replay checks this for the two relations of Theorem 2 on the 64-state cell.

### 1.4 Search space

| Stage | Matrices | Removed |
|---|---|---|
| all $(\neg,\wedge,\vee,D)$ | $256\cdot4^{16}\cdot4^{16}\cdot16=2^{76}$ | |
| $\neg=\kappa_6$ | $2^{68}$ | 255 of 256 negations; 10 of the 256 are involutions and 2 of those extend classical negation |
| classical part (condition 2) | $4^{12}\cdot4^{12}\cdot4=2^{50}$ | 4 of 16 cells of each table fixed; 4 of 16 designated sets kept |
| non-explosive (condition 4) | $3\cdot4^{24}$ | $D=\{3\}$ |

Non-explosion depends only on $\neg$ and $D$: $p,\neg p\not\models q$ holds exactly when some $x$ has $x\in D$ and $\neg x\in D$, since $v(q)=0$ is always available. With $\kappa_6$ this leaves $D\in\{\{1,3\},\{2,3\},\{1,2,3\}\}$; with the complement only $\{1,2,3\}$ (derivation, and exhaustive computation).

After the non-explosive stage the layers keep the following numbers of matrices (exhaustive computation): there are 1024 idempotent commutative tables for each operation, 31 of them associative, and 17 lattice orders with $0$ below $3$, of which 12 are chains.

| Layer | A | B | C |
|---|---|---|---|
| L | $17\cdot3=51$ | $3$ | $3$ |
| S | $31^2\cdot3=2883$ | $31\cdot3=93$ | $3\cdot3=9$ |
| IC | $1024^2\cdot3=3\,145\,728$ | $1024\cdot3=3072$ | $4\cdot3=12$ |
| RAW | $3\cdot4^{24}$ | $3\cdot4^{12}$ | $3\cdot4^{8}=196\,608$ |

In RAW-B and RAW-C the disjunction is the De Morgan dual; in RAW-C the only further condition is the left action $F\wedge x=F$, $T\wedge x=x$.

**Isomorphism (derivation).** An isomorphism between two matrices of a family commutes with $\neg$ and maps designated values to designated values. With $\kappa_6$ it preserves $\{0,3\}$, the non-fixed points, and since $0$ is undesignated and $3$ designated it fixes both; with the complement it fixes the undesignated $0$ and then $3=\neg0$. So it is the identity or the swap $\tau=(1\ 2)$, $(g,p)\mapsto(p,g)$, and $\tau$ maps every family to itself. The isomorphism classes are the orbits of $\{1,\tau\}$, and their number is $(|X|+|\mathrm{Fix}\,\tau|)/2$.

**Reduction (derivation).** For a matrix $M$ let $\Omega$ be the largest congruence of its algebra of which $D$ is a union of classes, and $M^*=M/\Omega$. The quotient map is a surjective homomorphism with $\pi^{-1}(\pi D)=D$; composing with it turns valuations into $M$ into valuations into $M^*$, and every valuation into $M^*$ lifts. So $M$ and $M^*$ define the same relation, and matrices with isomorphic reductions define the same relation. The replay computes $\Omega$ by partition refinement and, on a sample, also as the coarsest admissible partition among all fifteen.

## 2. The algebra

**Theorem 1 (derivation; exhaustive computation for the count).** Let $\wedge,\vee$ be the meet and join of a lattice order $\le$ on $V$ with $0\le3$. Then $x\vee y=\kappa_6(\kappa_6x\wedge\kappa_6y)$ for all $x,y$ if and only if $\le$ is the bit order, $(g,p)\le(g',p')\iff g\le g'$ and $p\le p'$. In that case $\wedge$ and $\vee$ are bitwise AND and OR, and

$$
\beta(g,p)=(g,\ 1-p)
$$

maps $(V,\kappa_6,\mathrm{AND},\mathrm{OR})$ isomorphically onto Belnap's lattice of pairs $(t,f)$ with $(t,f)\wedge(t',f')=(tt',\ f\vee f')$, $(t,f)\vee(t',f')=(t\vee t',\ ff')$ and $\neg(t,f)=(f,t)$. It sends $0,1,2,3$ to $F,N,B,T$. Of the 17 lattice orders with $0\le3$, exactly this one has the property.

*Proof.* For an involution, $x\vee y=\kappa_6(\kappa_6x\wedge\kappa_6y)$ says that $\kappa_6$ turns meets into joins, that is, reverses the order. An order-reversing bijection sends the bottom to the top. The bottom is not $1$ or $2$, which are fixed, since the lattice has more than one element. So bottom and top are $0$ and $3$, and $0\le3$ makes $0$ the bottom. If $1<2$, applying $\kappa_6$ gives $2<1$; hence $1$ and $2$ are incomparable and the order is the bit order. Conversely $(g,p)\le(g',p')$ gives $1-p'\le1-p$ and $1-g'\le1-g$, so $\kappa_6$ reverses the bit order. Under $\beta$ the first bit is carried unchanged, the complemented second bit turns AND into OR, and $\kappa_6(g,p)=(1-p,1-g)$ becomes $(1-p,\,g)=(f,t)$. $\square$

Call this algebra FOUR. Its classical part is $\{0,3\}$, so it lies in reading A; it lies in B by Theorem 1; and in C by the next proposition. In the cell, FOUR on three axes is bitwise AND and OR on the six bits of $w$, with $\kappa_6$ on each axis.

**Proposition 1 (derivation, and exhaustive computation over all $8\cdot64$ pairs).** $\chi(64a)=3a$ is an isomorphism of $\mathcal B_8$ onto $\{0,3\}^3$ that sends $\star$, the mask complement and the De Morgan join to AND, $\kappa_6$ and OR, and

$$
P\star x=\chi(P)\ \mathrm{AND}\ x\qquad(P\in\mathcal B_8,\ x\in\mathcal I_0).
$$

*Proof.* For $P=64a$ with digits $a_i\in\{0,1\}$, $P\star x=T_P(x)=a\odot x$ has digits $a_ix_i$, which is $x_i$ when $a_i=1$ and $0$ when $a_i=0$; and $3\ \mathrm{AND}\ x_i=x_i$, $0\ \mathrm{AND}\ x_i=0$. The rest is the same computation on masks. $\square$

So in readings B and C with lattice operations the algebra is FOUR. In reading A with lattice operations the other sixteen lattices remain, but in none of them is $\kappa_6$ a De Morgan negation.

## 3. The two relations

**Theorem 2 (derivation; exhaustive computation for the reductions and the table).** On FOUR the designated sets that satisfy conditions 2 and 4 are $\{1,3\}$, $\{2,3\}$ and $\{1,2,3\}$.

1. The swap $\tau$ is an automorphism of FOUR exchanging $\{1,3\}$ and $\{2,3\}$, so these two give one relation. With $D=\{2,3\}=\{g=1\}$ it is FDE, with $2=10$ playing "both" and $1=01$ "neither"; the other labelling designates $\{p=1\}$. On the cell the designated set is $\{42,43,46,47,58,59,62,63\}$, the states above the fixed point $42$ in the bit order (or the states above $21$).
2. $D=\{1,2,3\}$ gives NFL. On the cell the designated set is $\mathcal T_{\mathrm{des}}$.
3. The two relations differ. FDE validates adjunction, because $\{2,3\}$ is closed under AND, and has no theorems, because the valuation constant $1$ gives every formula the value $1$. NFL validates $p\vee\neg p$ and $\neg(p\wedge\neg p)$, because $x\vee\kappa_6x$ and $\kappa_6(x\wedge\kappa_6x)$ are never $0$, and fails adjunction at $v(p)=1$, $v(q)=2$, where $p\wedge q=0$.
4. Both matrices are reduced, and both relations are contained in that of the submatrix $\{0,2,3\}$, which is the logic of paradox LP with $F<B<T$ and $B,T$ designated; both inclusions are proper, since LP validates adjunction and excluded middle.

Hence the answer to the question as posed: on the algebra fixed by the reading closest to the wording there are exactly two designated-value non-explosive consequence relations, and they are distinct. If the designated set is the $\mathcal T_{\mathrm{des}}$ of Section 38.37.3, the relation is unique and it is NFL, which is not adjunctive: on the cell the fixed points $21$ and $42$ both lie in $\mathcal T_{\mathrm{des}}$, but $21\wedge42=0$ does not. If instead one asks for adjunction, the relation is unique and it is FDE, whose designated set is not $\mathcal T_{\mathrm{des}}$.

**Table 1 (exhaustive computation).** Validity of fourteen rules; $+$ valid, $-$ not.

| Rule | | FDE | NFL |
|---|---|---|---|
| ADJ | $p,q\models p\wedge q$ | $+$ | $-$ |
| SIMP | $p\wedge q\models p$, $p\wedge q\models q$ | $+$ | $+$ |
| ADD | $p\models p\vee q$, $q\models p\vee q$ | $+$ | $+$ |
| LEM | $\models p\vee\neg p$ | $-$ | $+$ |
| LNC | $\models\neg(p\wedge\neg p)$ | $-$ | $+$ |
| ECQ | $p\wedge\neg p\models q$ | $-$ | $-$ |
| DS | $p\vee q,\ \neg p\models q$ | $-$ | $-$ |
| RES | $p\vee q,\ \neg p\vee r\models q\vee r$ | $-$ | $-$ |
| KLE | $p\wedge\neg p\models q\vee\neg q$ | $-$ | $+$ |
| DM | the four De Morgan rules | $+$ | $+$ |
| DIST | the four distributive rules | $+$ | $+$ |
| ABS | the four absorption rules | $+$ | $+$ |
| COMM | commutativity of $\wedge$ and $\vee$ | $+$ | $+$ |
| ASSOC | associativity of $\wedge$ and $\vee$ | $+$ | $+$ |

In FOUR any one of ADJ$+$, LEM$-$, LNC$-$, KLE$-$ singles out FDE. More generally *(derivation)*: when the operations are idempotent, $\neg=\kappa_6$ and $D$ is one of the three non-explosive sets, each of LEM, LNC, KLE and the existence of a theorem holds exactly when $D=\{1,2,3\}$. If $D=\{1,2,3\}$, $p\vee\neg p$ and $\neg(p\wedge\neg p)$ take the value $x$ at a fixed point $x$ and the value $3$ at a classical one, so they are theorems, and KLE follows from LEM. If $D=\{3,x\}$, the other fixed point $y$ is a one-element subalgebra outside $D$: the constant valuation $y$ refutes every formula, and $v(p)=x$, $v(q)=y$ refutes KLE.

*Literature, from memory.* FDE and its four-valued semantics are due to Anderson and Belnap (*Entailment*, vol. 1, 1975), Dunn (1976) and Belnap (1977); LP to Priest (1979). The relation with $D=\{T,N,B\}$ is studied, under the name non-falsity logic, with other relatives of FDE by Shramko, Zaitsev and Belikov (2017). These attributions are not used in any proof.

## 4. A calculus for FDE

Write $\alpha\vdash\beta$ for derivability of a pair of formulas in the following calculus.

| Axioms | Rules |
|---|---|
| A1 $\alpha\vdash\alpha$ | R1 from $\alpha\vdash\beta$ and $\beta\vdash\gamma$ infer $\alpha\vdash\gamma$ |
| A2 $\alpha\wedge\beta\vdash\alpha$, A3 $\alpha\wedge\beta\vdash\beta$ | R2 from $\alpha\vdash\beta$ and $\alpha\vdash\gamma$ infer $\alpha\vdash\beta\wedge\gamma$ |
| A4 $\alpha\vdash\alpha\vee\beta$, A5 $\beta\vdash\alpha\vee\beta$ | R3 from $\alpha\vdash\gamma$ and $\beta\vdash\gamma$ infer $\alpha\vee\beta\vdash\gamma$ |
| A6 $\alpha\wedge(\beta\vee\gamma)\vdash(\alpha\wedge\beta)\vee(\alpha\wedge\gamma)$ | R4 from $\alpha\vdash\beta$ infer $\neg\beta\vdash\neg\alpha$ |
| A7 $\alpha\vdash\neg\neg\alpha$, A8 $\neg\neg\alpha\vdash\alpha$ | |

**Theorem 3 (derivation; the semantic steps are also checked exhaustively).** Let $D_1=\{2,3\}$.

1. $\alpha\vdash\beta$ $\iff$ $v(\alpha)\le v(\beta)$ in FOUR for every valuation $v$ $\iff$ $\alpha\models\beta$ for $(\mathrm{FOUR},D_1)$.
2. For a set $\Gamma$: $\Gamma\models\varphi$ for $(\mathrm{FOUR},D_1)$ $\iff$ there are $\gamma_1,\dots,\gamma_n\in\Gamma$, $n\ge1$, with $\gamma_1\wedge\dots\wedge\gamma_n\vdash\varphi$.

*Proof.* Soundness: FOUR is a distributive lattice and $\kappa_6$ is an order-reversing involution, so A1–A8 hold as inequalities and R1–R4 preserve inequalities valid under all valuations.

The two semantic notions agree. In FOUR, $a\le b$ exactly when membership in $D_1=\{g=1\}$ and in $D_2=\{1,3\}=\{p=1\}$ both pass from $a$ to $b$. Order validity therefore gives preservation of $D_1$. Conversely, if some $v$ has $v(\alpha)\in D_2$ and $v(\beta)\notin D_2$, then $\tau\circ v$ does the same for $D_1$, because $\tau$ is an automorphism with $\tau(D_2)=D_1$.

Completeness. The usual lattice derivations from A1–A6, R1–R3 give commutativity, associativity, monotonicity and the dual distributive law; from $\alpha\wedge\beta\vdash\alpha$ and R4, $\neg\alpha\vdash\neg(\alpha\wedge\beta)$, so R3 gives $\neg\alpha\vee\neg\beta\vdash\neg(\alpha\wedge\beta)$, and contraposing $\neg\alpha\vdash\neg\alpha\vee\neg\beta$ with A7, A8 gives the converse; the same holds for $\vee$. Hence every formula is interderivable with a disjunction of conjunctions of literals (DNF) and with a conjunction of disjunctions of literals (CNF), and the valuations agree on a formula and its normal forms. Let $C$ be a conjunction and $E$ a disjunction of literals. If they share a literal $\ell$, then $C\vdash\ell\vdash E$. If not, define

$$
g(v(x))=1\iff x\in C,\qquad p(v(x))=0\iff\neg x\in C .
$$

A literal $x$ is designated exactly when $g=1$, and $\neg x$ exactly when $p=0$, since $\kappa_6$ sends $p=0$ to $g=1$. So every literal of $C$ is designated and, as $C$ and $E$ share no literal, no literal of $E$ is. Since $D_1$ is closed under AND and its complement under OR, $v(C)\in D_1$ and $v(E)\notin D_1$. Now let $\alpha\models\beta$, $\alpha$ have DNF $\bigvee_iC_i$ and $\beta$ CNF $\bigwedge_jE_j$. Then $C_i\models E_j$ for all $i,j$, so each pair shares a literal and $C_i\vdash E_j$; R2 and R3 give $\bigvee_iC_i\vdash\bigwedge_jE_j$, and the normal forms give $\alpha\vdash\beta$.

For sets: valuations form the compact product space $V^{\mathrm{Var}}$ and the sets of valuations designating a formula are clopen, so $\Gamma\models\varphi$ implies $\Gamma_0\models\varphi$ for a finite $\Gamma_0\subseteq\Gamma$. $\Gamma_0$ is not empty, since FDE has no theorems. As $D_1$ is closed under AND and upward, $\Gamma_0\models\varphi$ is $\bigwedge\Gamma_0\models\varphi$, and part 1 applies. $\square$

The replay checks the soundness steps on all values, checks that the two semantic notions and the shared-literal test agree on all $302^2=91\,204$ pairs of formulas in two variables of depth at most two (36 254 of the pairs are valid), and checks the counter-valuation for every pair of sets of literals in two variables. A matrix with designated set $\{1,2,3\}$ is not covered: Theorem 3 axiomatizes FDE only.

## 5. Without the lattice laws

**Theorem 4 (exhaustive computation).** Table 2 gives, for $\neg=\kappa_6$ and the three designated sets of Section 1.4, the number of labelled matrices, of isomorphism classes, and of distinct consequence relations. The isomorphism counts agree by all methods named under Replay. Every pair of non-isomorphic reduced matrices in a family is separated by a rule in at most three variables, so the number of relations equals the number of reduced matrices up to isomorphism.

**Table 2.**

| Family | Labelled | Classes | Relations |
|---|---|---|---|
| L-A | 51 | 26 | 26 |
| L-B, L-C | 3 | 2 | 2 |
| S-A | 2883 | 1446 | 1364 |
| S-B | 93 | 48 | 45 |
| S-C | 9 | 5 | 5 |
| IC-A | 3 145 728 | 1 573 376 | not computed |
| IC-B | 3072 | 1552 | 1525 |
| IC-C | 12 | 7 | 7 |
| RAW-A | $3\cdot4^{24}$ | $(3\cdot4^{24}+4^{12})/2$ | not computed |
| RAW-B | 50 331 648 | 25 167 872 | not computed |
| RAW-C | 196 608 | 98 432 | not computed |

The separations: in L-A, S-C, IC-C and L-B already the rules of a fixed list (no premise, one premise of depth at most two in two variables, or two premises of depth at most one, with conclusions of depth at most two) separate all classes. In S-B one pair, in IC-B 129 pairs and in S-A 396 pairs agree on that list. They are separated by searching all premise sets drawn from the formulas of depth at most two in two or three variables, together with their negations, against all conclusions in the same set: 19 and 110 pairs of IC-B need two and three variables, and of S-A 228 need two variables, 64 three, and 104 the negations of formulas of depth two.

The 26 relations of L-A are, up to the swap: the two of Theorem 2 on FOUR's lattice; three each on the lattice with bottom $0$, atoms $1,3$ and top $2$, and on the lattice with bottom $1$, atoms $0,2$ and top $3$; and three each on the chains $0<1<2<3$, $0<1<3<2$, $0<3<1<2$, $2<0<1<3$, $2<0<3<1$, $1<2<0<3$, one for each designated set. All 4-element lattices are distributive, so all of them validate DIST. In S-C the conjunction is FOUR's meet or the chain meet $1\wedge2=1$ with the De Morgan dual join; the chain meet gives three relations, one per designated set. IC-C adds $1\wedge2=3$ with two relations.

**Table 3 (exhaustive computation).** The smallest sets of rules from Table 1 whose values single out FDE among the relations of a family. A sign gives the value FDE takes.

| Family | Size | Smallest sets |
|---|---|---|
| L-B | 1 | ADJ$+$; LEM$-$; LNC$-$; KLE$-$ |
| L-A | 2 | X, DM$+$ |
| S-C, IC-C | 2 | X, DIST$+$ or X, ABS$+$ |
| S-B | 2 | X, ABS$+$ |
| IC-B | 3 | X, ABS$+$ and one of SIMP$+$, ADD$+$, DS$-$, RES$-$, DIST$+$, ASSOC$+$ (18 sets) |
| S-A | 3 | X, DM$+$, ABS$+$ |
| S-A and IC-B together | 4 | X, DM$+$, ABS$+$ and one of SIMP$+$, ADD$+$, DS$-$, RES$-$, DIST$+$, ASSOC$+$ (18 sets) |

Here X is one of LEM$-$, LNC$-$, KLE$-$. In every family the profile of FDE on the fourteen rules occurs for one relation only. By the derivation after Table 1, X says that exactly one fixed point is designated; the other rules of each set exclude the remaining tables.

**Theorem 5 (exhaustive computation; the complement as negation).** With $\neg=(g,p)\mapsto(1-g,1-p)$ the designated set is forced to be $\{1,2,3\}$. The families have 17, 5, 3, 961, 31, 3, 1024 and 4 labelled matrices (L-A, L-B, L-C, S-A, S-B, S-C, IC-B, IC-C), with 9, 3, 2, 485, 17, 2, 528 and 3 classes and 9, 3, 2, 403, 14, 2, 501 and 3 relations. In L-B the three are the Boolean lattice $2\times2$ with every non-zero element designated (not adjunctive, but $p\wedge\neg p\models q$ holds), the chain $0<1<2<3$ (isomorphic to $0<2<1<3$), which reduces to LP, and the chain $2<0<3<1$ (isomorphic to $1<0<3<2$). None of these relations is FDE or NFL. This negation has no fixed point, so it does not realise the "fixed points of $\kappa_6$" of the question.

## 6. The orthomodular lattices

The [earlier note on orthocomplements of the cell](f4-cell-orthocomplement.md) finds two orthomodular lattices $\mathcal N(\perp)$ extending $\mathcal B_8$: for the Hermitian form $\sum x_i\bar y_i$ one with 26 elements, for the form $\sum x_iy_i$ one with 34. Each consists of $0$, the whole space $1$, the non-absolute points and their lines, ordered by inclusion. On such a lattice $L$ put $\Gamma\models W$ when $\bigwedge\Gamma\le W$ (with $\bigwedge\varnothing=1$), and, for formulas, $\alpha\models\beta$ when $v(\alpha)\le v(\beta)$ for every valuation into $(L,{}^\perp,\wedge,\vee)$.

**Theorem 6.**

1. *(derivation)* In every ortholattice $U\wedge U^\perp=0$ and $U\vee U^\perp=1$. So the order consequence makes $\{U,U^\perp\}$ entail every $W$ and validates $\models p\vee\neg p$ and $p\wedge\neg p\models q$. For a designated set $D$ that is upward closed with $0\notin D$, non-explosion needs some $U$ with $U,U^\perp\in D$, and then adjunction fails, because $U\wedge U^\perp=0\notin D$. No element is its own orthocomplement, since $U=U^\perp$ gives $U=U\wedge U^\perp=0$ and $U=U\vee U^\perp=1$. In FOUR the fixed points satisfy $x\wedge\neg x=x\ne0$, which is what lets FDE be non-explosive and adjunctive at once.
2. *(exhaustive computation)* For the Hermitian and the bilinear form: the lattices have 26 and 34 elements; 244 of $26^2$ and 436 of $34^2$ ordered pairs commute, as in the earlier note; distributivity $x\wedge(y\vee z)=(x\wedge y)\vee(x\wedge z)$ fails on 9504 of $26^3$ and 16440 of $34^3$ ordered triples, and in each failing triple no element commutes with both others, which 12960 and 27840 triples do; of the 104 976 and 768 512 upward closed designated sets with $1\in D$, $0\notin D$, 90 335 and 608 135 are non-explosive, and the 25 and 33 proper filters are all explosive.
3. *(derivation, and exhaustive computation for the last step)* A homomorphism $h$ of $(L,{}^\perp,\wedge,\vee)$ into FOUR satisfies $h(0)=h(x)\wedge\kappa_6h(x)$ for every $x$. In FOUR, $y\wedge\kappa_6y$ is $0$ for $y\in\{0,3\}$ and $y$ for $y\in\{1,2\}$. So either $h$ is constant with value $1$ or $2$, and these two maps are homomorphisms, or $h$ takes values in $\{0,3\}$, sends at most one point to $3$, as two points meet in $0$, and sends each line $p^\perp$ to $\kappa_6h(p)$. The replay tests these $1+12=13$ and $1+16=17$ maps and none is a homomorphism. There is no homomorphism from FOUR into $L$, since $\kappa_6(1)=1$ would go to an element equal to its orthocomplement.
4. *(derivation, and exhaustive computation for the images)* The projections of $\mathcal B_8$ go to the eight coordinate subspaces, which form a block of both lattices, with $\star$, the mask complement and the De Morgan join going to $\wedge$, ${}^\perp$ and $\vee$. With $\chi$ this block, $\mathcal B_8$ and $\{0,3\}^3$ in FOUR on the cell are isomorphic Boolean algebras. Conversely, let $S$ be a subset of the cell closed under AND, OR and $\kappa_6$ on which $\kappa_6$ is an orthocomplement, with bottom $b$ and top $\kappa_6b$. On an axis, $x\wedge\kappa_6x$ is $0$ for a classical digit and $x$ for a fixed one. So if some element of $S$ has a fixed digit $c$ on an axis, $b$ has digit $c$ there, and every $y\in S$ has digit $c$ there too, because $y\wedge\kappa_6y=b$. Hence on each axis $S$ uses either only $0$ and $3$ or one fixed digit, $S$ has at most eight elements, and $\{0,3\}^3$ is the only such $S$ with eight.
5. *(exhaustive computation)* The order consequence of either lattice validates $p\wedge\neg p\models q$ and fails a distributive rule; FDE and NFL validate the distributive rules and fail $p\wedge\neg p\models q$. So each of these order consequences is incomparable with FDE and with NFL.

*Literature, from memory.* That a triple in which one element commutes with the other two is distributive is the Foulis–Holland theorem; part 2 is consistent with it and does not use it.

So the orthomodular lattices and FOUR on the cell have $\mathcal B_8$ in common and nothing more in this sense: the orthomodular lattices have no element fixed by their complement, while the non-explosive and adjunctive relation FDE needs exactly such elements.

## 7. Scope

- The readings of Section 1 are choices. The results are stated for each of them, and no reading is claimed to be the meaning of the text. Which of FDE and NFL a model should adopt is not decided here.
- Negations other than $\kappa_6$ and the complement, consequence notions other than preservation of one designated set (for example preservation of truth and of non-falsity together, or multiple conclusions), and designated sets on the cell that are not products $D^3$ are not treated. Products over more axes give the same relations, by the argument of Section 1.3.
- The relations of the layers IC-A and RAW are counted only up to isomorphism; their consequence relations are not classified.
- No axiomatization of NFL is given, and none of the relations of Table 2 other than FDE is axiomatized.
- Section 6 compares order consequences and homomorphisms. Other ways in which a four-valued relation could be compatible with an orthogonality on the subspaces of the cell are not considered.
