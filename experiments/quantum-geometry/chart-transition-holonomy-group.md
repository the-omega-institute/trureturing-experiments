# Chart transitions, gated phases and their holonomy group

Section 39.20.3 of *Geometric Intuition of Quantum Computing* recentres the 64 addresses of a cell with the XOR charts $T_a(w)=w\oplus(a\oplus 42)$ and conjugates the three-phase rotation of Section 38.53.1, written $\mathcal R_{42}$ there and $\mathcal R_{\omega,42}$ in Sections 38.57 and 39.20, into $\mathcal R_{\omega,a}=T_a\circ\mathcal R_{\omega,42}\circ T_a$ (equation 39.20.8). Item 3 of the problem at the end of that section asks how the non-commuting composition of the chart transitions $T_{a_j}\circ T_{a_i}^{-1}$ with the gated phases $\mathcal R_{\omega,a_i}$ gives a discrete gauge field strength and a macroscopic effective action when the cells of a lattice carry their own, time-dependent centres $a_i(t)$. This note settles the finite part of the question: the group these maps generate, the holonomy of a lattice connection with values in it, and the flat connections on a periodic lattice. It derives no effective action.

- Read the base-4 digits of an address as elements of $\mathbb F_4$, so that XOR is addition in $\mathbb F_4^3$. Then $\mathcal R_{\omega,42}$ acts on every digit as $x\mapsto Mx\oplus 1$ with $M$ of order 3 and $M^2+M+I=0$; $M$ is multiplication by $\omega$. Hence $\mathcal R_{\omega,42}(w)=Aw\oplus 21$ with $A=M\oplus M\oplus M$, and $\mathcal R_{\omega,a}(w)=a+\omega(w-a)=\omega w+\omega^2a$ is the homothety with centre $a$ and ratio $\omega$ (Proposition 1; derivation, and exhaustive check on all addresses).
- The 64 charts and the 64 gated phases generate $G=\{w\mapsto\omega^kw+b\}\cong\mathbb F_2^6\rtimes C_3$, of order 192, the group of translations and homotheties of $\mathbb F_4^3$. The gated phases alone generate $G$. $G$ is not abelian; its commutator subgroup is the group of the 64 translations and $G/[G,G]\cong C_3$, the quotient map $\varphi$ being the exponent of the ratio. $G$ has 24 conjugacy classes: the identity, 21 classes of three translations, which are the 21 three-phase rays of the book, and two classes of 64 homotheties. Gated phases at a set $S$ of centres generate a subgroup of order $3\cdot4^d$, $d$ the dimension of the affine hull of $S$ over $\mathbb F_4$; four centres in general position generate $G$ and three never do (Theorem 1 and Proposition 2; derivation and exhaustive computation).
- Read on 4096 points, as maps of one 6-bit field of the 12-bit cell or of both halves of a pair of addresses, the 128 maps generate a faithful copy of the same group. The reading as two fibred maps of the 4096 pairs $(a,w)$ gives a different group, of order 12; it does not describe charts of different cells (Remark 1; derivation and exhaustive computation).
- Put elements of $G$ on the edges of a lattice. The $C_3$ part of the holonomy of a closed path is the net number of gated phases along it modulo 3. The gauge-invariant content of a holonomy is its conjugacy class, which says more than its $C_3$ part: a loop with net count 0 can still carry a non-trivial translation. A connection made of chart transitions only is pure gauge and flat, for every choice of the centres $a_i(t)$, provided the change of chart of a cell is itself entered on its time edge; with the identity on time edges a spacetime plaquette has holonomy the translation by $a_i(t)+a_j(t)+a_i(t+1)+a_j(t+1)$ (Theorem 2; derivation).
- Composed literally, $T_{a_j}\circ T_{a_i}^{-1}\circ\mathcal R_{\omega,a_i}^{k}=T_{a_j}\circ\mathcal R_{\omega,42}^{k}\circ T_{a_i}$. The connection with these edges is gauge equivalent to a connection with values in the cyclic group $\langle\mathcal R_{\omega,42}\rangle$; every closed path from a cell with centre $a_0$ has holonomy $\mathcal R_{\omega,a_0}^{n}$, $n$ the net gate count, and the centres enter no gauge-invariant quantity. A field strength that is a non-trivial translation, invisible to the gate count, appears only under a different transport rule, for example gated phases applied about the cells' own centres at fixed addresses: $\mathcal R_{\omega,b}^{-1}\circ\mathcal R_{\omega,a}$ is the translation by $\omega(a+b)$ (Theorem 3 and Example 1; derivation, and exhaustive check of the edge identity).
- Flat $G$-connections on the periodic lattice $(\mathbb Z/L)^3$ fall into 87408 gauge classes for every $L\ge1$: 87382 in which all three holonomies are translations, namely the trivial class and the 87381 triples of translations up to the common factor $\omega$, and one class for each of the 26 non-zero winding vectors $(k_1,k_2,k_3)\in(\mathbb Z/3)^3$, represented by powers of a single gated phase. On $(\mathbb Z/L)^2$ there are 1374 classes. In general $|\mathrm{Hom}(\mathbb Z^m,G)/G|=(64^m-1)/3+3^m$; with translations as the only gauge transformations the count is $64^m+3^m-1$ (Theorem 4 and Table 1; exhaustive computation by orbit enumeration and by Burnside's lemma, and derivation of the closed forms).
- A gauge-invariant plaquette weight is a class function on $G$. $G$ has 3 linear and 21 three-dimensional irreducible characters, and none is faithful: each three-dimensional one is trivial on 16 translations (Remark 2; derivation and exhaustive computation).

Evidence is stated with each result. *Derivation* means that the proof is written out here. *Exhaustive computation* means a finite search or count done by the replay. No result below depends on literature; the one remark marked *Literature, from memory* only gives names. A separately written program reproduced the orders of the groups generated by the charts, by the gated phases and by both, the order of the commutator subgroup, the fixed points of the gated phases, the identity $w\oplus\mathcal R_{\omega,a}(w)\oplus\mathcal R_{\omega,a}^2(w)=a$ and the trivial holonomy of chart transitions on sampled loops. A second separately written program reproduced the counts of Theorem 1, Proposition 2 on random sets of centres, Remark 1, the edge identities of Theorem 3 and Example 1, and parts 2, 3 and 5 of Theorem 4, the class counts of part 3 both by its own orbit enumeration and by Burnside's lemma and those of part 5 by orbit enumeration; it did not compute the characters of Remark 2.

## Replay

From the repository root, run the [standard-library replay](replay/chart-transition-holonomy-group-certificate.py) with Python 3.8 or later.

~~~sh
python3 -B experiments/quantum-geometry/replay/chart-transition-holonomy-group-certificate.py
~~~

It takes 10 to 20 seconds, prints 53 checks, one line `[ok] ...` each, and ends with `RESULT: as stated` and exit status 0. A failed check prints `[FAIL] ...`; an error inside one part of the program is reported as a failed check and the other parts still run; the last line is then `RESULT: FAILED` and the exit status is 1. The program builds every map from the formulas printed in the book, not from the closed forms of this note. The classes of flat connections are counted twice, by enumerating all commuting tuples and marking their orbits and by Burnside's lemma, and both counts are compared with the closed forms of Theorem 4. As a mutation test, replacing the table of $\mu$ by $(0,3,2,1)$, an involution, makes 43 of the 53 checks fail and the exit status 1.

## 1. Setting

### 1.1 Addresses

An address is $w\in\{0,\dots,63\}$ with base-4 digits $m_k=\lfloor w/4^k\rfloor\bmod 4$, $k=0,1,2$ (Section 38.53.1). A digit $d=b_0+2b_1$ is read as $b_0+b_1\omega\in\mathbb F_4=\{0,1,\omega,\omega^2\}$, $\omega^2=\omega+1$; so the digits $1,2,3$ are $1,\omega,\omega^2$, and the XOR of two addresses is their sum in $V=\mathbb F_4^3$. In this reading $42=(\omega,\omega,\omega)$, $21=(1,1,1)$ and $63=(\omega^2,\omega^2,\omega^2)$. Since the characteristic is 2, $a-b=a+b=a\oplus b$. As a vector space over $\mathbb F_2$, $V=\mathbb F_2^6$.

### 1.2 The maps

Section 38.53.1 defines $\mu:(0,1,2,3)\mapsto(0,2,3,1)$, $r_2(m)=\mu(m\oplus 2)\oplus 2$ and, in equation (38.53.3),

$$
\mathcal R_{42}(u)=\sum_{k=0}^{2}4^k\,r_2(m_k),
$$

with $m_k$ the digits of $u$. This map sends every digit along $0\mapsto1\mapsto3\mapsto0$ and fixes $2$; Sections 38.57 and 39.20 write it $\mathcal R_{\omega,42}$, and so does this note. Equation (39.20.8) defines

$$
T_a(w)=w\oplus(a\oplus 42),\qquad \mathcal R_{\omega,a}=T_a\circ\mathcal R_{\omega,42}\circ T_a\qquad(a\in\{0,\dots,63\}).
$$

All these maps act on the 64 addresses. In equation (39.20.8) the count $4096/4096$ is the number of pairs $(a,w)$ on which the identity $w\oplus\mathcal R_{\omega,a}(w)\oplus\mathcal R_{\omega,a}^2(w)=a$ holds. The same number is the size of the 12-bit state space of Section 38.53.1; Remark 1 shows that reading the maps on 4096 points in the natural ways does not change the group. Since $T_a$ is an involution, $\mathcal R_{\omega,a}=T_a\circ\mathcal R_{\omega,42}\circ T_a^{-1}$ is a conjugate of $\mathcal R_{\omega,42}$, and the chart transition $T_{a_j}\circ T_{a_i}^{-1}$ is the translation $w\mapsto w\oplus a_i\oplus a_j$, as the problem states. $\mathcal R_{\omega,a}$ is called the *gated phase* at $a$ below.

### 1.3 Connections on a lattice

A lattice is a connected graph whose vertices, the *sites*, are the cells; every site carries a copy of the 64 addresses. A *$G$-connection* puts an element $U_{xy}\in G$ on every oriented edge from $x$ to $y$, with $U_{yx}=U_{xy}^{-1}$; it transports the addresses of $x$ to those of $y$. The *holonomy* of a closed path $x_0\to x_1\to\dots\to x_n=x_0$ is $U_{x_{n-1}x_n}\cdots U_{x_1x_2}U_{x_0x_1}$, the first edge acting first. A *gauge transformation* is a map $g$ from sites to $G$; it acts by

$$
U_{xy}\mapsto g(y)\,U_{xy}\,g(x)^{-1},
$$

and replaces every holonomy based at $x_0$ by its conjugate under $g(x_0)$. The *field strength* on a plaquette is the holonomy around it, and a connection is *flat* when every plaquette has holonomy $\mathrm{id}$. For time-dependent centres the lattice is a spacetime lattice: the site $(i,t)$ is cell $i$ at step $t$, with spatial edges $(i,t)$ to $(j,t)$ between neighbouring cells and a time edge $(i,t)$ to $(i,t+1)$.

The periodic lattice $(\mathbb Z/L)^3$ has the $L^3$ sites $x$, the $3L^3$ links $(x,\mu)$ from $x$ to $x+e_\mu$, and the plaquettes $(x,\mu,\nu)$, $\mu<\nu$; for $L=1,2$ different links with the same end points are kept apart. With the plaquettes as 2-cells this is the 2-skeleton of the cubical decomposition of the 3-torus, whose fundamental group is $\mathbb Z^3$.

## 2. The gated phase is a homothety

**Proposition 1 (derivation, and exhaustive check on all 64 addresses and all 4096 pairs).**

1. On one digit, $r_2(x)=Mx\oplus1$ for exactly one $\mathbb F_2$-linear map $M$ and one constant, namely $M(1)=2$, $M(2)=3$, constant $1$. $M$ has order 3, $M^2+M+I=0$, and $M$ is multiplication by $\omega$.
2. $\mathcal R_{\omega,42}(w)=Aw\oplus21$ with $A=M\oplus M\oplus M$, that is, $\mathcal R_{\omega,42}(w)=\omega w+1$ coordinatewise, and $\mathcal R_{\omega,42}(w)=42+\omega(w-42)$.
3. $\mathcal R_{\omega,a}(w)=a+\omega(w-a)=\omega w+\omega^2a$. Writing $(L,c)$ for the map $w\mapsto Lw\oplus c$, this is $\mathcal R_{\omega,a}=(A,\ A^2t\oplus21)$ with $t=a\oplus42$. The translation parts $\omega^2a$ of the 64 gated phases are all 64 vectors.

*Proof.* With the reading of 1.1, $\mu$ sends $1,\omega,\omega^2$ to $\omega,\omega^2,1$, so $\mu$ is multiplication by $\omega$ and is linear over $\mathbb F_2$. Then $r_2(m)=\omega(m+\omega)+\omega=\omega m+\omega^2+\omega=\omega m+1$. The linear part is unique because the constant is $r_2(0)=1$. Multiplication by $\omega$ has order 3 and satisfies $\omega^2+\omega+1=0$. Coordinatewise, $\mathcal R_{\omega,42}(w)=\omega w+(1,1,1)=\omega w+21$, and $42+\omega(w+42)=\omega w+(1+\omega)\omega\cdot(1,1,1)=\omega w+(1,1,1)$ since $(1+\omega)\omega=\omega^3=1$. For 3, $T_a$ is the translation by $a+42$, so $\mathcal R_{\omega,a}(w)=\omega(w+a+42)+21+a+42$, which is $\omega w+\omega a+a=\omega w+\omega^2a$ because $\omega\cdot42+21+42=\omega^2(1,1,1)+(1,1,1)+(\omega,\omega,\omega)=0$. Finally $a+\omega(w+a)=\omega w+(1+\omega)a=\omega w+\omega^2a$, and $a\mapsto\omega^2a$ is a bijection. $\square$

So $\mathrm{Fix}(\mathcal R_{\omega,a})=\{a\}$, and the orbit of $a+v$, $v\ne0$, is the three-phase ray $\{a+v,\ a+\omega v,\ a+\omega^2v\}=a+\mathbb F_4^\times v$. There are $63/3=21$ rays, one for each point of the projective plane over $\mathbb F_4$, as Section 38.53.1 counts. The identity $w\oplus\mathcal R_{\omega,a}(w)\oplus\mathcal R_{\omega,a}^2(w)=a$ of equation (39.20.8) reads $(1+\omega+\omega^2)(w-a)+3a=a$ in the homothety form, since $1+\omega+\omega^2=0$ and $3a=a$; the replay also checks it directly on all 4096 pairs.

## 3. The group

**Theorem 1 (derivation and exhaustive computation).** Let $G$ be the group generated by the 64 charts $T_a$ and the 64 gated phases $\mathcal R_{\omega,a}$.

1. $G=\{w\mapsto\omega^kw+b:\ k\in\mathbb Z/3,\ b\in V\}$, $|G|=192$. The charts generate the subgroup $V$ of the 64 translations, the gated phases alone generate $G$, and $G=V\rtimes\langle\mathcal R_{\omega,42}\rangle\cong\mathbb F_2^6\rtimes C_3$, with $C_3$ acting by multiplication by $\omega$.
2. $\varphi(w\mapsto\omega^kw+b)=k$ is a homomorphism onto $\mathbb Z/3$ with $\varphi(T_a)=0$ and $\varphi(\mathcal R_{\omega,a})=1$. $G$ is not abelian, the commutators of $G$ are exactly the 64 translations, $[G,G]=V=\ker\varphi$, and $G/[G,G]\cong C_3$.
3. $G$ has 24 conjugacy classes: $\{\mathrm{id}\}$; the 21 classes $\{\tau_v,\tau_{\omega v},\tau_{\omega^2v}\}$, $v\ne0$, where $\tau_v$ is the translation by $v$, one for each three-phase ray direction; and the two classes of the 64 homotheties of ratio $\omega$ and of ratio $\omega^2$. A translation other than $\mathrm{id}$ has centralizer $V$; a homothety $h$ has centralizer $\langle h\rangle$ of order 3.
4. Every element other than $\mathrm{id}$ fixes at most one address. The stabilizer of $a$ is $\langle\mathcal R_{\omega,a}\rangle$; these 64 subgroups of order 3 are the Sylow 3-subgroups of $G$, and each is its own normalizer.

*Proof.* All generators have the form $w\mapsto\omega^kw+b$, and these maps form a group of order $3\cdot64$. The charts are all 64 translations, since $a+42$ runs through $V$. A group containing $V$ and one homothety of ratio $\omega$ contains all maps $w\mapsto\omega^kw+b$. The gated phases alone: $\mathcal R_{\omega,a}\circ\mathcal R_{\omega,b}^{-1}$ is the translation by $\omega^2(a+b)$ (Example 1), which runs through $V$ as $a$ varies, and $\mathcal R_{\omega,42}$ is a homothety. The composition $(\omega^k,b)\circ(\omega^l,c)=(\omega^{k+l},\omega^kc+b)$ shows that $\varphi$ is a homomorphism. Conjugating $\tau_v$ by $w\mapsto\omega w$ gives $\tau_{\omega v}$, so $[\,w\mapsto\omega w,\ \tau_v]=\tau_{\omega v}\tau_v^{-1}=\tau_{(\omega+1)v}=\tau_{\omega^2v}$; every translation is a commutator. Since $G/V$ is abelian, $[G,G]\subseteq V$. Conjugation by $w\mapsto\omega^jw+c$ sends $\tau_v$ to $\tau_{\omega^jv}$, which gives the 21 classes of size 3. Conjugating $h=(\omega^k,b)$, $k\ne0$, by $\tau_c$ gives $(\omega^k,b+(1+\omega^k)c)$, and $1+\omega^k\ne0$, so all 64 elements of ratio $\omega^k$ are conjugate. The centralizer orders follow from the class sizes. A homothety $(\omega^k,b)$, $k\ne0$, has the single fixed point $b/(1+\omega^k)$, a translation other than $\mathrm{id}$ has none, so the stabilizer of $a$ consists of $\mathrm{id}$ and the two homotheties with centre $a$, $\mathcal R_{\omega,a}^{\pm1}$. A subgroup of order 3 is generated by a homothety, hence is one of these stabilizers, and $g\langle\mathcal R_{\omega,a}\rangle g^{-1}=\langle\mathcal R_{\omega,g(a)}\rangle$, which is the same subgroup only when $g(a)=a$. $\square$

*Literature, from memory.* In affine geometry the maps $w\mapsto\lambda w+b$ are called dilatations, and a transitive permutation group that is not regular and in which no element other than the identity fixes two points is called a Frobenius group; so $G$ is the dilatation group of $\mathrm{AG}(3,4)$, acting as a Frobenius group with kernel $V$. Nothing below uses these names.

**Proposition 2 (derivation; exhaustive for all 2016 pairs and 41664 triples of centres, and on 3000 random sets of four centres).** For a non-empty set $S$ of centres and $a_0\in S$ let $W$ be the $\mathbb F_4$-span of $\{a-a_0:a\in S\}$. Then $\langle\mathcal R_{\omega,a}:a\in S\rangle=\{w\mapsto\omega^k(w-a_0)+a_0+u:\ k\in\mathbb Z/3,\ u\in W\}$, of order $3\cdot4^{\dim W}$, and its translations are exactly $\tau_u$, $u\in W$. In particular gated phases at fewer than four centres never generate $G$, and four centres generate $G$ exactly when they do not lie in one affine plane over $\mathbb F_4$. $G$ cannot be generated by fewer than four elements.

For example the centres $42,43,46,58$ differ from $42$ by the coordinate vectors $1,4,16$ and generate $G$. The centres $42,43,40,46$ differ from $42$ by $1,2,4$; these are independent over $\mathbb F_2$, but $2=\omega\cdot1$, so they span a plane over $\mathbb F_4$ and generate a subgroup of order 48.

*Proof.* Each $\mathcal R_{\omega,a}$, $a\in S$, equals $w\mapsto\omega(w-a_0)+a_0+\omega^2(a-a_0)$, so it lies in the displayed set, which is a group because $u\mapsto\omega u$ preserves $W$. Conversely $\mathcal R_{\omega,a}\circ\mathcal R_{\omega,a_0}^{-1}=\tau_{\omega^2(a-a_0)}$, and conjugating by $\mathcal R_{\omega,a_0}$ multiplies the vector by $\omega$, so the generated group contains $\tau_u$ for all $u\in W$, and together with $\mathcal R_{\omega,a_0}$ the whole set. For the last statement, let $g_1,g_2,g_3$ generate $G$. Some $g_i$, say $g_1$, has $\varphi(g_1)\ne0$; replacing $g_2,g_3$ by $g_2g_1^{m}$, $g_3g_1^{m'}$ with suitable $m,m'$ makes them translations $\tau_u,\tau_v$ without changing the generated group. That group is then $\tau_{W'}\rtimes\langle g_1\rangle$ with $W'$ the $\mathbb F_4$-span of $u,v$, of order at most $3\cdot16=48$. $\square$

**Remark 1 (actions on 4096 points; derivation and exhaustive computation).** The 128 maps may be read on 4096 points in several ways.

- On the 12-bit cell $h=p_3+8n_3+64u_6$ of Section 38.53.1, acting on the field $u_6$ and fixing $p_3,n_3$; or on pairs of addresses, acting on both halves. In both readings $g\mapsto$ (its action) is an injective homomorphism of $G$, so the 128 maps generate a group of order 192 isomorphic to $G$, and none of the results below changes.
- As the two *fibred* maps $(a,w)\mapsto(a,T_aw)$ and $(a,w)\mapsto(a,\mathcal R_{\omega,a}w)$ of the 4096 pairs. They generate a group of order 12: its translations are spanned over $\mathbb F_4$ by the single vector $(a+42)_a$ of $V^{64}$. This puts all centres into one map and does not describe charts of different cells; it is recorded only to show that the group does depend on the reading.

## 4. Holonomy on a lattice

**Theorem 2 (derivation).** Let $U$ be a $G$-connection on a lattice.

1. For every closed path $\gamma$, $\varphi(\mathrm{hol}\,\gamma)=\sum_{e\in\gamma}\varphi(U_e)\bmod 3$, and this value is gauge invariant. If every $U_e$ is written as a product of charts, gated phases and their inverses, $\varphi(U_e)$ is the number of gated phases minus the number of inverse gated phases in it, so $\varphi(\mathrm{hol}\,\gamma)$ is the net gate count along $\gamma$ modulo 3.
2. The gauge-invariant content of $\mathrm{hol}\,\gamma$ is its conjugacy class, one of the 24 classes of Theorem 1. When the net gate count is $0$ modulo 3, the holonomy is a translation $\tau_v$ and the ray direction $\mathbb F_4^\times v$ is gauge invariant; it can be non-trivial.
3. *Charts only.* If $U_{xy}=T_{a(y)}\circ T_{a(x)}^{-1}$ on every edge, then $U_{xy}=g(y)g(x)^{-1}$ with $g(x)=T_{a(x)}$, so $U$ is pure gauge and every holonomy is $\mathrm{id}$, whatever the centres $a(x)$ are. On a spacetime lattice this includes the time edges, which then carry the change of chart $T_{a_i(t+1)}\circ T_{a_i(t)}^{-1}$. If instead the time edges carry $\mathrm{id}$ while the spatial edges carry chart transitions, the plaquette $(i,t)\to(j,t)\to(j,t+1)\to(i,t+1)\to(i,t)$ has holonomy the translation by $a_i(t)+a_j(t)+a_i(t+1)+a_j(t+1)$, which is non-trivial whenever the two centres change by different vectors.

*Proof.* $\varphi$ is a homomorphism to an abelian group, so it turns the ordered product into a sum, and conjugation does not change it. A gauge transformation conjugates a holonomy, so only its class is invariant; the classes are those of Theorem 1. For 3, the product of $g(x_{m+1})g(x_m)^{-1}$ along a closed path telescopes to $\mathrm{id}$. For the plaquette with $\mathrm{id}$ on time edges, the two spatial edges carry the translations by $a_i(t)+a_j(t)$ and by $a_j(t+1)+a_i(t+1)$, and translations commute. $\square$

The replay checks part 3 on 4000 random plaquettes in each version, and part 1 together with the conjugation rule on 500 random connections and closed paths.

**Theorem 3 (literal composition; derivation, and exhaustive check of the edge identity for all $64\cdot64\cdot3$ cases).** For all centres $a_i,a_j$ and $k\in\mathbb Z/3$,

$$
T_{a_j}\circ T_{a_i}^{-1}\circ\mathcal R_{\omega,a_i}^{k}=\mathcal R_{\omega,a_j}^{k}\circ T_{a_j}\circ T_{a_i}^{-1}=T_{a_j}\circ\mathcal R_{\omega,42}^{k}\circ T_{a_i}.
$$

Hence the connection $U_{ij}=T_{a_j}\circ T_{a_i}^{-1}\circ\mathcal R_{\omega,a_i}^{k_{ij}}$, $k_{ji}=-k_{ij}$, on any lattice and for any centres, equals $g(j)\,\mathcal R_{\omega,42}^{k_{ij}}\,g(i)^{-1}$ with $g(i)=T_{a_i}$. It is gauge equivalent to the connection $\mathcal R_{\omega,42}^{k_{ij}}$ with values in the cyclic group $\langle\mathcal R_{\omega,42}\rangle\cong C_3$. The holonomy of a closed path from a site with centre $a_0$ is $\mathcal R_{\omega,a_0}^{n}$, $n$ the net gate count; the field strength on a plaquette is determined by the oriented sum of the $k_{ij}$ around it modulo 3; and the centres, including their time dependence when the time edges carry the change of chart composed with the gate, enter no gauge-invariant quantity.

*Proof.* $T_{a_i}^{-1}=T_{a_i}$, so $T_{a_j}T_{a_i}^{-1}\mathcal R_{\omega,a_i}^{k}=T_{a_j}T_{a_i}T_{a_i}\mathcal R_{\omega,42}^{k}T_{a_i}=T_{a_j}\mathcal R_{\omega,42}^{k}T_{a_i}$, and in the same way $\mathcal R_{\omega,a_j}^{k}T_{a_j}T_{a_i}=T_{a_j}\mathcal R_{\omega,42}^{k}T_{a_j}T_{a_j}T_{a_i}$. Along a closed path the factors $g(i)^{-1}g(i)$ cancel and leave $g(i_0)\,\mathcal R_{\omega,42}^{n}\,g(i_0)^{-1}=\mathcal R_{\omega,a_0}^{n}$. $\square$

The replay checks the identity for all 12288 triples $(a_i,a_j,k)$ and the holonomy formula on 3000 random closed paths.

So under the literal reading of the problem the composition does not commute edge by edge, yet the resulting field strength is that of a $C_3$-valued lattice gauge field, and the time-dependent centres are pure gauge.

**Example 1 (gated phases at fixed addresses; derivation, and exhaustive check on all 4096 pairs).** Suppose instead that the chart change is a relabelling only, so that the transport keeps the address, and that a cell applies its gated phase about its own centre: $U_{ij}=\mathcal R_{\omega,a_i}^{k_{ij}}$. Then for all $a,b$

$$
\mathcal R_{\omega,b}^{-1}\circ\mathcal R_{\omega,a}=\tau_{\omega(a+b)},\qquad \mathcal R_{\omega,a}\circ\mathcal R_{\omega,b}^{-1}=\tau_{\omega^2(a+b)} .
$$

On a spacetime plaquette where cells $i$ and $j$ both gate once in the same step and the spatial edges carry $\mathrm{id}$, the holonomy is $\mathcal R_{\omega,a_i}^{-1}\circ\mathcal R_{\omega,a_j}=\tau_{\omega(a_i+a_j)}$: the net gate count is 0, and the field strength is a non-trivial translation as soon as $a_i\ne a_j$.

*Proof.* By the homothety form $\mathcal R_{\omega,b}^{-1}(w)=b+\omega^2(w-b)$, so $\mathcal R_{\omega,b}^{-1}\mathcal R_{\omega,a}(w)=b+\omega^2(a+\omega(w-a)-b)=w+(1+\omega^2)(a+b)=w+\omega(a+b)$, and similarly $\mathcal R_{\omega,a}\mathcal R_{\omega,b}^{-1}(w)=w+(1+\omega)(a+b)=w+\omega^2(a+b)$. $\square$

The text of Section 39.20 does not fix which transport rule is meant. Theorem 3 and Example 1 show that the choice decides whether the centres are physical at all.

## 5. Flat connections on the periodic lattice

**Theorem 4 (parts 1 and 6: derivation; parts 2 to 5: derivation for all $m$, and exhaustive computation for $m\le3$, part 2 also for $m=4$, with the class counts of part 3 obtained by two methods).**

1. For every $L\ge1$, the gauge classes of flat $G$-connections on $(\mathbb Z/L)^3$ correspond bijectively to $\mathrm{Hom}(\mathbb Z^3,G)/G$, the triples of pairwise commuting elements up to simultaneous conjugation, through the holonomies around the three cycles of the torus. The same holds for $(\mathbb Z/L)^2$ and $\mathbb Z^2$.
2. $|\mathrm{Hom}(\mathbb Z^m,G)|=64^m+64(3^m-1)$, which is $192$, $4608$, $263808$, $16782336$ for $m=1,2,3,4$.
3. $|\mathrm{Hom}(\mathbb Z^m,G)/G|=(64^m-1)/3+3^m$, which is $24$, $1374$, $87408$ for $m=1,2,3$. The classes are of two kinds:
   - all holonomies are translations, $(\tau_{v_1},\dots,\tau_{v_m})$, and the class is $\{(\tau_{\omega^jv_1},\dots,\tau_{\omega^jv_m})\}$: one class of size 1 and $(64^m-1)/3$ classes of size 3, so $1366$ classes for $m=2$ and $87382$ for $m=3$;
   - some holonomy is a homothety: then all of them are powers of one gated phase, and for each non-zero winding vector $(k_1,\dots,k_m)\in(\mathbb Z/3)^m$ there is exactly one class, $\{(\mathcal R_{\omega,a}^{k_1},\dots,\mathcal R_{\omega,a}^{k_m}):a=0,\dots,63\}$, of size 64. That gives $8$ classes for $m=2$ and $26$ for $m=3$.
4. The classes containing a connection with values in one subgroup $\langle\mathcal R_{\omega,a}\rangle$, those of Theorem 3, are $3^m$ in number: 27 on $(\mathbb Z/L)^3$, labelled by the winding vector.
5. If only the translations are admitted as gauge transformations, the number of classes is $64^m+3^m-1$, which is $4104$ for $m=2$ and $262170$ for $m=3$.
6. The number of flat $G$-connections on $(\mathbb Z/L)^3$ itself is $263808\cdot192^{L^3-1}$.

*Proof.* Part 1 is the usual reduction. Fix a base site $x_0$ and a spanning tree. A gauge transformation with $g(x_0)=\mathrm{id}$ is uniquely determined by requiring $U=\mathrm{id}$ on the tree edges; the values on the other links then form a homomorphism from the fundamental group of the 2-complex, which is $\mathbb Z^3$, to $G$, and every homomorphism arises from exactly one such connection. The remaining gauge freedom is a constant $g$, which conjugates. The gauge transformations with $g(x_0)=\mathrm{id}$ act freely, since $g(y)=U_{xy}\,g(x)\,U_{xy}^{-1}$ along a path from $x_0$ forces $g=\mathrm{id}$, and each of their orbits contains exactly one connection that is $\mathrm{id}$ on the tree; this gives part 6.

For parts 2 and 3: a commuting tuple generates an abelian subgroup. If it contains a homothety $h$, it lies in $C_G(h)=\langle h\rangle$, a Sylow 3-subgroup $\langle\mathcal R_{\omega,a}\rangle$, and two of these meet only in $\mathrm{id}$. So there are $64^m$ tuples in $V$ and $64(3^m-1)$ others. $G$ acts on tuples in $V$ through $w\mapsto\omega w$, freely except at $0$, which gives $1+(64^m-1)/3$ orbits. $G$ permutes the 64 Sylow subgroups transitively, and the stabilizer of one of them is the subgroup itself, which is abelian and fixes its own tuples; so the non-trivial tuples inside the Sylow subgroups form $3^m-1$ orbits of size 64, one for each winding vector. Part 4 counts these together with the trivial class. For part 5 the translations fix every tuple in $V$ and permute the 64 Sylow subgroups simply transitively. $\square$

The replay enumerates all commuting $m$-tuples for $m=1,2,3$, marks the orbit of each new tuple under the 192 conjugations, and checks the number and sizes of the orbits and their values of $\varphi$. Independently it evaluates Burnside's lemma, $|\mathrm{Hom}(\mathbb Z^m,G)/G|=\frac1{|G|}\sum_{g\in G}|\mathrm{Hom}(\mathbb Z^m,C_G(g))|$, by counting commuting tuples inside each centralizer, and the analogous sum over the 64 translations for part 5. It also checks the representatives of part 3 for all 26 winding vectors and on 2000 random triples of translations.

**Table 1.** Commuting tuples and their classes ($m=1$: conjugacy classes; $m=2$: flat connections on a 2-torus; $m=3$: on a 3-torus).

| $m$ | $\lvert\mathrm{Hom}(\mathbb Z^m,G)\rvert$ | classes under $G$ | holonomies all translations | some holonomy a homothety | values in one $\langle\mathcal R_{\omega,a}\rangle$ | classes under translations only |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 192 | 24 | 22 | 2 | 3 | 66 |
| 2 | 4608 | 1374 | 1366 | 8 | 9 | 4104 |
| 3 | 263808 | 87408 | 87382 | 26 | 27 | 262170 |

## 6. Class functions

**Remark 2 (derivation and exhaustive computation).** A plaquette weight that is invariant under gauge transformations is a function of the conjugacy class of the plaquette holonomy, that is, an element of the 24-dimensional space of class functions on $G$. For $u\in V$ let $\lambda_u(\tau_v)=(-1)^{u\cdot v}$, with the dot product of $\mathbb F_2^6$. The induced character is $\chi_u(\tau_v)=\sum_{j=0}^{2}(-1)^{u\cdot\omega^jv}$ and $\chi_u=0$ off $V$. For $u\ne0$ the replay finds $\sum_{v}\chi_u(\tau_v)^2=192$, so $\chi_u$ is irreducible; the 63 vectors $u\ne0$ give 21 distinct, mutually orthogonal characters of degree 3. With the three linear characters $g\mapsto\zeta^{j\varphi(g)}$, $\zeta=e^{2\pi i/3}$, these are 24 irreducible characters, as many as there are classes, so they are all; and $3\cdot1^2+21\cdot3^2=192$. Each $\chi_u$ takes the value 3 on exactly 16 translations, so its representation is trivial on them, and the linear characters are trivial on $V$. Hence $G$ has no faithful irreducible representation, and a weight built from a single irreducible character cannot tell all holonomy classes apart. The permutation character of the 64 addresses, faithful but reducible, takes the values 64, 0 and 1 on the identity, the other translations and the homotheties.

## 7. Scope

- The finite results concern the maps exactly as printed in Sections 38.53.1 and 39.20.3, acting on 64 addresses. Section 1.3 fixes one standard notion of lattice connection, gauge transformation and holonomy; the problem does not define these terms, and other notions are not treated.
- The problem does not fix the transport rule between cells. Two rules are worked out: the literal composition of Theorem 3, under which the centres are pure gauge and only a $C_3$ gate field remains, and the fixed-address rule of Example 1, under which translation-valued field strength appears. Other rules, and the question of which rule the model should adopt, are not decided here.
- No dynamics for the centres $a_i(t)$ or for the gate counts is given or derived; the book specifies none.
- No effective action is derived. Choosing a transport rule, a dynamics and a gauge-invariant plaquette weight (Remark 2), and taking a coarse-grained or continuum limit, are modelling steps that remain open.
- Flat connections are counted on the periodic cubic lattice of Section 1.3 only; other boundary conditions, lattices and the counting of non-flat configurations are not treated.
