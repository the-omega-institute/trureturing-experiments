# Two probes and the 4096-element monoid

Let $M$ be a monoid of maps from a finite set $X$ to itself. Two points $p,p'$ form a *good pair* when every element of $M$ is determined by its values at $p$ and $p'$ and every pair of values occurs, that is, when $f\mapsto(f(p),f(p'))$ is a bijection from $M$ onto $X\times X$. In §38.58 of *Geometric Intuition of Quantum Computing*, the monoid $\mathcal M_{4096}$ of coordinatewise $\mathbb F_4$-affine maps of $\{0,\dots,63\}=\mathbb F_4^3$ has the good pair $(0,21)$. That section singles it out by imposing coordinatewise $\mathbb F_4$-affine linearity on top of three-axis independence. This note asks how much of that structure two probes force by themselves.

- On a single axis, if every pair of distinct points is good, $M$ consists of the constant maps and a sharply 2-transitive group (Theorem 1; derivation, and an exhaustive search for 2 to 6 points).
- On a product of axes, if the good pairs are exactly the pairs that differ in every coordinate and $M$ acts axis by axis, then $M$ is a product of such one-axis monoids (Theorem B; derivation).
- On $\{0,\dots,63\}$, three-axis independence together with goodness of every pair that differs in all three coordinates gives $\mathcal M_{4096}$, and neither condition can be dropped (Theorem S; derivation and exhaustive computation).
- Without three-axis independence, if the good pairs are exactly the pairs that differ in all three coordinates, the unit group is $A_4^3$, the 64 constants are present and every coordinate reads a single axis (Theorem A; derivation using one exhaustive computation and one result from the literature). There are 529 such monoids in 28 classes (exhaustive computation), and $\mathcal M_{4096}$ is the only regular one (derivation, confirmed by exhaustive computation). The cross-axis monoid $N_1$ is one of the others.

Evidence is stated with each result. *Derivation* means that the proof is written out here. *Exhaustive computation* means a finite search or count, done by the replay unless stated otherwise. *Literature, from memory* means a published result recalled without consulting the original. Every derivation in this note was reread step by step by a second reader. The small-set counts at the end of §10 come from one separate program and were not reproduced.

## Replay

From the repository root, run the [standard-library replay](replay/two-probe-monoid-certificate.py) with Python 3.10 or later.

~~~sh
python3 -B experiments/quantum-geometry/replay/two-probe-monoid-certificate.py
python3 -B experiments/quantum-geometry/replay/two-probe-monoid-certificate.py --controls
~~~

The first command checks the counts below in five numbered parts and ends with `RESULT: as stated`; any discrepancy raises an exception and gives a nonzero exit status. It runs in well under a minute on one core. The second command passes five altered inputs to the same checks and confirms that each is rejected: the one-axis search with only the pair $(0,1)$ required good, the graph $(X,\mathcal P)$ of §6 with one extra edge, the data of $\mathcal M_{4096}$ with one parity flipped, $N_1$ with one value changed, and $\mathbb F_{64}$ built from the reducible polynomial $t^6+1$.

## 1. Definitions

A *transformation monoid* $M$ on a finite set $X$ with at least two points is a set of maps $X\to X$ that contains the identity and is closed under composition. For points $p,p'$ write $\mathrm{ev}_{p,p'}\colon M\to X^2$, $f\mapsto(f(p),f(p'))$. The ordered pair $(p,p')$ is *good* when $\mathrm{ev}_{p,p'}$ is a bijection: the two probes determine the element, and every pair of values occurs. A pair $(u,u)$ is never good. Write $\Gamma$ for the set of good pairs and $G=M\cap\mathrm{Sym}(X)$ for the group of units; if $f\in G$ has order $k$, then $f^{-1}=f^{k-1}\in M$. When a good pair $(p,p')$ is fixed, $f_{u,v}$ is the element with $f(p)=u$ and $f(p')=v$. An element $h$ is *regular* when $h\circ y\circ h=h$ for some $y\in M$, and $M$ is regular when all its elements are.

Let $X=X_1\times\dots\times X_d$ with $n_i=\lvert X_i\rvert\ge2$. The *type* of a pair $(u,v)$ is the set of coordinates $i$ with $u_i\ne v_i$. Write $\mathcal P$ for the set of pairs of type $\{1,\dots,d\}$, the pairs that differ in every coordinate. When the base pair $(p,p')$ lies in $\mathcal P$, the type of an element $h$ is the type of $(h(p),h(p'))$. $M$ is *axis-wise* when each coordinate $h(x)_i$ depends only on $x_i$ for every $h\in M$.

The cube is $X=\{0,1,2,3\}^3$, with the point $(x_1,x_2,x_3)$ coded as $x_1+4x_2+16x_3$; thus $0=(0,0,0)$, $21=(1,1,1)$ and $42=(2,2,2)$. In $\mathbb F_4=\{0,1,2,3\}$ addition is bitwise exclusive or, written $\oplus$, and $2\cdot2=3$, $2\cdot3=1$, $3\cdot3=2$. For $a,x\in\mathbb F_4^3$, $a\odot x$ is the coordinatewise product, and

$$
\mathcal M_{4096}=\{\,x\mapsto a\odot x\oplus b:\ a,b\in\mathbb F_4^3\,\}.
$$

Its elements satisfy $f(0)=b$ and $f(21)=a\oplus b$, so $(0,21)$ is a good pair. On the cube the base pair is $(p,p')=(0,21)$. $A_4$ is the group of even permutations of $\{0,1,2,3\}$, and $A_4^3$ acts on the cube coordinate by coordinate. The graph $(X,\mathcal P)$ joins two points when they differ in all three coordinates; it is the direct product $K_4\times K_4\times K_4$ of three complete graphs on four vertices. $N(u)$ is the set of the 27 neighbours of $u$.

## 2. A general lemma

**Lemma 1.** Let $(p,p')$ be a good pair.

- (a) An element $f$ is a unit if and only if $(f(p),f(p'))$ is good.
- (b) $G$ acts on $\Gamma$ by $g\cdot(u,v)=(g(u),g(v))$, and this action is regular. In particular $\lvert G\rvert=\lvert\Gamma\rvert$.
- (c) The image of a non-unit contains no good pair.

*Proof.* (a) If $f\in G$, then $h\mapsto h\circ f$ is a bijection of $M$ with inverse $h\mapsto h\circ f^{-1}$, and $\mathrm{ev}_{f(p),f(p')}(h)=\mathrm{ev}_{p,p'}(h\circ f)$. So $\mathrm{ev}_{f(p),f(p')}$ is a composite of two bijections. Conversely, if $(f(p),f(p'))$ is good, the same identity shows that $h\mapsto h\circ f$ is a bijection of $M$. Some $h$ then satisfies $h\circ f=\mathrm{id}$, so $f$ is injective and therefore a bijection of $X$.

(b) For $g\in G$ we have $\mathrm{ev}_{g(u),g(v)}(h)=\mathrm{ev}_{u,v}(h\circ g)$, so $(u,v)$ is good exactly when $(g(u),g(v))$ is. The orbit map $g\mapsto(g(p),g(p'))$ is the restriction of $\mathrm{ev}_{p,p'}$, hence injective, and by (a) its image is $\Gamma$. So $G$ is transitive on $\Gamma$ and the stabilizer of $(p,p')$ is trivial. All stabilizers are conjugate, so the action is regular.

(c) Suppose $(a,b)=(h(x),h(y))$ is good. The element $h\circ f_{x,y}$ takes the values $(a,b)$ at $(p,p')$, so it equals $f_{a,b}$, a unit by (a). Then $h$ is surjective and therefore a bijection. ∎

*Evidence:* derivation.

## 3. One axis

**Theorem 1.** Let $\lvert X\rvert=q\ge2$ and suppose that every pair of distinct points is good. Then $M$ consists of the $q$ constant maps and a group $G$ of order $q(q-1)$ acting sharply 2-transitively on $X$. Conversely, for every sharply 2-transitive group $G$ on $X$, the constant maps together with $G$ form a monoid in which every pair of distinct points is good.

*Proof.* Let $f$ be non-injective, with $f(x)=f(x')=u$ for some $x\ne x'$, and suppose $f(y)=w\ne u$. Because $(u,w)$ is good, there are $h,h'\in M$ with $h(u)=h'(u)$ and $h(w)\ne h'(w)$. The elements $h\circ f$ and $h'\circ f$ both take the value $h(u)$ at $x$ and at $x'$. As $(x,x')$ is good, $h\circ f=h'\circ f$, which fails at $y$. So every non-injective element is constant. Each $f_{u,u}$ is non-injective, hence equal to the constant $u$. So all $q$ constants lie in $M$ and all other elements are bijections. By Lemma 1(b), $G$ acts regularly on $\Gamma$, here the set of all $q(q-1)$ ordered pairs of distinct points. That is, $G$ is sharply 2-transitive.

Conversely, a constant composed with any map on either side is constant, so the constants together with $G$ form a monoid. For $u\ne v$, $\mathrm{ev}_{u,v}$ sends the constants onto the diagonal of $X^2$ and $G$ bijectively onto the pairs off the diagonal. ∎

*Evidence:* derivation. Part 1 of the replay is an exhaustive computation for $q=2,\dots,6$. A backtracking search assumes only closure, the identity and goodness of every pair. It finds 1, 1, 1, 6 and 0 monoids, each of the stated form. For $q\le5$ their unit groups coincide with the sharply 2-transitive subgroups of $S_q$ found by a separate enumeration of two-generator subgroups.

## 4. Several axes

**Theorem B.** Let $X=X_1\times\dots\times X_d$ with all $n_i\ge2$, and suppose that the good pairs of $M$ are exactly $\mathcal P$. If $M$ is axis-wise, then

$$
M=M_1\times\dots\times M_d,\qquad M_i=\{\text{constant maps of }X_i\}\cup G_i,
$$

with each $G_i$ sharply 2-transitive on $X_i$. Conversely, every such product is axis-wise and its good pairs are exactly $\mathcal P$.

*Proof.* Fix $(p,p')\in\mathcal P$ and write $[d]=\{1,\dots,d\}$. For $S\subseteq[d]$ let $q^S$ agree with $p'$ on $S$ and with $p$ off $S$, and put $e^S=f_{p,q^S}$. For an axis-wise map $h$ write $h_i$ for its $i$-th component.

1. *Each coordinate carries a 2-transitive group.* The components of a unit are bijections. $G$ is transitive on $\mathcal P$ by Lemma 1(b). The projection of $\mathcal P$ onto the pairs of distinct points of $X_i$ is onto and compatible with $G$. So the components $g_i$, $g\in G$, form a 2-transitive group on $X_i$.
2. *Off $S$, the components of $e^S$ are constant.* First let $S=[d]\setminus\{i\}$. The pair $(p,q^S)$ agrees in coordinate $i$, so it is not good. By Lemma 1(a), $e^S$ is not a unit, and by Lemma 1(c) its image $\prod_je^S_j(X_j)$ contains no pair from $\mathcal P$. For $j\ne i$, $e^S_j(X_j)$ contains the two values $p_j\ne p'_j$. If $e^S_i(X_i)$ contained two values, the image would contain a pair from $\mathcal P$. So $e^S_i$ is the constant $p_i$, and for $j\ne i$ the component $e^S_j$ fixes $p_j$ and $p'_j$. For general $S$, compose the elements $e^{[d]\setminus\{i\}}$ with $i\notin S$. Each fixes $p$, and on points whose coordinates lie in $\{p_j,p'_j\}$ each sets coordinate $i$ to $p_i$ and keeps the other coordinates. So the composite takes the values $(p,q^S)$ at $(p,p')$ and equals $e^S$. Its component $i\notin S$ has a constant factor and is therefore the constant $p_i$.
3. *Every element of type $S$ is $g\circ e^S$ for some $g\in G$.* Let $(a,b)$ have type $S$. Choose $c$ with $c_i=b_i$ for $i\in S$ and $c_i\ne a_i$ for $i\notin S$. Then $(a,c)\in\mathcal P$. Some $g\in G$ sends $(p,p')$ to $(a,c)$, and then $g(q^S)=b$. So $f_{a,b}=g\circ e^S$.
4. *On $S$, the components of $e^S$ are identities.* By step 2, $e^S$ fixes $p$ and $q^S$, so $e^S\circ e^S=e^S$ and every component is idempotent. Let $j\in S$ and suppose $e^S_j(x)=e^S_j(y)$ with $x\ne y$. By step 1 choose $g\in G$ with $g_j(p_j)=x$ and $g_j(p'_j)=y$. The element $e^S\circ g$ has equal $j$-th values at $p$ and $p'$ and is constant off $S$, so its type $T$ lies in $S\setminus\{j\}$. By step 3, $e^S\circ g=g'\circ e^T$ with $g'\in G$. In coordinate $j$ this reads $e^S_j\circ g_j=g'_j\circ e^T_j$, which is constant by step 2. So $e^S_j$ is constant, contradicting $e^S_j(p_j)=p_j\ne p'_j=e^S_j(p'_j)$. Hence $e^S_j$ is an injective idempotent, the identity.
5. *Stabilizers.* By steps 2 and 4, $g\circ e^S=e^S$ exactly when $g_i=\mathrm{id}$ for $i\in S$ and $g_i(p_i)=p_i$ for $i\notin S$. By step 3, $g\mapsto g\circ e^S$ maps $G$ onto the elements of type $S$. These correspond to the pairs of type $S$, of which there are $\prod_{i\in S}n_i(n_i-1)\prod_{i\notin S}n_i$. Since $\lvert G\rvert=\lvert\mathcal P\rvert=\prod_in_i(n_i-1)$, the stabilizer of $e^S$ has order $\prod_{i\notin S}(n_i-1)$. For $S=[d]\setminus\{j\}$ this is $K^j=\{g\in G:\ g_i=\mathrm{id}\ (i\ne j),\ g_j(p_j)=p_j\}$, of order $n_j-1$. If an element of $K^j$ fixes some $y\ne p_j$, it fixes $p$ and the point obtained from $p'$ by replacing coordinate $j$ with $y$. That pair lies in $\mathcal P$, so by Lemma 1(b) the element is the identity. Hence $K^j$ acts regularly on $X_j\setminus\{p_j\}$.
6. *The pure-axis group $P^j=\{g\in G:\ g_i=\mathrm{id}\ (i\ne j)\}$ is sharply 2-transitive on $X_j$.* Its stabilizer of $p_j$ is $K^j$.
   - Case $n_j\ge3$. For $c\in X_j$ choose $g\in G$ with $g_j(p_j)=c$ by step 1. The conjugate $gK^jg^{-1}$ lies in $P^j$, fixes $c$ and acts regularly on $X_j\setminus\{c\}$. Given $t\ne p_j$, choose $c\notin\{p_j,t\}$; some element of $gK^jg^{-1}$ then sends $p_j$ to $t$. So $P^j$ is transitive, its order is $n_j(n_j-1)$, and its point stabilizers act regularly on the other points: $P^j$ is sharply 2-transitive.
   - Case $n_j=2$. Here $K^j$ is trivial. Because $G$ is transitive on $\mathcal P$, some $g\in G$ sends $p$ to $p$ with coordinate $j$ replaced by $p'_j$, and $p'$ to $p'$ with coordinate $j$ replaced by $p_j$. Its component $g_j$ exchanges the two points of $X_j$, and each other component fixes $p_i$ and $p'_i$. Let $e=e^{[d]\setminus\{j\}}$ and $q=q^{[d]\setminus\{j\}}$. The point $g^{-1}(p)$ is $p$ with coordinate $j$ replaced by $p'_j$, which $e$ sends to $p$ by steps 2 and 4. The point $g^{-1}(p')$ is $q$, which $e$ fixes, and $g(q)=p'$. So $g\circ e\circ g^{-1}$ and $g\circ e$ both take the values $(g(p),p')$ at $(p,p')$, and they are equal. Hence $e\circ g^{-1}=e$, and so $e=e\circ g$. The components of $e$ off $j$ are identities by step 4, so $g_i=\mathrm{id}$ for $i\ne j$. Thus the exchange lies in $P^j$, and $P^j=\mathrm{Sym}(X_j)$ is sharply 2-transitive.
7. *Conclusion.* The groups $P^j$ act on different coordinates, so $\prod_jP^j\le G$. Its order $\prod_jn_j(n_j-1)$ equals $\lvert G\rvert$, so $G=\prod_jP^j$. By step 3, $M=\bigcup_SG\circ e^S$. By steps 2 and 4 and the transitivity of each $P^i$, the set $G\circ e^S$ consists of the maps whose components are elements of $P^i$ for $i\in S$ and arbitrary constants for $i\notin S$, chosen independently. So $M=\prod_i(\text{constants}\cup P^i)$.

For the converse, $\mathrm{ev}_{u,v}$ on a product is the product of the maps $\mathrm{ev}_{u_i,v_i}$ on the factors. On constants together with $G_i$, $\mathrm{ev}_{a,b}$ is a bijection when $a\ne b$ and misses the off-diagonal pairs when $a=b$. So $(u,v)$ is good exactly when it lies in $\mathcal P$. ∎

*Evidence:* derivation.

Finite sharply 2-transitive groups correspond to finite near-fields, so the factors are affine groups of near-fields (literature, from memory; the classification of finite near-fields is due to Zassenhaus; original not consulted). The proofs here do not use this.

## 5. The 4096-element monoid

**Theorem S.** Let $M$ be a transformation monoid on $\{0,\dots,63\}=\mathbb F_4^3$ such that

- (S1) every element of $M$ is axis-wise (three-axis independence), and
- (S2) every pair of points that differ in all three coordinates is good.

Then $M=\mathcal M_{4096}$.

*Proof.* Under (S1), if $u_i=v_i$ then $f(u)_i=f(v)_i$ for every $f\in M$. So $\mathrm{ev}_{u,v}$ misses every pair of values that differ in coordinate $i$, and $\Gamma\subseteq\mathcal P$. Together with (S2), $\Gamma=\mathcal P$. By Theorem B, $M=\prod_i(\text{constants}\cup G_i)$ with $G_i$ sharply 2-transitive on $\{0,1,2,3\}$, hence of order 12. The only subgroup of order 12 in $S_4$ is $A_4$. A subgroup of index 2 contains the square of every element, every 3-cycle is the square of its inverse, and the 3-cycles generate $A_4$. The maps $x\mapsto ax\oplus b$ with $a\ne0$ form a group of 12 permutations of $\mathbb F_4$, which is therefore also $A_4$. So $M=\prod_i(\text{constants}\cup\{x\mapsto ax\oplus b:\ a\ne0\})=\mathcal M_{4096}$. ∎

*Evidence:* derivation. Part 2 of the replay also lists the 12 maps $x\mapsto ax\oplus b$, $a\ne0$, and compares them with the even permutations.

Neither condition can be dropped. The cross-axis monoid $N_1$ of §7 and $\mathrm{Aff}(\mathbb F_{64})$ satisfy (S2) but not (S1). The axis-wise monoid $\mathrm{Aff}(\mathbb Z/4)^3$ satisfies (S1) and has the good pair $(0,21)$, yet $(0,42)$ is not good. Section 8 gives the details.

## 6. Good pairs exactly $\mathcal P$, without the axis condition

Two facts about the graph $(X,\mathcal P)$ on the cube are used.

- (F1) The graph has exactly 72 proper colourings with the colours $0,1,2,3$, and each has the form $x\mapsto\varphi(x_i)$ for an axis $i$ and a permutation $\varphi$. The four points $(c,c,c)$ are pairwise adjacent, so there is no proper colouring with three colours. *Evidence:* exhaustive computation (replay part 2, a backtracking search without symmetry reduction). For direct powers of $K_n$ with $n\ge3$ in general, this is a theorem of Greenwell and Lovász (literature, from memory; original not consulted); the proofs here use only the computation.
- (F2) The automorphism group of the graph is $S_4\wr S_3$, which permutes each coordinate and permutes the axes. Two distinct points with $k$ equal coordinates have $3^k2^{3-k}$ common neighbours, that is 8, 12 or 18 for $k=0,1,2$. So every automorphism preserves the number of equal coordinates, which is the Hamming distance, and is an automorphism of the Hamming graph $H(3,4)$ joining points that differ in one coordinate. Conversely, automorphisms of $H(3,4)$ preserve Hamming distance, and $\mathcal P$ is the set of pairs at distance 3. *Evidence:* derivation for the reduction, with the counts 8, 12, 18 also checked in replay part 2. That $\mathrm{Aut}\,H(3,4)=S_4\wr S_3$ is literature, from memory; original not consulted.

**Theorem A.** Let $M$ be a transformation monoid on $\{0,1,2,3\}^3$ whose good pairs are exactly $\mathcal P$, and use the base pair $(0,21)$.

1. $G=A_4^3$. Each unit permutes each coordinate by an even permutation and does not move the axes.
2. All 64 constant maps lie in $M$.
3. Every coordinate $h(x)_i$ of every $h\in M$ is either constant or equal to $\chi(x_m)$ for an axis $m$ and a permutation $\chi$ of $\{0,1,2,3\}$. It is constant exactly when $h(0)_i=h(21)_i$, so the type of $h$ is the set of its non-constant coordinates.
4. The axis read depends only on the type. There are *reading data*: for each nonempty $S\subseteq\{1,2,3\}$, a map $m_S\colon S\to\{1,2,3\}$ and parities $\varepsilon_S\colon S\to\{0,1\}$, with $m_{\{1,2,3\}}$ the identity and $\varepsilon_{\{1,2,3\}}=0$. The elements of type $S$ are exactly the maps $x\mapsto y$ with
   $$
   y_i=\sigma_i(x_{m_S(i)})\ \ (i\in S),\qquad y_i=c_i\ \ (i\notin S),
   $$
   where each $\sigma_i$ is a permutation of parity $\varepsilon_S(i)$ and each $c_i$ is a constant, all chosen independently. The elements of empty type are the constants.
5. Conversely, reading data that satisfy the following closure condition define a monoid whose good pairs are exactly $\mathcal P$. For nonempty $S,S'$ let $S''=\{i\in S':\ m_{S'}(i)\in S\}$. Then for every $i\in S''$
   $$
   m_{S''}(i)=m_S(m_{S'}(i)),\qquad \varepsilon_{S''}(i)\equiv\varepsilon_{S'}(i)+\varepsilon_S(m_{S'}(i))\pmod 2 .
   $$
   This is what composition gives when an element of type $S'$ is applied after one of type $S$.
6. There are 529 closed reading data, hence 529 monoids whose good pairs are exactly $\mathcal P$. Under conjugation by $S_4\wr S_3$ they fall into 28 classes.

*Evidence:* derivation for items 1 to 5, using (F1) and (F2); exhaustive computation for item 6 (replay part 3).

*Proof.* Write $p=0$ and $p'=21$.

*Step 1: units and point stabilizers.* By Lemma 1(b), $G$ acts regularly on $\mathcal P$, so $\lvert G\rvert=64\cdot27=1728$. Every point is the first entry of a pair in $\mathcal P$, so $G$ is transitive on $X$ and each point stabilizer $G_u$ has order 27. An element of $G_u$ that fixes a neighbour $v$ fixes the good pair $(u,v)$ and is the identity, so $G_u$ acts regularly on the 27 points of $N(u)$. Units preserve $\Gamma=\mathcal P$ by Lemma 1(b), so by (F2) $G\le S_4\wr S_3$, and $G_u$ lies in the stabilizer $H_u$ of $u$ in $S_4\wr S_3$, a group of order $6^3\cdot6=2^4\cdot3^4$. Let $B(u)$ be the subgroup of $S_4^3$ whose $i$-th component, for each $i$, lies in the cyclic group of order 3 that permutes the three points other than $u_i$. It is abelian of order 27, and it is the unique Sylow 3-subgroup of the stabilizer $\prod_i\mathrm{Sym}(\{0,1,2,3\}\setminus\{u_i\})$ of $u$ in $S_4^3$. Conjugation by an element of $H_u$ permutes its three factors as that element permutes the axes. So $B(u)$ is normal in $H_u$ and lies in every Sylow 3-subgroup $Q$ of $H_u$. Such a $Q$ has order 81. Its intersection with $S_4^3$ is a 3-subgroup of the stabilizer of $u$ in $S_4^3$ that contains $B(u)$, so it equals $B(u)$. Hence $Q/B(u)$, of order 3, embeds in the group $S_3$ of axis permutations, and the elements of $Q\setminus B(u)$ permute the axes by a 3-cycle. The 3-group $G_u$ lies in some $Q$. If $G_u\subseteq B(u)$, the orders give $G_u=B(u)$. Otherwise $G_u$ is *twisted*: it contains an element that permutes the axes by a 3-cycle, $G_uB(u)=Q$, and $V=G_u\cap B(u)$ has order $27\cdot27/81=9$.

*Step 2: constants.* Let $e=f_{u,u}$ and let $w\ne u$ lie in $e(X)$. For $g\in G_u$, $g\circ e$ takes the values $(u,u)$ at $(p,p')$, so $g\circ e=e$ and $g$ fixes $w$. Thus $G_u\le G_w$, and both have order 27, so $G_u=G_w$. Then $N(u)\cap N(w)$ is invariant under $G_u$, which acts freely on $N(u)$. So 27 divides $\lvert N(u)\cap N(w)\rvert\in\{8,12,18\}$, which is impossible. Hence $f_{u,u}$ is the constant $u$ for every $u$.

*Step 3: non-constant elements separate adjacent points.* If $h(x)=h(y)=c$ for some $(x,y)\in\mathcal P$, then $h\circ f_{x,y}=f_{c,c}$ is constant by step 2. Since $f_{x,y}$ is a unit by Lemma 1(a), $h$ itself is constant.

*Step 4: no point stabilizer is twisted.* Suppose $G_u$ is twisted and $\gamma\in G_u$ permutes the axes by a 3-cycle $\pi$. $B(u)$ is the product of three coordinate subgroups of order 3, which conjugation by $\gamma$ permutes cyclically. $V$ is normal in $G_u$, so this conjugation preserves it. Let $v$ differ from $u$ only in coordinate $s$. An element of $G_u\setminus V$ permutes the axes by a 3-cycle, so it sends the line through $u$ in direction $s$ to a line in another direction and does not fix $v$. An element of $V$ fixes $v$ exactly when its component in coordinate $s$ is trivial, because a nontrivial power of a 3-cycle fixing $u_s$ moves $v_s$. Hence $G_{u,v}=V\cap D_s$, where $D_s$ consists of the elements of $B(u)$ that are trivial in coordinate $s$. Conjugation by $\gamma$ sends $D_s$ to $D_{\pi(s)}\ne D_s$, so $V\ne D_s$. Two distinct subgroups of order 9 of $B(u)$ meet in a subgroup of order 3, so $G_{u,v}$ has order 3. Its nontrivial elements are nontrivial in both coordinates other than $s$. Otherwise $V$ would contain a coordinate subgroup, then all three by invariance under $\gamma$, and $V=B(u)$. So the fixed points of $G_{u,v}$ are exactly the four points of the line $\ell$ through $u$ and $v$.

For $g\in G_{u,v}$ we have $g\circ f_{u,v}=f_{u,v}$, so $f_{u,v}(X)\subseteq\ell$. By step 3, $f_{u,v}$ is a proper colouring of the graph with the four points of $\ell$ as colours. By (F1) it reads a single axis $t$: $f_{u,v}(x)$ depends only on $x_t$, bijectively.

Through $\gamma$, $G_u$ permutes the three lines through $u$ transitively. Since $V\not\subseteq D_s$, some element of $V$ permutes the three other points of $\ell$ cyclically. So $G_u$ is transitive on the 9 points at Hamming distance 1 from $u$, and $G$ is transitive on the 576 ordered pairs at distance 1. Now $f_{g(u),g(v)}=g\circ f_{u,v}$, and composing on the left with a unit does not change which input axis is read. So $f_{a,b}$ reads axis $t$ for every pair $(a,b)$ at distance 1.

Finally $f_{u,v}\circ\gamma$ has its image in $\ell$. It takes different values at $p$ and $p'$ by step 3, because $(\gamma(p),\gamma(p'))\in\mathcal P$. So it is $f_{a,b}$ for a pair at distance 1 and reads axis $t$. But it reads the axis that $\gamma$ moves to $t$, which is not $t$. This contradiction shows that no $G_u$ is twisted.

*Step 5: $G=A_4^3$.* By step 4, $G_u=B(u)$ for every $u$. So for each coordinate $i$ and each value $a$, $G$ contains the 3-cycles of coordinate $i$ that fix $a$, acting trivially on the other coordinates. These generate $A_4$ on coordinate $i$, so $G\supseteq A_4^3$. Both groups have order 1728.

*Step 6: each coordinate reads one axis.* Let $h=f_{u,v}$ have type $S$.

- For $i\notin S$, the elements of $A_4^3$ that act only on coordinate $i$ and fix $u_i=v_i$ fix $u$ and $v$, so they fix $h(X)$ pointwise. Their common fixed points have coordinate $i$ equal to $u_i$. So $h(x)_i=u_i$ for all $x$.
- If $S=\{i\}$, the other two coordinates of $h$ are constant. By step 3, $x\mapsto h(x)_i$ is a proper colouring, and by (F1) it equals $\chi(x_m)$.
- If $S=\{i,j\}$, suppose $h(x)_j=h(y)_j$ for some $(x,y)\in\mathcal P$. Take $g\in G$ with $g(p)=x$ and $g(p')=y$. By step 3, $h\circ g$ is not constant, and its type is $\{i\}$. By the first case its image lies on a line in direction $i$. But $h\circ g$ has the same image as $h$, which contains $u$ and $v$, and these differ in coordinate $j$. So both coordinates in $S$ are proper colourings and each reads one axis by (F1).
- If $S=\{1,2,3\}$, then $h$ is a unit and lies in $A_4^3$.

In each case the coordinates in $S$ are non-constant and those outside $S$ are constant, which is the last clause of item 3.

*Step 7: reading data and the converse.* $A_4$ is 2-transitive on $\{0,1,2,3\}$, so $A_4^3$ is transitive on the pairs of each type. If $(u',v')=(g(u),g(v))$ with $g\in G$, then $f_{u',v'}=g\circ f_{u,v}$. Composing on the left with $g$ keeps the axis read in each coordinate and replaces $\chi_i$ by $g_i\circ\chi_i$, which has the same parity. So the axis read and the parity depend only on the type, and we call them $m_S(i)$ and $\varepsilon_S(i)$. For $S=\{1,2,3\}$ they are the identity and 0, by step 5. Item 4 describes $12^{\lvert S\rvert}4^{3-\lvert S\rvert}=64\cdot3^{\lvert S\rvert}$ maps. This is also the number of pairs of type $S$, hence of elements of type $S$, and all those elements are among the described maps. So the elements of type $S$ are exactly these maps. Composing two such maps coordinate by coordinate gives the closure condition of item 5.

For the converse, let $M$ be the set that item 4 defines from closed data. It contains the identity and $A_4^3$. The closure condition says that it is closed under composition, where an empty $S''$ gives a constant. Within a type $S$, an element is determined by its values at $p$ and $p'$, because each coset of $A_4$ in $S_4$ acts sharply 2-transitively. These values run over all pairs of type $S$, so $(p,p')$ is good. Every pair of $\mathcal P$ is the image of $(p,p')$ under $A_4^3$ and is therefore good. If $u_i=v_i$, units preserve this equality and non-units have a constant coordinate. So the image of $\mathrm{ev}_{u,v}$ contains no pair of $\mathcal P$ and is not onto. Hence the good pairs are exactly $\mathcal P$.

*Step 8: counting.* Each $m_S$ with one element has three choices and each with two elements has nine, so there are $3^3\cdot9^3=19683$ candidate reading families. Part 3 of the replay finds 58 that satisfy the condition on $m$, and 529 closed data $(m,\varepsilon)$ in all. By items 4 and 5, closed data and monoids with good pairs exactly $\mathcal P$ correspond one to one. Conjugation by $S_4\wr S_3$ preserves $\mathcal P$, so it permutes these monoids. Conjugation by an element of $A_4^3\subseteq M$ fixes each monoid, so $S_4\wr S_3$ acts through a group of order 48. An odd permutation of coordinate $k$ adds to $\varepsilon_S(i)$ the number of the indices $i$ and $m_S(i)$ that equal $k$. A permutation of the axes relabels the data. The replay finds 28 orbits. For one monoid in each orbit, part 4 of the replay writes out all 4096 maps and checks that they form a monoid with good pairs exactly $\mathcal P$. ∎

## 7. The cross-axis monoid $N_1$

For $a\in\mathbb F_4^3$ define the linear map

$$
A_a x=\begin{cases}a\odot x, & a_1\ne0,\\ x_1\,a, & a_1=0,\end{cases}
\qquad
N_1=\{\,x\mapsto A_ax\oplus b:\ a,b\in\mathbb F_4^3\,\}.
$$

**Proposition.** $N_1$ is a transformation monoid of 4096 maps whose good pairs are exactly $\mathcal P$, including $(0,21)$. Its unit group is $\{x\mapsto a\odot x\oplus b:\ a_1a_2a_3\ne0\}=A_4^3$. It contains the map $x\mapsto(0,x_1,0)$, so it is not axis-wise and differs from $\mathcal M_{4096}$. It shares 3136 maps with $\mathcal M_{4096}$, namely its axis-wise elements.

*Proof.* Write $a\ast c=A_ac$. In all four cases $A_aA_c=A_{a\ast c}$:

- $a_1\ne0$, $c_1\ne0$: $a\odot(c\odot x)=(a\odot c)\odot x$, and $(a\odot c)_1\ne0$.
- $a_1\ne0$, $c_1=0$: $a\odot(x_1c)=x_1(a\odot c)$, and $(a\odot c)_1=0$.
- $a_1=0$, $c_1\ne0$: $(c\odot x)_1a=x_1(c_1a)$, and $(c_1a)_1=0$.
- $a_1=0$, $c_1=0$: $(x_1c)_1a=0$, and $c_1a=0$.

Each $A_a$ is additive, so $(A_ax\oplus b)\circ(A_cx\oplus e)=A_{a\ast c}x\oplus(A_ae\oplus b)$, and $A_{(1,1,1)}$ is the identity. Thus $N_1$ is closed and contains the identity. In both cases $A_a(1,1,1)=a$, so $f(0)=b$ and $f(21)=a\oplus b$. Hence $\mathrm{ev}_{0,21}$ is a bijection, and the 4096 maps are distinct. The map $x\mapsto A_ax\oplus b$ is invertible exactly when $A_a$ is. When $a_1\ne0$, $A_a$ is invertible exactly when $a_2a_3\ne0$; when $a_1=0$, it has rank at most 1. So $A_a$ is invertible exactly when $a_1a_2a_3\ne0$, and the units are the maps $x\mapsto a\odot x\oplus b$ with all $a_i\ne0$, which form $A_4^3$ by Theorem S. By Lemma 1(a), $\Gamma=\{(b,a\oplus b):\ a_1a_2a_3\ne0\}=\mathcal P$. The choice $a=(0,1,0)$, $b=0$ gives $x\mapsto(0,x_1,0)$. The axis-wise elements are the $3\cdot16\cdot64=3072$ maps with $a_1\ne0$ and the 64 constants, 3136 in all, and they lie in $\mathcal M_{4096}$. The other elements are not axis-wise and do not. ∎

*Evidence:* derivation. Part 5 of the replay is an exhaustive computation that builds the 4096 maps and checks closure, the good pairs, the units, the map $x\mapsto(0,x_1,0)$ and the count 3136.

In the terms of Theorem A, the elements of $N_1$ of types $\{2\}$, $\{3\}$ and $\{2,3\}$ read axis 1 in every non-constant coordinate. All other readings are the identity and all parities are even. $N_1$ is the monoid of these data, and its class under $S_4\wr S_3$ has 12 members (exhaustive computation, replay part 5).

The product $\ast$ is associative with identity $(1,1,1)$ and satisfies $a\ast(c\oplus e)=a\ast c\oplus a\ast e$. It does not satisfy the other distributive law: for $a=(1,0,0)$ and $c=(0,1,0)$, $(a\oplus c)\ast e=(e_1,e_2,0)$ while $a\ast e\oplus c\ast e=(e_1,e_1,0)$, and these differ whenever $e_1\ne e_2$. So $(\mathbb F_4^3,\oplus,\ast)$ is a near-ring that is not a ring, and $N_1$ is its monoid of affine maps (derivation).

## 8. Neither condition of Theorem S can be dropped

**Proposition.**

- Let $\mathbb F_{64}=\mathbb F_2[t]/(t^6+t+1)$, with the label $n\in\{0,\dots,63\}$ standing for the polynomial whose coefficients are the binary digits of $n$. The monoid $\mathrm{Aff}(\mathbb F_{64})=\{x\mapsto ax+b\}$ has 4096 elements, and its good pairs are all 4032 ordered pairs of distinct points. It satisfies (S2), its good pairs strictly contain $\mathcal P$, and it is not axis-wise.
- The axis-wise monoid $\mathrm{Aff}(\mathbb Z/4)^3=\{x\mapsto(a_ix_i+b_i\bmod 4)_i\}$ has 4096 elements and the good pair $(0,21)$, but $(0,42)$ is not good. Its 512 good pairs are the pairs whose coordinates differ by odd amounts. So it satisfies (S1), and only part of (S2).
- $N_1$ satisfies (S2) and not (S1).

None of the three is $\mathcal M_{4096}$.

*Proof.* In $\mathrm{Aff}(\mathbb F_{64})$, $f(0)=b$ and $f(1)=a+b$, so $(0,1)$ is good. The units $x\mapsto ax+b$ with $a\ne0$ are transitive on ordered pairs of distinct points, since $x\mapsto(v-u)x+u$ sends $(0,1)$ to $(u,v)$. By Lemma 1(b) every pair of distinct points is good. By the first step of the proof of Theorem S, an axis-wise monoid has $\Gamma\subseteq\mathcal P$, so $\mathrm{Aff}(\mathbb F_{64})$ is not axis-wise. In $\mathrm{Aff}(\mathbb Z/4)^3$, each coordinate of $\mathrm{ev}_{0,21}(f)$ is $(b_i,a_i+b_i)$, a bijection in $(a_i,b_i)$. Each coordinate of $\mathrm{ev}_{0,42}(f)$ is $(b_i,2a_i+b_i)$, whose difference is even, so $\mathrm{ev}_{0,42}$ is not onto. The units are the maps with all $a_i$ odd, $8\cdot64=512$ of them, and by Lemma 1 they give the 512 good pairs $\{(b,a+b):\ a_i\text{ odd}\}$. ∎

*Evidence:* derivation. Part 5 of the replay is an exhaustive computation. It checks that $t^6+t+1$ gives a field, builds both monoids, checks closure, counts the good pairs and units, and tests $(0,21)$ and $(0,42)$.

## 9. Counts and regularity

| Quantity | Value | Evidence |
|---|---:|---|
| Candidate reading families | 19683 | count |
| Reading families satisfying the closure condition on $m$ | 58 | exhaustive computation (part 3) |
| Closed data $(m,\varepsilon)$, that is, monoids with good pairs exactly $\mathcal P$ | 529 | exhaustive computation (part 3) with Theorem A |
| Classes under $S_4\wr S_3$ | 28 | exhaustive computation (part 3) |
| Data in which every $m_S$ is the inclusion | 1, namely $\mathcal M_{4096}$ | exhaustive computation (parts 3 and 5) |
| Regular monoids | 1, namely $\mathcal M_{4096}$ | derivation below; exhaustive computation (part 4) |

Axis $i$ *reads itself* when the elements of type $\{i\}$ read axis $i$, that is, $m_{\{i\}}(i)=i$. The 28 classes are distributed as follows (exhaustive computation, part 3).

| Axes that read themselves | Classes of size 1 | Classes of size 12 | Classes of size 24 | Classes | Monoids |
|---|---:|---:|---:|---:|---:|
| 1 | 0 | 6 | 15 | 21 | 432 |
| 2 | 0 | 4 | 2 | 6 | 96 |
| 3 | 1 | 0 | 0 | 1 | 1 |
| Total | 1 | 10 | 17 | 28 | 529 |

$N_1$ lies in one of the 21 classes with a single axis reading itself. No class has all three axes reading other axes. Indeed, if $m_{\{i\}}(i)=j\ne i$, apply an element of type $\{i\}$ after one of type $\{j\}$. Item 5 of Theorem A, with $S=\{j\}$ and $S'=S''=\{i\}$, gives $j=m_{\{i\}}(i)=m_{\{j\}}(m_{\{i\}}(i))=m_{\{j\}}(j)$, so axis $j$ reads itself (derivation; the table agrees).

**Proposition.** Let $M$ be one of the 529 monoids and $i$ an axis. The elements of type $\{i\}$ are regular if and only if axis $i$ reads itself.

*Proof.* By step 7 of the proof of Theorem A, the elements of type $\{i\}$ are the maps $g\circ h$ with $g\in G$ and $h$ one fixed element of that type. If $h\circ y\circ h=h$, then $(g\circ h)\circ(y\circ g^{-1})\circ(g\circ h)=g\circ h$. So they are all regular or all not. Write $h(x)_i=\chi(x_m)$ with $m=m_{\{i\}}(i)$, the other coordinates of $h$ being constants $c_j$.

Suppose $m=i$. The composite $h\circ h$ has type $\{i\}$ and parity $2\varepsilon_{\{i\}}(i)\equiv0$, so the closure condition forces $\varepsilon_{\{i\}}(i)=0$ and $\chi$ is even. Let $y\in A_4^3$ act by $\chi^{-1}$ on coordinate $i$ and trivially elsewhere. Then $h\circ y\circ h=h$.

Suppose $m\ne i$ and $h\circ y\circ h=h$ for some $y$. Then $h\circ y$ is not constant. Its coordinates other than $i$ are those of $h$, hence constant, so it has type $\{i\}$. Its coordinate $i$ is $\chi(y(x)_m)$, so $y(x)_m$ is not constant. By item 3 of Theorem A it reads one axis, and since $h\circ y$ has type $\{i\}$, item 4 says that this axis is $m$: $y(x)_m=\psi(x_m)$ for a permutation $\psi$. Then $(h\circ y\circ h)(x)_i=\chi(\psi(h(x)_m))=\chi(\psi(c_m))$ is constant, while $h(x)_i$ is not. ∎

*Evidence:* derivation. Part 4 of the replay is an exhaustive computation that confirms the proposition in every class. It tests regularity on the element $f_{0,q}$ of each type, where $q$ has coordinate 1 on the type and 0 elsewhere. It also checks that the elements of each type are exactly the left translates of that element by units.

**Corollary.** $\mathcal M_{4096}$ is the only regular monoid on $\{0,1,2,3\}^3$ whose good pairs are exactly $\mathcal P$.

*Proof.* $\mathcal M_{4096}$ is regular, because constants are idempotent and units are regular, coordinate by coordinate. Conversely, by the proposition all three axes of a regular monoid read themselves. Let $j\in S$, and apply an element of type $\{j\}$ after one of type $S$. Item 5 of Theorem A, with $S'=S''=\{j\}$, gives $j=m_{\{j\}}(j)=m_S(m_{\{j\}}(j))=m_S(j)$. So every $m_S$ is the inclusion. Item 5 with $S'=S$ then gives $\varepsilon_S(i)\equiv2\varepsilon_S(i)\equiv0$. These are the data of $\mathcal M_{4096}$. ∎

*Evidence:* derivation; the replay confirms it class by class (parts 4 and 5).

## 10. Further results

The small-set counts at the end of this section come from separate exhaustive searches that are not part of the replay and were not reproduced, except for one count that the first control reproduces.

Let $M$ have a good pair. An equivalence relation $\theta$ on $X$ is *$M$-invariant* when $(u,v)\in\theta$ implies $(h(u),h(v))\in\theta$ for all $h\in M$, and *$\Gamma$-free* when $\theta\cap\Gamma=\varnothing$. Let $\mathcal K$ be the set of maximal $\Gamma$-free $M$-invariant equivalence relations; the equality relation is $\Gamma$-free and invariant, so $\mathcal K$ is not empty.

**Theorem C.** The following are equivalent.

1. There is a bijection $X\cong Y_1\times\dots\times Y_d$, with every $\lvert Y_i\rvert\ge2$, under which $M=\prod_i(\text{constants}\cup G_i)$ with each $G_i$ sharply 2-transitive on $Y_i$.
2. (H) $X^2\setminus\Gamma=\bigcup_{\theta\in\mathcal K}\theta$, and (I) the map $X\to\prod_{\theta\in\mathcal K}X/\theta$ is a bijection.

In that case $\mathcal K$ consists of the $d$ coordinate equality relations.

*Proof.* (2 ⇒ 1) Each $\theta\in\mathcal K$ is invariant, so every $h\in M$ acts on $X/\theta$. Identifying $X$ with $\prod X/\theta$ by (I) makes $M$ axis-wise. By (H), $(u,v)$ is good exactly when it lies in no $\theta\in\mathcal K$, that is, when $u$ and $v$ differ in every coordinate. Each $X/\theta$ has at least two points, since otherwise $\theta=X^2$ would meet $\Gamma$. Theorem B gives 1.

(1 ⇒ 2) The coordinate equality relations $\theta_k=\{(u,v):\ u_k=v_k\}$ are invariant and, by the converse in Theorem B, $\Gamma$-free. Let $\theta$ be $\Gamma$-free and invariant but contained in no $\theta_k$. For each $k$ pick $(u,v)\in\theta$ with $u_k\ne v_k$. Applying the element that is the identity on coordinate $k$ and constant elsewhere gives a pair in $\theta$ that differs only in coordinate $k$. Since $G_k$ is 2-transitive and the other $G_i$ are transitive, $\theta$ contains every pair that differs only in coordinate $k$. For any $(a,b)\in\mathcal P$, the points $x^k$ that take their first $k$ coordinates from $b$ and the rest from $a$ form a chain from $a$ to $b$ in which consecutive points differ in one coordinate. So $(a,b)\in\theta\cap\Gamma$, a contradiction. Hence every $\Gamma$-free invariant relation lies in some $\theta_k$. The $\theta_k$ are pairwise incomparable, so $\mathcal K=\{\theta_1,\dots,\theta_d\}$, and (H) and (I) hold. ∎

Both conditions are needed (derivation). For $\mathrm{Aff}(\mathbb Z/4)$ on four points, (H) holds with $\mathcal K$ the congruence modulo 2, and the map in (I) is onto but not injective. For $\mathrm{Aff}(R)$ with $R$ the ring of $2\times2$ matrices over $\mathbb F_2$, acting on $R$, (H) holds. $\mathcal K$ consists of the three relations given by the maximal left ideals, so the map in (I) sends 16 points into 64 and is not onto. This monoid contains all constants, is regular and has a unit group transitive on $X$. For the 16 linear maps of $\mathbb F_2^2$, (I) holds with $\mathcal K$ consisting of equality alone, and (H) fails.

**Lemma R.** Let $\Pi$ be a monoid of partial maps of $[d]$ under composition, containing the identity, in which every subset $S\subseteq[d]$ is the domain of exactly one element $\pi_S$.

- (a) If $\pi_S$ is regular in $\Pi$, then $\pi_S$ is idempotent.
- (b) If every $\pi_{\{j\}}$ is idempotent, then every element of $\Pi$ is a partial identity.

*Proof.* (a) Let $\pi_S\circ\tau\circ\pi_S=\pi_S$. The left side has domain $S$, so $\tau(\pi_S(i))$ is defined for every $i\in S$, and $\tau\circ\pi_S$ has domain $S$. By uniqueness $\tau\circ\pi_S=\pi_S$, and so $\pi_S\circ\pi_S=\pi_S\circ\tau\circ\pi_S=\pi_S$. (b) An idempotent with domain $\{j\}$ maps $j$ to $j$. For $S\ni j$, the element $\pi_S\circ\pi_{\{j\}}$ has domain $\{j\}$, so it equals $\pi_{\{j\}}$. Evaluating at $j$ gives $\pi_S(j)=j$. ∎

**Theorem D.** Let $X=\prod_{i=1}^dX_i$ with all $n_i\ge3$, and suppose the good pairs of $M$ are exactly $\mathcal P$ and

- (M1) $G=\prod_iG_i$ acts axis-wise, with each $G_i$ 2-transitive on $X_i$;
- (M2) every coordinate of every element of $M$ is constant or of the form $\chi(x_m)$ for a bijection $\chi\colon X_m\to X_i$.

For each $S$ there is a partial map $\pi_S$ of $[d]$ with domain $S$ such that the elements of type $S$ read axis $\pi_S(i)$ in coordinate $i\in S$ and are constant off $S$. Then $\Pi=\{\pi_S\}$ satisfies the hypotheses of Lemma R, and $\pi_{h'\circ h}=\pi_h\circ\pi_{h'}$. The following are equivalent:

- (i) $M=\prod_i(\text{constants}\cup G_i)$ with each $G_i$ sharply 2-transitive;
- (ii) every $\pi_S$ is a partial identity;
- (iii) $M$ is axis-wise;
- (iv) the $d$ elements $f_{p,q^{\{j\}}}$ are regular;
- (v) $M$ is regular;
- (vi) condition (H) of Theorem C;
- (vi′) for each $k$, the invariant equivalence relation generated by some pair of type $[d]\setminus\{k\}$ is $\Gamma$-free.

*Proof.* By (M2), $h(x)_i$ is constant exactly when $h(p)_i=h(p')_i$, so the type of $h$ is its set of non-constant coordinates. By (M1), $G$ is transitive on the pairs of each type. Since $f_{g(u),g(v)}=g\circ f_{u,v}$ and composing on the left with an axis-wise unit does not change the axes read, the reading depends only on the type. Units are axis-wise, so $\pi_{[d]}$ is the identity. Applying $h'$ after $h$, coordinate $i$ of $h'\circ h$ reads $\pi_h(\pi_{h'}(i))$ when $\pi_{h'}(i)$ lies in the type of $h$, and is constant otherwise. This gives the composition rule, and each $S$ is the type of $f_{p,q^S}$.

(i) ⇒ (v): constants are idempotent and group elements are regular, coordinate by coordinate. (v) ⇒ (iv) is clear. (iv) ⇒ (ii): $f_{p,q^{\{j\}}}$ has type $\{j\}$, and $h\circ y\circ h=h$ gives $\pi_h\circ\pi_y\circ\pi_h=\pi_h$. Lemma R(a) and then R(b) apply. (ii) ⇒ (iii) is clear. (iii) ⇒ (i) is Theorem B. (i) ⇒ (vi) is Theorem C. (vi) ⇒ (vi′): a pair of type $[d]\setminus\{k\}$ is not good, so by (H) it lies in some $\theta\in\mathcal K$, which contains the relation it generates.

(vi′) ⇒ (ii): suppose $\pi(k)\ne k$ for some $\pi\in\Pi$ and $k$ in its domain. Let $(a,b)$ be the pair of type $U=[d]\setminus\{k\}$ from (vi′) and $\theta$ the relation it generates. For $h$ of type $\operatorname{dom}\pi$, the pair $(h(a),h(b))\in\theta$ has type $V=\{i\in\operatorname{dom}\pi:\ \pi(i)\in U\}$, which contains $k$. As $\theta$ is $G$-invariant, it contains all pairs of types $U$ and $V$. Choose $x$, then $y$ with $(x,y)$ of type $U$, then $z$ with $(y,z)$ of type $V$ and $z_i\notin\{x_i,y_i\}$ for $i\in U\cap V$; this uses $n_i\ge3$. Then $(x,z)$ has type $U\cup V=[d]$, so it lies in $\theta\cap\Gamma$, a contradiction. ∎

**Corollary D.** A monoid on $\{0,1,2,3\}^3$ whose good pairs are exactly $\mathcal P$ satisfies condition (H) if and only if it is $\mathcal M_{4096}$.

*Proof.* Items 1 and 3 of Theorem A give (M1) and (M2) with $n=4$. By Theorem D, (H) is equivalent to (i), and the only sharply 2-transitive group on four points is $A_4$ (proof of Theorem S), so (i) says $M=\mathcal M_{4096}$. ∎

On the cube, the other conditions of Theorem D can be handled without Theorem D. By item 4 of Theorem A, $M$ is axis-wise exactly when every $m_S$ is the inclusion, and §9 shows that this happens exactly when $M$ is regular, and exactly when $f_{0,1}$, $f_{0,4}$ and $f_{0,16}$ are regular.

*Evidence:* derivation for Theorem C, Lemma R, Theorem D and Corollary D. The replay does not test condition (H).

Small sets, by exhaustive computation with a separate program (not part of the replay):

- $\lvert X\rvert=4$. There are 30 monoids of 16 maps with $(0,1)$ as a good pair, a count the first control of the replay reproduces. The monoids of 16 maps with some good pair number 140 and fall into 17 conjugacy classes.
- $\lvert X\rvert=6$. There are 16 261 monoids of 36 maps with $(0,1)$ as a good pair. The monoids of 36 maps with some good pair number 236 140 and fall into 741 conjugacy classes. None has 30 good pairs, in agreement with part 1 of the replay, which finds no monoid on six points in which every pair of distinct points is good.

  | Good pairs | 18 | 12 | 8 | 6 | 4 | 2 |
  |---|---:|---:|---:|---:|---:|---:|
  | Classes | 2 | 2 | 14 | 2 | 19 | 702 |
  | Monoids | 40 | 120 | 1125 | 120 | 3240 | 231 495 |

  Exactly four classes have a connected graph of good pairs. One is $\mathrm{Aff}(\mathbb F_2)\times\mathrm{Aff}(\mathbb F_3)=\mathrm{Aff}(\mathbb Z/6)$, the only product among them. One is a cross-axis monoid on $\{0,1\}\times\{0,1,2\}$ whose good pairs are exactly $\mathcal P$. Its elements of type $\{2\}$ read the first axis through an injection of $\{0,1\}$ into $\{0,1,2\}$, so (M2) fails when axes have different lengths. The other two have two blocks of three points, with the good pairs the pairs across the blocks.
- With good pairs exactly $\mathcal P$, there are 3 monoids on $\{0,1\}^2$, 3 on $\{0,1,2\}^2$, 2 on $\{0,1\}\times\{0,1,2\}$ and 568 on $\{0,1\}^3$. In each case the regular monoids and the monoids satisfying (H) are exactly the products for some product structure with the same set $\mathcal P$. There is one such product in each of the first three cases. On $\{0,1\}^3$ there are eight, conjugate to one another under the automorphisms of the graph $(X,\mathcal P)$, and some of the 568 monoids violate (M1) and (M2).

## 11. What is not covered

- Monoids on $\{0,1,2,3\}^3$ whose good pairs strictly contain $\mathcal P$ are not classified. Examples include $\mathrm{Aff}(\mathbb F_{64})$ and the product of $\mathrm{Aff}(\mathbb F_4)$ on the first coordinate with $\mathrm{Aff}(\mathbb F_{16})$ on the last two. Products need not group the axes. Transporting the same product by $x\mapsto(x_1,\ x_2+4(x_3\oplus x_1))$ gives a monoid whose 2880 good pairs contain $\mathcal P$ and differ from those of every grouping of the axes. Indeed, the good pairs of the product are the $64\cdot3\cdot15=2880$ pairs that differ in the first coordinate and in at least one of the last two, so after the transport they are the pairs $(u,v)$ with $u_1\ne v_1$ and $(u_2,u_3\oplus u_1)\ne(v_2,v_3\oplus v_1)$. Every pair of $\mathcal P$ is among them. So is the pair of the points $0$ and $1$, which differ in the first coordinate only; no grouping of the axes into two or three blocks makes that pair good, and the one-block grouping has 4032 good pairs (derivation).
- For $\{0,\dots,n-1\}^d$ with good pairs exactly $\mathcal P$ and no axis condition, (M1) and (M2) are proved only for $n=4$, $d=3$. Step 4 of the proof of Theorem A uses the 3-groups that occur in that case. Whether "regular", condition (H) and "product" are equivalent for every product set with good pairs exactly $\mathcal P$ is open. It has been checked only in the small cases of §10.
- Axes of length 2, and axes of different lengths, are covered by Theorem B but not by Theorem D. Theorem D's proof needs $n_i\ge3$. The examples of §10 show that (M2) can fail when the axes have different lengths, and that (M1) and (M2) can fail on $\{0,1\}^3$.
- Among the six-point classes, those with a disconnected graph of good pairs were counted but not identified.
- Nothing here is formalized in Lean.
- The literature results were recalled from memory, and the originals were not consulted: the theorem of Greenwell and Lovász on colourings of direct powers of complete graphs, the automorphism group of the Hamming graph, and Zassenhaus's classification of finite near-fields. Related settings are Gould's independence algebras and the classification of finite independence algebras by Cameron and Szabó, also recalled from memory. Whether the statements above already appear there or elsewhere was not checked.
