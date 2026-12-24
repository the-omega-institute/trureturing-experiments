# Assemblies over the monoid $\mathcal M_{4096}$ and power objects

Section 38.59 of *Geometric Intuition of Quantum Computing* asks whether the effective realizability assemblies built from the monoid $\mathcal M_{4096}$ and from payload throat coalgebras are closed under constructive power objects without importing ambient `ZFC` power sets. The section does not define that category. This note fixes the readings the phrase admits and decides each of them.

- No category of assemblies over a set of at least two realizers has a subobject classifier, whatever the trackers are. Such a category therefore has no power object of the terminal object and no power objects at all. This covers realizers taken from the 4096 words, from the 64 constants $\mathcal I_0$ or from streams of the payload throat coalgebra, with trackers from $\mathcal M_{4096}$, and also assemblies over any partial combinatory algebra. The counterexample consists of two-element sets, so the answer does not depend on the metatheory or on power sets (Theorem 1; derivation).
- No semigroup with more than one element has an element $k$ with $(kx)y=x$ for all $x,y$. In particular $(\mathcal M_{4096},\star)$ and its letterwise action on streams are not partial combinatory algebras (Theorem 2; derivation, and exhaustive check for $\mathcal M_{4096}$).
- When the trackers induce finitely many maps, at least two, on an object whose realizer sets are disjoint, that object has no square. So in every reading whose trackers are elements of $\mathcal M_{4096}$ there are no binary products, hence no exponentials, and the category is not regular. These readings have no natural numbers object either (Theorems 3 and 4; derivation, and exhaustive check on a two-point stand-in).
- What every category of assemblies does have: a terminal object, equalizers, a classifier $\nabla 2$ for subsets with restricted realizers, and a weak subobject classifier $\nabla\mathcal P(A)$, which is a finite object when the realizer set $A$ is finite (Proposition 1; derivation).
- Left $\mathcal M_{4096}$-sets form a topos. The principal left ideals fall into 8 classes, one for each element of the Boolean core $\mathcal B_8$, so the subobject classifier has exactly 20 elements, the down-sets of $\mathcal B_8$. Only two of them are global, and the topos is two-valued but not Boolean (Theorems 5 and 6; derivation and exhaustive computation).
- The double probe $H\mapsto(T_H(0),T_H(21))$ is an isomorphism of left $\mathcal M_{4096}$-sets from $\mathcal M_{4096}$ onto $\mathcal I_0^2$. Hence $P(\mathcal I_0^j)\cong\operatorname{Sub}(\mathcal I_0^{j+2})$, and $|\operatorname{Sub}(\mathcal I_0^m)|=c\big((4^{m-1}-1)/3\big)$, where $c(n)$ counts the down-sets of $P_n^3$ and $P_n$ is a bottom element below $n$ incomparable elements. In particular $|P(\mathcal I_0)|=c(5)=679239251011112448750894929895195968870$, a number between $2^{128}$ and $2^{129}$ (Theorem 7; derivation and exhaustive computation).
- Finite left $\mathcal M_{4096}$-sets form a topos without a natural numbers object. Each of its power objects is a finite set obtained by enumeration (Corollary 1; derivation).
- The $\neg\neg$-separated left $\mathcal M_{4096}$-sets are exactly the sets with trivial action. So the analogue of assemblies inside this topos is the category of sets (Theorem 8; derivation).
- The principal right ideals fall into 125 classes, one for each idempotent and each axis-parallel affine subspace. There are $c(4)=963191384075698683948$ right ideals, the truth values of right $\mathcal M_{4096}$-sets (Proposition 2; derivation and exhaustive computation).
- With finite objects only, finite left $\mathcal M_{4096}$-sets answer the question positively and assemblies still answer it negatively. With decidable subobjects only, the classifiers $1+1$ and $\Omega_{\mathrm{dec}}$ and their power objects need function sets but no power set. Over set theory without the power set axiom, the power object of the natural numbers is not available even in $\mathbf{Set}^{\mathcal M_{4096}}$, and over constructive set theory a subobject classifier of $\mathbf{Set}^{\mathcal M_{4096}}$ exists only if the power set axiom holds (Theorem 9; derivation, with the independence facts as literature from memory).

Evidence is stated with each result. *Derivation* means that the proof is written out here. *Exhaustive computation* means a finite search or count done by the replay. *Literature, from memory* means a published result recalled without consulting the original; only the background facts in Sections 2.3 and 8 rely on such results, and none of the theorems on $\mathcal M_{4096}$ does. The derivations have not yet been reread by a second reader.

## Replay

From the repository root, run the [standard-library replay](replay/m4096-assemblies-power-objects-certificate.py) with Python 3.10 or later.

~~~sh
python3 -B experiments/quantum-geometry/replay/m4096-assemblies-power-objects-certificate.py
~~~

It takes under a minute, prints 52 checks and ends with `RESULT: as stated` and exit status 0. With the option `--full` it also compares the formula for $c(4)$ with a generic down-set recursion; that adds one check, about 75 seconds and about 6 GB of memory. The value $c(5)$ comes from the formula of Section 5.4 only. The formula is compared with the recursion for $n\le4$, and the identity it rests on is compared with brute force on small cases.

## 1. Setting

$\mathbb F_4=\{0,1,\omega,\omega^2\}$ is coded $0,1,2,3$; addition is XOR. Let $N=\{x\mapsto ax+b\}$ be the 16 affine maps of $\mathbb F_4$: 12 invertible ones ($a\ne0$) and 4 constants. A word $H=64a+b$ with $a,b\in\{0,\dots,63\}$ codes vectors $a,b\in\mathbb F_4^3$ by $x=x_1+4x_2+16x_3$ and the map $T_H(x)=a\odot x\oplus b$ of $\mathbb F_4^3$, where $\odot$ is the coordinatewise product. The product
$$
(a_2,b_2)\star(a_1,b_1)=(a_2\odot a_1,\;a_2\odot b_1\oplus b_2)
$$
satisfies $T_{H_2\star H_1}=T_{H_2}\circ T_{H_1}$. Thus $M:=\mathcal M_{4096}\cong N^3$, axis by axis, with identity $1344=(21,0)$. The words $0,\dots,63$ (those with $a=0$) are the constants, $\mathcal I_0$. They are left zeros, $c\star H=c$, and $H\star c=T_H(c)$, so $\mathcal I_0$ is a left $M$-set. The support of $H$ is $\operatorname{supp}H=\{i:a_i\ne0\}$, so that $\operatorname{supp}(G\star H)=\operatorname{supp}G\cap\operatorname{supp}H$. The Boolean core is $\mathcal B_8=\{64a:a_i\in\{0,1\}\}=\{0,64,256,320,1024,1088,1280,1344\}$, and $64a\mapsto\operatorname{supp}a$ maps it onto the subsets of the three axes.

**Assemblies.** Let $A$ be a set of realizers and $\mathcal T$ a set of partial maps $A\rightharpoonup A$ that contains $\mathrm{id}_A$ and is closed under composition. An assembly is a pair $(X,E)$ of a set $X$ and a non-empty set $E(x)\subseteq A$ for each $x\in X$; it is enough to give $E$ as a relation, so no power set is needed to state the definition. A morphism $(X,E)\to(Y,F)$ is a function $f:X\to Y$ for which some $t\in\mathcal T$ is defined on every $E(x)$ and maps it into $F(f(x))$; $t$ *tracks* $f$. This gives a category $\mathrm{Asm}(A,\mathcal T)$ with a faithful forgetful functor $U$. Write $\nabla S=(S,s\mapsto A)$, and for $S\subseteq X$ call $(S,E|_S)\hookrightarrow(X,E)$, tracked by $\mathrm{id}_A$, a *restriction*.

The readings of the phrase in Section 38.59 are these.

| Reading | Realizers $A$ | Trackers |
| --- | --- | --- |
| A1 | the 4096 words | $e\mapsto m\star e$, $m\in M$ |
| A2 | the 4096 words | $e\mapsto e\star m$ |
| A3 | the 64 constants $\mathcal I_0$ | $T_H$, $H\in M$ |
| B1 | non-empty finite or infinite sequences over $M$ or over $\mathcal I_0$, the carrier of the terminal coalgebra of $X\mapsto O\times(1+X)$ for these payload alphabets $O$ | the letterwise action of $M$ |
| B2 | a partial combinatory algebra with at least two elements | $e\mapsto r\cdot e$ |
| C | none: left $M$-sets $\mathbf{Set}^M$ and finite left $M$-sets $\mathbf{FinSet}^M$ | |
| C' | none: the $\neg\neg$-separated left $M$-sets | |

A1 takes the section's description of evaluation as composition, $H\star x=T_H(x)$, at its word. A3 restricts the realizers to the data $\mathcal I_0$. B1 adds the points of the payload coalgebra as realizers. B2 is what *effective realizability assemblies* means in the literature; it requires an application that the section does not supply. If in A1 every $E(x)$ is required to be a left ideal, then every $E(x)$ contains $\mathcal I_0$ (Theorem 6), every function is tracked by a constant, and the category is equivalent to the category of sets.

## 2. Assemblies have no subobject classifier

**Theorem 1.** If $|A|\ge2$, then $\mathrm{Asm}(A,\mathcal T)$ has a terminal object but no subobject classifier. Hence it has no power object of the terminal object, and so no power objects.

*Proof.*

1. $1:=(\{*\},A)$ is terminal: every function into $\{*\}$ is tracked by $\mathrm{id}_A$.
2. Let $\top:1\to\Omega$ be any morphism and $\chi:X\to\Omega$ any morphism. The restriction to $S=\chi^{-1}(\top)$ is a pullback of $\top$ along $\chi$. If $a:Z\to X$ and $b:Z\to1$ satisfy $\chi a=\top b$, then $a$ takes values in $S$ and is tracked into $(S,E|_S)$ by its own tracker; the factorization is unique because $U$ is faithful.
3. Suppose $\tau:T\rightarrowtail\Omega$ classifies subobjects: every monomorphism is a pullback of $\tau$ along exactly one map. For $f,g:X\to T$ both squares with sides $\mathrm{id}_X,f$ and $\mathrm{id}_X,g$ are pullbacks, because $\tau$ is mono; so $\tau f$ and $\tau g$ classify $\mathrm{id}_X$, hence $\tau f=\tau g$ and $f=g$. The monomorphism $\mathrm{id}_1$ is a pullback of $\tau$ along some map, which gives a morphism $1\to T$. A subterminal object with a point is terminal, so $T\cong1$, and we may assume $T=1$ and $\tau=\top$.
4. Choose $a_0\ne a_1$ in $A$ and let $D=(\{0,1\},0\mapsto\{a_0\},1\mapsto\{a_1\})$. The identity function $m:D\to\nabla\{0,1\}$ is tracked by $\mathrm{id}_A$ and is mono, as $U$ is faithful. By 2 and 3 it is isomorphic over $\nabla\{0,1\}$ to the restriction to $\chi^{-1}(\top)$, which must be all of $\{0,1\}$. Then the identity function $\nabla\{0,1\}\to D$ would be tracked by some $s$ defined on $A$ with $s(A)\subseteq\{a_0\}\cap\{a_1\}=\varnothing$, which is impossible.
5. Since $1\times X\cong X$, a power object of $1$ is the same as a subobject classifier. $\square$

The monomorphism $m$ is also epi, so the category is not balanced. If finite limits exist, Theorem 1 also follows from the fact that a category with finite limits and power objects is balanced. The proof above does not need finite limits.

**Proposition 1.** For every $A$ and $\mathcal T$ as above:

- the equalizer of $f,g:X\to Y$ is the restriction to $\{x:f(x)=g(x)\}$;
- $\nabla2$ with the point $1$ classifies restrictions: the restriction to $S$ is the pullback along the indicator of $S$, and only the indicator works. The restrictions are, up to isomorphism, exactly the equalizers, that is, the regular monomorphisms;
- $\nabla\mathcal P(A)$ with the subobject $G=(\mathcal P^+(A),V\mapsto V)$ is a weak subobject classifier. Every monomorphism is a pullback of $G\hookrightarrow\nabla\mathcal P(A)$ along some map, but in general not along only one. If $A$ is finite, $\mathcal P(A)$ is a finite set: $2^{4096}$ elements for A1 and A2, $2^{64}$ for A3. If $A$ is infinite, it is the full power set of $A$.

*Proof.* The first two items follow from step 2 of the proof of Theorem 1. For the third, let $m:(Y,F)\rightarrowtail(X,E)$ be mono, so that $m$ is injective. Put $\chi(x)=F(y)$ if $x=m(y)$, and $\chi(x)=\varnothing$ otherwise; every function into a $\nabla$-object is tracked by $\mathrm{id}_A$. Take the square formed by $m$ and $y\mapsto F(y)$. Given $a:Z\to X$ and $b:Z\to G$ with $\chi a=b$ and a tracker $s$ of $b$, we get $s(E_Z(z))\subseteq b(z)=F(m^{-1}a(z))$. So $m^{-1}\circ a$ is tracked by $s$, and the square is a pullback. $\square$

### 2.3 Assemblies over a partial combinatory algebra

For reading B2 the following is standard; it is literature, from memory. $\mathrm{Asm}(A)$ has finite limits, exponentials and a natural numbers object, is regular and locally cartesian closed, and is a quasitopos. Its classifier of regular subobjects is $\nabla2$ and its regular-subobject power objects are $(\nabla2)^X\cong\nabla\mathcal P(UX)$. The realizability topos over $A$ has power objects, and its subobject classifier is built on $\mathcal P(A)$. By Theorem 1, $\mathrm{Asm}(A)$ itself has no power objects. Its substitutes use the power set of the underlying set of $X$ or of $A$. A partial combinatory algebra with more than one element is infinite, because its Curry numerals are pairwise distinct; this is also literature, from memory.

## 3. No combinator $k$

**Theorem 2.** Let $(S,\cdot)$ be a semigroup with an element $k$ such that $(kx)y=x$ for all $x,y$. Then $|S|=1$.

*Proof.* By associativity $k(xy)=(kx)y=x$. Hence $x=k(x(yz))=k((xy)z)=xy$ for all $x,y,z$, so every element is a left zero; in particular $kx=k$. Then $x=(kx)y=ky=k$. $\square$

$(M,\star)$ is a monoid with 4096 elements, so it has no such $k$. The replay also checks directly that $(k\star1344)\star0=1344$ fails for every $k$: the left side is the constant $T_k(0)$. The letterwise product of infinite sequences is again a semigroup, so the same holds for reading B1 if sequences are multiplied letter by letter. The payload coalgebra itself carries no application.

## 4. Readings with trackers from $\mathcal M_{4096}$

**Theorem 3.** Suppose every tracker is total, and let $X$ be an object whose sets $E(x)$ are pairwise disjoint. Suppose each tracker $t$ induces an endomorphism $\bar t$ of $X$, that is $t(E(x))\subseteq E(\bar t(x))$, and that the set $\bar{\mathcal T}$ of induced maps is finite with at least two elements. Then $X\times X$ does not exist.

*Proof.* Suppose $P$ with projections tracked by $p$ and $q$ is a product. For $\bar t_1,\bar t_2\in\bar{\mathcal T}$ let $u$ track $\langle\bar t_1,\bar t_2\rangle:X\to P$. For $e\in E(x)$ we have $p(u(e))\in E(\bar t_1(x))$ and also $p(u(e))\in E(\bar p\bar u(x))$. By disjointness $\bar p\circ\bar u=\bar t_1$, and likewise $\bar q\circ\bar u=\bar t_2$. So $\bar u\mapsto(\bar p\bar u,\bar q\bar u)$ maps $\bar{\mathcal T}$ onto $\bar{\mathcal T}^2$, which is impossible. $\square$

It applies as follows, with 4096 distinct induced maps each time:

- In A1, A2 and A3 take $\mathbf R=(A,e\mapsto\{e\})$. Its underlying set is finite.
- In B1 over $\mathcal I_0$, take $X=\mathcal I_0$ with $E(x)$ the sequences all of whose letters are $x$. The head letter of $u(e)$ is $u$ applied to the head letter of $e$, so $\bar u=T_u$ on $\mathcal I_0$. Over $M$ the same $X$ works, with the letters being the constant words.

So these readings have no binary products, hence no exponentials, and they are not regular, since regular categories have finite limits. The replay checks the smallest case exhaustively: $A=\{0,1\}$ with all four maps as trackers. There the constant maps are trackers, so $(\{*\},\{0\})$ represents $U$ and a product of $\mathbf R$ with itself would have underlying set $\{0,1\}^2$. None of the $3^4$ choices of realizer sets on $\{0,1\}^2$ has projections tracked by any of the 16 pairs of maps.

**Theorem 4.** A1, A3 and B1 have no natural numbers object.

*Proof for A3.* Suppose $(\mathbb N_\mathcal A,z,s)$ is one. Take $\mathbf R$ with the point $0$, which is tracked by the constant $T_0$, and the endomorphism $f=T_{1345}$, the translation by $(1,0,0)$. The unique $h$ with $hz=0$ and $hs=fh$ satisfies $h(s^kz)=f^k(0)$, whose first coordinate is $k\bmod2$. Let $u$ track $h$ and choose $e_k\in E(s^kz)$. Since $T_u$ acts axis by axis, the first coordinate of $T_u(e_k)$ is a function of the first coordinate of $e_k$. So $k\bmod2$ is a function of $(e_k)_1\in\mathbb F_4$. With the point $1$ and $f'=T_{1408}$, multiplication by $\omega$ on axis 1, the first coordinate of $f'^k(1)$ is $\omega^k$. So $k\bmod3$ is also a function of $(e_k)_1$. Then $k\bmod6$, for $k=0,\dots,5$, is a function of a variable with 4 values, which is impossible.

*A1.* Use $\mathbf C=(\mathcal I_0,x\mapsto\{x\})$, with the constants as realizers. A point $x_0$ is tracked by the constant $x_0$, and $1345\star x=T_{1345}(x)$. The tracker $u$ of $h$ must send $e_k$ to the constant $f^k(0)$. On axis 1 this reads $(a_{u,1}a_{e_k,1},\;a_{u,1}b_{e_k,1}+b_{u,1})=(0,k\bmod2)$. The second entry varies with $k$, so $a_{u,1}\ne0$ and $a_{e_k,1}=0$, and $k\bmod2$ is a function of $b_{e_k,1}\in\mathbb F_4$. The rest is as for A3.

*B1.* Use the object of Theorem 3 and argue on head letters as for A3 or A1. $\square$

**Coproduct $1+1$ in A1 and A3.** $(\{0,1\},0\mapsto\{0\},1\mapsto\{21\})$ is a coproduct of $1$ with itself. In A3 every element is a global point. In A1 the global points are the $x$ with $E(x)\cap\mathcal I_0\ne\varnothing$. For global points realized by constants $e_0$ and $e_1$, the copairing is tracked by $H=64(e_0\oplus e_1)+e_0$, which satisfies $T_H(0)=e_0$ and $T_H(21)=e_1$. This is the double probe of Theorem 7. It pairs two global points, but it does not pair arbitrary realizers.

## 5. Left $\mathcal M_{4096}$-sets

### 5.1 Power objects

**Theorem 5.** Let $M$ be any monoid. In the category of left $M$-sets put $PX=\operatorname{Sub}(M\times X)$, the set of sub-$M$-sets of $M\times X$, with $m\cdot R=\{(g,x):(g\star m,x)\in R\}$. Then $\operatorname{Sub}(Y\times X)\cong\operatorname{Hom}_M(Y,PX)$, naturally in $Y$, via
$$
\chi_R(y)=\{(g,x):(gy,x)\in R\},\qquad R_\chi=\{(y,x):(1,x)\in\chi(y)\}.
$$

*Proof.* $m\cdot R$ is a sub-$M$-set, and $(gm)\cdot R=g\cdot(m\cdot R)$. Next, $\chi_R(y)$ is a sub-$M$-set: if $(gy,x)\in R$ then $(hgy,hx)\in R$. The map $\chi_R$ is equivariant, since both $\chi_R(my)$ and $m\cdot\chi_R(y)$ equal $\{(g,x):(gmy,x)\in R\}$. The set $R_\chi$ is a sub-$M$-set: $(1,x)\in\chi(y)$ gives $(m,mx)\in\chi(y)$, that is $(1,mx)\in m\cdot\chi(y)=\chi(my)$. The two maps are inverse: $R_{\chi_R}=R$, and $\chi_{R_\chi}(y)=\{(g,x):(1,x)\in\chi(gy)=g\cdot\chi(y)\}=\chi(y)$. Naturality: $\chi_{(\varphi\times1)^*R}=\chi_R\circ\varphi$. $\square$

Finite limits are computed on underlying sets, so left $M$-sets form a topos. This is the presheaf topos, and the proof needs no literature. $\Omega=P1$ is the set of left ideals of $M$, with $m\cdot L=\{g:g\star m\in L\}$.

**Corollary 1.** If $M$ is finite, the finite left $M$-sets form a topos: $PX$ is finite when $X$ is. This topos has no natural numbers object. If $(N,z,s)$ were one, the map to $\mathbb Z/p$ with trivial action and $+1$ would send $s^kz\mapsto k\bmod p$, so $N$ would have at least $p$ elements for every $p$.

The replay checks the bijection of Theorem 5 by enumeration for two stand-in monoids: the four maps of a two-element set, with four objects $X$ and six objects $Y$; and the monoid $N$, with three objects $X$ and five objects $Y$.

### 5.2 Truth values

**Theorem 6.** For $M=\mathcal M_{4096}$:

1. $MH=\{H':\operatorname{supp}H'\subseteq\operatorname{supp}H\}$. So the principal left ideals fall into 8 classes, ordered like the subsets of the three axes; each class contains exactly one element of $\mathcal B_8$, and the class with support $S$ has $64\cdot3^{|S|}$ elements.
2. The left ideals are the sets $L_{\mathcal D}=\{H:\operatorname{supp}H\in\mathcal D\}$ for the down-closed families $\mathcal D$ of subsets of the axes. There are 20 of them; equivalently, the left ideals correspond to the down-sets of $\mathcal B_8$. The action on $\Omega$ is $H\cdot L_{\mathcal D}=L_{\{T:\,T\cap\operatorname{supp}H\in\mathcal D\}}$.
3. Every non-empty left ideal contains $\mathcal I_0$. Only $\varnothing$ and $M$ are fixed by the action, so $\operatorname{Sub}(1)$ has two elements. The pseudo-complement of $\mathcal I_0$ is $\varnothing$, so $\mathcal I_0\vee\neg\mathcal I_0=\mathcal I_0\ne M$ and the topos is not Boolean.

*Proof.* 1: $\operatorname{supp}(GH)\subseteq\operatorname{supp}H$. Conversely, given $H'$ with $\operatorname{supp}H'\subseteq\operatorname{supp}H$, take on each axis $G_i=H'_i\star H_i^{-1}$ where $H_i$ is invertible, and $G_i=H'_i$, a constant, where $H_i$ is constant; then $G\star H=H'$. 2: a left ideal is the union of the principal ideals of its elements. 3: $c=c\star H\in MH$, and every non-empty left ideal therefore meets $\mathcal I_0$. Applied to $\mathcal D$, the constants give the families of all sets or of none. $\square$

The replay computes all $4096^2$ products, finds the 8 classes and their order, and counts the 20 ideals and the 2 fixed ones. It also checks that $\operatorname{Hom}_M(\mathcal I_0,\Omega)$ has exactly the two elements of $\operatorname{Sub}(\mathcal I_0)=\{\varnothing,\mathcal I_0\}$.

### 5.3 The double probe and the size of power objects

**Theorem 7.**

1. $\pi(H)=(T_H(0),T_H(21))$ is an isomorphism of left $M$-sets $M\to\mathcal I_0\times\mathcal I_0$, with inverse $(e_0,e_1)\mapsto64(e_0\oplus e_1)+e_0$. Hence $\Omega\cong\operatorname{Sub}(\mathcal I_0^2)$ and $P(\mathcal I_0^j)\cong\operatorname{Sub}(\mathcal I_0^{j+2})$.
2. $M$ acts on $\mathcal I_0^m=\prod_{i=1}^3\mathbb F_4^m$ axis by axis. On one axis the closure classes of $N$ on $\mathbb F_4^m$ are the diagonal $\Delta$ of the 4 constant tuples, and the sets $O\cup\Delta$, where $O$ runs over the orbits of the 12 invertible maps on the non-constant tuples. These orbits are free, so there are $n_m=(4^m-4)/12=(4^{m-1}-1)/3$ of them, and the closure classes form $P_{n_m}$. The principal sub-$M$-sets of $\mathcal I_0^m$ are the products of the classes on the three axes, so they form $P_{n_m}^3$, and $|\operatorname{Sub}(\mathcal I_0^m)|=c(n_m)$.
3. $|\Omega|=c(1)=20$, $|P(\mathcal I_0)|=c(5)$ and $|P(\mathcal I_0^2)|=c(21)$.

*Proof.* 1: $T_H(0)=b$ and $T_H(21)=a\oplus b$; equivariance is $T_{G\star H}=T_G\circ T_H$. 2: a constant sends every tuple into $\Delta$. An invertible affine map of $\mathbb F_4$ that fixes two distinct points is the identity, so the action on non-constant tuples is free. Two different orbits are not contained in each other's closure. A sub-$M$-set is a union of principal ones, and the sub-$M$-sets correspond to the down-sets of the poset of principal ones. $\square$

The replay finds on one axis the six classes of $N\times\mathbb F_4\cong\mathbb F_4^3$, with sizes $4,16,16,16,16,16$ and the order of $P_5$, and 33 subobjects. It finds the free orbits for $m=2,3,4$. On two axes it finds 36 classes and $46857666=1+\sum_{a,b}\binom5a\binom5b2^{ab}$ subobjects, the number of down-sets of $P_5^2$.

### 5.4 Counting down-sets of $P_n^3$

Read an element of $P_n^3$ as a partial map from the three axes to $\{1,\dots,n\}$, ordered by extension. A non-empty down-set consists of vertex sets $V_1,V_2,V_3$, edge sets $E_{12}\subseteq V_1\times V_2$, $E_{13}$, $E_{23}$, and any subset of the triangles all of whose edges are present. Fix $V_1$, $V_2$ and $E=E_{12}$ with $|V_1|=a$ and $|V_2|=b$. A third-axis vertex $w$ is either absent, or it picks neighbourhoods $A\subseteq V_1$ and $B\subseteq V_2$ and then any subset of the $e_E(A,B)$ edges of $E$ inside $A\times B$. Hence
$$
c(n)=1+\sum_{a,b}\binom na\binom nb\sum_{E\subseteq[a]\times[b]}\big(1+S(E)\big)^n,\qquad S(E)=\sum_{A\subseteq[a],\,B\subseteq[b]}2^{e_E(A,B)}.
$$
Expanding $S(E)^k$ and exchanging the sums gives
$$
\sum_E S(E)^k=\sum_{\alpha:[a]\to2^{[k]}}\Big(\sum_{\tau\subseteq[k]}\prod_{u\in[a]}\big(1+2^{|\alpha(u)\cap\tau|}\big)\Big)^b .
$$
The replay evaluates this formula. It compares the second identity with brute force for $a,b,k\le3$ and the formula with a generic down-set recursion for $n\le3$, and for $n=4$ with `--full`. The values are

| $n$ | $c(n)$ |
| --- | --- |
| 1 | 20 |
| 2 | 15936 |
| 3 | 16798614110 |
| 4 | 963191384075698683948 |
| 5 | 679239251011112448750894929895195968870 |

The 125 maximal elements of $P_5^3$ form an antichain, which gives $c(5)\ge2^{125}$; the exact value has 129 binary digits.

## 6. The $\neg\neg$-separated objects

**Theorem 8.** A left $M$-set is $\neg\neg$-separated if and only if $M$ acts trivially on it. Every set with trivial action is a $\neg\neg$-sheaf, so the $\neg\neg$-sheaves and the $\neg\neg$-separated objects both form a category equivalent to the category of sets.

*Proof.* Every non-empty left ideal contains $\mathcal I_0$ and so meets every other non-empty left ideal; hence its pseudo-complement is empty and it is $\neg\neg$-dense. Separation for the dense ideal $\mathcal I_0$ says that $cx=cy$ for all $c\in\mathcal I_0$ implies $x=y$. Since $c'(cx)=(c'\star c)x=c'x$, the elements $cx$ and $x$ agree under all constants, so $cx=x$. Then $gx=g(cx)=T_g(c)x=x$ for every $g$. Conversely, let the action be trivial and let $\varphi$ be a matching family on a non-empty left ideal $L$, so that $\varphi(g\star\ell)=\varphi(\ell)$. For a constant $c$ and $\ell\in L$ this gives $\varphi(c)=\varphi(c\star\ell)=\varphi(\ell)$, so $\varphi$ is constant and has a unique amalgamation. $\square$

In a realizability topos the assemblies are the $\neg\neg$-separated objects. Here the corresponding subcategory is the category of sets, and its power objects are ordinary power sets.

## 7. Right ideals

**Proposition 2.** $HM=\{H':\operatorname{im}T_{H'}\subseteq\operatorname{im}T_H\}$. So the principal right ideals fall into 125 classes, one for each axis-parallel affine subspace, and each class contains exactly one idempotent. On one axis an image is a point or the whole line, so the classes form the order dual of $P_4^3$, and there are $c(4)$ right ideals. These are the truth values of right $M$-sets.

*Proof.* Take $G_i=H_i^{-1}\star H'_i$ where $H_i$ is invertible and any $G_i$ where $H_i$ is constant. Down-sets of a dual poset are complements of down-sets of the poset. $\square$

## 8. Without an ambient power set

**Theorem 9.**

1. *Finite objects only.* $\mathbf{FinSet}^M$ is a topos (Corollary 1). Each power object is a finite set obtained by enumerating the subsets of a finite set, so this needs only a metatheory in which the subsets of a finite set form a finite set, such as arithmetic with finite sets coded by numbers. For assemblies the restriction does not help. The objects in the proof of Theorem 1 are finite, and so are those in Theorem 3 for A1 and A3, and the 64-point object for B1.
2. *Decidable subobjects only.* In $\mathbf{Set}^M$ the complemented subobjects are classified by $1+1$ with trivial action, and the corresponding power objects are $2^X=\operatorname{Hom}_M(M\times X,2)$. The subobjects with decidable membership are classified by the 20 decidable left ideals $\Omega_{\mathrm{dec}}$; classically every left ideal is decidable. Their power objects are $\Omega_{\mathrm{dec}}^X$. All of these are function sets cut out by bounded conditions, so they need exponentiation but not the power set axiom. In A1, A3 and B1 there are no such power objects, because there are no products. In B2 the decidable power objects $2^X$ exist, by standard exponentiation.
3. *Weaker set theories.*
   - Over $\mathrm{ZFC}$ without the power set axiom, $\mathbf{Set}^M$ does not provably have a power object of $\mathbb N$ with trivial action. Its global elements would correspond to all subsets of $\mathbb N$, which would make $\mathcal P(\mathbb N)$ a set by replacement. In the model of hereditarily countable sets $\mathcal P(\mathbb N)$ is not a set; that this is a model of $\mathrm{ZFC}$ without power set is literature, from memory. The same argument applies to $\mathbf{Set}$, and to the regular-subobject power object $\nabla\mathcal P(\mathbb N)$ of the natural numbers object in B2.
   - Over constructive set theory $\mathrm{CZF}$, a subobject classifier $\Omega$ of $\mathbf{Set}^M$ is a set only if the power set axiom holds. The subsets $p$ of $1$ correspond to the global elements of $\Omega$, and $p=\{*:\omega=\top\}$ for the corresponding $\omega$, so $\mathcal P(1)$ is a set by replacement. Then $\mathcal P(X)\cong\mathcal P(1)^X$ is a set by exponentiation. That $\mathrm{CZF}$ proves exponentiation and does not prove the power set axiom is literature, from memory. Conversely, with the power set axiom, $\Omega$ is cut out of $\mathcal P(M)$ by a bounded condition. Likewise, if $\mathcal P(A)$ is a set for an inhabited realizer set $A$, then so is $\mathcal P(1)$. So the standard subobject classifier of a realizability topos also requires the power set axiom over $\mathrm{CZF}$.

## 9. What is not settled here

- Trackers between the finite monoid and a partial combinatory algebra, for instance finite-state transducers on streams, have not been examined beyond Theorem 1. Products may exist there, but power objects do not.
- Coproducts in B1, and the natural numbers object in A2, have not been examined.
- The category of pointed effective coalgebras of $X\mapsto O\times(1+X)$ itself, taken as a category of coalgebras rather than as a supply of realizers, has not been examined.
- $c(21)=|P(\mathcal I_0^2)|$ has not been computed.
