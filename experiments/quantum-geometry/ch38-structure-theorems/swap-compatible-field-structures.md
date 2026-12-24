# Field structures that turn the exchange of rows and columns into conjugation

An entry of an $8\times8$ table is a pair $(r,c)$ of binary vectors of length 3. Chapter 38 of *Geometric Intuition for Quantum Computing* reads such a pair as a vector with three coordinates in the field with four elements, so that exchanging row and column becomes squaring. It also uses the map $(r,c)\mapsto(r+c,c)$, which moves the diagonal of the table to the row $r=0$. This note determines how much choice there is in both constructions. The exchange alone allows 512 field structures on the $8\times8$ table, one for every binary $3\times3$ matrix. One further condition singles out the structure of the book: multiplication by $\omega$ takes the diagonal to the row $r=0$. The maps that could replace the second construction are given by the 168 invertible binary $3\times3$ matrices. In both constructions an operator is determined by its values on the diagonal. The possible values form one larger family with a transitive group of symmetries, and in this family the field structures and the maps of the second kind have exactly one point in common. This point is the pair used in the book. The counts hold over every finite field. The classification and most of the other statements hold over every commutative ring. For the field with two elements the note also counts the lines and planes that two field structures share.

## 1. The question

[Section 38.24.1](https://github.com/the-omega-institute/trureturing-books/blob/0a5dcc433a79076bedeed9a59acae2f78b3d1adf/books/quantum-geometry/en/ch38-s24-classical-2cubed-in-quantum-4cubed-and-recursive-nesting.md#sec-ch38-24-1) of the book labels the pair $(r,c)$ on each of three axes by the element $r+(r+c)\omega$ of $\mathbb F_4=\lbrace0,1,\omega,\omega^2\rbrace$, $\omega^2=\omega+1$. Exchanging $r$ and $c$ is then the map $z\mapsto z^2$, and the eight diagonal entries $r=c$ are the vectors with coordinates in $\mathbb F_2$. [Section 38.27.1](https://github.com/the-omega-institute/trureturing-books/blob/0a5dcc433a79076bedeed9a59acae2f78b3d1adf/books/quantum-geometry/en/ch38-s27-quaternary-quantum-spacetime-and-binary-decoherence-definition.md#sec-ch38-27-1) introduces the bridge $(r,c)\mapsto(r+c,c)$ on each axis. This is the gate CNOT acting on two bits. It is its own inverse, and it takes the two diagonal digits $0,3$ of the base-four digit $2r+c$ to the digits $0,1$. [Section 38.27.2](https://github.com/the-omega-institute/trureturing-books/blob/0a5dcc433a79076bedeed9a59acae2f78b3d1adf/books/quantum-geometry/en/ch38-s27-quaternary-quantum-spacetime-and-binary-decoherence-definition.md#sec-ch38-27-2) then uses the label $c+(r+c)\omega$. Sections [38.50](https://github.com/the-omega-institute/trureturing-books/blob/0a5dcc433a79076bedeed9a59acae2f78b3d1adf/books/quantum-geometry/en/ch38-s50-punctured-bare-binary-3x21-plus-1-wormhole-42-polar-duality.md#sec-ch38-50-1) and [38.58](https://github.com/the-omega-institute/trureturing-books/blob/0a5dcc433a79076bedeed9a59acae2f78b3d1adf/books/quantum-geometry/en/ch38-s58-closed-4096-transformation-monoid-and-data-operation-homoiconicity.md#sec-ch38-58-1-2) identify the base-four digits $0,1,2,3$ with $0,1,\omega,\omega^2$. For the digit $2r+c$ this is the label $c+r\omega$.

Four questions arise.

1. Does the exchange of rows and columns determine the field structure? If not, how many structures are there, and what singles out the one in the book?
2. Is the bridge the only linear involution that takes the diagonal to the row $r=0$?
3. How are the two families related?
4. Later sections use the 21 lines through a point of $\mathbb F_4^3$ (38.50), 4096 affine maps (38.58) and 288 lines and 72 planes in oblique position ([38.59](https://github.com/the-omega-institute/trureturing-books/blob/0a5dcc433a79076bedeed9a59acae2f78b3d1adf/books/quantum-geometry/en/ch38-s59-reconstructing-traditional-mathematics-on-closed-4096-and-throat42-coinduction.md#sec-ch38-59-1-1)). Which of these depend on the choice?

Theorems F and G of [the note on address layouts](address-layout-group.md) already contain the number of structures over a finite field, their transitivity, and the list of bridges over $\mathbb F_2$. They are proved again here in a different form, so that this note can be read alone. Section 11 says what is added.

## 2. Definitions

**The space.** Let $R$ be a commutative ring with 1, let $W\ne0$ be an $R$-module, and let $S=\mathrm{End}_R(W)$ be the ring of its endomorphisms. Let $S^\times$ be the group of invertible elements of $S$. A reader interested in finite fields may take $R=\mathbb F_q$ and $W=\mathbb F_q^n$. Then $S$ is the ring of $n\times n$ matrices and $S^\times=GL_n(q)$. The $8\times8$ table is the case $q=2$, $n=3$. Elements of $R$ also denote the scalar maps in $S$. They commute with all of $S$.

Let $V=W\oplus W$ with elements written as columns $(r,c)$. Operators on $V$ are $2\times2$ matrices with entries in $S$. Put

- $\tau(r,c)=(c,r)$, the *swap*;
- $\Delta=\lbrace(x,x):x\in W\rbrace$, the *diagonal*. It is the set of all $v$ with $\tau v=v$;
- $Q=\lbrace(0,y):y\in W\rbrace$, the *zero row*. In the table it is the row $r=0$. Since $(r,c)=(r,r)+(0,c-r)$, we have $V=\Delta\oplus Q$.

For $g\in S$ let $\hat g$ be the operator $(r,c)\mapsto(gr,gc)$.

**Compatible structures.** Fix $t,d\in R$ such that $t^2-4d$ is a unit of $R$. A *compatible structure* is an operator $J$ on $V$ with

$$
J^2-tJ+d=0,\qquad \tau J\tau=t-J. \tag{1}
$$

Let $\mathcal K$ be the set of all compatible structures. The meaning is as follows. Let $K=R[\omega]/(\omega^2-t\omega+d)$ and let $\sigma$ be the automorphism of $K$ with $\sigma(\omega)=t-\omega$. The first equation says that $V$ becomes a $K$-module if $\omega$ acts as $J$. The second one says that $\tau$ is $\sigma$-semilinear, that is, $\tau(zv)=\sigma(z)\tau(v)$ for $z\in K$.

If $R=\mathbb F_q$ and $\omega$ generates $\mathbb F_{q^2}$, then its minimal polynomial $x^2-tx+d$ has two different roots, so $t^2-4d\ne0$, and $\sigma(z)=z^q$. In this case $\mathcal K$ is the set of all $\mathbb F_{q^2}$-structures on $V$ for which the swap is semilinear, and its size does not depend on the choice of $\omega$. For $q=2$ we have $t=d=1$, and (1) reads $J^2+J+1=0$, $\tau J\tau=J+1$. The polynomial need not be irreducible. For $t=1$, $d=0$ the operators $J$ are projections with $\tau J\tau=1-J$.

**Bridges.** A *bridge* is an operator $L$ on $V$ with $L^2=1$ and $L(\Delta)=Q$.

**Symmetry.** Let $\Gamma\subseteq S$ be any set of operators. An operator on $V$ is *$\Gamma$-equivariant* if it commutes with $\hat g$ for all $g\in\Gamma$. The *commutant* $C(\Gamma)$ is the set of all $s\in S$ that commute with every element of $\Gamma$. For $W=\mathbb F_q^n$ with unit vectors $e_1,\dots,e_n$, the *axis plane* $A_i$ consists of all $(r,c)$ with $r,c\in\mathbb F_qe_i$. An operator on $V$ is *axis-diagonal* if it maps every axis plane into itself. The symmetric group $S_n$ acts on $W$ by permuting the unit vectors, and the *rotation* is the cyclic permutation $\rho:e_i\mapsto e_{i+1}$ with $e_{n+1}=e_1$. The all-ones matrix is $E$.

**The case $n=1$, $q=2$.** The three nonzero vectors of $V=\mathbb F_2^2$ are $11$, $01$ and $10$, written as $rc$. All permutations of them are linear. The swap fixes $11$ and exchanges the other two. A structure is a 3-cycle, and the swap turns a 3-cycle into its inverse. So there are two structures, inverse to each other. A bridge is an involution that takes $11$ to $01$, so it is the transposition of $11$ and $01$. The theorems describe what remains of this picture for larger $n$ and other fields.

## 3. Results

**Theorem 1 (classification of the structures).** For $J\in\mathcal K$ let $N\in S$ be the map with $J(x,x)=(Nx,\cdot)$.

- (a) Then $J(x,x)=(Nx,(t-N)x)$, and $J\mapsto N$ is a bijection from $\mathcal K$ onto $\lbrace N\in S:2N-t\in S^\times\rbrace$. The inverse map takes $N$ to

```math
J_N=\begin{pmatrix}A&N-A\\A-N&t-A\end{pmatrix},\qquad A=(2N-t)^{-1}(N^2-d).\tag{2}
```

- (b) If $2=0$ in $S$, then $t$ is invertible in $S$ and every $N\in S$ occurs. For $t=d=1$ the formula becomes

```math
J_N=\begin{pmatrix}N^2+1&N^2+N+1\\N^2+N+1&N^2\end{pmatrix}.\tag{3}
```

- (c) If $2\in S^\times$, then $N\mapsto2N-t$ identifies $\mathcal K$ with $S^\times$.
- (d) On $V=\mathbb F_q^n\oplus\mathbb F_q^n$ there are exactly $q^{n^2}$ structures over $\mathbb F_{q^2}$ with semilinear swap if $q$ is even, and exactly $\lvert GL_n(q)\rvert$ if $q$ is odd.
- (e) The conjugate structure $t-J_N$ is $J_{t-N}$. It is always different from $J_N$.

For $q=2$ and $n=3$ the number is $2^9=512$. The labels of the book give the following operators on every axis.

| Section | Label of $(r,c)$ | Multiplication by $\omega$ | $N$ |
| --- | --- | --- | --- |
| 38.24 | $r+(r+c)\omega$ | $(r,c)\mapsto(r+c,r)$ | $0$ |
| 38.27 | $c+(r+c)\omega$ | $(r,c)\mapsto(c,r+c)$ | $1$ |
| 38.50, 38.58 | $c+r\omega$ | $(r,c)\mapsto(r+c,r)$ | $0$ |

So the book uses $J_0$ and its conjugate $J_1=J_0+1$.

**Theorem 2 (one family for structures and bridges).** For $f=x^2-sx+e$ with $s,e\in R$ let $\mathcal T_f$ be the set of all operators $T$ on $V$ such that $f(T)=0$, $T$ is injective on $\Delta$, and $V=\Delta\oplus T(\Delta)$. Let $P$ be the group of all invertible operators on $V$ that fix every element of $\Delta$.

- (a) For $T\in\mathcal T_f$ write $T(x,x)=(Xx,Xx)+(0,Yx)$ with $X,Y\in S$. Then $T\mapsto(X,Y)$ is a bijection $\mathcal T_f\to S\times S^\times$, for every $f$.
- (b) $P$ acts on $\mathcal T_f$ by conjugation, and for any two elements of $\mathcal T_f$ exactly one element of $P$ carries the first to the second. The element $g\in P$ with $g(0,y)=(X'y,X'y)+(0,Y'y)$ acts by

$$
(X,Y)\mapsto(X+X'Y,\ Y'Y). \tag{4}
$$

The $g$ with $Y'=1$ form a normal subgroup $P_1$ isomorphic to the additive group $S$. The $g$ with $X'=0$ form a subgroup $P_2$ isomorphic to $S^\times$. $P$ is the semidirect product of the two.

- (c) The compatible structures lie in $\mathcal T_f$ with $f=x^2-tx+d$. They are the elements with $Y=t-2X$, and $X=N$. If $2=0$ in $S$, this is the condition $Y=t$, and $\mathcal K$ is one orbit of $P_1$.
- (d) The bridges are the elements of $\mathcal T_f$ with $f=x^2-1$ and $X=0$. They form one orbit of $P_2$. Explicitly, they are the operators

```math
L_G=\begin{pmatrix}-G&G\\G^{-1}-G&G\end{pmatrix},\qquad G\in S^\times,\tag{5}
```

where $L_G(x,x)=(0,G^{-1}x)$ and $L_G(0,y)=(Gy,Gy)$. Different $G$ give different bridges. So there are $\lvert GL_n(q)\rvert$ bridges on $\mathbb F_q^n\oplus\mathbb F_q^n$, for $q$ even and for $q$ odd.

- (e) By (a), all $\mathcal T_f$ are identified with the same set $S\times S^\times$. In this set the structures and the bridges have a common point if and only if $t\in S^\times$, and then it is the single point $(0,t)$. For $q=2$ the point belongs to $J_0$ and to $L_1$, the structure of section 38.24 and the bridge of section 38.27.

**Theorem 3 (the zero row determines the structure).** Let $t$ be invertible in $S$. Then $J_0$ is the only compatible structure with $J(\Delta)=Q$, and its conjugate $J_t$ is the only one with $J(\Delta)=\lbrace(r,0):r\in W\rbrace$. If $t$ is not invertible in $S$, no compatible structure takes $\Delta$ to one of these two subspaces.

No symmetry is assumed here. In the table this says: the structure of section 38.24 is the only one for which the exchange of rows and columns is conjugation and the $\omega$-multiples of the diagonal entries are the entries of the row $r=0$.

**Theorem 4 (the group of the swap).** Let $C(\tau)$ be the group of all invertible operators on $V$ that commute with $\tau$. Assume that $\mathcal K$ is not empty.

- (a) For $J\in\mathcal K$ every $v\in V$ has a unique expression $v=u+Ju'$ with $u,u'\in\Delta$. In other words $V=K\otimes_R\Delta$, and $\tau$ is the map $\sigma\otimes1$.
- (b) $P\cap C(\tau)$ consists of the operators $g_b=1+\hat b(\tau-1)$ with $b\in S$, $1-2b\in S^\times$. For any two elements of $\mathcal K$ exactly one $g_b$ carries the first to the second by conjugation. Explicitly $g_bJ_Ng_b^{-1}=J_{N'}$ with $N'=N+b(t-2N)$.
- (c) $C(\tau)$ permutes $\mathcal K$ transitively. The elements of $C(\tau)$ that commute with $J_N$ form a group, and restriction to $\Delta$ is an isomorphism from this group onto the group $S^\times$ of all automorphisms of $\Delta\cong W$. The group is $\lbrace\hat h:h\in S^\times\rbrace$ if and only if $N$ commutes with $S^\times$.
- (d) $\mathcal K$ is not empty if $R$ has only finitely many maximal ideals. In particular this holds for fields and for finite rings. It can be empty: take $R=W=\mathbb Z[\sqrt{-5}]$, $t=\sqrt{-5}$, $d=-1$.

For $W=\mathbb F_2^n$ the group $C(\tau)$ has $2^{n^2}\lvert GL_n(2)\rvert$ elements, and the group $\lbrace1+\hat b(\tau+1)\rbrace\cong S$ already permutes the $2^{n^2}$ structures simply transitively. The structures $J_0$ and $J_1$ are the only ones that commute with $\hat h$ for all $h\in GL_n(2)$.

**Theorem 5 (symmetry).**

- (a) $J_N$ is $\Gamma$-equivariant if and only if $N\in C(\Gamma)$. If $2=0$ in $S$, the $\Gamma$-equivariant structures correspond to all elements of $C(\Gamma)$. If $2\in S^\times$, they correspond to the invertible elements of $C(\Gamma)$ through $N\mapsto2N-t$.
- (b) $L_G$ is $\Gamma$-equivariant if and only if $G\in C(\Gamma)$.
- (c) For $W=\mathbb F_q^n$ with $q$ a power of the prime $p$ the numbers are as follows.

| Condition | Structures, $q$ even | Structures, $q$ odd | Bridges, every $q$ |
| --- | --- | --- | --- |
| none | $q^{n^2}$ | $\lvert GL_n(q)\rvert$ | $\lvert GL_n(q)\rvert$ |
| axis-diagonal | $q^n$ | $(q-1)^n$ | $(q-1)^n$ |
| commutes with the rotation | $q^n$ | $v_n$ | $v_n$ |
| commutes with $S_n$, $n\ge2$ | $q^2$ | $u_n$ | $u_n$ |
| commutes with $GL_n(q)$ | $q$ | $q-1$ | $q-1$ |
| axis-diagonal, commutes with a group of permutations transitive on the axes | $q$ | $q-1$ | $q-1$ |

Here $u_n=(q-1)^2$ if $p\nmid n$ and $u_n=q(q-1)$ if $p\mid n$. Further, $v_n$ is the number of units of $\mathbb F_q[x]/(x^n-1)$. Let $m$ be the part of $n$ prime to $p$. Then $v_n=q^n\prod_O(1-q^{-\lvert O\rvert})$, where $O$ runs over the orbits of multiplication by $q$ on $\mathbb Z/m$. In the last two rows $N$ runs over the scalars with $2N\ne t$ and $G$ over the nonzero scalars.

- (d) Let $q=2$. The structures that commute with $GL_n(2)$ are $J_0$ and $J_1$, and for $n=3$ commuting with a certain subgroup of order 21 is enough. For $n=3$ there are 8 structures that commute with the rotation, and $J_0,J_1$ are the only axis-diagonal ones among them. Commuting with $S_3$ alone leaves four, with $N\in\lbrace0,1,E,1+E\rbrace$. The bridge $L_1$ is the only axis-diagonal one for every $n$. The bridges that commute with $S_n$ are $L_1$ if $n$ is odd, and $L_1$ and $L_{1+E}$ if $n$ is even. For $n=3$ three bridges commute with the rotation, those with $G\in\lbrace1,\rho,\rho^2\rbrace$.

**Theorem 6 (bridges against structures).**

- (a) $L_G\tau+\tau L_G=\hat g$ with $g=G^{-1}$, for every bridge $L_G$.
- (b) Let $d=1$ and let $t^2-4$ be a unit of $R$. Then $J\mapsto J\tau$ is a bijection from $\mathcal K$ onto the set of all involutions $L$ of $V$ with $L\tau+\tau L=t$, and $(J\tau)(\Delta)=J(\Delta)$. The operator $L_G\tau$ is a compatible structure if and only if $G^{-1}=t$.
- (c) $(L_G\tau)^3=1$ if and only if $G=-1$.
- (d) Let $W=\mathbb F_2^n$. For a bridge $L$ the following are equivalent: $L=L_1$, that is, $L$ is CNOT on every axis; $L\tau$ is a compatible $\mathbb F_4$-structure; $L$ and $\tau$ generate a group isomorphic to the symmetric group $S_3$. In this case $L\tau=J_0$.

So multiplication by $\omega$ in section 38.24 is the exchange of rows and columns followed by the bridge of section 38.27.

**Theorem 7 (lines and hyperplanes over $\mathbb F_2$).** Let $W=\mathbb F_2^n$ and $t=d=1$. For $J\in\mathcal K$ let $\mathrm{Lin}(J)$ be the set of the $\mathbb F_4$-lines through 0 in the structure $J$, as sets of four vectors of $V$. There are $(4^n-1)/3$ of them. An $\mathbb F_4$-*hyperplane* is a subspace over $\mathbb F_4$ of dimension $n-1$.

- (a) Let $a=\dim\ker(N+N')$ and $b=\dim\ker(N+N'+1)$. Then $J_N$ and $J_{N'}$ have exactly

$$
\frac{4^a-1}3+\frac{4^b-1}3 \tag{6}
$$

lines in common, and the same number of hyperplanes.

- (b) $\mathrm{Lin}(J_N)=\mathrm{Lin}(J_{N'})$ if and only if $N'\in\lbrace N,N+1\rbrace$. So the $2^{n^2}$ structures have $2^{n^2-1}$ different sets of lines, and the $2^n$ axis-diagonal structures have $2^{n-1}$.
- (c) The lines common to all axis-diagonal structures are the $n$ axis planes. For $n\ge2$ no line is common to all $2^{n^2}$ structures.
- (d) The number of sets $\mathrm{Lin}(J)$ that are mapped to themselves by $GL_n(2)$ is 1 if $n\ne2$ and 2 if $n=2$. For the group $S_n$ the number is 1, 4, 2 for $n=1$, $n=2$, $n\ge3$.
- (e) For $J$ axis-diagonal consider the maps $v\mapsto\sum_ia_iv_i+w$, where $v_i$ is the component of $v$ in the axis plane $A_i$, $a_i$ is a multiplication by an element of $\mathbb F_4$ in the structure $J$, and $w\in V$. The set of these $16^n$ maps is the same for all $2^n$ axis-diagonal structures.

**Corollary 8 ($n=3$).** The eight axis-diagonal structures have four different sets of 21 lines. Any two of these sets share exactly 6 lines, and the corresponding sets of 21 planes share exactly 6 planes. Each of the four choices has 288 affine lines that are not parallel to an axis plane, and any two choices share 48 of them. Each has 72 affine planes that are not parallel to a sum of two axis planes, and any two share 12.

## 4. What this says about Chapter 38

**The exchange alone does not make the table a vector space over $\mathbb F_4$ in one way.** It leaves 512 structures. The following additional conditions single out the one of section 38.24, either exactly or up to conjugation $\omega\leftrightarrow\omega^2$.

- The $\omega$-multiples of the diagonal form the row $r=0$. This leaves one structure (Theorem 3).
- The structure commutes with all simultaneous linear changes of the three coordinates of $r$ and $c$. This leaves a conjugate pair.
- The structure acts on every axis separately and commutes with the rotation of the axes. This also leaves the conjugate pair.

Symmetry under permutations of the axes alone is weaker than one might expect. Four structures have it, and they have two different sets of lines.

**The bridge of section 38.27** is one of 168 linear involutions that take the diagonal to the row $r=0$. It is the only one that acts on every axis separately, the only one that commutes with all permutations of the three axes, and the only one that generates a group with six elements together with the exchange. The rotation alone leaves three. If the number of axes is even, there is a second bridge that commutes with all permutations of the axes.

**Later sections.** The three labels in the table of Section 3 belong to $N=0$ and $N=1$, so they give the same lines and planes. The 4096 maps of section 38.58 are the same for all eight axis-diagonal structures (Theorem 7(e)), so they do not depend on which of the three labels is used. The 21 fibres of section 38.50 and the oblique lines and planes of section 38.59 are not determined by the axes. The eight axis-diagonal structures give four versions of them, and two versions have only 6 of the 21 lines in common.

**A limit of Theorem 7.** Its proof uses that $GL_2(2)$ has only two elements of order 3. For larger $q$ a plane that is stable under $J_N$ and $J_{N'}$ need not carry equal or conjugate structures, and formula (6) has no direct analogue here.

## 5. Proof of Theorem 1

Write $J$ in blocks with rows $(A,B)$ and $(D',D)$. Then $\tau J\tau$ has the rows $(D,D')$ and $(B,A)$. So $\tau J\tau=t-J$ says $D=t-A$ and $D'=-B$. With these values the blocks of $J^2-tJ+d$ are

- upper left: $A^2-B^2-tA+d$;
- upper right: $AB+B(t-A)-tB=AB-BA$;
- lower left: $-BA-(t-A)B+tB=AB-BA$;
- lower right: $-B^2+(t-A)^2-t(t-A)+d=A^2-B^2-tA+d$.

So (1) is equivalent to $D=t-A$, $D'=-B$, $AB=BA$ and $A^2-B^2-tA+d=0$.

Put $N=A+B$. Then $AB=BA$ if and only if $AN=NA$, and in this case $A^2-B^2=A^2-(N-A)^2=2NA-N^2$. Hence $J\mapsto(A,N)$ is a bijection from $\mathcal K$ onto the set of pairs with

$$
AN=NA,\qquad(2N-t)A=N^2-d. \tag{7}
$$

Let $(A,N)$ satisfy (7) and put $U=2N-t$. Then $U+t=2N$, so

$$
U^2+2tU+t^2-4d=(U+t)^2-4d=4(N^2-d)=4UA,\qquad\text{that is,}\qquad U(4A-U-2t)=t^2-4d.
$$

The two factors on the left commute, because $U$ commutes with $A$. The right side is invertible and commutes with everything. So $U$ is invertible. Now (7) gives $A=U^{-1}(N^2-d)$, so $N$ determines $J$, and $J$ is given by (2).

Conversely let $U=2N-t$ be invertible and put $A=U^{-1}(N^2-d)$. Both factors commute with $N$, so $AN=NA$ and (7) holds. Hence (2) defines an element of $\mathcal K$, and the sum of the blocks in its first row is $N$.

Finally $J(x,x)=((A+B)x,(-B+t-A)x)=(Nx,(t-N)x)$. This proves (a).

(b) If $2=0$ in $S$, then $t^2=t^2-4d$ in $S$, so $t$ is invertible. Therefore $2N-t=t$ is invertible for every $N$, and (2) becomes $J_N=t^{-1}M$, where $M$ has the rows $(N^2+d,\ N^2+tN+d)$ and $(N^2+tN+d,\ N^2+d+t^2)$. For $t=d=1$ this is (3). (c) is clear from (a). For $S$ the ring of $n\times n$ matrices over $\mathbb F_q$, (b) and (c) give (d).

(e) $(t-J_N)(x,x)=((t-N)x,Nx)$, and $t-J_N$ satisfies (1). If $J_N=t-J_N$, then $2N-t=0$, which is not invertible because $W\ne0$. ∎

*The table.* For the first label, $\omega(r+(r+c)\omega)=r\omega+(r+c)(1+\omega)=(r+c)+c\omega$. The pair with this label has $r'=r+c$ and $r'+c'=c$, so it is $(r+c,r)$. This operator takes $(x,x)$ to $(0,x)$, so $N=0$. For the second label, $\omega(c+(r+c)\omega)=(r+c)+r\omega$. So $c'=r+c$ and $r'+c'=r$, which gives $(c,r+c)$ and $N=1$. For the third, $\omega(c+r\omega)=r+(r+c)\omega$. So $c'=r$, $r'=r+c$, and the operator is the first one. In the first two labels the swap is $z\mapsto z^2$. In the third it is $z\mapsto\omega z^2$, which is also semilinear.

## 6. Proof of Theorems 2 and 3

**Theorem 2(a).** Let $\pi:V\to W$, $\pi(r,c)=c-r$. This map is onto with kernel $\Delta$. Let $j:\Delta\to V$ be linear with $j(x,x)=(Xx,Xx)+(0,Yx)$, so $\pi j(x,x)=Yx$. We claim that $j$ is injective with $V=\Delta\oplus j(\Delta)$ if and only if $Y$ is bijective.

If $j$ has these properties, then $\pi$ maps $j(\Delta)$ isomorphically onto $W$, so $Y$ is bijective. Conversely let $Y$ be bijective. If $j(x,x)\in\Delta$, then $Yx=0$ and $x=0$. So $j$ is injective and $\Delta\cap j(\Delta)=0$. For $v\in V$ choose $x$ with $Yx=\pi v$. Then $v-j(x,x)\in\ker\pi=\Delta$. This proves the claim.

So every $T\in\mathcal T_f$ gives a pair in $S\times S^\times$. The pair determines $T$, because $T$ is $j$ on $\Delta$ and $T(ju)=T^2u=s\cdot ju-eu$ for $u\in\Delta$. Conversely, given a pair, define $T$ on $V=\Delta\oplus j(\Delta)$ by $Tu=ju$ and $T(ju)=s\cdot ju-eu$. Then $f(T)u=0$ for $u\in\Delta$, and $f(T)ju=f(T)Tu=Tf(T)u=0$. So $T\in\mathcal T_f$.

**(b)** Let $g$ be linear with $gu=u$ for $u\in\Delta$ and $g(0,y)=(X'y,X'y)+(0,Y'y)$. It is the identity on $\Delta$ and induces $Y'$ on $V/\Delta\cong W$. So it is invertible if and only if $Y'\in S^\times$. For $T\in\mathcal T_f$ we have $f(gTg^{-1})=0$, and on $\Delta$ the operator $gTg^{-1}$ equals $gT$. Now $gT(x,x)=(Xx,Xx)+g(0,Yx)$, which gives (4). As $Y$ is invertible, the pair $(X',Y')$ that carries $(X,Y)$ to $(X_1,Y_1)$ is unique, namely $Y'=Y_1Y^{-1}$, $X'=(X_1-X)Y^{-1}$. The map $g\mapsto Y'$ is a homomorphism onto $S^\times$ with kernel $P_1$, and $P_2$ is mapped isomorphically onto $S^\times$. On $P_1$ composition adds the $X'$.

**(c)** By Theorem 1, $J_N(x,x)=(Nx,(t-N)x)=(Nx,Nx)+(0,(t-2N)x)$ and $t-2N$ is invertible. By the claim in (a), $J_N\in\mathcal T_f$ with $X=N$ and $Y=t-2N$. Conversely let $T\in\mathcal T_f$ have $Y=t-2X$. Then $2X-t$ is invertible, and $J_X$ is an element of $\mathcal T_f$ with the same coordinates. By (a), $T=J_X$. If $2=0$ in $S$, then $Y=t$, and by (4) the elements of $P_1$ act by $X\mapsto X+X't$ with $t$ invertible.

**(d)** For $T\in\mathcal T_f$ the space $T(\Delta)$ lies in $Q$ if and only if $X=0$, and then $T(\Delta)=Q$ since $Y$ is bijective. A bridge $L$ is injective, $V=\Delta\oplus Q$ and $L^2-1=0$. So the bridges are the elements of $\mathcal T_{x^2-1}$ with $X=0$. By (4) the group $P_2$ acts on them by $Y\mapsto Y'Y$. Put $G=Y^{-1}$. Then $L(x,x)=(0,G^{-1}x)$, hence $L(0,y)=L^2(Gy,Gy)=(Gy,Gy)$, and $L(r,0)=L(r,r)-L(0,r)=(-Gr,G^{-1}r-Gr)$. This is (5), and $G$ is one of its blocks.

**(e)** The conditions $X=0$ and $Y=t-2X$ give the point $(0,t)$, and it belongs to $S\times S^\times$ if and only if $t\in S^\times$. For $t=1$ it is the point of $J_0$ and of $L_1$. In characteristic 2, $L_1(r,c)=(r+c,c)$. ∎

**Theorem 3.** For $J=J_N$ we have $J(\Delta)=\lbrace(Nx,(t-N)x):x\in W\rbrace$. It lies in $Q$ if and only if $N=0$, and in $\lbrace(r,0)\rbrace$ if and only if $N=t$. In these two cases $2N-t$ is $-t$ and $t$. By Theorem 1 the structures $J_0$ and $J_t$ exist if and only if $t$ is invertible in $S$. Then $J_0(\Delta)=\lbrace(0,tx):x\in W\rbrace=Q$ and $J_t(\Delta)=\lbrace(tx,0):x\in W\rbrace=\lbrace(r,0):r\in W\rbrace$. ∎

## 7. Proof of Theorem 4

(a) By Theorem 2(c), $J$ is injective on $\Delta$ and $V=\Delta\oplus J(\Delta)$. The map $(a+b\omega)\otimes u\mapsto au+bJu$ from $K\otimes_R\Delta$ to $V$ is therefore bijective, and it is $K$-linear because $J^2=tJ-d$. Moreover $\tau(au+bJu)=au+b(t-J)u$ is the image of $\sigma(a+b\omega)\otimes u$.

(b) An operator commutes with $\tau$ if and only if it has the rows $(a,b)$ and $(b,a)$ with $a,b\in S$. On $\Delta$ it acts as $a+b$. So it fixes $\Delta$ pointwise if and only if $a=1-b$, and then it is $g_b=1+\hat b(\tau-1)$. It takes $(0,y)$ to $(by,y-by)=(by,by)+(0,(1-2b)y)$. By the proof of Theorem 2(b) it is invertible if and only if $1-2b\in S^\times$. In the coordinates of Theorem 2 it has $X'=b$ and $Y'=1-2b$. By (4) it changes $X=N$ to $N+b(t-2N)$.

Conjugation by an element of $C(\tau)$ preserves (1), so $C(\tau)$ acts on $\mathcal K$. Let $J,J'\in\mathcal K$. By Theorem 2(b) there is exactly one $g\in P$ with $gJg^{-1}=J'$. It remains to show that $g$ commutes with $\tau$. On $\Delta$ both $g$ and $\tau$ are the identity. For $u\in\Delta$

$$
g\tau Ju=g(tu-Ju)=tu-J'u=\tau J'u=\tau gJu .
$$

Since $V=\Delta+J(\Delta)$, $g$ commutes with $\tau$.

(c) Transitivity follows from (b). $C(\tau)$ maps $\Delta$, the set of fixed vectors of $\tau$, onto itself. Let $g\in C(\tau)$ commute with $J$. Then $g(u+Ju')=gu+Jgu'$ for $u,u'\in\Delta$. By (a), $g$ is determined by its restriction to $\Delta$. Conversely let $h$ be an automorphism of $\Delta$. By (a) the formula $g(u+Ju')=hu+Jhu'$ defines an invertible operator. It commutes with $J$, because $J(u+Ju')=-du'+J(u+tu')$. It commutes with $\tau$, because $\tau(u+Ju')=(u+tu')-Ju'$. So restriction is an isomorphism onto the automorphisms of $\Delta$.

The element over $h\in S^\times$ equals $\hat h$ if and only if $\hat h$ commutes with $J_N$. By Theorem 1 this holds if and only if $\hat hJ_N\hat h^{-1}$, which is a compatible structure with parameter $hNh^{-1}$, has the parameter $N$. So the group is $\lbrace\hat h\rbrace$ if and only if $hN=Nh$ for all $h\in S^\times$.

(d) We look for $N\in R$ with $2N-t$ a unit of $R$. Then the scalar $N$ gives an element of $\mathcal K$. Let $\mathfrak m_1,\dots,\mathfrak m_k$ be the maximal ideals of $R$. If $2\in\mathfrak m_i$, then $t\notin\mathfrak m_i$, since otherwise $t^2-4d\in\mathfrak m_i$. So $2N-t\notin\mathfrak m_i$ for every $N$. If $2\notin\mathfrak m_i$, then $2N\equiv t$ has exactly one solution modulo $\mathfrak m_i$, and the field $R/\mathfrak m_i$ has more than one element. By the Chinese remainder theorem there is an $N\in R$ that avoids these solutions for all $i$. Then $2N-t$ lies in no maximal ideal, so it is a unit.

For $R=W=\mathbb Z[\sqrt{-5}]$ we have $S=R$, and $t^2-4d=-5+4=-1$ is a unit. The units of $R$ are $1$ and $-1$, since $a^2+5b^2=1$ has only the solutions $a=\pm1$, $b=0$. But $2N-\sqrt{-5}=\pm1$ has no solution in $R$, because the coefficient of $\sqrt{-5}$ on the left is odd.

*The case $W=\mathbb F_2^n$.* By (b), $P\cap C(\tau)$ has $2^{n^2}$ elements, and $\lvert C(\tau)\rvert=2^{n^2}\lvert GL_n(2)\rvert$ by (c). The last statement about $J_0$ and $J_1$ is Theorem 5(d). ∎

## 8. Proof of Theorem 5

(a) If $g$ commutes with $N$, it commutes with $(2N-t)^{-1}$ and so with all blocks in (2). If $\hat g$ commutes with $J_N$, then $g$ commutes with the four blocks and therefore with $N$, the sum of the first two. If $2=0$ in $S$, all $N$ occur. If $2\in S^\times$, the map $N\mapsto2N-t$ is a bijection of $C(\Gamma)$ onto itself, because $C(\Gamma)$ contains the scalars and is closed under division by 2. The inverse of an invertible element of $C(\Gamma)$ lies in $C(\Gamma)$.

(b) The blocks of $L_G$ are $\pm G$ and $G^{-1}-G$, and $G$ is one of them.

(c) The first row is Theorems 1(d) and 2(d). By (a) and (b) the other rows need only the commutants. For $q$ even the number of structures is the number of all elements of the commutant. In the other two columns it is the number of invertible ones.

*Axis-diagonal.* An operator maps every $A_i$ into itself if and only if it commutes with $\hat g$ for the $n$ projections $g$ of $W$ onto the lines $\mathbb F_qe_i$ along the other unit vectors. The commutant of these projections is the set of diagonal matrices. It has $q^n$ elements, and $(q-1)^n$ of them are invertible.

*Rotation.* A matrix that commutes with $\rho$ is constant on the orbits of the rotation on the pairs of indices, so it is a linear combination of $1,\rho,\dots,\rho^{n-1}$. These matrices are linearly independent. Hence the commutant is $\mathbb F_q[x]/(x^n-1)$. Let $n=p^km$ with $p\nmid m$. Then $x^n-1=(x^m-1)^{p^k}$, and $x^m-1$ is a product of different irreducible polynomials. Their roots are the sets $\lbrace\zeta^i:i\in O\rbrace$ for a primitive $m$-th root of unity $\zeta$ and the orbits $O$. For an irreducible $h$ of degree $\ell$ the ring $\mathbb F_q[x]/(h^{p^k})$ has $q^{\ell p^k}(1-q^{-\ell})$ units. The Chinese remainder theorem gives the formula for $v_n$.

*$S_n$ with $n\ge2$.* $S_n$ has two orbits on the pairs of indices, so the commutant consists of the $q^2$ matrices $\alpha+\beta E$ with $\alpha,\beta\in\mathbb F_q$. Such a matrix maps the hyperplane $H=\lbrace x:\sum x_i=0\rbrace\ne0$ into itself and acts on it as $\alpha$. On $W/H$ it acts as $\alpha+n\beta$. So it is invertible if and only if $\alpha\ne0$ and $\alpha+n\beta\ne0$. If $p\mid n$ there are $q(q-1)$ such pairs, and otherwise $(q-1)^2$.

*$GL_n(q)$.* For $n=1$ all matrices are scalars. Let $n\ge2$ and let $\varepsilon_{ij}$ be the matrix with 1 in row $i$ and column $j$ and 0 elsewhere. If $N$ commutes with $1+\varepsilon_{ij}$ for all $i\ne j$, then $N\varepsilon_{ij}=\varepsilon_{ij}N$. The left side has column $i$ of $N$ as its column $j$ and zeros elsewhere. The right side has row $j$ of $N$ as its row $i$ and zeros elsewhere. Hence $N_{ki}=0$ for $k\ne i$ and $N_{ii}=N_{jj}$, so $N$ is scalar.

*Last row.* A diagonal matrix that commutes with a transitive group of permutation matrices has equal diagonal entries.

(d) The statement on $GL_n(2)$ is the fifth row. For the group of order 21 identify $W=\mathbb F_2^3$ with $\mathbb F_8$. Let $\Gamma$ be generated by the multiplication by a generator $\zeta$ of $\mathbb F_8^\times$ and by the map $z\mapsto z^2$. An operator that commutes with the multiplication by $\zeta$ is $\mathbb F_8$-linear, so it is a multiplication by some $a\in\mathbb F_8$. It commutes with squaring if and only if $a^2=a$. So $C(\Gamma)=\lbrace0,1\rbrace$.

For $n=3$ the third row gives $2^3=8$, the last row gives $J_0$ and $J_1$, and the fourth row gives the four matrices $\alpha+\beta E$. The only invertible diagonal matrix over $\mathbb F_2$ is 1. An invertible $\alpha+\beta E$ over $\mathbb F_2$ has $\alpha=1$ and $1+n\beta\ne0$, so for $n\ge2$ the value $\beta=1$ is allowed if and only if $n$ is even. For $n=1$ there is only the bridge $L_1$. For $n=3$ the formula for $v_n$ gives $8\cdot\frac12\cdot\frac34=3$, and $1,\rho,\rho^2$ are three invertible elements. ∎

Over $\mathbb F_q$ the structures that commute with $GL_n(q)$ form $q/2$ conjugate pairs for $q$ even and $(q-1)/2$ pairs for $q$ odd, by Theorem 1(e). So they form one pair exactly for $q=2$ and $q=3$.

## 9. Proof of Theorem 6

(a) From (5),

```math
L_G\tau=\begin{pmatrix}G&-G\\G&G^{-1}-G\end{pmatrix},\qquad\tau L_G=\begin{pmatrix}G^{-1}-G&G\\-G&G\end{pmatrix},
```

and the sum has the rows $(G^{-1},0)$ and $(0,G^{-1})$.

(b) Let $J\in\mathcal K$ and $L=J\tau$. Then $L^2=J(\tau J\tau)=J(t-J)=1$ and $L\tau+\tau L=J+\tau J\tau=t$. Conversely let $L^2=1$ and $L\tau+\tau L=t$, and put $J=L\tau$. Then $\tau J\tau=\tau L=t-J$ and $J(t-J)=L\tau\tau L=1$, so $J\in\mathcal K$. The two maps are inverse to each other. Since $\tau$ fixes $\Delta$ pointwise, $(J\tau)(\Delta)=J(\Delta)$. The last statement follows from (a).

(c) Let $M=L_G\tau$ and $Z=\hat g$ with $g=G^{-1}$. Then $M^{-1}=\tau L_G$, so (a) says $M+M^{-1}=Z$ and $M^2=ZM-1$. $Z$ commutes with $M$. Hence $M^3=ZM^2-M=(Z^2-1)M-Z$. If $M^3=1$, the upper right block gives $(G^{-2}-1)G=0$. So $G^{-2}=1$, $Z^2=1$ and $-Z=1$, which means $G=-1$. If $G=-1$, then $Z=-1$ and $M^3=1$.

(d) In characteristic 2 we have $-1=1$. By (b) with $t=1$, $L_G\tau$ is a compatible structure if and only if $G=1$. Let $G=1$. Then $M=L_1\tau$ satisfies $M^3=1$ by (c), and $M\ne1$ because $M+M^{-1}=1\ne0$. Two involutions whose product has order 3 generate a group isomorphic to $S_3$. Conversely let $L$ and $\tau$ generate a group isomorphic to $S_3$. We have $L\ne1$ and $L\ne\tau$, since $1$ and $\tau$ take $\Delta$ to itself and $L(\Delta)=Q\ne\Delta$. The product of two different involutions of $S_3$ has order 3, so $G=1$ by (c). Finally $L_1\tau(r,c)=L_1(c,r)=(r+c,r)=J_0(r,c)$. ∎

## 10. Proof of Theorem 7 and Corollary 8

In this section all spaces are over $\mathbb F_2$ unless stated otherwise. $J\in\mathcal K$ satisfies $J^3=1$. If $Jv=v$, then $0=(J^2+J+1)v=v$. So $J$ has no fixed vector except 0, and this also holds for the operator that $J$ induces on a subspace or a quotient. The $\mathbb F_4$-lines of $J$ are the subspaces of dimension 2 that $J$ maps to themselves.

**(a), lines.** Let $J=J_N$ and $J'=J_{N'}$. Put $V_+=\ker(J+J')$ and $V_-=\ker(J+J'+1)$. Clearly $V_+\cap V_-=0$.

*Every common line lies in $V_+$ or in $V_-$.* On a common line $\ell$ both $J$ and $J'$ act as elements of order 3 of $GL(\ell)\cong S_3$. This group has only two such elements, and they are inverse to each other. So on $\ell$ we have $J'=J$ or $J'=J^{-1}=J+1$.

*Every $J$-line in $V_+$ is a common line.* On $V_+$ the operators $J$ and $J'$ agree.

*$V_+$ is mapped to itself by $J$ and by $\tau$.* Let $Jv=J'v$. Then $J(Jv)=Jv+v=J'v+v=J'(J'v)=J'(Jv)$. Moreover $J\tau v=\tau(J+1)v=\tau(J'+1)v=J'\tau v$.

*$V_+$ has dimension $a$ over $\mathbb F_4$.* Let $v=x+Jy\in V_+$ with $x,y\in\Delta$, which is possible by Theorem 4(a). Then $v+\tau v=x+Jy+x+(J+1)y=y$ lies in $V_+$. So $Jy\in V_+$ and $x\in V_+$. Hence $V_+=(V_+\cap\Delta)\oplus J(V_+\cap\Delta)$. By Theorem 1, $J(x,x)=J'(x,x)$ if and only if $Nx=N'x$. So $V_+\cap\Delta$ has dimension $a$ over $\mathbb F_2$.

Hence $V_+$ contains $(4^a-1)/3$ lines. The operator $J'+1$ is the compatible structure with parameter $N'+1$, and $V_-=\ker(J+(J'+1))$. The same argument gives $(4^b-1)/3$ lines in $V_-$.

**(a), hyperplanes.** Let $H$ be a common hyperplane. On $V/H$, which has dimension 2, both operators have order 3. As before, the image of $J+J'$ or the image of $J+J'+1$ lies in $H$. Not both do, because $(J+J')+(J+J'+1)=1$, so the two images span $V$. The image $I$ of $J+J'$ is mapped to itself by $J$, because $J(J+J')=(J+J')(J'+1)$; both sides are equal to $J^2+JJ'$. Conversely let $H$ be a $J$-hyperplane that contains $I$. For $v\in H$ we have $J'v=Jv+(J+J')v\in H$, so $H$ is a common hyperplane. The dimension of $I$ over $\mathbb F_4$ is $n-a$, so $(4^a-1)/3$ hyperplanes contain $I$. For the other image replace $J'$ by $J'+1$ and $a$ by $b$.

**(b)** If $N'=N+1$, then $J'=J+1$ by Theorem 1(e), and the lines are the same. Conversely let all lines be common. Then (6) gives $4^a+4^b=4^n+1$. If $a,b\le n-1$, the left side is at most $2\cdot4^{n-1}<4^n$. So $a=n$ or $b=n$, that is, $N'=N$ or $N'=N+1$. The pairs $\lbrace N,N+1\rbrace$ number $2^{n^2-1}$, and $2^{n-1}$ for diagonal $N$.

**(c)** If $J$ is axis-diagonal, every axis plane is a line of $J$. Conversely let $\ell$ be a line of all axis-diagonal structures. For each $i$ compare $J_0$ with $J_{\varepsilon_{ii}}$. By (a), $\ell\subseteq V_+$ or $\ell\subseteq V_-$ for this pair. Here $V_+\cap\Delta$ consists of the $(x,x)$ with $x_i=0$, and $J_0$ is axis-diagonal, so $V_+$ is the sum of the axis planes $A_k$ with $k\ne i$. In the same way $V_-=A_i$. If $\ell\subseteq V_-$ for some $i$, then $\ell=A_i$. Otherwise $\ell$ lies in $\sum_{k\ne i}A_k$ for every $i$, so $\ell=0$, which is impossible.

For $n\ge2$ let $N$ be the companion matrix of an irreducible polynomial of degree $n$ over $\mathbb F_2$. It has no eigenvalue in $\mathbb F_2$. So $a=b=0$ for the pair $0,N$, and $J_0$ and $J_N$ have no common line.

**(d)** For $h\in GL_n(2)$ we have $\hat h(\mathrm{Lin}(J_N))=\mathrm{Lin}(\hat hJ_N\hat h^{-1})$, and $\hat hJ_N\hat h^{-1}$ has the parameter $hNh^{-1}$. By (b), $\mathrm{Lin}(J_N)$ is mapped to itself by a group $\Gamma$ if and only if for every $h\in\Gamma$

$$
hNh^{-1}=N+\chi(h),\qquad\chi(h)\in\mathbb F_2. \tag{8}
$$

Then $\chi$ is a homomorphism from $\Gamma$ to the additive group $\mathbb F_2$.

*$GL_n(2)$.* For $n=1$ there is one set of lines. Let $n\ge3$. For different $i,k,j$ the matrix $1+\varepsilon_{ij}$ is the commutator of $1+\varepsilon_{ik}$ and $1+\varepsilon_{kj}$. So $\chi(1+\varepsilon_{ij})=0$, and $N$ commutes with all $1+\varepsilon_{ij}$. By Section 8, $N$ is 0 or 1. Let $n=2$ and let $N$ have the rows $(p,u)$ and $(w,s)$. For $h=1+\varepsilon_{12}$ condition (8) is equivalent to $\varepsilon_{12}N+N\varepsilon_{12}=\chi(h)(1+\varepsilon_{12})$. The left side has the rows $(w,s+p)$ and $(0,w)$, so the condition is $w=p+s$. For $h=1+\varepsilon_{21}$ it is $u=p+s$ in the same way. These two matrices generate $GL_2(2)$. The solutions are $N=0$, $N=1$ and the two matrices with $s=p+1$ and $u=w=1$. The last two differ by 1. So there are two sets of lines.

*$S_n$.* For $n=1$ there is one set. Let $n\ge3$. The alternating group is generated by elements of order 3, so $\chi$ is trivial on it, and $N$ commutes with it. If $n\ge4$, the alternating group maps every pair of different indices to every other such pair: take a permutation with the required effect, and if it is odd, compose it with the transposition of two points outside the target pair. So $N$ is one of $0,1,E,1+E$. If $n=3$, then $N=\alpha+\beta\rho+\gamma\rho^2$. A transposition exchanges $\rho$ and $\rho^2$ under conjugation, so it changes $N$ by $(\beta+\gamma)(\rho+\rho^2)$. By (8) this is 0 or 1. Since $\rho+\rho^2=1+E$ is neither 0 nor 1, $\beta=\gamma$, and again $N\in\lbrace0,1,E,1+E\rbrace$. All four commute with $S_n$, and they form two pairs $\lbrace N,N+1\rbrace$. Let $n=2$ and let $h$ be the transposition. The matrices with $hNh^{-1}=N$ are the four matrices $\alpha+\beta E$. The condition $hNh^{-1}=N+1$ says $N_{22}=N_{11}+1$ and $N_{12}=N_{21}$, which gives four more matrices. Together they form four pairs.

**(e)** On the axis plane $A_i$, formula (3) for $n=1$ shows that $J_N$ acts as $J_0+N_{ii}$. So the set $\lbrace0,1,J_N,J_N+1\rbrace$ of operators on $A_i$ does not depend on $N$. There are $4^n$ choices for $(a_1,\dots,a_n)$ and $4^n$ for $w$, and the map determines them. ∎

**Corollary 8.** For two axis-diagonal structures with different sets of lines, $N+N'$ is a diagonal matrix different from 0 and 1. So $\lbrace a,b\rbrace=\lbrace1,2\rbrace$, and (6) gives $1+5=6$. The three axis planes and the three coordinate planes $A_i\oplus A_k$ are common to all axis-diagonal structures. So there are 3 common lines that are not axis planes and 3 common planes that are not coordinate planes. A line through 0 has $64/4=16$ translates and a plane through 0 has $64/16=4$. The $21-3=18$ oblique lines through 0 give $18\cdot16=288$ affine lines, of which $3\cdot16=48$ are common. The 18 oblique planes give $18\cdot4=72$ affine planes, of which $3\cdot4=12$ are common. ∎

## 11. Earlier work

Sources marked † were not consulted. They are cited for well-known results or as quoted in the source named with them.

- **Descent.** If $R$ and $K$ are fields, Theorem 4(a) and the transitivity in Theorem 4(c) are Galois descent for vector spaces. They are equivalent to the statement that $H^1(\mathrm{Gal}(K/R),GL_n(K))$ is trivial: A. Speiser, *Zahlentheoretische Sätze aus der Gruppentheorie*, Math. Z. 5 (1919), 1–6, [doi:10.1007/BF01203150](https://doi.org/10.1007/BF01203150)†; J.-P. Serre, *Local Fields*, Graduate Texts in Mathematics 67, Springer, 1979, Chapter X, §1, Proposition 3, [doi:10.1007/978-1-4757-5673-9](https://doi.org/10.1007/978-1-4757-5673-9)†. With them the count in Theorem 1(d) follows from $\lvert\mathcal K\rvert=\lvert C(\tau)\rvert/\lvert GL_n(q)\rvert$. The same count follows from the Skolem–Noether theorem, because $J$ and $\tau$ generate a matrix algebra of size 2 over the field. The proofs above use neither.
- **CNOT and SWAP.** M. Bataille, *Quantum circuits of CNOT gates*, [arXiv:2009.13247](https://arxiv.org/abs/2009.13247), shows that the circuits of CNOT gates on $n$ bits form the group $GL_n(2)$ and notes that for $n=2$ this group is isomorphic to $S_3$. So one half of the last equivalence in Theorem 6(d) is well known.
- **Spreads.** The sets $\mathrm{Lin}(J)$ are Desarguesian line spreads of the projective space of $V$. They go back to B. Segre, *Teoria di Galois, fibrazioni proiettive e geometrie non desarguesiane*, Ann. Mat. Pura Appl. 64 (1964), 1–76, [doi:10.1007/BF02410047](https://doi.org/10.1007/BF02410047)†. A survey is M. Lavrauw and G. Van de Voorde, *Field reduction and linear sets in finite geometry*, in: Topics in Finite Fields, Contemp. Math. 632 (2015), 271–293, [doi:10.1090/conm/632/12633](https://doi.org/10.1090/conm/632/12633), [arXiv:1310.8522](https://arxiv.org/abs/1310.8522).
- **Intersections of spreads.** A. Cossidente, G. Marino, F. Pavese, P. Santonastaso and J. Sheekey, *Segre varieties and Desarguesian spreads*, [arXiv:2605.22194](https://arxiv.org/abs/2605.22194) (2026), Theorem 4.6, determine the common elements of two different Desarguesian spreads that share $n+1$ elements any $n$ of which span the space. They extend a result of S. Rottey and G. Van de Voorde, *Pseudo-ovals in even characteristic and ovoidal Laguerre planes*, J. Combin. Theory Ser. A 129 (2015), 105–121, [doi:10.1016/j.jcta.2014.10.001](https://doi.org/10.1016/j.jcta.2014.10.001)†. For lines over $\mathbb F_2$ this assumption is never satisfied, so Theorem 7(a) is about pairs of spreads that their theorem does not cover. Indeed let $J$ and $J'$ be two $\mathbb F_4$-structures on $V$, compatible with the swap or not, that have $n+1$ such lines in common. As in Section 10, every common line lies in $V_+$ or in $V_-$. Let $i$ of the $n+1$ lines lie in $V_+$ and the others in $V_-$. If $1\le i\le n$, remove one of the lines in $V_+$. The other $n$ lines span $V$, so their sum is direct. Since $V_+\cap V_-=0$, the $i-1$ of them in $V_+$ span $V_+$, and $\dim V_+=2(i-1)$ over $\mathbb F_2$. Removing one of the lines in $V_-$ instead gives $\dim V_+=2i$, a contradiction. If $i=0$ or $i=n+1$, then $V_-=V$ or $V_+=V$, and the two spreads are equal.
- **This repository.** Theorems F and G of [the note on address layouts](address-layout-group.md) contain Theorem 1(d), the transitivity and the stabilisers of Theorem 4(c) over finite fields, the row of Theorem 5(c) for $GL_n(q)$ with $q$ even, the axis-diagonal count for $q=2$, and Theorem 2(d) with the $S_n$-equivariant bridges for $q=2$.

What this note adds is the description of the structures by the single matrix $N$ over any commutative ring, the common family of Theorem 2 with its one meeting point, the uniqueness in Theorem 3, the counts for the other symmetry conditions, Theorem 6 in the general form, and the number of common lines and hyperplanes in Theorem 7. We found no source that states these results in this form. The arguments are elementary linear algebra, the search was short, and no priority is claimed. All theorems here are written proofs. No machine-checked version is cited.

## 12. Finite checks

The program [swap-compatible-field-structures.py](swap-compatible-field-structures.py) uses only the Python standard library and exact arithmetic, reads no files and uses no random numbers. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/swap-compatible-field-structures.py
```

It prints `ok   <claim>` or `FAIL <claim>: got ..., expected ...` for every check and ends with `108 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 6 seconds of processor time.

Every family is found by a search over the defining equations and only then compared with the formulas. "All blocks" means a search over all operators on $V$. "Pairs $(A,B)$" means that the second equation in (1) is used first, in the form found in Section 5.

| Statement | Range checked |
| --- | --- |
| Theorem 1 | all blocks for $W=R$ with $R$ one of 13 rings with at most 9 elements, namely $\mathbb Z/2$ to $\mathbb Z/9$, $\mathbb F_4$, $\mathbb F_9$, $\mathbb F_2[x]/(x^2)$, $\mathbb F_3[x]/(x^2)$, $\mathbb F_2\times\mathbb F_2$, and all admissible $(t,d)$; all blocks for the modules $\mathbb Z/2$ over $\mathbb Z/4$ and $\mathbb Z/2\oplus\mathbb Z/3$ over $\mathbb Z/6$; all 65536 binary $4\times4$ matrices; pairs $(A,B)$ for $\mathbb Z/4\oplus\mathbb Z/2$ and $(\mathbb Z/2)^2$ over $\mathbb Z/4$ and for $\mathbb F_2^3$, $\mathbb F_4^2$, $\mathbb F_3^2$ and $\mathbb F_5^2$; the formula with $t^{-1}$ from Section 5 for $\mathbb F_4^2$, all $t\ne0$ and all $d$ |
| Theorem 2 | (a) to (c): all blocks and all monic quadratic polynomials for 11 of the 13 rings (not $\mathbb F_9$ and $\mathbb F_3[x]/(x^2)$), two of the modules and $\mathbb F_2^2$; (e): 141 cases $(W,t,d)$; (d): the bridges for all 13 rings, all four modules, $\mathbb F_2^2$, $\mathbb F_3^2$ and $\mathbb F_2^3$, using for $\lvert S\rvert>16$ that a bridge exchanges $\Delta$ and $Q$; the numbers 6, 2, 1 for $n=1$ and 20160, 576, 6 for $n=2$ over $\mathbb F_2$ of invertible maps, of those that take $\Delta$ to $Q$, and of the involutions among them |
| Theorem 3 | 371 cases $(W,t,d)$ |
| Theorem 4 | (a) to (c) for 362 cases with small $W$, for $\mathbb F_2^2$ and $\mathbb F_3^2$; transitivity for $\mathbb F_2^3$; the example in (d) |
| Theorem 5 | the counts on the operators themselves for $\mathbb F_2^n$ with $n\le3$ and for $\mathbb F_3^2$, $\mathbb F_4^2$, $\mathbb F_5^2$; the number of matrices in the commutants for $q=2,3,4,5,7,9$, with $q^n\le5000$ for the rotation and $2\le n\le7$ for $S_n$; the group of order 21 |
| Theorem 6 | (a) and (c) for 286 bridges, (b) for 45 cases, (d) for $\mathbb F_2^n$ with $n\le3$ |
| Theorem 7 | $n\le3$, with (a) for all 131328 pairs of structures at $n=3$; (d) also for $n=4$ over all 65536 matrices $N$, with $J_N$ taken from formula (3) |
| Corollary 8 | all numbers |
| Labels of the book | all 64 pairs $(r,c)$ for the three labels, and the digits of the bridge |

The computation covers only the listed rings, modules and dimensions. The theorems are proved above for all of them, and no proof uses the computation. The existence statement in Theorem 4(d) is checked only for the finite rings in the list, and the example in $\mathbb Z[\sqrt{-5}]$ only for coordinates up to 20; the general statements are the short proofs in Section 7. The literature statements in Section 11 are not checked.
