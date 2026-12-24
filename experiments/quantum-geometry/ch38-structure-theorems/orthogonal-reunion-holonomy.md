# What the angle 120° contributes at an orthogonal reunion

A gate moves the points of the three-dimensional sphere $S^3$. Suppose that two gates in a row take a point to the same place as one direct gate. An arrow attached to the point can be carried along the detour and back along the direct route. It returns turned. Chapter 38 of *Geometric Intuition for Quantum Computing* carries the arrow in two ways, for gates that turn space by 120°. It finds a quarter turn $L$ and a 120° turn $G$, a half turn between them, the 24 rotations of a cube, and a sharp lower bound 1 for a certain loss.

This note allows gates with arbitrary angles and shows where each of these facts comes from. The quarter turn holds for all gates. The half turn needs only that the second and the third gate parameter agree. The loss has a closed formula with two parameters. The two returns generate a finite group only in a short explicit list of cases, and otherwise their products come arbitrarily close to every rotation. If all three gate angles are equal and not 180°, finiteness forces the value 120° (or 240°, which is the same turn in the other direction). If the angles may differ, there are further finite cases, for example with $G$ a quarter turn.

## 1. The question

[Section 38.18.3.5](https://github.com/the-omega-institute/trureturing-books/blob/22b334f264b1183e96ff3a58799ca02dc5283899/books/quantum-geometry/en/ch38-s18-taiji-clifford-hopf-and-sixty-four-hexagram-fractran-gates.md#sec-ch38-18-strict-native-reunion) of the book uses the eight unit quaternions $(1\pm i\pm j\pm k)/2$. Two of them, $u_a$ and $u_b$, define the gate $G_{ab}(q)=u_aq\bar u_b$ on unit quaternions $q$. For three of them, the route $q_0\mapsto q_1=G_{ab}(q_0)\mapsto q_2=G_{bc}(q_1)$ is compared with the direct gate $G_{ac}$. The book asks for $q_2=G_{ac}(q_0)$ and for $q_0,q_1,q_2$ to be pairwise orthogonal. An example is $k\mapsto1\mapsto j$.

A tangent vector at $q_0$ can be carried around the triangle $q_0\to q_1\to q_2\to q_0$ in two ways: by parallel transport along the short great-circle arcs, which gives a rotation $L$, or by the derivatives of the gates, which gives a rotation $G$. The book's [proposition](https://github.com/the-omega-institute/trureturing-books/blob/22b334f264b1183e96ff3a58799ca02dc5283899/books/quantum-geometry/en/ch38-s18-taiji-clifford-hopf-and-sixty-four-hexagram-fractran-gates.md#prop-ch38-native-reunion-frames) states:

- $L$ turns by 90° and $G$ by 120°, and the squared inner product of the two unit axes is $1/3$;
- $L^{-1}G$ turns by 180°;
- $L$ and $G$ generate the 24 rotations of a cube;
- $\lvert Lv-v\rvert^2+\lvert Gv-v\rvert^2\ge1$ for every unit tangent vector $v$, and equality occurs.

All eight quaternions have real part $1/2$, and conjugation by a unit quaternion with real part $1/2$ is a turn by 120°. The proposition does not show which of its statements use this number. So the question is: what happens for three arbitrary unit quaternions $u_a,u_b,u_c$?

## 2. Definitions

**Quaternions.** $\mathbb H$ is the algebra of real quaternions with basis $1,i,j,k$. Write $\bar p$ for the conjugate, $\operatorname{Re}p$ and $\operatorname{Im}p$ for the real and imaginary part, $\lvert p\rvert^2=p\bar p$ and $\langle p,q\rangle=\operatorname{Re}(\bar pq)$. This is the usual inner product of $\mathbb R^4$. A quaternion is *pure* if its real part is $0$, and a *unit* if $\lvert p\rvert=1$. Pure quaternions are identified with vectors of $\mathbb R^3$, with dot product $x\cdot y$ and cross product $x\times y$. The units form the sphere $S^3$.

**Gates.** Fix units $u_a,u_b,u_c$ with real parts $\alpha,\beta,\gamma$, and put $G_{xy}(q)=u_xq\bar u_y$. We use the abbreviations

$$
S=\alpha^2+\beta^2+\gamma^2,\qquad s=\sqrt{1-\beta^2}.
$$

**Reunion.** Let $q_0\in S^3$, $q_1=G_{ab}(q_0)$ and $q_2=G_{ac}(q_0)$. There is a *strict orthogonal reunion* at $q_0$ if $G_{bc}(q_1)=q_2$ and $q_0,q_1,q_2$ are pairwise orthogonal.

**Tangent vectors.** The tangent space of $S^3$ at $q_0$ consists of the quaternions $q_0x$ with $x$ pure, and $\lvert q_0x\rvert=\lvert x\rvert$. We call $x$ the *body coordinates* of $q_0x$. A linear map of the tangent space is described by its action on $x$, and is called a rotation, with an axis and an angle, if this action is a rotation of $\mathbb R^3$.

For a unit vector $n$ and an angle $\theta$, let $R_n(\theta)$ be the rotation

$$
R_n(\theta)x=\cos\theta\,x+\sin\theta\,n\times x+(1-\cos\theta)(n\cdot x)\,n,
$$

and let $C_n=\lbrace R_n(t):t\in\mathbb R\rbrace$ be the circle group of all rotations about $n$.

**The two returns.** Suppose that there is a strict orthogonal reunion at $q_0$.

- $L$ is the Levi-Civita parallel transport of the round sphere along the short great-circle arcs from $q_0$ to $q_1$, from $q_1$ to $q_2$ and from $q_2$ back to $q_0$.
- Each gate is the restriction of a linear map of $\mathbb H$, so its derivative is given by the same formula. $G$ is the derivative of $G_{ab}$, followed by the derivative of $G_{bc}$ and the inverse of the derivative of $G_{ac}$:

$$
G(v)=\bar u_a\bigl(u_b(u_av\bar u_b)\bar u_c\bigr)u_c=\bar u_au_bu_av\bar u_b.
$$

**Loss.** $\ell(v)=\lvert Lv-v\rvert^2+\lvert Gv-v\rvert^2$ for a tangent vector $v$ at $q_0$.

**Group.** $\langle L,G\rangle$ is the group generated by $L$ and $G$.

## 3. Results

**Theorem 1 (existence).** Let $u_a,u_b,u_c$ be units with real parts $\alpha,\beta,\gamma$.

- (a) There is a strict orthogonal reunion at some $q_0$ if and only if (i) $\langle u_a,u_b\rangle=0$, (ii) $\langle u_b,u_c\rangle=0$ and (iii) $\alpha^2+\beta^2+\gamma^2\le1$.
- (b) Assume (i), (ii) and $\lvert\beta\rvert < 1$, and let $\hat b=\operatorname{Im}u_b/s$. The solutions are the points $q_0=\bar u_am$ with $m=\cos\varphi+\sin\varphi\thinspace \hat b$ and

$$
\frac{\alpha\gamma}{1-\beta^2}+K\cos(2\varphi-\varphi_1)=0,\qquad K=\frac{\sqrt{(1-\alpha^2-\beta^2)(1-\beta^2-\gamma^2)}}{1-\beta^2},
$$

  where $\varphi_1$ depends only on the gates. If $S > 1$, there is no solution. If $S < 1$, then $K > 0$ and there are exactly two pairs $\pm q_0$. If $S=1$ and $\alpha\gamma\ne0$, there is exactly one pair $\pm q_0$. If $S=1$ and $\alpha\gamma=0$, the solutions form a great circle. For $S=1$ the condition $\alpha\gamma=0$ is the same as $K=0$.
- (c) Assume (i), (ii) and $\lvert\beta\rvert=1$. Then $\alpha=\gamma=0$, and the solutions form a two-dimensional torus.
- (d) Real numbers $\alpha,\beta,\gamma$ are the real parts of three gates with a strict orthogonal reunion if and only if $\alpha^2+\beta^2+\gamma^2\le1$. An example with $r=\sqrt{1-S}$ is

$$
u_a=\alpha+\beta i+\gamma j+rk,\qquad u_b=-iu_a,\qquad u_c=-ju_a,\qquad q_0=\bar u_a .
$$

**Theorem 2 (the two returns).** Let there be a strict orthogonal reunion at $q_0$ with $\lvert\beta\rvert < 1$. Put $B=\bar q_0q_1$, $D=\bar q_0q_2$ and $E=BD$. Then $(B,D,E)$ is a right-handed orthonormal frame of pure quaternions, and there is a real number $r$ with $\alpha^2+\beta^2+\gamma^2+r^2=1$ and

$$
u_b=\beta-\alpha B+rD-\gamma E,\qquad u_c=\gamma-rB-\alpha D+\beta E .
$$

In body coordinates the following holds.

- (a) $L$ is the rotation by 90° about $E$, with $B\mapsto D\mapsto-B$. This uses only that $q_0,q_1,q_2$ are pairwise orthogonal.
- (b) $G$ is $x\mapsto u_bx\bar u_b$. It is the rotation by $2\arccos\beta$ about $n_G=\operatorname{Im}u_b/s$, and $E\cdot n_G=-\gamma/s$. So the squared inner product of the two axes is $\gamma^2/(1-\beta^2)$.
- (c) The traces are

$$
\operatorname{tr}L=1,\quad\operatorname{tr}G=4\beta^2-1,\quad\operatorname{tr}(L^{-1}G)=2(\beta-\gamma)^2-1,\quad\operatorname{tr}(LG)=2(\beta+\gamma)^2-1 .
$$

  In particular $L^{-1}G$ is a half turn if and only if $\beta=\gamma$.
- (d) Take two strict orthogonal reunions, possibly of different gates, with the same $\beta$ and the same $\gamma$. Write both pairs $(L,G)$ as matrices, each in its own frame $(B,D,E)$. Then conjugation by one rotation about the third axis carries the first pair into the second.

By (d) every quantity that is defined by $L$ and $G$ alone depends only on $\beta$ and $\gamma$. The parameter $\alpha$ only has to satisfy $\alpha^2\le1-\beta^2-\gamma^2$.

**Theorem 3 (the loss).** Under the assumptions of Theorem 2, $\ell(q_0x)=x^{\mathsf T}Mx$ with

$$
M=(6-4\beta^2)I-2EE^{\mathsf T}-4(1-\beta^2)\,n_Gn_G^{\mathsf T}.
$$

The eigenvalues of $M$ are $6-4\beta^2$ and

$$
\mu_\pm=3-2\beta^2\pm\sqrt{(1-2\beta^2)^2+8\gamma^2}=3-2\beta^2\pm\sqrt{(3-2\beta^2)^2-8(1-\beta^2-\gamma^2)} .
$$

The least value of $\ell$ on unit vectors is $\mu_-$. It is attained exactly at the unit vectors of the eigenspace of $\mu_-$, which lies in the span of $E$ and $n_G$. Moreover

- $\mu_-\ge1$ if and only if $8\gamma^2\le3-4\beta^2$, and $\mu_-=1$ exactly if $8\gamma^2=3-4\beta^2$;
- $\mu_-=0$ if and only if $\beta^2+\gamma^2=1$.

**Corollary 4 (equal real parts).** If $\alpha=\beta=\gamma=c$, then $c^2\le1/3$, and $M$ has the eigenvalues $2-4c^2,\ 4,\ 6-4c^2$. So $\ell(v)\ge2-4c^2\ge2/3$ for every unit vector $v$. The value $2-4c^2$ is attained exactly at the two unit vectors parallel to $q_0(\operatorname{Im}u_b-cE)$. The value $2/3$ occurs exactly for $c^2=1/3$ at these two vectors.

**Theorem 5 (the group).** Under the assumptions of Theorem 2, exactly one of the following holds.

- (a) $\beta^2+\gamma^2=1$. Then $\alpha=0$, and $L$ and $G$ have the same axis. If $\arccos\beta=\pi p/q$ with coprime positive integers $p,q$, the group $\langle L,G\rangle$ is cyclic of order $\operatorname{lcm}(4,q)$. If $\arccos\beta$ is not a rational multiple of $\pi$, the group is dense in the circle group of all rotations about $E$.
- (b) $\beta=\gamma=0$. Then $\langle L,G\rangle$ is the dihedral group of order 8.
- (c) $(\beta^2,\gamma^2)$ is $(\tfrac14,\tfrac14)$, $(\tfrac12,0)$ or $(0,\tfrac12)$. Then $\langle L,G\rangle$ is the rotation group of a cube, of order 24, and $E$ is a face normal of this cube.
- (d) In every other case $\langle L,G\rangle$ is dense in the group $SO(3)$ of all rotations.

**Corollary 6 (equal real parts).** If $\alpha=\beta=\gamma=c$, the group $\langle L,G\rangle$ is finite if and only if $c\in\lbrace0,\tfrac12,-\tfrac12\rbrace$. For $c=0$ it is dihedral of order 8. For $c=\pm\tfrac12$ it is the rotation group of the cube with the face normals $\pm q_1,\pm q_2,\pm q_0E$. For every other $c$ with $c^2\le1/3$ it is dense in $SO(3)$.

**Remarks.**

1. *No condition in Theorem 1(a) can be dropped.* The gates $u_a=u_b=i$, $u_c=j$ violate only (i). If $G_{bc}(q_1)=q_2$, then $\langle q_0,q_1\rangle=\langle u_a,u_b\rangle=1$ by Lemma E below, so $q_1=q_0$. The gates $u_a=j$, $u_b=u_c=i$ violate only (ii). Here $G_{ab}=G_{ac}$, so $q_1=q_2$ for every $q_0$. The gates $u_a=u_c=1$, $u_b=i$ violate only (iii). They have $S=2$ and $K=0$, and $q_2=q_0$ for every $q_0$. So there is no solution, and in particular no great circle of solutions as for $S=1$, $K=0$. An example with equal real parts and $K > 0$ is $u_b=\tfrac35+\tfrac45i$ and $u_a=u_c=\tfrac35-\tfrac9{20}i+\tfrac{\sqrt7}4j$. It also satisfies (i) and (ii) and has $S=\tfrac{27}{25}$. The equation in (b) has the constant term $\tfrac9{16}$ and the amplitude $K=\tfrac7{16}$, so it has no solution.
2. *The minimum may be attained on a circle.* For $\beta^2=\tfrac12$ and $\gamma=0$ we have $\mu_+=\mu_-=2$, and all unit vectors in the plane of the two axes are minimisers. For all other values the minimisers are two opposite vectors.
3. *Theorem 5 is a statement about any quarter turn.* Let $L$ be a quarter turn about $e$ and $G$ a rotation by $\theta$ about $n$, where $0 < \theta < 2\pi$. With $\beta=\cos(\theta/2)$ and $\gamma=-\sin(\theta/2)\thinspace e\cdot n$ we have $\beta^2+\gamma^2\le1$ and $\lvert\beta\rvert < 1$. By Theorem 1(d) with $\alpha=0$ there is a strict orthogonal reunion with these $\beta,\gamma$. Its two rotations have the same angles as the given pair and the same inner product of the axes, so a rotation of $\mathbb R^3$ conjugates one pair into the other. So Theorem 5 describes all groups that are generated by a quarter turn and one more rotation.
4. *The case $\lvert\beta\rvert=1$.* Then $u_b=\pm1$ and $G$ is the identity, because $G(v)=\bar u_au_bu_av\bar u_b=v$. The group is generated by $L$ and has order 4. The loss is $2(\lvert x\rvert^2-(E\cdot x)^2)$, with minimum $0$.

## 4. What comes from the angle 120°

The book's case is $\alpha=\beta=\gamma=\tfrac12$. The table lists its features with the general law.

| Feature for real parts $\tfrac12$ | General law | Holds exactly if |
| --- | --- | --- |
| $L$ is a quarter turn | the same | always |
| $G$ turns by 120° | the angle is $2\arccos\beta$ | $\beta=\pm\tfrac12$ (240° for the minus sign) |
| squared inner product of the axes is $\tfrac13$ | $\gamma^2/(1-\beta^2)$ | $3\gamma^2=1-\beta^2$ |
| $L^{-1}G$ is a half turn | trace $2(\beta-\gamma)^2-1$ | $\beta=\gamma$ |
| the loss is at least 1, and 1 occurs | minimum $\mu_-$ | $8\gamma^2=3-4\beta^2$ |
| eigenvalues $1,4,5$ of the loss | $2-4c^2,\ 4,\ 6-4c^2$ for equal real parts $c$ | $c=\pm\tfrac12$ among equal real parts |
| the 24 rotations of a cube | Theorem 5 | $(\beta^2,\gamma^2)\in\lbrace(\tfrac14,\tfrac14),(\tfrac12,0),(0,\tfrac12)\rbrace$ |
| two solutions up to sign for each triple of gates with (i) and (ii) | Theorem 1(b) | $S < 1$ |

So the bound 1 is not a general bound. For equal real parts the smallest possible value is $2/3$. For unequal real parts the minimum of the loss takes every value from $0$ to $2$. For $\beta=0$, for example, it is $3-\sqrt{1+8\gamma^2}$ with $0\le\gamma^2\le1$. In general the minimum is never larger than $2$, since $\mu_-\le3-2\beta^2-\lvert1-2\beta^2\rvert\le2$.

Among equal real parts, $\pm\tfrac12$ are the only nonzero values for which $L$ and $G$ generate a finite group. For unequal real parts there are other values. With $\beta=1/\sqrt2$, $\gamma=0$ and any $\alpha$ with $\alpha^2\le\tfrac12$, the group is again the rotation group of a cube, although $G$ is now a turn by 90°.

For real parts $\tfrac12$ Theorem 1 gives back the count in the book. Two of the eight units have the inner product $(1+x\cdot y)/4$, where $x,y$ are their sign vectors. This is $0$ if and only if $x\cdot y=-1$, that is, if the signs differ in exactly two places. This leaves $8\cdot3\cdot3=72$ triples. Here $S=\tfrac34$, the constant term is $\tfrac13$ and $K=\tfrac23$. So every triple has exactly two solutions up to sign.

## 5. Rotations and quaternions

For pure $x,y$ we have $xy=-x\cdot y+x\times y$. For a unit $u$, multiplication by $u$ from the left or from the right preserves $\langle\cdot,\cdot\rangle$, and $\operatorname{Re}(p\bar q)=\operatorname{Re}(\bar qp)=\langle q,p\rangle$.

**Lemma A.** Let $u=\cos(\theta/2)+\sin(\theta/2)\thinspace n$ with a pure unit $n$. Then $x\mapsto ux\bar u$ is the rotation $R_n(\theta)$ on pure quaternions, and its trace is $1+2\cos\theta=4(\operatorname{Re}u)^2-1$. The product of the rotations for $u$ and $w$ is the rotation for $uw$.

*Proof.* Put $c=\cos(\theta/2)$ and $t=\sin(\theta/2)$. Since $u$ commutes with $n$, the vector $n$ is fixed. For $x\perp n$ we have $nx=n\times x=-xn$ and $nxn=-xn^2=x$. So $ux\bar u=(c+tn)x(c-tn)=c^2x+ct(nx-xn)-t^2nxn=\cos\theta\thinspace x+\sin\theta\thinspace n\times x$. This proves the first claim. In the basis $n,x,n\times x$ the trace is $1+2\cos\theta=4c^2-1$. The last claim is associativity. ∎

A rotation is a half turn if and only if its trace is $-1$, and it is the identity if and only if its trace is $3$.

**Lemma B.** $\lvert R_n(\theta)x-x\rvert^2=2(1-\cos\theta)\bigl(\lvert x\rvert^2-(n\cdot x)^2\bigr)$.

*Proof.* The left side is $2\lvert x\rvert^2-2x\cdot R_n(\theta)x$, and $x\cdot R_n(\theta)x=\cos\theta\lvert x\rvert^2+(1-\cos\theta)(n\cdot x)^2$. ∎

**Lemma C.** Let $B,D$ be orthogonal pure units and $E=BD$. Then $E=B\times D$, and $(B,D,E)$ is a right-handed orthonormal frame with $B^2=D^2=E^2=-1$, $BD=-DB=E$, $DE=-ED=B$ and $EB=-BE=D$.

*Proof.* $BD=-B\cdot D+B\times D=B\times D$. In a right-handed orthonormal frame the cross product of two consecutive vectors is the third one, and for orthogonal pure quaternions the product is the cross product. ∎

## 6. Proof of Theorem 1

**Lemma D.** Let $q_0\in\mathbb H$ and $m=u_aq_0$. Then $G_{bc}(G_{ab}(q_0))=G_{ac}(q_0)$ if and only if $mu_b=u_bm$. For $\lvert\beta\rvert < 1$ this means $m\in\mathbb R+\mathbb R\operatorname{Im}u_b$. So the points $q_0$ with this property form the plane spanned by $\bar u_a$ and $\bar u_a\operatorname{Im}u_b$.

*Proof.* $G_{bc}(G_{ab}(q_0))=u_bm\bar u_b\bar u_c$ and $G_{ac}(q_0)=m\bar u_c$. They are equal if and only if $u_bm\bar u_b=m$, that is, $u_bm=mu_b$. The commutator of $m$ and $u_b$ is $2\operatorname{Im}m\times\operatorname{Im}u_b$. If $\operatorname{Im}u_b\ne0$, it vanishes exactly if $\operatorname{Im}m$ is a multiple of $\operatorname{Im}u_b$. ∎

**Lemma E.** Let $q_0$ be a unit with the property in Lemma D, $m=u_aq_0$ and $a'=\bar mu_am$. Then $\operatorname{Re}a'=\alpha$, $q_0=\bar u_am=m\bar a'$, $q_1=m\bar u_b$, $q_2=m\bar u_c$, and

$$
\bar q_0q_1=a'\bar u_b,\quad\bar q_0q_2=a'\bar u_c,\quad\bar q_1q_2=u_b\bar u_c;\qquad
\langle q_0,q_1\rangle=\langle u_a,u_b\rangle,\quad\langle q_0,q_2\rangle=\langle a',u_c\rangle,\quad\langle q_1,q_2\rangle=\langle u_b,u_c\rangle .
$$

*Proof.* The formulas for $q_0,q_1,q_2$ and for the three products follow directly from the definitions. Taking real parts gives $\langle q_0,q_1\rangle=\langle a',u_b\rangle$ and the other two equations. Finally $\langle a',u_b\rangle=\langle\bar mu_am,u_b\rangle=\langle u_a,mu_b\bar m\rangle=\langle u_a,u_b\rangle$, since $m$ and $u_b$ commute. ∎

**Lemma F (normal form).**

- (a) At a strict orthogonal reunion let $B=\bar q_0q_1$, $D=\bar q_0q_2$ and $E=BD$. Then $(B,D,E)$ is a right-handed orthonormal frame of pure quaternions, and with some real $r$

$$
a'=\alpha+\beta B+\gamma D+rE,\quad S+r^2=1,\quad u_b=-Ba'=\beta-\alpha B+rD-\gamma E,\quad u_c=-Da'=\gamma-rB-\alpha D+\beta E .
$$

- (b) Conversely, let $(B,D,E)$ be a right-handed orthonormal frame of pure quaternions, and let $\alpha,\beta,\gamma,r$ be real numbers with $S+r^2=1$. Define $a',u_b,u_c$ by these formulas. Take any unit $m$ that commutes with $u_b$, and put $u_a=ma'\bar m$ and $q_0=\bar u_am$. Then $u_a,u_b,u_c$ have the real parts $\alpha,\beta,\gamma$, there is a strict orthogonal reunion at $q_0$, and its frame is $(B,D,E)$.

*Proof.* (a) $B$ and $D$ are units. Their real parts are $\langle q_0,q_1\rangle=\langle q_0,q_2\rangle=0$, and $\langle B,D\rangle=\langle q_1,q_2\rangle=0$. So Lemma C applies. By Lemma E, $B=a'\bar u_b$ and $D=a'\bar u_c$, hence $a'=Bu_b=Du_c$ and $u_b=-Ba'$, $u_c=-Da'$. The coordinates of the unit $a'$ in the orthonormal basis $1,B,D,E$ are $\operatorname{Re}a'=\alpha$, $\langle B,a'\rangle=\operatorname{Re}(-Ba')=\operatorname{Re}u_b=\beta$, in the same way $\gamma$, and a fourth number $r$. Expanding $-Ba'$ and $-Da'$ with Lemma C gives the formulas.

(b) The same expansion shows that $u_b$ and $u_c$ have the real parts $\beta$ and $\gamma$. Since $u_aq_0=m$ commutes with $u_b$, Lemma D gives $G_{bc}(q_1)=q_2$. The element $a'$ is the one of Lemma E, because $\bar mu_am=a'$. From $a'=Bu_b=Du_c$ and Lemma E we get $\bar q_0q_1=B$ and $\bar q_0q_2=D$. Since $1,B,D$ are orthonormal, $q_0,q_1,q_2$ are pairwise orthogonal. ∎

*Proof of Theorem 1.* **Necessity in (a) and (d).** At a strict orthogonal reunion Lemma E gives (i) and (ii), and Lemma F(a) gives $S=1-r^2\le1$.

**Part (d).** Use Lemma F(b) with $(B,D,E)=(i,j,k)$ and $m=1$. Then $u_a=a'$ and $q_0=\bar u_a$.

**Part (b).** Let $\lvert\beta\rvert < 1$ and assume (i) and (ii). By Lemmas D and E a unit $q_0$ is a solution if and only if $m=u_aq_0$ is a unit in $\mathbb R+\mathbb R\hat b$ and $\langle\bar mu_am,u_c\rangle=0$. The units are $m=\cos\varphi+\sin\varphi\thinspace \hat b$. By Lemma A, $x\mapsto\bar mxm$ is the rotation $R_{\hat b}(-2\varphi)$. Write $\operatorname{Im}u_a=a_1\hat b+a_\perp$ and $\operatorname{Im}u_c=c_1\hat b+c_\perp$ with $a_\perp,c_\perp$ orthogonal to $\hat b$. Then

$$
\langle\bar mu_am,u_c\rangle=\alpha\gamma+a_1c_1+\bigl(R_{\hat b}(-2\varphi)a_\perp\bigr)\cdot c_\perp=\alpha\gamma+a_1c_1+\lvert a_\perp\rvert\lvert c_\perp\rvert\cos(2\varphi-\varphi_1)
$$

with a constant $\varphi_1$. Condition (i) says $\alpha\beta+sa_1=0$, and (ii) says $\beta\gamma+sc_1=0$. Since $s^2+\beta^2=1$, we get

$$
\alpha\gamma+a_1c_1=\alpha\gamma+\frac{\alpha\beta^2\gamma}{s^2}=\frac{\alpha\gamma}{s^2},\qquad
\lvert a_\perp\rvert^2=1-\alpha^2-\frac{\alpha^2\beta^2}{s^2}=\frac{s^2-\alpha^2}{s^2},\qquad
\lvert c_\perp\rvert^2=\frac{s^2-\gamma^2}{s^2}.
$$

This is the equation in (b). To count its solutions, put $C=\alpha\gamma/s^2$, $X=\rho\cos\varphi$ and $Y=\rho\sin\varphi$. Multiplied by $\rho^2$, the left side of the equation becomes the quadratic form

$$
C(X^2+Y^2)+K\cos\varphi_1\,(X^2-Y^2)+2K\sin\varphi_1\,XY .
$$

Its zeros form a union of lines through the origin, and every line contains one pair $\pm m$, hence one pair $\pm q_0$. The determinant of the form is

$$
C^2-K^2=\frac{\alpha^2\gamma^2-(s^2-\alpha^2)(s^2-\gamma^2)}{s^4}=\frac{\alpha^2+\gamma^2-s^2}{s^2}=\frac{S-1}{s^2}.
$$

If $S > 1$, the form is definite and has no zero except the origin. If $S < 1$, it is indefinite and has exactly two lines of zeros, and $K^2 > C^2\ge0$. If $S=1$, then $K=\lvert C\rvert$. So either $\alpha\gamma\ne0$, and the form has rank 1 and one line of zeros, or $\alpha\gamma=0$, and the form is $0$. In the last case every unit $m\in\mathbb R+\mathbb R\hat b$ gives a solution, and these solutions form a great circle.

**Part (c).** If $u_b=\pm1$, conditions (i) and (ii) say $\alpha=\gamma=0$, so $u_a$ and $u_c$ are pure and $S=1$. Every $m$ commutes with $u_b$. By Lemma E the solutions are given by the units $m$ with $\bar mu_am\perp u_c$. Choose a pure unit $w\perp u_c$ and a unit $m_0$ with $\bar m_0u_am_0=w$. This is possible, because every rotation of $\mathbb R^3$ has the form in Lemma A. For real $t$ let $e^{tu}=\cos t+\sin t\thinspace u$. If $m$ is a solution, $\bar mu_am$ is a unit vector in the plane orthogonal to $u_c$. So it equals $e^{-tu_c}we^{tu_c}=\bar m_1u_am_1$ with $m_1=m_0e^{tu_c}$ for some $t$. Then $m\bar m_1$ commutes with $u_a$, so it is $e^{\sigma u_a}$ for some $\sigma$. Hence the solutions are $m=e^{\sigma u_a}m_0e^{tu_c}$ with arbitrary $\sigma,t$. Two pairs $(\sigma,t)$ and $(\sigma',t')$ give the same $m$ if and only if $e^{(\sigma-\sigma')w}=e^{(t'-t)u_c}$. Since $w\perp u_c$, both sides are then $1$ or both are $-1$. So the solution set is the torus $(\mathbb R/2\pi\mathbb Z)^2$ divided by the translation by $(\pi,\pi)$, which is again a torus.

**Sufficiency in (a).** For $\lvert\beta\rvert < 1$ this is contained in (b), and for $\lvert\beta\rvert=1$ in (c). ∎

## 7. Proof of Theorem 2

**Lemma G.** Let $p,q$ be orthogonal unit vectors in $\mathbb R^4$. Parallel transport on $S^3$ along the short great-circle arc from $p$ to $q$ takes a tangent vector $v$ at $p$ to $v-\langle q,v\rangle(p+q)$.

*Proof.* The arc is $\sigma(t)=\cos t\thinspace p+\sin t\thinspace q$ with $0\le t\le\pi/2$. Put $V(t)=v-\langle q,v\rangle q+\langle q,v\rangle\sigma'(t)$. Then $V(0)=v$. Since $\langle p,v\rangle=0$ and $\langle\sigma,\sigma'\rangle=0$, we have $\langle\sigma(t),V(t)\rangle=\sin t\langle q,v\rangle-\sin t\langle q,v\rangle=0$, so $V$ is tangent to $S^3$. Its derivative $V'=\langle q,v\rangle\sigma''=-\langle q,v\rangle\sigma$ is normal to $S^3$. The covariant derivative of the round sphere is the tangential part of the derivative in $\mathbb R^4$. So $V$ is parallel, and parallel fields are determined by their initial value. The end value is $V(\pi/2)=v-\langle q,v\rangle q-\langle q,v\rangle p$. ∎

**Lemma H.** Let $q_0,q_1,q_2,h$ be an orthonormal basis of $\mathbb R^4$. Transport along the three short arcs $q_0\to q_1\to q_2\to q_0$ is the linear map $L$ with $Lq_1=q_2$, $Lq_2=-q_1$ and $Lh=h$.

*Proof.* By Lemma G the three steps are $q_1\mapsto-q_0\mapsto-q_0\mapsto q_2$, then $q_2\mapsto q_2\mapsto-q_1\mapsto-q_1$, and $h\mapsto h\mapsto h\mapsto h$. ∎

*Proof of Theorem 2.* The frame and the normal form are Lemma F(a).

(a) The vectors $q_1,q_2,q_0E$ have the body coordinates $B,D,E$. By Lemma H, $L$ maps $B\mapsto D$, $D\mapsto-B$ and $E\mapsto E$. Since $E\times B=D$, this is $R_E(\pi/2)$.

(b) $G(q_0x)=\bar u_au_b(u_aq_0)x\bar u_b=\bar u_au_bmx\bar u_b=\bar u_amu_bx\bar u_b=q_0(u_bx\bar u_b)$ by Lemma D. Lemma A gives axis and angle. The $E$-coordinate of $\operatorname{Im}u_b$ is $-\gamma$.

(c) The first two traces follow from Lemma A. By (a), $L$ is conjugation by $\lambda=(1+E)/\sqrt2$. So $L^{-1}G$ and $LG$ are conjugations by $\bar\lambda u_b$ and $\lambda u_b$. Their real parts are

$$
\operatorname{Re}(\bar\lambda u_b)=\langle\lambda,u_b\rangle=\frac{\beta-\gamma}{\sqrt2},\qquad
\operatorname{Re}(\lambda u_b)=\langle\bar\lambda,u_b\rangle=\frac{\beta+\gamma}{\sqrt2},
$$

and Lemma A gives the traces. The trace of $L^{-1}G$ is $-1$ if and only if $\beta=\gamma$.

(d) In the frame $(B,D,E)$ the vector $\operatorname{Im}u_b$ has the coordinates $(-\alpha,r,-\gamma)$, and the length of $(-\alpha,r)$ is $\sqrt{1-\beta^2-\gamma^2}$. So for equal $\beta,\gamma$ some rotation about $E$ carries one of these vectors to the other. It commutes with $L$, and it conjugates $G$ into the rotation by the same angle about the other axis. ∎

## 8. Proof of Theorem 3 and Corollary 4

*Proof of Theorem 3.* The cosine of the angle of $L$ is $0$, and that of $G$ is $2\beta^2-1$. By Lemma B

$$
\ell(q_0x)=2\bigl(\lvert x\rvert^2-(E\cdot x)^2\bigr)+4(1-\beta^2)\bigl(\lvert x\rvert^2-(n_G\cdot x)^2\bigr).
$$

This is $x^{\mathsf T}Mx$. Put $N=\operatorname{Im}u_b=sn_G$, $\tau=6-4\beta^2$ and $P=2EE^{\mathsf T}+4NN^{\mathsf T}$. Then $M=\tau I-P$. Let $A$ be the $3\times2$ matrix with the columns $\sqrt2E$ and $2N$. Then $P=AA^{\mathsf T}$, so the eigenvalues of $P$ are $0$ and the two eigenvalues of

```math
A^{\mathsf T}A=\begin{pmatrix}2&2\sqrt2\,E\cdot N\\2\sqrt2\,E\cdot N&4\lvert N\rvert^2\end{pmatrix}.
```

Since $E\cdot N=-\gamma$ and $\lvert N\rvert^2=1-\beta^2$, its trace is $6-4\beta^2=\tau$ and its determinant is $8(1-\beta^2-\gamma^2)$. If $\lambda_1,\lambda_2$ are its eigenvalues, then $\tau-\lambda_1=\lambda_2$ and $\tau-\lambda_2=\lambda_1$. So $M$ has the eigenvalues $\tau,\lambda_1,\lambda_2$, and $\lambda_1,\lambda_2$ are the roots $\mu_\pm$ of $\lambda^2-\tau\lambda+8(1-\beta^2-\gamma^2)$. This gives the second formula for $\mu_\pm$. The first one follows from

$$
(3-2\beta^2)^2-8(1-\beta^2-\gamma^2)=(1-2\beta^2)^2+8\gamma^2 .
$$

We have $\mu_-\le\tau/2 < \tau$. So $\mu_-$ is the least eigenvalue, and it is the minimum of the form on the unit sphere, attained exactly on the unit vectors of the eigenspace. A vector $x$ in this eigenspace satisfies $Px=(\tau-\mu_-)x$ with $\tau-\mu_- > 0$, so it lies in the image of $P$, which is contained in the span of $E$ and $N$.

Finally $\mu_-\ge1$ means $\sqrt{(1-2\beta^2)^2+8\gamma^2}\le2-2\beta^2$. The right side is positive, so we may square. The result is $8\gamma^2\le4(1-\beta^2)^2-(1-2\beta^2)^2=3-4\beta^2$, with equality in the same cases. And $\mu_-=0$ holds if and only if $\mu_-\mu_+=8(1-\beta^2-\gamma^2)=0$, because $\mu_+\ge\tau/2 > 0$. ∎

*Proof of Corollary 4.* Theorem 1(a) gives $3c^2\le1$. Since $(1-2c^2)^2+8c^2=(1+2c^2)^2$, we get $\mu_+=4$ and $\mu_-=2-4c^2$. With $N\cdot E=-c$ and $\lvert N\rvert^2=1-c^2$,

$$
P(N-cE)=2E(-c-c)+4N(1-c^2+c^2)=4(N-cE),
$$

so $M(N-cE)=(\tau-4)(N-cE)=(2-4c^2)(N-cE)$. The vector $N-cE$ is not $0$, since $\lvert N\rvert^2=1-c^2 > c^2$. The eigenvalue $2-4c^2$ is smaller than $4$ and than $6-4c^2$, so it is simple. Finally $2-4c^2\ge2/3$, with equality exactly for $c^2=1/3$. ∎

## 9. Proof of Theorem 5 and Corollary 6

We need four facts about groups of rotations. The first two are standard and are proved here so that the note is complete.

**Lemma J (irrational angles).** If $\theta/\pi$ is irrational, the powers of $R_n(\theta)$ are dense in $C_n$.

*Proof.* Let $k\ge1$. Among the $k+1$ angles $0,\theta,\dots,k\theta$ two differ by less than $2\pi/k$ modulo $2\pi$. Their difference $\delta$ is a multiple of $\theta$ modulo $2\pi$, and it is not $0$, because $\theta/\pi$ is irrational. The multiples of $\delta$ come within $2\pi/k$ of every angle. ∎

**Lemma K (two circles).** If $a,b$ are unit vectors with $a\ne\pm b$, then $C_a$ and $C_b$ generate $SO(3)$.

*Proof.* Let $W$ be the group that they generate, and let $\varphi$ be the angle between $a$ and $b$, so $0 < \varphi < \pi$. The angle $d(t)$ between $a$ and $R_b(t)a$ is continuous with $d(0)=0$. Since $R_b(\pi)a=2(a\cdot b)b-a$, we have $\cos d(\pi)=2\cos^2\varphi-1$ and so $d(\pi)=\varepsilon$ with $\varepsilon=\min(2\varphi,2\pi-2\varphi) > 0$. So for every $\delta\in[0,\varepsilon]$ some point of $Wa$ has the angle $\delta$ to $a$. By rotations about $a$ we reach all points with this angle. So $Wa$ contains all points with angle at most $\varepsilon$ to $a$.

Suppose that $Wa$ contains all points with angle at most $k\varepsilon$ to $a$, and let the angle between $q$ and $a$ be at most $(k+1)\varepsilon$. There is a point $p=wa$, $w\in W$, on a shortest great-circle arc from $a$ to $q$ whose angle to $a$ is at most $k\varepsilon$ and whose angle to $q$ is at most $\varepsilon$. Then $w^{-1}q$ has angle at most $\varepsilon$ to $a$, so it lies in $Wa$, and so does $q$. By induction $Wa$ is the whole sphere. For $g\in SO(3)$ choose $w\in W$ with $wa=ga$. Then $w^{-1}g$ fixes $a$, so it lies in $C_a\subseteq W$, and $g\in W$. ∎

**Lemma L (infinite closed groups).** An infinite closed subgroup $H$ of $SO(3)$ contains $C_n$ for some unit vector $n$.

*Proof.* $H$ is compact and infinite, so there are pairwise different elements $h_k\in H$ that converge to some $h\in H$. Then $g_k=h^{-1}h_k$ lies in $H$ and converges to the identity, and at most one $g_k$ is the identity. Omit it. Write $g_k=R_{n_k}(\theta_k)$ with $0 < \theta_k\le\pi$. Then $\theta_k\to0$. Pass to a subsequence such that $n_k$ converges to a unit vector $n$. For $t\in\mathbb R$ let $m_k$ be the largest integer with $m_k\theta_k\le t$. Then $m_k\theta_k\to t$, so $g_k^{m_k}=R_{n_k}(m_k\theta_k)\to R_n(t)$. Since $H$ is closed, $R_n(t)\in H$. ∎

**Lemma M (finite groups with a quarter turn).** Let $F$ be a finite group of rotations of $\mathbb R^3$ that contains the quarter turn $R_e(\pi/2)$. If some element of $F$ does not map the line $\mathbb Re$ to itself, then $F$ is the rotation group of a cube with face normal $e$. It has 24 elements.

*Proof.* Let $Q=\lbrace\pm ge:g\in F\rbrace$. This is a finite set of unit vectors, $F$ permutes it, and it spans at least two different lines. For $p=\pm ge\in Q$ the quarter turns $R_p(\pm\pi/2)$ are conjugates of $R_e(\pm\pi/2)$ by $g$, so they belong to $F$.

Among all pairs $p,q\in Q$ with $q\ne\pm p$ choose one with the smallest angle. This angle is at most $\pi/2$, since otherwise $p$ and $-q$ would have a smaller one. So $c=p\cdot q$ satisfies $0\le c < 1$. The two vectors

$$
a=R_p(\pi/2)\,q=p\times q+cp,\qquad b=R_q(-\pi/2)\,p=p\times q+cq
$$

belong to $Q$. Since $p\times q$ is orthogonal to $p$ and $q$ and $\lvert p\times q\rvert^2=1-c^2$,

$$
a\cdot b-c=(1-c^2)+c^3-c=(1-c)(1-c^2) > 0 .
$$

So the angle between $a$ and $b$ is smaller than the angle between $p$ and $q$. By the choice of $p,q$ this is only possible if $b=\pm a$, and $b=-a$ is excluded by $a\cdot b > 0$. So $a=b$, hence $cp=cq$ and $c=0$.

The smallest angle is therefore $\pi/2$, and any two different lines spanned by elements of $Q$ are orthogonal. Also $a=p\times q$ belongs to $Q$. So $Q=\lbrace\pm p,\pm q,\pm p\times q\rbrace$. This is the set of face normals of a cube, and $e\in Q$. Every element of $F$ permutes $Q$, so $F$ is contained in the rotation group $O$ of this cube. In the basis $p,q,p\times q$ the elements of $O$ are the signed permutation matrices of determinant 1, and their number is 24.

The quarter turns about the three axes belong to $F$, and with them every element of $Q$ can be moved to every other. The elements of $F$ that fix $e$ include the four powers of $R_e(\pi/2)$. So $\lvert F\rvert\ge6\cdot4=24$, and $F=O$. ∎

The core of this proof is the figure $p,q,a,b$. In a plane it would be a square with $\lvert a-b\rvert=\lvert p-q\rvert$. On a sphere the fourth side is shorter, and this contradicts the choice of the shortest side unless the figure closes up to a triangle with three right angles.

*Proof of Theorem 5.* The conditions in (a), (b) and (c) exclude each other, since $\beta^2+\gamma^2$ is $1$, $0$ and $\tfrac12$. Let $F=\langle L,G\rangle$. Since $\lvert\beta\rvert < 1$, $G$ is not the identity.

*Case (a).* Let $\beta^2+\gamma^2=1$. Then $\alpha=r=0$ by $S+r^2=1$, and $\gamma\ne0$. So $n_G=\mp E$, and $L$ and $G$ belong to $C_E$. The angle of $G$ is $2\arccos\beta$ about $n_G$. If $\arccos\beta=\pi p/q$ with coprime $p,q$, this is $p$ times $2\pi/q$, so $G$ has the order $q$. In the circle group $C_E$ the elements $L$ and $G$, of orders $4$ and $q$, generate the cyclic subgroup of order $\operatorname{lcm}(4,q)$. If $\arccos\beta$ is not a rational multiple of $\pi$, Lemma J applies to $G$.

*Case (b).* Let $\beta=\gamma=0$. Then $G$ is a half turn about an axis orthogonal to $E$, so $GE=-E$ and $GLG^{-1}=R_{-E}(\pi/2)=L^{-1}$. So $F$ consists of the elements $L^k$ and $L^kG$ with $0\le k\le3$. The first four fix $E$, the others do not. So these are eight different elements, and $F$ is the dihedral group of order 8.

*When does $G$ preserve the line $\mathbb RE$?* If $GE=E$, then $n_G=\pm E$ and $\gamma^2=1-\beta^2$, which is case (a). If $GE=-E$, then $-1$ is an eigenvalue of $G$, so $G$ is a half turn and $E$ is orthogonal to its axis. So $\beta=0$ and $\gamma=0$, which is case (b).

*Case (c).* We choose vectors $e_1,e_2$ such that $e_1,e_2,E$ is an orthonormal basis and $G$ permutes the set $\lbrace\pm e_1,\pm e_2,\pm E\rbrace$. Let $w$ be the component of $n_G$ orthogonal to $E$. Its squared length is $1-\gamma^2/(1-\beta^2)$.

- For $\beta^2=\gamma^2=\tfrac14$ we have $\lvert E\cdot n_G\rvert=1/\sqrt3$ and $\lvert w\rvert^2=\tfrac23$. Choose orthonormal $e_1,e_2$ orthogonal to $E$ with $w=(e_1+e_2)/\sqrt3$. Then $n_G=(e_1+e_2\pm E)/\sqrt3$, and $G$ is a turn by 120° or 240° about this axis. It permutes $e_1,e_2,\pm E$ cyclically.
- For $\beta^2=\tfrac12$, $\gamma=0$ the rotation $G$ is a turn by 90° or 270° about $n_G\perp E$. Take $e_1=n_G$ and $e_2$ orthogonal to $e_1$ and $E$.
- For $\beta=0$, $\gamma^2=\tfrac12$ the rotation $G$ is the half turn about $n_G=(e_1\pm E)/\sqrt2$, where $e_1=\sqrt2w$. It maps $e_1$ to $\pm E$ and $E$ to $\pm e_1$, and $e_2$ to $-e_2$.

So $F$ is contained in the finite rotation group of a cube. It contains the quarter turn $L$ about $E$, and $G$ does not preserve the line $\mathbb RE$, since neither (a) nor (b) holds. By Lemma M, $F$ is the rotation group of a cube with face normal $E$.

*Case (d).* Assume that none of (a), (b), (c) holds. Then $G$ does not preserve the line $\mathbb RE$.

First we show that $F$ is infinite. If $F$ were finite, it would be the rotation group of a cube with face normal $E$ by Lemma M. Let $e_1,e_2$ be the other two face normals up to sign. The group has 23 elements different from the identity. Three of them are rotations about $E$, and four are half turns about an axis orthogonal to $E$, namely about $e_1,e_2$ and $(e_1\pm e_2)/\sqrt2$. These seven preserve the line $\mathbb RE$. The remaining 16 are

- four quarter turns about $e_1$ and $e_2$, with $\beta^2=\tfrac12$ and $\gamma=0$;
- eight turns by 120° about the axes $(\pm e_1\pm e_2\pm E)/\sqrt3$, with $\beta^2=\tfrac14$ and $\gamma^2=(1-\beta^2)\cdot\tfrac13=\tfrac14$;
- four half turns about $(e_1\pm E)/\sqrt2$ and $(e_2\pm E)/\sqrt2$, with $\beta=0$ and $\gamma^2=\tfrac12$.

Here $\beta^2=(\operatorname{tr}G+1)/4$ and $\gamma^2=(1-\beta^2)(E\cdot n_G)^2$ were computed from Theorem 2(b) and (c). So $G$ would satisfy (c), a contradiction.

Now let $H$ be the closure of $F$. It is an infinite closed subgroup, so $C_n\subseteq H$ for some $n$ by Lemma L. Then $C_{gn}=gC_ng^{-1}\subseteq H$ for $g\in\lbrace L,G\rbrace$. If $n\ne\pm E$, then $Ln\ne\pm n$, because a quarter turn maps no line to itself except its axis. If $n=\pm E$, then $Gn\ne\pm n$. In both cases $H$ contains the circle groups of two different axes, and Lemma K gives $H=SO(3)$. ∎

*Proof of Corollary 6.* By Theorem 1(a), $c^2\le1/3$. Case (a) of Theorem 5 would need $2c^2=1$, which is impossible. Case (b) is $c=0$, and case (c) is $c^2=\tfrac14$. Let $c=\pm\tfrac12$. Then $r^2=1-3c^2=\tfrac14$, and by Theorem 2 the coordinates of $n_G$ in the frame $(B,D,E)$ are $(-c,r,-c)\cdot2/\sqrt3$, all equal to $\pm1/\sqrt3$. So $G$ is a turn by 120° or 240° about a body diagonal of the cube with the face normals $\pm B,\pm D,\pm E$, and it permutes these face normals. So does $L$. Hence this cube is the one in (c). In the tangent space its face normals are $\pm q_1,\pm q_2,\pm q_0E$. ∎

## 10. Literature and what is new

Sources marked † were not consulted. They are cited for well-known results.

- **The case $\alpha=\beta=\gamma=\tfrac12$.** The book's proposition is checked in Lean as [`strict_reunion_frames`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Geometry/UnitQuaternions/Holonomy/StrictReunion/FrameGeometry.lean#L755) in the library trureturing. The theorem assumes that all three real parts are $\tfrac12$. Two other Lean theorems of this library hold without such an assumption: [`round_orthogonal_arc_transport`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Geometry/UnitQuaternions/Holonomy/StrictReunion/OrthogonalTransport.lean#L102) contains the computation in the proof of Lemma G, and [`loop_transport_actions`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Geometry/UnitQuaternions/Holonomy/StrictReunion/OrthogonalTransport.lean#L78) is Lemma H. Lemma K is [`two_axis_finite_word`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Geometry/TwoAxisFiniteRotation.lean#L332).
- **Quaternions and rotations.** Lemma A is classical. See J. H. Conway and D. A. Smith, *On Quaternions and Octonions*, A K Peters, 2003†. For parallel transport on submanifolds see M. P. do Carmo, *Riemannian Geometry*, Birkhäuser, 1992, Chapter 2†.
- **Finite groups of rotations.** They were classified by F. Klein, *Vorlesungen über das Ikosaeder und die Auflösung der Gleichungen vom fünften Grade*, Teubner, 1884†. Lemma M is a small part of this classification, and one can derive it by going through Klein's list. The proof above does not use the list. The idea of choosing the closest pair of axes is also the usual proof that a crystal has no rotation axis of order 5.
- **Two generators.** C. Radin and L. Sadun, *On 2-generator subgroups of SO(3)*, Trans. Amer. Math. Soc. 351 (1999), 4469–4480, [doi:10.1090/S0002-9947-99-02397-1](https://doi.org/10.1090/S0002-9947-99-02397-1), [arXiv:math/9706203](https://arxiv.org/abs/math/9706203), determine the groups generated by two rotations of finite order whose axes form an angle that is a rational multiple of $\pi$, with generators and relations. They note that two quarter turns about orthogonal axes generate the rotation group of the cube, which is the case $(\tfrac12,0)$ above. The case $(0,\tfrac12)$, a quarter turn and a half turn about axes at 45°, also satisfies their assumptions, but the list of finite groups in their introduction does not mention it. In Theorem 5 one rotation is always a quarter turn. The other one and the angle between the axes are arbitrary, and only finiteness and density are decided.
- **Reaching all rotations about two axes.** How many factors are needed in Lemma K was determined by F. Lowenthal, *Uniform finite generation of the rotation group*, Rocky Mountain J. Math. 1 (1971), 575–586, [doi:10.1216/RMJ-1971-1-4-575](https://doi.org/10.1216/RMJ-1971-1-4-575)†. For a given rotation see M. Hamada, *The minimum number of rotations about two axes for constructing an arbitrarily fixed rotation*, R. Soc. Open Sci. 1 (2014), 140145, [doi:10.1098/rsos.140145](https://doi.org/10.1098/rsos.140145).
- **Dense sets of gates.** A. Sawicki and K. Karnas, *Universality of single-qudit gates*, Ann. Henri Poincaré 18 (2017), 3515–3552, [doi:10.1007/s00023-017-0604-z](https://doi.org/10.1007/s00023-017-0604-z), give an algorithm that decides whether finitely many gates generate a dense group. Theorem 5 is an explicit answer for the two-parameter family that occurs here.

The statements for arbitrary real parts, that is Theorems 1, 2, 3 and 5 with their corollaries, are new relative to the book and the Lean library, as far as we know. The tools are classical, and the search for earlier sources was short. We found no source that treats strict orthogonal reunions, and claim no priority.

All results here are written proofs. Apart from the special cases named above, none of them has been checked in Lean.

## 11. Scope

- Density in Theorem 5(d) gives no speed. The note does not say how many factors $L^{\pm1},G^{\pm1}$ are needed to approximate a given rotation with a given error.
- The note treats one detour with one intermediate stop. For longer routes $L$ depends on the shape of the polygon, and the orthogonality assumptions have to be replaced.
- The results are statements about quaternions and rotations. They contain no claim about a physical device.

## 12. Finite checks

The program [orthogonal-reunion-holonomy.py](orthogonal-reunion-holonomy.py) uses only the Python standard library and reads no files. Its samples come from a fixed generator, so every run is the same. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/orthogonal-reunion-holonomy.py
```

It prints `ok   <claim>` or `FAIL <claim>: got ..., expected ...` for every check and ends with `54 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 7 seconds of processor time. The labels `T`, `C` and `Lemma` refer to the theorems, corollaries and lemmas above.

Most checks use exact rational arithmetic with rational unit quaternions. $L$ is computed from the formula of Lemma G and $G$ from its definition, and both are then compared with Theorem 2. Checks in floating-point numbers are marked with "float" or state their error.

| Statement | Range checked |
| --- | --- |
| Theorem 1(a), (b) | 371 triples of gates that satisfy (i) and (ii), among them 68 with $S=1$ and 32 with $K=0$ and $S > 1$. The points with $G_{bc}(q_1)=q_2$ are found as the kernel of a $4\times4$ matrix, without Lemma D, and the number of solutions is read off the resulting quadratic form. In 114 triples the solutions are rational and are verified one by one. In 39 further triples (i) fails |
| Theorem 1(c), (d), Lemma F(b) | 40 points of the torus for one triple with each sign of $u_b$; 150 examples of (d); 150 reunions built from random frames |
| Remark 1 | the four examples |
| Lemma G | numerical integration of the transport equation on 12 arcs |
| Theorem 2 | the normal form at 192 solutions; (a), (b), (c) for 100 reunions; (d) for 40 pairs of reunions |
| Theorem 3, Corollary 4 | $M$ and its characteristic polynomial for 100 reunions, among them 20 with equal real parts; the eigenvalues, the minimum and the bound 1 for 120 reunions in floating-point numbers; the case $\beta^2=\tfrac12$, $\gamma=0$ of Remark 2 |
| Theorem 5(a), (b), (c), Corollary 6 | the groups are enumerated: orders 4, 8, 12 and 20 in case (a), order 8 in case (b), order 24 with the element orders of the cube group in all three cases of (c), and for $c=\pm\tfrac12$ exactly the 24 signed permutation matrices in the basis $q_1,q_2,q_0E$ |
| Lemma M | the formula for $a\cdot b$ for 200 pairs; the order of the group generated by a quarter turn and a rotation of order at most 10 for 12 positions of the axis, in floating-point numbers up to 250 elements; the values of $(\beta^2,\gamma^2)$ for the 23 rotations of a cube |
| Theorem 5(d) | see below |
| Real parts $\tfrac12$ | all 72 triples of the book with their 144 solutions (up to sign). All solutions belong to the 24 Hurwitz units $\pm1,\pm i,\pm j,\pm k,(\pm1\pm i\pm j\pm k)/2$ |

*Density.* A finite computation cannot show that a group is dense. For 113 rational reunions outside the cases (a) to (c), and for 106 reunions with equal rational real parts, the program finds a product $R$ of at most three factors $L^{\pm1},G$ whose angle has a rational cosine different from $0,\pm\tfrac12,\pm1$ and whose axis is not $E$. Such an angle is not a rational multiple of $\pi$, by the following fact, which is labelled Lemma N in the program. So Lemma J gives $C_n$ for the axis $n$ of $R$, and Lemma K with $C_n$ and $C_{Ln}$ gives density for each of these reunions.

*Lemma N.* If $\theta/\pi$ and $\cos\theta$ are rational, then $\cos\theta\in\lbrace0,\pm\tfrac12,\pm1\rbrace$. Indeed $2\cos\theta=\zeta+\zeta^{-1}$ with a root of unity $\zeta$. It is an algebraic integer, and a rational algebraic integer is an integer. See I. Niven, *Irrational Numbers*, Mathematical Association of America, 1956, Corollary 3.12†. ∎

The program covers only these samples. The theorems are proved above for all real parameters, and no proof uses the computation. For real parts whose traces are irrational, Theorem 5(d) rests on the proof alone. The program only finds more than 400 different rotations in four such cases, which is evidence and not a proof. The literature statements are not checked.
