# Fixed mixtures of single rotors for fifteen settings: the exact optimum

Five orthonormal vectors and the ten normalised sums of two of them are fifteen unit vectors in $\mathbb R^5$. Suppose that every one of the fifteen is replaced by a unit vector in $\mathbb R^4$, and that such replacements may be mixed at random. The dot products of the original table can then only be reproduced with an error. This note determines the least possible error. As a difference of probabilities it is

$$
\delta^\ast=0.00200950946536157367\ldots
$$

This number is algebraic of degree $16$. The best mixture is unique up to a rotation or reflection of each assignment. It draws one of five relabelled copies of a single configuration with probability $\frac15$ each, and all thirty errors are then equal. The proof rests on an exact identity for five linearly dependent vectors and on one small finite certificate in integer arithmetic. The same method gives a lower bound for every other table of targets. For the table that belongs to five points on the real axis of the Riemann $\xi$ function it determines the least error to one unit in the ninth decimal place, $0.001785395<\delta<0.001785396$. A closed form for that second table is not known.

## 1. The question

[Section 39.2](https://github.com/the-omega-institute/trureturing-books/blob/982d5796ec3c73eae6b7b03d9cbbb35c5d4ff9b7/books/quantum-geometry/en/ch39-s25-axiom-omega-five-tier-deduction-cascade.md) of *Geometric Intuition for Quantum Computing* contains the remark "Fifteen comparison settings for compositions of three-dimensional fields". Two unit vectors $x,y$ are compared by a detector that reports agreement with probability

$$
\kappa(x,y)=\frac{1+x\cdot y}2 .
$$

The five basis vectors $e_i$ and the ten vectors $(e_i+e_j)/\sqrt2$ give the probabilities $\frac12$ for two different basis vectors and $\frac12(1+\frac1{\sqrt2})$ for a basis vector and a sum that contains it. The book asks how well a *fixed mixture of single rotors* can imitate this. In each run a rotor, that is a unit quaternion, or a unit vector in $\mathbb R^4$, is assigned to every setting, and the assignment is drawn from a fixed probability law. The agreement probability is the average of $\kappa$ over that law.

The book proves that the largest of the thirty errors is at least $0.0019089$. It also gives a mixture whose largest error is below $0.0020776$. The weaker lower bound $0.00140048$ is the theorem "Error bounds for five unit vectors in four dimensions and fifteen settings", verified by the Lean kernel. For a second table, built from five values of the Riemann $\xi$ function, the book has the lower bound $0.0017063$ and no upper bound. The questions are therefore these.

- What is the least possible error for the first table, and which mixtures attain it?
- How large is it for the second table?

## 2. Definitions

All indices run over $1,\dots,5$. A *pair* is a set $\lbrace i,j\rbrace$ with $i\ne j$, and $\sum_{i<j}$ runs over the ten pairs.

**Assignments.** An *assignment* consists of fifteen unit vectors in $\mathbb R^4$, namely $q_1,\dots,q_5$ and one vector $q_{ij}$ for every pair. Put

$$
s_{ij}=q_i\cdot q_j,\qquad t_{i,ij}=q_i\cdot q_{ij},\qquad t_{j,ij}=q_j\cdot q_{ij},\qquad r_{ij}=|q_i+q_j|=\sqrt{2+2s_{ij}} .
$$

If $q_i\ne-q_j$, the vector $(q_i+q_j)/r_{ij}$ is the *normalised sum* of $q_i$ and $q_j$. The set $X$ of all assignments is compact. $\operatorname{Gram}(q_1,\dots,q_5)$ is the $5\times5$ matrix of the dot products.

**Error.** A *mixture* is a Borel probability measure $\mu$ on $X$, and $\mathbb E$ is the average with respect to $\mu$. A *target table* consists of ten numbers $h_{ij}$ and twenty numbers $\theta_{i,ij},\theta_{j,ij}$. The error of $\mu$ is the largest of the thirty differences of probabilities,

$$
\delta(\mu)=\frac12\max_{i<j}\max\bigl(\lvert\mathbb Es_{ij}-h_{ij}\rvert,\ \lvert\mathbb Et_{i,ij}-\theta_{i,ij}\rvert,\ \lvert\mathbb Et_{j,ij}-\theta_{j,ij}\rvert\bigr).
$$

The *orthogonal table* has $h_{ij}=0$ and all $\theta=c$ with $c=\frac1{\sqrt2}$. It is the table of the vectors $e_i$ and $(e_i+e_j)/\sqrt2$.

**Constants.** For $-\frac13\le\alpha\le0$ let $\beta(\alpha)=\frac12\sqrt{1+3\alpha}$, let $r(s)=\sqrt{2+2s}$, and

$$
\varphi(\alpha)=12\alpha+8\beta(\alpha)+6\thinspace r(\alpha)+4\thinspace r(\beta(\alpha))-10\sqrt2 .
$$

The function $\varphi$ is strictly increasing, $\varphi(-\frac13)=-4+4\sqrt3-6\sqrt2<0$ and $\varphi(0)=4+4\sqrt3-4\sqrt2>0$. So it has exactly one zero $\alpha^\ast$. Put $\beta^\ast=\beta(\alpha^\ast)$ and

$$
\delta^\ast=\frac{3\alpha^\ast+2\beta^\ast}{10},\qquad
\ell=\frac{4\beta^\ast/r(\alpha^\ast)+1/r(\beta^\ast)}{1+4\beta^\ast},\qquad
\lambda^\ast=\frac\ell2,\qquad
H^\ast=\frac{6\thinspace r(\alpha^\ast)+4\thinspace r(\beta^\ast)}{20}-\frac{\lambda^\ast}{10}(6\alpha^\ast+4\beta^\ast).
$$

| Constant | Value |
| --- | --- |
| $\alpha^\ast$ | $-0.20229662098167583963\ldots$ |
| $\beta^\ast$ | $\phantom{-}0.31349247879932162780\ldots$ |
| $\lambda^\ast$ | $\phantom{-}0.35709360329967071393\ldots$ |
| $H^\ast$ | $\phantom{-}0.70165259630412285870\ldots$ |
| $\delta^\ast$ | $\phantom{-}0.00200950946536157367\ldots$ |

**Apex matrices.** $G_k$ is the symmetric $5\times5$ matrix with unit diagonal, with entry $\beta^\ast$ in the positions $\lbrace k,j\rbrace$ and entry $\alpha^\ast$ in all other positions. The index $k$ is the *apex*.

## 3. Results

**Theorem 1 (the orthogonal table).** *The least error of a mixture for the orthogonal table is $\delta^\ast$. It is attained by the uniform mixture of five assignments with Gram matrices $G_1,\dots,G_5$ and normalised sums $q_{ij}$. All thirty errors of this mixture are equal to $\delta^\ast$. Conversely, let $\mu$ be any mixture with error $\delta^\ast$. Then with probability one the Gram matrix of $q_1,\dots,q_5$ is one of $G_1,\dots,G_5$ and every $q_{ij}$ is a normalised sum, and each $G_k$ has probability exactly $\frac15$.*

The Gram matrix of the five vectors determines all fifteen vectors up to a common rotation or reflection, because the $q_{ij}$ are normalised sums. So the law of the $15\times15$ table of dot products is the same for every optimal mixture, and no optimal mixture uses fewer than five assignments.

**Theorem 2 (one assignment).** *Every assignment satisfies*

$$
\frac1{20}\sum_{i<j}(q_i\cdot q_{ij}+q_j\cdot q_{ij})-\frac{\lambda^\ast}{10}\sum_{i<j}q_i\cdot q_j\le H^\ast .
$$

*Equality holds exactly if the Gram matrix of $q_1,\dots,q_5$ is one of $G_1,\dots,G_5$ and all $q_{ij}$ are normalised sums.*

**Theorem 3 (algebraic numbers).** *The numbers $\beta^\ast$ and $\delta^\ast$ are algebraic of degree exactly $16$. The number $10\delta^\ast$ is the only zero in $(0,\frac14)$ of the irreducible polynomial*

$$
\begin{aligned}Q(d)={}&256d^{16}-3072d^{15}-23296d^{14}+285440d^{13}+1240928d^{12}-9850048d^{11}-43515504d^{10}\\
&+114416720d^9+727654225d^8-22755400d^7-4213250500d^6-3545165000d^5+5480753750d^4\\
&+573425000d^3-452312500d^2-10625000d+390625 .\end{aligned}
$$

**Theorem 4 (every target table).** *Let $h\in\mathbb R^{10}$ and $\theta\in\mathbb R^{20}$ be any target table, and let $\delta_{h,\theta}$ be the least error of a mixture for it. Write $s(x)$ and $t(x)$ for the ten numbers $s_{ij}$ and the twenty numbers $t_{i,ij},t_{j,ij}$ of an assignment $x$. Then*

$$
2\delta_{h,\theta}=\max_{\lVert z\rVert_1+\lVert w\rVert_1\le1}\Bigl[z\cdot h+w\cdot\theta-\max_{x\in X}\bigl(z\cdot s(x)+w\cdot t(x)\bigr)\Bigr].
$$

*In particular let $\bar h$ and $\bar\theta$ be the averages of the ten and of the twenty targets, and let $H(\lambda)$ be the largest value of the average of $t(x)$ minus $\lambda$ times the average of $s(x)$. Then $2(1+\lambda)\thinspace\delta_{h,\theta}\ge\bar\theta-\lambda\bar h-H(\lambda)$ for every $\lambda\ge0$.*

**Theorem 5 (five arithmetic nodes).** *For the target table of Section 9, which belongs to the nodes $0,10^3,10^6,10^9,10^{12}$, the least error satisfies*

$$
0.001785395<\delta<0.001785396 .
$$

*An explicit mixture of ten assignments has all thirty errors in this interval.*

**Theorem 6 (limit of the aggregate method).** *There is an assignment with $\sum_{i<j}|q_i+q_j-\sqrt2\thinspace q_{ij}|^2<0.29980$. So a bound that uses only the least value of this sum, as in the book, cannot exceed $0.0019578$, which is smaller than $\delta^\ast$.*

**Kinds of evidence.** Theorem 4 is a written proof. Theorems 1 and 2 are written proofs that use one finite certificate, Certificate 1 in Section 6. Theorem 3 is a written proof with exact computations in $\mathbb Q[x]$ and in polynomials modulo $107$. Theorem 5 uses Certificate 2 in Section 9 and interval enclosures of the ten numbers $h_{ij}$ and of the thirty errors of one explicit mixture. Theorem 6 needs one numerical comparison. The finite parts are carried out in exact integer arithmetic by the program of Section 14. Nothing in this note is formalised in Lean.

## 4. Theorem 2 implies Theorem 1

**The mixture.** Let $\tau_1,\dots,\tau_4\in\mathbb R^3$ be the vertices of a regular tetrahedron on the unit sphere, so $\tau_i\cdot\tau_j=-\frac13$. In $\mathbb R\times\mathbb R^3$ take the vector $(1,0)$ and the four vectors $(\beta^\ast,\sqrt{1-\beta^{\ast2}}\thinspace\tau_i)$. The first one has dot product $\beta^\ast$ with the others. Two of the others have dot product

$$
\beta^{\ast2}-\frac{1-\beta^{\ast2}}3=\frac{4\beta^{\ast2}-1}3=\alpha^\ast .
$$

So every $G_k$ is the Gram matrix of five unit vectors in $\mathbb R^4$. For the normalised sum one has

$$
q_i\cdot\frac{q_i+q_j}{r_{ij}}=\frac{1+s_{ij}}{r_{ij}}=\frac{r_{ij}}2 .
$$

In the uniform mixture a given pair contains the apex for two of the five values of $k$. Hence for every pair

$$
\mathbb Es_{ij}=\frac{3\alpha^\ast+2\beta^\ast}5=2\delta^\ast,\qquad
\mathbb Et_{i,ij}=\mathbb Et_{j,ij}=\frac{3\thinspace r(\alpha^\ast)+2\thinspace r(\beta^\ast)}{10}.
$$

The equation $\varphi(\alpha^\ast)=0$, divided by $20$, says that the second number is $c-2\delta^\ast$. As $\delta^\ast>0$, all thirty errors are equal to $\delta^\ast$.

For any one of these assignments the average of the ten numbers $s$ is $2\delta^\ast$ and the average of the twenty numbers $t$ is $c-2\delta^\ast$. By the definition of $H^\ast$ this gives $H^\ast=c-2\delta^\ast-2\lambda^\ast\delta^\ast$, or

$$
\delta^\ast=\frac{c-H^\ast}{2(1+\lambda^\ast)} .\tag{1}
$$

**The lower bound.** Let $\mu$ be a mixture with error $\delta$. Let $\bar s$ and $\bar t$ be the averages of the ten numbers $s$ and of the twenty numbers $t$ of an assignment. Then $\mathbb E\bar s\le2\delta$ and $\mathbb E\bar t\ge c-2\delta$. Averaging Theorem 2 gives

$$
H^\ast\ge\mathbb E\bar t-\lambda^\ast\mathbb E\bar s\ge c-2\delta-2\lambda^\ast\delta ,\tag{2}
$$

because $\lambda^\ast>0$. With (1) this is $\delta\ge\delta^\ast$.

**Uniqueness.** Let $\delta(\mu)=\delta^\ast$. Then both inequalities in (2) are equalities. The first one says that the nonnegative function $H^\ast-\bar t+\lambda^\ast\bar s$ has average zero. So equality holds in Theorem 2 with probability one, and this gives the form of the assignments. Let $p_k$ be the probability of $G_k$. The second equality gives $\mathbb E\bar s=2\delta^\ast$. Each of the ten averages $\mathbb Es_{ij}$ is at most $2\delta^\ast$ and their mean is $2\delta^\ast$, so all of them are equal. But $\mathbb Es_{ij}=\alpha^\ast+(\beta^\ast-\alpha^\ast)(p_i+p_j)$. So $p_i+p_j$ is the same for all pairs. The pairs $\lbrace i,j\rbrace$ and $\lbrace i,k\rbrace$ give $p_j=p_k$. Hence all $p_k$ are equal to $\frac15$. ∎

## 5. An identity for five dependent vectors

Let positive weights $a_{ij}$ and $b_{ij}$ be given for the ten pairs. For five unit vectors put

$$
F(q)=\sum_{i<j}\bigl(b_{ij}r_{ij}-a_{ij}s_{ij}\bigr).
$$

By the Cauchy–Schwarz inequality

$$
q_i\cdot q_{ij}+q_j\cdot q_{ij}=(q_i+q_j)\cdot q_{ij}\le r_{ij},\tag{3}
$$

and for $r_{ij}>0$ equality holds only for the normalised sum. So $F(q)$ is the largest value of $\sum_{i<j}\bigl(b_{ij}(t_{i,ij}+t_{j,ij})-a_{ij}s_{ij}\bigr)$ over the choices of the $q_{ij}$.

Without a restriction on the dimension each summand could be maximised separately. In $\mathbb R^4$ five vectors are linearly dependent. For $y\in\mathbb R^5$ put

$$
u_{ij}=a_{ij}+y_iy_j,\qquad
D(y)=\sum_{i<j}\Bigl(u_{ij}+\frac{b_{ij}^2}{2u_{ij}}\Bigr)-\frac{|y|^2}2,\qquad
U=\lbrace y:\ u_{ij}>0\text{ for all pairs}\rbrace .
$$

**Lemma 1.** *Let $y\in U$ and let $q_1,\dots,q_5$ be unit vectors with $\sum_iy_iq_i=0$. Then*

$$
F(q)=D(y)-\frac12\sum_{i<j}u_{ij}\Bigl(r_{ij}-\frac{b_{ij}}{u_{ij}}\Bigr)^2 .
$$

*So $F(q)\le D(y)$, with equality exactly if $r_{ij}=b_{ij}/u_{ij}$ for all pairs.*

*Proof.* From $0=|\sum_iy_iq_i|^2=|y|^2+2\sum_{i<j}y_iy_js_{ij}$ we get $F(q)=\sum_{i<j}(b_{ij}r_{ij}-u_{ij}s_{ij})-\frac12|y|^2$. As $s_{ij}=\frac12r_{ij}^2-1$,

$$
b_{ij}r_{ij}-u_{ij}s_{ij}=u_{ij}+b_{ij}r_{ij}-\frac{u_{ij}}2r_{ij}^2=u_{ij}+\frac{b_{ij}^2}{2u_{ij}}-\frac{u_{ij}}2\Bigl(r_{ij}-\frac{b_{ij}}{u_{ij}}\Bigr)^2 .
$$

Summing over the pairs gives the identity. ∎

If $y$ is a solution of $\sum_iy_iq_i=0$, so is every multiple of $y$. Lemma 1 may be used with the multiple that gives the smallest $D$. The following lemma explains why the best bound of this kind can be sharp.

**Lemma 2.** *For $y\in U$ let $G(y)$ be the symmetric matrix with unit diagonal and entries $b_{ij}^2/(2u_{ij}^2)-1$. Then $\nabla D(y)=-G(y)\thinspace y$. If $y\ne0$, $\nabla D(y)=0$ and $G(y)$ is positive semidefinite, then $G(y)$ is the Gram matrix of five unit vectors in $\mathbb R^4$ with $F(q)=D(y)$.*

*Proof.* With $u_{kj}=a_{kj}+y_ky_j$ one finds

$$
\partial_kD(y)=\sum_{j\ne k}\Bigl(1-\frac{b_{kj}^2}{2u_{kj}^2}\Bigr)y_j-y_k ,
$$

which is $-(G(y)y)_k$. If $G(y)y=0$, a positive semidefinite $G(y)$ has rank at most $4$, so it is a Gram matrix of vectors in $\mathbb R^4$. These vectors satisfy $|\sum_iy_iq_i|^2=y\cdot G(y)y=0$ and $r_{ij}^2=2+2s_{ij}=b_{ij}^2/u_{ij}^2$. Lemma 1 gives $F(q)=D(y)$. ∎

The second derivatives of $D$ are, with $p=y_ky_l$,

$$
\partial_k^2D=-1+\sum_{j\ne k}\frac{b_{kj}^2y_j^2}{u_{kj}^3},\qquad
\partial_k\partial_lD=1-\frac{b_{kl}^2(a_{kl}-p)}{2(a_{kl}+p)^3}\quad(k\ne l).\tag{4}
$$

## 6. The orthogonal table: critical point and certificate

From here to the end of Section 7 let $a_{ij}=\ell=2\lambda^\ast$ and $b_{ij}=1$ for all pairs. By (3) the left side of Theorem 2 is at most $\frac1{20}F(q)$. So Theorem 2 follows from

$$
F(q)\le20H^\ast,\ \text{ with equality exactly if }\operatorname{Gram}(q_1,\dots,q_5)\text{ is one of }G_1,\dots,G_5 .\tag{5}
$$

For the Gram matrix $G_k$ one has $F(q)=6(r(\alpha^\ast)-\ell\alpha^\ast)+4(r(\beta^\ast)-\ell\beta^\ast)=20H^\ast$ by definition, and all $r_{ij}$ are positive.

**The critical point.** Put $\sigma^2=\dfrac1{r(\alpha^\ast)}-\ell$. This number is positive, about $0.0775$. Let

$$
y^\ast=\sigma\thinspace(4\beta^\ast,-1,-1,-1,-1),\qquad\sigma=0.27842\ldots
$$

**Lemma 3.** *At $y^\ast$ one has $u_{ij}=1/r_{ij}$ for all pairs, where $r_{ij}$ belongs to the Gram matrix $G_1$. Moreover $G(y^\ast)=G_1$, $\nabla D(y^\ast)=0$ and $D(y^\ast)=20H^\ast$.*

*Proof.* For two indices different from $1$ we have $u_{ij}=\ell+\sigma^2=1/r(\alpha^\ast)$. For a pair $\lbrace1,j\rbrace$ we have $u_{1j}=\ell-4\beta^\ast\sigma^2=\ell(1+4\beta^\ast)-4\beta^\ast/r(\alpha^\ast)$, and this is $1/r(\beta^\ast)$ by the definition of $\ell$. So $1/(2u_{ij}^2)-1=\frac12r_{ij}^2-1=s_{ij}$, that is $G(y^\ast)=G_1$. The first row of $G_1y^\ast$ is $\sigma(4\beta^\ast-4\beta^\ast)=0$. The other rows are $\sigma(4\beta^{\ast2}-1-3\alpha^\ast)=0$. Lemma 2 gives $\nabla D(y^\ast)=0$ and $D(y^\ast)=F(q)=20H^\ast$. ∎

The point $y^\ast$ is not a maximum of $D$. The Hessian has the eigenvalue $2.19\ldots$ in one direction. But only one multiple of $y$ is needed on every ray, and it can be chosen in a suitable hyperplane.

**Directions.** The value $F(q)$ and the set $\lbrace G_1,\dots,G_5\rbrace$ do not change if the five vectors are renumbered. Let $\sum_iy_iq_i=0$ with $y\ne0$. Number the vectors and scale $y$ so that

$$
y\ \text{is a multiple of}\ v=(1,v_2,v_3,v_4,v_5),\qquad 1\ge v_2\ge v_3\ge v_4\ge v_5\ge-1 .\tag{6}
$$

**Certificate 1.** *There is a finite list of boxes $B\subset\lbrace1\rbrace\times[-1,1]^4$ that covers all $v$ of the form (6), such that every box passes one of the following tests.*

- *Test A. For one number $\rho>0$ with $\rho^2\le0.36$, $D(\rho v)<20H^\ast$ for all $v\in B$.*
- *Test B. Let $n=(2,-1,-1,-1,-1)$. For all $v\in B$ one has $n\cdot v>0$. The points*

$$
y(v)=\frac{n\cdot y^\ast}{n\cdot v}\thinspace v\quad(v\in B)
$$

*and $y^\ast$ lie in a box $Y$ on which all $\lvert y_iy_j\rvert\le0.36$, and at every point of $Y$ the Hessian of $D$ is negative definite on the hyperplane $n\cdot e=0$.*

In both tests the points considered lie in $U$, because $\ell>0.71$.

*How test A is checked.* Let $l_k\le v_k\le h_k$ describe $B$. The points $\rho v$ fill a box with midpoint $y$ and half sides $R_k$, with $R_1=0$. By Taylor's formula

$$
D(\rho v)\le D(y)+\sum_{k\ge2}\lvert\partial_kD(y)\rvert R_k+\frac\Lambda2\sum_{k\ge2}R_k^2,\tag{7}
$$

provided that $\Lambda\ge0$ and $e\cdot\nabla^2D\thinspace e\le\Lambda|e|^2$ on the box for all $e$ with $e_1=0$. The number $\Lambda>0$ is chosen so that the right side of (7) is still smaller than $20H^\ast$. The condition on the Hessian is then checked as follows. By (4) the entry $\partial_k\partial_lD$ is an increasing function of $p=y_ky_l$ for $p<2a_{kl}$, since its derivative is $b_{kl}^2(2a_{kl}-p)/(a_{kl}+p)^4$. So the extreme values of $p$ give an interval $[g^-,g^+]$ for it, and

$$
2\thinspace\partial_k\partial_lD\thinspace e_ke_l\le(g^-+g^+)e_ke_l+\frac{g^+-g^-}2(e_k^2+e_l^2).
$$

The term $b^2y_j^2/(a+y_ky_j)^3$ of a diagonal entry is monotone in $y_k$. Its derivative with respect to $y_j$ has the sign of $y_j$ when $y_ky_j<2a$. So its maximum on a rectangle is attained at a corner. This gives a matrix $M$ with constant entries and $e\cdot\nabla^2D\thinspace e\le e\cdot Me$ on the whole box. The program verifies that $\Lambda-M$ is positive definite by Gaussian elimination in integers.

*How test B is checked.* The same matrix $M$ is formed on $Y$ for all five coordinates. Then $e_1=\frac12(e_2+e_3+e_4+e_5)$ is substituted, and the resulting $4\times4$ matrix is shown to be negative definite.

*How the boxes are found.* The program starts with $4^4$ equal boxes, removes those without a point of the form (6), and bisects a box that passes neither test. If a box of side $2^{-24}$ passes neither test, the search reports a failure. This does not happen here. The process ends with $3124$ boxes that pass test A and $153$ boxes that pass test B. All numbers are integers in units of $2^{-48}$, and every rounding is directed to the safe side. Floating-point numbers propose $\rho$, the order of the work and the side to bisect. These choices need no justification.

## 7. Proof of Theorem 2

Let $q_1,\dots,q_5$ be unit vectors in $\mathbb R^4$. They are linearly dependent. Number them so that (6) holds and take a box of Certificate 1 that contains $v$.

If the box passes test A, Lemma 1 with $\rho v$ gives $F(q)\le D(\rho v)<20H^\ast$.

If the box passes test B, the segment from $y^\ast$ to $y(v)$ lies in $Y$ and in the hyperplane $n\cdot y=n\cdot y^\ast$. Along this segment $D$ is strictly concave, and its derivative at $y^\ast$ is zero by Lemma 3. So $D(y(v))\le D(y^\ast)=20H^\ast$, with equality only for $y(v)=y^\ast$. Lemma 1 gives $F(q)\le20H^\ast$. If $F(q)=20H^\ast$, then $y(v)=y^\ast$, and the equality case of Lemma 1 gives $r_{ij}=1/u_{ij}(y^\ast)$ for all pairs. By Lemma 3 these are the values of $G_1$. After undoing the numbering the Gram matrix is one of $G_1,\dots,G_5$. This proves (5), and with (3) Theorem 2. ∎

**The multiplier is forced.** Let $\lambda\ge0$ and let $H(\lambda)$ be as in Theorem 4. The argument (2) gives $\delta(\mu)\ge\frac{c-H(\lambda)}{2(1+\lambda)}$. This bound equals $\delta^\ast$ only if the assignments with Gram matrix $G_k$ maximise $\bar t-\lambda\bar s$. The configurations with six dot products $\alpha$ and four dot products $\beta(\alpha)$ exist for all $\alpha$ in a neighbourhood of $\alpha^\ast$. So $\bar t-\lambda\bar s$ must be stationary at $\alpha^\ast$ along this family, and this means

$$
\lambda=\frac{6/r(\alpha^\ast)+4\beta'/r(\beta^\ast)}{2(6+4\beta')},\qquad\beta'=\frac3{8\beta^\ast}.
$$

Multiplying numerator and denominator by $2\beta^\ast/3$ gives $\lambda^\ast$. So $\lambda^\ast$ is the only multiplier of this kind that proves the sharp bound.

**How close the regular simplex is.** Five vectors with all dot products $-\frac14$ give $\frac1{20}F(q)=\frac14(\sqrt6+\lambda^\ast)$. This is only $6.76\cdot10^{-6}$ below $H^\ast$. Neither the simplex nor sign changes of a simplex, which the book uses, are optimal.

## 8. Proof of Theorem 3

Write $b=\beta^\ast$, so $\alpha^\ast=\frac13(4b^2-1)$. Put $A=\sqrt{\frac13(2b^2+1)}$ and $C=\sqrt{2+2b}$. Then $r(\alpha^\ast)=2A$, and $\varphi(\alpha^\ast)=0$ divided by $2$ becomes

$$
8b^2+4b-2+6A+2C-5\sqrt2=0 .\tag{8}
$$

The product of the eight expressions $8b^2+4b-2\pm6A\pm2C\pm5\sqrt2$ contains $A$, $C$ and $\sqrt2$ only through their squares. So it is a polynomial in $b$. It equals $16P(b)$ with

$$
\begin{aligned}P(b)={}&1048576b^{16}+4194304b^{15}+3670016b^{14}-5242880b^{13}-13402112b^{12}-12845056b^{11}\\
&-1859584b^{10}+11993088b^9+14782720b^8+6114304b^7-3154176b^6-4774144b^5\\
&-2268704b^4-392640b^3+547408b^2+226256b-76751 .\end{aligned}
$$

By (8) $P(\beta^\ast)=0$. Next, $10\delta^\ast=3\alpha^\ast+2\beta^\ast=4b^2+2b-1$, and exact division shows that $P(b)$ divides $Q(4b^2+2b-1)$. So $Q(10\delta^\ast)=0$.

Both polynomials remain of degree $16$ modulo the prime $107$, and they are irreducible there. The test is Rabin's. A polynomial $f$ of degree $16$ over the field with $p$ elements is irreducible exactly if $f$ divides $x^{p^{16}}-x$ and has no common factor with $x^{p^8}-x$. The leading coefficients are powers of $2$ and the greatest common divisor of the coefficients of either polynomial is $1$. So a factorisation over $\mathbb Q$ would give one modulo $107$, and $P$ and $Q$ are irreducible over $\mathbb Q$. Hence $\beta^\ast$ and $10\delta^\ast$ have degree $16$.

After the substitution $d=\frac{x}{4(1+x)}$, which maps $(0,\infty)$ onto $(0,\frac14)$, the numerator of $Q$ has exactly one change of sign in its coefficients. By Descartes' rule $Q$ has exactly one zero in $(0,\frac14)$, and $10\delta^\ast=0.0200\ldots$ lies there. In the same way $\beta^\ast$ is the only zero of $P$ in $(\frac3{10},\frac7{10})$. ∎

## 9. Other targets, and five nodes of the Riemann $\xi$ function

**Proof of Theorem 4.** Let $K$ be the convex hull of the compact set of all points $(s(x),t(x))\in\mathbb R^{30}$. It is compact, and it consists of all averages $\mathbb E(s,t)$ over mixtures. Indeed an average outside $K$ could be separated strictly from $K$ by a linear function, which is impossible. With $T=(h,\theta)$ the least error is given by

$$
2\delta_{h,\theta}=\min_{p\in K}\lVert T-p\rVert_\infty=\min_{p\in K}\max_{\lVert m\rVert_1\le1}m\cdot(T-p)=\max_{\lVert m\rVert_1\le1}\min_{p\in K}m\cdot(T-p).
$$

The exchange of minimum and maximum is the minimax theorem for a bilinear function on two compact convex sets. A linear function has the same maximum on $K$ as on the points $(s(x),t(x))$. With $m=(z,w)$ this is the first formula. For the second, take $z$ with all entries $-\frac\lambda{10(1+\lambda)}$ and $w$ with all entries $\frac1{20(1+\lambda)}$. ∎

If all $h_{ij}$ are equal and all $\theta$ are equal, renumbering the five vectors does not change the bracket in Theorem 4. The bracket is a concave function of $(z,w)$, so an optimal pair may be averaged over all renumberings. For such tables it is therefore enough to consider $z$ and $w$ with constant entries.

**A working form of the lower bound.** Let $a_{ij},b_{ij}>0$, and let both comparison targets of a pair be the same number $\theta_{ij}$. Put $N=\sum a_{ij}+2\sum b_{ij}$. Choosing the entries $-a_{ij}/N$ and $b_{ij}/N$ in Theorem 4 and using (3) gives

$$
2N\thinspace\delta_{h,\theta}\ge\sum_{i<j}(2b_{ij}\theta_{ij}-a_{ij}h_{ij})-\max_qF(q).\tag{9}
$$

**The table of the arithmetic nodes.** Let $\xi(s)=\frac12s(s-1)\pi^{-s/2}\Gamma(\frac s2)\zeta(s)$. For $x>0$ put $L(x)=\frac1{2x}\frac{\xi'}{\xi}(\frac12+x)$, and let $L(0)=\frac{\xi''(1/2)}{2\xi(1/2)}$ be its limit. For $x\ne y$ let

$$
h(x,y)=\frac{xL(x)+yL(y)}{(x+y)\sqrt{L(x)L(y)}} .
$$

The book reads this number as the dot product of two unit vectors that belong to the points $\frac12+x$ and $\frac12+y$. With $x_1,\dots,x_5=0,10^3,10^6,10^9,10^{12}$ the target table is $h_{ij}=h(x_i,x_j)$ and $\theta_{ij}=\sqrt{(1+h_{ij})/2}$ for both comparisons of the pair $\lbrace i,j\rbrace$. These are the dot products of the five unit vectors and their normalised sums. The bounds below use only these ten numbers. No statement about the zeros of $\zeta$ enters.

| Pair | $h_{ij}$ | Pair | $h_{ij}$ |
| --- | --- | --- | --- |
| $12$ | $0.234296447772\ldots$ | $24$ | $0.002447667626\ldots$ |
| $13$ | $0.011384203644\ldots$ | $25$ | $0.000085327090\ldots$ |
| $14$ | $0.000452043311\ldots$ | $34$ | $0.064826994259\ldots$ |
| $15$ | $0.000016705874\ldots$ | $35$ | $0.002148907966\ldots$ |
| $23$ | $0.069100624177\ldots$ | $45$ | $0.063951350327\ldots$ |

*Enclosures.* From the definition

$$
\frac{\xi'}\xi(s)=\frac1s+\frac1{s-1}-\frac{\log\pi}2+\frac12\psi\Bigl(\frac s2\Bigr)+\frac{\zeta'}\zeta(s),\qquad
2L(0)=\Bigl(\frac{\zeta'}{\zeta}\Bigr)'\Bigl(\frac12\Bigr)+\frac14\psi'\Bigl(\frac14\Bigr)-8 .
$$

The second formula uses $\xi'(\frac12)=0$. The values $\zeta(\frac12)$, $\zeta'(\frac12)$, $\zeta''(\frac12)$ come from the Euler–Maclaurin formula with $n=40$ and $K=12$ correction terms. For $|s|\le1$ and $\operatorname{Re}s\ge0$ its remainder is at most $\lvert B_{2K}\rvert n^{1-2K}/(2K-1)$, since $\lvert s(s+1)\cdots(s+2K-1)\rvert\le(2K)!$. The remainder is an analytic function of $s$ for $\operatorname{Re}s>1-2K$, so Cauchy's estimate on the circle $|s-\frac12|=\frac12$ bounds the remainders of the derivatives. The functions $\psi$ and $\psi'$ come from their asymptotic series. For positive arguments the error is smaller than the first omitted term, because $\frac t{e^t-1}$ lies between consecutive partial sums of its power series in the Bernoulli numbers for every $t>0$ and

$$
\psi(z)=\log z+\int_0^\infty\Bigl(\frac1t-\frac1{1-e^{-t}}\Bigr)e^{-zt}\thinspace dt .
$$

For $s>1000$ one has $\lvert\frac{\zeta'}\zeta(s)\rvert\le\sum_{n\ge2}n^{1-s}<2^{3-s}$.

**Certificate 2 (lower bound).** The weights are $a_{ij}=10^{-12}a'_{ij}$ and $b_{ij}=10^{-12}b'_{ij}$ with

| Pair | $a'_{ij}$ | $b'_{ij}$ |
| --- | --- | --- |
| $12$ | $24466789190$ | $34530106804$ |
| $13$ | $26871973235$ | $37712729725$ |
| $14$ | $26872084859$ | $37707801794$ |
| $15$ | $26707162026$ | $37473814585$ |
| $23$ | $26483290036$ | $37159486377$ |
| $24$ | $27048310422$ | $37958166435$ |
| $25$ | $26876903939$ | $37715011056$ |
| $34$ | $25765279279$ | $36285102717$ |
| $35$ | $25937862689$ | $36529864357$ |
| $45$ | $25373786792$ | $35726194917$ |

Here $N=1+10^{-12}$. The claim is

$$
\max_qF(q)<\sum_{i<j}(2b_{ij}\theta_{ij}-a_{ij}h_{ij})-2N\cdot0.001785395=0.517562107\ldots,\tag{10}
$$

and with (9) it gives $\delta>0.001785395$. The proof of (10) is test A alone. The weights are not symmetric, so the numbering is kept. For each $p=1,\dots,5$ the vectors $v$ with $v_p=1$ and all other coordinates in $[-1,1]$ are covered by boxes. All weights are multiplied by $19$, which multiplies $F$ by $19$, and $\rho^2\le0.24$ keeps all $u_{ij}$ positive. The five searches end with $127014$, $111258$, $47819$, $50042$ and $50765$ boxes.

**The mixture (upper bound).** Each row of the next table describes one assignment. The five integers, multiplied by $10^{-4}$, are an approximate solution of $\nabla D(y)=0$ for the weights $19a_{ij},19b_{ij}$. Newton's method makes it precise. The Gram matrix is then the matrix $G(y)$ of Lemma 2, and the $q_{ij}$ are the normalised sums.

| Weight $\cdot10^{10}$ | $10^4y_1$ | $10^4y_2$ | $10^4y_3$ | $10^4y_4$ | $10^4y_5$ |
| --- | --- | --- | --- | --- | --- |
| $595211772$ | $-2164$ | $-2154$ | $-2359$ | $-2423$ | $2998$ |
| $1720763944$ | $-2651$ | $3031$ | $-2135$ | $-2086$ | $-2110$ |
| $1261949303$ | $2583$ | $-2487$ | $-2260$ | $2490$ | $-2294$ |
| $655227369$ | $-2151$ | $-2141$ | $-2377$ | $2999$ | $-2428$ |
| $1341501614$ | $-2488$ | $2584$ | $-2271$ | $2488$ | $-2280$ |
| $1244492120$ | $3030$ | $-2654$ | $-2109$ | $-2099$ | $-2123$ |
| $617316149$ | $2580$ | $-2500$ | $-2256$ | $-2280$ | $2498$ |
| $717294078$ | $-2500$ | $2581$ | $-2266$ | $-2267$ | $2496$ |
| $1400667102$ | $-2164$ | $-2194$ | $2992$ | $-2387$ | $-2375$ |
| $445576549$ | $2588$ | $-2520$ | $2487$ | $-2253$ | $-2261$ |

The program turns the approximate vectors into exact rational vectors, normalises them in interval arithmetic and encloses the thirty errors. All of them lie between $0.001785395$ and $0.001785396$. This proves Theorem 5. ∎

Five of the ten configurations have one setting as an apex, each of the five settings once. In the other five the settings split into a group of two and a group of three, with negative dot products inside the groups and positive ones between them. So this mixture, which is within $10^{-9}$ of the optimum, is of another kind than the one of Theorem 1.

**The bound with one parameter.** For comparison, Theorem 4 with $\lambda=\lambda^\ast$ and $H(\lambda^\ast)=H^\ast$ gives $\delta>0.0017488$ for this table, already more than the $0.0017063$ of the book. With $\lambda=\frac{71}{200}$ test A alone proves $H(\frac{71}{200})<0.701683$, and this gives $\delta>0.0017750$. The rest of the way to Theorem 5 needs weights that differ from pair to pair.

## 10. Proof of Theorem 6

The book derives its lower bound from the aggregate $\sum_{i<j}|q_i+q_j-\sqrt2\thinspace q_{ij}|^2$. If its least value over all assignments is $m$, this gives $\delta\ge m/[20(2+4\sqrt2)]$ for the orthogonal table. Take three unit vectors with mutual dot products $-0.185$, two with dot product $-0.217$, and dot products

$$
e=\sqrt{\frac{(1-0.370)(1-0.217)}6}=0.2867\ldots
$$

between the two groups. This symmetric matrix is positive semidefinite of rank $4$. On vectors that are constant on each group it acts, in an orthonormal basis, as

$$
\begin{pmatrix}1-0.370&\sqrt6\thinspace e\\\sqrt6\thinspace e&1-0.217\end{pmatrix},
$$

which has determinant $0$ and positive trace. On the orthogonal complement it acts as $1.185$ or $1.217$. So the five vectors exist in $\mathbb R^4$. With normalised sums the aggregate is

$$
3\bigl(r(-0.185)-\sqrt2\bigr)^2+\bigl(r(-0.217)-\sqrt2\bigr)^2+6\bigl(r(e)-\sqrt2\bigr)^2=0.29979\ldots<0.29980 .
$$

Hence $m/[20(2+4\sqrt2)]<0.0019578<\delta^\ast$. ∎

## 11. Consequences for the text of the book

- The interval between $0.0019089$ and $0.0020776$ for the best accuracy of a fixed mixture can be replaced by the exact value $\delta^\ast=0.0020095\ldots$ with the unique extremal mixture of Theorem 1.
- For the table of the arithmetic nodes the lower bound $0.0017063$ can be replaced by the two-sided bound of Theorem 5.
- The aggregate used in the book cannot give the exact value, by Theorem 6. Its bound $\frac{877}{3000}$ for the aggregate is already close to the largest possible one, which is below $0.29980$.

## 12. What remains open

1. *The arithmetic table.* Theorem 5 determines its least error to $10^{-9}$. In floating-point arithmetic the optimal weights and the mixture agree on the value $0.00178539557599$, and all thirty errors are equal there. No exact description is proved, and it is not proved that the optimal mixture is unique.
2. *A proof without a computer.* Certificate 1 covers a region of dimension $4$ by $3277$ boxes. In a numerical search from $600$ starting points the function $\frac1{20}F$ had two further local maxima, both close to $H^\ast$: the regular simplex, lower by $6.8\cdot10^{-6}$, and a configuration of a group of two and a group of three vectors, lower by $1.5\cdot10^{-4}$. A proof by hand would have to separate them. The search is not part of the program.
3. *Other dimensions.* The same question can be asked for $d+1$ orthonormal vectors, their normalised pair sums, and assignments in $\mathbb R^d$. The construction of Section 4 with one apex and a regular simplex below it exists for every $d$. Whether it is optimal for $d\ne4$ is not examined here.

## 13. Literature and what is new

**Why four dimensions fail at fifteen settings.** An extreme point of rank $r$ of the set of real $n\times n$ correlation matrices satisfies $r(r+1)\le2n$. This is due to R. Grone, S. Pierce and W. Watkins, *Extremal correlation matrices*, Linear Algebra Appl. 134 (1990), 63–70, [doi:10.1016/0024-3795(90)90006-X](https://doi.org/10.1016/0024-3795%2890%2990006-X). So fourteen settings can always be reproduced exactly by a mixture in $\mathbb R^4$. M. E.-Nagy, M. Laurent and A. Varvitsiotis, *Forbidden minor characterizations for low-rank optimal solutions to semidefinite programs over the elliptope*, J. Combin. Theory Ser. B 108 (2014), 40–80, [doi:10.1016/j.jctb.2014.02.011](https://doi.org/10.1016/j.jctb.2014.02.011), [arXiv:1205.2040](https://arxiv.org/abs/1205.2040), use exactly the vectors $e_i$ and $(e_i+e_j)/\sqrt2$ in $\mathbb R^r$ in their Theorem 4.2 and its proof (numbering of the arXiv version). For $r=5$ this says that the thirty comparisons of the orthogonal table cannot be reproduced by a mixture in $\mathbb R^4$, and that this changes when any one comparison is omitted. So the least error is positive for a known reason. The size of the error is not the subject of that paper.

**Optimisation over vectors of bounded dimension.** Deciding membership in the convex hull of partial correlation matrices of rank at most $k$ is NP-hard for every fixed $k\ge2$, by the same authors, *Complexity of the positive semidefinite matrix completion problem with a rank constraint*, in: Discrete Geometry and Optimization, Fields Inst. Commun. 69 (2013), 105–120, [doi:10.1007/978-3-319-00200-2_7](https://doi.org/10.1007/978-3-319-00200-2_7), [arXiv:1203.6602](https://arxiv.org/abs/1203.6602). J. Briët, F. M. de Oliveira Filho and F. Vallentin, *Grothendieck inequalities for semidefinite programs with rank constraint*, Theory Comput. 10 (2014), 77–105, [doi:10.4086/toc.2014.v010a004](https://doi.org/10.4086/toc.2014.v010a004), bound the ratio between the maxima of a bilinear form over vectors of two different dimensions. Their bounds are uniform over all forms and do not give the maximum of one particular function such as $F$.

**Energy of points on spheres.** The function $F$ in Section 6 is a sum over pairs of points. H. Cohn and A. Kumar, *Universally optimal distribution of points on spheres*, J. Amer. Math. Soc. 20 (2007), 99–148, [doi:10.1090/S0894-0347-06-00546-7](https://doi.org/10.1090/S0894-0347-06-00546-7), prove that the regular simplex minimises every energy whose potential is a completely monotone function of the squared distance. In terms of the squared distance $x$ the potential here is $-\sqrt{4-x}-\frac\ell2x$. At the simplex, $x=\frac52$, its derivative is $\frac1{\sqrt6}-\frac\ell2>0$. So it is not completely monotone, and the simplex is indeed not optimal.

**Tools.** The minimax theorem is due to J. von Neumann. A convenient general form is in M. Sion, *On general minimax theorems*, Pacific J. Math. 8 (1958), 171–176, [doi:10.2140/pjm.1958.8.171](https://doi.org/10.2140/pjm.1958.8.171). The irreducibility test is from M. O. Rabin, *Probabilistic algorithms in finite fields*, SIAM J. Comput. 9 (1980), 273–280, [doi:10.1137/0209024](https://doi.org/10.1137/0209024). The Euler–Maclaurin formula for $\zeta$ and its derivatives with error bounds is treated in F. Johansson, *Rigorous high-precision computation of the Hurwitz zeta function and its derivatives*, Numer. Algorithms 69 (2015), 253–270, [doi:10.1007/s11075-014-9893-1](https://doi.org/10.1007/s11075-014-9893-1). The series for $\psi$ and its error bound are in the [NIST Digital Library of Mathematical Functions, §5.11](https://dlmf.nist.gov/5.11).

**The book.** The constant $0.00140048$ is proved in Lean as [`fixed_mixture_probability_gap`](https://github.com/the-omega-institute/trureturing/blob/af912644e6e8a4fab744c88699ad78ad3b30a2e9/D5/S3/Quantum/Rotors/FifteenSettingGap.lean#L141), with the statement on one assignment in [`fifteen_setting_gap`](https://github.com/the-omega-institute/trureturing/blob/af912644e6e8a4fab744c88699ad78ad3b30a2e9/D5/S3/Quantum/Rotors/FifteenSettingGap.lean#L100). The bounds $0.0019089$, $0.0020776$ and $0.0017063$, the exact reproduction of tables with fourteen settings, and the fact that none of the thirty comparisons can be omitted are in the remark cited in Section 1. The bound $0.0019089$ already uses a vector $y$ with $\sum_iy_iq_i=0$ and completes squares, with one multiplier for all vectors.

**New here**, as far as a short search shows, are the exact value $\delta^\ast$ with the uniqueness of the optimal mixture, the sharp inequality of Theorem 2, the identity of Lemma 1 with a multiplier that depends on the vector, the degree $16$, and the two-sided bound of Theorem 5. No claim of priority is made. The minimax formula of Theorem 4 is standard duality.

## 14. Finite checks

The program [single-rotor-mixtures-fifteen-settings.py](single-rotor-mixtures-fifteen-settings.py) uses only the Python standard library, reads no files and uses no random numbers. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch39-structure-theorems/single-rotor-mixtures-fifteen-settings.py
```

It prints one line per check and ends with `39 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs less than one minute of processor time.

| Section | What is checked | Used for |
| --- | --- | --- |
| A | sign change of $\varphi$, the digits of the five constants, formula (1), the stationarity condition for $\lambda^\ast$, the distance to the simplex | constants, Sections 4 and 7 |
| B | the five Gram matrices, the thirty errors of the uniform mixture, Lemma 3 | independent test of Sections 4 and 6 |
| C | Certificate 1 | Theorem 2 |
| C | a search with the target $20H^\ast-1.4\cdot10^{-4}$, which is below the value of the simplex and must not succeed | control of the search |
| C | Lemma 1 at $14$ explicit configurations | control of the formulas |
| D | the product of eight factors, the division of $Q(4b^2+2b-1)$ by $P$, irreducibility modulo $107$, the number of zeros | Theorem 3 |
| E | the aggregate of the configuration in Section 10 | Theorem 6 |
| F | enclosures of the ten numbers $h_{ij}$, comparison with the digits printed in the book, the thirty errors of the mixture of ten assignments | upper bound of Theorem 5 |
| G | $H(\frac{71}{200})<0.701683$ and Certificate 2 | lower bounds in Section 9 |

**What the proofs rely on.** Theorems 1 and 2 need the signs and digits of section A and Certificate 1. Theorem 3 needs section D, Theorem 6 section E, and Theorem 5 sections F and G. In these parts real numbers are enclosed between integer multiples of $2^{-192}$, and the searches use integers in units of $2^{-48}$ with directed rounding. So correctness depends on the integer arithmetic of the interpreter and on the program text, but not on the rounding of the processor.

**What the checks do not cover.** The identities of section B are confirmed to about $40$ digits; their proofs are in Sections 4 and 6. The search with the lowered target ends at a box of side $2^{-24}$ next to the direction $(1,1,1,1,1)$ of the regular simplex, which passes neither test. This shows that the program can reject a wrong bound. That the lowered statement is false follows from the value of the simplex. The uniqueness statement of Theorem 1 and the equality case of Theorem 2 are not tested numerically. They rest on the written arguments of Sections 4 and 7 together with Certificate 1. The numerical value in item 1 of Section 12 is not certified.
