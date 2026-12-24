# Eleven lines that reproduce the sixth moments of the sphere

A finite set of lines through the origin of $\mathbb R^3$ with positive weights is called a design here if it has the same sixth moments as the uniform distribution on the sphere. Eleven lines are the least possible number, and Reznick's sextic identity gives eleven such lines. This note determines the coordinate frames in which Reznick's lines have rational direction vectors, and the standard frame is not among them. It describes a closed curve of eleven-line designs through Reznick's design by one explicit equation of degree four. It shows that near Reznick's design, and near a second known design with a fivefold axis, the eleven-line designs form a smooth two-parameter family modulo rotations. It lists all eleven-line designs with coordinate sign symmetry: there are exactly two of them up to congruence. The question that motivates all this remains open: the least number of lines with rational direction vectors is 11, 12 or 13, and this note does not decide which.

## 1. The question

[Section 38.18](https://github.com/the-omega-institute/trureturing-books/blob/982d5796ec3c73eae6b7b03d9cbbb35c5d4ff9b7/books/quantum-geometry/en/ch38-s18-taiji-clifford-hopf-and-sixty-four-hexagram-fractran-gates.md#sec-ch38-18-native-joint-sixth-moments) of *Geometric Intuition for Quantum Computing* asks how many directions match the joint moments $\mathbb E[(x\cdot n)^2(x\cdot m)^2(x\cdot p)^2]$ of a uniformly distributed unit vector $x$, where $n,m,p$ are three unit vectors. The question is posed for all homogeneous moments of degree 6. For a weighted set of lines $\mathbb Rx_i$ with unit vectors $x_i$ and weights $w_i>0$ this means

$$
\sum_iw_if(x_i)=\mathbb Ef\qquad\text{for every homogeneous polynomial }f\text{ of degree }6\text{ on }\mathbb R^3,
$$

where $\mathbb E$ is the mean over the uniform probability measure on the unit sphere $S^2$.

The book proves that at least eleven lines are needed and gives an example with eleven lines, a pole and two rings of five. It also gives a set of thirteen lines with rational direction vectors: the 3 coordinate axes, the 6 face diagonals and the 4 body diagonals of a cube, with weights $\frac2{21},\frac8{105},\frac9{140}$ per line. [Appendix G.11](https://github.com/the-omega-institute/trureturing-books/blob/982d5796ec3c73eae6b7b03d9cbbb35c5d4ff9b7/books/quantum-geometry/en/appendix-g.md#sec-appendix-g-rational-six-designs) proves that thirteen lines are necessary if the lines are rational and the set of lines is invariant under the sign changes of the three coordinates. It shows by Reznick's identity that rationality cannot be dropped. Without the symmetry the book leaves open whether 11, 12 or 13 is the least number of rational lines.

Let $m_{\mathbb Q}$ be this least number, so $11\le m_{\mathbb Q}\le13$. The value 11 would require an eleven-line design whose lines all become rational after a suitable rotation. This leads to three questions about real eleven-line designs. What do they look like near the known ones? Which of them have the sign symmetry of G.11? In which frames can they be rational?

## 2. Definitions and results

**Designs.** A *design* is a finite set of distinct lines $\mathbb Rx_i\subset\mathbb R^3$, $|x_i|=1$, with weights $w_i>0$ that satisfies the condition above. Its size is the number $N$ of lines. Two designs are *congruent* if a rotation carries the lines of one to the lines of the other and preserves the weights. The map $-I$ fixes every line, so orthogonal maps give nothing more than rotations.

**Three designs.**

- $R$ is *Reznick's design*. It consists of $e_1$ and $e_2$ with weight $\frac1{10}$ each, $e_3$ with weight $\frac2{27}$, and the eight lines $(\sqrt3,0,\pm2)$, $(0,\sqrt3,\pm2)$, $(\sqrt3,\pm\sqrt3,\pm1)$ with weight $\frac{49}{540}$ each.
- $X$ arises from $R$ when the four lines $e_2$, $e_3$, $(0,\sqrt3,\pm2)$ are replaced by the four lines $(0,\sqrt s,\pm\sqrt{1-s})$ with $s=\frac{15\mp3\sqrt{11}}{28}$ and the weights $\frac4{45}\pm\frac{4\sqrt{11}}{1485}$ per line. The upper signs belong together, and so do the lower ones.
- $Q$ is the *fivefold design* of section 38.18. It has the pole $e_3$ with weight $\frac5{54}$ and two rings of five lines, whose unit vectors have the squared heights $\frac{35\mp3\sqrt{105}}{140}$. The total weights of the rings are $\frac{49}{108}\mp\frac{\sqrt{105}}{324}$, and the rings are offset by $36^\circ$.

**Rational frames.** Let $\psi$ be a positive definite quadratic form on $\mathbb Q^3$. A set of lines is *$\psi$-rational* if there are a linear map $\Phi\colon\mathbb R^3\to\mathbb R^3$ with $|\Phi u|^2=\psi(u)$ and vectors $v_i\in\mathbb Q^3$ such that the lines are $\mathbb R\thinspace \Phi(v_i)$. For $\psi=x^2+y^2+z^2$ this means that some rotation makes every line rational. We then say that the lines are *rational in the standard frame*, and $m_{\mathbb Q}$ refers to this case. Two forms are *similar* if $\psi'(Au)=c\thinspace \psi(u)$ for some $A\in GL_3(\mathbb Q)$ and $c\in\mathbb Q_{>0}$. A set that is $\psi$-rational is $\psi'$-rational for every similar $\psi'$: take $\Phi'=\sqrt c\thinspace \Phi A^{-1}$ and $v_i'=Av_i$.

**The graph of a set of lines** joins two lines when they are not orthogonal.

**Theorem 1 (frames).** Let a finite set of lines span $\mathbb R^3$ and have a connected graph. By Lemma 3.4 the lines of every design have both properties.

- **(a)** All forms $\psi$ for which it is $\psi$-rational are similar to each other.
- **(b)** If there is such a form, every rotation that maps the set of lines to itself has order $1$, $2$, $3$, $4$ or $6$.
- **(c)** $R$ is $\psi$-rational exactly for the forms $\psi$ similar to $x^2+y^2+3z^2$. No rotation makes all lines of $R$ rational, and not even the three lines $(\sqrt3,\sqrt3,1)$, $(\sqrt3,\sqrt3,-1)$, $(\sqrt3,-\sqrt3,1)$ can be made rational together.
- **(d)** $Q$ is $\psi$-rational for no form $\psi$.

**Theorem 2 (exchange of coplanar lines).** Let $D$ be a design with $N$ lines and let $P$ be a plane through $0$ that contains $k\ge4$ of them.

- **(a)** For every line $\ell\subset P$ there is exactly one positive measure on exactly four lines of $P$, one of them $\ell$, that has the same sextic moments as the part of $D$ in $P$. Putting it in place of this part gives a design $D_\ell$ with $N-k+4$ lines.
- **(b)** At most $N-7$ lines of a design with $N$ lines lie in one plane. For every $N\ge11$ this number is attained.
- **(c)** Let $N=11$ and $k=4$. Then $\ell\mapsto D_\ell$ is a continuous map from the circle of lines in $P$ to eleven-line designs that keep the seven lines of $D$ outside $P$. It takes every value exactly four times, namely at the four lines of $D_\ell$ in $P$, and $D_\ell=D$ exactly when $\ell\in D$. All forms $\psi$ for which some $D_\ell$ is $\psi$-rational are similar to each other.

**Theorem 3 (the circle through $R$ and $X$).** Put $c=\frac27$. For a complex number $u$ with $|u|=1$ let $D_u$ consist of the seven lines of $R$ outside the plane $x_1=0$, with their weights in $R$, and of the lines $(0,\cos\theta,\sin\theta)$ for which $z=e^{2i\theta}$ is a root of

$$
z^4+cuz^3-cz-u=0, \tag{1}
$$

each with the weight $\dfrac4{47-7\cos6\theta}$.

- **(a)** Equation (1) has four distinct roots, all of modulus 1. The designs $D_\ell$ of Theorem 2(c) for $R$ and the plane $x_1=0$ are exactly the $D_u$. In particular $D_1=R$ and $D_{-1}=X$.
- **(b)** $D_u$ and $D_{u'}$ are congruent if and only if $\operatorname{Re}u^3=\operatorname{Re}u'^3$. So the congruence classes on the circle correspond one to one to $u=e^{i\varphi}$ with $0\le\varphi\le\frac\pi3$, an arc from $R$ to $X$.
- **(c)** If $D_u$ is $\psi$-rational, then $\psi$ is similar to $x^2+y^2+3z^2$. So no $D_u$ is rational in the standard frame. Only finitely many $D_u$ are rational in any frame.

The same holds for the plane $x_2=0$, because exchanging $x_1$ and $x_2$ preserves $R$. These two planes are the only ones that contain four lines of $R$.

**Theorem 4 (local dimension).** Consider eleven-line designs with numbered lines.

- **(a)** Near $R$ and near $Q$ they form a smooth manifold of dimension 5, and modulo rotations a smooth surface.
- **(b)** The directions of the two exchange circles through $R$ span the tangent plane of this surface at $R$.
- **(c)** For the designs in a neighbourhood of $R$ the following holds. A design has four coplanar lines if and only if it lies, up to rotation, on one of the two circles. It has a nontrivial rotational symmetry if and only if it lies on one of the two circles or on one of two further smooth curves through $R$. All other designs near $R$ have neither.

**Theorem 5 (coordinate sign symmetry).** Up to a permutation of the coordinates there are exactly three designs with eleven lines whose set of lines is invariant under the three maps $x_i\mapsto-x_i$. They are $R$, $X$ and the design $R'$ that arises from $R$ by a rotation through $45^\circ$ about $e_3$. So there are exactly two congruence classes, that of $R$ and that of $X$. None of the three is rational in the standard frame, and $X$ is $\psi$-rational for no $\psi$.

The lines of $R'$ are $e_3$ with weight $\frac2{27}$, $(1,\pm1,0)$ with weight $\frac1{10}$, and $(\sqrt3,\pm\sqrt3,\pm2\sqrt2)$, $(0,\sqrt6,\pm1)$, $(\sqrt6,0,\pm1)$ with weight $\frac{49}{540}$.

**Corollary 6 (what a rational eleven-line design would have to look like).** Suppose that an eleven-line design is rational in the standard frame. Then it is invariant under the sign changes of no orthonormal coordinate system. Its rotational symmetries have orders 1, 2, 3, 4 and 6 only. It has at most four coplanar lines, and it is congruent to no $D_u$ and not to $Q$.

Section 9 adds a finite search and says what is missing.

## 3. Preliminaries

**Moments.** For a standard Gaussian vector $g$ in $\mathbb R^3$ the length and the direction are independent and $\mathbb E|g|^6=105$. This gives $\mathbb Ex_1^6=\frac{15}{105}=\frac17$, $\mathbb Ex_1^4x_2^2=\frac3{105}=\frac1{35}$ and $\mathbb Ex_1^2x_2^2x_3^2=\frac1{105}$. In the same way $\mathbb Ex_1^2=\frac13$ and $\mathbb Ex_1^2x_2^2=\frac1{15}$. The mean of a monomial with an odd exponent is $0$.

**Another form of the condition.** The polynomials $x\mapsto(x\cdot y)^6$, $y\in\mathbb R^3$, span the forms of degree 6, since the coefficient of each monomial $y^\alpha$ in $(x\cdot y)^6$ is a nonzero multiple of $x^\alpha$. Also $\mathbb E(x\cdot y)^6=|y|^6\thinspace \mathbb Ex_1^6$. So a weighted set of lines is a design if and only if

$$
\sum_iw_i(x_i\cdot y)^6=\tfrac17|y|^6\qquad\text{for all }y\in\mathbb R^3. \tag{2}
$$

With $f=|x|^6$ we get $\sum_iw_i=1$. Condition (2) is a system of 28 linear equations for the weights.

**The space of cubic forms.** Let $H$ be the space of cubic forms on $\mathbb R^3$, of dimension 10, with the inner product $\langle f,g\rangle=\mathbb E(fg)$. A cubic form that vanishes on $S^2$ is zero. On $S^2$ each cubic form is the sum of a spherical harmonic of degree 3 and one of degree 1, so by the addition theorem the reproducing kernel of $H$ is

$$
K(x\cdot y),\qquad K(z)=3P_1(z)+7P_3(z)=\tfrac52z(7z^2-3),\qquad K(1)=10 .
$$

This means $\mathbb E_x\bigl[K(x\cdot y)f(x)\bigr]=f(y)$ for $f\in H$ and $y\in S^2$.

Let $Y_1,\dots,Y_{10}$ be an orthonormal basis of $H$. For lines with weights put $B=(\sqrt{w_i}\thinspace Y_k(x_i))$, a matrix with 10 rows and $N$ columns, and $G=B^{\mathsf T}B$. Then $G_{ij}=\sqrt{w_iw_j}\thinspace K(x_i\cdot x_j)$.

**Lemma 3.1.** The weighted lines form a design if and only if $BB^{\mathsf T}=I_{10}$.

*Proof.* $BB^{\mathsf T}=I$ says that $\sum_iw_if(x_i)g(x_i)=\mathbb E(fg)$ for all $f,g\in H$. The products $fg$ have degree 6, so a design has this property. Conversely every monomial of degree 6 is a product of two cubic monomials, so the property gives the design condition for every monomial. ∎

**Lemma 3.2.** Every design has at least 11 lines.

*Proof.* $BB^{\mathsf T}=I_{10}$ requires $N\ge10$. For $N=10$ the matrix $B$ is orthogonal, so $\sqrt{w_iw_j}K(x_i\cdot x_j)=\delta_{ij}$. Hence $w_i=\frac1{10}$, and $(x_i\cdot x_j)^2\in\lbrace0,\frac37\rbrace$ for $i\ne j$. The design condition for $f(x)=(x\cdot x_i)^2|x|^4$ says $\sum_jw_j(x_i\cdot x_j)^2=\frac13$. If $m$ of the other lines are not orthogonal to $x_i$, this is $\frac1{10}(1+\frac37m)=\frac13$, so $m=\frac{49}9$, a contradiction. ∎

**Lemma 3.3.** Unit vectors $x_1,\dots,x_{11}$ on distinct lines carry a design if and only if there are real numbers $\beta_i$ with

$$
K(x_i\cdot x_j)=-\beta_i\beta_j\qquad(i\ne j).
$$

The weights are then unique, $w_i=1/(10+\beta_i^2)$. So a rotation that carries the lines of one eleven-line design to those of another preserves the weights.

*Proof.* If the lines carry a design, then $BB^{\mathsf T}=I_{10}$ and $G$ is an orthogonal projection of rank 10 in $\mathbb R^{11}$. So $G=I-vv^{\mathsf T}$ with $|v|=1$. Put $\beta_i=v_i/\sqrt{w_i}$ and compare entries. The diagonal gives $10w_i=1-\beta_i^2w_i$. Conversely, let the $\beta_i$ be given, and put $w_i=1/(10+\beta_i^2)$ and $v_i=\beta_i\sqrt{w_i}$. Then $G=I-vv^{\mathsf T}$. The rank of $G=B^{\mathsf T}B$ is at most 10, so $|v|=1$ and $G$ is a projection of rank 10. Therefore $B^{\mathsf T}(BB^{\mathsf T}-I)B=G^2-G=0$, and since $B$ has rank 10, $BB^{\mathsf T}=I$.

For uniqueness let $w\ne w'$ be two weight vectors on the same eleven lines. Both have sum 1, so $w'-w$ has a negative entry. Along $w+t(w'-w)$, $t\ge0$, the linear equations (2) continue to hold until the first entry reaches $0$. There we have a design with at most 10 lines, against Lemma 3.2. ∎

These three lemmas are in section 38.18 and Appendix G.11 of the book.

**Lemma 3.4.** The lines of a design span $\mathbb R^3$, and their graph is connected.

*Proof.* If all lines were orthogonal to a unit vector $a$, the form $(x\cdot a)^2|x|^4$ would vanish on all of them, but its mean is $\frac13$. Suppose that the graph is not connected. Let $V$ be the span of the lines in one connected component. Every other line is orthogonal to $V$, so all lines lie in $V\cup V^\perp$, and both spaces are different from $0$. One of them is a line $\mathbb Re$ with $|e|=1$, and the other is the plane $e^\perp$. Choose a unit vector $a\perp e$. The form $(x\cdot e)^2(x\cdot a)^2|x|^2$ vanishes on $\mathbb Re$ and on $e^\perp$, but its mean is $\mathbb Ex_1^2x_2^2=\frac1{15}$. This is a contradiction. ∎

**$R$ is a design.** The identity (2) for $R$ is Reznick's identity

$$
\begin{aligned}
540(y_1^2+y_2^2+y_3^2)^3={}&378y_1^6+378y_2^6+280y_3^6+\sum_\pm(\sqrt3y_1\pm2y_3)^6\\
&+\sum_\pm(\sqrt3y_2\pm2y_3)^6+\sum_{\pm,\pm}(\sqrt3y_1\pm\sqrt3y_2\pm y_3)^6 ,
\end{aligned}
$$

divided by $3780$. The vectors $(\sqrt3,0,\pm2)$ and so on have length $\sqrt7$, which gives the weight $343/3780=\frac{49}{540}$.

**$X$ is a design** by section 6.

**$Q$ is a design.** This is the argument of the book. Write $w=x_1+ix_2$. The monomials $w^j\bar w^kx_3^l$ with $j+k+l=6$ span the forms of degree 6. The sum of such a monomial over a ring of five lines is $0$ unless $5$ divides $j-k$. For $j=k$ the monomial is on $S^2$ a polynomial of degree at most 3 in $x_3^2$, and $\mathbb Ex_3^{2m}=\frac1{2m+1}$. With the squared heights $h_1^2=\frac{35-3\sqrt{105}}{140}$, $h_2^2=\frac{35+3\sqrt{105}}{140}$ and the total ring weights $W_1=\frac{49}{108}-\frac{\sqrt{105}}{324}$, $W_2=\frac{49}{108}+\frac{\sqrt{105}}{324}$ one computes

$$
\tfrac5{54}+W_1h_1^{2m}+W_2h_2^{2m}=\tfrac1{2m+1}\qquad(m=0,1,2,3).
$$

The remaining monomials are $x_3w^5$ and $x_3\bar w^5$, with mean $0$. The two rings contribute to them the amounts $W_jh_j(1-h_j^2)^{5/2}$ with opposite signs, because $5\cdot36^\circ=180^\circ$. These amounts are equal, since $W_1^2h_1^2(1-h_1^2)^5=W_2^2h_2^2(1-h_2^2)^5$.

## 4. Frames: proof of Theorem 1

We write $\psi(u,v)$ for the symmetric bilinear form with $\psi(u,u)=\psi(u)$.

**Lemma 4.1.** Let $\psi,\psi'$ be positive definite forms on $\mathbb Q^3$, and let $L\colon\mathbb R^3\to\mathbb R^3$ be a linear map with $\psi'(Lu)=\psi(u)$. Let $v_i,v_i'\in\mathbb Q^3$ be nonzero vectors with $Lv_i=\mu_iv_i'$, $\mu_i\in\mathbb R$. Suppose that the $v_i$ span $\mathbb Q^3$ and that the graph with an edge $ij$ whenever $\psi(v_i,v_j)\ne0$ is connected. Then $L=\mu A$ with $A\in GL_3(\mathbb Q)$, $\mu\in\mathbb R$ and $\mu^2\in\mathbb Q_{>0}$.

*Proof.* From $\psi(v_i)=\mu_i^2\psi'(v_i')$ we get $\mu_i^2\in\mathbb Q_{>0}$. For an edge $ij$ the equation $\psi(v_i,v_j)=\mu_i\mu_j\psi'(v_i',v_j')$ has rational nonzero terms, so $\mu_i\mu_j\in\mathbb Q$ and $\mu_j/\mu_i=\mu_i\mu_j/\mu_i^2\in\mathbb Q$. The graph is connected, so $\mu_i=\mu r_i$ with $\mu=\mu_1$ and rational $r_i\ne0$. Three of the $v_i$ form a basis of $\mathbb Q^3$. The map $A=L/\mu$ sends them to the rational vectors $r_iv_i'$, so its matrix is rational. ∎

**(a)** Let $\Phi(v_i)$ and $\Phi'(v_i')$ span the line $L_i$, with $|\Phi u|^2=\psi(u)$ and $|\Phi'u|^2=\psi'(u)$. Apply the lemma to $L=\Phi'^{-1}\Phi$. Two lines $L_i,L_j$ are orthogonal exactly when $\psi(v_i,v_j)=0$. The lemma gives $\psi'(Au)=\mu^{-2}\psi(u)$ with rational $\mu^{-2}$, so $\psi'$ is similar to $\psi$.

**(b)** Let the lines $\mathbb R\thinspace \Phi(v_i)$ be permuted by a rotation $g$, which sends the $i$-th line to the line with number $\sigma(i)$. Some power of $g$ fixes every line, and its square fixes every vector of a basis. So $g$ has finite order. Put $L=\Phi^{-1}g\Phi$. Then $\psi(Lu)=\psi(u)$ and $Lv_i=\mu_iv_{\sigma(i)}$. By the lemma with $\psi'=\psi$ and $v_i'=v_{\sigma(i)}$ we have $L=\mu A$ with rational $A$ and rational $\mu^2$. Since $\det L=\det g=1$, also $\mu^{-3}=\det A$ is rational. So $\mu$ is rational, and so is the matrix $L$. Its characteristic polynomial is $(t-1)(t^2-2\cos\alpha\thinspace t+1)$, where $\alpha$ is the angle of $g$. Thus $2\cos\alpha$ is rational. It is also a sum of two roots of unity, hence an algebraic integer. A rational algebraic integer is an integer, so $2\cos\alpha\in\lbrace-2,-1,0,1,2\rbrace$, and $g$ has order 2, 3, 4, 6 or 1.

**(c)** The map $\Phi=\operatorname{diag}(\sqrt3,\sqrt3,1)$ belongs to $\psi_0=3x^2+3y^2+z^2$ and sends the vectors

$$
(1,0,0),\ (0,1,0),\ (0,0,1),\ (1,0,\pm2),\ (0,1,\pm2),\ (1,\pm1,\pm1) \tag{3}
$$

to vectors on the lines of $R$. So $R$ is $\psi_0$-rational. The three lines named in (c) come from $(1,1,1)$, $(1,1,-1)$, $(1,-1,1)$, which are linearly independent and have the products $\psi_0=5,1,-1$. So these three lines already span $\mathbb R^3$ and have a connected graph. The graph of all of $R$ is connected too, since $(1,1,1)$ is orthogonal to no vector in (3): the products are $3,3,1$, then $3\pm2$ for $(1,0,\pm2)$ and for $(0,1,\pm2)$, then $6\pm1$ for $(1,1,\pm1)$ and $\pm1$ for $(1,-1,\pm1)$. By (a) the forms for $R$, and for the three lines, are exactly the forms similar to $\psi_0$. Since $3\psi_0(x,y,z)=(3x)^2+(3y)^2+3z^2$, this is the class of $x^2+y^2+3z^2$.

Suppose that $\psi_0$ is similar to $x^2+y^2+z^2$, so $\psi_0(u)=c\thinspace |Au|^2$ with rational $c>0$ and $A\in GL_3(\mathbb Q)$. Comparing determinants gives $9=c^3\det(A)^2$, so $c$ is the square of a rational number. We may move it into $A$ and assume $c=1$. Now $\psi_0(1,1,1)=7$ shows that $7$ is a sum of three rational squares, so $7d^2=a^2+b^2+e^2$ with integers and $d\ge1$. If $d$ is even, the sum is divisible by 4. Squares are $0$ or $1$ modulo 4, so $a,b,e$ are even, and we can divide everything by 4. If $d$ is odd, the sum is $7$ modulo 8. But squares are $0,1,4$ modulo 8, and no sum of three of them is $7$. This is a contradiction.

**(d)** The pole $e_3$ is orthogonal to no other line of $Q$, because the heights of the rings are not $0$. So the graph is connected. The lines span $\mathbb R^3$, and the rotation through $72^\circ$ about $e_3$ permutes them. By (b) there is no form $\psi$. ∎

**Remark.** If a set of lines is $\psi$-rational, all squared cosines $(x_i\cdot x_j)^2=\psi(v_i,v_j)^2/(\psi(v_i)\psi(v_j))$ are rational. For the two lines $(0,\sqrt s,\pm\sqrt{1-s})$ of $X$ with $s=\frac{15-3\sqrt{11}}{28}$ the squared cosine is $(2s-1)^2=\frac{100-6\sqrt{11}}{196}$. So $X$ is $\psi$-rational for no $\psi$.

## 5. Exchange: proof of Theorem 2

Let $P$ be a plane through $0$. A form on $P$ is a homogeneous polynomial in two coordinates of $P$. The *sextic moments* of a finite positive measure $\mu$ on lines $\mathbb Rx\subset P$, $|x|=1$, are the numbers $\int h(x)\thinspace d\mu$ for the sextic forms $h$ on $P$.

**Lemma 5.1.** Let $\Lambda$ be a linear functional on the sextic forms on $P$ with $\Lambda(g^2)>0$ for every nonzero cubic form $g$ on $P$. For every line $\ell\subset P$ there is exactly one positive measure on exactly four lines of $P$, one of them $\ell$, whose sextic moments are given by $\Lambda$.

*Proof.* Choose an orthonormal basis $f,e$ of $P$ with $e\in\ell$ and write points as $\sigma f+\tau e$. Then $\ell$ is the line $\sigma=0$, and every other line contains exactly one point $f+te$. For a polynomial $p$ of degree at most 6 put $L(p)=\Lambda\bigl(\sigma^6p(\tau/\sigma)\bigr)$. The hypothesis says $L(q^2)>0$ for every nonzero polynomial $q$ of degree at most 3.

*The polynomial $\pi$.* On polynomials of degree at most 2, $(p,q)\mapsto L(pq)$ is an inner product. So there is exactly one monic cubic polynomial $\pi$ with $L(\pi q)=0$ for all $q$ of degree at most 2. We claim that it has three distinct real zeros. Otherwise $\pi=(t-a)\kappa$ with a real number $a$ and $\kappa=(t-b)^2+b'^2$ with real $b,b'$. Then $L(\pi\cdot(t-a))=L\bigl((t-a)^2(t-b)^2\bigr)+b'^2L\bigl((t-a)^2\bigr)>0$, a contradiction.

*Existence.* Let $\tau_1,\tau_2,\tau_3$ be the zeros of $\pi$, let $p_i$ be the polynomial of degree 2 with $p_i(\tau_j)=\delta_{ij}$, and put $\lambda_i=L(p_i)$. A polynomial $p$ of degree at most 5 is $\pi q+r$ with $q,r$ of degree at most 2. So

$$
L(p)=L(r)=\sum_i\lambda_ir(\tau_i)=\sum_i\lambda_ip(\tau_i)\qquad(\deg p\le5). \tag{4}
$$

With $p=p_i^2$ this gives $\lambda_i=L(p_i^2)>0$. The polynomial $t^6-\pi^2$ has degree at most 5, and (4) gives

$$
\lambda_\infty:=L(t^6)-\sum_i\lambda_i\tau_i^6=L(\pi^2)>0 .
$$

Give the line through $f+\tau_ie$ the mass $\lambda_i(1+\tau_i^2)^3$ and $\ell$ the mass $\lambda_\infty$. The unit vector on the first line is $(f+\tau_ie)/\sqrt{1+\tau_i^2}$, and a sextic form has at $f+te$ the value $h(1,t)$ and at $e$ the coefficient of $t^6$ in $h(1,t)$. So the sextic moments of this measure are given by $\Lambda$.

*Uniqueness.* Let a measure on $\ell$ and the lines through $f+\tau_i'e$, $i=1,2,3$, have the same moments. With masses $\lambda_i'(1+\tau_i'^2)^3$ on the latter we get $L(p)=\sum_i\lambda_i'p(\tau_i')$ for $\deg p\le5$, since such $p$ do not see $\ell$. So $\prod_i(t-\tau_i')$ is orthogonal to all polynomials of degree at most 2 and equals $\pi$. Then $\lambda_i'=L(p_i)=\lambda_i$, and the mass of $\ell$ is determined by $L(t^6)$. ∎

A finite positive measure $\mu$ on at least four lines of $P$ satisfies the hypothesis of Lemma 5.1 for its own moments. Indeed a nonzero cubic form in two variables vanishes on at most three lines, so $\int g^2d\mu>0$.

**(a)** Apply the lemma to the part of $D$ in $P$. For $y\in\mathbb R^3$ the function $x\mapsto(x\cdot y)^6$ is a sextic form on $P$, so the sum in (2) does not change. The new lines lie in $P$ and hence differ from the lines of $D$ outside $P$.

**(b)** If a plane contains $k\ge4$ lines, then $N-k+4\ge11$ by (a) and Lemma 3.2. For $k\le3$ the inequality $k\le N-7$ holds because $N\ge11$.

For the second statement let $N=11+q$. Let $\mu$ be the part of $R$ in the plane $x_1=0$. It has four lines. Choose $q$ distinct lines $\ell_1,\dots,\ell_q$ in this plane. For small $\varepsilon>0$ the functional $\Lambda(h)=\int h\thinspace d\mu-\varepsilon\sum_jh(\ell_j)$, where $h(\ell_j)$ is the value at a unit vector, still satisfies the hypothesis of Lemma 5.1. The lemma gives one four-line measure for each line of the plane. By uniqueness two of these measures with a common line are equal. So there are infinitely many of them with pairwise disjoint sets of lines, and one of them, $\nu$, contains none of $\ell_1,\dots,\ell_q$. Replace $\mu$ by $\nu$ and add $\ell_1,\dots,\ell_q$ with weight $\varepsilon$ each. This is a design with $7+4+q=N$ lines, and $4+q=N-7$ of them lie in the plane $x_1=0$.

**(c)** By (a), $D_\ell$ has 11 lines, four of them in $P$. If $\ell'$ is a line of $D_\ell$ in $P$, then uniqueness gives $D_{\ell'}=D_\ell$. Conversely $D_{\ell'}=D_\ell$ implies $\ell'\in D_\ell$. The same argument with $D$ shows $D_\ell=D$ exactly for $\ell\in D$. In the proof of Lemma 5.1 the basis $f,e$ can be chosen to depend continuously on $\ell$ near a given line. The values $L(t^j)$, the coefficients of $\pi$, its simple zeros, the $\lambda_i$ and $\lambda_\infty$ then depend continuously on $\ell$.

The seven lines outside $P$ span $\mathbb R^3$, since otherwise seven lines of $D$ would be coplanar, against (b). Their graph is connected. Otherwise they would lie in $\mathbb Re\cup e^\perp$ for a unit vector $e$, as in the proof of Lemma 3.4, and at least six of them would lie in the plane $e^\perp$, again against (b). If a $D_\ell$ is $\psi$-rational, these seven lines are $\psi$-rational. So Theorem 1(a), applied to them, shows that all these $\psi$ are similar. ∎

## 6. The circle through $R$ and $X$: proof of Theorem 3

**The seven fixed lines.** The lines of $R$ outside the plane $x_1=0$ are $e_1$ with weight $\frac1{10}$ and the six lines through $(\sqrt3,2\cos\alpha,2\sin\alpha)$ with $\alpha=30^\circ+k\cdot60^\circ$ and weight $\frac{49}{540}$. For $\alpha=\pm90^\circ$ these are $(\sqrt3,0,\pm2)$, and for the other four angles $(\sqrt3,\pm\sqrt3,\pm1)$.

**Moments in the plane $x_1=0$.** For $x=(0,\cos\theta,\sin\theta)$ and a vector $y$ whose projection to the plane has length $r$ and angle $\eta$ we have

$$
(x\cdot y)^6=r^6\cos^6(\theta-\eta)=\tfrac{r^6}{32}\bigl(10+15\cos2(\theta-\eta)+6\cos4(\theta-\eta)+\cos6(\theta-\eta)\bigr).
$$

So with $z=e^{2i\theta}$ the sextic moments of a measure $\mu$ on lines of the plane are equivalent to the four numbers $\int z^md\mu$, $m=0,1,2,3$. For the part of $R$ in the plane the lines $e_2$, $e_3$ and $(0,\sqrt3,\pm2)$ have $z=1$, $z=-1$ and $\cos2\theta=-\frac17$. Then $\cos4\theta=-\frac{47}{49}$ and $\cos6\theta=\frac{143}{343}$, and with the weights $\frac1{10},\frac2{27},\frac{49}{540},\frac{49}{540}$ we find

$$
\Bigl(\int z^md\mu\Bigr)_{m=0,1,2,3}=\tfrac{16}{45}\,(1,0,0,c),\qquad c=\tfrac27. \tag{5}
$$

**(a)** Let $\nu$ be a positive measure on exactly four lines of the plane with the moments (5), and let $\nu'=\frac{45}{16}\nu$. We regard $\nu'$ as a measure on four points of the unit circle. In $L^2(\nu')$, which has dimension 4, the functions

$$
1,\quad z,\quad z^2,\quad\phi(z)=\frac{z^3-c}{\sqrt{1-c^2}}
$$

are orthonormal. Indeed the scalar product of $z^j$ and $z^k$ is the moment of order $j-k$. It is $0$ for $0<|j-k|\le2$ and $c$ for $j-k=\pm3$. For any orthonormal basis $(\phi_k)$ of functions on finitely many points, $\sum_k\phi_k(z)\overline{\phi_k(w)}$ is $0$ for $z\ne w$ and $1/\nu'(z)$ for $z=w$. So put

$$
S(z,w)=1+z\bar w+z^2\bar w^2+\phi(z)\overline{\phi(w)} .
$$

Then $S(z,w)=0$ for two different points of $\nu$, and $\nu$ has at $z$ the mass $\frac{16}{45}/S(z,z)$.

Let $|z|=|w|=1$, $Z=z^3$ and $W=w^3$. Expanding gives $(1-c^2)(1-Z\bar W)+(Z-c)(\bar W-c)=(1-cZ)(1-c\bar W)$, and therefore

$$
(1-c^2)(1-z\bar w)S(z,w)=(1-cZ)(1-c\bar W)-z\bar w(Z-c)(\bar W-c).
$$

Define

$$
u(z)=\frac{z(z^3-c)}{1-cz^3} . \tag{6}
$$

For $|z|=1$ we have $|z^3-c|=|1-cz^3|$, so $|u(z)|=1$. The identity shows, for $z\ne w$, that $S(z,w)=0$ if and only if $u(z)\overline{u(w)}=1$, that is $u(z)=u(w)$. So all four points of $\nu$ have the same value $u$.

On the unit circle

$$
\frac{z\,u'(z)}{u(z)}=1+\frac{3Z}{Z-c}+\frac{3cZ}{1-cZ}=1+\frac{3(1-c^2)}{|1-cZ|^2}>0 , \tag{7}
$$

so the argument of $u(z)$ is strictly increasing in the argument of $z$. The function $u$ has four zeros in the unit disc and no pole there, so it runs around the circle four times. Every value of modulus 1 is therefore taken at exactly four points of the circle. For a given value $u$ these are the roots of $z(z^3-c)=u(1-cz^3)$, which is equation (1). So the four points of $\nu$ are all the roots of (1).

Conversely let $|u|=1$ and let $z$ be a root of (1). By Lemma 5.1 there is a four-line measure with the moments (5) that contains the line of $z$. We have just seen that its lines are the four roots of (1). So the designs $D_\ell$ are exactly the $D_u$. The weight is $\frac{16}{45}/S(z,z)$ with

$$
S(z,z)=3+\frac{|z^3-c|^2}{1-c^2}=3+\frac{1+c^2-2c\cos6\theta}{1-c^2}=3+\frac{53-28\cos6\theta}{45}=\frac{188-28\cos6\theta}{45},
$$

which gives $\frac{16}{188-28\cos6\theta}=\frac4{47-7\cos6\theta}$.

The line $e_2$ has $z=1$ and $u(1)=1$. Since $e_2\in R$, Theorem 2(c) gives $D_1=R$. For $u=-1$ equation (1) is $z^4-cz^3-cz+1=0$. After division by $z^2$ it becomes $t^2-ct-2=0$ for $t=z+z^{-1}=2\cos2\theta$, so $t=\frac{1\pm3\sqrt{11}}7$ and $\cos^2\theta=\frac12+\frac t4=\frac{15\pm3\sqrt{11}}{28}$. These are the lines of $X$. For the lower sign $x=\cos2\theta=\frac{1-3\sqrt{11}}{14}$ and $\cos6\theta=4x^3-3x$, and the weight formula gives $\frac4{45}+\frac{4\sqrt{11}}{1485}$. The other sign gives the conjugate number. So $D_{-1}=X$, and in particular $X$ is a design.

**(b)** *If.* The rotation through $60^\circ$ about $e_1$ permutes the six angles $\alpha$, hence preserves the seven fixed lines and their weights. It replaces $z$ by $\omega z$ with $\omega=e^{2\pi i/3}$, and $u(\omega z)=\omega u(z)$. So it carries $D_u$ to $D_{\omega u}$. The reflection $x_3\mapsto-x_3$ acts on lines like the rotation $-1$ times this reflection. It preserves the seven lines, replaces $z$ by $\bar z$, and $u(\bar z)=\overline{u(z)}$. So it carries $D_u$ to $D_{\bar u}$. If $\operatorname{Re}u^3=\operatorname{Re}u'^3$ and both have modulus 1, then $u'^3=u^3$ or $u'^3=\bar u^3$, and $D_{u'}$ is obtained from $D_u$ by these maps.

*Only if.* Let $z_1,\dots,z_4$ be the roots of (1) and $Z_k=z_k^3$. If $Z_j=Z_k$ with $j\ne k$, then $z_j=\omega^{\pm1}z_k$, and $u(z_j)=\omega^{\pm1}u(z_k)\ne u(z_k)$, a contradiction. So the $Z_k$ are distinct. The third power of (6) shows that they are roots of $Z(Z-c)^3-u^3(1-cZ)^3$, a monic polynomial of degree 4 whose coefficient of $Z^3$ is $-3c+c^3u^3$. Hence $\sum_kZ_k=3c-c^3u^3$, and

$$
\sum_k\cos6\theta_k=\tfrac67-\tfrac8{343}\operatorname{Re}u^3. \tag{8}
$$

Let $w_k$ be the weight of the $k$-th line. Then $\cos6\theta_k=\frac17(47-4/w_k)$. Congruent designs have the same multiset of weights. The seven fixed lines contribute the same weights to every $D_u$, so $D_u\cong D_{u'}$ implies that the multisets of the $w_k$ agree. By (8), $\operatorname{Re}u^3=\operatorname{Re}u'^3$. Finally $\varphi\mapsto\cos3\varphi$ is a bijection from $[0,\frac\pi3]$ to $[-1,1]$, and $u=e^{i\pi/3}$ has $u^3=-1$, so $D_u\cong X$.

**(c)** The seven fixed lines come from the vectors $(1,0,0)$, $(1,0,\pm2)$, $(1,\pm1,\pm1)$ in (3). They span, and $(1,0,0)$ has the product $3$ with each of the others under $\psi_0=3x^2+3y^2+z^2$, so their graph is connected. If $D_u$ is $\psi$-rational, then so are these lines, and Theorem 1(a) shows that $\psi$ is similar to $\psi_0$ and hence to $x^2+y^2+3z^2$. By Theorem 1(c) this class does not contain $x^2+y^2+z^2$.

For the finiteness let $D_u$ be $\psi$-rational with $\Phi$ and vectors $v_i$. The map $L=\operatorname{diag}(\sqrt3,\sqrt3,1)^{-1}\Phi$ satisfies the hypotheses of Lemma 4.1 for the seven fixed lines, so it is a multiple of a rational matrix $A$. Hence the other four lines are spanned by $\operatorname{diag}(\sqrt3,\sqrt3,1)Av_i$. They have the form $(0,\sqrt3a,b)$ with rational $a,b$, and

$$
z=\frac{(\sqrt3a+ib)^2}{3a^2+b^2}\in K:=\mathbb Q(\sqrt{-3}).
$$

So all four roots of (1) and $u$ itself lie in $K$.

Equation (1) describes a map $u\colon\mathbb P^1\to\mathbb P^1$ of degree 4, defined over $\mathbb Q$. The discriminant of the polynomial in (1) is

$$
-\tfrac{432}{117649}\bigl(49u^6+65438u^3+49\bigr). \tag{9}
$$

It has six simple zeros, because $49U^2+65438U+49$ has two different nonzero roots. By the Riemann–Hurwitz formula a map of degree 4 between projective lines has total ramification $2\cdot4-2=6$. So these six values are all the branch points, and over each of them exactly two of the four points come together. The monodromy group is a transitive subgroup of $S_4$ generated by transpositions, hence $S_4$. So the splitting field of (1) over $K(u)$ is the function field of a geometrically irreducible smooth projective curve $\mathcal C$ over $K$, with a Galois covering $\mathcal C\to\mathbb P^1$ of degree 24. Over each branch point the ramification index is 2, and the genus $g$ satisfies $2g-2=24\cdot(-2)+6\cdot\frac{24}2=24$, so $g=13$.

The zeros of (9) do not have modulus 1, since the two roots $U$ are real, negative, have product 1 and are not $-1$. So a value $u$ of modulus 1 is not a branch point. If $u$ and all four roots of (1) lie in $K$, then the points of $\mathcal C$ over $u$ are $K$-rational. By Faltings' theorem $\mathcal C(K)$ is finite. So there are only finitely many such $u$.

*The planes with four lines.* The program lists all planes spanned by two lines of $R$. Only $x_1=0$ and $x_2=0$ contain four or more lines. ∎

**Remark.** In the proof of (a) only the orthonormal polynomials on the unit circle enter. For any design with $N=11$ and a plane with four of its lines the same argument, with the Christoffel–Darboux formula of Szegő in place of the explicit identity, describes the lines of $D_\ell$ as the four solutions of $z\varphi_3(z)=u\thinspace \varphi_3^\ast(z)$. Here $\varphi_3$ is the orthonormal polynomial of degree 3 of the measure in the plane and $\varphi_3^\ast(z)=z^3\overline{\varphi_3(1/\bar z)}$. This remark is not used below.

## 7. Local dimension: proof of Theorem 4

Give the $i$-th line a direction vector $v_i\ne0$ and a coefficient $\lambda_i>0$. By (2) the design condition is

$$
F(v,\lambda):=\sum_{i=1}^{11}\lambda_i(v_i\cdot y)^6-\tfrac17|y|^6=0,
$$

with weights $w_i=\lambda_i|v_i|^6$. These are 28 equations for 44 unknowns.

**Lemma 7.1.** Let $D$ be an eleven-line design, and suppose that the differential of $F$ at $D$ has rank 28. Then the designs with numbered lines near $D$ form a smooth manifold $\Sigma$ of dimension 5, and modulo rotations a smooth surface.

*Proof.* The function $F$ does not change if $(v_i,\lambda_i)$ is replaced by $(tv_i,t^{-6}\lambda_i)$. So $F$ is defined on the manifold of dimension $11\cdot(2+1)=33$ of eleven numbered weighted lines, and its differential there has the same rank 28. By the implicit function theorem the zeros near $D$ form a manifold of dimension 5. Let a rotation $g$ fix each line of a design. It acts by $gx_i=\epsilon_ix_i$ with $\epsilon_i=\pm1$. For lines that are not orthogonal, $x_i\cdot x_j=\epsilon_i\epsilon_jx_i\cdot x_j$ gives $\epsilon_i=\epsilon_j$. By Lemma 3.4 the graph is connected and the lines span, so $g=\pm I$, and $g=I$ since $\det g=1$. The design condition and the rank do not change under rotations, so the designs near $D$ and all their rotated copies together also form a manifold of dimension 5. The compact group $SO(3)$ acts freely on it, and the quotient is a smooth manifold of dimension $5-3=2$. ∎

**Rank 28 at $R$.** The image of the differential is spanned by the sextic forms $(v_i\cdot y)^6$ and $(v_i\cdot y)^5(b\cdot y)$ with $b\in\mathbb R^3$. Every linear functional on sextic forms in $y$ is given by a sextic form $\Psi$ and sends $(v\cdot y)^6$ to $\Psi(v)$ and $(v\cdot y)^5(b\cdot y)$ to $\frac16b\cdot\nabla\Psi(v)$. So we have to show: if $\Psi$ and $\nabla\Psi$ vanish on the eleven lines of $R$, then $\Psi=0$.

The lines are permuted by the sign changes of the coordinates. So each part of $\Psi$ with fixed parities of the three exponents has the same property, and we can treat the parts separately. Put $p_i=x_i^2$. The lines of $R$ apart from the axes give the points $p=(3,0,4)$, $(0,3,4)$ and $(3,3,1)$, which we call $A$, $A'$ and $M$.

- $\Psi=x_1x_2\thinspace g(p)$ with a quadratic form $g$. At $M$ all coordinates are nonzero, so $g$ and $\nabla g$ vanish there. At $e_1$, $e_2$ and $A$ exactly one of $x_1,x_2$ is zero, and the derivative in this coordinate shows $g=0$. So $g$ vanishes on the projective lines $Me_1$, $Me_2$ and $MA$, because it has a double zero at $M$ and another zero on each of them. These are three different lines, given by $p_2=3p_3$, by $p_1=3p_3$, and the third containing $A$, which lies on neither of the first two. A nonzero quadratic form vanishes on at most two lines. So $g=0$.
- $\Psi=x_1x_3\thinspace g(p)$. On the line $p_2=0$ the form $g$ has a double zero at $A$ and also vanishes at $e_1$ and $e_3$. So it vanishes on this line and $g=p_2h$ with a linear form $h$. At $M$ both $h$ and $\nabla h$ vanish, so $h=0$. The part $x_2x_3\thinspace g(p)$ is treated in the same way with $p_1=0$ and $A'$.
- $\Psi=h(p)$ with a cubic form $h$. On the line $p_2=0$ it has a double zero at $A$ and zeros at $e_1$ and $e_3$, so it vanishes there. In the same way it vanishes on $p_1=0$. So $h=p_1p_2h'$ with a linear form $h'$, and at $M$ both $h'$ and $\nabla h'$ vanish. So $h=0$.

Hence the rank is 28.

**Rank 28 at $Q$.** This is a finite exact computation. Write $y=(y_1,y_2,y_3)$, $s_1=\frac12(y_1-iy_2)$ and $s_2=\frac12(y_1+iy_2)$. Then $|y|^2=4s_1s_2+y_3^2$. Let $\zeta=e^{2\pi i/5}$, let $h_1^2<h_2^2$ be the squared heights $\frac{35\mp3\sqrt{105}}{140}$ of the rings, and let $t_j=\sqrt{h_j^2/(1-h_j^2)}$. Up to scalar factors the inner products of $y$ with the direction vectors of $Q$ are the linear forms

$$
y_3,\qquad\zeta^ks_1+\zeta^{-k}s_2+t_1y_3,\qquad\zeta^ks_1+\zeta^{-k}s_2-t_2y_3\qquad(0\le k\le4).
$$

The sign in the last form comes from the offset of $36^\circ$, since $-e^{i\pi/5}$ is a power of $\zeta$. A linear change of the variables $y$ over $\mathbb C$ does not change the rank. All entries of the $28\times44$ matrix are algebraic numbers that are integral at the prime $p=1000121$. Reduce them modulo a prime ideal above $p$. In $\mathbb F_p$ there are a primitive fifth root of unity, a square root of 105 and square roots of both $h_j^2/(1-h_j^2)$. So the reduced matrix has entries in $\mathbb F_p$. The reduction is determined up to operations that keep the rank: another fifth root of unity permutes the lines of each ring, the other root of 105 exchanges the rings, and changing the signs of $t_1$ and $t_2$ together is the reflection $y_3\mapsto-y_3$. The relative sign of $t_1$ and $t_2$ is fixed because the reduced lines satisfy the reduced identity $F=0$, which holds for one of the two relative signs only. The program finds that the reduced matrix has rank 28. So some minor of size 28 is nonzero modulo the prime ideal, and hence nonzero.

With the two ranks Lemma 7.1 proves (a).

**(b)** On the circle of Theorem 3 put $u=e^{i\varphi}$. By (7), $2\frac{d\theta}{d\varphi}\bigl(1+3(1-c^2)/|1-cz^3|^2\bigr)=1$, so each of the four lines moves with positive speed. Let $T_1$ and $T_2$ be the velocities in $\Sigma$ at $R$ of the circles for the planes $x_1=0$ and $x_2=0$. Suppose that $aT_1+bT_2$ is the velocity of a rotation about $R$ with angular velocity $\omega\in\mathbb R^3$. Both circles fix the four lines $(\sqrt3,\pm\sqrt3,\pm1)$. The rotation moves the unit vector $x$ of such a line with velocity $\omega\times x$, which is orthogonal to $x$. So $\omega\times x=0$ for these four lines, and $\omega=0$ since they span $\mathbb R^3$. Then $aT_1+bT_2=0$. The line $e_2$ is moved by the first circle and fixed by the second, because it lies in the plane $x_1=0$ and not in $x_2=0$. So $a=0$, and by symmetry $b=0$. Therefore $T_1$ and $T_2$ are linearly independent modulo rotations.

**(c)** Let $\mathcal S$ be the surface of (a) near $R$.

*Four coplanar lines.* Four lines of $R$ that are not coplanar stay so nearby. So near $R$ only the four lines numbered as $e_2,e_3,(0,\sqrt3,\pm2)$, and those numbered as $e_1,e_3,(\sqrt3,0,\pm2)$, can be coplanar. Let $\delta$ be the determinant of unit vectors on the lines numbered as $e_2$, $e_3$ and $(0,\sqrt3,2)$, chosen continuously near $R$. It is a function on $\mathcal S$, and it vanishes on the first circle. Along the second circle the lines $e_2$ and $(0,\sqrt3,2)$ stay in place, while $e_3$ moves in the plane $x_2=0$ with nonzero speed and leaves the plane $x_1=0$. So the derivative of $\delta$ in the direction $T_2$ is not $0$, and near $R$ the set $\delta=0$ is a smooth curve. The first circle lies in it and has nonzero velocity in $\mathcal S$, so it is this curve near $R$. The other four lines are treated in the same way.

*The symmetries of $R$.* Let $G$ be the group of rotations that permute the lines of $R$. By Lemma 3.3 they preserve the weights, hence the line $e_3$ and the pair $e_1,e_2$. So, up to a factor $-1$, they are the signed permutation matrices that map the line $e_3$ to itself. All of these permute the lines of $R$. As maps of lines there are 8 of them. An element $g\in G$ acts on $\mathcal S$: apply $g$ to a design and renumber the lines by the permutation that $g$ induces on the lines of $R$. This is a smooth action of $G$ that fixes the point $R$. By the proof of Theorem 3(b) the map $x_3\mapsto-x_3$ sends $D_u$ to $D_{\bar u}$, so it sends $T_1$ to $-T_1$, and in the same way $T_2$ to $-T_2$. The map $x_1\mapsto-x_1$ fixes all lines in the plane $x_1=0$ and permutes the other lines of $D_u$, so it fixes the first circle pointwise and $T_1$. On the plane $x_2=0$ it acts like $x_3\mapsto-x_3$, so it sends $T_2$ to $-T_2$. Exchanging $x_1$ and $x_2$ exchanges $T_1$ and $T_2$. So in the basis $T_1,T_2$ of the tangent plane $G$ acts by the 8 signed permutation matrices of size 2, and different elements act differently.

With a $G$-invariant Riemannian metric on $\mathcal S$ and its exponential map at $R$ we may regard a neighbourhood of $R$ as a disc in the tangent plane on which $G$ acts linearly. Four of the elements are reflections, in the lines spanned by $T_1$, $T_2$, $T_1+T_2$ and $T_1-T_2$. The other nontrivial elements fix only the centre. So the points fixed by some $g\ne1$ form four smooth curves through $R$. The two circles are fixed pointwise by $x_1\mapsto-x_1$ and $x_2\mapsto-x_2$, so they are the curves with the directions $T_1$ and $T_2$.

*Symmetric designs near $R$.* If the class of a design $D$ in $\mathcal S$ is fixed by $g\ne1$, there is a rotation $r$ such that $rg$ permutes the lines of $D$ in the same nontrivial way as $g$ permutes those of $R$. So $D$ has a nontrivial symmetry. Conversely suppose that there are designs $D_n\to R$ with rotations $h_n\ne1$ that permute their lines, and that no class of $D_n$ is fixed by an element $g\ne1$. We may pass to a subsequence such that all $h_n$ induce the same permutation $\sigma$ and $h_n\to h$. Then $h$ induces the permutation $\sigma$ on the lines of $R$, so $h\in G$. If $h=1$, then $\sigma$ is the identity and $h_n$ fixes every line of $D_n$. By the proof of Lemma 7.1 $h_n=1$, a contradiction. So $h\ne1$. The element $h$ sends the class of $D_n$ to that of $hD_n$, renumbered by $\sigma$. This differs by the rotation $hh_n^{-1}$ from $h_nD_n$ renumbered by $\sigma$, which is $D_n$. So $h$ fixes the class of $D_n$, a contradiction. ∎

**Remark.** The surface concerns numbered lines. If the numbering is forgotten, two designs near $R$ are congruent exactly when their points in $\mathcal S$ are related by $G$, by the same compactness argument. So up to congruence the designs near $R$ correspond to a sector of $45^\circ$ in the disc, with $R$ at its corner. One of its sides belongs to the exchange circles.

## 8. Coordinate sign symmetry: proof of Theorem 5

Let $D$ be an eleven-line design whose set of lines is invariant under the three sign changes. By Lemma 3.3 the weights are invariant too.

**Reduction to a triangle.** Send the line of the unit vector $x$ to the point $p=(x_1^2,x_2^2,x_3^2)$ of the triangle $\Delta=\lbrace p_i\ge0,\ p_1+p_2+p_3=1\rbrace$, and let $\mu$ be the image of the weights. Over an interior point of $\Delta$, a point inside an edge and a vertex there are $4$, $2$ and $1$ lines. If $\mu$ has $I$ interior points, $E$ points inside edges and $V$ vertices, then

$$
4I+2E+V=11. \tag{10}
$$

The sextic monomials $x^{2a}$ are the cubic monomials in $p$, so for $\lbrace i,j,k\rbrace=\lbrace1,2,3\rbrace$

$$
\mu(p_i^3)=\tfrac17,\qquad\mu(p_i^2p_j)=\tfrac1{35},\qquad\mu(p_1p_2p_3)=\tfrac1{105}. \tag{11}
$$

Conversely, a positive measure $\mu$ with (11) gives a design: divide the mass of each point equally among its lines. The sextic monomials with an odd exponent then have sum $0$. The weights of $D$ are constant on the lines over a point, so $D$ is determined by $\mu$. It remains to find all measures $\mu$ with (10) and (11).

Since $p_1p_2p_3$ vanishes on the boundary, $I\ge1$, and (10) gives $I\le2$. We call the edge $p_k=0$ without its end points *edge $k$*, write $\nu_k$ for the part of $\mu$ on it, and $V_i\ge0$ for the mass at the vertex $p_i=1$.

### 8.1 Two interior points are impossible

Let $I=2$, so $2E+V=3$. Choose a nonzero linear form $\ell=xp_1+yp_2+zp_3$ that vanishes at both interior points. For a quadratic form $C$ in $p$ put $F(C)=105\thinspace \mu(\ell C)$. Only boundary points contribute to $F$. By (11)

$$
F(p_1^2)=15x+3y+3z,\quad F(p_1p_2)=3x+3y+z,\quad F(p_1p_3)=3x+y+3z,\quad F(p_2p_3)=x+3y+3z,
$$

and $F(p_2^2)=3x+15y+3z$, $F(p_3^2)=3x+3y+15z$.

- $E=0$. At the vertices all products $p_ip_j$ with $i\ne j$ vanish. So the last three expressions of the first line are zero. Their determinant is $-28$, so $\ell=0$, a contradiction.
- $E=1$, $V=1$. After a permutation the point inside an edge is $(r,1-r,0)$ with $0<r<1$. Then $p_1p_3$ and $p_2p_3$ vanish at all boundary points of $\mu$, so $F(p_1p_3)=F(p_2p_3)=0$. This gives $y=x$ and $z=-\frac43x$ with $x\ne0$, and $F(p_3^2)=-14x\ne0$. Among the boundary points only the vertex $p_3=1$ has $p_3\ne0$, so it is the one vertex of $\mu$. With $\alpha=105\thinspace \mu(r,1-r,0)\thinspace \ell(r,1-r,0)$ we get $\alpha r^2=F(p_1^2)=14x$, $\alpha(1-r)^2=F(p_2^2)=14x$ and $\alpha r(1-r)=F(p_1p_2)=\frac{14}3x$. The first two equations give $r=\frac12$, and then the third gives $14x=\frac{14}3x$, a contradiction.

### 8.2 One interior point

Let $p$ be the interior point. By (11) its mass is $m=\frac1{105p_1p_2p_3}$. The monomial $p_i^2p_j$ vanishes at the vertices and on the edges $i$ and $j$. So edge $k$ carries

$$
\nu_k(p_i^2p_j)=\tfrac1{35}-mp_i^2p_j=A_{ij}:=\frac{3p_k-p_i}{105\,p_k}, \tag{12}
$$

and for the third powers

$$
\tfrac17=mp_i^3+\nu_j(p_i^3)+\nu_k(p_i^3)+V_i. \tag{13}
$$

If edge $k$ carries no point, then $A_{ij}=A_{ji}=0$ and $p_i=p_j=3p_k$, so $p$ is a permutation of $\frac17(3,3,1)$. Two edges without points would give $p_1=p_2=3p_3$ and $p_1=p_3=3p_2$, up to a permutation, which is impossible. If edge $k$ carries a point, then $A_{ij}>0$ and $A_{ji}>0$. If it carries exactly one point $q$, then $q_i/q_j=A_{ij}/A_{ji}$, and $\nu_k(p_i^3)=A_{ij}^2/A_{ji}$.

By (10) with $I=1$ we have $2E+V=7$ with $V\le3$, so $(E,V)=(2,3)$ or $(3,1)$.

**One edge without points.** Let it be edge 3. Then $p=\frac17(3,3,1)$ and $m=\frac{49}{135}$, and the edges 1 and 2 carry points.

- $(E,V)=(2,3)$. The edges 1 and 2 carry one point each. By (12) these are $(0,\frac37,\frac47)$ and $(\frac37,0,\frac47)$ with mass $\frac{49}{270}$ each. Then (13) gives $V_1=V_2=\frac1{10}$ and $V_3=\frac2{27}$. This is $R$.
- $(E,V)=(3,1)$. After exchanging $p_1$ and $p_2$ if necessary, edge 1 carries two points and edge 2 carries one, which is the same as in $R$. In (13) for $i=1$ only $m$, $\nu_2$ and $\nu_3=0$ occur, so $V_1=\frac1{10}$ as in $R$. So $V_2=V_3=0$. Equations (12) and (13) now prescribe the integrals over $\nu_1$ of the four cubic monomials in $p_2,p_3$. In $R$ the same equations hold for the part of $R$ on the closed edge, that is for $\mu_R=\frac{49}{270}\delta_{3/7}+\frac1{10}\delta_1+\frac2{27}\delta_0$ in the coordinate $s=p_2$. So $\nu_1$ has the moments $\int s^k=\frac{16}{45},\frac8{45},\frac2{15},\frac4{35}$ for $k=0,1,2,3$. If $\nu_1$ has the points $s_1,s_2$, then $(s-s_1)(s-s_2)$ has integral zero against $1$ and $s$ with respect to $\nu_1$, and hence with respect to $\mu_R$. These two linear equations have the unique solution $s^2-\frac{15}{14}s+\frac9{56}$, with the roots $\frac{15\mp3\sqrt{11}}{28}\in(0,1)$. The masses follow from the first two moments and are $\frac8{45}\pm\frac{8\sqrt{11}}{1485}$. This is $X$, and it is a design by section 6.

**No edge without points.** Then $E\ge3$, so $(E,V)=(3,1)$ and each edge carries exactly one point. By (13)

$$
V_1=\frac17-\frac{p_1^2}{105\,p_2p_3}-\frac{A_{12}^2}{A_{21}}-\frac{A_{13}^2}{A_{31}}=\frac{4\,q_1(p)}{105\,(p_2-3p_3)(3p_2-p_3)}, \tag{14}
$$

$$
q_1(p)=2p_1^2-3p_1(p_2+p_3)+9p_2^2-24p_2p_3+9p_3^2 ,
$$

and similarly for $V_2$ and $V_3$ with the forms $q_2$ and $q_3$ obtained by permuting the coordinates. The denominators are nonzero because $A_{21}$ and $A_{31}$ are positive. Two of the vertices are not in $\mu$. After a permutation $V_1=V_2=0$, so $q_1(p)=q_2(p)=0$. Now

$$
q_1-q_2=-7(p_1-p_2)(p_1+p_2-3p_3).
$$

- If $p_1+p_2=3p_3$, then $p_3=\frac14$ and $p_1+p_2=\frac34$, and $q_1=0$ becomes $112p_1^2-84p_1+9=0$. So $p_1,p_2=\frac38\pm\frac{3\sqrt{21}}{56}$. Let $a$ be the smaller and $b$ the larger of the two. Then $3a-b=4a-\frac34=\frac34\bigl(1-\frac{2\sqrt{21}}7\bigr)<0$, because $84>49$. So one of the numbers $A_{12},A_{13},\dots$ with $p_k=a$ and $p_i=b$ is negative, a contradiction.
- If $p_1=p_2=a$, then $p_3=1-2a$ and $q_1=(7a-3)(14a-3)$. For $a=\frac37$ we get $p=\frac17(3,3,1)$ and $A_{12}=0$, so edge 3 carries no point, which is excluded here. For $a=\frac3{14}$ we get $p=\frac1{14}(3,3,8)$ with mass $\frac{49}{135}$. All $A_{ij}$ are positive. By (12) and (13) the points on the edges are $(\frac12,\frac12,0)$ with mass $\frac15$ and $(0,\frac67,\frac17)$, $(\frac67,0,\frac17)$ with mass $\frac{49}{270}$ each, and $V_3=\frac2{27}$.

The lines of the last measure are those listed for $R'$ in section 2. The rotation through $45^\circ$ about $e_3$ sends $(x_1,x_2,x_3)$ to $\frac1{\sqrt2}(x_1-x_2,\ x_1+x_2,\ \sqrt2x_3)$. It maps $e_1,e_2$ to $(1,\pm1,0)$, the lines $(\sqrt3,0,\pm2)$ and $(0,\sqrt3,\pm2)$ to the four lines $(\sqrt3,\pm\sqrt3,\pm2\sqrt2)$, the lines $(\sqrt3,\sqrt3,\pm1)$ to $(0,\sqrt6,\pm1)$ and $(\sqrt3,-\sqrt3,\pm1)$ to $(\sqrt6,0,\pm1)$. So $R'$ is the rotated $R$, and in particular a design.

### 8.3 Conclusion

Up to permutations of the coordinates $R$, $R'$ and $X$ are the only possibilities. $R$ has the weights $\frac1{10}$ twice, $\frac2{27}$ once and $\frac{49}{540}$ eight times. $X$ has the weight $\frac1{10}$ once. So they are not congruent. $R$ and $R'$ are not rational in the standard frame by Theorem 1(c), and $X$ is rational in no frame by the remark in section 4. ∎

*Proof of Corollary 6.* An orthonormal coordinate system with sign symmetry can be rotated to the standard one, so the first statement follows from Theorem 5. The second is Theorem 1(b) with Lemma 3.4, and the third is Theorem 2(b) with $N=11$. The last one is Theorem 3(c) and Theorem 1(d). ∎

## 9. Rational designs: what is known and what is open

**The criterion for integer vectors.** Let $v_1,\dots,v_{11}$ be integer vectors in the frame of a form $\psi$ with integer coefficients, $n_i=\psi(v_i)$ and $c_{ij}=\psi(v_i,v_j)$. With $\gamma_i=\beta_in_i^{3/2}$ Lemma 3.3 says that the lines carry a design if and only if there are real $\gamma_i$ with

$$
\gamma_i\gamma_j=-\tfrac52H_{ij},\qquad H_{ij}=c_{ij}\,(7c_{ij}^2-3n_in_j)\qquad(i\ne j). \tag{15}
$$

**A finite search.** Let $\mathcal V$ be the set of lines spanned by integer vectors with entries of absolute value at most $B$. The program finds all eleven-line designs inside $\mathcal V$ as follows. Call a line of a design *active* if $\gamma_i\ne0$. The inactive lines have $H_{ij}=0$ with all other lines, so their number is at most the size $s$ of the largest subset of $\mathcal V$ with pairwise $H_{ij}=0$. The program computes $s$, and in all cases below $s\le8$. So a design has at least $11-s\ge3$ active lines. Signed permutations of the coordinates that preserve $\psi$ map designs to designs, so it suffices to let one active line $i$ run through representatives. For the other active lines $j\ne k$, (15) gives $H_{ij}H_{ik}/H_{jk}=-\frac25\gamma_i^2$, the same negative number for all pairs. The program sorts all pairs by this quotient and looks for ten lines, active and inactive, that fit together. Candidates are checked by the exact identity (2).

With $\psi=x^2+y^2+z^2$ there is no eleven-line design with $B\le6$, which is a set of 865 lines. With the option `--entries 8` the program covers $B\le8$, a set of 2017 lines. This longer run was carried out and finds none either. As a control the search in the frame $3x^2+3y^2+z^2$ with $B=2$ finds exactly $R$, and so does the search in the frame $x^2+y^2+3z^2$ with $B=4$. In eight other diagonal frames nothing is found for $B=3$. These are finite computations. They do not exclude rational designs with larger entries.

**Open.** Is $m_{\mathbb Q}$ equal to 11, 12 or 13?

- To exclude 11 one has to show that no point of the space of eleven-line designs is rational in the standard frame. By Lemma 3.4 and Theorem 1(a) a design has at most one class of forms. Along an exchange circle this class is constant, by Theorem 2(c), and on the circles through $R$ it is the class of $x^2+y^2+3z^2$. This note does not decide whether an eleven-line design can be rational in a frame of another class. If that never happens, then $m_{\mathbb Q}\ge12$. By Theorem 4(c) most designs near $R$ have no four coplanar lines and no symmetry. The arguments of this note say nothing about the frames of these designs.
- To decide between 12 and 13 one needs either a rational design with 12 lines or a proof that there is none. This note only shows that at most five of its lines would be coplanar.
- It is also open here which $D_u$ are rational in some frame. By Theorem 3(c) there are finitely many. The program shows: if the four lines of $D_u$ in the plane $x_1=0$ are spanned by vectors $(0,\sqrt3a,b)$ with integers $\lvert a\rvert,\lvert b\rvert\le200$, then $u^3=1$. These three $D_u$ are rotated copies of $R$.

## 10. Literature and what is new

- **B. Reznick**, *Sums of even powers of real linear forms*, Memoirs of the American Mathematical Society 96 (1992), no. 463, [doi:10.1090/memo/0463](https://doi.org/10.1090/memo/0463). The identity of section 3 is his formula (9.36), and his Theorem 9.28 implies that eleven terms are the least possible. Both are quoted here from the next paper. The memoir itself was not consulted.
- **A. Elzenaar and S. Waldron**, *Putatively optimal projective spherical designs with little apparent symmetry*, Journal of Combinatorial Designs 33 (2025), 222–234, [doi:10.1002/jcd.21979](https://doi.org/10.1002/jcd.21979), [arXiv:2405.19353](https://arxiv.org/abs/2405.19353). Section numbers refer to version 1 on arXiv. They call the designs of this note weighted spherical $(3,3)$-designs for $\mathbb R^3$. In section 6.1 they report from numerical minimisation that the variety of designs with 11 lines "appears to have infinitely many points" and that a generic one has no symmetry. Section 6.2 gives the design $Q$ with exact coefficients. They remark that $R$ and $Q$ "appear to be singular points" of the variety, and they ask for nice points, rational points or an explicit infinite family. Theorem 3 gives an explicit infinite family. All its members have six lines of equal weight, whereas a numerical search for designs with two equal weights in section 6.2 of the paper produced only $R$ and $Q$. Theorem 4 proves the numerical finding near $R$, with the statement about symmetry, and shows that $R$ and $Q$ are smooth points of the solution set of the moment equations if the lines are numbered. If the numbering is forgotten, $R$ becomes the corner of a sector. Theorem 1 describes the frames in which $R$ and $Q$ are rational points. The paper gives the order 2 for the symmetry group of $R$ and names the exchange of $x_1$ and $x_2$. The sign changes of the coordinates permute the lines of $R$ as well, and section 7 finds a group of order 8.
- **Z. Cheng and D. Yu**, *Positive cubature on $S^2$: low-degree rigidity and uniform bounds*, [arXiv:2609.40210](https://arxiv.org/abs/2609.40210), 2026. They prove that a positive cubature formula of degree 7 on the sphere needs at least 22 nodes, also without the assumption that nodes come in opposite pairs, and quote Reznick's design in section 4.1. They state that their results do not classify the formulas with 22 nodes.
- **D. V. Gorbachev**, *Parametric families of minimal positive cubature formulas of degrees 4 and 6 on the 2-sphere*, [arXiv:2610.14287](https://arxiv.org/abs/2610.14287), 2026. For degrees 4 and 6 he proves by the rank of the moment map that certain minimal formulas lie in families of dimension 2 up to rotations. Theorem 4 is the analogous statement for the eleven-line designs, which give formulas of degree 7 with 22 nodes.
- **Z. Cui, J. Xia and Z. Xiang**, *Rational designs*, Advances in Mathematics 352 (2019), 541–571, [doi:10.1016/j.aim.2019.06.012](https://doi.org/10.1016/j.aim.2019.06.012), study the existence of designs with rational points. The least number of lines considered here is a different question.
- Lemma 5.1 is the classical theory of Gauss quadrature in a form that includes a prescribed node. See G. Szegő, *Orthogonal Polynomials*, American Mathematical Society Colloquium Publications 23, chapters III and XI. The description of the rules by the values of $z\varphi_n/\varphi_n^\ast$ on the unit circle is the theory of para-orthogonal polynomials in W. B. Jones, O. Njåstad and W. J. Thron, *Moment theory, orthogonal polynomials, quadrature, and continued fractions associated with the unit circle*, Bulletin of the London Mathematical Society 21 (1989), 113–152, [doi:10.1112/blms/21.2.113](https://doi.org/10.1112/blms/21.2.113).
- The finiteness in Theorem 3(c) rests on G. Faltings, *Endlichkeitssätze für abelsche Varietäten über Zahlkörpern*, Inventiones mathematicae 73 (1983), 349–366, [doi:10.1007/BF01388432](https://doi.org/10.1007/BF01388432). No other statement of this note uses it.
- The book contains the bound of 11 lines, Lemma 3.3, the reduction to the triangle, the formulas (12) and (14) and the functional $F$. In Appendix G.11 it uses the rationality of the lines at the end of each case. Section 8 replaces these steps by arguments over the real numbers. A [later version of Appendix G.11](https://github.com/the-omega-institute/trureturing-books/blob/7494e5212638d686bc1a6e2f1aa7ddfba1b65c98/books/quantum-geometry/en/appendix-g.md#sec-appendix-g-rational-six-designs) also proves Theorem 4(a) for $R$. The proof that the rank at $R$ is 28 is taken from there.

New relative to these sources, as far as a short search shows, are the class of frames of $R$ and the restriction on symmetries in Theorem 1, the sharp bound $N-7$ for coplanar lines, the closed form of the circle through $R$ and $X$ with its congruence classes, the regularity at $Q$, parts (b) and (c) of Theorem 4, and the classification in Theorem 5. No claim of priority is made.

*What is checked in Lean.* The Lean kernel has checked Legendre's theorem on sums of three rational squares, [`rational_ternary_iff`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/QuadraticForms/LegendreThreeSquares.lean#L763). It contains the statement about 7 used in section 4, which is also proved there directly. The theorems of this note are written proofs and have not been checked by a proof assistant.

## 11. Finite checks

The program [eleven-line-sixth-moment-designs.py](eleven-line-sixth-moment-designs.py) uses only the Python standard library and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/eleven-line-sixth-moment-designs.py
```

It prints one line per check and ends with `64 checks, 0 failures`. The exit status is 1 if a check fails. It needs about 20 seconds of processor time. The option `--entries 8` extends the last search and then needs between five and six minutes of processor time. All computations are exact except in the two checks marked as floating point.

| Statement | What is computed |
| --- | --- |
| Section 3 | the five moments; the reproducing property of $K$ for all cubic monomials at 64 points; the number $\frac{49}9$; the identity (2) and the criterion of Lemma 3.3 for $R$; the five numerical identities for $Q$ |
| Theorem 1 | spanning and connected graphs for $R$, for its seven lines outside each of the two planes and for the three lines of (c); the residues modulo 4 and 8 |
| Theorem 2(b) | exact designs with $12,\dots,17$ lines of which $N-7$ lie in one plane |
| Theorem 3(a) | the moments (5) for $R$ and $X$ and the weights; the moments of $D_u$ for 12 exact values of $u$; in floating point all 28 equations for 48 values of $u$, and the agreement of 40 rules built as in Lemma 5.1 with the roots of (1) |
| Theorem 3(b) | the symmetries of the seven lines; the sum of the $z_k^3$ for the 12 exact values |
| Theorem 3(c) | the discriminant (9); all lines $(0,\sqrt3a,b)$ with $\lvert a\rvert,\lvert b\rvert\le200$; the list of planes with at least four lines of $R$ |
| Theorem 4 | the rank 28 at $R$ modulo 1000081 and at $Q$ modulo 1000121; two exchange directions, three rotations and eleven rescalings as a basis of the kernel at $R$; the action of the symmetries of $R$ on the exchange directions; the derivative of $\delta$ |
| Theorem 5 | exactness of $R$, $R'$, $X$; the rotation from $R$ to $R'$; the formulas (12) and (14) and the factorisation of $q_1-q_2$; the four common points of $q_1=0$ and $q_2=0$; the values of $F$; a scan of all interior points with denominator at most 80 |
| Section 9 | the 13-line design; the searches described there |

The rank at $Q$ rests on the computation. The rank at $R$ has a written proof, and the computation confirms it. The program does not check Faltings' theorem, the Riemann–Hurwitz count or the continuity statements. It does not decide $m_{\mathbb Q}$.
