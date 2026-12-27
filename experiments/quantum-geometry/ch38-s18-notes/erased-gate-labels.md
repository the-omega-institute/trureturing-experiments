# Attitude distributions after gates with erased labels

This note supports the paragraphs of [section 38.18.3](https://github.com/the-omega-institute/trureturing-books/blob/f04267c2f5d621fd8e78449435de9baca3a35388/books/quantum-geometry/en/ch38-s18-taiji-clifford-hopf-and-sixty-four-hexagram-fractran-gates.md) of *Geometric Intuition for Quantum Computing* on two-axis readings after a random gate word: the inversion constants, the smallest distance between two fixed inputs, a hidden common depth, the ternary comparison, and the full pairwise comparison of the 64 gates. The results are written proofs. The program `erased-gate-labels.py` recomputes the finite parts exactly.

## 0. Setting

Let $U$ be the set of the eight unit quaternions $(1\pm i\pm j\pm k)/2$. A gate is $q\mapsto aq\bar b$ with $a,b\in U$. A step draws $a,b$ independently and uniformly. After $d\ge1$ steps with erased labels two non-parallel directed Hopf axes are read. They determine the rotation $Q\in SO(3)$ of the final state.

Let $T$ be the group of the 12 rotations of the tetrahedron and $V\subset T$ the subgroup of order 4 that consists of the identity and the half turns about the coordinate axes. The rotations of $U$ are the 8 elements of $T\setminus V$, once each. Write $t,v$ for the uniform probability measures on $T,V$ and $*$ for convolution. Then $t*t=t*v=v*t=t$ and $v*v=v$. The law of one side of one step is $g=(3t-v)/2$. For a real number $x$ put $\mu_x=t+x(v-t)$. Then

$$
\mu_x*\mu_y=\mu_{xy},\qquad g=\mu_{-1/2},\qquad g^{*d}=\mu_h,\quad h=(-1/2)^d .
$$

The measure $g$ is invariant under inversion. So the output law for the input $Q$ is $\mu_h*\delta_Q*\mu_h$.

$C=T/V$ is cyclic of order 3. On $C$ the measure $\mu_x$ has the weights $\frac{1+2x}3,\frac{1-x}3,\frac{1-x}3$, and convolution with it is the operator $P+x(I-P)$, where $P$ is the uniform mean. Total variation is $\frac12\|\cdot\|_1$.

## 1. Inversion

Convolving the output law on both sides with $\mu_{1/h}$ gives $v*\delta_Q*v$, the uniform law on the double coset $VQV$. So the output determines $VQV$. Conversely, $\mu_h*v=\mu_h$, so inputs in the same double coset give the same output.

**Proposition 1.** Recovering the law of $VQV$ by this inversion multiplies the total variation of an error by at most $\Bigl(\frac{4\cdot2^d-(-1)^d}3\Bigr)^2$, and this factor is attained. It is $9$ for $d=1$ and $25$ for $d=2$.

*Proof.* The factor is at most $\|\mu_{1/h}\|_1^2$ with $1/h=(-2)^d$, and $\|\mu_x\|_1=\frac{|1+2x|+2|1-x|}3$. For even $d$ this is $(4\cdot2^d-1)/3$ and for odd $d$ it is $(4\cdot2^d+1)/3$. For attainment take the error $v*\delta_Q*v-v*\delta_{Q'}*v$ with two disjoint double orbits $TQT$, $TQ'T$ of $144$ points each. On such an orbit all products $lQr$ are different, so no terms of the double convolution cancel, and each of the two parts is multiplied by $\|\mu_{1/h}\|_1^2$. The program verifies that $(1,2,4,10)/11$ and $(-37,4,6,10)/39$ give such orbits. $\square$

**Proposition 2.** Let the input be known to lie in one fixed double orbit of 144 points, and let its nine double cosets have unknown probabilities. The forward map multiplies the total variation of differences by at most $\frac{4\cdot2^{-d}-(-1)^d4^{-d}}3$ and the inverse map by at most $\frac{2^d(4\cdot2^d-(-1)^d)}3$. Both are attained.

*Proof.* The nine cells form $C\times C$, and the map is $M_x\otimes M_x$ with $M_x=P+x(I-P)$ and $x=h$ or $x=1/h$. A vector of sum zero is a combination of differences $e_i-e_j$ with positive coefficients whose sum is its total variation. So the best factor is the largest total variation between two columns. The column of $M_x$ has one entry $\alpha=\frac{1+2x}3$ and two entries $\beta=\frac{1-x}3$, and $\alpha-\beta=x$. Two columns of the product that differ in one coordinate have the distance

$$
|x|(|\alpha|+2|\beta|)=|x|\,\frac{|1+2x|+2|1-x|}3 .
$$

If both coordinates differ, the difference has the entries $\pm(\alpha^2-\beta^2)$ once each, $\pm\beta x$ twice each and $0$, and the distance is

$$
|x|(|\alpha+\beta|+2|\beta|)=|x|\,\frac{|2+x|+2|1-x|}3 .
$$

For $x=h\in[-\frac12,\frac14]$ these are $|h|$ and $|h|(4-h)/3>|h|$. The second is the stated forward factor. For $x=1/h=(-2)^d$ they are $\frac{2^d(4\cdot2^d-(-1)^d)}3$ and $4^d$, and the first is larger. For probability vectors the factors are reached near the uniform vector, by adding and subtracting a small multiple of the relevant difference. $\square$

For $d=1$ the factors are $3/4$ and $6$.

## 2. Two fixed inputs

**The stabiliser.** Let $S_Q=\lbrace(l,r)\in T\times T:lQ=Qr\rbrace$. If $(l,r)\in S_Q$, then $r=Q^{-1}lQ$ has the same order as $l$. The non-trivial elements of $V$ have order 2 and those of $T\setminus V$ have order 3. So $l\in V$ exactly when $r\in V$, and the image $H$ of $S_Q$ in $C\times C$ projects injectively to both factors. It is trivial, or one of the two lines $\lbrace(c,c)\rbrace$, $\lbrace(c,-c)\rbrace$ of $C\times C$, written additively. The output law is uniform on each $V$-double coset, so it is described by its image on $(C\times C)/H$. This has nine or three cells. Outputs from different double orbits $TQT$ are disjoint and have distance $1$.

Now let the number of steps be a random positive integer $D$ with a law known to the observer, common to both sides and independent of the gates. Put $a=\mathbb E[(-1/2)^D]$ and $b=\mathbb E[4^{-D}]>0$.

**Proposition 3.** Two fixed inputs give the same output law if and only if they lie in the same double coset $VQV$. Over all pairs of inputs with different output laws, the smallest total variation is exactly $b=\mathbb E[4^{-D}]$. For a fixed depth it is $4^{-d}$.

*Proof.* Within a double orbit with three cells the cell is the sum or the difference of the two coordinates. For fixed $D$ each coordinate is moved by an independent step with the law $\mu_h$, which is symmetric under $c\mapsto-c$. The combined step has the law $\mu_{h^2}$, and the mean over $D$ is $\mu_b$. Two different columns of $P+b(I-P)$ have distance $b$. In a double orbit with nine cells let the cells differ by $(c,c')\ne(0,0)$. Then $c+c'$ or $c-c'$ is not zero. The map to that sum or difference does not increase the total variation and gives the previous situation, so the distance is at least $b$. This also shows that different double cosets give different laws. The value $b$ is attained by $Q=1$ and the rotation of any element of $U$: here $S_1$ is the diagonal, so there are three cells. $\square$

For fixed depth and nine cells the distances are $|h|$ and $|h|(4-h)/3$ by the formulas in Proposition 2, so the smallest is $|h|=2^{-d}$.

**One step with probability 1/3, two with probability 2/3.** Here $a=-\frac16+\frac16=0$ and $b=\frac1{12}+\frac1{24}=\frac18$. On a nine-cell table split the input into the constant part, the two marginal parts and the part with zero row and column sums. They are multiplied by $1,a,a,b$, that is by $1,0,0,\frac18$. So the part with zero marginals is recovered with the Euclidean error multiplied by exactly $8$. The tables that fill the first row or the second row uniformly differ by a marginal part and give the same output. The nine one-cell inputs still give nine different outputs by Proposition 3. If the two sides draw their depths independently, the last factor is $a^2=0$ and all nine inputs give the uniform table.

## 3. The ternary comparison

Let $G$ be a group of rotations that contains $V$, and let $[p,q,r]=pq^{-1}r$.

**Proposition 4.** The class $V[p,q,r]V$ depends only on the classes $VpV,VqV,VrV$ for all $p,q,r\in G$ if and only if every element of $G$ permutes the three coordinate axes. The largest such group has order 24, and its quotient by $V$ is the group of permutations of the axes.

*Proof.* The inputs $1$ and $u\in V$ are in the same class. So $[p,1,p^{-1}]=1$ and $[p,u,p^{-1}]=pu^{-1}p^{-1}$ must be in the same class, that is $pVp^{-1}=V$. The half turn about an axis is mapped to the half turn about the image axis, so $p$ permutes the coordinate axes. Conversely, if $V$ is normal in $G$, the classes are the elements of $G/V$ and the comparison is computed there. The rotations that permute the coordinate axes are the 24 signed permutation matrices of determinant 1. Those that fix each axis are the elements of $V$, and every permutation occurs. $\square$

For $p=(3+4k)/5$ and the half turn $u$ about the first axis, $pu^{-1}p^{-1}$ is the half turn about $(-7,24,0)/25$, and it is not in $V$.

**Proposition 5.** The least common denominator $m$ of a rational rotation matrix is odd. Its reduction modulo 2 is a permutation matrix. The reduction respects products and maps $V$ to the identity. If two different rational rotations have least common denominators at most $D$, their Frobenius distance is at least $\sqrt2/D$.

*Proof.* Let $(x,y,z)/m$ be a column in lowest terms. If $m$ were even, $x^2+y^2+z^2=m^2\equiv0\pmod4$ would make $x,y,z$ even. So $m$ is odd, and modulo 2 the sum $x+y+z$ is $1$: the column is a basis vector or $(1,1,1)$. If one column were $(1,1,1)$, its inner product with another column would be the coordinate sum of that column, which is $1$ and not $0$ modulo 2. So all columns are basis vectors, and they are different because they are orthogonal modulo 2. Finally $\|R-S\|^2=2(3-\operatorname{tr}(R^{\mathsf T}S))$. The bracket is positive for $R\ne S$, and it is a rational number whose denominator divides the product of the two denominators. So it is at least $1/D^2$. $\square$

## 4. Comparing all outputs of the 64 gates

Now keep the sign. Let $2T$ be the group of the 24 Hurwitz units, $Q_8=\lbrace\pm1,\pm i,\pm j,\pm k\rbrace$, and let $\mathcal G$ be the group of all maps $q\mapsto aq\bar b$ of the unit sphere with $a,b\in2T$. It has order $24\cdot24/2=288$.

**Proposition 6.** Let $F$ be a function on the unit sphere of quaternions and $m\ge1$. We have $F(w(q))=F(w'(q))$ for all $q$ and all words $w,w'$ of $m$ gates if and only if $F$ is invariant under $\mathcal G$.

*Proof.* The gates lie in $\mathcal G$, so invariance is sufficient. Let the condition hold for $m=1$. With equal right factors it says $F(aq')=F(cq')$ for all $a,c\in U$ and all $q'$, so $F$ is invariant under left multiplication by $a\bar c$. These 64 products are the 23 elements of $2T$ different from $-1$. They include $i$, and $i^2=-1$. The right side is the same. For $m\ge2$ fix the first $m-1$ gates in both words. Their output runs through the whole sphere, so the condition for $m=1$ holds. $\square$

There are invariant functions that are not constant. The spherical harmonics of degree $n$ on $S^3$ form $V_n\otimes V_n$, where $V_n$ has dimension $n+1$ and character $U_n(\operatorname{Re}g)$ (Chebyshev polynomial of the second kind). For even $n$ the invariants of $2T$ in $V_n$ have dimension $\frac1{24}(2(n+1)+6U_n(0)+8U_n(\frac12)+8U_n(-\frac12))$. This is $0,0,1$ for $n=2,4,6$, so the first invariant harmonic has degree 6.

**Proposition 7.** Let $q$ be uniform on the sphere, let $w,w'$ be two independent uniform words of $m\ge1$ gates, $E_m^2=\mathbb E|F(w(q))-F(w'(q))|^2$, and let $\Pi F$ be the mean of $F$ over $\mathcal G$. Then

$$
\|F-\Pi F\|_2\le\frac{E_m}{\sqrt{2(1-4^{-m})}},
$$

and there is a real harmonic of degree 8 with equality.

*Proof.* Let $p$ be the uniform measure on $U$, and $e_\pm=(\delta_1\pm\delta_{-1})/2$. Counting products gives $p*e_+=(3t-v)/2$, where $t,v$ are now uniform on $2T,Q_8$, and

$$
(p*e_-)^{*2}=\tfrac14(p*e_-)+\tfrac18e_- .
$$

For the second identity, among the 64 products of two elements of $U$ the unit $1$ occurs 8 times, $-1$ not at all, each of the six pure units 4 times, each unit with real part $\frac12$ three times and each unit with real part $-\frac12$ once. So convolution with $p$ is self-adjoint, has the eigenvalues $1,0,-\frac12$ on even functions, with the value $1$ exactly on the invariants of $2T$, and has eigenvalues $\frac12,-\frac14$ on odd functions. One random gate acts on functions as the product of the left and the right mean. The element $-1$ acts in the same way on both sides, so the two parities agree. Hence on the orthogonal complement of the $\mathcal G$-invariant functions the operator $M$ of one random gate has norm at most $\frac12$. By independence $E_m^2=2(\|F\|^2-\|M^mF\|^2)=2(\|F-\Pi F\|^2-\|M^m(F-\Pi F)\|^2)\ge2(1-4^{-m})\|F-\Pi F\|^2$.

For equality we need an eigenfunction with eigenvalue $-\frac12$. We have $U_8(\pm1)=9$, $U_8(0)=1$ and $U_8(\pm\frac12)=0$. So the trivial character of $2T$ and each of the two non-trivial characters of $2T/Q_8$ occur in $V_8$ with multiplicity $(2\cdot9+6\cdot1)/24=1$. Take a harmonic of degree 8 that is invariant on the left and transforms by a non-trivial character of $2T/Q_8$ on the right. The left mean acts by $1$ and the right one by $-\frac12$. The complex conjugate has the same eigenvalue, so a real function exists, and $\Pi F=0$. $\square$

First posted as discussion comments on the book repository.
