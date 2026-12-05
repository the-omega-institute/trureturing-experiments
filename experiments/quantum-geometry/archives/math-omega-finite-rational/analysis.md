# Cycle 18 · §32.7.5 research and proofs

This Phase 1 bundle supports the proposed §32.7.5 of *The Geometric Intuition of Quantum Computing*. Its four results concern finite rational circle grids, rational rotations, reciprocal jets and secants, and simplicial cochains. The general results below have mathematical proofs. The bundle includes exact records and saved outward-padded dual-working-precision Arb enclosures for the selected numerical quantities. The Lean 4.35.0 certificate checks finite Boolean computations with no explicit imports (implicit Init only). [Scope and claim](https://github.com/the-omega-institute/trureturing-books/issues/1170)

## Finite projective grid

For a positive integer $M$, take the primitive integer representatives $(p,q)$ with $\max(|p|,|q|)\le M$, $q>0$, and the single extra pair $(1,0)$. This chooses one representative from each antipodal pair of primitive vectors and includes the point $[1:0]$. Write $\Phi(M)=\sum_{j=1}^M\varphi(j)$ with $\varphi(1)=1$.

For nonzero $(p,q)\in\mathbb R^2$, the circle map is
\[
C([p:q])=\frac{(q^2-p^2,\,2pq)}{p^2+q^2}.
\]
It has norm one and is invariant under rescaling. Away from $(-1,0)$ its inverse on the unit circle is $[p:q]=[y:1+x]$, and $(-1,0)$ corresponds to $[1:0]$. In particular it bijects the rational projective line with the rational unit circle. For two nonzero pairs, with $C_i=C([p_i:q_i])$ and $\Delta=p_2q_1-p_1q_2$, expansion gives
\[
1-C_1\cdot C_2=\frac{2\Delta^2}{(p_1^2+q_1^2)(p_2^2+q_2^2)}.
\]
Thus the squared chord is four times $\Delta^2/((p_1^2+q_1^2)(p_2^2+q_2^2))$, and $s(C_1,C_2)=(1-C_1\cdot C_2)/2$ is that ratio. The script verifies both cleared symbolic identities with SymPy.

### Counting and cyclic adjacency

On the closed first-quadrant arc of the circle, the reduced slopes form the Farey sequence of order $M$ in $[0,1]$. There are $\Phi(M)$ positive members, counted by denominator, plus $0/1$. The four closed arcs are images of this arc under negation of $p$ and exchange of $p$ and $q$. Every interior point belongs to one arc and each of the four boundary points belongs to two. Hence there are $4(\Phi(M)+1)-4=4\Phi(M)$ projective points.

For a reduced $p/q$ on this arc with $p<q$, choose the largest $b\le M$ in the congruence class $p b\equiv-1\pmod q$, with $b\ge1$. Such a $b$ exists since $q\le M$ and $p,q$ are coprime. For $0/1$, take $b=M$. Then $a=(1+p b)/q$ is a positive integer with $a\le b$ because $(q-p)b\ge1$. The pair $(a,b)$ is primitive since $a q-p b=1$. We have $b+q>M$ by maximality, and $(p,q),(a,b)$ form a unimodular integral basis. An integer vector representing a strictly intermediate slope with positive denominator must have two strictly positive integer coefficients in this basis, so its denominator is at least $q+b>M$. This proves adjacency and unit absolute determinant. The arc symmetries preserve absolute determinant. The cyclic enumeration uses rational quadrants and cross products, including the wraparound edge.

### Squared chord extrema

On the first arc, $0/1$ has the neighbor $1/M$, with squared gap $4/(M^2+1)$. Any other edge $p/q,a/b$ has positive numerators and $qb\ge q+b-1\ge M$. Therefore
\[
(p^2+q^2)(a^2+b^2)\ge (q^2+1)(b^2+1)>M^2+1.
\]
The maximum thus has **four** cyclic occurrences for every $M\ge1$. The representatives are the neighbors $[\pm1:M]$ of $[0:1]$ and $[\pm M:1]$ of $[1:0]$. The two distinct edges incident to each point account for the four occurrences, including $M=1$.

For $M\ge3$, put $A=M^2+(M-1)^2$ and $B=(M-1)^2+(M-2)^2$. Among slopes in the first arc with denominator $M$, the squared representative norm is at most $A$, with equality only at $(M-1)/M$. Those with denominator at most $M-1$ have norm squared at most $B$, with equality only at $(M-2)/(M-1)$. This second bound also covers the endpoint $1/1$, whose norm squared is $2<B$. An adjacent pair cannot have both denominators $M$, since the determinant would be divisible by $M$. If both denominators are smaller, the product of squared norms is at most $B^2<AB$. The two maximizers have determinant of absolute value one, and their denominator sum exceeds $M$. The unimodular-basis argument makes them adjacent. This gives
\[
\min \|C_1-C_2\|^2=\frac4{AB}
=\frac{4}{(2M^2-2M+1)(2M^2-6M+5)}
\quad(M\ge3).
\]
Their four images under the arc symmetries are the complete set of minimizers. At $M=1$ the minimum is $2$, the same for all four edges. At $M=2$ the minimum is $2/5$, attained by the four images of $1/2,1/1$.

| $M$ | Points | Min squared gap | $M$ | Points | Min squared gap |
|---:|---:|---:|---:|---:|---:|
| 1 | 4 | 2 | 13 | 232 | 4/82945 |
| 2 | 8 | 2/5 | 14 | 256 | 4/114245 |
| 3 | 16 | 4/65 | 15 | 288 | 4/153665 |
| 4 | 24 | 4/325 | 16 | 320 | 4/202501 |
| 5 | 40 | 4/1025 | 17 | 384 | 4/262145 |
| 6 | 48 | 4/2501 | 18 | 408 | 4/334085 |
| 7 | 72 | 4/5185 | 19 | 480 | 4/419905 |
| 8 | 88 | 4/9605 | 20 | 512 | 4/521285 |
| 9 | 112 | 4/16385 | 21 | 560 | 4/640001 |
| 10 | 128 | 4/26245 | 22 | 600 | 4/777925 |
| 11 | 168 | 4/40001 | 23 | 688 | 4/937025 |
| 12 | 184 | 4/58565 | 24 | 720 | 4/1119365 |

### Density and continued fractions

The density of these canonical representatives in the entire signed integer grid $[-M,M]^2$ is $4\Phi(M)/(2M+1)^2$. The classical summatory-totient asymptotic $\Phi(M)\sim 3M^2/\pi^2$ gives the limiting density $3/\pi^2$. At $M=1,2,4,6,12,24,50,100$ the exact values are $4/9,8/25,8/27,48/169,184/625,720/2401,3096/10201,12176/40401$. The first two exceed the limit and the remaining six lie below it. The program checks the comparison with exact SymPy rational signs against both certified endpoints of the limit. [Apostol, *Introduction to Analytic Number Theory*](https://api.crossref.org/works/10.1007/978-1-4757-5579-4)

Use $F_0=0,F_1=1$. Consecutive Fibonacci numbers are coprime by the Euclidean identity $\gcd(F_{j+1},F_j)=\gcd(F_j,F_{j-1})$. For $k\ge2$, the initial Euclidean quotient of $F_k/F_{k+1}$ is zero. Successive ratios $F_{j+1}/F_j$ have quotient one and tail $F_j/F_{j-1}$ for $j\ge3$, and $F_3/F_2=2$. The standard finite expansion is therefore $[0;\underbrace{1,\ldots,1}_{k-2},2]$, with exactly $k$ convergents including $0/1$ and the terminal ratio. For $k=2,\ldots,12$ the exact list, terminal ratio, and length-to-bound ratio are recorded. The comparison bound is the frozen theorem $(\mathrm{convergents}\ x).\mathrm{length}\le2\operatorname{Nat.log}(2,x.\mathrm{den})+1$ on rational $x$. [Frozen declaration index](https://github.com/the-omega-institute/trureturing/blob/1549f86b82c5c0f472980f839c8ee8a737d2e2a1/Golden/Frozen/state/D5/S1/Depth/ContinuedFractions/FiniteRationalConvergentsLength.lean.json)

## Rodrigues–Cayley composition, half-turns, and Taylor norms

Use column vectors in $\mathbb R^3$, a right-handed cross product and $Xv=\sigma\times v$. For each $\sigma\in\mathbb R^3$, write $u=\|\sigma\|^2$. Since $X^2=\sigma\sigma^\top-uI$, $X\sigma=0$, and $\det(I-X)=1+u>0$, multiplying by $I-X$ yields
\[
R(\sigma)=(I-X)^{-1}(I+X)
=\frac{(1-u)I+2X+2\sigma\sigma^\top}{1+u}.
\]
The skew-transpose relation and commutation of $I\pm X$ give $R^\top R=I$, and $\det(I+X)=\det(I-X)$ gives $\det R=1$.

For a real quaternion $(d,v)\ne(0,0)$, conjugation on vector quaternions has numerator $(d^2-v\cdot v)I+2d[v]_\times+2vv^\top$ and denominator $d^2+v\cdot v$. This follows by applying the product $(d,v)(e,w)=(de-v\cdot w,dw+ev+v\times w)$ twice and dividing by the squared norm. Thus $(1,a)(1,b)$ has scalar part $d=1-a\cdot b$ and vector part $v=a+b+a\times b$. For $d\ne0$, rescaling yields
\[
R(a)R(b)=R\!\left(\frac{a+b+a\times b}{1-a\cdot b}\right).
\]
The cross-product sign is **$+1$**. SymPy verifies the cleared matrix identity in six real variables and checks that the opposite sign fails as a polynomial identity. Three non-commuting rational pairs test both signs and both product orders. One witness has negative $d$. The rational formulas preserve rational entries when the inputs are rational and the stated denominators are nonzero. [Solà, *Quaternion kinematics for the error-state Kalman filter*](https://arxiv.org/abs/1711.02508)

For every $n\ne0$ in $\mathbb R^3$, the product of $(1,n)$ with $(1,n/\|n\|^2)$ has scalar zero and vector $\left(1+1/\|n\|^2\right)n$. Consequently
\[
R(n)R(n/\|n\|^2)=R_\pi(n)=2nn^\top/\|n\|^2-I.
\]
Its eigenvalues are $1$ along $n$ and $-1,-1$ on $n^\perp$. It is symmetric, squares to $I$, has determinant $1$ and trace $-1$, and satisfies $\det(R_\pi+I)=0$. The rational half-turn matrices for the four integer axes are saved.

For $k\ge1$ let $T_k(X)=\sum_{j=0}^k X^j/j!$. If $\sigma\ne0$, its restriction to $\sigma^\perp$ is $A_k(u)I+B_k(u)X$ where
\[
 A_k(u)=\sum_{2j\le k}\frac{(-u)^j}{(2j)!},
 \qquad B_k(u)=\sum_{2j+1\le k}\frac{(-u)^j}{(2j+1)!}.
\]
Here $X^2=-uI$ on that plane and $X^\top=-X$. The cross term in $T_k^\top T_k$ cancels, giving $M_k=A_k^2+uB_k^2$ on the plane and the identity along the axis. This also gives $M_k(u)=|\sum_{j=0}^k(i\sqrt{u})^j/j!|^2$ for real $u\ge0$, with $T_k(0)=I$ and $M_k(0)=1$. Thus $v^\top T_k^\top T_kv=M_k(u)\|v\|^2$ for each real $v$ perpendicular to $\sigma$, including $\sigma=0$. SymPy verifies the full symbolic matrix decomposition for $k=1,\ldots,4$. [Higham, *Functions of Matrices*](https://api.crossref.org/works/10.1137/1.9780898717778)

Let $\alpha_\pm=(15\pm\sqrt{65})/2$. Both are positive. The table gives the exact polynomial via $M_k=1+(M_k-1)$ and the sign of $M_k-1$ on $u>0$. Its sign is positive off the indicated zero and negative sets. SymPy checks the real roots and both strict sign sets exactly. For $k=6$, the quadratic factor is $(u-12)^2+36$.

| $k$ | $M_k(u)-1$ | Zeros on $u>0$ | Negative set on $u>0$ | $M_k(1/2)$ |
|---:|---|---|---|---|
| 1 | $u$ | $\emptyset$ | $\emptyset$ | $3/2$ |
| 2 | $u^2/4$ | $\emptyset$ | $\emptyset$ | $17/16$ |
| 3 | $u^2(u-3)/36$ | $\{3\}$ | $(0,3)$ | $283/288$ |
| 4 | $u^3(u-8)/576$ | $\{8\}$ | $(0,8)$ | $9201/9216$ |
| 5 | $u^3(u^2-15u+40)/14400$ | $\{\alpha_-,\alpha_+\}$ | $(\alpha_-,\alpha_+)$ | $460931/460800$ |
| 6 | $u^4(u^2-24u+180)/518400$ | $\emptyset$ | $\emptyset$ | $33178273/33177600$ |

With $\sigma=(1/2,1/2,0)$, twelve repetitions multiply squared norm on the perpendicular plane by $M_k(1/2)^{12}$, since the plane is invariant and each step multiplies its squared norm by the same factor. Both the single-step and twelve-step rationals have saved enclosures at both working precisions.

## Integer jets and secant error

Let $\kappa(x)=1/(1+x^2)$ for real $x$ and set $a=1+x^2$. Formally in $\mathbb Q(x)[[\eta]]$, the inverse of $a+2x\eta+\eta^2$ has coefficients $c_0=1/a$, $c_1=-2x/a^2$ and $ac_{m+1}=-2xc_m-c_{m-1}$ for $m\ge1$. Writing $c_m=P_m/a^{m+1}$ gives
\[
P_0=1,\qquad P_1=-2x,\qquad
P_{m+1}=-2xP_m-(1+x^2)P_{m-1}\quad(m\ge1).
\]
All $P_m\in\mathbb Z[x]$, and the inverse identity holds modulo $\eta^{N+1}$ through every order $N\ge0$ by the coefficient equations. SymPy verifies through $N=10$. These rational expressions can be specialized to every real $x$ since $a>0$. The exact jets at $x=1/2$ through order eight are saved.

At $x=1$ let $t=-1+i$ and $\bar t=-1-i$. The initial values and recurrence give
\[
P_m(1)=\frac{t^{m+1}-\bar t^{m+1}}{2i}
       =2^{(m+1)/2}\sin(3\pi(m+1)/4).
\]
The two roots satisfy $t^2+2t+2=0$ and have fourth power $-4$. Equivalently, the recurrence polynomial divides $T^4+4$, so $P_{m+4}(1)=-4P_m(1)$. Its first nine values are $1,-2,2,0,-4,8,-8,0,16$. Thus $P_m(1)=0$ exactly for $m\equiv3\pmod 4$, and $c_{m+4}(1)=-c_m(1)/4$.

For $x\in\mathbb R$ and $h\in\mathbb R\setminus\{0\}$, subtraction of $\kappa'(x)=-2x/(1+x^2)^2$ from the secant slope and reduction to a common denominator gives
\[
 E(x,h)=\frac{\kappa(x+h)-\kappa(x)}h-\kappa'(x)
 =\frac{h(3x^2+2xh-1)}{(1+x^2)^2(1+(x+h)^2)}.
\]
The denominator is positive. For $x\ne0$ define $h_*=(1-3x^2)/(2x)$. The sign is $\operatorname{sgn}(hx(h-h_*))$, and for $x=0$ the sign is $-\operatorname{sgn}(h)$. For $h>0$ and $x>0$ with $3x^2\ge1$ the error is strictly positive. At negative $x$ the condition $3x^2\ge1$ alone is insufficient, as $E(-1,2)=-1/2$. The script checks the rational identity and the positive-case sign exactly with SymPy. It gives $E(1,1/4)=5/82$, and $E$ vanishes at $(1/2,1/4),(1/3,1),(1/4,13/8),(2/5,13/20)$.

## Vertex-zero cone homotopy

Let $K_n$ be the full simplex on the ordered vertices $0,\ldots,n-1$, with every subset a face. Use alternating rational cochains $C^j(K_n;\mathbb Q)$ in the bases of increasing $(j+1)$-tuples. Write $D_j$ for the coboundary $C^j\to C^{j+1}$ with deletion sign $(-1)^i$ for index $i$ starting at zero. Write $H_j:C^j\to C^{j-1}$ for evaluation on $(0,i_0,\ldots,i_{j-1})$ when the face omits $0$, with value zero otherwise. The insertion sign is $+1$ since the cone vertex occupies position zero. Deleting each pair of vertices in both orders proves $D_2D_1=0$. [Weibel, *An Introduction to Homological Algebra*](https://api.crossref.org/works/10.1017/CBO9781139644136)

For a triangle $(a,b,c)$ omitting $0$, the expansion is
\[
\begin{aligned}
(D_1H_2F)(a,b,c)&=F(0,b,c)-F(0,a,c)+F(0,a,b),\\
(H_3D_2F)(a,b,c)&=F(a,b,c)-F(0,b,c)+F(0,a,c)-F(0,a,b).
\end{aligned}
\]
For $(0,b,c)$ the first term is $F(0,b,c)$ and the second is zero. This proves $D_1H_2+H_3D_2=I$ for every $n\ge4$. A cocycle $F$ has explicit potential $H_2F$. For any $F$, the exact part $D_1H_2F$ agrees with $F$ on triangles containing $0$. The curvature-cone part $H_3D_2F$ vanishes on such triangles and has coboundary $D_2F$. Any closed cochain vanishing on those triangles has $H_2F=0$, hence vanishes everywhere by the identity. This proves uniqueness of the decomposition with the specified cone vertex and zero values for its curvature-cone part on triangles containing that vertex.

Restriction to triangles containing $0$ identifies $\ker D_2=\operatorname{im}D_1$ with $\mathbb Q^{\binom{n-1}{2}}$. Injectivity follows from the homotopy and surjectivity by extending the prescribed values to $F$ and applying $D_1H_2$. Rank-nullity gives $\operatorname{rank}D_2=\binom{n}{3}-\binom{n-1}{2}=\binom{n-1}{3}$. In particular $\beta_2=0$. The exact matrices give ranks $(3,1)$, $(6,4)$ and $(10,10)$ at $n=4,5,6$ respectively. The saved witnesses on $K_4$ and $K_5$ provide rational nonzero cocycles and non-closed cochains with their potentials and curvature-cone parts.
