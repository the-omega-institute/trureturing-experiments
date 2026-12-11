# Sharp distance bound from the leading eigenvalue of a real flat Gram

Let $R$ be a real symmetric positive semidefinite operator on
$\mathbb R^5\otimes\mathbb R^5$ such that
$$
 (x\otimes y)^{\mathsf T}R(x\otimes y)=\|x\|^2\|y\|^2
 \quad\text{for all }x,y\in\mathbb R^5.
$$
The coordinate tests give $\operatorname{tr}R=25$. Write
$h=5-\lambda_1(R)$, where $\lambda_1$ is the largest raw eigenvalue.
A unit leading eigenvector has a Schmidt coefficient at least
$1/\sqrt5$. Testing the corresponding unit product vector against $R$
gives $1\ge\lambda_1(R)/5$, so $h\ge0$.

Let $d(R)$ be the Frobenius distance to the product rotation orbit of a
purity maximizer, with conjugation $T\mapsto(P\otimes Q)^{\mathsf T}T(P\otimes Q)$
for independent $P,Q\in SO(5)$. This orbit also equals the product
$O(5)\times O(5)$ orbit. Negating a factor of determinant $-1$ makes
its determinant $+1$ in dimension five and only changes the overall
sign of the conjugating matrix. The group $SO(5)\times SO(5)$ is compact
because it is closed and bounded in finite dimensions. Conjugation is
continuous, so its orbit is a nonempty compact set. The continuous
distance to $R$ attains a minimum there.

The sharp trace-one purity $89/625$ and the product orbit theorem
identify this orbit with the full set of real product-flat positive
semidefinite raw Grams $T$ with $\operatorname{tr}(T^2)=89$. To use the
trace-one results, apply them to $T/25$. [Sharp purity](https://github.com/the-omega-institute/trureturing/blob/2fc294605d032af9ca29333078084f7f042ada06/D5/S3/Quantum/Information/GramGeometry/FiveByFiveFlatProductPurity.lean#L451) · [Equality spectrum](https://github.com/the-omega-institute/trureturing/blob/2fc294605d032af9ca29333078084f7f042ada06/D5/S3/Quantum/Information/GramGeometry/FiveByFiveFlatProductPurity.lean#L412) · [Product rotation orbit](https://github.com/the-omega-institute/trureturing/blob/2fc294605d032af9ca29333078084f7f042ada06/D5/S3/Quantum/Information/GramGeometry/FiveByFiveMaximizerOrbit.lean#L313)

We prove
$$
 d(R)^2\ge\frac{125}{44}\bigl(5-\lambda_1(R)\bigr)^2.
$$
The inequality is strict for $h>0$, and the coefficient is optimal
even for rational positive definite inputs. Both $d$ and $h$ scale
by $1/25$ in trace-one units, with $h=1/5-\lambda_1(R/25)$ in those units.

## A linear functional on the flat differences

Write $I=I_{25}$, $F$ for the tensor swap, and
$\Omega=\sum_{i=1}^{5}e_i\otimes e_i$.
Let $I_4,F_4,\Omega_4$ be their counterparts supported on the first four
coordinates in each factor. Set
$$
 A=\Omega_4\Omega_4^{\mathsf T}-F_4,\qquad
 C=\Omega\Omega^{\mathsf T}-F-A,\qquad
 D_{ij,kl}=\varepsilon_{ijkl},
 \qquad S=I+A+C+D .
$$
Here $\varepsilon_{1234}=1$, with alternation on the first four indices
and zero whenever any index is 5. The supports of $A,C,D$ are disjoint,
with respectively $24,16,24$ entries of absolute value one. The block
decomposition below gives $S$ spectrum $5,4^{[3]},2^{[4]},0^{[17]}$.
In particular $S\succeq0$, $\operatorname{tr}(S^2)=89$, and its top
unit eigenvector is $v=\Omega/\sqrt5$.

For a symmetric matrix $X$, take the first-factor partial transpose
$(X^\Gamma)_{ij,kl}=X_{kj,il}$. It is a Frobenius-orthogonal involution.
The part fixed by $\Gamma$ is separately symmetric in the two pairs
$(i,k)$ and $(j,l)$ by symmetry of $X$. Its product quadratic
polynomial determines it by polarization in each variable. The odd
part contributes zero to that polynomial. Thus the orthogonal
projection onto the space of flat differences is
$\mathcal P(X)=(X-X^\Gamma)/2$.
In particular $A,C,D$ are odd and $S$ is product-flat.

The rank-three orthogonal projector
$$
 K=(I_4-F_4-D)/4
$$
projects onto the $-2$ eigenspace of $D$ on
$\Lambda^2\mathbb R^4$, which lies in $\ker S$.
Indeed $D$ acts on wedge pairs $(12,34),(13,24),(14,23)$
with off-diagonal coefficients $2,-2,2$, respectively, and zero
diagonal. With $F_4^\Gamma=\Omega_4\Omega_4^{\mathsf T}$ and
$F^\Gamma=\Omega\Omega^{\mathsf T}$, the projected functionals are
$$
 U=\mathcal P(vv^{\mathsf T})=(A+C)/10,\qquad
 V=\mathcal P(K)=A/8-D/4 .
$$
For each candidate target $T$, conjugate $R$ and $T$ by an inverse
product rotation carrying $T$ to $S$. Write $R'$ for the conjugated
input and $X=S-R'$. Product rotations preserve flatness, positivity,
the spectrum and Frobenius norm. The Rayleigh quotient at $v$ and
positivity on $\operatorname{ran}K$ give
$$
 h\le\langle U,X\rangle_F,\qquad
 \langle V,X\rangle_F=-\operatorname{tr}(KR')\le0 .
$$
The squared norms of the three directions give
$\langle U,V\rangle_F=3/10$ and $\|V\|_F^2=15/8$. Set
$$
 W=U-\frac4{25}V
   =\frac2{25}A+\frac1{10}C+\frac1{25}D,\qquad
 \kappa=\|W\|_F^2=\frac{44}{125}.
$$
Then $h\le\langle W,X\rangle_F\le\sqrt{\kappa}\,\|X\|_F$.
This holds at an attaining target, proving the global bound.

## Positive definite rational witnesses

For $0<t<1/2$, put
$$
 R_t=S-tW=I+aA+bC+cD,\quad
 a=1-2t/25,\quad b=1-t/10,\quad c=1-t/25 .
$$
The following mutually orthogonal subspaces exhaust the 25 coordinates.
On the first four coordinates $F_4$ acts by $+1$ on symmetric tensors
and $-1$ on skew tensors. The diagonal part of $C$ couples
$\Omega_4$ with $e_5\otimes e_5$, and its other entries act as minus
the swap on pairs involving index 5. These actions give the blocks.

| Subspace | Block of $R_t$ | Dimension |
| --- | --- | ---: |
| Symmetric tensors on the first four coordinates perpendicular to $\Omega_4$ | $1-a$ | 9 |
| Symmetric pairs with index 5 | $1-b$ | 4 |
| Skew pairs with index 5 | $1+b$ | 4 |
| $D=+2$ on $\Lambda^2\mathbb R^4$ | $1+a+2c$ | 3 |
| $D=-2$ on $\Lambda^2\mathbb R^4$ | $1+a-2c$ | 3 |
| Ordered basis $(\Omega_4/2,e_5\otimes e_5)$ | $\left(\begin{smallmatrix}1+3a&2b\\2b&1\end{smallmatrix}\right)$ | 2 |

At $t=0$ the final block has roots 5 and 0 with top coordinate vector
$(2,1)$. For $0<t<1/2$ the scalar blocks are nonnegative and at most 4.
The last block has determinant $t(14-t)/25>0$ and bottom diagonal 1.
Its upper eigenvalue exceeds 4 by the Rayleigh test at $v$, which
gives $5-\kappa t$. Its other eigenvalue is at most 1 by the Rayleigh
test at $e_5\otimes e_5$. Hence $R_t$ is flat and positive semidefinite,
and its exact leading defect is
$$
 h_t=\frac{5+6t/25-\sqrt{25-(116/25)t+(136/625)t^2}}2.
$$
Equivalently $h_t(5+6t/25-h_t)=t(44-t)/25$.
As $0\le h_t\le\kappa t$, this identity gives $h_t/t\to\kappa$.

For strictness of the global bound at $h>0$, equality would force
$X=tW$ with $t>0$ by Cauchy–Schwarz and force $v$ to attain the
top Rayleigh quotient. The block formula for $S-tW$ holds for all
real $t$. It sends $(2,1)$ to a multiple of $(2,1)$ exactly when
$a=b$, which is impossible for $t>0$. At $h=0$, equality in the
global bound holds exactly when $R$ belongs to the orbit, by attainment.

To compute the distance exactly, every orbit target $T$ satisfies
$5I-T\preceq (5I-T)^2$ and $T\preceq T^2/2$ by its eigenvalues.
Use $Sv=5v$, $SK=0$, and $v\perp\operatorname{ran}K$ to obtain
$$
 \begin{aligned}
 \langle W,S-T\rangle_F
 &=v^{\mathsf T}(5I-T)v+(4/25)\operatorname{tr}(KT)\\
 &\le\|(S-T)v\|^2+(2/25)\|(S-T)K\|_F^2
 \le\|S-T\|_F^2 .
 \end{aligned}
$$
The last inequality sums squared image norms over orthogonal inputs.
Consequently
$$
 \|R_t-T\|_F^2-\|R_t-S\|_F^2
 \ge (1-2t)\|S-T\|_F^2,
$$
so $S$ is the unique nearest matrix and $d(R_t)^2=\kappa t^2$.

Now set $\eta=t^2$ and $Y_t=\eta I+(1-\eta)R_t$.
It is flat and positive definite, with $Y_t\succeq\eta I$. All targets
are at squared distance 64 from $I$. Expanding squared distances shows
that mixing with $I$ multiplies the difference between squared
distances to any two targets by $1-\eta$. Thus $S$ is also uniquely
nearest to $Y_t$. From $\langle S-I,W\rangle_F=112/25$ we get
$$
 \begin{aligned}
 h(Y_t)&=4\eta+(1-\eta)h_t,\\
 d(Y_t)^2&=64\eta^2+(224/25)\eta(1-\eta)t+\kappa(1-\eta)^2t^2.
 \end{aligned}
$$
For $t=1/n$, integers $n\ge3$, every matrix entry is rational.
The squared distance divided by $t^2$ tends to $\kappa$, and the
defect divided by $t$ tends to $\kappa$. Hence
$d(Y_t)^2/h(Y_t)^2\to 125/44$.

## Alternating-form perturbation at fixed defect

In the raw real model above, take $G_{t,s}=S-tW-sD$ for
$0<t<1/2$ and $0\le s<1/2-t$. This replaces $c$ in the block
table by $c-s$. The odd partial-transpose parity of $D$ preserves
product-flatness. The 23 scalar eigenvalues are affine in $(t,s)$.
They lie in $[0,4]$ at the vertices $(0,0),(1/2,0),(0,1/2)$, hence
throughout the triangle. The two-dimensional block is independent
of $s$. In the orthogonal equal-norm basis
$(\Omega,\Omega_4/2-2e_5\otimes e_5)$ it is
$$
 B_t=\begin{pmatrix}5-\kappa t&3t/125\\3t/125&14t/125\end{pmatrix}.
$$
Its determinant is $t(14-t)/25>0$ and its upper-left entry exceeds 4.
Thus $G_{t,s}$ is positive semidefinite. The larger eigenvalue $L_t$
of $B_t$ is the largest eigenvalue of every $G_{t,s}$, so
$h(G_{t,s})=h_t$.

Let $P_4$ be the spectral projector of $S$ at eigenvalue 4.
The blocks give $D=2(P_4-K)$ with $P_4K=0$. For every
$T=(P\otimes Q)^{\mathsf T}S(P\otimes Q)$ with $P,Q\in SO(5)$,
put $X=S-T$. On the spectrum $\{0,2,4,5\}$ of $T$ we have
$2(4-\lambda)\le(4-\lambda)^2$ and $2\lambda\le\lambda^2$.
Using $SP_4=4P_4$ and $SK=0$ gives
$$
 \begin{aligned}
 \langle D,X\rangle_F
 &=2\operatorname{tr}\bigl(P_4(4I-T)\bigr)+2\operatorname{tr}(KT)\\
 &\le\|(4I-T)P_4\|_F^2+\|TK\|_F^2\\
 &=\|XP_4\|_F^2+\|XK\|_F^2\le\|X\|_F^2.
 \end{aligned}
$$
Together with $\langle W,X\rangle_F\le\|X\|_F^2$ above and
the nonnegativity of $t,s$, expansion gives
$$
 \|G_{t,s}-T\|_F^2-\|G_{t,s}-S\|_F^2
 \ge (1-2t-2s)\|S-T\|_F^2 .
$$
The identity rotations attain the minimum. The coefficient is positive
when $t+s<1/2$, so $S$ is the unique minimizing orbit matrix. With
$\langle W,D\rangle_F=24/25$ and $\|D\|_F^2=24$, the minimum is
$$
 d(G_{t,s})^2=\frac{44}{125}t^2+\frac{48}{25}ts+24s^2 .
$$

The characteristic equation of $B_t$ gives
$$
 h_t=\kappa t-\frac{(3t/125)^2}{L_t-14t/125}.
$$
Since $L_t\ge 5-\kappa t$ and $5-(\kappa+14/125)/2>4$,
we have $0<t(\kappa-\alpha t)<h_t<\kappa t$ for
$\alpha=9/62500$. For $u=\alpha t/\kappa\in(0,1/2)$,
$(1-u)^{-2}-1=(2u-u^2)/(1-u)^2\le8u$. Thus the unperturbed
defect-normalized squared minimum satisfies
$$
 \frac{125}{44}<\frac{d(G_{t,0})^2}{h_t^2}
 \le\frac{125}{44}+\frac{9}{968}t<\frac{125}{44}+\frac{t}{100}.
$$

At $t=1/4$, the matrices with $s=0$ and $s=1/8$ both have
$h_t=(253-\sqrt{59634})/100$. Their squared minima are $11/500$
and $457/1000$, a factor of $457/22$, with respective gap coefficients
$1/2$ and $1/4$. Since $h_t<11/125$, the perturbed ratio exceeds
$57125/968$, which is greater than $125/44+t/100$ at this $t$.

## Reconstruction on the fixed family

For the proper product conjugates of $G_{t,s}$ on the stated triangle,
write $q=\lambda_2(G)$ in descending order counting multiplicity and
$p=\operatorname{tr}(G^2)$. The smaller plane eigenvalue is at most 1
by the Rayleigh test at $e_5\otimes e_5$. The $D=+2$ block gives
$q=4-4t/25-2s>3$ with multiplicity three, and the other scalar
eigenvalues are at most 2.

The leading block gives $t^2-(44-6h)t+25h(5-h)=0$. Since $0<h<1$
and $t<1/2$, we have $44-6h-2t>0$, so
$$
 t=\frac{44-6h-\sqrt{(44-6h)^2-100h(5-h)}}2,\qquad
 s=\frac{4-4t/25-q}{2}.
$$
In terms of $h$ and $q$, the attained squared distance is
$$
 d(G)^2=\frac{196}{625}t^2+6(4-q-2t/25)^2 .
$$
The disjoint supports of $A,C,D$ also give
$$
 p=65-\frac{176}{25}t+\frac{196}{625}t^2+24(1-t/25-s)^2.
$$
At fixed $h$, the positive sign of $1-t/25-s$ gives
$$
 s=1-\frac{t}{25}-\sqrt{\frac{p-65+(176/25)t-(196/625)t^2}{24}}.
$$
At fixed $q$, substitution gives
$$
 p(t;q)=65+6(q-2)^2+\frac{24(q-2)-176}{25}t+\frac{220}{625}t^2.
$$
Its derivative is bounded above by $-128/25+220/625<0$ since
$q\le4$ and $t<1/2$. Thus any pair among $h,q,p$ recovers $t,s$
and the attained distance on this family. The pair also determines
the proper product conjugacy class since all three measurements are
conjugation invariants and each input in the family is a conjugate
of the recovered $G_{t,s}$. Conjugating by a proper product rotation
carries the unique nearest matrix $S$ to the corresponding nearest
matrix for the rotated input.

## Equal measurements with different attained distances

Let $E_{ij}$ have entries $+1$ at $(ii,jj),(jj,ii)$ and $-1$ at
$(ij,ji),(ji,ij)$, with all other entries zero. Take
$$
 H=I+bD+\sum_{i<j}w_{ij}E_{ij},\qquad c=24/25.
$$
Put $w_{i5}=c$ and use the common weight $c+\delta_r$ on each pair
of opposite edges $(12,34),(13,24),(14,23)$, respectively. Both offset
triples below sum to zero. The $E_{ij}$ and $D$ are symmetric and odd
under partial transpose, so $H$ is symmetric and product-flat.

| Matrix | $(\delta_1,\delta_2,\delta_3)$ | $b$ | Smallest eigenvalue | Attained raw $d^2$ |
| --- | --- | ---: | ---: | ---: |
| $H_1$ | $(1/100,-1/200,-1/200)$ | $38803/40000$ | $297/20000$ | $17338427/200000000$ |
| $H_2$ | $(101/10000,139/20000,-341/20000)$ | $38801/40000$ | $29/10000$ | $17818427/200000000$ |

In each case $h=4/25$, $q=78203/20000$, and $p=16890058427/200000000$.
The simple second eigenvalue places both matrices outside the fixed
family. Each of $(h,q)$ and $(h,p)$ occurs separately in the family.
The common defect fixes $t\in(227/500,91/200)$, and the family values
of $q$ and $p$ each cross the recorded values as $s$ rises from $0$
to $1/50$ within the parameter triangle.

The joint eigenbasis with $S$ starts with $\Omega$ of $H$ eigenvalue
$1+4c$. The next three vectors are the $D=+2$ skew combinations on the
opposite edge pairs with values $1+c+\delta_r+2b$. The next four
are skew pairs involving index 5 with value $1+c$. The remaining values are $1-c$,
$1-c+2\delta_r$ on the three diagonal differences, $1-w_{ij}$ on
the ten symmetric off-diagonal pairs, and $1+c+\delta_r-2b$ on
the three $D=-2$ skew combinations. The replay verifies the basis
against the matrix entries, exact positivity, and strict gaps after
ranks $1,4,8$.

For every orbit matrix $T$, let $\Pi_k(T)$ project onto its first $k$
eigenvectors for $k=1,4,8$. Then $T=\Pi_1(T)+2\Pi_4(T)+2\Pi_8(T)$.
In an ordered $H$ eigenbasis the diagonal entries of $\Pi_k(T)$ are
in $[0,1]$ and sum to $k$, so $\operatorname{tr}(H\Pi_k(T))$ is
bounded above by the sum of the first $k$ eigenvalues of $H$.
The joint basis and rank gaps make all three bounds equalities at
$T=S$, attained by $P=Q=I_5$. This argument bounds every ambient
orthogonal conjugate of $S$, so it applies in particular to the
proper product orbit. The result in raw units is
$$
 d(H)^2=p+89-2\langle H,S\rangle_F,\qquad
 \langle H,S\rangle_F=25+40c+24b .
$$
The squared distances differ by $48(b_1-b_2)=3/1250$. Thus even the
triple $(h,q,p)$ fails to determine the distance or the proper product
conjugacy class on the full real positive definite product-flat set.

The displayed eigenbasis uses $\varepsilon_{1234}=1$. Choosing
$J=\operatorname{diag}(-1,1,1,1,-1)\in SO(5)$ in both factors
preserves $I,A,C$ and sends $D$ to $-D$. Conjugating both the input
and target by $J\otimes J$ therefore gives the same result in the
opposite four-form convention.

## Exact replay

Run from the repository root.

~~~sh
python3 experiments/quantum-geometry/replay/flat-product-maximizer-distance.py
~~~

The standard-library replay checks the partial transpose projections,
the kernel projector, an exact spectral block basis, the coefficients
of the defect polynomial, and rational witnesses with certified ratio
intervals. The argument above proves attainment, global optimality of
the coefficient, and exact nearestness along the full family. The replay
also checks the alternating-form projector identities, triangle vertex
bounds, common leading block, and exact fixed-defect comparison.
It checks the family reconstruction formulas at the fixed-defect
examples, the two weighted-edge spectra and overlap certificates,
and the separate family compatibility brackets.
