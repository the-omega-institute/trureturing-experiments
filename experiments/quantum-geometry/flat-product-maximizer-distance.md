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

## Exact replay

Run from the repository root.

~~~sh
python3 experiments/quantum-geometry/replay/flat-product-maximizer-distance.py
~~~

The standard-library replay checks the partial transpose projections,
the kernel projector, an exact spectral block basis, the coefficients
of the defect polynomial, and rational witnesses with certified ratio
intervals. The argument above proves attainment, global optimality of
the coefficient, and exact nearestness along the full family.
