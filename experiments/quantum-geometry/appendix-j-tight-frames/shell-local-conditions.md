# Local square classes of the seven-slot norm shell

Supports Appendix J.3.2, proof of `prop-seven-slot-adelic-shell`: the finite list of primes $17\le p\le110000$, the nodes and weights at $3,5,11,13$, the smooth $7$-adic solution, the Smith factors at $2$, and the densities quoted after the proof.

## Setting

$Q=\operatorname{diag}(1,7,7)$. For $n\in\mathbb Q_p^\times$ let $V_n(\mathbb Q_p)$ be the set of $3\times7$ matrices $U=(u_1,\dots,u_7)$ over $\mathbb Q_p$ with
$$u_i^{\mathsf T}Qu_i=n\quad(1\le i\le7),\qquad UU^{\mathsf T}=\tfrac{7n}3Q^{-1}.$$
Replacing $U$ by $\lambda U$ replaces $n$ by $\lambda^2n$. For odd $p\ne7$ the form $Q$ has unit coefficients, so it is isotropic over $\mathbb Q_p$ and is, up to a scalar and a change of basis, $XZ-Y^2$. Its null lines are spanned by $v(t)=(1,t,t^2)$ and $(0,0,1)$.

**Lemma 1 (differentials).** Let $k$ be a field of characteristic not $2$, let $B$ be a nondegenerate symmetric bilinear form on $k^3$, and let $u_1,\dots,u_m\in k^3$ be nonzero $B$-null vectors that lie on at least three distinct lines. Then the $m$ differentials of $u_i^{\mathsf T}Bu_i$ and the six differentials of the entries of $UU^{\mathsf T}$ satisfy exactly one linear relation, the one that comes from $\operatorname{tr}(BUU^{\mathsf T})=\sum_iu_i^{\mathsf T}Bu_i$.

*Proof.* A relation is a pair $((c_i),A)$ with $A$ symmetric and $\sum_ic_i\,du_i^{\mathsf T}Bu_i+\sum_idu_i^{\mathsf T}Au_i=0$ for all $du_i$, that is $(c_iB+A)u_i=0$ for each $i$. So every $u_i$ is an eigenvector of $K=B^{-1}A$, which is self-adjoint for $B$. Two distinct null lines of a nondegenerate ternary form are not orthogonal, since a totally isotropic plane does not exist. Eigenvectors of $K$ for different eigenvalues are orthogonal, hence all eigenvalues $-c_i$ coincide. Three distinct null lines span $k^3$ (a line meets a conic in at most two points), so $K$ is scalar. $\square$

For seven columns the $13$ equations therefore have a Jacobian of rank $12$ at such a point, and for six columns the $12$ equations have rank $11$.

## 1. Primes $p\ge17$

Let $t_1,\dots,t_7\in\mathbb F_p$ be distinct and $F(T)=\prod_i(T-t_i)$. Suppose some $s\ne t_i$ makes all seven $(s-t_i)/F'(t_i)$ lie in one square class of $\mathbb F_p^\times$. Multiply them by one scalar so that they become squares $h_i^2$. Lagrange interpolation gives $\sum_it_i^j/F'(t_i)=0$ for $0\le j\le5$, so $\sum_ih_i^2t_i^j=0$ for $0\le j\le4$. The columns $h_iv(t_i)$ are null vectors and all entries of their row Gram matrix vanish. By Lemma 1 the point is smooth. For $n\in\mathbb Q_p^\times$ choose $k\ge0$ with $n'=p^{2k}n\in p\mathbb Z_p$. Hensel's lemma lifts the residue point to $V_{n'}(\mathbb Z_p)$ and division by $p^k$ gives a point of $V_n(\mathbb Q_p)$.

*Large primes.* Take $t_i=0,\dots,6$ and let $\chi$ be the quadratic character. Expand $\sum_{s\in\mathbb F_p}\prod_i\bigl(1+\chi(F'(t_i)(s-t_i))\bigr)$. The empty subset gives $p$, and a subset with $j\ge1$ elements gives a character sum of a polynomial with $j$ distinct roots, of absolute value at most $(j-1)\sqrt p$. Since $\sum_{j\ge1}\binom7j(j-1)=448-127=321$, the sum is at least $p-321\sqrt p$. The seven terms $s=t_i$ contribute at most $7\cdot128=896$. Every other nonzero term equals $128$ and gives an admissible $s$. So there are at least $(p-321\sqrt p-896)/128$ of them, and this is positive for $p>110000$.

*Finite list.* For each of the $10447$ primes $17\le p\le110000$ the program finds an admissible $s$ for the nodes $0,\dots,6$ or for one of the $15$ sets $\{0,1,2\}\cup C$ with $C\subset\{3,\dots,8\}$, $|C|=4$. The nodes $0,\dots,6$ fail only at the $24$ primes printed by the program, the largest being $307$.

## 2. The primes $3,5,11,13$

Here the solution is built over $\mathbb Q_p$ itself. If null columns with zero row Gram matrix lie on at least three distinct lines, Lemma 1 and the inverse function theorem show that every right-hand side close enough to zero that satisfies the trace relation is attained nearby. Scaling $n$ by $p^{2k}$ makes it as small as needed.

* $p=3$: nodes $0,1,2,4,7,9$ and weights $1/F'(t)$, where $F'(t)=-504,144,-140,360,-1260,5040$. The $3$-adic valuations are even. The first five unit parts are $1\bmod3$ and the last is $2\bmod3$. So five weights are squares and the sixth is minus a square. As $-2$ is a square in $\mathbb Q_3$, $-1=1^2+(\sqrt{-2})^2$ splits the sixth weight into two nonzero squares. The six nodes give seven columns.
* $p=11$: nodes $0,1,2,3,4,6$ and weights $9F'(0)/F'(t)\equiv9,3,4,5,5,7\pmod{11}$. The first five are squares and $7\equiv3+4$ is a sum of two nonzero squares: take one square equal to $3$; the rest is $\equiv4$. Again there are seven columns, and $\sum_i w_it_i^j=0$ for $0\le j\le4$ holds with six nodes.
* $p=5,13$: here $i^2=-1$ has a solution. Take three distinct null vectors $v_1,v_2,v_3$ and the six columns $v_j,iv_j$. Their row Gram matrix is zero and the rank of the differentials is $11$. Choose $w$ with $w^{\mathsf T}Qw=n$, put the seventh column equal to $p^kw$, and ask for six columns of squared length $p^{2k}n$ with row Gram matrix $\frac{7p^{2k}n}3Q^{-1}-p^{2k}ww^{\mathsf T}$. The trace relation holds because $7p^{2k}n-p^{2k}n=6p^{2k}n$. For large $k$ the target is close to zero and is attained. Divide by $p^k$.

So $V_n(\mathbb Q_p)\ne\varnothing$ for every odd $p\ne7$ and every $n\in\mathbb Q_p^\times$.

## 3. The prime $7$

*Only squares.* Scale $U$ to be integral and primitive. If $49\mid n$, then $7\mid x_i$, and $y_i^2+z_i^2\equiv0\pmod7$ forces $7\mid y_i,z_i$ because $-1$ is not a square modulo $7$; this contradicts primitivity. If $v_7(n)=1$, all $x_i$ are divisible by $7$ and all $y_i+iz_i$ have the same nonzero norm in $\mathbb F_{49}$. Divide by the first one. The seven quotients have norm one, so their squares $\zeta_i$ satisfy $\zeta_i^4=1$, because the norm-one group has order $8$. The row relations give $\sum_i\zeta_i=0$, which is possible with seven terms from $\{\pm1,\pm i\}$ in $\mathbb F_{49}$ only if all are equal. Hence the plane columns are collinear modulo $7$, all $s_i=y_1z_i-z_1y_i$ are divisible by $7$, and $49$ divides $\sum_is_i^2=\frac n3(y_1^2+z_1^2)$, which has valuation $1$. So $n$ is a unit up to squares and $n\equiv x_i^2\pmod7$.

*All squares.* It is enough to solve $n=1$. Let $y_i,z_i\in\mathbb Z_7$ be variables and let $x_i\equiv1\pmod7$ be the square root of $1-7(y_i^2+z_i^2)$. The remaining conditions are
$$\sum y_i^2=\sum z_i^2=\tfrac13,\quad\sum y_iz_i=0,\quad\sum x_iy_i=\sum x_iz_i=0,$$
since $\sum x_i^2=7-7\cdot\frac23=\frac73$ follows. Modulo $7$ take
$$y=(1,3,3,0,0,0,0),\qquad z=(0,0,0,1,3,3,0).$$
Both rows have sum $7$ and squared length $19\equiv\frac13$, and they are orthogonal. Modulo $7$ the $x_i$ are constant, and the gradients $(2y,0),(0,2z),(z,y),(e,0),(0,e)$ with $e=(1,\dots,1)$ are independent because $y,z,e$ are. Hensel's lemma gives a solution with nine free parameters.

## 4. The prime $2$

Let $P$ be a $7\times7$ symmetric idempotent over $\mathbb Q_2$ of rank $3$ with all diagonal entries $d=\frac37$. Let the rows of $V$ be a $\mathbb Z_2$-basis of $\operatorname{im}P\cap\mathbb Z_2^7$ and $G=VV^{\mathsf T}$, so that $P=V^{\mathsf T}G^{-1}V$. $V$ has a right inverse $J$ over $\mathbb Z_2$. Let $s_1\le s_2\le s_3=r$ be the Smith exponents of $G$.

**Proposition 2.** $2P$ is integral, and $(s_1,s_2,s_3)=(0,1,1)$ if $P$ is not integral.

*Proof.* Put $T=2^rP$ and $A=2^rG^{-1}=J^{\mathsf T}TJ$. Both are integral and nonzero modulo $2$. Let $r\ge1$. Then $T\bmod2$ is symmetric with zero diagonal, hence alternating, of rank equal to the rank of $A\bmod2$, which is at most $3$. So the rank is $2$, and $s_1<r=s_2=s_3$.

Suppose $r\ge2$. The rows of $T\bmod2$ span a two-dimensional code. For $c\in\mathbb Z_2^7$ the word $cT$ has squared length $c^{\mathsf T}T^2c=2^rc^{\mathsf T}Tc$. Here $c^{\mathsf T}Tc$ is even, so the squared length is divisible by $8$, and the number of odd coordinates is divisible by $4$. Every nonzero word therefore has weight $4$. For two basis words the pairs $10,01,11$ occur twice each among the seven positions and $00$ occurs once.

$A\bmod2$ is alternating of rank $2$. Split off a unimodular binary block over $\mathbb Z_2$: $A=A_2\perp[2^{r-s_1}w]$ with $w$ a unit and $A_2$ even with odd off-diagonal entry. The first two rows of $V$ modulo $2$ are then a basis of the code. The columns satisfy $v_j^{\mathsf T}Av_j=2^rd$. Write $v_j=(a,b,c)$ and $f(a,b)=\alpha a^2+ab\cdot(\text{unit})+\beta b^2$ for $\frac12$ of the first block.

If $r-s_1\ge2$, then $\frac12v_j^{\mathsf T}Av_j\equiv f(a,b)\pmod2$ vanishes for all four values of $(a,b)$, but the values at $10,01,11$ force $\alpha=\beta=0$ and then $f(1,1)=1$. So $s_1=r-1$.

If $r\ge3$, all entries of $G$ are divisible by $4$, so each nonzero word of the three-dimensional row code of $V$ has squared length divisible by $4$ and weight $4$. A nonzero linear functional on $\mathbb F_2^3$ thus takes the value $1$ on exactly four of the seven columns, and Fourier inversion shows that the columns run once through the nonzero vectors. The quadratic polynomial $\frac12v^{\mathsf T}Av\bmod2$ in three variables vanishes at all seven nonzero points, so its coefficients vanish, which contradicts the odd off-diagonal entry of $A_2$. If $r=2$, then $\frac12v^{\mathsf T}Av\equiv f(a,b)+c^2\pmod2$. The column with $(a,b)\equiv(0,0)$ has $c$ even, so $v_j\in2\mathbb Z_2^3$, and $A$ is an even form, so $8\mid v_j^{\mathsf T}Av_j=4d$, a contradiction. Hence $r\le1$, and for $r=1$ the exponents are $(0,1,1)$. $\square$

**Proposition 3.** $P$ is not integral.

*Proof.* Let $P$ be integral and $E=I-P$, with diagonal entries $\frac47$. $E\bmod2$ is alternating, so $v^{\mathsf T}v=v^{\mathsf T}Ev$ is even for integral $v\in\operatorname{im}E$. If all entries of $Ee_j$ were even, $\frac12Ee_j$ would be integral with squared length $\frac17$, which is odd. So each row of $E\bmod2$ is nonzero; its squared length $\frac47$ is divisible by $4$, so its weight is $4$. $E\bmod2$ is the adjacency matrix of a $4$-regular graph on seven vertices. The complement has adjacency matrix $B=J+I+E\bmod2$, with $J$ the all-ones matrix. It is $2$-regular, and $B^2=B$ since $J^2=J$, $JE=EJ=0$ modulo $2$ and $E^2=E$. A $2$-regular graph on seven vertices is a union of cycles that are not all triangles, so it contains a cycle of length at least four. Two adjacent vertices on it have no common neighbour, which contradicts $B^2=B$. $\square$

Let now $T=2P$. By Proposition 2 its row code has the pattern above with $r=1$: the squared length of $cT$ is $2c^{\mathsf T}Tc$, divisible by $4$. Let $j$ be the slot with the pair $00$. Then $w=Pe_j$ is integral with $w\cdot w=w_j=d$ a unit, and $L=\operatorname{im}P\cap\mathbb Z_2^7=\mathbb Z_2w\perp N$, where $N$ consists of the vectors with $j$-th coordinate zero, because $w\cdot x=x_j$ for $x\in L$. The row code of $T$ lies in the kernel of the $j$-th coordinate on $L\bmod2$, and both have dimension two, so it is the reduction of $N$. The Gram matrix of $N$ is $2H$ with $H$ unimodular by the exponents $(0,1,1)$, and $H$ is even because each vector of $N$ has zero or four odd coordinates.

**Proposition 4.** $V_n(\mathbb Q_2)\ne\varnothing$ if and only if $n\in3(\mathbb Q_2^\times)^2$.

*Proof.* If $U\in V_n$, the form $\frac73(\cdot)$ on the image of $P=\frac3{7n}U^{\mathsf T}QU$ is isometric to $Q/n$. On $L$ the discriminant of $\frac1d(\cdot)$ is $\det(2H)/d^2$ times squares, that is $\det H$. The discriminant of $Q/n$ is $49/n^3$, so $n$ has the square class of $\det H$. An even unimodular binary form has $\det H\equiv3$ or $7\pmod8$.

Let $\det H\equiv7$. Then $-\det H$ is a square, $H$ is hyperbolic, and $N$ has a basis $u,v$ with $u\cdot u=v\cdot v=0$, $u\cdot v=2b$, $b$ a unit. The diagonal of $P$ in the basis $w,u,v$ gives $d=w_i^2/d+u_iv_i/b$, so $u_iv_i=bd\bigl(1-(w_i/d)^2\bigr)$. For $i\ne j$ with $u_i$ even, $v_i$ is odd, because the pair $00$ occurs only at $j$. Then $w_i/d$ is odd, its square is $1\bmod8$, and $8\mid u_i$. Since $u_j=0$ and $u$ has four odd coordinates, $u\cdot u\equiv4\pmod8$, a contradiction. So $\det H\equiv3\pmod8$.

Conversely, let $s\in\mathbb Z_2$ with $s^2=-7$, take the metric $\operatorname{diag}(1,3,1)$ and the rotation $\rho=\left(\begin{smallmatrix}-1/2&-3/2\\1/2&-1/2\end{smallmatrix}\right)$ of order three of $x^2+3y^2$, acting on the first two coordinates. The seven columns $\rho^k(1,0,0)$, $\rho^k(s/3,2/3,2/3)$ ($k=0,1,2$) and $(0,0,1)$, an axis and two triangles at heights $0$ and $2/3$ as in Appendix J.3.1, `prop-klein64-seven-slot-hasse`, have norm one and frame operator $\frac73I$; the program checks this exactly in $\mathbb Q(s)$. So they solve the problem over $\mathbb Q_2$ for $n=1$ in the metric $\langle1,1,3\rangle$. This form is isotropic because $-7$ is a $2$-adic square and $-7+4+3=0$; $Q/3$ is isotropic for the same reason, and the discriminants $3$ and $49/27=3\cdot(7/9)^2$ agree up to squares. Two isotropic ternary forms of equal discriminant are isometric. So $V_3(\mathbb Q_2)\ne\varnothing$. $\square$

## 5. The criterion and its density

Over $\mathbb R$, $n>0$ is necessary and three orthonormal columns with four vertices of a regular tetrahedron show that it is enough. Almost all places have an integral point (the Lang–Weil argument is on the book page). So $V_n(\mathbb A_{\mathbb Q})\ne\varnothing$ if and only if $n>0$, $n/3\in(\mathbb Q_2^\times)^2$ and $n\in(\mathbb Q_7^\times)^2$.

The smallest admissible integer is $11$ and the smallest admissible multiple of three is $51$; $204$, $396$, $4827$ and $7884$ are admissible, $4032$ is not. A positive integer satisfies the condition at $2$ with density $\sum_{k\ge0}2^{-(2k+1)}/4=\frac16$ and the condition at $7$ with density $\sum_{k\ge0}\frac37\,7^{-2k}=\frac7{16}$. Truncate both conditions at a bounded valuation; the Chinese remainder theorem makes them independent and the tails tend to zero, so the joint density is $\frac7{96}$.

## Program

[shell-local-conditions.py](shell-local-conditions.py) uses only the Python standard library.

```sh
python3 experiments/quantum-geometry/appendix-j-tight-frames/shell-local-conditions.py
```

It searches the shifts of Section 1 for all primes up to $110000$, checks the null columns and the rank $12$ at five primes, the weights and ranks of Sections 2 and 3, the word pattern and the determinants modulo $8$ of Section 4, and the smallest members and densities of Section 5. It ends with `PASS 40 checks` after a few seconds.

First posted as discussion comments on the book repository.
