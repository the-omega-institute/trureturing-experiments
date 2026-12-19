# Five- and six-eigenvalue bounds for flat Gram negativity

Let $C\succeq0$ be real symmetric on $\mathbb R^5\otimes\mathbb R^5$, with
$\langle x\otimes y,C(x\otimes y)\rangle=\|x\|^2\|y\|^2$ for all real inputs.
Let $\lambda_1\ge\cdots\ge\lambda_{25}$ be its raw eigenvalues and
$p_j=\sum_{i=1}^j\lambda_i$. The product-coordinate diagonal gives trace
25. By the frozen identity $C^\Gamma=2I-C$, the normalized negativity is
$\mathcal N(C/25)=25^{-1}\sum_i(\lambda_i-2)_+$. On the PPT subclass it is zero.
The estimates below treat the full positive semidefinite real product-flat
class. [Frozen identity](https://github.com/the-omega-institute/trureturing/blob/a8c5977ed0e9c4e9c0c22905e766f97bb4b060a0/D5/S3/Quantum/Entanglement/AbsolutePPT/RealProductFlatTranspose.lean#L101)

The universal bounds are
$$
\lambda_5\le23/6,\qquad p_5\le1949/100,\qquad
p_6\le(1001+60\sqrt2)/50,\qquad
\mathcal N(C/25)\le(401+60\sqrt2)/1250.
$$
The final constant is about $0.38868$, improving the earlier $1417/3600$.
The fifth- and sixth-prefix arguments also give sufficient conditions
for negativity at most $9/25$ in the respective cases.

## Fifth eigenvalue

Take $G=C^{1/2}$ and write $M_w$ for $G^Tw$ reshaped into a $5\times5$
matrix in product coordinates. A unit $w$ gives a contraction $M_w$ because
$x^TM_wy=\langle w,G(x\otimes y)\rangle$ and
$\|G(x\otimes y)\|=\|x\|\|y\|$. For an orthonormal pair $w,w'$, Bessel's
inequality gives $(x^TM_wy)^2+(x^TM_{w'}y)^2\le1$ on unit $x,y$.
The energy of a slice is $\|M_w\|_{\rm F}^2=\langle w,Cw\rangle$.

Let $E_j$ be spanned by the first $j$ members of a decreasing orthonormal
eigenbasis. On the unit circle in $E_2$ the determinant of $M_w$ is
continuous and odd, so some unit $w\in E_2$ has a singular slice. Every
unit direction in $E_5$ has slice energy at least $\lambda_5$. Suppose
$\lambda_5>23/6$ and align $M_w$ by independent orthogonal input changes
to $D=\operatorname{diag}(d_1,d_2,d_3,d_4,0)$, with $0\le d_i\le1$.
On the first four coordinates $W$ we then have
$$
\sum_{i=1}^4(1-d_i^2)\le1/6,\qquad d_i\ge\sqrt{5/6}.
$$
Apply the existing four-parameter skew-rank theorem to the skew part of
$M_{w'}$ on $E_5\cap w^\perp$. It gives a unit $w'$ there with
$B=M_{w'}=S+K$, $S^T=S$, $K^T=-K$, and $\operatorname{rank} K\le2$.
Both $S$ and $K$ are contractions as averages of contractions with
appropriate signs. Thus $\|K\|_{\rm F}^2\le2$.
[SkewFiveRankTwo.lean](https://github.com/the-omega-institute/trureturing/blob/571a15afc29a74f587b99b2522bb64eb71c8e0f6/D5/S3/LinearAlgebra/Matrix/SkewFiveRankTwo.lean#L251)

Let $r=1/\sqrt6$. For unit $x\in W$, Bessel with equal inputs yields
$|x^TSx|^2\le1-(x^TDx)^2\le r^2$. On an orthonormal eigenbasis of the
compression $S_W$, sum the bound
$|x^TSx|^2\le2(1-x^TDx)$ to get
$$
\|S_W\|_{\rm F}^2\le2\sum_i(1-d_i)
\le\frac{2r^2}{1+\sqrt{1-r^2}}
=2(1-\sqrt{5/6})\le7/40 .
$$

Write $e$ for the fifth unit vector, $c=|e^TSe|\le1$, and $b=\|P_WSe\|$.
Choose unit $x\in W$ with $x^TSe=b$. Evaluate the equal-input Bessel bound at
$v_\pm=(x\pm\sqrt r\,e)/\sqrt{1+r}$. Averaging and keeping the squared
off-diagonal term gives
$$
4rb^2\le(1+r)^2-(x^TDx)^2\le2r(1+r).
$$
The compression of the positive semidefinite matrix $I-\eta S$ to
$\operatorname{span}(x,e)$, where $\eta=\pm1$ satisfies $\eta e^TSe=c$,
has nonnegative determinant. Hence $b^2\le(1+r)(1-c)$.
For $c\le1/2$, the first bound gives $2b^2+c^2\le5/4+r$. For
$1/2\le c\le1$, the second gives the same result because
$$
5/4+r-2(1+r)(1-c)-c^2=(c-1/2)(3/2+2r-c)\ge0.
$$
By Frobenius orthogonality of $S$ and $K$,
$$
\|B\|_{\rm F}^2\le2+7/40+5/4+r\le2+7/40+5/4+49/120=23/6.
$$
The rational bounds $73/80\le\sqrt{5/6}$ and $r\le49/120$ follow by
squaring. This contradicts $\lambda_5>23/6$ because $w'\in E_5$.

The existing leading bounds are $\lambda_1\le5$, $\lambda_2\le4$, and
$\lambda_5\le4-2\sqrt{\lambda_1-4}$ when $\lambda_1\ge4$.
If $\lambda_1\le4$, then $p_5\le16+23/6$. Otherwise put
$s=\sqrt{\lambda_1-4}\in[0,1]$. We get
$$
p_5\le20+s^2-\max(1/6,2s)\le20-1/6+1/144=2857/144.
$$
The bounding expression increases up to $s=1/12$ and decreases from
there to $s=1$.
[RealFiveByFiveLeadingSpectrum.lean](https://github.com/the-omega-institute/trureturing/blob/571a15afc29a74f587b99b2522bb64eb71c8e0f6/D5/S3/Quantum/Information/GramGeometry/RealFiveByFiveLeadingSpectrum.lean#L707)

### Five-eigenvalue subcase

Suppose some unit top eigendirection $w$ has a slice whose five singular
values are equal. Include $w$ in the chosen eigenbasis and align its
slice to $D=tI$, $0<t\le1$, so $\lambda_1=5t^2$. Choose
$w'\in E_5\cap w^\perp$ with skew rank at most two as above.
Since $\langle M_w,M_{w'}\rangle_{\rm F}=\langle w,Cw'\rangle=0$,
the symmetric part $S$ has trace zero. Equal-input Bessel now gives
$\|S\|_{\rm op}\le d=\sqrt{1-t^2}$. The sum of positive eigenvalues
equals the sum of absolute negative ones. At least one sign set has at
most two members, so the common sum is at most $2d$, yielding
$\|S\|_{\rm F}^2\le4d^2$. Thus $\lambda_5\le2+4(1-t^2)$ and
$p_5\le5t^2+12+2+4(1-t^2)=18+t^2\le19$.

## Sixth prefix

Let $P$ project onto $E_6$ and set $R=(I-P)C(I-P)$.
The existing $p_6\le22$ and $p_7\le23$ give
$\epsilon=22-p_6\ge0$, $\operatorname{tr}R=3+\epsilon$, and
$\|R\|_{\rm op}=\lambda_7\le1+\epsilon$. Apply the existing $(3,5,6)$
product-zero obstruction to $P(x\otimes y)$ on any three-plane in the
left factor. Iterating in orthogonal left complements gives three unit
products $u_i\otimes v_i\in\ker P$ with the $u_i$ orthonormal.
The obstruction on any right three-plane follows by swapping inputs.
For each unit product $z\in\ker P$, flatness gives
$\langle z,Rz\rangle=1$.
[HopfStiefelLowDimensions.lean](https://github.com/the-omega-institute/trureturing/blob/571a15afc29a74f587b99b2522bb64eb71c8e0f6/D5/S3/Topology/Antipodal/HopfStiefelLowDimensions.lean#L534)
[RealFiveByFiveTailSpectrum.lean](https://github.com/the-omega-institute/trureturing/blob/571a15afc29a74f587b99b2522bb64eb71c8e0f6/D5/S3/Quantum/Information/GramGeometry/RealFiveByFiveTailSpectrum.lean#L334)

Let $L=\operatorname{span}\{u_i\otimes v_i\}_{i=1}^3$. Since these form
an orthonormal basis of $L$, the trace of the compression of $R$ to $L$
is three. Its positive semidefinite compression to $L^\perp$ has trace
$\epsilon$ and operator norm at most $\epsilon$.

There is a right three-plane $T$ with $\|P_Tv_i\|^2\le1/3$ for each
$i$. If the right factors span at most two dimensions, choose $T$
orthogonal to their span. Otherwise they span a three-plane $V$. With
$M:\mathbb R^3\to V$ the column map with columns $v_i$, the matrix
$H=M^TM$ is positive definite with trace three. The mean of
$a^TH^{-1}a$ over the eight sign vectors $a\in\{\pm1\}^3$ equals
$\operatorname{tr}H^{-1}\ge3$ by Cauchy-Schwarz on the eigenvalues.
Choose $a$ with $a^TH^{-1}a\ge3$. Then
$w=MH^{-1}a/\sqrt{a^TH^{-1}a}$ is unit and
$|\langle w,v_i\rangle|^2\le1/3$. Take $T=V^\perp\oplus\mathbb R w$.

Apply the obstruction on $T$ to get a unit product $z=x\otimes y\in\ker P$
with $y\in T$. Orthogonality of the $u_i$ implies
$$
q=\|P_Lz\|^2=\sum_i|\langle x,u_i\rangle|^2|\langle y,v_i\rangle|^2\le1/3.
$$
Decompose $z$ over $L$ and $L^\perp$. The triangle inequality under
$R^{1/2}$ and the two operator norm bounds give
$$
1\le\sqrt{(1+\epsilon)q}+\sqrt{\epsilon(1-q)}
\le\sqrt{(1+\epsilon)/3}+\sqrt{2\epsilon/3}.
$$
For fixed $\epsilon\ge0$, the expression in $q$ increases up to
$q=(1+\epsilon)/(1+2\epsilon)>1/2$, by differentiation on the open
interval and continuity at the endpoints. The last expression increases
strictly in $\epsilon$. At $\epsilon=(\sqrt6-2)^2=10-4\sqrt6$,
we have $\sqrt{1+\epsilon}=2\sqrt2-\sqrt3$, so the last expression
equals one. Thus $p_6\le12+4\sqrt6$.

### Six-eigenvalue subcase

If the three product zeros can be chosen with their right factors spanning
at most two dimensions, the orthogonal right three-plane gives $q=0$.
Then $1\le\sqrt{\epsilon}$ and $p_6\le21$. The same condition works
with the two local factors interchanged. It holds, for example, when $E_6$
is contained in $\mathbb R^5\otimes y^\perp$ for some unit $y$, since
every product $u\otimes y$ is then in $\ker P$.

## Joint prefix bounds

Write $R_j$ for the compression of $C$ to $E_j^\perp$, extended by zero on $E_j$. Its largest eigenvalue is $\lambda_{j+1}$. Every unit product $z\in E_j^\perp$ satisfies $z^{\mathsf T}R_jz=1$.

### Fifth prefix

Set $\delta=4-\lambda_2\ge0$. If $\delta\ge1/6$, the earlier fifth-eigenvalue bound gives
$$
p_5\le \lambda_1+3(4-\delta)+23/6\le\lambda_1+46/3.
$$
For $\delta\le1/6$, use the same singular slice in $E_2$ and symmetric plus rank-two skew slice in $E_5$ as in the fifth-eigenvalue argument. In the aligned frame write $D=\operatorname{diag}(d_1,d_2,d_3,d_4,0)$ for the first slice, $S$ for the symmetric part of the second slice, $W$ for the first four coordinates, and $e$ for the last unit vector. The estimate on the energy of the first slice gives $\sum_i(1-d_i^2)\le\delta$ and every $d_i\ge\sqrt{5/6}>1/2$. Equal-input Bessel in an orthonormal eigenbasis of $S$ compressed to $W$ gives
$$
\|S_W\|_{\rm F}^2\le 2\sum_i(1-d_i)\le (4/3)\delta .
$$
Choose a unit $x\in W$ along $P_WS e$ when this vector is nonzero. Put $b=x^{\mathsf T}Se=\|P_WS e\|$, $a=x^{\mathsf T}Sx$, $d=x^{\mathsf T}Dx$ and $c=|e^{\mathsf T}Se|$. The same Bessel bound gives $a^2\le 1-d^2\le\delta$. For $r>0$ with $r\ge\sqrt{\delta}$, average the two Bessel tests at $x\pm\sqrt r\,e$. This gives $4rb^2\le (1+r)^2-d^2\le 2r(1+r)$. The determinant of the compression of $I-\operatorname{sign}(e^{\mathsf T}Se)S$ to $\operatorname{span}(x,e)$ gives $b^2\le(1+r)(1-c)$. At zero take either sign. For $0\le c\le 1/2$, the first estimate gives $2b^2+c^2\le5/4+r$. For $1/2\le c\le1$, the second estimate gives the same bound because $(c-1/2)(3/2+2r-c)\ge0$. Letting $r$ tend down to $\sqrt\delta$ covers $\delta=0$ as well.

The second slice has squared skew norm at most two. Adding the three estimates yields $\lambda_5\le13/4+\sqrt\delta+(4/3)\delta$. Thus
$$
p_5\le\lambda_1+12+13/4+\sqrt{\delta}-(5/3)\delta
\le\lambda_1+77/5.
$$
The last inequality follows by completing the square and also holds in the case $\delta\ge1/6$. If $\lambda_1\le4$, this gives $p_5\le97/5$. Otherwise write $s=\sqrt{\lambda_1-4}\in[0,1]$. The frozen fifth-eigenvalue estimate gives $p_5\le20+s^2-2s$, and the new estimate gives $p_5\le97/5+s^2$. The first bound decreases and the second increases on $[0,1]$. They agree at $s=3/10$, so $p_5\le1949/100$.

### Seventh prefix near the sixth endpoint

Put $\epsilon=22-p_6$ and $\eta=23-p_7$. The tail bounds give $\epsilon,\eta\ge0$, $\operatorname{tr}R_7=2+\eta$ and $\lambda_7=1+\epsilon-\eta$. Assume $\epsilon\le 1/3$, so $\lambda_8\le\lambda_7\le4/3$.

The $(4,5,7)$ product-zero obstruction gives a unit product in $E_7^\perp$ with its left factor in any prescribed four-plane. Applying it twice gives $z_i=u_i\otimes v_i$, $i=1,2$, with $u_1,u_2$ orthonormal. The obstruction also holds for four-planes in the right factor by exchanging the inputs. Let $L=\operatorname{span}\{z_1,z_2\}$. In this orthonormal basis the compression of $R_7$ to $L$ has diagonal entries one and off-diagonal entry $h$, where $1+|h|\le\lambda_8$. Its compression to $L^\perp$ is positive semidefinite of trace $\eta$. [Frozen product-zero obstructions](https://github.com/the-omega-institute/trureturing/blob/571a15afc29a74f587b99b2522bb64eb71c8e0f6/D5/S3/Topology/Antipodal/HopfStiefelLowDimensions.lean#L534)

Change the sign of $v_2$ if necessary to arrange $t=\langle v_1,v_2\rangle\ge0$, and use the corresponding $h$.

- If $t\ge1/2$, find a unit product $z=x\otimes y$ in $E_7^\perp$ with $y\in v_1^\perp$. Its projection onto $L$ uses only the second basis vector, with squared coefficient at most $1-t^2\le3/4$.
- If $t<1/2$, choose $\sigma\in\{-1,1\}$ with $\sigma h=-|h|$, and take the product zero in the left four-plane $\langle x,u_2\rangle=\sigma\langle x,u_1\rangle$. Put $a=\langle x,u_1\rangle$ and $c_i=\langle y,v_i\rangle$. The projected quadratic value is $a^2(c_1^2+c_2^2-2|h|c_1c_2)$. Here $a^2\le1/2$. The quadratic form in $y$, divided by two, has eigenvalues $(1+t)(1-|h|)/2$ and $(1-t)(1+|h|)/2$ on $v_1+v_2$ and $v_1-v_2$, and vanishes on the orthogonal complement. Since $|h|\le1/3$, its norm is at most $3/4$.

In either case there is a unit product zero $z$ with $p=P_Lz$ and $p^{\mathsf T}R_7p\le3/4$. Writing $q=\|p\|^2$, we also have $p^{\mathsf T}R_7p\le (4/3)q$. The triangle inequality under $R_7^{1/2}$ gives
$$
1\le \sqrt{\min\{3/4,(4/3)q\}}+\sqrt{\eta(1-q)}.
$$
If $\eta\le1/25$, the right side is at most its counterpart with $\eta=1/25$. That function increases on $[0,9/16]$ and decreases on $[9/16,1]$. On the first interval this follows from $(4/3)(1-q)\ge q/25$. Its maximum is $\sqrt3/2+\sqrt7/20<13/15+2/15=1$. Therefore $p_7<23-1/25$ whenever $p_6\ge65/3$.

If $p_7=23$, the same product-zero construction controls the endpoint without assuming $\epsilon\le1/3$. The compression to $L^\perp$ has trace zero and $R_7^{1/2}$ vanishes there. If $\lambda_8<2$, then $|h|<1$. The right-hyperplane case gives projected quadratic value at most $3/4$, and in the left-hyperplane case the two displayed eigenvalues are strictly below one. Both contradict flatness of the unit product zero. Thus $\lambda_8\ge2$. Since $\operatorname{tr}R_7=2$, we have $\lambda_8=2$ and $\lambda_9=\cdots=\lambda_{25}=0$. It follows that $p_6=23-\lambda_7\le21$.

### Sixth prefix using the seventh-prefix gap

Take the same three orthonormal product zeros for $E_6$ and the extra product zero $z$ from the sixth-prefix proof. Use $L$ for their three-dimensional span and $q=\|P_Lz\|^2\le1/3$ for the extra product's squared projection. The compression of $R_6$ to $L^\perp$ has trace $\epsilon$.

Continue with $\epsilon\le 1/3$. By the seventh-prefix gap, $\lambda_7\le M_0=24/25+\epsilon$. Set $A=\|P_LR_6z\|$ and $B=\|P_{L^\perp}R_6z\|$. Since $R_6^2\preceq\lambda_7 R_6$, we have $A^2+B^2\le M_0$. Moreover $B^2\le\epsilon$. Indeed, $\|R_6^{1/2}z\|=1$, and the squared operator norm of $P_{L^\perp}R_6^{1/2}$ is the norm of the positive compression, bounded by its trace.

Taking the inner product with $z$ shows
$$
1\le\sqrt{q}\,A+\sqrt{1-q}\,B
\le\sqrt{q(M_0-B^2)}+\sqrt{1-q}\,B .
$$
The last expression increases for $B^2\le(1-q)M_0$, which includes the allowed interval $B^2\le \epsilon$. Substituting $B=\sqrt{\epsilon}$ gives $\sqrt{(24/25)q}+\sqrt{\epsilon(1-q)}$. This increases for $0\le q\le1/3$ because $(24/25)(1-q)\ge\epsilon q$. Hence
$$
1\le 2\sqrt2/5+\sqrt{2\epsilon/3},
\qquad
\epsilon\ge (99-60\sqrt2)/50.
$$
The lower bound on $\epsilon$ is smaller than $1/3$, so the case $\epsilon>1/3$ satisfies it as well. Thus $p_6\le(1001+60\sqrt2)/50$.

## Negativity and remaining obligations

Let $k$ count eigenvalues strictly greater than two. The raw negative mass is $p_k-2k$. The leading bounds give at most nine for $k\le4$. The bound $p_7\le23$ gives nine for $k=7$, and trace and positivity give at most nine for $k\ge8$. The joint bounds give $949/100$ and $(401+60\sqrt2)/50$ for $k=5$ and $k=6$. The sixth case gives the largest upper bound. Dividing by 25 and using the octonion lower witness places the maximum normalized negativity in
$$
[9/25,(401+60\sqrt2)/1250].
$$
Universal $p_5\le19$ and $p_6\le21$ remain sufficient for the proposed sharp cap, and each already holds in the stated subcase. The arithmetic replay checks the threshold comparisons and radical bounds in these arguments.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-gram-negativity.py
~~~
