# Calibrating the full PPT purity bound from four real outcomes

Let \(C\) be a real symmetric positive semidefinite Gram on \(\mathbb R^5\otimes\mathbb R^5\) with trace 25 and \(C^\Gamma\succeq0\). The state is \(\rho=C/25\). Write
\[
 D=\operatorname{diag}(V),\qquad
 V=(C+C^\Gamma)/2-I,\qquad X=(C-C^\Gamma)/2 .
\]
For each coordinate pair \(i<k\) and \(j<\ell\), measure the real product ports
\((e_i+s e_k)/\sqrt2\otimes(e_j+t e_\ell)/\sqrt2\), with \(s,t=\pm1\). Denote their probabilities by \(p_{st}\). Suppose the true raw deviations satisfy \(|25p_{st}-1|\le\epsilon\) in all 400 ports.

The 400 ports fit in 25 product bases. For each local label \(r\) modulo five, use the real sum and difference on each of the pairs \(\{r-1,r+1\}\), \(\{r-2,r+2\}\) and the singleton \(e_r\). Each unordered pair appears once, and each product basis supplies four rectangles and four signed ports per rectangle. [Basis grouping in the signed phase protocol](flat-product-phase-readout.md)

## The even part from the four outcomes

Write \(p=\{i,k\}\), \(q=\{j,\ell\}\) and use the even entries \(a_{p,j}=V_{ij,kj}\), \(b_{i,q}=V_{ij,i\ell}\) and \(c_{p,q}=V_{ij,k\ell}=V_{i\ell,kj}\). Set \(m=(D_{ij}+D_{i\ell}+D_{kj}+D_{k\ell})/4\). The real readout is blind to \(X\), so expansion gives
\[
 25p_{st}-1=m+s(a_{p,j}+a_{p,\ell})/2+
                  t(b_{i,q}+b_{k,q})/2+st c_{p,q}.
\]
The four sign functions are orthogonal. Thus the sum over the four ports of the squared deviation is \(4m^2+(a_{p,j}+a_{p,\ell})^2+(b_{i,q}+b_{k,q})^2+4c_{p,q}^2\). For any five real coordinates \(z_j\), \(\sum_{j<\ell}(z_j+z_\ell)^2=3\sum_jz_j^2+(\sum_jz_j)^2\). Let \(S\) sum all squares of the \(a\) and \(b\) entries, and \(W\) sum the squares of the \(c\) entries. The squared off-diagonal even norm is \(2S+4W\). The squared deviations summed over the 400 ports are at least \(4\sum_{p,q}m^2+3S+4W\).

Let \(\Delta=(D_{ij,ij})_{i,j}\) be the diagonal defect reshaped into a five-by-five array. Let \(F\) have one row for each coordinate pair with a 1 at both members of the pair and zeros elsewhere. Then \(F^{\mathsf T}F=3I+J\), where \(J\) is the all-ones matrix. The array of rectangle means \(m\) is \(F\Delta F^{\mathsf T}/4\). Expanding the squared norm using \(F^{\mathsf T}F\) gives
\[
 4\sum_{p,q}m^2
 =\frac14\left(9\|\Delta\|_{\rm F}^2+3\|\Delta\mathbf 1\|^2+
 3\|\Delta^{\mathsf T}\mathbf 1\|^2+(\mathbf 1^{\mathsf T}\Delta\mathbf 1)^2\right).
\]
Together these estimates yield
\[
 \|V\|_{\rm F}^2
 \le \|V-D\|_{\rm F}^2+\tfrac94\|D\|_{\rm F}^2
 \le400\epsilon^2 .
\]
The constant 400 is sharp. Take \(V=\epsilon(J-I)\otimes(J-I)\) and \(X=0\). Each port has deviation \(st\epsilon\), and the 400 off-diagonal entries of \(V\) have magnitude \(\epsilon\). At \(0\le\epsilon\le1/16\) the norm bound verifies positivity of \(I+V\), whose partial transpose is identical.

## A bound using positivity of both signs

If \(M=\|X\|_{\rm op}>0\), choose a real unit vector \(z\) whose eigenvalue for \(X\) is \(M\) or \(-M\), and give \(X\) the corresponding sign so its eigenvalue on \(z\) is \(M\). For each unit real \(u\), the compression of this signed \(X\) to \(u\otimes\mathbb R^5\) is zero by alternation. Let \(v\) be the normalized projection of \(z\) to that subspace if the projection is nonzero. The remaining eigenvalues of signed \(X\) are at least \(-M\), so its Rayleigh quotient at \(v\) is at least \(M(2|\langle v,z\rangle|^2-1)\). The zero quotient bounds the squared projection of \(z\) by \(1/2\). Taking \(u\) to be each left Schmidt vector shows all squared Schmidt coefficients \(\lambda_i\) of \(z\) are at most \(1/2\). They sum to one, so \(\sum_i\lambda_i^2\le1/2\).

Reshape \(z\) into \(Z\) with row index in the first factor. Set \(u=\|ZZ^{\mathsf T}\|_{\rm F}^2=\sum_i\lambda_i^2\), \(q=\sum_{i,j}Z_{ij}^4\), and let \(h\) be the sum of the squared row populations and the squared column populations of \(Z\). Put \(P=zz^{\mathsf T}\), \(P_{\rm e}=(P+P^\Gamma)/2\), and let \(E\) be the squared deviations summed over the 400 ports. The expansion in Schmidt coordinates gives \(\|P_{\rm e}\|_{\rm F}^2=(1+u)/2\).

The pair-incidence operator \(3I+J\) has eigenvalue 3 on zero-mean sequences and 8 on constant sequences. The exact formula for \(E\) therefore weights the mutually orthogonal parts of \(V\) as follows, relative to squared Frobenius norm. The constant diagonal part drops out because \(\operatorname{tr}V=0\).

| Part | Weight in \(E\) | Squared mass of \(P_{\rm e}\) |
|---|---:|---:|
| Both indices change | \(1\) | \((1+u)/2-h+q\) |
| One index changes, zero-mean sequence | \(3/2\) | \(h-2q-(2u-h)/5\) |
| One index changes, constant sequence | \(4\) | \((2u-h)/5\) |
| Doubly centered diagonal | \(9/4\) | \(q-h/5+1/25\) |
| Row and column marginals of the centered diagonal | \(6\) | \(h/5-2/25\) |

For instance, the sum of the two single-axis masses is \(h-2q\). The constant-sequence mass follows from row and column inner products, since projecting a five-entry sequence onto its mean contributes the square of its sum divided by 5. Dividing the last column by the respective weights and summing gives the weighted Cauchy–Schwarz estimate
\[
 |z^{\mathsf T}Vz|^2\le E\left(\frac12+\frac1{225}+\frac u3-\frac{11h}{36}+\frac q9\right).
\]
For distinct rows of \(Z\), the square of their inner product is at most five times the sum of the squared entrywise products. Apply the same inequality to distinct columns and add to obtain \(2u-h\le5(h-2q)\), or \(q\le(3h-u)/5\). Each list of five populations sums to one, so \(h\ge2/5\).

## A sharper bound from the Schmidt spectrum

The weighted dual estimate can retain the almost rank-two structure of $Z$. Write $g=1-2u$ and $d=h-2/5$. The Cauchy bound gives $F\le127/225-(7/45)g-(43/180)d$, where $F$ is the coefficient of $E$. If $g\ge1/24$ or $d\ge2/75$, this gives $F\le3013/5400$ or $F\le3767/6750$, respectively. Each is below $2791/5000$.

On the remaining rectangle let $t=1-\lambda_1-\lambda_2$, with $\lambda_1\ge\lambda_2$ the largest two squared singular values. Since $u\le\lambda_1/2+\lambda_2(1-\lambda_1)\le1/4+\lambda_2/2$, we have $t\le2g\le1/12$. The two leading deficits from $1/2$ sum to $t$, and the three tail values also sum to $t$. Thus $u\le1/2-t+2t^2$, giving $g\ge2t(1-2t)$ and $t\le3g/5\le1/40$. Write $W=2ZZ^{\mathsf T}Z$ and $B=Z-W$. From their singular values,

$$
 \|B\|_{\rm F}^2=\sum_i\lambda_i(1-2\lambda_i)^2
 \le t+2t^2\le(5/9)g.
$$

Write $m_{ij}=Z_{ij}^2$ with row and column populations $r_i,c_j$. Set $\alpha_i=r_i-1/5$, $\beta_j=c_j-1/5$. Both deviation vectors sum to zero, and their squared norms sum to $d$. Each squared deviation is at most $(4/5)d$ by Cauchy on the other four entries. Hence $r_i,c_j\le7/20$. The bound $|W_{ij}|\le\sqrt{2r_i c_j}$ follows from $\|Z\|_{\rm op}\le1/\sqrt2$. Also

$$
 \sum_{ij}m_{ij}r_ic_j
 =\frac1{25}+\frac d5+\sum_{ij}m_{ij}\alpha_i\beta_j
 \le\frac1{25}+\frac{3d}{8}.
$$

For the last inequality, use $2\alpha_i\beta_j\le\alpha_i^2+\beta_j^2$ and $r_i,c_j\le7/20$. This gives $\sum m_{ij}W_{ij}^2\le A=2/25+3d/4$. The separate bound $|W_{ij}|\le(r_i+c_j)/\sqrt2\le\sqrt2/5+\sqrt d$ and $\|B\|_{\rm F}^2\le5g/9$ imply

$$
 m_{ij}\le(\sqrt2/5+\sqrt d+\sqrt{5g/9})^2\le 1/10+10d+(50/9)g.
$$

Here the last inequality uses $(x+y)^2\le (5/4)x^2+5y^2$ on the constant term and then $(a+b)^2\le2(a^2+b^2)$. Therefore $\sum m_{ij}B_{ij}^2\le v=g(a+bd+cg)$ for $a=1/18$, $b=50/9$, and $c=250/81$. The weighted triangle inequality gives $q\le(\sqrt A+\sqrt v)^2$.

To check the radical bound, put $U=2791/5000$, $A_0=2/25$, $e=19/5000$, $s=3/2-a$. Since $F=247/450-g/6-11d/36+q/9$, it suffices to bound $q$ strictly below $9(U-247/450)+(3/2)g+(11/4)d=A+v+D$, where

$$
 D=e+(s-cg)g+(2-bg)d.
$$

Both slope factors are positive. In $D^2-4Av$, the coefficients of $d$ and $d^2$ are at least $(121979/52488)g$ and $28381/11664$, respectively, by using $g\le1/24$. Its constant part is

$$
 e^2-Lg+(H-2scg)g^2+c^2g^4,\qquad
 L=17/2500,\quad H=871/810.
$$

For $g\le1/100$ the quadratic coefficient exceeds $49/50$ and $4e^2(49/50)-L^2>0$. For $1/100\le g\le1/24$ the coefficient exceeds $7/10$ and $(7/10)(1/100)>L$. The constant part is positive in either case. Consequently $D>2\sqrt{Av}$ and $F<U$ uniformly on the Schmidt-capped domain.

A rank-two tensor witnesses $F=1001/1800$. Take five planar unit vectors $v_i=(\cos\theta_i,\sin\theta_i)$ with doubled phases $(\sqrt{15}-i)/4$ twice, $(-\sqrt{15}-i)/4$ twice, and $i$ once. Their doubled phases sum to zero, so the matrix with rows $\sqrt{2/5}v_i^{\mathsf T}$ has orthonormal columns. Calling that matrix $T$, use $Z=TT^{\mathsf T}/\sqrt2$. The two squared singular values are $1/2$, all row and column populations are $1/5$, and its entry masses consist of nine copies of $2/25$, eight copies of $1/200$, and eight copies of $3/100$. Thus $u=1/2$, $h=2/5$ and $q=13/200$.

Evaluate $\pm X\preceq I+V$ on $z$ and use $E\le400\epsilon^2$. This gives

$$
 \|X\|_{\rm op}\le 1+\sqrt{5582/25}\,\epsilon .
$$

The same estimate holds when $X=0$.

## Direct use of the simultaneous port bounds

The true deviations lie in the coordinate box $|y_\alpha|\le\epsilon$, where $y_\alpha=\langle Q_\alpha,V\rangle$ for the 400 product projectors. Let $\mathcal A$ send $V$ to $(y_\alpha)_\alpha$, and put $\mathcal S=\mathcal A^*\mathcal A$ on the even symmetric sector. The local frame on symmetric matrices is

$$
 \mathcal S_{\rm loc}B=B+\tfrac12\operatorname{diag}(B)+\tfrac12\operatorname{tr}(B)I .
$$

This follows by summing both signs for each coordinate pair. The product frame is $\mathcal S_{\rm loc}\otimes\mathcal S_{\rm loc}$. The inverse applied to the local port projector on pair $\{i,k\}$ with sign $s$ is
$B_{ik,s}=(E_{ii}+E_{kk})/3-I/12+(s/2)(E_{ik}+E_{ki})$, of trace $1/4$. Here $E_{ik}$ is a matrix unit. Let $P_0=P_{\rm e}-I/25$ and define the canonical weight vector $w=\mathcal A\mathcal S^{-1}P_0$. For each product port $\alpha$ its weight is $w_\alpha=z^{\mathsf T}(B_{\rm L}\otimes B_{\rm R})z-1/400$. The weights obey $\mathcal A^*w=P_0$, so
$|z^{\mathsf T}Vz|\le \epsilon\|w\|_1$.

Let $r_\alpha=z^{\mathsf T} Q_\alpha z$. These overlaps are nonnegative and sum to $16$, since the local ports sum to $4I$. For $\lambda=1/11$ the triangle and Cauchy inequalities give

$$
 \|w\|_1\le 16\lambda+20\|w-\lambda r\|_2.
$$

The squared weight norm is the previous coefficient $F$, and the cross term is $\langle w,r\rangle=\langle P_0,P_{\rm e}\rangle=23/50+u/2$. The squared overlap norm follows from the local frame formula. The identity term contributes $(1+u)/2$. The one-factor diagonal projections contribute $h/2$, and the one-factor trace terms contribute $u$. The remaining terms are the two diagonal projections $q/4$, the mixed diagonal and trace terms $h/4$, and the double trace $1/4$. Hence

$$
 \|r\|_2^2=3/4+3u/2+3h/4+q/4
 \ \le\ 367/200-(29/40)g+(9/10)d
$$

using $q\le(3h-u)/5$. The $g,d$ terms in $\|w-\lambda r\|_2^2$ are consequently bounded by $\kappa[(7/45)g+(43/180)d]$ with $\kappa=1719/6776$. The earlier Cauchy bound shows $(7/45)g+(43/180)d\le127/225-F$. Applying $F<2791/5000$ gives

$$
 \|w-\lambda r\|_2^2\le(1-\kappa)(2791/5000)+\kappa(127/225)
 -2\lambda(71/100)+\lambda^2(367/200)=15105687/33880000 .
$$

The replay squares a positive difference to verify $16\lambda+20\sqrt{15105687/33880000}<1481/100$. Evaluate $\pm X\preceq I+V$ on the capped top eigenvector $z$ to obtain $\|X\|_{\rm op}\le1+(1481/100)\epsilon$. This bound uses the simultaneous true deviations on the fixed signed ports.

## Purity and the probability threshold

Put \(s=1+(1481/100)\epsilon\). The Gram \(I+X/s\) is exactly real product-flat and PPT. Its raw purity is strictly less than \(12201613/250000\). Orthogonality of the parity spaces gives
\[
 \operatorname{tr}(C^2)
 <25+\frac{5951613}{250000}s^2+400\epsilon^2 .
\]
The right-hand side increases with \(\epsilon\ge0\) and is below 49 at \(\epsilon=25/91281\). Thus a true probability error of at most \(1/91281\) on each of the 400 signed outcomes gives \(\operatorname{tr}(\rho^2)<49/625\). The replay verifies the rational threshold and the adjacent larger error. [The exact-flat cutoff](flat-product-ppt-strict-gap.md) · [The real calibration model](flat-product-calibration.md)

## Unequal calibration widths on a flagged mask

Let (H) be a subset of the signed ports, and put
(G_H=sum_{alphain H}Q_alpha). Assume a single real PPT state has
true projector probability errors at most (m) on (H) and (m/2)
elsewhere. The normalized effects (Q_alpha/16) sum to identity. In
that POVM the reference probability is (1/400) and the two error
widths are (m/16) and (m/32). The bound
[
 operatorname{tr}(
ho^2)<49/625
 qquad	ext{holds for}qquad 0le mle1/51096
]
whenever either of the following count and operator conditions holds.

| Number of flagged ports | Bound on (G_H) |
|---:|---:|
| At most 40 | (G_Hpreceq(54/25)I) |
| At most 41 | (G_Hpreceq2I) |

Set (M=25m), (L=100+3|H|/4), (K=829/100), and
(mu) equal to the bound for the chosen row. The even frame estimate
gives (|V|_{
m F}^2lesum y_alpha^2le LM^2). For the same
Schmidt-capped probe (z), let (lambda=23/100) and use the centered
shift (v=w-lambda(r-mathbf 1/25)). The trace condition gives
(sum y_alpha=0). Since (r_alphage0), (sum r_alpha=16), and
(sum_{H}r_alpha=z^{mathsf T}G_Hzlemu), we obtain
[
 |z^{mathsf T}Vz|le Mleft[sqrt{L|v|^2}+lambda(8+mu/2)
ight].
]

For this shift one has (|v|^2le1479/5000). In fact the frame
identities above give (|v|^2=k-ag-bd+cq), where centering subtracts
(16/25) from (|r|^2), and
[
 (k,a,b,c)=
 (638219/2250000, 10961/120000, 95717/360000, 44761/360000).
]
Using (qle7/50+g/10+3d/5), the residual is at most
[
 rac{5419079}{18000000}-rac{284069}{3600000}g
                         -rac{172151}{900000}d.
]
This gives (106393097/360000000) when (gge7/100), and
(13289471/45000000) when (dge3/100).

To handle the remaining rectangle, use the tail (t) and matrix
(W=2ZZ^{mathsf T}Z) from the Schmidt estimate above. The same two
bounds on (u) give (tle2g) and (gge2t(1-2t)). Insert
(tle14/100) into the latter inequality to obtain
(tle7/144=T) and then (tle g/(2-4T)).
In the squared norm of (Z-W), the leading terms are at most (2t^2).
The remaining three terms are at most
(t-(4/3)(1-t)t^2), since their squared Schmidt coefficients have sum
(t), squared sum at least (t^2/3), and each is at most (t).
Consequently
[
 |Z-W|_{
m F}^2le
 g,rac{1+(2/3+4T/3)T}{2-4T}le(23/40)g .
]
The row and column populations are at most
(1/5+sqrt{4d/5}le9/25). The cross term in the population expansion
above is therefore at most (9d/50). This gives
(sum Z_{ij}^2W_{ij}^2le2/25+(19/25)d).
If both the row and column populations at an entry exceed (1/5+x),
their zero-sum deviation energies contribute at least (5x^2/2) to
(d). It follows that (Z_{ij}^2le1/5+sqrt{2d/5}le9/40+4d),
where the last squared difference is ((1/40-4d)^2).

Apply ((w+b)^2le(1+	heta)w^2+(1+1/	heta)b^2) entrywise with
(w=W_{ij}), (b=(Z-W)_{ij}) and (	heta=11/50), weighted by
(Z_{ij}^2). The previous two estimates and (gdle(7/100)d) give
[
 qle rac{61}{625}+rac{100101}{55000}d+rac{12627}{17600}g.
]
Both resulting slopes in (k-ag-bd+cq) are negative, so this region
gives at most (22184107/75000000). All three bounds are below
(1479/5000).

For either row of the table, (K-lambda(8+mu/2)>0) and its square
exceeds (1479L/5000). Evaluating positivity on (z) gives
(|X|_{
m op}le1+KM). The argument for equal widths now applies
with (s=1+KM) and the even energy (LM^2), yielding
[
 625,operatorname{tr}(
ho^2)
 <25 + rac{5951613}{250000}(1+KM)^2+LM^2 .
]
The smallest margin below 49 across the two rows and the stated error
range occurs at (L=523/4), (M=25/51096). It is
(29153979803/10443204864000000). These thresholds are sufficient
calibration conditions for true probabilities.

The exact replay constructs two signed masks on 12 coordinate
rectangles. The 48 ports on those rectangles sum to
(2(I-|4,4
anglelangle4,4|)) in zero-based coordinates. Deleting
eight or seven ports preserves the bound (G_Hpreceq2I).
Both masks attain that bound and the normalized 40-port effect has a
nonzero off-diagonal entry. A strictly positive PPT state built by
mixing the identity with one flagged product projector reaches error
(m) there. The replay checks all 400 signed outcomes and their
probability units.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-four-port-calibration.py
~~~

The exact replay checks the signed outcome identity, the measurement schedule, the sharp even-energy example, the Schmidt-capped rational certificate, its rank-two witness, the shifted port weights, the probability thresholds and the two flagged masks.
