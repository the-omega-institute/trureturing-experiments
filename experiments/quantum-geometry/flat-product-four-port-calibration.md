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

Let \(H\) be a subset of signed ports and let \(G_H=\sum_{\alpha\in H}Q_\alpha\).
For a single real PPT state, assume the true projector probabilities
differ from \(1/25\) by at most \(m\) on \(H\) and \(m/2\) elsewhere.
The normalized effects \(Q_\alpha/16\) sum to identity. In that POVM
the reference is \(1/400\) and the two widths are \(m/16,m/32\).
Then \(\operatorname{tr}(\rho^2)<49/625\) for \(0\le m\le1/51096\)
under either condition in the table.

| Number of flagged ports | Bound on \(G_H\) |
|---:|---:|
| At most 40 | \(G_H\preceq(54/25)I\) |
| At most 41 | \(G_H\preceq2I\) |

Set \(M=25m\), \(L=100+3|H|/4\), \(K=829/100\), and let \(\mu\)
be the operator bound from the table. The even frame estimate gives
\(\|V\|_{\rm F}^2\le\sum y_\alpha^2\le LM^2\). For the same
Schmidt-capped probe \(z\), use \(\lambda=23/100\) and the centered shift
\(v=w-\lambda(r-\mathbf 1/25)\). The trace condition gives
\(\sum y_\alpha=0\). Since \(r_\alpha\ge0\), \(\sum r_\alpha=16\)
and \(\sum_H r_\alpha=z^{\mathsf T}G_Hz\le\mu\), we get
\[
 |z^{\mathsf T}Vz|\le M\left[\sqrt{L\|v\|^2}+\lambda(8+\mu/2)\right].
\]

For this shift, \(\|v\|^2\le1479/5000\). The frame identities above
give \(\|v\|^2=k-ag-bd+cq\), where centering subtracts \(16/25\) from
\(\|r\|^2\), and
\[
 (k,a,b,c)=(638219/2250000,\ 10961/120000,\ 95717/360000,\ 44761/360000).
\]
Using \(q\le7/50+g/10+3d/5\), the residual is at most
\[
 \frac{5419079}{18000000}-\frac{284069}{3600000}g
                         -\frac{172151}{900000}d.
\]
This gives \(106393097/360000000\) when \(g\ge7/100\) and
\(13289471/45000000\) when \(d\ge3/100\).

On the remaining rectangle, use the Schmidt tail \(t\) and
\(W=2ZZ^{\mathsf T}Z\) from the estimate above. The same two bounds
on \(u\) give \(t\le2g\) and \(g\ge2t(1-2t)\). Insert \(t\le14/100\)
into the latter to get \(t\le7/144=T\) and then \(t\le g/(2-4T)\).
In the squared norm of \(Z-W\) the leading two terms sum to at most
\(2t^2\). The last three sum to at most \(t-(4/3)(1-t)t^2\), since
their Schmidt populations have sum \(t\), squared sum at least
\(t^2/3\), and each is at most \(t\). Hence
\[
 \|Z-W\|_{\rm F}^2\le g\,\frac{1+(2/3+4T/3)T}{2-4T}\le(23/40)g .
\]

The row and column populations are at most \(1/5+\sqrt{4d/5}\le9/25\).
The cross term of the population expansion above is therefore at
most \(9d/50\). This gives \(\sum Z_{ij}^2W_{ij}^2\le2/25+(19/25)d\).
If the row and column populations at an entry both exceed \(1/5+x\),
their zero-sum deviation energies give \(d\ge 5x^2/2\). Consequently
\(Z_{ij}^2\le1/5+\sqrt{2d/5}\le9/40+4d\), where the last squared
difference is \((1/40-4d)^2\). Apply
\((w+b)^2\le(1+\theta)w^2+(1+1/\theta)b^2\) entrywise with \(w=W_{ij}\),
\(b=(Z-W)_{ij}\), and \(\theta=11/50\), weighted by \(Z_{ij}^2\).
Using \(gd\le(7/100)d\) gives
\[
 q\le \frac{61}{625}+\frac{100101}{55000}d+\frac{12627}{17600}g.
\]
Both slopes in the residual bound are then negative. This region gives
at most \(22184107/75000000\). All three bounds are below \(1479/5000\).

For either row of the table, \(K-\lambda(8+\mu/2)>0\) and its square
exceeds \(1479L/5000\). Positivity on \(z\) gives \(\|X\|_{\rm op}\le1+KM\).
Apply the exact-flat purity estimate to \(I+X/(1+KM)\) as in the
equal-width argument. Orthogonality gives
\[
 625\operatorname{tr}(\rho^2)
 <25 + \frac{5951613}{250000}(1+KM)^2 + LM^2 .
\]
The smallest margin below 49 in the two rows occurs at
\(L=523/4\) and \(M=25/51096\). It is
\(29153979803/10443204864000000\).

The replay constructs two masks among the 48 ports on 12 coordinate
rectangles. Their full supply sums to
\(2(I-|4,4\rangle\langle4,4|)\) in zero-based coordinates. Deleting eight
or seven positive projectors preserves the bound \(G_H\preceq2I\).
Both masks attain the cap and the normalized 40-port effect has a
nonzero off-diagonal entry. A strictly positive PPT state built by
mixing the identity with one flagged product projector has error
\(m\) there. The replay checks all 400 signed outcomes in both
probability units.

## Forty-eight flagged ports with matching trades

Keep the real PPT and simultaneous probability premises above. Use
48 flagged ports, with error width \(m\) there and \(m/2\) elsewhere.
For the specific arrangement below, \(0\le m\le1/51042\) still gives
\(\operatorname{tr}(\rho^2)<49/625\).

Use the same 12-rectangle supply as the previous replay. Its first
and second cycles on Alice's coordinate pairs are
\(C=\{01,12,23,34,04\}\) and \(D=\{02,12,13,34,04\}\).
Include all signs on \(C\times\{01\}\), \((C\cap D)\times\{23\}\),
\((C\setminus D)\times\{24\}\), and \((D\setminus C)\times\{34\}\).
For each Alice pair in the table, trade the indicated Bob pairs
using Alice sign minus and both Bob signs.

| Alice pair | Remove Bob pairs | Add Bob pairs |
| --- | --- | --- |
| 01 | 01, 24 | 02, 14 |
| 12 | 01, 23 | 02, 13 |
| 23 | 01, 24 | 04, 12 |
| 34 | 01, 23 | 03, 12 |

Summing both Bob signs gives the coordinate projector of that pair.
Each trade uses two matchings on the same four Bob coordinates and
preserves their summed projector. Thus the 48 flagged projectors
still sum to \(G_H=2(I-|4,4\rangle\langle4,4|)\) and
\(\|G_H/16\|_{\rm op}=1/8\).

There can be at most 48 distinct ports under the cap \(G_H\preceq2I\).
Trace first gives at most 50. At 50 the cap would force equality
with \(2I\). Taking traces against
\((J-I)\otimes I\), \(I\otimes(J-I)\), and
\((J-I)\otimes(J-I)\) shows that the sums of \(s,t,st\) would all
vanish. This requires equal counts of each sign pair, impossible
at 50 even if repeats are allowed. At 49 there is a rectangle with
an odd number of selected ports. In \(2I-G_H\) each of its two
opposite-corner entries has odd numerator in quarters. All four
diagonals must then be positive by PSD. Their sum is one, so all
four are \(1/4\) and every other row and column vanishes. A second
odd rectangle would need the same four cells. Each side entry of
this rectangle is therefore an odd multiple of \(1/4\) as well.
PSD bounds all six absolute entries by \(1/4\), and equality in
Gram Cauchy–Schwarz forces a rank-one matrix. Bob-transpose
invariance forces its four signs to factor between the wings.
The slack is itself one port projector, contradicting the
50-port case after adjoining it.

The arrangement gives a stronger even energy bound. A cycle row in
the replay specifies one Bob pair and two matchings on four Alice
coordinates. For each Bob sign, sum both Alice signs on the first
matching and subtract their sum on the second. This gives a zero
linear combination of the eight deviations, because the associated
projector combination is zero. There are 22 such relations. Each
uses an odd number of unflagged ports. Each flagged port occurs in
at most two of the relations, and each unflagged port at most one.

As above let \(M=25m\). Write \(b_\alpha=1\) on the mask and
\(b_\alpha=1/2\) elsewhere, and let
\(\Delta_\alpha=b_\alpha M-|y_\alpha|\).
Rounding the eight entries of each relation to their same-sign box
endpoints produces a sum with absolute value at least \(M/2\).
The half-width entries give an odd multiple of \(M/2\) modulo \(M\).
The true sum is zero. Thus
\(\sum_\alpha \nu_\alpha\Delta_\alpha\ge11M\), where \(\nu_\alpha\)
is the number of relations using that port. Now
\[
 136M^2-\|y\|^2=\sum_\alpha(b_\alpha M+|y_\alpha|)\Delta_\alpha
 \ \ge\ \tfrac M2\sum_\alpha\nu_\alpha\Delta_\alpha .
\]
Consequently \(\|V\|_{\rm F}^2\le\|y\|^2\le(261/2)M^2\).

Use the same centered frame shift with \(\lambda=49/200\).
The bound on \(G_H\) gives \(|r\cdot y|\le9M\).
The frame identities give \(\|v\|^2=k-ag-bd+cq\), with
\[
\begin{split}
 k&=247/450-71\lambda/50+29\lambda^2/25,\\
 a&=1/6-\lambda/2+3\lambda^2/4,\\
 b&=11/36-3\lambda^2/4,\qquad
 c=1/9+\lambda^2/4 .
\end{split}
\]
Outside the small Schmidt rectangle the same affine bound on \(q\)
applies. Inside, replace the entrywise
estimate by \(Z_{ij}^2\le11/50+5d\). This follows by comparing
\(\sqrt{2d/5}\) to \(1/50+5d\), whose squared difference is
\((1/50-5d)^2\). The same weighted Young inequality then gives
\[
 q\le61/625+(1403/2000)g+(449509/220000)d .
\]
The residual decreases in \(g,d\) on this rectangle. Comparing the
three region bounds gives \(\|v\|^2\le84878083/300000000\).
For \(K=165627/20000\), the positive difference \(K-9\lambda\)
has square greater than \((261/2)(84878083/300000000)\).
Consequently \(\|X\|_{\rm op}\le1+KM\). The same flat rescaling and
parity orthogonality now give
\[
 625\operatorname{tr}(\rho^2) <
 25+(261/2)M^2+(5951613/250000)(1+KM)^2 .
\]
The right side is increasing and strictly below 49 at \(M=25/51042\).

The replay checks the projector identities and all 400 true readouts
of a positive definite PPT fixture at the endpoint. For that fixture,
\(\|y\|^2=(253/8)M^2\) and \(\|V\|_{\rm F}^2=(1949/64)M^2\).
It also checks
an untraded 48-port mask with the same summed operator. That mask
has a positive definite PPT fixture saturating all its port widths
and attaining even energy \(136M^2\). The improved estimate above
uses the signed arrangement of the traded mask.

## Sharp energies for the traded mask

For the same fixed 48-port arrangement, the sharp even Frobenius
energy is \(123M^2\) and the sharp readout energy is \(129M^2\).
The two maxima can occur at different PPT states. These bounds
give the sufficient probability width \(m\le1/50826\).

For \(M>0\) put \(W=V/M\). Fix a Bob pair \(b=(j,\ell)\) and
sign \(t\). For the Alice pair \(a=(i,k)\) write \(p_a,q_a\)
for the normalized deviations \(y/M\) at Alice signs \(+,-\),
respectively. The four-port formula gives
\[
 p_a+q_a=r_i+r_k,\qquad
 r_i=(W_{ij,ij}+W_{i\ell,i\ell})/2+tW_{ij,i\ell}.
\]
In this block impose these equalities and the two widths
\(|p_a|\le h_a,\ |q_a|\le k_a\), where each width is 1 or \(1/2\).
The block is bounded because the ten pair sums determine the
five \(r_i\)'s. For readout energy sum \(p_a^2+q_a^2\).
For the even energy sum
\(\sum_i r_i^2+\tfrac12\sum_a(p_a-q_a)^2\) in each block.
Summing the latter over both Bob signs and all Bob pairs gives
an upper bound on \(\|W\|_{\rm F}^2\). In fact, writing \(D\) for
the reshaped diagonal and \(A\) for the matrix of Alice-only
entries \(A_{a,j}=W_{ij,kj}\), the excess is
\[
 \tfrac12(\|D\|_{\rm F}^2+\|D\mathbf1\|^2)
       +\|A\|_{\rm F}^2+\|A\mathbf1\|^2.
\]
This follows from the identity for five pair sums above after
adding the \(t=+,-\) contributions. The Bob-only and
both-index-changing entries have exactly their Frobenius weights.

Both objectives are convex, so maximize them at vertices of
the block polytope. At least one of \(p_a,q_a\) must be an
endpoint on every edge, since moving their difference would
otherwise give a feasible segment through the point. The
incidence rows of edges with both values at endpoints must
span the five \(r_i\)'s. Otherwise perturb \(r\) in their
common nullspace, retaining an active endpoint on each
remaining edge. For each of the 162 invertible five-row
incidence matrices, the replay enumerates the possible sums
of two signed endpoints and solves for \(r\). It checks the
remaining boxes. At any fixed \(r\), an endpoint maximizing
\(|p_a-q_a|\) maximizes both local objectives, because the sum
\(p_a+q_a\) is already fixed. This computes both block maxima
using only integer comparisons after scaling by eight.

Each Bob pair has the same widths at both Bob signs. A maximizing
block is realized at \(t=+\) by setting the Bob-only entries to
\(r_i\), the symmetric opposite-corner entries to
\((p_a-q_a)/2\), and the diagonal and Alice-only entries to
zero. Its \(t=-\) readouts are the negatives of those at plus.
The constructions for distinct Bob pairs use disjoint entries,
so they give simultaneous witnesses with no excess over
Frobenius energy. Summing the ten pairs gives 129 and 123.
The replay constructs both optimizing matrices and verifies all
400 ports of their strictly positive partial-transpose-invariant
Grams at \(m=1/50826\).

Reuse the centered shift \(\lambda=49/200\) and residual bound
\(84878083/300000000\) with the new readout energy 129.
For \(K=824633/100000\) the positive difference
\(K-9\lambda\) has square greater than \(129\) times that bound.
Thus \(\|X\|_{\rm op}\le1+KM\), and flat rescaling gives
\[
 625\operatorname{tr}(\rho^2)
 < 25+123M^2+(5951613/250000)(1+KM)^2.
\]
The right side increases in \(M\ge0\) and is strictly below
49 at \(M=25/50826\). At \(M=0\) the port frame forces \(V=0\)
and the flat bound applies directly.


## A wider bound using the common state

For the same traded widths on a single real PPT state, \(m\le
1/34150\) guarantees \(\operatorname{tr}(\rho^2)<49/625\). At
\(m\le1/50820\) the same method gives \(\operatorname{tr}(\rho^2)<
6118/78125\). These are sufficient probability widths for the
specified 48 signed ports, with half the width at every other port.

Fix the endpoint width \(M_0=25/N_0\), and let \(B=(111/10)M_0\),
\(s=1+(824633/100000)M_0\). Then \(\|V\|_{\rm F}\le B\) and
\(Y=X/s\) is a traceless contraction, uniformly for \(m\le1/N_0\).
Assume that the raw purity is at least \(49-\eta\). This implies
\(\|X\|_{\rm F}^2\ge24-B^2-\eta\). Put
\(\epsilon=24-(24-B^2-\eta)/s^2\).

Orient \(Y\) so that its negative sign has at most twelve eigenvalues.
The common signed mass is in \([12-\epsilon/2,12]\), since the squared
mass is at least \(24-\epsilon\). For \(\epsilon<2/5\) the negative
sign has twelve magnitudes, each at least \(1-\epsilon/2\). The sum
of \(|\lambda|(1-|\lambda|)\) is at most \(\epsilon\). Among the positive
magnitudes, those below \(1/2\) have mass at most \(2\epsilon\), and
those at least \(1/2\) have total linear deficit at most
\(2\epsilon\). Their count is between \(12-5\epsilon/2\) and
\(12+2\epsilon\), hence equals twelve. Write \(Z\) for the 24 large
eigendirections. The remaining eigenvalue \(t\) in raw \(X\) units
satisfies \(0\le t\le U=2\epsilon s\), and
\(\operatorname{tr}_Z(I-Y^2)\le \epsilon+(t/s)^2\).

In the eigenbasis of \(X\), write \(v_i\) for the diagonal of \(V\)
and \(a_i\) for the raw magnitudes on \(Z\); let \(v_0\) be the
remaining diagonal entry. The inequalities \(I+V\pm X\succeq0\) give
\(h_i=1+v_i-a_i\ge0\). Also \(\sum v_i=0\) over all coordinates
and \(\sum v_i^2\le B^2\). Each large magnitude satisfies
\(a_i^2\ge s^2(1-\epsilon)-U^2\). The replay checks that
\(1+v_i+a_i\ge L=8/5\). Subtracting the squared magnitudes from
the squared caps gives \(L\sum_Z h_i\le\eta+2B^2+t^2-2v_0\).
For \(c_i=+1\) on the negative sign and \(-1\) on the large positive
sign, trace zero gives \(t=\sum_Z c_i a_i\le\sum_Z c_i v_i+\sum_Z h_i\).
The coefficient vector \((Lc_i,-2)\) has centered squared norm
\(24L^2+96/25\). Thus
\[
g(t)=t^2-Lt+\eta+2B^2+B(81/10)\ge0.
\]
The replay checks \(g(T),g(U)<0\) and \(0<T<U\), with \(T=43/1000\)
at \(N_0=34150,\eta=0\), and \(T=7/100\) at \(N_0=50820,\eta=7/125\).
Convexity excludes \(t\in[T,U]\).

Use the rank-two incidence, maximizing rectangle, signed trace and
weighted leakage arguments from the [strict gap proof](flat-product-ppt-strict-gap.md).
Let \(r\) be the largest absolute rectangle coefficient of \(Y\) and
\(\delta=1-r^2\). Each sign has at least three large magnitudes at
most \(r\). For the remaining 18 directions the centered indicator
has norm \(\sqrt{126/25}<9/4\). Therefore the corresponding raw
squared magnitudes sum to at most \(18+(9/2)B+B^2\). Summing all
25 magnitudes yields
\[
\delta\le 1-\frac{6-(9/2)B-2B^2-T^2-\eta}{6s^2}.
\]
Use \(d\) as the upper rounding of this bound and \(D\) as the upper
rounding of \(\epsilon+(T/s)^2\), to a grid of \(10^{-6}\). Six
squared deficits are at least \(\delta\). Any two deficits on \(Z\)
have sum at most \(S=D-4\delta\), and any individual one is at most
\(S-\delta\).

For the maximizing rectangle, its two wings form the
12-dimensional space \(H\) and the remaining block \(N\) has
dimension nine. The space \(H\cap Z\cap\ker(P_NY|_H)\) contains
two orthonormal vectors. On their span the compressed map
\(P_HY|_H\) agrees with \(Y\). The individual and trace bounds on
the squared deficits give \(u_i=1-\sigma_i^2\le S-\delta\) for each
of its two largest singular values and \(u_1+u_2\le S\). Since
\(S\ge2\delta\), concavity of \(\sqrt{1-u}\) gives
\(\sigma_1+\sigma_2\ge\sqrt{1-\delta}+\sqrt{1-D+5\delta}\).
The wing off-diagonal block has Frobenius norm at most
\(2\sqrt{\delta}\). If the larger skew-block norm \(k\) were below
\(\sqrt{2\delta}\), the block triangle bound would give
\(\sigma_1+\sigma_2<5\sqrt{2\delta}\), below the preceding lower
bound. The signed trace inequality therefore gives
\[
k\ge K(\delta)=
\frac{\sqrt{1-\delta}+\sqrt{1-D+5\delta}}2-\sqrt{2\delta}.
\]
The weighted leakage argument produces a unit product vector in
\(Z\) with squared image norm at most \(\delta+2(1-k^2)\).
Its expectation of \(Y\) vanishes. For the largest opposite-sign
deficits \(p,q\), the spectral support of \(Y|_Z\) lies outside
\((-\sqrt{1-q},\sqrt{1-p})\). Averaging the quadratic with these two
roots gives squared image norm at least
\(\sqrt{(1-p)(1-q)}\ge P(\delta)=\sqrt{(1-\delta)(1-D+5\delta)}\),
using \(p,q\ge\delta\) and \(p+q\le D-4\delta\).

Consequently \(f(\delta)=P(\delta)-\delta-2+2K(\delta)^2\le0\).
On \(0<\delta\le d\le1/40\) and \(6d\le D\le3/10\),
\(P>4/5\), \(P'<3\), \(K\ge11/20\), and
\(K'\le25/16-4\). These bounds give \(f'<0\), with continuity at
zero. The replay rounds the positive radicals at \(d\) down and
the subtracted radical up with integer square roots. It proves
\(f(d)>0\) for both stated endpoints, excluding the initial
purity assumption.


## Lower and upper bounds on the critical width

For the same traded profile let \(m_*\) be the minimum true probability
width at which a real PPT state reaches purity \(49/625\). The minimum
exists because the feasible set of states at or above that purity is
closed and compact and the maximum scaled port deviation is continuous.
The bounds are
\[
 \frac1{34110}<m_*\le
 \sqrt{\frac{48197471056899840000000000}
 {3840356016262273393205681648411}}.
\]
The upper endpoint is approximately \(0.003542634780421\).
Both bounds refer to the same 48 wide ports and 352 half-width ports.

For the lower bound use \(F=123M_0^2\) in place of the squared
even-norm bound, and retain \(s=1+(824633/100000)M_0\).
After the sign count, the 12 large positive magnitudes have
linear deficit at least \(q=t/s\) by their mass cap.
Reduce their deficits coordinatewise to total \(q\).
Their squared deficit sum is then at least \(2q-q^2\).
Using their lower bound and the tail square gives
\(\epsilon\ge2q(1-q)\). With \(q<1/2\), the exact guard
\(\epsilon<2(9/50)(41/50)\) gives \(t<(9/50)s\).

The centered diagonal cap is \(\beta\ge\sqrt{24F/25}\).
Given \(t<U\), the large raw magnitudes satisfy
\(a_i^2\ge s^2(1-\epsilon)-U^2\).
Choose \(L\) so this implies \(1+v_i+a_i\ge L\).
Repeat the common-state trace argument to get
\[
 t^2-Lt+\eta+2F+\sqrt{F(24L^2+96/25)}\ge0.
\]
The left side decreases on \([0,U]\) if \(2U<L\).
A positive \(LT-T^2-\eta-2F\) with square above
\(F(24L^2+96/25)\) therefore gives \(t<T\).
Apply this twice, first with \(L=9/5\), \(T=43/1000\),
then with \(L=18401/10000\), \(T=4177145/10^8\).

For the 18 unreserved directions the sum \(z\) of diagonal
entries of \(V\) is at most a rational upper root
\(z_0\ge\sqrt{126F/25}\). The other seven entries have squared
sum at least \(z^2/7\). The 18 squared magnitudes are at most
\(18+F+2z-z^2/7\le18+2z_0+7F/25\), since \(z_0<7\).
Use this estimate in the earlier wing and leakage calculation.
It gives \(f(\delta)\le0\) with
\[
 d=1-\frac{6-2z_0-(32/25)F-T^2-\eta}{6s^2},\qquad
 D=\epsilon+(T/s)^2.
\]
The derivative bound applies on \([0,d]\).
With \(a=1-d,b=1-D+5d,w=1+D/2-5d\) the endpoint has
\(f(d)=2\sqrt{ab}-w-2\sqrt{2d}(\sqrt{a}+\sqrt{b})\).
Two guarded squarings give the sign of
\[
 [4ab+w^2-8d(a+b)]^2-[4w+16d]^2ab .
\]
The replay checks the guards and its positive sign at \(1/34110\).

For the upper bound expand the symmetric matrix \(B\) from the
archived integer upper triangle. With Bob transpose \(\Gamma\),
put \(A=(B+B^\Gamma)/2\), \(X=(B-B^\Gamma)/2\) and
\(B_q=A+qX\) with \(q=4000163/4000000\).
The state along the ray is \((I+\lambda B_q/10^8)/25\).
The two traceless parity parts are Frobenius-orthogonal. Their
unscaled squared energies are \(8150550848913611\) and
\(231852803778964419\), so the ray's raw purity is
\(25+\lambda^2(\|A\|_{\rm F}^2+q^2\|X\|_{\rm F}^2)/10^{16}\).
The odd part vanishes on real product projectors. From all 400
ports the maximum weighted absolute value of \(4\langle B,Q\rangle\)
is 35427990, with double weight on the 352 narrower ports.
The true probability width is therefore \(35427990\lambda/10^{10}\).

At the rational endpoint \(\lambda=999953647/10^9\) both raw
matrices are positive definite, as verified by exact Schur
complements. Convexity gives PPT on the entire segment from
zero to this endpoint. The ray reaches \(49/625\) at the
displayed algebraic width strictly before that endpoint.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-four-port-calibration.py
~~~

The exact replay checks the signed outcome identity, the measurement schedule, the sharp even-energy example, the Schmidt-capped rational certificate, its rank-two witness, the shifted port weights, the probability thresholds and the two flagged masks.
