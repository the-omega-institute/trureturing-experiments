# Calibrating the full PPT purity bound from four real outcomes

Let \(C\) be a real symmetric positive semidefinite Gram on \(\mathbb R^5\otimes\mathbb R^5\) with trace 25 and \(C^\Gamma\succeq0\). The state is \(\rho=C/25\). Write
\[
 D=\operatorname{diag}(V),\qquad
 V=(C+C^\Gamma)/2-I,\qquad X=(C-C^\Gamma)/2 .
\]
Here \(\Gamma(C)_{ij,k\ell}=C_{i\ell,kj}\) is Bob's partial transpose.
For each coordinate pair \(i<k\) and \(j<\ell\), measure the real product ports
\((e_i+s e_k)/\sqrt2\otimes(e_j+t e_\ell)/\sqrt2\), with \(s,t=\pm1\).
If \(Q_{st}\) projects onto that port, the unconditional probability is
\(p_{st}=\operatorname{tr}(\rho Q_{st})\) for the same state \(\rho\) across
all settings. Suppose the raw deviations satisfy \(|25p_{st}-1|\le\epsilon\)
in all 400 ports.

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

For one real symmetric trace-one PPT state, center the 400 product-projector
probabilities at \(1/25\). Use true unconditional probability half-width \(m\)
on the fixed 48 traded ports above and \(m/2\) on the other 352 ports. For
\(0\le m\le 5/53308\) the purity is strictly below \(49/625\). The minimum
width \(m_*\) at purity \(49/625\) satisfies
\[
 \frac1{12432}<\frac1{12431}<\frac5{62152}<\frac2{24857}<\frac1{10687}<\frac5{53308}
 <m_*\le w_R<\frac{3542530827976824139109}{10^{24}}<w_W
 <\frac{3542530828}{10^{12}}<w_S
 <\frac{3542530982}{10^{12}}
 <\sqrt{\frac{31373814574618272556816}{2500000013557031277248554375}}
 <m_{\rm rat}.
\]
The rational PPT states below attain \(w_R,w_W,w_S\), so the closed and
compact set of real PPT states at the target purity is nonempty.
The maximum weighted port deviation is continuous,
so the strict lower bound holds at the attained minimum. For the normalized
effects \(Q_\alpha/16\) the center is \(1/400\) and the half-widths are
\(m/16,m/32\), which at \(m=5/53308\) are \(5/852928,5/1705856\).
Along a segment from \(I/25\), weighted deviations scale linearly and the purity
excess over \(1/25\) scales quadratically. Thus the attained minimum is also
the threshold for purity at least \(49/625\). Its exact value remains open.

The next four subsections give the earlier \(1/14060\) proof. The shared
leakage argument below extends the sufficient width.

### Common-state bound on the small eigenvalue

Put \(C=25\rho=I+V+X\) with \(V^\Gamma=V\) and \(X^\Gamma=-X\). These parts are
traceless and Frobenius orthogonal. Here
\(X\in\Lambda^2\mathbb R^5\otimes\Lambda^2\mathbb R^5\). The fixed-mask
calibration gives, with \(M_0=25/14060\),
\[
 \|V\|_F^2\le F=123M_0^2,\quad
 \sum_\alpha|\langle V,Q_\alpha\rangle|^2\le129M_0^2,\quad
 \|X\|_{\rm op}\le s=1+\frac{824633}{100000}M_0.
\]
The first two estimates follow from the pair-incidence vertex enumeration
above. The third uses the centered inverse-frame bound on a Schmidt-capped
extreme eigenvector and positivity of \(I+V\pm X\). All three caps apply
throughout the interval of widths. Assume raw purity at least 49, so
\(e:=\operatorname{tr}(X^2)\ge24-F\).

In an eigenbasis of \(X\) write \(v_i=V_{ii}\), and let \(a_i\) be the raw
eigenvalue magnitudes. Both PSD signs imply \(0\le a_i\le1+v_i\). For any set
of \(j\) indices, the sum of the corresponding \(v_i\) is at most
\(\sqrt{j(25-j)F/25}\) by trace centering and Cauchy–Schwarz. Call an upper
rational rounding of that radical \(b_j\) and put \(c_j=j+b_j\). The
corresponding square sum of magnitudes is at most \(j+2b_j+F\).

Orient \(X\) to have at most twelve negative eigenvalues, and denote its common
sign mass by \(\mu\). Since \(2s\mu\ge e\), the guard \(2sc_{11}<24-F\) forces
exactly twelve negatives. Each negative magnitude exceeds \(s/2\) by
\((24-F)/(2s)-c_{11}>s/2\). Their squared mass is at most \(E_-=12+2b_{12}+F\),
and \(\mu\le c_{12}\). If at most eleven positive magnitudes are at least
\(s/2\), the positive squared mass is at most \(s(c_{12}+c_{11})/2\). This
follows by using \(a^2\le sa\) on the large entries and \(a^2\le sa/2\) on the
others. If thirteen positives are at least \(s/2\), use \(a^2\le(3s/2)a-s^2/2\)
on all thirteen, for a total at most \(3sc_{12}/2-13s^2/2\). In each case the
sum with \(E_-\) is strictly below \(24-F\), as checked by the replay.

Write \(Z\) for the 24 large eigendirections and \(t\) for the remaining
nonnegative eigenvalue. First \(t\le U=s/2\). For any \(i\in Z\), subtract the
cap on the other 23 and the tail square to obtain \(a_i^2\ge1-2b_{23}-2F-U^2\).
Set \(Y=X/s\). For \(i\in Z\) put \(c_i'=-\operatorname{sign}(X_i)\). The
numbers \(h_i=1+v_i-a_i\) are nonnegative. If \(1+v_i+a_i\ge L\), summing the
differences of squares and using \(\operatorname{tr} V=0\) gives
\(L\sum_Z h_i\le2F+t^2-2v_0\), with \(v_0\) the tail diagonal. Also
\(t\le\sum_Z c_i'v_i+\sum_Z h_i\) by \(\operatorname{tr}X=0\).

Let \(A\) have entries \(c_i'\) on \(Z\) and zero on its complement, and let
\(P_0\) project onto the tail. By parity orthogonality the linear term in the
combined inequality is \(\langle V,L(A+Y)-2P_0\rangle\). Put
\(\epsilon=24-(24-F)/s^2\). If \(a_i/s\ge b\) and \(LU/s<4\), the centered
coefficient has squared norm at most
\[
 \frac{96}{25}+L^2 J^2,\qquad
 J=\frac{\epsilon+(U/s)^2}{1+b}.
\]
Indeed the squared norm before centering is
\(L^2\sum_Z(1-a_i/s)^2+(Lt/s-2)^2\), the trace is \(-2\), and
\(\sum_Z(1-a_i/s)\le J\). Thus \(t^2-Lt+2F+\sqrt{F(96/25+L^2J^2)}\ge0\). The
replay checks the hypotheses, monotonicity on \([0,U]\) and a negative value at
the proposed new upper bound. The two triples \((b,L,T)\) are
\((81/100,9/5,1/40)\) and \((19/20,97/50,11/500)\). Hence \(t<T=11/500\).

### Common-state caps on the largest deficits

Choose a maximizing rectangle \(R\), the tensor product of two local
two-planes, and let \(r\) be the maximum absolute rectangle coefficient of
\(Y\). Set \(\delta=1-r^2\). At most nine eigenvalues of either sign have
magnitudes strictly above \(r\) by the rank-two incidence argument. The
argument uses the standard cohomology ring of
\(\mathbb{RP}^4\times\mathbb{RP}^4\) over \(\mathbb F_2\) and Whitney sum,
tensor-line and rank axioms for Stiefel–Whitney classes. For the rank-nine
bundle \(S_{[x],[y]}=x\otimes\mathbb R^5+\mathbb R^5\otimes y\), \(w(S)^{-1}\)
has nonzero degree-seven term \(p^4q^3+p^3q^4\). A rank-nine subbundle of a
trivial bundle of rank at most 15 would have a complement of rank at most six,
so projection onto the complement of a ten-dimensional spectral subspace must
have a kernel vector in some \(S_{[x],[y]}\). Such a vector has real Schmidt
rank at most two and hence absolute \(Y\) Rayleigh quotient at most \(r\). This
proves the count. There are therefore six reserved squared deficits at least
\(\delta\) on \(Z\), with three on each sign.

For any 18 eigendirections, write \(v\) for the sum of their diagonal entries
of \(V\). The other seven entries have squared sum at least \(v^2/7\) by trace
zero. The 18 squared magnitudes sum to at most \(18+2v+F-v^2/7\), which is at
most \(18+2b_{18}+7F/25\). Here \(v\le b_{18}<7\), and \(b_{18}\) is an upper
rounding. To see that the displayed bound remains valid with the rounding,
first evaluate \(2v-v^2/7\) at the exact radical \(\sqrt{126F/25}\) and then
round up its linear term.

Let \(I\subseteq Z\) be a set of \(j=0,1,2\) directions. Among the remaining
directions select \(6-j\) reserved deficits at least \(\delta\). The other 18
raw squared magnitudes have the common-state cap above, and the tail has square
at most \(T^2\). Subtracting these caps from \(e\ge24-F\) gives
\[
 \sum_{i\in I}(1-a_i^2/s^2)\le 6d-(6-j)\delta,\qquad
 d=1-\frac{6-2b_{18}-(32/25)F-T^2}{6s^2}.
\]
In particular \(\delta\le d\). The cases \(j=1,2\) bound the largest
individual deficit and the sum of the largest two. The chosen directions can
depend on \(X\) because the centered diagonal cap is uniform over all 18
directions.

### Inverse-Gram bound with Bob transpose

Write \(P\) for the projection onto \(R\), \(P_N\) for the projection onto the
product of its two local orthogonal complements, and call the remaining
12-dimensional space the wings. By maximization, the block between \(R\) and
the wings vanishes. Indeed with one plane fixed, the other maximizing two-plane
reduces the corresponding real skew form at its largest singular value. Use
\(Q=PXP\), \(B=P_NXP\), \(u=\|B\|_F^2\) and \(z=s^2\). Then
\(Q^2=z(1-\delta)P\), \(B^*B\preceq z\delta I_R\), and
\(P+XPX=(1+z(1-\delta))P+(QB^*+BQ)+BB^*\).

Since \(I+V\) is positive definite by \(F<1\), \(I+V\pm X\succeq0\) imply
\(X(I+V)^{-1}X\preceq I+V\) by conjugation and squaring a self-adjoint
contraction. Also \((I+V)^{-1}\succeq I-V\) by the scalar reciprocal inequality
on the spectrum of \(V\). Tracing the resulting inequality against \(P\) yields
\[
 4z(1-\delta)+u\le4+\langle V,P+XPX\rangle .
\]
This step uses positivity of both signs of the same state.

For a local rank-two orthogonal projection, its squared norm in the inverse
local port frame is at most \(7/5\). The frame eigenvalues are \(1,3/2,4\) on
the off-diagonal, traceless diagonal and scalar sectors. The scalar mass is
\(4/5\), and assigning the rest to weight 1 gives the stated estimate. The
frame on even tensors is the tensor product. Centering \(P\) removes \(1/25\)
from its inverse-frame squared norm, giving \(48/25\). Thus
\(|\langle V,P\rangle|\le J_R\) with \(J_R\) the upper rounding of
\(M_0\sqrt{129(48/25)}\). If \(w=\operatorname{tr}(XPX)\), then
\(0\le w\le 4z\) and \(\|XPX\|_F^2\le zw\) because \(XPX\) has rank at most
four and eigenvalues in \([0,z]\). The centered squared norm is therefore at
most \(zw-w^2/25\le (84/25)z^2\). The trace estimate first gives
\(u\le4z(\delta-h)\) for \(h=1-(1+(J_R+zb_4)/4)/z\).

To refine \(h\), set \(\ell=7/4\) and \(\alpha=1+z(1-\delta)-\ell\ge0\). Pair
\(V\) with \(\ell P\) in the inverse frame and pair the remainder in Frobenius
norm. In the basis adapted to the two planes, the cross term \(W=QB^*+BQ\) has
support in \(R\leftrightarrow N\). Bob transpose exchanges that support with
the off-diagonal wing blocks. These supports are disjoint, so
\[
 \left\|\tfrac12(W+W^\Gamma)\right\|_F^2
 =\tfrac12\|W\|_F^2=z(1-\delta)u .
\]
Bob transpose commutes with real local orthogonal changes of basis. The even
cross term remains orthogonal to \(P\), \(I\) and the even projection of
\(BB^*\), whose support is in \(N\leftrightarrow N\). The centered \(P\) and
centered even part of \(BB^*\) have inner product \(-4u/25\). Finally,
\(\|BB^*\|_F^2\le z\delta u\). Dropping the nonpositive product with \(\alpha\)
gives
\[
 \big\|\big(P+XPX-\ell P\big)_{\mathrm{even,centered}}\big\|_F^2
 \le \frac{84}{25}\alpha^2+z(1+d)u .
\]
Substitute \(u\le4z(\delta-h)\) and maximize this convex quadratic bound on
\([h,d]\) at its endpoints. Calling the maximum \(J\), update \(h\) to the
greater of its previous value and
\(1-(1+(\ell J_R+\overline{\sqrt{FJ}})/4)/z\). Either bound holds for the same
state. The replay uses eight updates and upper rational roundings throughout.

### Wing and product-vector inequalities

The following estimates use block exchange, signed trace and the two-rectangle
estimate. [Strict-gap proof](flat-product-ppt-strict-gap.md)

The wing compression of \(Y\) has diagonal blocks \(J_A\otimes K\) and
\(J\otimes J_U\) with three-dimensional skew factors \(K,J\), and off-diagonal
block of Frobenius norm \(\sqrt u/s\). Put
\(k=\max(\|K\|_{\rm op},\|J\|_{\rm op})\le r\). The intersection of the wings,
\(Z\), and the kernel of the block mapping the wings into \(N\) has dimension
at least \(12-1-9=2\). On this intersection \(Y\) agrees with the wing
compression. The one- and two-direction bounds with \(D=6d\) imply individual
squared singular deficits at most \(D-5\delta\) and their sum at most
\(D-4\delta\), by the min-max and trace variational principles applied to the
two largest singular values. The two deficits can be increased as needed to
reach the total \(D-4\delta\) while each stays below \(D-5\delta\), since
\(D\ge6\delta\). On that line segment concavity places the minimum of the sum
of square roots at an endpoint, with deficits \(\delta\) and \(D-5\delta\).
Thus
\[
 \sigma_1+\sigma_2\ge \sqrt{1-\delta}+\sqrt{1-D+5\delta}.
\]
The block triangle bound excludes \(k<\sqrt{2\delta}\) because it would give
\(\sigma_1+\sigma_2<5\sqrt{2\delta}\le 3/2\), while the lower bound exceeds
\(8/5\). Thus \(k\ge\sqrt u/(s\sqrt2)\) and the signed trace estimate
\(\sigma_1+\sigma_2\le2k+\sqrt{2u}/s\) applies. It gives
\[
 k\ge K_h(\delta)=\tfrac12(\sqrt{1-\delta}+\sqrt{1-D+5\delta})-\sqrt{2(\delta-h)}.
\]

Exchange the factors if necessary so that \(K\) has norm \(k\). Use its
two-plane and its kernel line in the three-dimensional space. The
two-dimensional tensor plane formed by the kernel line and the opposite
factor's original two-plane meets \(Z\) in a product vector. Its image under
\(Y\) has squared norm at most \(\delta+2(1-k^2)\). In detail, the two
rectangles of coefficients \(r,k\) give weighted blocks into a
three-dimensional output space. The sum of the two positive semidefinite output
products divided by \(1-r^2\) and \(1-k^2\), respectively, is bounded by
identity by contraction. Each block has rank at most two. Moving the
kernel-line index using Bob alternation identifies the sum of the unweighted
output traces with the image norm squared. Applying the total rank-three trace
cap and the second block's rank-two cap yields the stated bound.

The product vector has zero expectation for \(Y\). If \(p,q\) are the largest
squared deficits on the two signs in \(Z\), its spectral support excludes the
open interval with endpoints \(-\sqrt{1-q},\sqrt{1-p}\). The quadratic with
these roots gives squared image norm at least \(\sqrt{(1-p)(1-q)}\). The
reserved deficits give \(p,q\ge\delta\), and the new two-direction bound gives
\(p+q\le D-4\delta\). Using \((p-\delta)(q-\delta)\ge0\) gives the necessary
inequality
\[
 f_h(\delta)=\sqrt{(1-\delta)(1-D+5\delta)}-\delta-2+2K_h(\delta)^2\le0 .
\]
On \([h,d]\) the product radical exceeds \(4/5\), and its derivative is at most
\((4+D)/(2\cdot4/5)<3\). Each square root in \(K_h\) exceeds \(4/5\) and
\(\sqrt{2(\delta-h)}\le3/10\), so \(K_h>1/2\). Also \(K_h'\le25/16-10/3<-1\) in
the interior by \(d\le9/200\). Hence \(f_h'<0\) in the interior, with
continuity at \(h\). At \(d\) the two radicals have identical argument \(1-d\)
because \(D=6d\). The required sign is the sign of
\[
 f_h(d)=1-4h-4\sqrt{2(d-h)(1-d)}.
\]
The replay verifies \(1-4h>0\) and \((1-4h)^2-32(d-h)(1-d)>2331/10^7\) at
\(m=1/14060\). This contradicts the necessary inequality.

### Extending the sufficient width to \(1/12797\)

Use the same port energy, even norm and Schmidt caps with \(M_0=25/12797\).
The exact sign-count checks and the two tail passes with
\((b,L,T)=(81/100,9/5,29/1000)\) and \((19/20,97/50,1/40)\)
give the 24-direction subspace \(Z\) with tail bound \(T=1/40\).
Use this \(T\) in \(d\), with the same six reserved deficits and the
\(j=0,1,2\) bounds. The finite incidence class calculation and alternating
block identities have their own exact replay. [Strict-gap proof](flat-product-ppt-strict-gap.md)

#### Refining the rectangle trace

Use the same initial bound \(u\le4z(\delta-h)\) and choose \(\ell=173/100\).
The centered even part of \(BB^*\) has squared norm at most
\(z\delta u-u^2/25\) by \(B^*B\preceq z\delta I_R\). Its cross term with
\(\alpha(P-4I/25)\) is \(-8\alpha u/25\). The cross block from \(R\) to the
interior contributes \(z(1-\delta)u\) after even projection, as above.
Together these give
\[
 \big\|\big(P+XPX-\ell P\big)_{\mathrm{even,centered}}\big\|_F^2
 \le (84/25)\alpha^2+(z-8\alpha/25)u-u^2/25 .
\]
The coefficient of \(u\) is at most \(z-8[1+z(1-d)-\ell]/25\), which is
positive by the replay. Drop the last term, substitute \(u\le4z(\delta-h)\)
and use the maximum of the resulting convex quadratic at \(h,d\). Apply the
same update to \(h\) for eight iterations. Write \(Q\) for the wing compression
of \(Y\), \(\mathcal U\) for its off-diagonal block, and
\(\omega=\|\mathcal U\|_F\). The Bob-transpose exchange gives \(u=z\omega^2\),
so the refined bound is \(\omega^2\le4(\delta-h)\).

#### Wing trace and shared leakage rows

Write \(R=A_0\otimes U_0\), with local orthogonal complements \(B_0,W_0\).
The wings are \(H_L=A_0\otimes W_0\) and \(H_R=B_0\otimes U_0\),
and the interior is \(N=B_0\otimes W_0\).

Write \(Q=D_0+O\) with block diagonal \(D_0\). Its two diagonal blocks
are tensor products of a skew turn and a three-dimensional skew operator.
Exchange the factors if necessary so the stronger skew norm \(k\)
is in \(H_L\). The corresponding kernel subspace
\(H_0=A_0\otimes\mathbb R\lambda\subset H_L\) has dimension two. Its unit
local vector \(\lambda\) spans the kernel of that three-dimensional skew
operator. Let \(\gamma=\|P_{H_0}\mathcal U\|_F^2\) and
\(u_1=\|P_{H_L\ominus H_0}\mathcal U\|_F=\sqrt{\omega^2-\gamma}\).

The subspace \(H_L\oplus H_R\) meets \(Z\) and the kernel of the map into
\(N\) in dimension at least two, by \(12-1-9=2\). On that intersection the
\(Y\) action is its wing compression. The \(j=1,2\) deficit bounds and
concavity of the square root give
\(\sigma_1(Q)+\sigma_2(Q)\ge\sqrt{1-\delta}+\sqrt{1-D+5\delta}\).
These radicals exceed \(4/5\). If \(k<\sqrt{2\delta}\), the wing triangle
bound gives a sum less than \(5\sqrt{2\delta}\le8/5\).
Thus \(u_1\le\omega\le\sqrt2 k\).

Take the signed rank-two spectral projector \(S\) for the two largest
absolute eigenvalues of \(Q\). Set \(v=\operatorname{tr}(P_{H_0}S^2)\),
\(x=\|S_{H_0,H_R}\|_F\) and
\(b=\|S_{H_L\ominus H_0,H_R}\|_F\). Then \(x^2\le v\),
and the squared Frobenius norm of the compression of \(S\) to
\(H_0^\perp\) in the wings is
\(2-2v+\|S_{H_0,H_0}\|_F^2\le2-v-x^2\).
The diagonal trace is at most \(k(2-v)\) from the two signed Rayleigh
quotients. It is also at most
\(2k\sqrt{2-v-x^2-2b^2}\) by the nuclear norm bound on two rank-at-most-two
diagonal blocks in that compression. Using
\(2\sqrt{q}\le1+q\) and \(2b^2\ge2\sqrt2 b-1\), the diagonal trace is
bounded by
\[
 k(2-v)+k\min(0,\,2-x^2-2\sqrt2 b).
\]
After adding \(2bu_1\), this piecewise-linear upper bound takes its
maximum at \(b=(2-x^2)/(2\sqrt2)\), since \(u_1\le\sqrt2 k\).
Adding the kernel cross trace \(2x\sqrt\gamma\), using \(v\ge x^2\)
and completing the square gives
\[
 \sigma_1(Q)+\sigma_2(Q)
 \le 2k+\sqrt2 u_1+\frac{\gamma}{k+u_1/\sqrt2}.
\]
The same estimate with the loss omitted gives the initial
\(k\ge K(\delta)\), where
\[
 w_\delta=\sqrt{2(\delta-h)},\quad
 K(\delta)=\tfrac12\bigl(\sqrt{1-\delta}+\sqrt{1-D+5\delta}\bigr)-w_\delta.
\]
Indeed, substituting \(\gamma=\omega^2-u_1^2\) and using \(k\ge\omega/\sqrt2\)
bounds the right-hand side of the trace estimate by \(2k+\sqrt2\omega\).

The two-dimensional space \(A_0\otimes\mathbb R\lambda\) meets \(Z\) in a unit product tensor
\(a\otimes\lambda\). Its image lies in \(B_0\otimes(W_0'\oplus U_0)\),
where \(W_0'=W_0\ominus\mathbb R\lambda\). Let \(G_1,G_2\) be the
two leakage maps from \(a\otimes U_0, a\otimes W_0'\), respectively,
to \(B_0\otimes\mathbb R\lambda\). Moving \(\lambda\) across the Bob
indices gives \(\|Y(a\otimes\lambda)\|^2=\|G_1\|_F^2+\|G_2\|_F^2\).
The same exchange identifies \(G_1\), up to transpose and sign, with the
rows indexed by \(a\otimes\lambda\) in \(\mathcal U\). Consequently
\(\|G_1\|_F^2\le\gamma\).
The compression of \(Y\) to \(A_0\otimes W_0'\) has square \(k^2 I\).
Contraction leaves squared norm at most \(1-k^2\) per unit column for its
coupling out of that rectangle. Restricting to the two columns in
\(a\otimes W_0'\) gives \(\|G_2\|_F^2\le2(1-k^2)\).
For the opposite-sign largest deficits \(p,q\) on \(Z\), the zero product
expectation and the quadratic with roots \(\sqrt{1-p},-\sqrt{1-q}\)
give squared image norm at least \(\sqrt{(1-p)(1-q)}\).
Using \(p,q\ge\delta\) and \(p+q\le D-4\delta\) yields
\[
 \gamma\ge P(\delta)-2+2k^2,\qquad
 P(\delta)=\sqrt{(1-\delta)(1-D+5\delta)}.
\]

#### Endpoint contradiction

Choose \(\bar w\ge\sqrt{2(d-h)}\) and \(k_0\le K(d)\) by rational
outward rounding. The scalar guards give \(\bar w<k_0\),
\(P'(\delta)<3\), and \(K'(\delta)\le-25/16\) on \((h,d]\).
In the latter estimate, \(w_\delta\le8/25\) and the two leading radicals
exceed \(4/5\). Continuity includes \(h\).

Since \(u_1/\sqrt2\le a_1=\sqrt{w_\delta^2-\gamma/2}\),
the wing trace bound can use \(a_1\) in place of \(u_1/\sqrt2\) after
dividing by two. Indeed \(a\mapsto a+\gamma/[2(k+a)]\) increases for
\(a\ge0\) because \(\gamma\le2w_\delta^2<2k^2\).
The loss relative to the previous bound \(k+w_\delta\) is
\[
 (w_\delta-a_1)\frac{k-w_\delta}{k+a_1}
 \ \ge\ c\gamma,\qquad c=\frac{k_0-\bar w}{4\bar w(k_0+\bar w)}.
\]
This follows from \(w_\delta-a_1=\gamma/[2(w_\delta+a_1)]\),
\(k\ge k_0\), and \(w_\delta\le\bar w\). If \(w_\delta=0\), both sides
of the loss bound are zero. Thus \(e=k-K(\delta)\ge c\gamma\).

The derivative of \(P(\delta)-2+2K(\delta)^2\) is below
\(3-4k_0(25/16)<0\). Its minimum is at \(d\), where it is at least
\(g_0=2k_0^2-1-d\). Since \(k+K(\delta)\ge2k_0\),
\[
 \gamma\ge g_0+4k_0e,\qquad
 e\ge c\,g_0+4ck_0e.
\]
The exact rational guards give
\(2498/10^8<g_0<2499/10^8\) and
\(13846/10^4<4ck_0<13847/10^4\). The final inequality contradicts
\(e\ge0\). This step uses the same leakage rows in both inequalities.
At \(1/12796\), the same rounding gives a negative seed, so the argument
fails its seed guard. At \(1/12797\), the earlier squared-margin test
evaluated with these refined rectangle bounds is negative. The shared
leakage estimate gives the contradiction at this width.

### Quadratic trace coupling for the common state

With the same 48 traded ports at half-width \(m\) and the other 352
at \(m/2\), the unconditional projector probabilities centered at
\(1/25\) imply \(\operatorname{tr}(\rho^2)<49/625\) whenever
\(m\le1/12773\). For effects \(Q_\alpha/16\), the center is \(1/400\)
and the two endpoint half-widths are \(1/204368,1/408736\).
Take \(M_0=25/12773\) in the preceding deficit bounds, with the same
\(F=123M_0^2\), \(E=129M_0^2\), \(s=1+(824633/100000)M_0\) and
\(z=s^2\).

Write \(A=I+V\), \(t=\operatorname{tr}(VP)\),
\(L=\|XP\|_F^2=4z(1-\delta)+u\), and
\(\phi=\langle V,XPX\rangle\). The bound \(F<1\) gives \(A\succ0\).
The two PSD signs give \(XA^{-1}X\preceq A\).
Apply Hilbert–Schmidt Cauchy–Schwarz to \(A^{-1/2}XP\) and \(A^{1/2}XP\).
For the same rectangle and even correction this yields
\[
 L^2\le \operatorname{tr}(PX A^{-1}XP)
          \operatorname{tr}(PX A XP)
       \le (4+t)(L+\phi).
\]
Equivalently,
\[
 L+\frac{(L-4-t)^2}{4+t}\le4+t+\phi.
\]
The first inequality also holds for any orthogonal projection \(P\),
with \(4\) replaced by its rank. In probability units, if
\(E_\rho=(\rho+\rho^\Gamma)/2\) and \(O_\rho=(\rho-\rho^\Gamma)/2\),
it reads
\[
 \bigl(\operatorname{tr}(P O_\rho^2)\bigr)^2
 \le \operatorname{tr}(P E_\rho)\,
      \operatorname{tr}(P O_\rho E_\rho O_\rho).
\]

Use \(\ell=173/100\) and the centered even remainder from the
inverse-Gram argument. With \(\alpha=1+z(1-\delta)-\ell\), retain
the full squared-norm bound
\[
 B(\delta,u)=\tfrac{84}{25}\alpha^2+
              (z-\tfrac8{25}\alpha)u-\tfrac1{25}u^2.
\]
For \(0\le\delta\le d\) and \(0\le u\le4zd\), the replay checks
\(z-\tfrac8{25}(1+z-\ell)-\tfrac8{25}zd>0\), a lower bound on
\(\partial_u B\). A current valid \(h\) gives \(h\le\delta\le d\)
and \(u\le4z(\delta-h)\). After substituting this upper bound for \(u\),
the coefficient of \(\delta^2\) is \(4z^2\). Thus the maximum of the
resulting quadratic occurs at \(h\) or \(d\). Write \(J\) for this
maximum, \(J_R\) for the rounded inverse-frame trace cap, and
\(b=\ell J_R+\overline{\sqrt{FJ}}\). Then \(t+\phi\le b\).

Set \(a=4+J_R\). For \(L\ge a\), the function
\(x\mapsto (L-x)^2/x\) decreases for \(0<x\le L\). Since
\(4+t\le a\), the trace inequality implies
\(L+(L-a)^2/a\le4+b\), or \(L(L-a)\le a(b-J_R)\). For
\(L\le a\), the same upper cap below holds because \(b\ge J_R\).
In both cases,
\[
 L\le L_{\rm cap}=\frac{a+\overline{\sqrt{a^2+4a(b-J_R)}}}{2}.
\]
Replace \(h\) by \(\max(h,1-L_{\rm cap}/(4z))\).
This retains \(\omega^2\le4(\delta-h)\) for the shared wing leakage.

Eight updates with rational outward rounding give
\[
 d=\frac{23977859249200439737}{505375646635629187500},\qquad
 h=\frac{21049943732185330673}{1347668391028344500000}.
\]
The preceding wing and product-vector inequalities now give
\(2355/10^8<g_0<2356/10^8\) and
\(13854/10^4<4ck_0<13855/10^4\). The contradiction excludes raw
purity at least 49. The width \(1/12772\) gives a negative seed with
these constants. This seed calculation leaves that endpoint open.
Compactness gives \(1/12773<m_*\). The exact ray below continues to
bound \(m_*\) from above.

### Conditioning the tail estimate on the proposed upper bound

At \(M_0=25/12769\) the same sign-count guards force 12 large
eigenvalues of each sign under the raw purity contradiction hypothesis.
The remaining eigenvalue \(t\) may vanish, so this covers both ranks 24
and 25 of \(X\). Write \(U\) for the current upper bound on \(t\), starting
at \(s/2\). To exclude \(t\ge T\), use \(0<T<U<L/2\) and \(LU/s<2\).
On \([T,U]\), \(Lt-t^2-2F\) increases and \((Lt/s-2)^2\) decreases.
The centered norm calculation in the small-eigenvalue bound therefore gives
\[
 LT-T^2-2F \le
 \sqrt{F\bigl[96/25-4LT/s+(LT/s)^2+L^2J^2\bigr]},\qquad
 J=\frac{\epsilon+(U/s)^2}{1+b}.
\]
The same-state identity \(\langle V,Y\rangle=0\) supplies the coefficient
whose squared norm contains \((Lt/s-2)^2\). The replay checks positive
left sides and the strict reverse squared inequalities for
\((b,L,T)=(81/100,9/5,27/1000)\) and \((19/20,97/50,119/5000)\), using
the first bound as \(U\) in the second pass.

Use \(T=119/5000\) in the 18-direction deficit estimate and apply the same
eight quadratic rectangle updates. The shared leakage rows give
\(850/10^8<g_0<851/10^8\) and \(13854/10^4<4ck_0<13855/10^4\).
The endpoint contradiction gives strict purity below \(49/625\) for
\(m\le1/12769\) by nesting the boxes. At this endpoint the half-widths for
\(Q_\alpha/16\) are \(1/204304,1/408608\). At \(1/12768\) the same
calculation has a negative seed and leaves the purity bound open.

### Using the interior term in the rectangle estimate

For the same fixed traded mask, the sufficient true probability width is
\(1/12433\). Let \(M_0=25/12433\). Use \(F=123M_0^2\), \(E=129M_0^2\),
\(s=1+(824633/100000)M_0\) and \(z=s^2\) as above. Assume raw purity at
least 49. The sign-count bounds give the two sets of twelve large
magnitudes on \(Z\), with a nonnegative tail \(t\). The rank-two
incidence argument applies to \(Y=X/s\). [Rank-two incidence](flat-product-ppt-strict-gap.md#explicit-purity-gap)

#### Joint tail and energy bound

With a current tail cap \(U\), choose \(b,L\) as in the small-eigenvalue
bound, so \(sb\le a_i\) and \(L\le1+v_i+a_i\) on \(Z\). Set
\(r_i=1-a_i/s\) and \(R_b=(1-b)[24+(U^2-24+F)/z]/(1+b)\). Since
\(r_i^2\le(1-b)r_i\) and \(r_i(1+a_i/s)=1-a_i^2/z\), the energy
requirement \(\operatorname{tr}X^2\ge24-F\) gives
\(\sum_Z r_i^2\le R_b\).

Use \(A=-\operatorname{sgn}(X)\) on \(Z\), zero on the tail, and let
\(q_i\) be the diagonal of \(A+Y\) in the same eigenbasis.
The tail argument gives
\(Lt-t^2-2F\le L\langle V,A+Y\rangle-2v_0\), where \(v_0\) is the
tail diagonal of \(V\). The sums on \(Z\) of the \(v_i\) and \(q_i\)
are \(-v_0\) and \(-t/s\). Centering both vectors on \(Z\) bounds their
squared norms by \(F-25v_0^2/24\) and \(R_b\). The pairing on the full 25
directions adds \(25v_0t/(24s)\) to the centered pairing. Therefore
\[
 Lt-t^2-2F\le (ct-2)v_0+
 L\sqrt{(F-25v_0^2/24)R_b},\qquad c=\frac{25L}{24s}.
\]
Cover \([-b_1,b_1]\) by clipped grid intervals \([a,e]\) of step
\(1/10000\), where \(b_j\) is the upper rounding of
\(\sqrt{j(25-j)F/25}\). Each interval is on one side of zero. In the
interval the residual \(B=F-(25/24)\min(a^2,e^2)\) bounds the first
squared norm. If \(B<0\), the interval is infeasible. Since \(cU<2\),
\((L-ca)t-t^2\le A_0=2F-2a+L\overline{\sqrt{BR_b}}\).
The replay checks \(L-ca>2U\) before using this bound.
If \(A_0<0\), this guard makes the interval infeasible.
Inverting the increasing quadratic gives a tail cap
\[
 T_{[a,e]}=\min\!\left(U,\frac{2A_0}{L-ca+
 \underline{\sqrt{(L-ca)^2-4A_0}}}\right).
\]
Use the maximum of these caps, rounded up and clipped at \(U\), for the
next pass. The replay uses four passes from \(U=s/2\).

For a selected set of 18 directions in \(Z\) with diagonal sum \(v\),
centered Cauchy–Schwarz on \(Z\) gives
\[
 v\le g(v_0)=-3v_0/4+\sqrt{(9/2)(F-25v_0^2/24)} .
\]
The function increases up to \(-\sqrt{18F/175}\) and decreases after it
on its domain. Upper bound it by the appropriate endpoint on each
interval, or by \(b_{18}\) on intervals meeting the outward enclosure
of the critical point. Call this bound \(\bar v\). The remaining six
diagonals on \(Z\) have squared mass at least \((v+v_0)^2/6\) by their
sum. Consequently the selected squared magnitudes plus the squared tail
are bounded by
\[
 18+2\bar v+F-\min_{x\in[a,e]}\left(x^2+
 \frac{(\bar v+x)^2}{6}\right)+T_{[a,e]}^2.
\]
Here \(v\mapsto 2v-(v+v_0)^2/6\) is increasing for \(v\le\bar v\)
by the checked inequality \(\bar v+e<6\). The penalty is minimized
by clamping \(-\bar v/7\) to \([a,e]\). Let \(J_{18}\) be the maximum
in the last pass. Define \(d=1-(24-F-J_{18})/(6z)\). The six reserved
squared deficits from a maximizing rectangle still give the bounds
\(6d-(6-j)\delta\) on the sum of any \(j=0,1,2\) specified deficits.
Indeed, complete those \(j\) directions to six with reserved directions,
then apply \(J_{18}\) to the other 18 and the tail.

#### Rectangle trace with the interior term

For the maximizing rectangle \(P=P_A\otimes P_B\), let
\(L_R=\|XP\|_F^2=4z(1-\delta)+u\), where \(u\) is the squared norm
of the coupling to the interior. Use the centered even part of
\(P+XPX\) in the invariant inverse-frame metric
\[
 \|D\|_*^2=\|D\|_F^2-\tfrac3{20}
   \bigl(\|\operatorname{Tr}_A D\|_F^2+\|\operatorname{Tr}_B D\|_F^2\bigr).
\]
This bounds the true inverse-frame norm from above. The local frame
dominates \(I+3\Pi\), with \(\Pi\) the scalar projection, by its
eigenvalues \(1,3/2,4\). Tensoring and inverting gives the stated metric
on centered tensors. Thus \(|\langle V,D\rangle|\le\sqrt E\,\|D\|_*\).

Write the centered even observable as \(\alpha P_c+W_e+D_c\), with
\(\alpha=1+z(1-\delta)\), \(W_e\) the even cross term and \(D_c\) the
centered even part of the interior product. As above
\(\|W_e\|_F^2=z(1-\delta)u\). Its partial traces vanish and it is
orthogonal to the other terms. One has \(\|P_c\|_*^2=48/25\) and the
metric pairing of \(P_c\) and \(D_c\) equals \(2u/25\) because their
Frobenius pairing is \(-4u/25\) and each partial-trace pairing is \(-4u/5\).
Each uncentered partial trace of the interior product has trace \(u\)
on a three-plane, so its squared norm is at least \(u^2/3\).
Using the centered version of that estimate and the bound
\(B^*B\preceq z\delta P\) for the interior block \(B\) gives
\(\|D_c\|_*^2\le z\delta u-2u^2/25\). With \(H=1+L_R/4\), substitution
of \(\alpha=H-u/4\) gives
\[
 \|\alpha P_c+W_e+D_c\|_*^2\le
 \tfrac{48}{25}H^2+(z-\tfrac45 H)u .
\]
For \(L_R\ge4\), set \(\kappa=8/5-z>0\) and
\(J=\overline{\sqrt{48E/25}}\). The tangent bound
\(\sqrt{y-x}\le\sqrt y-x/(2\sqrt y)\), with
\(y=J^2H^2\) and \(x=E\kappa u\), gives
\[
 \langle V,P+XPX\rangle\le JH-\eta u,\qquad
 \eta=\frac{E\kappa}{2J(1+z)} ,
\]
since \(H\le1+z\).

Set \(a=4+J\) and \(\theta=a\eta/(4z)\). For \(L_R\ge a\), apply the
preceding two-sign PSD inequality with \(4+\operatorname{tr}(VP)\le a\).
The map \(x\mapsto(L_R-x)^2/x\) decreases for \(0<x\le L_R\), so
\[
 L_R+(L_R-a)^2/a\le4+JH-\eta u .
\]
It follows that \(L_R(a^2/4-L_R)\ge a\eta u\), and \(L_R\le4z\)
gives \(L_R+\theta u\le a^2/4\). For \(L_R\le a\), the same conclusion
follows from the checked \(a+4z\theta\le a^2/4\) and \(u\le4z\).
Thus with \(h=1-a^2/(16z)\) the wing leakage obeys
\[
 \omega^2=\frac{u}{z}\le\frac{4(\delta-h)}{1+\theta}.
\]

In the shared leakage argument use
\(w_\delta=\sqrt{2(\delta-h)/(1+\theta)}\). The same endpoint derivative
bound \(K'(\delta)\le-25/16\) follows from
\((1+\theta)\bar w\le8/25\), since \(w'_\delta=1/[(1+\theta)w_\delta]\)
for \(\delta>h\). The other wing and product-vector estimates give
the same two inequalities with
\(c=(k_0-\bar w)/(4\bar w(k_0+\bar w))\). The exact replay gives
\(3012/10^8<2k_0^2-1-d<3013/10^8\) and
\(13969/10^4<4ck_0<13970/10^4\). The shared leakage contradiction
excludes raw purity at least 49. Nesting extends the conclusion to
all \(0\le m\le1/12433\). Compactness gives \(m_*>1/12433\).
This choice of tangent coefficient gives a negative seed at \(1/12432\).

### Sharpening the tangent on the active rectangle branch

Set \(M_0=25/12432\) in the same fixed-mask proof. The tangent is used
only for \(L_R\ge a=4+J\), where \(H\ge1+a/4\). Keeping the full interior
term in the squared norm bound gives
\[
 \langle V,P+XPX\rangle
 \le JH-\frac{E}{2J}\left(\frac45-\frac{z}{H}\right)u
 \le JH-\eta_{\rm sharp}u,\qquad
 \eta_{\rm sharp}=\frac{E}{2J}\left(\frac45-\frac{z}{1+a/4}\right)>0.
\]
The second bound uses that \(4/5-z/H\) increases with \(H>0\).
Use \(\theta=a\eta_{\rm sharp}/(4z)\) in the same rectangle and leakage
inequalities. On \(L_R\le a\), the checked guard \(a+4z\theta\le a^2/4\)
again gives \(L_R+\theta u\le a^2/4\). The four-pass tail bound, the
reserved deficits and \(h=1-a^2/(16z)\) use the preceding formulas.

The replay checks the derivative and leakage guards and gives
\[
 \frac{1176}{10^8}<2k_0^2-1-d<\frac{1177}{10^8},\qquad
 \frac{139687133}{10^8}<4ck_0<\frac{139687134}{10^8}.
\]
The positive seed and feedback greater than one give the same shared
leakage contradiction. Nesting the probability boxes yields
\(\operatorname{tr}(\rho^2)<49/625\) for every \(0\le m\le1/12432\).
With the odd slope \(824633/100000\), the sharpened tangent gives a
negative seed at \(1/12431\).

### A shifted odd dual for the common-state endpoint

Keep the traded mask and let \(M=25m\). The sharp energy bounds give
\(\|V\|_{\rm F}^2\le123M^2\) and \(\|y\|_2^2\le129M^2\).
For \(X\ne0\) take the extremal unit eigenvector \(z\) and the Schmidt-capped
reshape \(Z\) from the positivity argument. Use the same \(u,h,q\) as in the
inverse-frame calculation, and \(g=1-2u\), \(d=h-2/5\).
Set \(r_\alpha=z^{\mathsf T}Q_\alpha z\), \(r_0=r-\mathbf1/25\).
The canonical inverse-frame weights \(w\) above satisfy
\(w\cdot y=z^{\mathsf T}Vz\). Since \(\sum_\alpha y_\alpha=0\), the term
\(r_0\cdot y\) equals \(r\cdot y\). The overlaps \(r_\alpha\) sum to 16,
and the wide overlaps sum to at most 2 by the traded mask's projector
sum \(2(I-|4,4\rangle\langle4,4|)\). With the two widths this gives
\(|r_0\cdot y|\le9M\).

For \(L=47/200\) let \(v=w-Lr_0\). The inverse-frame identities give
\[
\begin{aligned}
 \|w\|^2&=1/2+1/225+u/3-11h/36+q/9,\\
 \langle w,r_0\rangle&=23/50+u/2,\\
 \|r_0\|^2&=3/4+3u/2+3h/4+q/4-16/25.
\end{aligned}
\]
Here the centering uses \(\sum_\alpha w_\alpha=0\), which follows from
\(\mathcal S(I)=16I\) and \(\operatorname{tr}(P_0)=0\).
Expanding in \(g,d,q\) gives
\[
\begin{aligned}
 \|v\|^2&=k-ag-bd+cq, & k&=247/450-71L/50+29L^2/25,\\
 a&=1/6-L/2+3L^2/4, & b&=11/36-3L^2/4, & c&=1/9+L^2/4 .
\end{aligned}
\]
Thus \(|z^{\mathsf T}Vz|\le M(\sqrt{129\|v\|^2}+9L)\).

The earlier Cauchy estimate gives \(q\le7/50+g/10+3d/5\).
Both \(a-c/10\) and \(b-3c/5\) are positive. The resulting affine
bound evaluated at \((2/25,0)\) and \((0,1/25)\) covers
\(g\ge2/25\) or \(d\ge1/25\). Within the remaining rectangle take any
closed subrectangle with upper endpoints \(g_H,d_H\). The same Schmidt
tail \(t=1-\lambda_1-\lambda_2\) satisfies \(t\le2g\) and
\(g\ge2t(1-2t)\). Start with \(T=g_H/(2-8g_H)\) and twice replace it
with \(g_H/(2-4T)\). The starting bound follows from \(t\le2g_H\),
and each substitution follows from the second tail inequality and
\(t\le T<1/2\).

Put \(Z_0=2ZZ^{\mathsf T}Z\) and \(B=Z-Z_0\). In
\(\|B\|_{\rm F}^2=\sum_i\lambda_i(1-2\lambda_i)^2\), the leading two
terms are at most \(2t^2\), since their deficits from \(1/2\) sum to \(t\).
The three other terms total at most \(t-4(1-t)t^2/3\), since each
\(\lambda_i\le t\) there and \(\sum_{i>2}\lambda_i^2\ge t^2/3\).
It follows that
\[
 \|B\|_{\rm F}^2\le t[1+(2/3+4t/3)t]
 \le G=\frac{g_H}{2-4T}[1+(2/3+4T/3)T].
\]
Write \(m_{ij}=Z_{ij}^2\), with row and column populations \(r_i,c_j\)
and centered populations \(\alpha_i=r_i-1/5,\ \beta_j=c_j-1/5\).
Their total centered energy is \(d\). Each population is at most
\(1/5+\sqrt{4d/5}\) by Cauchy on the other four coordinates.
Using \(|(Z_0)_{ij}|^2\le2r_ic_j\), expand
\[
 \sum_{ij}m_{ij}r_ic_j
 =1/25+d/5+\sum_{ij}m_{ij}\alpha_i\beta_j
 \le1/25+d/5+(1/5+\sqrt{4d/5})d/2.
\]
The last bound follows from \(2\alpha_i\beta_j\le\alpha_i^2+\beta_j^2\)
and summing against \(m_{ij}\). Hence
\(\sum m_{ij}(Z_0)_{ij}^2\le A_0=2/25+(3/5+\sqrt{4d_H/5})d_H\).
Also \(m_{ij}\le\min(r_i,c_j)\le1/5+\sqrt{2d/5}\). Indeed, if both
populations exceed \(1/5+x\), their total centered energy is at least
\(5x^2/2\). From \(|(Z_0)_{ij}|\le(r_i+c_j)/\sqrt2\le\sqrt{2}/5+\sqrt d\)
and \(|B_{ij}|\le\sqrt G\), we have a second bound on each \(m_{ij}\).
The weighted triangle inequality now gives
\[
 q\le(\sqrt{A_0}+\sqrt{B_0})^2,\qquad
 B_0=G\min\!\left(1/5+\sqrt{2d_H/5},
                    (\sqrt{2/25}+\sqrt{d_H}+\sqrt G)^2\right).
\]

The replay uses the lower endpoints for \(-ag-bd\) and the upper
endpoints for the fourth-moment bound. It rounds roots up on a
\(10^{-12}\) rational grid. Bisection replaces each box with two closed
children whose union is the parent. It checks the resulting 2090
leaves of maximum depth 20 and the outer region against the strict
residual cap \(2401/8256\). For \(K=206/25\), we have \(K>9L\) and
\((K-9L)^2=129(2401/8256)\). Evaluating the appropriate PPT sign on
\(z\) yields \(\|X\|_{\rm op}\le1+KM\), which also holds for \(X=0\).

Use \(M_0=25(5/62152)\), \(F=123M_0^2\), \(E=129M_0^2\), and
\(s=1+(206/25)M_0\) in the preceding joint tail and sharpened tangent
arguments. These arguments use \(s\) as an upper bound on \(\|X\|_{\rm op}\)
and the replay rechecks their guards with this choice. At this endpoint,
the seed \(g_0=2k_0^2-1-d\) is strictly between \(1331837/10^{12}\)
and \(1331838/10^{12}\). The feedback \(4ck_0\) is strictly between
\(1396650727525/10^{12}\) and \(1396650727526/10^{12}\).
The shared leakage inequality \(e\ge c g_0+4ck_0e\), where \(e\ge0\)
and the leakage coefficient \(c>0\), is impossible. The endpoint caps
also apply to all smaller widths, so the exclusion holds throughout
the fixed-mask, common-state class at target purity or higher.

At \(1/12431\) the seed is also positive. At \(1/12430\) it lies between
\(-13831704/10^{12}\) and \(-13831703/10^{12}\) with feedback greater
than one, so the unweighted certificate does not exclude that endpoint.

### A weighted inverse-frame bound for the common-state endpoint

Use the same real PPT state, traded mask, Schmidt-capped probe and
centered even projection \(P_0=(zz^{\mathsf T}+(zz^{\mathsf T})^\Gamma)/2-I/25\).
Let \(\mathcal A\) be the signed product-projector readout on even matrices and
\(\mathcal S=\mathcal A^*\mathcal A\) its frame. For \(L=1/4\), the shifted
weights satisfy \(\mathcal A^*(w-Lr_0)=(I-L\mathcal S)P_0\).
Use \(H=(1-\theta)\mathcal S+\theta I\), with \(\theta=3/10\). The sharp
energies apply simultaneously to the same \(V\), hence
\[
 \langle V,HV\rangle=(1-\theta)\|y\|_2^2+\theta\|V\|_{\rm F}^2
 \le (636/5)M^2.
\]
Cauchy in this metric and the bound \(|r_0\cdot y|\le9M\) give
\[
 |z^{\mathsf T}Vz|\le M\bigl(\sqrt{(636/5)S}+9/4\bigr),\qquad
 S=\big\langle (I-L\mathcal S)P_0,H^{-1}(I-L\mathcal S)P_0\big\rangle .
\]
Equivalently, conjugation by \(I\otimes\operatorname{diag}(1,e_1,\ldots,e_4)\)
with independent signs preserves the mask, and the eleven occurring character
projections resolve this pairing into orthogonal terms. They project onto
Bob-diagonal blocks and the ten symmetric Bob off-diagonal blocks. The
direct weighted pairing already sums all those terms.

The local frame has eigenvalues \(1,3/2,4\) on the off-diagonal,
traceless diagonal and scalar spaces. The squared components of \(P_0\)
in the tensor frame are
\[
\begin{array}{c|c|c}
 f&\|(P_0)_f\|_{\rm F}^2&(1-Lf)^2/((1-\theta)f+\theta)\\ \hline
 1&(1+u)/2-h+q&9/16\\
 3/2&(6h-2u)/5-2q&125/432\\
 9/4&q-1/25-d/5&49/480\\
 4&(2u-h)/5&0\\
 6&d/5&1/18
\end{array}
\]
Here the scalar-scalar component vanishes. Before centering, the squared
norm of the even projection is \((1+u)/2\). The Alice-diagonal and
Bob-diagonal projections have squared norms given by the respective sums
of squared populations, whose sum is \(h\). Their overlap has squared
norm \(q\). Each one-factor scalar projection has squared norm \(u/5\).
Further diagonal projection on the other factor gives that factor's
sum of squared populations divided by five. Removing the overlaps and
the scalar-scalar mass \(1/25\) gives the table.

It follows that \(S=k-ag-bd+cq\), with
\[
 (k,a,b,c)=(59143/216000,143/1728,539/2400,371/4320).
\]
Reuse the preceding affine and weighted-triangle fourth-moment bounds
on the entire Schmidt-capped domain. The replay checks the outer region
and 2213 closed boxes of maximum depth 22 against the residual cap
\(3576398809/12720000000\). The difference between that cap and the largest
certified bound is \(44780950292935915577/9158400000000000000000000000>0\).
The cap equals \((K-9/4)^2/(636/5)\) for \(K=82303/10000\).
Testing the appropriate PPT sign yields \(\|X\|_{\rm op}\le1+KM\).
The same inequality holds for \(X=0\).

Take \(M_0=50/24857\) and use the existing joint tail and sharpened
tangent estimates with \(F=123M_0^2\), \(E=129M_0^2\) and
\(s=1+KM_0\). The replay checks every guard. The seed is strictly between
\(6272202/10^{12}\) and \(6272203/10^{12}\), and the feedback is strictly
between \(1396388936156/10^{12}\) and \(1396388936157/10^{12}\).
The same leakage inequality gives a contradiction for nonnegative
\(e\). These caps apply for every \(0\le m\le2/24857\), so the exclusion
holds throughout the real PPT class with the fixed mask and common state.
Compactness gives \(m_*>2/24857\). The exact improvement over \(5/62152\)
is \(19/1544912264\).

At \(3/37285\), the separate leakage test gives seed strictly between
\(-46378/10^{12}\) and \(-46377/10^{12}\) with feedback greater than one.
The rational witness below gives the global upper bound, and its neighborhood
estimate applies within the stated centered Frobenius ball.

### A joint PPT trace bound for the rectangle and wing columns

Assume \(\operatorname{tr}(\rho^2)\ge49/625\), and take \(M_0=25m_0\),
\(F=123M_0^2\), \(E=129M_0^2\), \(s=1+(82303/10000)M_0\) and \(z=s^2\).
These caps apply to every state in the box \(m\le m_0\) and give
\(\|X\|_F^2\ge24-F\). Use the four-pass deficit bound \(d\) and the 24 large
eigendirections \(Z\), with twelve on each sign. For the maximizing rectangle
\(R\), write \(P_R\) for its projection and \(\delta=1-r^2\) for the
squared deficit of its coefficient in \(Y=X/s\). The \(j=0,1,2\)
deficit bounds for specified directions in \(Z\) are \(6d-(6-j)\delta\).

Let \(\omega\) be the Frobenius norm of the cross-wing block of \(Y\).
The sharpened rectangle estimate gives
\[
 L_R=\operatorname{tr}(P_RX^2)=4z(1-\delta)+z\omega^2,\qquad
 L_R+\theta z\omega^2\le b^2/4,
\]
where \(J=\overline{\sqrt{48E/25}}\), \(b=4+J\),
\(\theta=bE(4/5-z/(1+b/4))/(8zJ)>0\), \(h=1-b^2/(16z)\), and \(g=1+\theta\).
Thus \(h\le\delta\le d\). Put
\[
 w=\omega/\sqrt2,\quad W(\delta)=\sqrt{2(\delta-h)/g},\quad
 A(\delta)=\tfrac12(\sqrt{1-\delta}+\sqrt{1-6d+5\delta}),\quad
 p(\delta)=\sqrt{(1-\delta)(1-6d+5\delta)} .
\]

#### Lower bound from the two wing columns

Use the factor labels of the stronger wing in the geometric argument.
This relabeling leaves the two-sign PPT conditions, the even inverse-frame
bound, and the scalar caps on the original state available. The two largest
wing singular values have sum at least \(2A(\delta)\) by the preceding
one- and two-direction deficit argument. With \(\bar w\) an upper rounding
of \(W(d)\), the replay checks \(3\bar w<A(\delta)\) using lower
roundings of the two radicals. If the stronger skew norm \(k\) were less
than \(w\), the wing triangle bound would give a sum at most
\(2k+2\omega<5w<2A(\delta)\). Thus \(k\ge w\). The same triangle
bound gives \(k>0\) when \(w=0\).

Use the kernel plane \(H_0=A_0\otimes\mathbb R\lambda\) and its
cross-wing row energy \(\gamma\) as in the shared leakage argument.
With \(w_1=\sqrt{w^2-\gamma/2}\), the signed wing trace bound gives
\[
 A(\delta)\le k+w_1+\frac{\gamma}{2(k+w_1)} .
\]
The loss relative to \(k+w\) is \((w-w_1)(k-w)/(k+w_1)\).
Set \(K(\delta)=A(\delta)-W(\delta)\) and
\(k_0=\underline{\sqrt{1-d}}-\bar w\). The derivative bound below gives
\(k\ge A(\delta)-w\ge K(\delta)\ge k_0>\bar w\). For \(w>0\),
\(w-w_1=\gamma/[2(w+w_1)]\), so the loss is at least \(c\gamma\),
where \(c=(k_0-\bar w)/(4\bar w(k_0+\bar w))\). At \(w=0\) both
the loss and \(\gamma\) vanish. Squaring the resulting lower bound on \(k\)
gives \(2k^2\ge2(A(\delta)-w)^2+4k_0c\gamma\).

Choose \(a\otimes\lambda\) of unit norm in \(H_0\cap Z\) and let
\(T=a\otimes W_0'\), with \(W_0'=W_0\ominus\mathbb R\lambda\) and
projection \(P_T\). The same exchanged maps \(G_1,G_2\) give
\(\|Y(a\otimes\lambda)\|^2=\|G_1\|_F^2+\|G_2\|_F^2\) and
\(\|G_1\|_F^2\le\gamma\). The \(Y\)-images of the two columns of \(T\)
have wing components of squared norm \(k^2\) each in
\((a^\perp\cap A_0)\otimes W_0'\), orthogonal to the image of \(G_2\).
Consequently, with \(L_T=\operatorname{tr}(P_T X^2)\), one has
\(\|G_2\|_F^2\le L_T/z-2k^2\). The zero product expectation and the
opposite-sign deficit argument give \(\|Y(a\otimes\lambda)\|^2\ge p(\delta)\).
Together these inequalities imply
\[
 L_T/z\ge p(\delta)+2(A(\delta)-w)^2+(4k_0c-1)\gamma .
\]
The replay checks \(4k_0c>1\), so the term in \(\gamma\) is nonnegative.

Set \(B=2P_R+P_T\) and \(L=\operatorname{tr}(BX^2)=2L_R+L_T\).
Then \(L/z\ge8(1-\delta)+4w^2+p(\delta)+2(A(\delta)-w)^2\).
This lower bound decreases in \(w\) up to \(W(\delta)\) because the derivative
is \(12w-4A(\delta)<0\). At \(w=W(\delta)\) the first two terms are
nonincreasing in \(\delta\) since \(g\ge1\). For positive lower roundings
\(b_*=\underline{\sqrt{1-6d+5h}}\) and
\(p_*=\underline{\sqrt{(1-d)(1-6d+5h)}}\), the replay checks
\[
 K'(\delta)\le K'_{\rm hi}=\frac{5}{4b_*}-\frac1{g\bar w}<0,\qquad
 (p+2K^2)'(\delta)\le\frac{4+6d}{2p_*}+4k_0 K'_{\rm hi}<0
\]
on \((h,d]\). Continuity covers \(h\). Evaluating at \(d\) gives
\[
 L\ge L_0=z\bigl[9(1-d)+8(d-h)/g+2k_0^2\bigr].
\]

#### Upper bound from the two PPT signs

Let \(n=\operatorname{tr}B=10\), \(v=\langle V,B\rangle\), \(G=B+XBX\),
and \(A_+=I+V\). The common-state PPT inequalities give
\(XA_+^{-1}X\preceq A_+\) since \(F<1\). Hilbert–Schmidt Cauchy–Schwarz
on \(A_+^{-1/2}XB^{1/2}\) and \(A_+^{1/2}XB^{1/2}\) yields
\(L^2\le(n+v)(L+\langle V,XBX\rangle)\), or
\[
 L+\frac{(L-n-v)^2}{n+v}\le n+\langle V,G\rangle .
\]
The centered even inverse-frame bound above subtracts \(3/20\) times
the sum of the squared partial-trace norms from the squared Frobenius norm.
For \(B-nI/25\), these three squared norms are \(14,32,14\),
respectively, with the Frobenius term first. Hence
\(v\le v_{\rm hi}=\overline{\sqrt{71E/10}}\).
The replay checks \(L_0>n+v_{\rm hi}\). On this branch the left
side increases with \(L\) and decreases with \(n+v\).

For \(G_c=G-(n+L)I/25\), use \(P_R X P_T=0\) by maximality and
\(P_T X P_T=0\) by first-factor alternation. The cross term is
\(2\operatorname{tr}(BXBX)=32z(1-\delta)\). Also \(X^2\preceq zI\)
gives \(\|XBX\|_F^2\le z\operatorname{tr}(B^2X^2)=z(L+2L_R)\).
Use \(L_R\le b^2/4\), \(\delta\ge h\), and the checked fact that
\(zL-(n+L)^2/25\) decreases for \(L\ge L_0\). It follows that
\[
 \|G_c\|_F^2\le18+32z(1-h)+z(L_0+b^2/2)-(10+L_0)^2/25 .
\]

Put \(q=4(1+z(1-d))-2(1+z)>0\), since the centering term per marginal
diagonal is \((n+L)/5\le2(1+z)\). In the Alice marginal of \(G_c\),
the diagonals at \(a\) and its orthogonal partner in \(A_0\) are at least
\(q+2\) and \(q+2zk_0^2\). The rectangle terms \(2P_R+2XP_RX\)
supply the common contribution, and \(P_T\) and \(XP_TX\) supply
the two respective extras. In the Bob marginal the two diagonals
along \(U_0\) are at least \(q\) from the rectangle terms. In each
marginal the remaining three diagonal entries sum to the negative sum
of the first two. Thus the two squared partial-trace norms sum to at least
\[
 D_{\rm marg}=(q+2)^2+(q+2zk_0^2)^2+
     \tfrac13(2q+2+2zk_0^2)^2+\tfrac{10}{3}q^2.
\]
Taking the even part preserves both partial traces and can only decrease
the Frobenius term. Put
\[
 B_{\rm hi}=18+32z(1-h)+z(L_0+b^2/2)-(10+L_0)^2/25-\tfrac3{20}D_{\rm marg}.
\]
The inverse-frame pairing and the preceding PPT inequality require
\[
 L_0-10+\frac{(L_0-10-v_{\rm hi})^2}{10+v_{\rm hi}}\le
 \overline{\sqrt{E B_{\rm hi}}}.
\]

At \(m_0=1/10687\) the exact replay places the left side minus the right
side in \([36340310,36340311)/10^{12}\), a contradiction. The feedback
\(4k_0c\) is in \([1149311146525,1149311146526)/10^{12}\) even with
the earlier leakage seed \(2k_0^2-1-d\) in
\([-73332010465,-73332010464)/10^{12}\). The same joint trace test at
\(1/10686\) has margin in \([-6864850,-6864849)/10^{12}\).
Feasibility at that width remains unresolved by this test. The certified
lower endpoint increases by \(3483/265646759\) over \(2/24857\), a
relative increase of \(3483/21374\). The exclusion covers \(0\le m\le1/10687\)
and gives \(m_*>1/10687\) by the attained minimum above.

### A weighted mask estimate and two common-state trace updates

Keep the same real symmetric trace-one state \(\rho\), with both
\(\rho,\rho^\Gamma\succeq0\) and \(25\rho=I+V+X\).
For each unit product projector \(Q_\alpha\), put
\(y_\alpha=\langle V,Q_\alpha\rangle\). Since the odd part has zero
product expectation, the true centered projector probability is
\(\operatorname{tr}(\rho Q_\alpha)-1/25=y_\alpha/25\).
The fixed 48/352 traded mask gives \(|y_\alpha|\le M\) on the wide ports
and \(|y_\alpha|\le M/2\) on the narrow ports, where \(M=25m\).
The mask includes both Bob signs together at each Alice sign and edge
pair. Its canonical serialization has SHA256
`0e0f207b76d03989563032fd7105cc42e089a5f1f393fb1b6ea33f55ed18de30`.

#### Joint weighted energy and odd slope

Let \(\mathcal S=\mathcal S_A\otimes\mathcal S_B=\mathcal A^*\mathcal A\)
be the frame operator of the 400 signed product-projector readouts on
the even subspace \(\mathrm{Sym}_5\otimes\mathrm{Sym}_5\).
Each local frame is identity on the
symmetric off-diagonal subspace. Its diagonal block has diagonal 2 and
off-diagonal \(1/2\), giving traceless-diagonal and scalar eigenvalues \(3/2,4\).
In particular \(I\otimes\mathcal S_B\succeq I\).

For \(M>0\) divide \(V\) by \(M\) to obtain \(W\). Contract \(W\) against a
fixed Bob projector \(Q_{b,t}\) to form the Alice matrix \(H_{b,t}\).
Write \(r_i=(H_{b,t})_{ii}\). The two normalized Alice-sign readouts on
edge \(a=(i,k)\) obey \(p_a+q_a=r_i+r_k\) and
\(p_a-q_a=2(H_{b,t})_{ik}\). Thus the sum of
\(\sum_i r_i^2+\tfrac12\sum_a(p_a-q_a)^2\) over Bob projectors is
\(\langle W,(I\otimes\mathcal S_B)W\rangle\ge\|W\|_F^2\).
Maximize seven times \(\sum_a(p_a^2+q_a^2)\) plus three times this
per-projector surrogate. The two Bob signs have identical width boxes.

The ten incidence rows span the five \(r_i\), so the block polytope is
bounded. A continuous convex objective on this compact polytope attains
a maximum at a vertex. At least one of \(p_a,q_a\)
must be at an endpoint on each edge, or their difference can be perturbed
with fixed \(r\). Where both are active the incidence rows must span,
or \(r\) can be perturbed in their joint nullspace while preserving one
active endpoint per other row. Therefore enumerate the 162 invertible
five-row bases and all signed sums of endpoints. Global sign reversal
allows the first nonzero sum to be positive. For fixed \(r\), an endpoint
maximizing \(|p_a-q_a|\) maximizes both quadratic terms.
For the ten Bob pairs in lexicographic order, the two-sign maxima are
\(357/2,951/8,211/2,211/2,951/8,211/2,211/2,1191/8,951/8,160\).
Their sum is 1266. The replay enumerates in units of one eighth of the
normalized readout to keep the endpoint arithmetic integral. Summing the
block bounds and multiplying by \(M^2\) gives
\[
 7\sum_\alpha y_\alpha^2+3\|V\|_F^2\le1266M^2.
\]
A witness sets the plus block to its maximizer and
the minus block to its negative using only Bob off-diagonal entries,
with disjoint supports for distinct Bob pairs. The replay checks all
400 ports, even parity, trace and strict diagonal dominance of the
normalized PPT witness \(\rho=(I+MW)/25\) at the endpoint. The
normalized readout and Frobenius energies are 129 and 121, respectively.
Hence \(\langle V,\mathcal H V\rangle\le(633/5)M^2\) for
\(\mathcal H=(7/10)\mathcal S+(3/10)I\). At \(M=0\) the frame forces \(V=0\).

For the preceding weighted shifted dual, choose a unit eigenvector
\(u\) of \(X\) with eigenvalue of maximal absolute value when \(X\ne0\).
Its largest squared Schmidt coefficient is at most \(1/2\). The centered even
projection \(P_0=(uu^\mathsf T+(uu^\mathsf T)^\Gamma)/2-I/25\) obeys
\(\langle (I-\mathcal S/4)P_0,\mathcal H^{-1}(I-\mathcal S/4)P_0\rangle
\le C_0=3576398809/12720000000\) by the preceding replayed Schmidt cover. The 48 wide
projectors sum to \(2(I-|4,4\rangle\langle4,4|)\) and all 400 sum to \(16I\).
Thus \(|\langle V,\mathcal SP_0\rangle|\le9M\).
Cauchy–Schwarz in \(\mathcal H\) and testing the relevant PPT sign yield
\(\|X\|_{\mathrm{op}}\le1+KM\) for
\(K=9/4+\overline{\sqrt{(633/5)C_0}}=4108089423441/500000000000\).
This also holds for \(X=0\). A bar denotes strict upward rounding at
grid \(10^{-12}\), and the corresponding downward bound is one grid
step below it.

#### Trace updates on the original state

At \(m_0\), take the preceding joint trace proof with the improved odd
slope \(K\), \(s=1+25Km_0\), \(z=s^2\), \(F=123(25m_0)^2\)
and \(E=129(25m_0)^2\). The four-pass deficit cap, rectangle tangent,
wing estimates and all their scalar guards are recomputed with these
values. In particular \(F<1\), \(0<h<d<1\), and \(L\ge L_0\) for the
same maximizing rectangle and wing choice as above, where
\[
 L_0=z[9(1-d)+8(d-h)/g+2k_0^2].
\]
The joint trace proof uses the mask only through the scalar caps and the
odd slope. Its relabeling of the stronger wing preserves those caps.

Set \(B=2P_R+P_T\), \(n=10\), \(A=I+V\), \(t=\operatorname{tr}(BA)\),
\(L=\operatorname{tr}(BX^2)\) and \(G=B+XBX\).
For \(S=\operatorname{tr}(BXA^{-1}X)\) and
\(U_A=\operatorname{tr}(BXAX)\), the mixed trace inequality has the
exact slack
\[
 n+\langle V,G\rangle-L-\frac{(L-t)^2}{t}
 =\frac{(t-S)U_A+SU_A-L^2}{t}\ge0 .
\]
Indeed, the common-state PPT signs imply \(XA^{-1}X\preceq A\),
so \(0\le S\le t\) and \(U_A\ge0\).
Hilbert–Schmidt Cauchy–Schwarz gives \(L^2\le SU_A\).
The centered inverse-frame estimate for \(B\) gives
\(t\le T=10+\overline{\sqrt{71E/10}}<L_0\).
With \(H_2=X^2\preceq zI\), the norm inequality used above follows from
\[
 z\operatorname{tr}(B^2H_2)-\operatorname{tr}(BH_2BH_2)
 =\operatorname{tr}(BH_2B(zI-H_2))\ge0.
\]
For \(G_c=G-(n+L)I/25\), the resulting centered Frobenius cap is
\[
 C_G=18+32z(1-h)+z(L_0+b^2/2)-(n+L_0)^2/25.
\]

For any established upper bound \(L\le U\), put
\[
 q_U=4(1+z(1-d))-(n+U)/5.
\]
The actual centering term in each marginal is \((n+L)/5\).
The preceding marginal argument therefore applies with this improved
lower bound \(q_U\) in place of \(q\). For \(q_U>0\), write
\(a_1=q_U+2\) and \(a_2=q_U+2zk_0^2\). The sum of the squared marginal
norms is at least
\[
 D_U=a_1^2+a_2^2+(a_1+a_2)^2/3+10q_U^2/3 .
\]
Even projection preserves the partial traces and contracts the norm.
Start at \(U_0=nz\), and set
\(R_U=\overline{\sqrt{E(C_G-3D_U/20)}}\).
On the branch \(L\ge L_0>T\ge t>0\), the inverse-frame pairing and
mixed trace inequality imply
\[
 L+(L-T)^2/T\le n+R_U .
\]
Solving the quadratic and rounding upward gives another upper bound
\[
 U_{\rm next}=\tfrac12(T+\overline{\sqrt{4T(n+R_U)-3T^2}}).
\]
Apply this update twice. Each uses the established bound on the same
\(L\) of the same state and the same rectangle and wing projections.
The last required inequality is
\[
 L_0-n+(L_0-T)^2/T\le R_{U_2}.
\]

At \(m_0=5/53308\), the exact replay places the left side minus the
right side in \([2618396,2618397)/10^{12}\). It checks the positivity
guards, the decreasing bounds \(U_0>U_1>U_2\ge L_0\), and the positive
squared comparison. The two updates with the earlier slope \(82303/10000\)
at this width yield margin \([-648447,-648446)/10^{12}\).
At \(m_0=2/21323\) the improved slope and two updates yield margin
\([-1700064,-1700063)/10^{12}\), leaving feasibility there open.

By nesting the boxes the positive margin excludes purity at least
\(49/625\) for all \(0\le m\le5/53308\). The exact upper ray and
compactness argument above give the strict attained-minimum bound
\(m_*>5/53308>1/10687\), an increase of \(127/569702596\) in the
projector half-width. For the complete 400-effect POVM
\(Q_\alpha/16\), the center is \(1/400\), and the endpoint wide and
narrow probability half-widths are \(5/852928\) and \(5/1705856\).
The exact critical value of the real fixed-mask PPT problem remains open.

### A joint second moment for the rectangle and wing

The same 400 unconditional readings now give \(m_*>1/10555\). At this width the normalized POVM halves are \(1/168880\) and \(1/337760\).

Write \(25\rho=I+V+X\) and \(25\rho^\Gamma=I+V-X\). We use the inherited
analytic ingredients from the preceding weighted mask and joint trace estimates.
With \(M=25/10555\), these are the simultaneous even caps
\(F=123M^2\) on \(\|V\|_F^2\) and \(E=129M^2\) on squared raw readings,
and \(\|X\|_{\rm op}\le s=1+KM\) with \(K=4108089423441/500000000000\).
Put \(z=s^2\) and \(Y=X/s\). For every traceless symmetric observable \(D\)
the inverse-frame inequality gives
\[
 |\langle V,D\rangle|^2\le E\left(\|D_e\|_F^2-
 \tfrac3{20}(\|\operatorname{tr}_A D\|_F^2+
             \|\operatorname{tr}_B D\|_F^2)\right),\qquad
 D_e=(D+D^\Gamma)/2.
\]
The tail, incidence, rectangle and wing arguments of the pinned proof
give a maximizing rectangle \(R\) for \(Y\), with squared coefficient
deficit \(\delta\in[h,d]\), and
\(w\le W(\delta)=\sqrt{2(\delta-h)/g}\) with \(g>1\).
Here \(w\) is the cross-wing Frobenius norm divided by \(\sqrt2\).
Write \(P_J\) for the orthogonal projector onto \(J\) and
\(L_J=\operatorname{tr}(P_J X^2)\). Then \(L_R=z(4(1-\delta)+2w^2)\).
The stronger-wing construction supplies a skew norm \(k\) and a two-plane
\(T=a\otimes W'_0\), with \(a\) a unit vector in the Alice rectangle plane
and \(W'_0\) the active skew plane in the Bob complement. Define
\[
 A(\delta)=\tfrac12(\sqrt{1-\delta}+\sqrt{1-6d+5\delta}),\quad
 p(\delta)=\sqrt{(1-\delta)(1-6d+5\delta)},\quad
 K_w(\delta)=A(\delta)-W(\delta).
\]
The two wing columns give \(k\ge K_w(\delta)\ge k_0>0\) and
\(L_T/z\ge p(\delta)+2(A(\delta)-w)^2\).
The replay checks the inherited leakage and derivative guards,
including \(K_w'<0\) and \((p+2K_w^2)'<0\) on \((h,d]\).

## Deficit intervals and second moment

Take \(B=\alpha P_R+P_T\), \(\alpha=7/3\), \(n=4\alpha+2\), \(H=X^2\)
and \(L=\operatorname{tr}(BH)=\alpha L_R+L_T\).
Partition \([h,d]\) into 256 equal closed intervals \([\ell,u]\).
The lower bound
\[
 L/z\ge 4\alpha(1-\delta)+2\alpha w^2+p(\delta)+2(A(\delta)-w)^2
\]
decreases up to \(w=W(\delta)\) by the checked guard
\((\alpha+1)\overline{W(d)}<A(\delta)\).
After substituting \(w=W(\delta)\), the first two terms are jointly
nonincreasing in \(\delta\) since \(g>1\), and the rest decrease by
the derivative guard. At the endpoint \(h\) use continuity. Evaluating
at \(u\) with outward rational roots on the \(10^{-12}\) grid gives
\(L_i\le L\) and \(k_i\le k\). Here \(k_i\) is the maximum of \(k_0\)
and a lower rounding of \(K_w(u)\) formed by rounding \(A(u)\) down
and \(W(u)\) up. For \(L_i\) use the exact \(W(u)^2\).
Evaluating the rectangle upper bound at \(\ell\) gives
\(L_R\le U_R=4z(1-\ell)+4z(\ell-h)/g\).

Maximality gives \(P_R X P_T=0\) and zero components in both wings for
the \(X\)-image of \(R\). The rectangle component of this image is a
scaled isometry with squared singular value \(z(1-\delta)\).
The stronger-wing component of the \(X\)-image of \(T\) is a scaled
isometry with squared singular value \(zk^2\) by the active skew plane
construction. It follows by retaining the squared norms in these
orthogonal output spaces that
\[
 (P_R+P_T)H(P_R+P_T)\succeq z[(1-\delta)P_R+k^2P_T].
\]
Multiplying on both sides by \(B\) and pairing with \(zI-H\succeq0\)
gives
\[
 \Delta:=z\operatorname{tr}(B^2H)-\|XBX\|_F^2
   =\operatorname{tr}(BHB(zI-H))
   \ge z[\alpha^2(1-\delta)(4z-L_R)+k^2(2z-L_T)].
\]
The two defects on the right are nonnegative. With a current upper
bound \(L\le U\), substitute \(2z-L_T\ge\max(0,2z-U+\alpha L_R)\).
The resulting expression with \(k_i,1-u\) is nonincreasing in \(L_R\)
since \(k_i^2\le\alpha(1-u)\). Thus
\[
 \Delta\ge S_{i,U}
   :=z[\alpha^2(1-u)(4z-U_R)+k_i^2\max(0,2z-U+\alpha U_R)].
\]
Both terms use the same state and the same weighted projector.

## Closing the trace bounds

Let \(G=B+XBX\) and \(G_c=G-(n+L)I/25\).
Using \(P_TXP_T=0\) by alternation and \(P_RXP_T=0\) by maximality,
\[
 \|G_c\|_F^2
 =4\alpha^2+2+8\alpha^2z(1-\delta)
  +z[L+\alpha(\alpha-1)L_R]-(n+L)^2/25-\Delta .
\]
The factor \(\alpha(\alpha-1)\) follows from
\(B^2=B+\alpha(\alpha-1)P_R\).
The checked derivative of \(zL-(n+L)^2/25\) is negative for \(L\ge L_i\).
Consequently \(\|G_c\|_F^2\le C_i-S_{i,U}\), where
\[
 C_i=4\alpha^2+2+8\alpha^2z(1-\ell)
       +z[L_i+\alpha(\alpha-1)U_R]-(n+L_i)^2/25 .
\]
Put \(q=2\alpha(1+z(1-u))-(n+U)/5>0\).
The two Alice marginal diagonals in the rectangle, along \(a\) and its
orthogonal partner, are at least \(q+2\) and \(q+2zk_i^2\). The extras
are supplied by \(P_T\) and the stronger-wing component of \(XP_TX\).
The two Bob marginal diagonals in the rectangle are at least \(q\).
Cauchy–Schwarz on the other three diagonals in each trace-zero marginal
gives a lower bound on the sum of squared marginal norms,
\[
 D_{i,U}=(q+2)^2+(q+2zk_i^2)^2
       +\tfrac13(2q+2+2zk_i^2)^2+\tfrac{10}{3}q^2 .
\]
Even projection contracts the Frobenius norm and preserves the marginals.
Apply the inverse-frame bound to \(G_c\) with squared norm cap
\(N_{i,U}=C_i-S_{i,U}-3D_{i,U}/20\).

Both PPT signs and \(F<1\) give \(X(I+V)^{-1}X\preceq I+V\).
Hilbert–Schmidt Cauchy–Schwarz on \((I+V)^{-1/2}XB^{1/2}\) and
\((I+V)^{1/2}XB^{1/2}\) yields
\(L+(L-t)^2/t\le n+\langle V,G\rangle\) for \(t=\operatorname{tr}(B(I+V))>0\).
The marginal spectra of \(B\) are \((2\alpha+2,2\alpha,0,0,0)\)
and \((2\alpha,2\alpha,1,1,0)\).
The inverse-frame inequality for \(B-nI/25\) gives
\[
 t\le T_{\mathrm{hi}}=n+\operatorname{up}(E C_B),\quad
 C_B=4\alpha^2+2-n^2/25-
       \tfrac3{20}[(2\alpha+2)^2+3(2\alpha)^2+2-2n^2/5],
\]
where \(\operatorname{up}(x)\) is the strict upper grid rounding
of \(\sqrt{x}\). On the checked branch \(L\ge L_i>T_{\mathrm{hi}}\ge t>0\),
the trace expression increases in \(L\) and decreases in \(t\).
A cell is excluded for \(L_i>U\), or when the square of the positive
\(L_i+(L_i-T_{\mathrm{hi}})^2/T_{\mathrm{hi}}-n\) exceeds \(E N_{i,U}\).
For a negative norm cap the latter comparison also certifies infeasibility.
If the comparison fails, invert the trace quadratic at
\(n+\operatorname{up}(E N_{i,U})\) using an upward-rounded discriminant
root, and take the minimum of the resulting upper bound and \(U\).
Start each cell at \(U=nz\).

One exact replay excludes 61 cells by the trace upper bound and 195 by
the squared comparison within five passes per cell. The least reported
positive moment margin lies in \([6788926,6788927)/10^{12}\).
Removing \(S_{i,U}\) under the same subdivision and pass budget leaves
two unresolved cells. This measures the effect of the compression
inequality on this certificate.

The trace-one PPT set at purity at least \(49/625\) is compact and
nonempty by the rational witness below. The continuous width
function attains its minimum. Exclusion of the closed width box implies
\(m_*>1/10555\). Radial scaling toward \(I/25\) preserves PPT, scales
width linearly, and scales purity excess quadratically. It identifies
the minimum at exact purity with the minimum at or above target purity.

### Parity and Schur reserves for the joint moment

For this same fixed mask and real PPT model, the minimum width satisfies \(m_*>1/10529\). The corresponding normalized POVM half-widths are \(1/168464\) and \(1/336928\).

Suppose the closed width box at \(1/10529\) contains such a state. Write \(25\rho=I+V+X\) with \(V\) centered and even and \(X\) odd under \(\Gamma\). Set \(M=25/10529\), \(F=123M^2\), \(E=129M^2\), \(s=1+(4108089423441/500000000000)M\), \(z=s^2\), and \(Y=X/s\). Use the preceding frame, spectral, rectangle-wing and compression estimates. The driver recomputes their numerical guards at this width.

In particular \(\|V\|_F^2\le F<1\), \(X^2\preceq zI\), and, for a centered symmetric \(D\),
\[
 |\langle V,D\rangle|^2\le E\left(\|D_e\|_F^2-\tfrac3{20}(\|\operatorname{tr}_A D\|_F^2+\|\operatorname{tr}_B D\|_F^2)\right),
 \qquad D_e=(D+D^\Gamma)/2.
\]
Let \(R=A_0\otimes U_0\) be a maximizing rectangle for \(Y\) with coefficient of magnitude \(r=\sqrt{1-\delta}\). Denote the wings by \(W_L=A_0\otimes U_0^\perp\), \(W_R=A_0^\perp\otimes U_0\), and the interior by \(N=A_0^\perp\otimes U_0^\perp\). Orient the factor names so \(W_L\) has the stronger skew form of norm \(k\), with active plane \(W'_0\) in \(U_0^\perp\). The inherited unit vector \(a\in A_0\) gives \(T=a\otimes W'_0\). Write \(P_J\) for the orthogonal projector onto \(J\) and \(L_J=\operatorname{tr}(P_JX^2)\).

The four checked tail passes supply \(d\). The rectangle argument supplies \(h\) and \(g>1\) with \(h\le\delta\le d\) and \(0\le w\le W(\delta)=\sqrt{2(\delta-h)/g}\). The cross-wing Frobenius norm of \(Y\) is \(\sqrt2w\). The \(R\)-to-wing blocks vanish. The rectangle block of \(Y\) is a signed isometry scaled by \(r\), and by alternation \(\|P_NYP_R\|_F=\sqrt2w\). Define
\[
 A(\delta)=\frac{\sqrt{1-\delta}+\sqrt{1-6d+5\delta}}2,\qquad
 p(\delta)=\sqrt{(1-\delta)(1-6d+5\delta)}.
\]
The stronger-wing estimate gives
\[
 L_R/z=4(1-\delta)+2w^2,\qquad
 k\ge A(\delta)-w\ge k_0>0,\qquad
 L_T/z\ge p(\delta)+2(A(\delta)-w)^2 .
\]
Here \(k_0\) is the rounded lower bound on \(\sqrt{1-d}-W(d)\). The guard on \((A-W)'\) justifies using it throughout. The inequality for \(L_T\) uses the inherited leakage coefficient, which is checked to exceed 1. Also \(k\le r\) since the active skew plane, paired with \(A_0\), is itself a rectangle.

#### Joint cover and Loewner deficit

Choose \(\alpha=13/5\), \(B=\alpha P_R+P_T\), \(n=4\alpha+2\), \(H=X^2\), and \(L=\operatorname{tr}(BH)=\alpha L_R+L_T\). Write \(w=vW(\delta)\) for \(v\in[0,1]\). At \(\delta=h\) any \(v\) represents \(w=0\).

Consider a closed cell \([\ell,u]\times[v_-,v_+]\) in the \((\delta,v)\) cover. Both \(A\) and \(p\) increase with \(\delta\). For \(A\) use \(1-6d+5\delta\le1-\delta\) in its derivative. For \(p^2\) the derivative \(4+6d-10\delta\) is positive. Evaluate at \(\ell\) with downward roots to obtain \(A_-,p_-\). Take \(w_+=v_+\operatorname{up}(W(u)^2)\) and \(k_-=\max(k_0,A_--w_+)\), where \(\operatorname{up}\) is strict upper rounding of a square root to the \(10^{-12}\) grid. Then
\[
 R_+=4z(1-\ell)+2zv_+^2 W(\ell)^2,\qquad
 T_-=z(p_-+2k_-^2)
\]
bound \(L_R\) above and \(L_T\) below. The formula for \(R_+\) uses that \(4(1-\delta)+2v_+^2W(\delta)^2\) decreases. Exclude the cell if \(T_->2z\). Otherwise bound \(L\) below using
\[
 L/z\ \ge\ 4\alpha(1-\delta)+p(\delta)+2\alpha w^2+2(A(\delta)-w)^2 .
\]
When \((1+\alpha)w_+\le A_-\), the quadratic in \(w\) decreases up to \(v_+ W(\delta)\). Substitution there gives \(L_-=z[4\alpha(1-u)+2\alpha v_+^2 W(\ell)^2]+T_-\), using \(A(\delta)-v_+W(\delta)\ge k_0\). Otherwise use \(A_-\) and minimize the quadratic on \([0,w_+]\) at \(\min(w_+,A_-/(1+\alpha))\). This replacement is valid because the global guard \(3\overline{W(d)}<(\underline{\sqrt{1-d}}+\underline{\sqrt{1-6d+5h}})/2\) with outward bounds ensures \(A_->w_+\).

Compress \(H\) to \(S=R\oplus T\) and put \(D=zI_S-H|_S\succeq0\). The preceding Loewner bound
\[
 H|_S\succeq z[(1-\delta)P_R+k^2P_T]
\]
uses the orthogonal output spaces \(R,W_L\). Put \(x=4z-L_R=\operatorname{tr}D_{RR}\), \(y=2z-L_T=\operatorname{tr}D_{TT}\), and \(a_+=zu,\ b_+=2z-T_-\). Then \(0\preceq D_{RR}\preceq a_+ I_R\) and \(0\preceq D_{TT}\preceq b_+ I_T\), the latter from the trace of a PSD matrix. Replacing the \(RR\) block of \(D\) by \(a_+ I_R\) preserves positivity. The Schur complement gives \(\|D_{RT}\|_F^2\le a_+ y\). Therefore
\[
\begin{aligned}
 \Delta&=z\operatorname{tr}(B^2H)-\|XBX\|_F^2\\
 &=z(\alpha^2x+y)-\alpha^2\operatorname{tr}(D_{RR}^2)
             -2\alpha\|D_{RT}\|_F^2-\operatorname{tr}(D_{TT}^2)\\
 &\ge z\alpha^2(1-u)x+(z-b_+-2\alpha zu)y .
\end{aligned}
\]
The preceding bound supplies the same first coefficient and wing coefficient \(zk_-^2\). Use the larger wing coefficient \(c\). For current upper bound \(L\le U\), use \(y\ge\max(0,2z-U+\alpha L_R)\). The guard \(\alpha c\le z\alpha^2(1-u)\) makes the lower bound on \(\Delta\) nonincreasing in \(L_R\). Substitute \(R_+\).

#### Partial-transpose parity reserve

Let \(G=B+XBX\), \(G_c=G-(n+L)I/25\). The \(R,N\) block of \(G_c\) comes from \(\alpha XP_RX\), as \(P_RXP_T=0\). Its norm is \(\alpha z r\sqrt2w\). The \(W_L,W_R\) block comes from \(XP_TX\), as the rectangle columns have no wing components. This block has norm at most \(zk\sqrt2w\) by \(\|P_{W_L}XP_T\|_{\rm op}=sk\) and \(\|P_TXP_{W_R}\|_F\le s\sqrt2w\).

Partial transpose exchanges the \(R,N\) and \(W_L,W_R\) blocks up to reindexing and transposition. These blocks and their transposes contribute four copies of the squared block difference divided by four to the squared Frobenius norm of the odd part. The reverse triangle inequality and \(k\le r\) give
\[
 \|G_c-(G_c)_e\|_F^2\ge 2z^2(\alpha-1)^2r^2w^2
 \ge 2z^2(\alpha-1)^2(1-u)v_-^2W(\ell)^2.
\]

#### Trace updates and replay

Since \(P_TXP_T=P_RXP_T=0\), expansion gives
\[
 \|G_c\|_F^2=4\alpha^2+2+8\alpha^2z(1-\delta)
     +z[L+\alpha(\alpha-1)L_R]-(n+L)^2/25-\Delta.
\]
Use \(L_-\) in the decreasing expression \(zL-(n+L)^2/25\), \(R_+\) for \(L_R\), and \(\ell\) in the cross term. Subtract both the deficit and the parity reserve. The preceding marginal norm floor at \(q=2\alpha(1+z(1-u))-(n+U)/5>0\) and \(k_-\) is
\[
 D_{\rm marg}=(q+2)^2+(q+2zk_-^2)^2
             +\tfrac13(2q+2+2zk_-^2)^2+\tfrac{10}3q^2 .
\]
The rectangle and wing blocks give the first two diagonal bounds in the stronger factor and a bound \(q\) on each of two diagonals in the other factor. Cauchy–Schwarz on the remaining three diagonals of each trace-zero marginal gives the terms with denominator three. Subtract \(3D_{\rm marg}/20\) in the inverse-frame inequality to obtain the cell norm cap \(C\) with \(\langle V,G\rangle^2\le EC\).

Put \(t=\operatorname{tr}[B(I+V)]\), and let \(T_+\) be its frame upper bound from the preceding trace bound at weight \(\alpha\), using the marginal spectra \((2\alpha+2,2\alpha,0,0,0)\) and \((2\alpha,2\alpha,1,1,0)\). The common PPT signs give \(L+(L-t)^2/t\le n+\langle V,G\rangle\). The branch \(L_-\le T_+\) or \(z\ge 2(n+L_-)/25\) is subdivided. Otherwise \(L_-\!>\!T_+\ge t>0\) gives monotonicity. Starting at \(U=nz\), exclude a cell if \(L_->U\), or if the square of the positive \(L_-+(L_--T_+)^2/T_+-n\) exceeds \(EC\). On the remaining branch \(EC\ge0\), invert the trace quadratic using outward roots:
\[
 U\ \leftarrow\ \min\!\left(U,\frac{T_++\operatorname{up}(4T_+(n+\operatorname{up}(EC))-3T_+^2)}2\right).
\]
Allow 12 updates per cell. Bisect any cell without a cut, alternating the coordinates. Each split retains both children and their shared boundary.

Run the calibration driver from the repository root using the command below. The exact cover closes 383 cells at maximum depth 25, with 11 wing trace cuts and 372 moment cuts. Of the moment cuts, 327 use the improved wing coefficient with a positive wing defect floor. The least rounded positive margin lies in \([29634,29635)/10^{12}\).

~~~sh
python3 -IB experiments/quantum-geometry/replay/flat-product-four-port-calibration.py
~~~

The diagonal state with entries \(4/125\) except for one increment by \(1/5\) establishes nonemptiness at purity \(49/625\). The verifier checks its trace and purity exactly. The trace-one PPT family at or above that purity is compact, and width is continuous. Thus exclusion of the closed width box gives a strict lower endpoint for the attained minimum. Radial scaling toward \(I/25\) preserves PPT, scales all deviations linearly and scales purity excess quadratically, so the minimum agrees at exact purity. The analytic proof is classical and the finite verification uses integer and rational arithmetic.

### Projected parity and the two-wing trace

For one real symmetric trace-one PPT state shared by the same 400
unconditional readings at purity at least \(49/625\), the attained
projective half-width on the registered 48/352 mask satisfies
\[
 \frac1{10496}<m_*\le w_R<\frac{3542530827976824139109}{10^{24}},
\]
where \(w_R\) is the rational PPT witness width below. The gain over the
preceding strict lower endpoint is \(33/110512384\). In the normalized
POVM, the excluded wide and narrow half-widths are \(1/167936\) and
\(1/335872\), about center \(1/400\).

Set \(M=25/10496\) and use the preceding \(F,E,z,\alpha\), rectangle, and
Schur-complement estimates with their guards recalculated at this width.
In the stronger wing, let \(\lambda\) span the skew kernel and use the
unit \(a\) from the product-vector estimate. Write
\(T'=(a^\perp\cap A_0)\otimes W'_0\) and
\(N_\lambda=A_0^\perp\otimes\mathbb R\lambda\). Put
\[
 e=2w^2,\qquad j=\|P_T Y P_{W_R}\|_F^2,\qquad
 \gamma=\|P_{A_0\otimes\mathbb R\lambda}Y P_{W_R}\|_F^2,\qquad
 g_2=\|P_{N_\lambda}YP_T\|_F^2 .
\]
The two row subspaces are orthogonal, so \(0\le\gamma\le e-j\).
The rectangle compression and \(Y^2\preceq I\) give
\((P_NYP_R)^\mathsf T(P_NYP_R)\preceq\delta P_R\). By Bob alternation,
the entries counted by \(j\) are a signed rearrangement of a restriction
of the two rectangle columns in \(a\otimes U_0\), giving \(j\le2\delta\).
The preceding product-vector estimate gives \(g_2\ge p(\delta)-\gamma\).
The \(T\) columns have orthogonal outputs into \(T',W_R,N_\lambda\).
Their trace therefore gives
\[
 2\ge L_T/z\ge2k^2+j+g_2,\qquad k^2+j\le(2-p(\delta)+e)/2.
\]

When Bob transpose sends the \(R,N\) block of \(G_c\) into \(W_L,W_R\),
the rectangle quarter-turn sends the \(a\) rows to the \(a^\perp\) rows
and permutes the \(U_0\) indices up to sign. The squared norms on \(T'\)
and its complement in \(W_L\) are \(z^2(\alpha r)^2j\) and
\(z^2(\alpha r)^2(e-j)\). The original \(W_L,W_R\) block comes from
\(XP_TX\) and has norm \(zk\sqrt j\) supported on \(T'\). The reverse
triangle inequality on \(T'\), with the four block orientations
counted as above, gives \(z^2[(\alpha r)^2(e-j)+(\alpha r-k)^2j]\).
The separate \(T',N_\lambda\) block of \(XP_TX\) has squared norm
\(z^2k^2g_2\). Its transpose under \(\Gamma\) pairs it with the block from
\((a^\perp\cap A_0)\otimes\mathbb R\lambda\) to \(A_0^\perp\otimes W'_0\).
That block vanishes because the stronger wing skew form kills \(\lambda\)
and the rectangle columns have zero wing output. These four orientations
are disjoint from the first four, so they add \(z^2k^2g_2\) to the reserve.

Use \(k\le r\), \(\alpha\ge1\), and \(\gamma\le e-j\) in the sum of the
two contributions. It is bounded below by
\[
 z^2\big[(\alpha-1)^2 r^2 e+k^2p(\delta)
              +2(\alpha-1)r^2\max(0,e-2\delta)\big].
\]
On a closed cell \([\ell,u]\times[v_-,v_+]\), evaluate this at the lower
bounds \(1-u,k_-,p_-,e_-=2v_-^2W(\ell)^2\) for \(r^2,k,p,e\) and
the upper bound \(u\) for \(\delta\).

For a second bound, take \(a_*=\alpha\,\underline{\sqrt{1-u}}\),
\(\kappa=7/10\), and \(e_+=2v_+^2W(u)^2\). The replay checks
\(a_*\ge\overline{\sqrt{1-\ell}}\), \(a_*>\kappa\), and \(a_*^2\ge k_-^2\).
Replacing \(\alpha r\) by \(a_*\) reduces the two squares. Since
\(g_2\ge0\) and \(g_2\ge p-e+j\), the two contributions divided by
\(z^2\) are together at least
\[
 (a_*^2-k_-^2)e+k_-^2p-j(2a_*k-k^2-k_-^2).
\]
With \(b=a_*/\kappa-1>0\) and \(K_*=(2-p_-+e_+)/2\), the square
\((k-\kappa)^2\ge0\) and the wing trace bound give
\(2a_*k-k^2\le a_*\kappa+b(K_*-j)\).
Set \(c=a_*\kappa+bK_*-k_-^2\). The maximum of \(j(c-bj)\) on
\(0\le j\le\min(e_+,2u)\) occurs at
\(j_*=\min(e_+,2u,\max(0,c/(2b)))\). This yields the second cell bound
\[
 z^2\big[(a_*^2-k_-^2)e_-+k_-^2p_--j_*(c-bj_*)\big].
\]

The calibration driver takes the larger cell bound as its odd-norm
reserve and runs the preceding trace updates on the same state.
The rational cover closes 440 leaves at depth 27, with 12 wing trace
cuts, 428 moment cuts and zero unresolved cells. The least positive
moment margin lies in \([30595,30596)/10^{12}\).
The depth-30 cover leaves a cell unresolved at \(1/10496\) with the
projected reserve disabled, and at \(1/10495\) with it enabled. The
optimum remains open. Compactness and radial scaling give the same
attained minimum at exact purity as at or above the purity floor.

### Joint wing deficit and Bob marginal reserve

For the same fixed-mask real PPT model and purity floor \(49/625\),
the attained projective half-width satisfies
\[
 \frac1{10482}<m_*\le w_R<\frac{3542530827976824139109}{10^{24}}.
\]
The exact gain over \(1/10496\) is \(7/55009536\). In the normalized
POVM, the excluded wide and narrow half-widths are \(1/167712\) and
\(1/335424\) about center \(1/400\). Use \(M=25/10482\) and recompute
the preceding frame, spectral, rectangle and wing bounds at this width.

With the preceding notation, \(y=2z-L_T\ge0\) is the wing deficit.
Combining \(2k^2+j+g_2\le 2-y/z\) with
\(g_2\ge p-\gamma\) and \(\gamma\le e-j\) gives
\[
 k^2+j\le (2-p+e-y/z)/2 .
\]
In a cell with current \(L\le U\), use
\[
 R_-=z[4(1-u)+e_-]\le L_R,\qquad
 y_-=\max(0,2z-U+\alpha R_-)\le y,\qquad
 K_*=(2-p_-+e_+-y_-/z)/2 .
\]
If \(K_*<k_-^2\), the cell violates the wing trace. Otherwise
\(0\le j\le J=\min(e_+,2u,K_*-k_-^2)\).
The Schur reserve still evaluates its combined nonincreasing expression
in \(L_R\) at \(R_+\).

Let \(S=\operatorname{tr}[P_{U_0}\operatorname{tr}_A G_c]\). The
\(B+\alpha XP_RX\) terms and the centering give the inherited floor
\(2q\), where \(q=2\alpha[1+z(1-u)]-(n+U)/5>0\).
The compression of \(XP_TX\) to \(W_R\subset\mathbb R^5\otimes U_0\)
contributes \(zj\) to \(S\). Its other contributions are nonnegative,
so \(S\ge2q+zj\). The Bob marginal is traceless and is preserved by
even projection. Cauchy–Schwarz on the blocks of dimensions two and
three gives the squared norm floor \(S^2/2+S^2/3\). Multiplication by
\(3/20\) gives \(S^2/8\), at least \(q^2/2+qzj/2\). The first term
is the weighted Bob floor already used above.

Add the increment \(qzj/2\) to the coupled odd-norm bound for the same
\(j\). With the preceding \(a_*\), \(\kappa=7/10\) and
\(b=a_*/\kappa-1>0\), Young's inequality and \(k^2\le K_*-j\) give the
joint reserve
\[
 z^2\big[(a_*^2-k_-^2)e_-+k_-^2p_- -j_*(c-bj_*)\big],\qquad
 c=a_*\kappa+bK_*-k_-^2-\frac{q}{2z},\qquad
 j_*=\min(J,\max(0,c/(2b))) .
\]
The replay uses the maximum of this joint reserve and the preceding
projected parity reserve. It adds the inherited marginal floor outside
that maximum, counting the increment once.

The exact rational cover uses the same \(10^{-12}\) root grid, 12 trace
updates per cell, and depth budget 30. It closes 453 leaves at depth 27
with 12 wing-trace cuts and 441 strict moment cuts. All 441 moment cuts
use the joint reserve, and the least positive moment margin is in
\([17533,17534)/10^{12}\). Exclusion of the closed box gives the strict
bound, and the same compactness and radial scaling argument applies at
exact purity.

### Mixed even energy and the strip cover

In the same real fixed-mask PPT model at purity at least \(49/625\),
the attained projective half-width satisfies
\[
 \frac1{10435}<m_*\le w_c<\frac{354253082797682393226864981551}{10^{32}},
\]
where \(w_c\) is the R110 witness below. The strict lower endpoint
improves by \(47/109379670\). The excluded normalized POVM half-widths
are \(1/166960\) and \(1/333920\) about \(1/400\).

Write \(25\rho=I+V+X\) with \(V\) traceless and Bob-even and \(X\)
Bob-odd. Let \(M=25m\), \(E_0=\sum_\alpha\langle V,Q_\alpha\rangle^2\)
and \(F_0=\|V\|_F^2\). The fixed-mask even projection satisfies
\[
 E_0\le129M^2,\qquad F_0\le123M^2,\qquad E_0+2F_0\le371M^2 .
\]
The mixed inequality uses the same 162 invertible incidence bases as the
weighted mask proof. At fixed Bob output, contract \(V/M\) to an Alice
matrix with diagonal \(r\). Its two sign readings satisfy
\(p_{ik}+q_{ik}=r_i+r_k\). For fixed \(r\), both squared objectives
increase with \((p_{ik}-q_{ik})^2\), so the endpoint farthest from the
midpoint maximizes their positive combination. At a vertex every edge
has an active sign and five independent incidence rows from edges with
both signs active determine \(r\). The sum of contracted Frobenius
squares bounds \(F_0/M^2\) above because the Bob frame has least eigenvalue
one. For \(M=0\) the spanning frame forces \(V=0\).

The exact maxima for the mixed objective, including both Bob signs, are
\(53,141/4,30,30,141/4,30,30,177/4,141/4,48\) in lexicographic
Bob-edge order. Their sum is \(371\). Maximizing and minimizing the
readout energy among ties yields \((E_0,F_0)/M^2=(129,121)\) and
\((125,123)\), respectively. The replay checks all ports, even parity,
trace and strict diagonal dominance for the two equality fixtures at
\(M=25/10435\). Their Bob off-diagonal support gives equality in the
frame surrogate. The fixtures establish sharpness for nonnegative
linear objectives in the two-energy projection before the purity floor
is imposed.

Fix \(M=25/10435\). For a closed strip \(a\le F_0/M^2\le b\), use
\(F=bM^2\) and \(E=\min(129,371-2a)M^2\) in the preceding cover. The
same state's weighted even energy for \(H=(7S+3I)/10\), with \(S\)
the product frame, obeys
\[
 \langle V,HV\rangle\le C_a M^2,\qquad
 C_a=\min(1266,2597-11a)/10,
\]
since \(7E_0+3F_0=7(E_0+2F_0)-11F_0\). The shifted dual's frame
term \(9/4\) and residual cap \(3576398809/12720000000\) are independent
of the strip. Thus the same argument gives
\(\|X\|_{\rm op}\le 1+M[9/4+\operatorname{up}\sqrt{C_a\,3576398809/12720000000}]\).
These cap substitutions recompute the four tail passes, rectangle and
wing bounds, and every guard in the joint projected cover. The wing
deficit for the mixed parity and marginal reserve still uses \(R_-\),
and the combined Schur expression uses \(R_+\).

The closed strips have consecutive endpoints
\(0,121,121.1,121.2,121.3,121.4,121.5,121.75,122,122.5,123\).
They cover the full allowed even-energy range. The exact rectangle
bisections close \(281,460,351,302,271,243,346,254,532,228\) leaves
in these strips, respectively. All 3268 leaves close with maximum
depth 31 and depth budget 32. The least positive moment margin is in
\([1686,1687)/10^{12}\). Box nesting and the preceding compactness
argument give the strict lower bound, and radial scaling gives the same
attained minimum at exact purity. Its exact value remains open.

### Bob-frame trace metrics and the strict width \(1/10420\)

Let \(m_*\) be the minimum wide projective half-width for one real
symmetric trace-one state \(\rho\) on \(\mathbb R^5\otimes\mathbb R^5\)
with \(\rho,\rho^\Gamma\succeq0\) and purity at least \(49/625\), where
\(\Gamma\) is Bob partial transpose. The same state supplies all 400
unconditional projector readings onto
\((e_i+s e_k)\otimes(e_j+t e_l)/2\), with \(i<k,\ j<l,\ s,t\in\{-1,1\}\).
The registered mask has 48 wide and 352 narrow ports, with closed
half-widths \(m\) and \(m/2\) about \(1/25\).
Its SHA-256 is
`0e0f207b76d03989563032fd7105cc42e089a5f1f393fb1b6ea33f55ed18de30`.
The preceding Bob-frame endpoint gives the bracket
\[
 \frac1{10420}<m_*<w_{116}<\frac{354253082797682393226303948599}{10^{32}},
\]
where \(w_{116}\) is the R116 witness width below. The strict lower endpoint
improves by \(3/21746540\). The normalized effects \(Q_\alpha/16\) give
excluded half-widths \(1/166720\) and \(1/333440\) about \(1/400\).

Use \(25\rho=I+V+X\) as above with \(M=25/10420\), and retain the Bob
frame in the contracted Frobenius term. Let \(S=S_A\otimes S_B\) be the
product frame on the even space, \(K=I\otimes S_B\), and
\[
 E_0=\langle V,SV\rangle,\qquad F_0=\|V\|_F^2,\qquad
 F_B=\langle V,KV\rangle.
\]
In each Bob contraction the Alice diagonal \(r\) satisfies
\(r_i+r_k=p_{ik}+q_{ik}\), and its off-diagonal entries are
\((p_{ik}-q_{ik})/2\). Its squared Frobenius norm is
\(\sum_i r_i^2+\tfrac12\sum_{i<k}(p_{ik}-q_{ik})^2\).
Summing these squares over Bob's 20 projectors gives exactly \(F_B\).
The 162-basis weighted and mixed enumerations therefore give
\[
 7E_0+3F_B\le1266M^2,\qquad E_0+2F_B\le371M^2 .
\]
On the closed strip \(a\le F_0/M^2\le b\), keep the preceding caps
\(F=bM^2,\ E=M^2\min(129,371-2a)\) and the weighted Schmidt slope with
\(C_a=\min(1266,2597-11a)/10\).

Use \(J_\lambda=S+\lambda(K-I)\). The two inequalities for \(F_B\)
give the strip energy caps
\[
 \langle V,J_{3/7}V\rangle\le M^2(1266-3a)/7,\qquad
 \langle V,J_2 V\rangle\le M^2(371-2a).
\]
For \(J_0=S\) the cap is \(E\). The local frame eigenvalues on the
symmetric off-diagonal, traceless diagonal, and scalar sectors are
\(1,3/2,4\), respectively. Thus every eigenvalue of \(J_\lambda\)
is at least one. The two scalar-factor sectors have eigenvalues at least
\(4+3\lambda\) for physical Bob-scalar and at least \(4\) for
physical Alice-scalar. For traceless symmetric \(D\), the squared norms
of its two scalar-factor projections are the corresponding squared
partial-trace norms divided by five. Consequently the even part \(D_e\)
satisfies
\[
 \langle D_e,J_\lambda^{-1}D_e\rangle
 \le \|D_e\|_F^2
 -\frac3{20}\big(\|\operatorname{tr}_A D\|_F^2+\|\operatorname{tr}_B D\|_F^2\big)
 -c_\lambda\|\operatorname{tr}_B D\|_F^2,\qquad
 c_\lambda=\tfrac15\!\left(\tfrac14-\tfrac1{4+3\lambda}\right).
\]
Here \(c_{3/7}=9/740\) and \(c_2=3/100\). Cauchy–Schwarz pairs each
dual bound with its own energy cap for the same \(V\).

For \(D=B-nI/25\) with \(B=(13/5)P_R+P_T\), the two marginal spectra
of \(B\) given above determine the centered squared norms. Use their
smaller value for the extra physical \(\operatorname{tr}_B\) coefficient
to cover either stronger-wing orientation. Take the minimum of the
three upper bounds on \(t=\operatorname{tr}[B(I+V)]\).
For \(D=G-(n+L)I/25\), \(G=B+XBX\), and \(L\le U\), each physical
marginal has two diagonals at least \(q=2\alpha[1+z(1-u)]-(n+U)/5>0\)
by the rectangle estimate. Tracelessness gives a squared marginal
floor \(10q^2/3\) for either orientation. For each metric, subtract
its extra \(c_\lambda(10q^2/3)\) from the inherited dual norm cap, then
multiply by that metric's energy cap. The inherited joint reserve
already includes the Bob marginal increment at coefficient \(3/20\).
The extra coefficient is charged once. The trace test and its outward
root update use the minimum of these three squared response caps.

The same-state projected wing deficit uses \(R_-\). The combined
nonincreasing Schur expression uses \(R_+\). The checker recalculates
the rectangle, wing, monotonicity and projected parity guards in each
strip and uses strict squared comparisons with \(L_->T_+\) and positive
left-hand side. Both midpoint children include their shared boundary.
The root \([h,d]\times[0,1]\) includes the edge \(\delta=h\), where
every \(v\) describes zero leakage. The exact sum of closed leaf areas
is \(d-h\) in each strip.

| Closed strip for \(F_0/M^2\) | Leaves | Depth |
| --- | ---: | ---: |
| \([0,115]\) | 43 | 13 |
| \([115,118]\) | 62 | 15 |
| \([118,120]\) | 83 | 17 |
| \([120,121]\) | 55 | 15 |
| \([121,243/2]\) | 48 | 13 |
| \([243/2,122]\) | 48 | 13 |
| \([122,123]\) | 49 | 13 |

The 388 leaves at maximum depth 17 consist of 81 wing-trace cuts and
307 strict moment cuts. The least positive moment margin is in
\([3235668,3235669)/10^{12}\). Every cell closes, so the closed width
box at \(1/10420\) is excluded. Compactness and continuity make the
lower bound strict for the attained minimum. Radial mixing with
\(I/25\) gives the same minimum at exact purity.

~~~sh
python3 -IB experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-10420
~~~

### Shared rectangle and wing leakage and the strict width \(1/10328\)

Let \(m_*\) be the minimum wide projective half-width over real
symmetric trace-one states \(\rho\) on \(\mathbb R^5\otimes\mathbb R^5\)
with \(\rho,\rho^\Gamma\succeq0\) and \(\operatorname{tr}\rho^2\ge49/625\),
where \(\Gamma\) is Bob partial transpose.
The 400 unconditional projectors \(Q_i\) are onto
\((e_a+s e_c)\otimes(e_b+t e_d)/2\) for \(a<c,\ b<d,\ s,t\in\{-1,1\}\).
About center \(1/25\), the closed half-widths are \(m\) on the 48 wide
ports of the registered mask and \(m/2\) on the other 352. The mask
SHA-256 is
`0e0f207b76d03989563032fd7105cc42e089a5f1f393fb1b6ea33f55ed18de30`.
The certificate gives
\[
 \frac{1}{10328}<m_*<w_{116}<
 \frac{354253082797682393226303948599}{10^{32}}.
\]
The exact R116 witness is given below. Its width is strictly above
\(354253082797682393226303948598/10^{32}\). The lower endpoint improves
on \(1/10329\) by \(1/106677912\). The projective half-widths excluded are
\(1/10328\) and \(1/20656\). For \(Q_i/16\), the center is \(1/400\) and
the excluded half-widths are \(1/165248\) and \(1/330496\).

Use \(25\rho=I+V+X\) with traceless Bob-even \(V\), Bob-odd \(X\), and
\(M=25/10328\). The frame energies are
\(F_0=\|V\|_F^2,\ E_0=\langle V,SV\rangle,\ F_B=\langle V,KV\rangle\)
with \(S=S_A\otimes S_B\), \(K=I\otimes S_B\), and the local symmetric
frame operators \(S_A,S_B\) from the Bob-frame certificate. The centered
purity constraint is
\(F_0+\|X\|_F^2\ge24\). The inherited caps on
\(E_0,F_0,E_0+2F_0,7E_0+3F_B,E_0+2F_B\), in units of \(M^2\),
are \(129,123,371,1266,371\), respectively. On a strip
\(a\le F_0/M^2\le b\), use \(F=bM^2\), \(E=\min(129,371-2a)M^2\),
and \(X^2\preceq zI\) with
\[
 z=\left(1+M\left[\frac94+
   \operatorname{up}\!\left(\frac{\min(1266,2597-11a)}{10}
                      \frac{3576398809}{12720000000}\right)\right]\right)^2.
\]
Here \(\operatorname{up}\) rounds the square root outward on the
\(10^{-12}\) grid. Since \(K\succeq I\), the mixed Bob-frame caps also
bound the corresponding Frobenius energies. The Schmidt cap, tail
passes, rectangle and wing geometry, and projected parity estimates are
the ones established above. The stronger wing is named \(W_L\), allowing
either physical orientation.

#### Combining the two trace terms

Use \(R,T,T'\) from the rectangle and active wing construction, with
\(\alpha=13/5\), \(B=\alpha P_R+P_T\), \(n=\operatorname{tr}B=4\alpha+2\)
and \(L=\operatorname{tr}(BX^2)=\alpha L_R+L_T\). For \(H=I+V\succ0\),
both PPT signs imply \(XH^{-1}X\preceq H\). Hilbert–Schmidt
Cauchy–Schwarz gives \(L^2\le t\,\operatorname{tr}(BXHX)\), where
\(t=\operatorname{tr}(BH)>0\). Thus
\[
 L^2/t+t-L\le n+\langle V,B+XBX\rangle.
\]
Use \((L-\kappa t)^2/t\ge0\), substitute
\(t=n+\langle V,B\rangle\), and center using \(\operatorname{tr}V=0\).
With \(\sigma=\kappa^2\) the result is
\[
 (2\kappa-1)L\le \sigma n+\langle V,D_\sigma\rangle,\qquad
 D_\sigma=\sigma B+XBX-(\sigma n+L)I/25 .
\]
In a cell with \(L\ge L_->T_+\ge t\), fix \(\kappa=L_-/T_+\).
The upper bound \(T_+\) uses the three matched frame metrics for
\(B-nI/25\) as in the Bob-frame proof. If \(C_\sigma\) bounds
\(|\langle V,D_\sigma\rangle|^2\), exclude the cell when the square
of the positive \((2\kappa-1)L_- -\sigma n\) exceeds \(C_\sigma\).
Otherwise \((\sigma n+\operatorname{up}(C_\sigma))/(2\kappa-1)\) is
another upper bound on \(L\). The replay also evaluates the separate
trace test with \(D_1\) and retains the smaller upper bound.

The two blocks also admit independent supporting slopes. For \(i=R,T\),
set \(t_i=\operatorname{tr}(P_iH)\) and \(s_i=\operatorname{tr}(P_iXHX)\).
The PPT signs imply \(\left(\begin{smallmatrix}H&X\\X&H\end{smallmatrix}\right)
\succeq0\). Sum its compressions to \((u_0,0),(0,Xu_0)\) over an
orthonormal basis \(u_0\) of each \(i\) to obtain
\(\left(\begin{smallmatrix}t_i&L_i\\L_i&s_i\end{smallmatrix}\right)
\succeq0\). Testing each with \((\kappa_i,-1)\) gives
\(2\kappa_iL_i\le\kappa_i^2t_i+s_i\).
With \(\sigma_i=\kappa_i^2,\ n_\sigma=4\alpha\sigma_R+2\sigma_T\),
center the weighted sum to get
\[
 (2\kappa_T-1)L+2\alpha(\kappa_R-\kappa_T)L_R
 \le n_\sigma+\langle V,D_\sigma\rangle,\qquad
 D_\sigma=\alpha\sigma_R P_R+\sigma_T P_T+XBX-(n_\sigma+L)I/25 .
\]
The stronger replay also tests \((\kappa_R,\kappa_T)=
(\kappa+1/500,\kappa-3/500)\) with \(\kappa=L_-/T_+\).
Use the lower cell bound \(c_R\) on the rectangle correction, given
by \(2\alpha(\kappa_R-\kappa_T)R_-\) for this pair. The checker
verifies \(2\kappa_T-1>0\) and a positive response demand
\((2\kappa_T-1)L_-+c_R-n_\sigma\). On a surviving cell with squared
response cap \(C_\sigma\), the corresponding upper bound on \(L\) is
\((n_\sigma-c_R+\operatorname{up}(C_\sigma))/(2\kappa_T-1)\).
The replay retains the smallest valid upper bound among the three tests.

Since \(P_RXP_T=P_TXP_T=0\), the rectangle supplies the cross term
with \(XBX\). With \(\Delta=z\operatorname{tr}(B^2X^2)-\|XBX\|_F^2\),
\[
 \|D_\sigma\|_F^2
 =4\alpha^2\sigma_R^2+2\sigma_T^2+8\sigma_R\alpha^2z(1-\delta)
  +z[L+\alpha(\alpha-1)L_R]-(n_\sigma+L)^2/25-\Delta .
\]
Evaluate at \(\ell,R_+,L_-\) using the cell's left endpoint,
rectangle trace upper bound and guard \(z<2(n_\sigma+L_-)/25\).
The odd projection of \(D_\sigma\) equals that of \(XBX\), so the
projected parity reserves apply.

#### Marginal and Schur reserves

In a closed cell \([\ell,u]\times[v_-,v_+]\), use
\(w=v\sqrt{2(\delta-h)/g}\), \(e=2w^2\), \(Y=X/\sqrt z\), and
\(j=\|P_T Y P_{W_R}\|_F^2\). The rectangle block of \(Y\) is a scaled
isometry and the active wing gives the cell bounds
\(L_R=z[4(1-\delta)+2w^2]\), \(L_T\ge z(p_-+2k^2)\), and
\(k\ge\max(k_0,A-w)\), where
\[
 A=\tfrac12\bigl[\operatorname{down}\sqrt{1-\ell}
                   +\operatorname{down}\sqrt{1-6d+5\ell}\bigr],
 \qquad p_-=\operatorname{down}\sqrt{(1-\ell)(1-6d+5\ell)}.
\]
Use the rational outer interval for \(w\) with endpoints
\(v_-\operatorname{down}\sqrt{2(\ell-h)/g}\) and
\(v_+\operatorname{up}\sqrt{2(u-h)/g}\).
The convex function \(\alpha w^2+\max(k_0,A-w)^2\) on \(w\ge0\) attains
its minimum at \(\min(A/(\alpha+1),\max(0,A-k_0))\) by the derivatives
of its two quadratic branches. Clip this point to the cell's outer
interval and insert the resulting cost in
\(z[4\alpha(1-u)+p_-+2(\alpha w^2+\max(k_0,A-w)^2)]\) to obtain \(L_-\).

Put \(y=2z-L_T\). For a current upper
bound \(U\) on \(L\), use \(y_-=\max(0,2z-U+\alpha R_-)\).
The wing trace implies
\[
 k^2+j\le K_*=(2-p_-+e_+-y_-/z)/2,\qquad
 0\le j\le J=\min(e_+,2u,K_*-k_-^2).
\]
The replay excludes a cell with \(K_*<k_-^2\), and checks \(zJ\le2\)
on the remaining branch. Here \(R_\pm,k_-,p_-,e_\pm\) are the outward
cell bounds from the inherited geometry.

Define \(q_\sigma=2\alpha(\sigma_R+z(1-u))-(n_\sigma+U)/5\).
The stronger-wing factor's marginal has two diagonals at least
\(q_\sigma+2\sigma_T\) and \(q_\sigma+2zk_-^2\). Write \(S_\sigma\)
for the sum of their squared floors plus a third of the square of
their sum. The other marginal has trace at least \(2q_\sigma+zj\) on
\(U_0\). On the three-dimensional complement let \(d_W\) be the trace
on the active plane \(W'_0\) and \(d_\lambda\) the diagonal on its
kernel line. Centering cancels in \(d_W/2-d_\lambda\).
The weighted \(P_T\) and \(XP_TX\) terms supply at least
\(\sigma_T+zk^2\) to \(d_W/2\).
The rectangle leakage gives at most \(\alpha ze\) on the kernel line,
and the \(XP_TX\) contribution there is at most \(L_T-2zk^2\)
by the \(T'\) output. Hence
\(d_W/2-d_\lambda\ge\sigma_T+z(3k^2-2-\alpha e)+y\). In particular,
\[
 \|\text{weak marginal}\|_F^2
 \ \ge\ \tfrac56(2q_\sigma+zj)^2+C_\perp,\qquad
 C_\perp=\tfrac23\max(0,\sigma_T+z(3k_-^2-2-\alpha e_+)+y_-)^2 .
\]
Indeed the complement variance from
\(2(d_W/2)^2+d_\lambda^2=(d_W+d_\lambda)^2/3+
 (2/3)(d_W/2-d_\lambda)^2\) is orthogonal to the two group traces.

For \(J_\lambda=S+\lambda(K-I)\) take \(\lambda=0,3/7,2\).
The strip energy caps are \(E,(1266-3a)M^2/7,(371-2a)M^2\).
The local eigenvalues \(1,3/2,4\) yield a credit \(3/20\) on each squared
marginal norm and extra credit \(c=0,9/740,3/100\) on the physical
Bob-scalar sector's corresponding squared marginal. The checker
verifies \(S_\sigma\ge(5/6)(2q_\sigma+zJ)^2\). Either orientation
therefore permits the extra credit on the weak group trace floor and
on \(\min(C_\perp,S_\sigma-(5/6)(2q_\sigma+zJ)^2)\). The baseline
coefficient uses the entire complement variance floor.
The weak group constant is \((10/3)q_\sigma^2\). Its increment
\[
 (3/20+c)\big[(10/3)q_\sigma zj+(5/6)z^2j^2\big]
\]
is coupled with the projected parity quadratic using the same \(j\).
The replay clips the quadratic's vertex on \([0,J]\) and takes the
larger of this bound and the separate parity floor with the constant
credits. It multiplies each dual bound by its own strip energy cap
and takes the smallest product.

#### Capped rectangle spectrum

Compress \(zI-X^2\) to \(R\oplus T\), giving the positive semidefinite
matrix \(D\) with blocks \(D_R,D_T,D_{RT}\). Put
\(x=\operatorname{tr}D_R=4z-L_R\) and \(y=\operatorname{tr}D_T=2z-L_T\).
Expanding the deficit gives
\[
 \Delta=\alpha^2(zx-\operatorname{tr}D_R^2)
       +zy-\operatorname{tr}D_T^2-2\alpha\|D_{RT}\|_F^2 .
\]
For the rectangle-to-interior map \(C=P_NY|_R\), the geometry gives
\(D_R=z(\delta I_R-C^{\mathsf T}C)\). Thus the four eigenvalues of
\(D_R\) lie in \([0,q]\) for the cell cap \(q=zu>0\).
Write \(x=b_q q+r\) with \(b_q=\lfloor x/q\rfloor\) and \(0\le r<q\).
At fixed \(x\), moving mass from the smaller of two interior eigenvalues
to the larger increases their squared sum until one reaches an
endpoint. A maximum therefore has at most one interior eigenvalue, giving
\[
 \operatorname{tr}D_R^2\le b_q q^2+r^2=qx-r(q-r).
\]
The rectangle contribution to \(\Delta\) is at least
\(z\alpha^2(1-u)x+\alpha^2r(q-r)\). To bound the new term on the cell,
use \(x\in[4z-R_+,4z-R_-]\). If this interval belongs to a single closed
bin \([b_q q,(b_q+1)q]\), take the smaller endpoint value of the
concave quadratic \((x-b_q q)((b_q+1)q-x)\) and multiply by \(\alpha^2\).
Across bins use zero. Denote this nonnegative cell constant by \(C_R\).

Positivity gives \(\operatorname{tr}D_T^2\le y^2\), and Gram
factorization with \(D_R\preceq qI\) gives \(\|D_{RT}\|_F^2\le qy\).
Thus with \(r_c=z\alpha^2(1-u)\) and \(s=z(1-2\alpha u)\),
\(\Delta\ge r_c x+y(s-y)+C_R\).
Use the quadratic wing bound when \(2(2z-T_-)\le s\) and
\(\alpha s\le r_c\). The first guard gives monotonicity in \(y\)
on its allowed interval, so use \(\max(0,2z-U+\alpha L_R)\).
The second guard makes the resulting bound nonincreasing in \(L_R\),
so evaluate it at \(R_+\). The inherited linear wing bound uses the
same \(R_+\) substitution. Both bounds retain \(C_R\) in the
squared Frobenius cap for all three frame metrics and at every
trace update.

#### Shared leakage reserve

Use the unnormalized maps \(C_X=P_NX|_R\), \(A_X=P_NX|_T\) and the
cell constant \(a_T=z(1-k_-^2)\). The rectangle scaled isometry and
its vanishing wing blocks give \(C_X^\mathsf{T}C_X=z\delta I_R-D_R
\preceq qI_R-D_R\). The rectangle and \(T\) columns have shared
output only in \(N\), so \(D_{RT}=-C_X^\mathsf{T}A_X\).
Removing the disjoint \(T'\) output gives
\(A_X^\mathsf{T}A_X\preceq a_TI_T-D_T\preceq a_TI_T\). Therefore
\[
 D_{RT}D_{RT}^\mathsf{T}\preceq a_T(qI_R-D_R).
\]
In an eigenbasis of \(D_R\), write \(d_i\) for its eigenvalues and
\(r_i\) for the squared row norms of \(D_{RT}\). The displayed bound
gives \(r_i\le a_T(q-d_i)\). The Schur complement of \(D_R\) on its
support gives \(r_i=0\) for \(d_i=0\) and \(\sum_{d_i>0}r_i/d_i\le y\).

Put \(x_-=4z-R_+\), \(x_+=4z-R_-\) and \(c=9q/10\).
If \(d_{\max}\le c\), use the capped-spectrum argument with cap \(c\),
clipping \(x_+\) to \(4c\). This case requires \(x_-\le4c\).
Write \(G_c\) for the resulting lower bound on \(cx-\operatorname{tr}D_R^2\).
The Schur bound gives \(\sum_i r_i\le cy\). The additional reserve over
\(r_c x+y(s-y)\) is at least
\(\alpha^2[(q-c)x_-+G_c]+2\alpha(q-c)y_-\).
If \(d_{\max}\ge c\), the case requires \(x_+\ge c\), and all other
eigenvalues are at most \(b_c=\min(q,x_+-c)\). Then
\[
 \sum_i r_i \le b_c y+(1-b_c/d_{\max})r_{\max}
             \le b_c y+(1-b_c/q)a_T(q-c).
\]
The second inequality uses \(1-b_c/d_{\max}\le1-b_c/q\),
with \(1-b_c/q\ge0\) and \(r_{\max}\le a_T(q-c)\).
The reserve in this case is at least
\(C_R+2\alpha\max(0,(q-b_c)y_--(1-b_c/q)a_T(q-c))\).
Use the minimum over the feasible cases, including the shared
boundary \(d_{\max}=c\), and take its maximum with \(C_R\).
Apply the result on the guarded quadratic wing branch at each trace
update in all three metrics.

#### Exact replay and scope

From the experiments repository root, run the bracket replay with
Python assertions enabled.

~~~sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-10328
~~~

The invocation verifies the mask, 162 weighted incidence bases, the
lower cover, and the R116 upper witness. The lower cover is independent
of the witness coordinates. The fixed strip endpoints are \(0,108\),
then \(i/4\) for \(436\le i\le492\), covering \(0\le F_0/M^2\le123\).
Each strip starts at \([h,d]\times[0,1]\) in \((\delta,v)\). The replay
keeps both closed midpoint children at every split, checks the total
leaf area \(d-h\), and performs at most 12 trace updates per cell.
With a depth limit of 31, all 58 strips close in 2,024 leaves, reaching
depth 25 with zero unresolved cells. There are 268 wing-trace cuts and
1,756 strict moment cuts. The separate, common and independent slope
tests account for 1,459, 155 and 142 of those cuts, respectively.
The smallest positive moment margin is in \([63251,63252)/10^{12}\).
The previous bracket replay remains available with the flag
\(\texttt{--ppt-10329}\).

The slope offsets were selected heuristically. The finite replay
verifies the resulting cover and guards by rational arithmetic with
outward roots. At \(1/10328\) the original slopes leave an unresolved
cell in \([118,473/4]\). The shared leakage reserve closes that cell
with a strict moment margin in \([2270638,2270639)/10^{12}\), and
the run with original slopes reaches a later unresolved cell in the
same strip. Both depth-limited runs leave feasibility undetermined.
The exact control using the retuned slopes and the capped rectangle
reserve alone also closes, with 2,042 leaves at depth 25 and minimum
positive margin \([10786,10787)/10^{12}\).

The feasible set at the purity floor is compact and nonempty, and the
width is a continuous maximum over the 400 weighted deviations.
Exclusion of the closed box gives the strict lower bound for the
attained minimum. Mixing radially with \(I/25\) preserves PPT and
scales the width linearly and the purity excess quadratically, giving
the same minimum at purity exactly \(49/625\). The optimum for this
fixed mask remains open within the stated bracket.

### Deficit contraction and the strict width \(1/10327\)

For the same real PPT model and registered \(48/352\) mask, the exact
replay gives
\[
 \frac{1}{10327}<m_*<w_{116}<
 \frac{354253082797682393226303948599}{10^{32}}.
\]
The lower endpoint improves on \(1/10328\) by \(1/106657256\).
The excluded closed projective half-widths are \(1/10327\) and \(1/20654\).
The excluded closed POVM half-widths are \(1/165232\) and \(1/330464\).
The same compactness and radial mixing argument yields the strict
lower bound at the purity floor and at purity exactly \(49/625\).
The R116 witness and its Bob-plane descent below give the upper bound.

#### Contraction reserve for the joint moment

Keep the preceding strip estimates and independent supporting slopes,
now at \(M=25/10327\). On a cell let
\(P=\operatorname{diag}(qI_R,a_TI_T)\), with \(q=zu>0\) and
\(a_T=z(1-k_-^2)\). The two diagonal upper bounds on the shared
interior Gram and the exact mixed-block identity give \(D\preceq P\).
Since \(X^2\preceq zI\), also \(D\succeq0\). For \(a_T>0\) the scaled
deficit \(K_D=P^{-1/2}DP^{-1/2}\) satisfies \(0\preceq K_D\preceq I\)
and \(K_D^2\preceq K_D\). Taking its two diagonal blocks gives
\[
 D_{RT}D_{RT}^{\mathsf T}\preceq
   \frac{a_T}{q}D_R(qI_R-D_R),\qquad
 D_{RT}^{\mathsf T}D_{RT}\preceq
   \frac{q}{a_T}D_T(a_TI_T-D_T).
\]
When \(a_T=0\), positivity of \(D\) together with \(D\preceq P\) forces
\(D_T=D_{RT}=0\), and the replay uses the rectangle reserve \(C_R\).

Set \(g=qx-\operatorname{tr}D_R^2\), \(S_T=\operatorname{tr}D_T^2\), and
\(t=\|D_{RT}\|_F^2\). The new trace bounds are \(t\le(a_T/q)g\) and
\(t\le q(y-S_T/a_T)\). The reserve above
\(r_c x+y(s-y)\) in the moment identity is
\[
 B_c=\alpha^2g+y^2-S_T+2\alpha(qy-t).
\]
Write \(Y=\max(0,2z-U+\alpha R_-)\), so \(y\ge Y\). With
\(y^2/2\le S_T\le y^2\) and \(C_R\le\alpha^2g\), the wing bound gives
\[
 B_c\ge C_R+[1+\min(c,c/2)]Y^2,\qquad c=2\alpha q/a_T-1.
\]
If \(b_c=2\alpha-\alpha^2q/a_T\ge0\), substituting
\(\alpha^2g\ge\alpha^2(q/a_T)t\) and then using the wing bound gives
\[
 B_c\ge\alpha^2(q^2/a_T)Y+[1+\min(f,f/2)]Y^2,
 \qquad f=b_c q/a_T-1.
\]
The quadratic coefficients are nonnegative in their respective
branches, so the lower bounds are nondecreasing in \(Y\ge0\).
The replay takes their maximum with the shared leakage reserve.
It uses this maximum when \(2(2z-T_-)\le s\) and
\(\alpha s\le r_c\), the same guards for the quadratic wing substitution.
The bound applies throughout the trace updates for all three inverse
metrics.

#### Refined strip replay

From the experiments repository root, run

~~~sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-10327
~~~

The replay subdivides \([118,473/4]\) in \(F_0/M^2\) at
\(1889/16,945/8,1891/16\). The strip estimates apply on each closed
subinterval using the new lower endpoint for the energy and Schmidt
caps and the new upper endpoint for \(F_0\). The other 57 strips use
the preceding partition. Exact bisection checks both children and
verifies the leaf count and closed-cover area on every strip.
The 61 strips close in 2,243 leaves at depth at most 23, with 280
wing-trace cuts and 1,963 moment cuts. The smallest positive moment
margin is in \([181243,181244)/10^{12}\).
The invocation also replays the exact R116 upper witness.

In the refined-partition control using the inherited shared leakage
reserve, the cover closes in 2,245 leaves at depth at most 23, with
minimum moment margin \([184648,184649)/10^{12}\). On the original
partition, the inherited tests reach an unresolved cell at depth 31
in \([118,473/4]\). The contraction reserve closes that same cell
with moment margin \([518301,518302)/10^{12}\). The original
partition with the contraction reserve reaches a later unresolved
cell, and the isolated unsplit strip also reaches the depth-39 limit.
These depth-limited diagnostics leave feasibility undetermined.

### Symmetric frame and the strict width \(1/10326\)

For the same real PPT model and registered \(48/352\) mask,
\[
 \frac{1}{10326}<m_*<w_{116}<
 \frac{354253082797682393226303948599}{10^{32}}.
\]
The lower endpoint improves on \(1/10327\) by \(1/106636602\). The
excluded closed projective half-widths are \(1/10326,1/20652\).
Dividing each projector by 16 gives the excluded normalized POVM
half-widths \(1/165216,1/330432\).

#### Symmetric inverse frame bound

Keep the preceding geometry, contraction reserve and three inverse
metrics. Put \(M=25/10326\). On a closed strip
\(aM^2\le F_0\le bM^2\), the mask caps give
\(E_0\le E=M^2\min(129,371-2a)\). The product frame \(S=S_A\otimes S_B\)
on the Bob-even subspace has \(S\succeq I\). With \(J_2=2S-I\),
\[
 \langle V,J_2 V\rangle=2E_0-F_0\le 2E-aM^2 .
\]
On the centered even subspace the scalar-factor sectors
\(A_0\otimes I_5\) and \(I_5\otimes B_0\), with traceless symmetric
\(A_0,B_0\), are orthogonal and invariant. Both have \(S\succeq4I\),
so \(J_2^{-1}\preceq I/7\) on their sum and \(J_2^{-1}\preceq I\)
on its orthogonal complement. For centered symmetric \(D\), its
Bob-even part \(D_e\) has the same partial traces as \(D\).
The squared norms of the projections onto the two sectors are
\(\|\operatorname{tr}_B D\|_F^2/5\) and
\(\|\operatorname{tr}_A D\|_F^2/5\), respectively.
Cauchy–Schwarz in \(J_2\) gives
\[
 |\langle V,D\rangle|^2\le(2E-aM^2)
 \left[\|D_e\|_F^2-\frac6{35}
   \left(\|\operatorname{tr}_A D\|_F^2+\|\operatorname{tr}_B D\|_F^2\right)\right].
\]

Use this bound for each inherited rectangle–wing supporting shape.
Keep its Schur deficit and constant marginal floors. In the projected
parity bound, charge the same-state weak marginal increment
\((10/3)q_\sigma zj+(5/6)z^2j^2\) at \(6/35\) on the same closed
leakage interval for \(j\). The increment is nonnegative, so the
maximum of this coupled bound and the uniform parity floor is valid.
Taking the minimum with the three inherited squared response caps
gives a subset of their allowed squared responses on each common
cell, shape and feedback bound \(U\). This inclusion holds at fixed
\(U\), even when the two feedback trajectories differ.

#### Closed sectors and exact replay

For fixed \(M\), the four saved R121 subintervals with endpoints
\(118,1889/16,945/8,1891/16,473/4\) are contained in the one closed
R122 strip \([118,473/4]\) and their union equals it. The other 57
strips coincide. On a saved subinterval \([a',b']\subseteq[a,b]\),
\(aM^2\le a'M^2\le F_0\le b'M^2\le bM^2\). The strip geometry is
recomputed in each replay because its parameters depend on the
endpoints. Across the R121 and R122 widths, the same state's
normalized energy \(F_0/M^2\) scales by \((10326/10327)^2\).
For the readout boxes, each port has the same center and weight.
For \(m\le1/10326\),
every condition \(\omega|p-1/25|\le m\), \(\omega=1\) or \(2\),
implies the corresponding condition at \(1/10326\).
The same inclusion holds after POVM normalization.

From the experiments repository root, run

~~~sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-10326
~~~

The replay checks closed bisections, leaf counts and areas,
with outward roots on the \(10^{-12}\) grid and at most 12 feedback
steps per cell. All 58 strips close in 1,242 leaves at depth at most
16, with 270 wing-trace cuts and 972 strict moment cuts. The least
positive moment margin is in \([34127,34128)/10^{12}\).
Compactness and continuity make the lower bound strict. Radial
mixing gives the same minimum at exact purity \(49/625\).
The invocation replays the exact R116 upper witness and its binding
port checks. Its Bob-plane descent gives \(m_*<w_{116}\).

### Bob-weighted inverse frame and the strict width \(1/10325\)

For the same real PPT model at the purity floor and at exact purity,
\[
 \frac{1}{10325}<m_*<w_{116}<
 \frac{354253082797682393226303948599}{10^{32}}.
\]
The lower endpoint improves on \(1/10326\) by \(1/106615950\). The
excluded closed projective half-widths are \(1/10325,1/20650\) on the
48 wide and 352 narrow ports respectively. Dividing the projectors by
16 gives the corresponding normalized POVM half-widths
\(1/165200,1/330400\).

Put \(M=25/10325\), \(K=I\otimes S_B\) and
\(F_B=\langle V,KV\rangle\) in the physical Alice–Bob coordinates.
On a closed strip \(aM^2\le F_0\le bM^2\), use
\(J=I+2(S-I)+4(K-I)\succeq I\). The registered mask cap
\(E_0+2F_B\le371M^2\) gives
\[
 \langle V,JV\rangle=2E_0+4F_B-5F_0\le(742-5a)M^2.
\]
On the centered even subspace, the two scalar-factor sectors reduce
\(J\). On \(A_0\otimes I_5\), \(S\succeq4I\) and \(K=4I\), so
\(J\succeq19I\). On \(I_5\otimes B_0\), \(S\succeq4I\) and
\(K\succeq I\), so \(J\succeq7I\). With the same projection norms
as for \(J_2\), Cauchy–Schwarz in \(J\) yields
\[
 |\langle V,D\rangle|^2\le(742-5a)M^2
 \left[\|D_e\|_F^2-\frac{18}{95}\|\operatorname{tr}_A D\|_F^2
                     -\frac6{35}\|\operatorname{tr}_B D\|_F^2\right].
\]

Keep the Schur and parity bounds for each supporting shape. Write
\(H\) for the strong marginal floor, \(C\) for the weak complement
floor, and \(W(j)=(5/6)(2q_\sigma+zj)^2\) for the weak group floor
on the inherited interval \(0\le j\le j_{\max}\). The guard
\(H\ge W(j_{\max})\) and monotonicity of \(W\) give the lower bound
\(W(j)+\min(C,H-W(j_{\max}))\) on the physical \(\operatorname{tr}_A\)
squared marginal in either wing orientation. It is at most \(W(j)+C\)
in the weak orientation and at most \(H\) in the strong orientation.
The sum of both squared marginals is at least \(H+W(j)+C\).
Use the charge \(6/35\) on the sum and the extra \(12/665\) on the
orientation-safe bound. The constant floors are charged at \(j=0\).
The increment \(W(j)-W(0)\) enters the projected parity quadratic
at total charge \(18/95\) on the same closed interval and at the same
state as the parity terms. Its nonnegativity also permits the uniform
parity floor. Take the minimum with all four previous response caps
at every supporting shape and feedback bound \(U\).

From the experiments repository root, run

~~~sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-10325
~~~

The exact cover keeps the original 58 closed strips, with endpoints
\(0,108,i/4\) for \(436\le i\le492\). It checks closed bisections,
leaf counts and areas with outward roots on the \(10^{-12}\) grid
and at most 12 feedback steps per cell. All strips close in 1,101
leaves, with 255 wing-trace cuts and 846 strict moment cuts. The
maximum reached depth is 15 and the least positive moment margin is
in \([1620440,1620441)/10^{12}\). Compactness and continuity turn closed
exclusion into a strict lower bound. Radial mixing with \(I/25\)
gives the same attained minimum at exact purity. The invocation
also replays the R116 witness, whose binding-port checks support
the Bob-plane descent below and give \(m_*<w_{116}\).

### Scalar projection budget and the strict width \(1/10324\)

In the registered real fixed-mask PPT model, at the purity floor and
at exact purity \(49/625\), the bracket improves to
\[
 \frac{1}{10324}<m_*<w_{116}<
 \frac{354253082797682393226303948599}{10^{32}}.
\]
The lower endpoint increases by \(1/106595300\). The excluded closed
projective half-widths are \(1/10324,1/20648\), and the corresponding
normalized POVM half-widths are \(1/165184,1/330368\).

Put \(M=25/10324\) and \(f=F_0/M^2\). In the traceless Bob-even space,
let \(P\) project onto the orthogonal sum of the two sectors with
one scalar factor, and put \(g=\|PV\|_F^2/M^2\). The local frame has
eigenvalues \(1,3/2,4\) with eigenvalue \(4\) on the scalar factor,
so \(S-I\succeq3P\) and \(E_0/M^2\ge f+3g\). On a closed strip
\(a\le f\le b\), the registered caps \(E_0\le129M^2\) and
\(E_0+2F_0\le371M^2\) give
\[
\begin{aligned}
 0\le g&\le G=\min\{b,(129-a)/3,371/3-a,129/4,371/6\},\\
 0\le f-g&\le w(g)=\min\{b-g,129-4g,371/3-2g\}.
\end{aligned}
\]
Here \(f\ge g\) also gives the last two bounds in \(G\).

For the inherited rank-four rectangle and rank-two wing, let
\(B=\alpha P_R+P_T\) with \(\alpha=13/5\), \(n=4\alpha+2=62/5\),
and \(B_c=B-(n/25)I\). The two partial trace spectra of \(B\) are
\((2\alpha+2,2\alpha,0,0,0)\) and \((2\alpha,2\alpha,1,1,0)\) in
either order. Center each by subtracting \(n/5\) from its entries.
The squared norms of the two scalar projections are one fifth of
the respective centered marginal squared norms. Thus
\(p=\|PB_c\|_F^2=9182/625\) and
\(c=\|(I-P)B_c\|_F^2=5124/625\), since \(\|B\|_F^2=4\alpha^2+2\).
Orthogonal Cauchy–Schwarz for the same \(V\) gives
\[
 \operatorname{tr}(B(I+V))\le n+M\bigl(\sqrt{pg}+\sqrt{c\,w(g)}\bigr).
\]
Split \([0,G]\) at the pairwise crossings of the three affine
functions in \(w\). On a piece with \(w(g)=u-vg\), differentiation
gives the maximizing point \(pu/[v(p+vc)]\) clipped to that piece,
including its endpoints. Round both roots of the radicands scaled
by \(M^2\) upward on the \(10^{-12}\) grid. Take the smaller of the
resulting trace cap and the inherited cap before selecting slopes
and applying feedback with the symmetric \(J_2\) response. On
\([485/4,243/2]\) the trace cap drops from \(12491501283489/10^{12}\)
to \(12490012035237/10^{12}\). It tightens on 57 strips.

From the experiments repository root, run

~~~sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-10324
~~~

The same 58 closed strips exhaust in 1,281 leaves, with 270 wing-trace
cuts and 1,011 strict moment cuts. The maximum depth is 17 and the
least positive moment margin lies in \([1386408,1386409)/10^{12}\).
Compactness and continuity make the exclusion strict, and radial
mixing identifies the minimum at the floor with the minimum at
exact purity. This invocation also checks the R116 upper witness
and the binding-port hypotheses of the Bob-plane descent below.

### Coupled wing deficit and the strict width \(1/10323\)

For the registered real fixed-mask PPT model at the purity floor and at
exact purity \(49/625\),
\[
 \frac{1}{10323}<m_*<w_{116}<
 \frac{354253082797682393226303948599}{10^{32}}.
\]
The lower endpoint increases by \(1/106574652\). The excluded closed
projective half-widths are \(1/10323,1/20646\) on the 48 wide and 352
narrow ports. The normalized POVM half-widths are \(1/165168,1/330336\).

Use the scalar projection budget at \(M=25/10323\), with both the
symmetric and Bob-weighted inverse-frame response caps. On an inherited
rectangle and wing cell, let \(u\) be the upper rectangle deficit,
\(k\) the lower wing isometry, \(q=zu\), and \(A=z(1-k^2)\).
The compressed deficit \(D=zI_{R\oplus T}-(X^2)|_{R\oplus T}\) satisfies
\(0\preceq D\preceq\operatorname{diag}(qI_R,AI_T)\).
Write \(x=\operatorname{tr}D_R\), \(y=\operatorname{tr}D_T\),
\(G=qx-\operatorname{tr}D_R^2\), \(S=\operatorname{tr}D_T^2\),
and \(t=\|D_{RT}\|_F^2\). The moment deficit is
\[
 \Delta=rx+sy+\alpha^2G-S+2\alpha(qy-t),\qquad
 r=z\alpha^2(1-u),\quad s=z-2\alpha q,\quad\alpha=13/5.
\]
For \(A>0\), the two blocks of the squared normalized contraction give
\(t\le(A/q)G\) and \(t\le q(y-S/A)\). The wing rank and positivity give
\(y^2/2\le S\le y^2\). If \(C_R\le\alpha^2G\) is the inherited
rectangle spectral reserve, the wing inequality gives
\(\Delta\ge rx+P_w(y)\) with
\[
 P_w(y)=sy+\min(c,c/2)y^2+C_R,\qquad c=2\alpha q/A-1 .
\]
When \(\eta=2\alpha-\alpha^2q/A\ge0\), use
\(\alpha^2G\ge\alpha^2(q/A)t\) before the wing bound on \(t\).
This gives \(\Delta\ge rx+P_b(y)\) with
\[
 P_b(y)=(s+\alpha^2q^2/A)y+\min(f,f/2)y^2,\qquad f=\eta q/A-1 .
\]
For each usable polynomial \(P\), put \(W=2z-T_-\) and check
\(0\le P'\le r/\alpha\) at both endpoints of \([0,W]\).
At the current feedback bound \(\alpha L_R+L_T\le U\), physical
\(y=2z-L_T\) is at least \(Y(L_R)\), where
\[
 Y(v)=\min(W,\max(0,2z-U+\alpha v)).
\]
The clamp is nondecreasing and \(\alpha\)-Lipschitz. The derivative
guard therefore makes \(r(4z-v)+P(Y(v))\) nonincreasing, so substituting
\(R_+\ge L_R\) gives a lower bound on \(\Delta\), including when the
unclamped value at \(R_+\) exceeds \(W\). Take the maximum with the
inherited deficit. For \(A=0\), use the inherited deficit.

From the experiments repository root, run

~~~sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-10323
~~~

All 58 closed strips exhaust in 1,117 leaves, with 255 wing-trace cuts
and 862 strict moment cuts. The maximum reached depth is 15 at depth cap
19. The least positive moment margin is in \([467827,467828)/10^{12}\).
Compactness and continuity give strictness. A diagonal PPT state with
entries \(29/125\) and 24 copies of \(4/125\) has the required exact
purity. Radial mixing with \(I/25\) identifies the attained minima at the
floor and at exact purity. The replay also checks the R116 upper witness
and the binding-port hypotheses of the Bob-plane descent below.

### Joint weak-marginal and parity reserve at \(1/10322\)

For the same real fixed-mask PPT model at the purity floor and at exact
purity \(49/625\), the attained minimum satisfies
\[
 \frac1{10322}<m_*<w_{116}<
 \frac{354253082797682393226303948599}{10^{32}} .
\]
The increment over \(1/10323\) is \(1/106554006\). The excluded closed
projective half-widths are \(1/10322,1/20644\). The corresponding
normalized POVM half-widths are \(1/165152,1/330304\).

Use the scalar projection budget and coupled deficit above at
\(M=25/10322\). Write the inherited rank-four rectangle as
\(R=A_0\otimes U_0\) and the rank-two wing as \(T=a_0\otimes W'_0\),
where \(a_0,a_1\) span \(A_0\) orthonormally and
\(U_0^\perp=W'_0\oplus\mathbb R\lambda_0\).
Put \(T'=a_1\otimes W'_0\), \(W_R=A_0^\perp\otimes U_0\),
\(N=A_0^\perp\otimes U_0^\perp\), and \(Y=X/\sqrt z\).
Set \(j=\|P_{W_R}YP_T\|_F^2\), \(e=\|P_NYP_R\|_F^2\), and \(\alpha=13/5\).
The real symmetry and partial-transpose oddness of \(Y\) give
\(Y_{a_i u,a_0 w}=-Y_{a_i w,a_0 u}\) for \(a_i\in A_0^\perp\),
\(u\in U_0\), and \(w\in W'_0\), in either physical orientation.
Consequently the rectangle leakage into \(A_0^\perp\otimes W'_0\)
is at least \(zj\) and its leakage into \(A_0^\perp\otimes\mathbb R\lambda_0\)
is at most \(z(e-j)\). The inherited rectangle block and
rectangle-to-wing zeros give these same bounds for the contributions
of \(XP_RX\) to the weak marginal on \(W'_0\) and \(\lambda_0\).
For \(XP_TX\), the output \(T'\) contributes \(2zk_{\rm phys}^2\)
on \(W'_0\). Since \(W_R\) and \(T'\) are distinct outputs orthogonal
to the \(\lambda_0\) output, its contribution there is at most
\(L_T-2zk_{\rm phys}^2-zj\), where \(L_T=\operatorname{tr}(P_TX^2)\).

In the inherited centered moment observable, let \(d_W\) be the weak
marginal trace on \(W'_0\) and \(d_\lambda\) its entry on \(\lambda_0\).
The scalar center cancels from their difference. The \(\sigma_T P_T\)
term contributes \(\sigma_T\), giving
\[
 d_W/2-d_\lambda
 \ge \sigma_T+z(3k_{\rm phys}^2-2-\alpha e)+(2z-L_T)+(49/10)zj.
\]
On a cell use \(k\le k_{\rm phys}\), \(e\le e_+\) and
\(y_-\le2z-L_T\), and let \(g_\perp=\sigma_T+z(3k^2-2-\alpha e_+)+y_-\).
The squared weak-marginal norm is bounded below by the sum of its two
orthogonal charges \(W(j)=(5/6)(2q_\sigma+zj)^2\) and
\(C(j)=(2/3)\max(0,g_\perp+(49/10)zj)^2\).

For each of the five inherited metrics, assign weak and strong
coefficients \(b_w,b_s\) by assigning its additional charge to the
marginal for the physical Bob-scalar sector. Retain \(b_wW(0)+b_sH\),
where \(H\) is the
strong-marginal floor. Add the larger of uniform parity plus
\(b_wC(0)\) and the minimum of projected parity plus
\(b_w(W(j)-W(0)+C(j))\) on the inherited closed leakage interval.
Both floors bound the same sum. The latter minimum is exact by
splitting at the clamped activation point of \(C\) and clipping the
quadratic vertex on each piece. Take the minimum of the five metric
caps and the inherited response in each orientation, then the maximum
of these two bounds before the existing feedback update.

~~~sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-10322
~~~

The 58 closed strips exhaust in 1,125 leaves with 255 wing-trace cuts
and 870 strict moment cuts. Maximum depth is 15 at cap 19, and the least
positive moment margin is in \([338512,338513)/10^{12}\).
The inherited cover also closes at this target. The new reserve changes
the separate test from a negative to a positive squared gap on an exact
cell at common initial feedback, where the inherited joint test already
excludes it. Compactness and radial mixing give the strict lower bound
at both purity conventions as above. This invocation also replays the
R116 witness and the hypotheses of its strict descent.

### Disjoint-output Gram reserve at \(1/10321\)

In the registered real fixed-mask PPT model, at the purity floor and at
exact purity \(49/625\), the attained minimum satisfies
\[
 \frac1{10321}<m_*<w_{116}<
 \frac{354253082797682393226303948599}{10^{32}} .
\]
The increment over \(1/10322\) is \(1/106533362\). The excluded closed
projective half-widths are \(1/10321,1/20642\) and the corresponding
normalized POVM half-widths are \(1/165136,1/330272\).
Use the same mask, frame, strip partition, and physical orientation bounds
as above, with all width-dependent quantities recomputed at \(M=25/10321\).

Use the rectangle and wing notation from the preceding section.
Write \(D=zI_{R\oplus T}-(X^2)|_{R\oplus T}\) for the deficit under
compression, \(q=zu\), \(A=z(1-k^2)\), and
\(J=(P_{W_R}X|_T)^*(P_{W_R}X|_T)\), so that \(\operatorname{tr}J=zj\).
Here \(u\) bounds the rectangle deficit parameter \(\delta\) above and
\(k\) bounds the physical wing isometry parameter \(k_{\rm phys}\) below.
In both physical orientations,
\[
 0\preceq D\preceq \operatorname{diag}(q I_R,A I_T-J).
\]
The lower inequality follows from \(X^2\preceq zI\).
Put \(C=P_N X|_R\) and \(F=P_N X|_T\). The difference between the
right-hand side and \(D\) has rectangle block
\(C^*C+z(u-\delta)I_R\) and mixed block \(C^*F\), since
\(XR\subset R\oplus N\) and \(P_R X|_T=0\).
The disjoint wing outputs \(T'\) and \(W_R\) contribute
\(zk_{\rm phys}^2I_T\) and \(J\), respectively, to the wing Gram block.
Removing both leaves a wing block in the difference that dominates
\(F^*F\). The difference therefore dominates \([C\ F]^*[C\ F]\).

Let \(y=\operatorname{tr}D_T\), \(S=\operatorname{tr}(D_T^2)\), and
\(t=\|D_{RT}\|_F^2\). For \(q>0\), normalize by the inverse square root
of \(\operatorname{diag}(qI_R,K_\epsilon)\), with
\(K_\epsilon=AI_T-J+\epsilon I_T\), and square the resulting positive
contraction. Its wing block gives \(t/q+B_\epsilon\le y\), where
\(B_\epsilon=\operatorname{tr}(D_TK_\epsilon^{-1}D_T)\).
Since \(K_\epsilon\preceq(A+\epsilon)I_T\), we have
\(S\le(A+\epsilon)B_\epsilon\). Hilbert–Schmidt Cauchy–Schwarz gives
\(y^2\le(2A-zj+2\epsilon)B_\epsilon\).
The trace inequality gives \(y+zj\le2A\). For \(y>0\) the limit yields
\[
 t\le q\left(y-\frac{y^2}{2A-zj}\right).
\]
For \(y=0\) or \(q=0\), positivity forces the mixed block to vanish.

In the inherited coupled deficit let \(x=\operatorname{tr}D_R\),
\(G=qx-\operatorname{tr}(D_R^2)\), \(r=z\alpha^2(1-u)\), and
\(s=z-2\alpha q\), with \(\alpha=13/5\). Its expression is
\(rx+sy+\alpha^2 G-S+2\alpha(qy-t)\). For the wing branch keep the
inherited rectangle reserve \(C_R\le\alpha^2G\) and set
\(c=2\alpha q/A-1\). For the both-block branch use the inherited bound
\(t\le (A/q)G\), set \(\eta=2\alpha-\alpha^2q/A\ge0\), and set
\(c=\eta q/A-1\). For either positive-curvature branch, the two bounds
on \(B_\epsilon\) give a term \(cAy^2/(2A-zj)\) in place of
\(cy^2/2\). The linear coefficient is \(b=s\) in the wing branch and
\(b=s+\alpha^2q^2/A\) in the both-block branch. The wing branch also
keeps \(C_R\). The inequality \(A/(2A-zj)\ge1/2+zj/(4A)\)
therefore gives an additional \(cy_-^2zj/(4A)\) for a cell lower bound
\(y_-\le y\).

Use the inherited common-trace substitution for the base polynomial when
\(b\ge0\) and \(\alpha(b+cW)\le r\), where \(W=2z-T_-\) is the cell
upper bound for \(y\). Evaluate at \(L_R=R_+\) and
\(y=\min(W,\max(0,2z-U+\alpha R_+))\). The Gram reserve is used only
with \(A>0\), \(y_->0\), and a positive upper endpoint for \(j\).
Add the linear increment to the projected parity and weak-marginal
minimum with the same \(j\). The uniform parity alternative uses zero
for this increment. Take the minimum of the valid branch and metric
caps and the inherited cap in each physical orientation, then take
the maximum across orientations.

~~~sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-10321
~~~

The exact rational replay excludes all 1,136 leaves of the 58 closed
strips with 257 wing-trace cuts and 879 strict moment cuts. The maximum
depth is 15 at cap 19. The least positive moment margin lies in
\([660334,660335)/10^{12}\). The Gram reserve yields zero strict
response improvements at this endpoint. All cuts follow from the
inherited inequalities evaluated at \(1/10321\). Compactness and radial
mixing give strictness at both purity conventions. The same invocation
replays the R116 witness and the binding-port hypotheses of its strict
Bob-plane descent.


### Exact closed cover at \(1/10320\)

In the registered real fixed-mask PPT model, at purity at least \(49/625\)
and at exact purity \(49/625\), the attained minimum satisfies
\[
 \frac1{10320}<m_*<w_{116}<
 \frac{354253082797682393226303948599}{10^{32}} .
\]
The increment over \(1/10321\) is \(1/106512720\). The excluded closed
projective half-widths are \(1/10320,1/20640\), and the corresponding
normalized POVM half-widths are \(1/165120,1/330240\).

Set \(M=25/10320\) in the inherited mask, frame and rectangle–wing
inequalities. Increasing the width enlarges the feasible set, so the
lower bound requires a new closed cover. Use the same 58 closed strips
with endpoints \(0,108,i/4\) for \(436\le i\le492\), covering
\(F_0/M^2\in[0,123]\). On each strip \([a,b]\), take
\[
 F=bM^2,\quad E=\min(129,371-2a)M^2,\qquad
 z=\left(1+M\left(\frac94+
   \operatorname{up}\sqrt{\frac{\min(1266,2597-11a)}{10}
                    \frac{3576398809}{12720000000}}\right)\right)^2 .
\]
Here \(X^2\preceq zI\), the closed shape domain is
\([h,d]\times[0,1]\) in \((\delta,v)\), and the leakage coordinate is
\(w=v\sqrt{2(\delta-h)/g}\). Evaluate the projection trace cap and
the R118–R126 moment bounds in both physical orientations at this
width. The rectangle weight is \(13/5\). The supporting slopes are
\((1,1),(r,r),(r+1/500,r-3/500)\), where \(r=L_{\min}/T\).
Use up to 12 feedback iterates. The preceding Gram reserve is disabled
for the exclusion at this endpoint.

Each bisection retains both closed midpoint children, so their union
is the parent including the shared boundary. A wing-trace cut uses
\(\operatorname{tr}(P_T X^2)>2z\). A moment cut has positive demand
strictly greater than the directed upper root of its squared response
cap. Directed roots are rational on the grid \(10^{-12}\).
The exact replay checks the target geometry and covers all 58 strips
with 1,147 excluded leaves, 1,089 splits, 257 wing-trace cuts and 890
moment cuts, at maximum depth 15 and depth limit 19. The least positive
moment margin belongs to \([1826753,1826754)/10^{12}\). There are zero
unresolved cells.

At depth 14 there are 35 parents requiring subdivision in eight strips.
The first, in ascending strip order and high-child-first traversal,
lies in \([118,473/4]\). In coordinates \(t=(\delta-h)/(d-h)\) and
\(v\) its box is \([127/128,1]^2\). Its 21 moment evaluations have
best squared gap in \([-10719934,-10719933)/10^{12}\).
The inherited delta midpoint at \(t=255/256\) closes both children.
Alternatively split only the \(v\) interval at \(191/192\). The two
closed children have positive moment margins in
\([20976869,20976870)/10^{12}\) and \([15642400,15642401)/10^{12}\),
respectively. They cover the entire parent including the shared
boundary. The replay retains the inherited midpoint cover and checks
this alternative refinement on the same parent.

~~~sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-10320
~~~

The nonempty compact real PPT purity-floor set admits an attained
minimum of the continuous maximum weighted deviation. Closed
exclusion implies strictness. Mixing radially with \(I/25\) preserves
PPT and scales excess purity quadratically and the width linearly,
so the purity-floor and exact-purity minima agree. The invocation
also reconstructs the R116 upper witness and checks the hypotheses
of its strict Bob-plane descent. The exact optimum remains open.


### Exact closed cover at \(1/10319\)

In the registered real fixed-mask PPT model, at purity at least \(49/625\)
and at exact purity \(49/625\), the attained minimum satisfies
\[
 \frac1{10319}<m_*<w_{116}<
 \frac{354253082797682393226303948599}{10^{32}} .
\]
The increase over \(1/10320\) is \(1/106492080\).
Use the same mask, frame, 58 closed strips, physical rectangle–wing
inequalities, and directed rational roots as in the preceding section,
with all width-dependent quantities recomputed at \(M=25/10319\).
The excluded closed projective half-widths are \(1/10319,1/20638\).
The corresponding normalized POVM half-widths are \(1/165104,1/330208\).

In ascending strip order and high-child-first traversal, the first
unexcluded depth-14 cell lies in \([118,473/4]\). Its closed box is
\([127/128,1]^2\) in \((t,v)\), where \(t=(\delta-h)/(d-h)\).
The largest of its 21 squared demand-minus-cap gaps is in
\([-27351799,-27351798)/10^{12}\). On this cell the disjoint-output
Gram reserve has \(q/A\in[112381422105,112381422106)/10^{12}\),
where \(q=zu\) and \(A=z(1-k^2)\). Both branch curvatures are
negative, so the canonical Gram test admits zero reserves and gives
the same gaps. The closed split at \(t=255/256\) excludes both children.
In increasing \(t\) order their moment margins are in
\([1433107212,1433107213)/10^{12}\) and
\([582213135,582213136)/10^{12}\).

The inherited physical midpoint replay excludes all 1,156 leaves with
257 wing-trace cuts and 899 strict moment cuts. Its maximum depth is 15
at cap 19, with zero unresolved cells. Its least positive moment margin
is in \([5285127,5285128)/10^{12}\). Compactness and radial mixing give
strictness at the two purity conventions. The invocation reconstructs
the R116 upper witness and checks the hypotheses of its strict Bob-plane
descent.

~~~sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-10319
~~~


### Exact closed cover and same-state marginal cut at \(1/10318\)

In the registered real fixed-mask PPT model, at purity at least \(49/625\)
and at exact purity \(49/625\), the attained minimum satisfies
\[
 \frac1{10318}<m_*<w_{116}<
 \frac{354253082797682393226303948599}{10^{32}}.
\]
The increase over \(1/10319\) is \(1/106471442\). The excluded closed
projective half-widths are \(1/10318,1/20636\), and the normalized POVM
half-widths are \(1/165088,1/330176\).

Use the same 400 real projectors in dimension \(5\otimes5\), traded mask
of 48 wide ports, centered parity split \(25\rho=I+V+X\), and frame
bounds as above. Recompute the strip geometry, scalar projection trace
cap, and physical moment bounds at \(M=25/10318\) for all 58 closed
strips, with directed roots on the \(10^{-12}\) grid. The inherited
physical midpoint cover reaches depth 15 at cap 19. Its two closed
children at each split retain the shared boundary. Exact area accounting
gives 1,168 excluded leaves (258 wing-trace and 910 strict moment cuts),
1,110 splits, and zero unresolved cells. The least positive unsquared
moment margin lies in \([91414,91415)/10^{12}\).

The inherited cover first splits a depth-14 parent on strip
\([471/4,118]\), the 38th strip in ascending order. In high-child-first
order this parent is \([127/128,1]^2\) in \(((\delta-h)/(d-h),v)\).
Its best squared gap over 21 evaluations lies in
\([-4006904,-4006903)/10^{12}\). In the Gram test with \(q=zu\) and
\(A=z(1-k^2)\), \(q/A\) is in \([112373402181,112373402182)/10^{12}\).
Both curvatures are negative, so the test admits zero reserves and
leaves all 21 response pairs equal to the inherited ones. Splitting
the parent at \((\delta-h)/(d-h)=255/256\) gives two closed children
whose positive moment margins in increasing \(\delta\) order are in
\([1496866544,1496866545)/10^{12}\) and
\([645852879,645852880)/10^{12}\).

#### Kernel-plane contribution on the first parent

Use the stronger wing's factor labels for the geometric argument, as
above. Write \(Y=X/\sqrt z\), \(R=A_0\otimes U_0\),
\(W_R=A_0^\perp\otimes U_0\), \(N=A_0^\perp\otimes U_0^\perp\), and
\(U_0^\perp=W'_0\oplus\mathbb R\lambda\). Use \(a_0\otimes\lambda\)
in the inherited 24-direction spectral subspace, with
\(T=a_0\otimes W'_0\), \(T'=a_1\otimes W'_0\), and orthonormal
\(a_0,a_1\) in \(A_0\). In each physical orientation set
\[
 \begin{aligned}
 e&=\|P_NY|_R\|_F^2,& j&=\|P_{W_R}Y|_T\|_F^2,\\
 \gamma&=\|P_{A_0\otimes\lambda}Y|_{W_R}\|_F^2,&
 g_2&=\|P_{A_0^\perp\otimes\lambda}Y|_T\|_F^2 .
 \end{aligned}
\]
Partial-transpose oddness exchanges weak indices. Thus \(\gamma\)
is also the rectangle leakage into \(A_0^\perp\otimes\lambda\), and
the distinct \(W'_0\) leakage includes \(j\). Hence
\(0\le\gamma\le e-j\). The product-vector estimate gives
\(g_2\ge p(\delta)-\gamma\). The three output spaces \(T'\), \(W_R\)
and \(A_0^\perp\otimes\lambda\) are orthogonal, giving
\(L_T/z\ge2k_{\rm phys}^2+j+g_2\).

With the same \(\bar w\) and \(k_0\) as in the two-wing trace bound,
let \(c=(k_0-\bar w)/(4\bar w(k_0+\bar w))\) and \(G=4k_0c\).
The inherited signed wing trace bound gives
\(k_{\rm phys}\ge A(\delta)-w+c\gamma\). Both \(k_0\) and
\(A_- - w_+\) are lower bounds for \(A(\delta)-w\), so for the cell's
\(k=\max(k_0,A_- - w_+)\) we have \(2k_{\rm phys}^2\ge2k^2+G\gamma\).
The exact strip guard gives \(G>1\). For the cell lower bounds
\(p=p_-\) and \(y_{\rm lo}=\max(0,2z-U+(13/5)R_-)\) on
\(2z-L_T\), define
\[
 H=2-p-2k^2-y_{\rm lo}/z .
\]
Combining the inequalities gives \(j+(G-1)\gamma\le H\).
For the audited feedback states \(H\ge0\). In particular
\(\gamma\le\gamma_{\rm hi}=\min(e_{\rm hi},H/(G-1))\) and \(j\le H\).

Write \(d_W\) for the centered weak marginal trace on \(W'_0\) and
\(d_\lambda\) for its expectation on \(\lambda\). With \(\alpha=13/5\),
the rectangle contributes \(\alpha z((e-\gamma)/2-\gamma)\)
to \(d_W/2-d_\lambda\), the wing contributes at least
\(3zk_{\rm phys}^2+zj-L_T\), and the \(\sigma_T P_T\) term contributes
\(\sigma_T\). The center cancels. Therefore
\[
 g_K=\sigma_T+z(3k^2-2+\alpha(e_{\rm lo}/2-3\gamma_{\rm hi}/2))+y_{\rm lo},
 \qquad d_W/2-d_\lambda\ge g_K+zj .
\]
The inherited lower bound \(g_{\rm old}+(49/10)zj\) also holds on
this same state. The weak-marginal projection onto
\(\operatorname{diag}(1/2,1/2,-1)\) on \(W'_0\oplus\mathbb R\lambda\)
is orthogonal to the \(U_0\)-versus-complement trace charge and has
squared norm at least
\[
 \frac23\max(0,g_K+zj,g_{\rm old}+(49/10)zj)^2 .
\]

For each of the five matched metrics in each physical orientation,
minimize projected parity plus the weak \(U_0\) increment and this
complement charge on the closed inherited \(j\) interval. Use the
intersections of the three affine terms in the maximum and the clipped
rational quadratic vertex on each piece. Compare this minimum with the
uniform parity floor plus the complement charge at \(j=0\). Charge
the constant weak and strong marginal floors once, take the minimum
over the matched metric caps and the inherited cap in each orientation,
then the maximum of the two orientation caps. Use the same three
supporting slope pairs and feedback as in the physical cover.

On the first parent, either narrowing the leakage interval alone or
improving the uniform term alone reproduces the 21 inherited exact
response pairs. The joint marginal charge closes the parent at the
split slope of the second feedback iterate, on the inherited \(j\)
interval, with six response pairs. Adding \(j\le H\) to that joint
charge gives exactly the same six pairs. At the same demand and
feedback trace cap, the squared gap changes from
\([-9165577,-9165576)/10^{12}\) to \([1349630,1349631)/10^{12}\).
The unsquared margin is in \([3545323,3545324)/10^{12}\), and the
single closed cut covers exactly the union of the two midpoint
children. This gives a local substitution removing one split and
one leaf. The replay verifies the inherited cover and this
substitution separately.

Compactness and radial mixing give strictness at the purity floor and
at exact purity. The same invocation reconstructs the exact R116
witness with width in
\((354253082797682393226303948598,354253082797682393226303948599)/10^{32}\)
and checks the binding-port hypotheses of its strict Bob-plane descent.

~~~sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-10318
~~~


### Selected-column Gram reserve and the strict width \(1/10317\)

In the registered real fixed-mask PPT model, the attained minimum at
purity at least \(49/625\), and also at exact purity \(49/625\), satisfies
\[
 \frac1{10317}<m_*<w_{116}<
 \frac{354253082797682393226303948599}{10^{32}}.
\]
The increase over \(1/10318\) is \(1/106450806\). The excluded closed
projective half-widths are \(1/10317,1/20634\), and the corresponding
normalized POVM half-widths are \(1/165072,1/330144\).

Use the same real trace-one \(5\otimes5\) PPT state class, 400 product
projectors centered at \(1/25\), and fixed mask of 48 wide and 352
narrow ports. With \(M=25/10317\), use the centered even/odd decomposition
\(25\rho=I+V+X\) and the inherited frame, strip trace budget, Schur
deficit, and matched physical inverse metrics. In units of \(M^2\) the
caps on \(F_0,E_0,E_0+2F_0,E_0+2F_B,7E_0+3F_B\) are
\(123,129,371,371,1266\), respectively. Recompute the strip geometry,
including \(X^2\preceq zI\), on the same 58 closed strips at this \(M\),
using the directed \(10^{-12}\) root grid. Keep the three inherited
supporting slope pairs and at most twelve trace feedback steps per
cell.

#### Two-column Gram and parity bounds

Use the same physical factor labels as at \(1/10318\). Write
\(Y=X/\sqrt z\), \(R=A_0\otimes U_0\),
\(W_R=A_0^\perp\otimes U_0\), \(N=A_0^\perp\otimes U_0^\perp\), and
\(U_0^\perp=W'_0\oplus\mathbb R\lambda\). Let
\(T=a_0\otimes W'_0,\ T'=a_1\otimes W'_0\), with orthonormal
\(a_0,a_1\) spanning \(A_0\). Use
\[
 e=\|P_NY|_R\|_F^2,\qquad j=\|P_{W_R}Y|_T\|_F^2,\qquad
 N_\lambda=A_0^\perp\otimes\mathbb R\lambda,\qquad
 N_W=A_0^\perp\otimes W'_0 .
\]
The rectangle has output only in \(R+N\), with a
\(\sqrt{1-\delta}\) isometry into \(R\). Restrict the contraction
\(Y^2\preceq I\) to \(R_0=a_0\otimes U_0\), a two-dimensional
subspace of \(R\). For \(C_0=P_NY|_{R_0}\) this yields the principal
Gram bound \(0\preceq C_0^*C_0\preceq\delta I_{R_0}\).
Oddness under transposing the weak indices exchanges \(u\in U_0\)
and \(w\in W'_0\) in the entries
\(Y[a_i,w;a_0,u]=-Y[a_i,u;a_0,w]\) for \(a_i\in A_0^\perp\).
Thus the \(N_W\) component of these two columns has squared Frobenius
norm \(j\). Let \(\gamma_0=\|P_{N_\lambda}Y|_{R_0}\|_F^2\).
Orthogonality of \(N_\lambda,N_W\) gives
\[
 j+\gamma_0=\operatorname{tr}(C_0^*C_0)\le\min(e,2\delta).
\]
Symmetry and oddness under both local transposes give the same proof
after interchanging the physical factors.

Put \(g_2=\|P_{N_\lambda}Y|_T\|_F^2\). The same weak-index
identity exchanges \(\lambda\) with the corresponding \(U_0\) and
\(W'_0\) indices. The strong wing annihilates \(\lambda\), so the
squared norm of \(Y(a_0\otimes\lambda)\) is \(\gamma_0+g_2\).
The inherited 24-direction spectral bound for this product vector
gives \(\gamma_0+g_2\ge p(\delta)\), where
\(p(\delta)=\sqrt{(1-\delta)(1-6d+5\delta)}\).
In a closed cell with \(\delta\le u\), \(e_-\le e\le e_+\), take
\(B=\min(e_+,2u)\). Whenever \(j+\gamma_0\le B\), both bounds on
\(j+\gamma_0\) give
\[
 g_2\ge p(\delta)-e+j+\max(0,e-B).
\]
The \(T',W_R,N_\lambda\) outputs from \(T\) are mutually orthogonal.
The \(T'\) block is a \(k_{\rm phys}\) isometry with
\(k\le k_{\rm phys}\le\sqrt{1-\delta}\), where \(k\) is the cell
lower bound. Thus \(L_T/z\ge2k_{\rm phys}^2+j+g_2\) and
\[
 k_{\rm phys}^2+j\le K_B=(2-p_-+B-y_{\rm lo}/z)/2 ,
 \qquad 2z-L_T\ge y_{\rm lo}.
\]
Here \(p_-\) is the inherited cell lower bound on \(p\) and
\(y_{\rm lo}=\max(0,2z-U+(13/5)R_-)\) is recomputed at each
feedback cap \(U\). When \(K_B<k^2\) the cell cannot contain a
feasible state. Otherwise its leakage range tightens to
\(0\le j\le\min(J,K_B-k^2)\) from the inherited \(0\le j\le J\).

Set \(\alpha=13/5,\ r=\sqrt{1-\delta}\). The inherited disjoint
odd contributions, divided by \(z^2\), have sum
\[
 (\alpha r)^2(e-j)+(\alpha r-k_{\rm phys})^2j+k_{\rm phys}^2g_2 .
\]
The new product bound adds at least \(k^2\max(0,e_--B)\) to the
uniform parity floor in these units. For the projected floor put
\(a_*=\alpha\,\operatorname{down}\sqrt{1-u}\) and \(s=7/10\).
Since \(a_*/s-1>0\), the square
\(a_*(k_{\rm phys}-s)^2/s\ge0\) gives
\[
 2a_*k_{\rm phys}-k_{\rm phys}^2
 \le a_*s+(a_*/s-1)(K_B-j).
\]
To bound the projected sum, replace \(\alpha r\) by \(a_*\) in
both squares and use \(g_2\ge0\), so \(k_{\rm phys}^2 g_2\ge k^2g_2\).
Relative to the inherited projected polynomial
\(z^2(C-Lj+Dj^2)\), with \(D=a_*/s-1\), use
\(C+k^2\max(0,e_--B)\), \(L-D(e_+-B)/2\), and the tighter
leakage range. These are two valid floors for the same parity
reserve. For each of the five matched metrics, minimize the
projected floor plus the inherited weak-marginal increments on the
closed leakage interval, using the clipped quadratic vertex on each
piece separated by the complement activation. Compare with the
uniform floor plus the complement charge at \(j=0\). Charge the
constant weak and strong marginals once and take the minimum with
the inherited cap in each physical orientation, then take the
maximum over the two orientations. The result is valid pointwise
at the current feedback cap.

#### Combining the trace loss on the first parent

The global cover uses \(B=\min(e_+,2u)\). Its first split at depth
14 in ascending-strip, high-child-first order is in strip
\([471/4,118]\), the 38th strip, with normalized
\(((\delta-h)/(d-h),v)\) range \([127/128,1]^2\).
For this parent the inherited signed wing trace bound strengthens
the two-column estimate. Set
\[
 \bar w=\operatorname{up}\sqrt{2(d-h)/g},\qquad
 G=\frac{k_0(k_0-\bar w)}{\bar w(k_0+\bar w)},\qquad
 \gamma=\|P_{N_\lambda}Y|_R\|_F^2.
\]
The strip verifies \(1<G<2\). The inherited wing inequality gives
\(2k_{\rm phys}^2\ge2k^2+G\gamma\). Since
\(0\le\gamma_0\le\gamma\) and
\(L_T/z\ge 2k_{\rm phys}^2+j+p(\delta)-\gamma_0\), we obtain
\[
 j+(G-1)\gamma\le H=2-p_--2k^2-y_{\rm lo}/z .
\]
Feasibility requires \(H\ge0\). As \(0<G-1<1\), this gives
\((G-1)(j+\gamma_0)\le H\) and \(j\le H\).
Use \(B=\min(e_+,2u,H/(G-1))\) in the preceding parity and trace
formulas and add \(H\) to the minimum defining the upper endpoint
of the \(j\) interval. This cut uses the inherited physical marginal
charges.

On this parent, the inherited physical and selected-column-only
replays each take 21 response evaluations and leave the parent
unresolved at depth zero relative to it. Their best squared gaps
are in \([-20665642,-20665641)/10^{12}\) and
\([-7299192,-7299191)/10^{12}\), respectively. The combined replay
excludes the whole parent after nine evaluations. At the decisive
common demand and feedback cap, the squared gap is in
\([-20547924,-20547923)/10^{12}\) for the inherited response,
\([-7262768,-7262767)/10^{12}\) for the selected-column-only
response, and \([11369220,11369221)/10^{12}\) for the combined
response. The combined unsquared margin is in
\([29871652,29871653)/10^{12}\).

The selected-column-only global certificate keeps both closed
children at each alternating \(\delta,v\) midpoint split. At depth
cap 19 it reaches depth 15, with 1,112 splits. The 258 wing-trace cuts and 912 strict
moment cuts account for all 1,170 leaves, with zero unresolved cells. The exact excluded areas sum to the full domain
in each strip. The least positive unsquared moment margin belongs
to \([1732648,1732649)/10^{12}\). The first-parent combined result
is a local audit of this cover.

Compactness and continuity give attainment and strictness of the
closed exclusion. Radial mixing with \(I/25\) preserves PPT and
scales the projective widths linearly and the excess purity
quadratically, giving the same minimum at purity equality. The
replay reconstructs the exact R110, R114, and R116 witnesses below.
The exact R116 width is in
\((354253082797682393226303948598,354253082797682393226303948599)/10^{32}\).
The existing binding-port and Bob-plane descent argument supplies
the strict upper inequality \(m_*<w_{116}\).

~~~sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-10317
~~~


### Product-overlap reserve and the strict width \(1/10316\)

In the same real trace-one \(5\otimes5\) PPT model, at purity at least
\(49/625\) and at exact purity \(49/625\), the attained minimum obeys
\[
 \frac1{10316}<m_*<w_{116}<
 \frac{354253082797682393226303948599}{10^{32}}.
\]
The increase over \(1/10317\) is \(1/106430172\). The 48 wide and 352
narrow ports have excluded closed projective half-widths
\(1/10316,1/20632\) about \(1/25\). The corresponding normalized POVM
half-widths are \(1/165056,1/330112\) about \(1/400\).

Recompute the geometry and trace budgets at \(M=25/10316\) using the
frame caps and physical moment inequalities from the preceding cover.
Use all 58 closed strips with endpoints \(0,108,i/4\)
for \(436\le i\le492\) on the \(F_0/M^2\) axis. Each strip retains the
closed domain \([h,d]\times[0,1]\) for \((\delta,v)\), with
\(w=v\sqrt{2(\delta-h)/g}\). The root grid is \(10^{-12}\). Use the same
three fixed supporting slope pairs and at most twelve trace feedback
steps per cell.

#### Simultaneous product bound

Use the preceding definitions of \(Y,R,N,W_R,T,T',N_\lambda,e,j\),
and \(g_2\). Write \(K\) for the physical \(T\)-to-\(T'\) isometry
coefficient, \(k\) for its cell lower bound, and
\(\gamma=\|P_{N_\lambda}Y|_R\|_F^2\). For each strip put
\[
 \bar w=\operatorname{up}\sqrt{2(d-h)/g},\qquad
 G=\frac{k_0(k_0-\bar w)}{\bar w(k_0+\bar w)} .
\]
When \(0<\bar w<k_0\) and \(G>1\), the inherited signed wing bound
gives \(K\ge A(\delta)-w+G\gamma/(4k_0)\), where
\(A(\delta)=(\sqrt{1-\delta}+\sqrt{1-6d+5\delta})/2\).
Indeed, the loss term uses
\[
 w-\sqrt{w^2-\gamma/2}=\frac{\gamma}{2(w+\sqrt{w^2-\gamma/2})}
\]
for \(w>0\), with \(\gamma=0\) when \(w=0\). The rounded derivative
guard gives \(A(\delta)-w\ge k_0\), and the cell bound also gives
\(A(\delta)-w\ge k\). Squaring gives \(2K^2\ge2k^2+G\gamma\).

The \(T',W_R,N_\lambda\) outputs are orthogonal, so
\(2K^2+j+g_2\le L_T/z\le2-y_{\rm lo}/z\). The product-vector estimate
from the preceding section gives \(g_2\ge p_- -\gamma\) because
\(0\le\gamma_0\le\gamma\). Consequently
\[
 j+(G-1)\gamma\le H=2-p_- -2k^2-y_{\rm lo}/z.
\]
A negative \(H\) excludes the cell. Otherwise the bounds are
\[
 0\le\gamma\le\Gamma=\min(e_+,H/(G-1)),\quad
 0\le j\le\min(J,H),\quad
 K^2-k^2\le (H+\Gamma-j)/2,
\]
where \(J\) is the inherited leakage cap. When \(\Gamma<p_-\),
both factors in the simultaneous product bound are nonnegative.
\[
 K^2g_2\ge (k^2+G\gamma/2)(p_- -\gamma)
 \ge P=\min\{k^2p_-,(k^2+G\Gamma/2)(p_- -\Gamma)\}.
\]
The quadratic is concave, with slack \(G\gamma(\Gamma-\gamma)/2\)
above its endpoint chord.

Put \(a_*=\alpha\,\operatorname{down}\sqrt{1-u}\) for the upper cell
endpoint \(u\) and \(\alpha=13/5\). The inherited guard
\(a_*\ge\operatorname{up}\sqrt{1-\ell}\ge K\), for lower endpoint \(\ell\),
permits replacing \(\alpha\sqrt{1-\delta}\) by \(a_*\) in the
disjoint parity squares. When \(a_*>k\), let \(t=a_*/k-1\).
The tangent bound
\[
 2a_*K-K^2\le 2a_*k-k^2+t(K^2-k^2)
\]
has slack \((a_*/k)(K-k)^2\). With the simultaneous product bound and
\(e\ge e_-\), the projected parity floor is
\[
 z^2\left[
 a_*^2e_-+P-
 \left(2a_*k-k^2+t(H+\Gamma)/2\right)j+(t/2)j^2
 \right].
\]
This floor uses the same \(j\) as the weak marginal increment and
the inherited complement term in each physical orientation. Minimize
their sum over the closed leakage interval by clipping the quadratic
vertex on each side of the complement hinge. Retain the inherited
uniform comparison and charge the constant marginals once. Apply
the five physical metrics in each orientation and maximize over
orientations. Use the selected-column cap at the current feedback
iterate as the incoming cap for this refinement. If a refinement
guard fails, retain the selected-column response.

#### Replay of the closed cover

The combined cover has 1,102 splits and 1,160 excluded leaves,
consisting of 260 wing-trace and 900 strict moment cuts. At depth
cap 19 it reaches depth 15 with zero unresolved cells. Alternating
closed midpoint splits give a full prefix partition on every strip
and the rational excluded areas equal the strip domains. The least
positive unsquared moment margin is in
\([2016159,2016160)/10^{12}\), on strip 36. The 36 depth-14 internal
nodes each close after one split. The original selected-column-only
replay at this width reaches depth 16 with 1,182 excluded leaves.

Compactness and continuity give strictness from closed exclusion.
Radial mixing with \(I/25\) preserves PPT and takes the purity floor
to equality while scaling the widths, so the two minima coincide.
The replay also reconstructs the exact R110, R114, and R116 witnesses.
The exact \(w_{116}\) lies in
\((354253082797682393226303948598,354253082797682393226303948599)/10^{32}\).
The same binding-port and Bob-plane descent proof below yields
\(m_*<w_{116}\).

Run from the checkout root with Python 3 and the checked-in replay
fixtures. The replay emits the exact rational strip data, closed
terminal paths, and frontier. The second command verifies the SHA-256
of the complete stdout, including the inherited upper-witness output.

~~~sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-10316 > ppt-10316.out &&
python3 -IB -c 'from hashlib import sha256; from pathlib import Path; assert sha256(Path("ppt-10316.out").read_bytes()).hexdigest() == "4fcb4427bf6c6f394af6f00ee2195a974e3d25bf49d8a7fc225d5d90c549e312"'
~~~


### Strict width \(1/10315\)

For the registered 48-wide/352-narrow mask, let \(m_*\) be the
minimum of the maximum of the wide absolute deviations and twice the
narrow absolute deviations. In the real trace-one \(5\otimes5\) PPT
model at purity at least \(49/625\), and also at exact purity
\(49/625\), the bound is
\[
 \frac1{10315}<m_*<w_{116}<
 \frac{354253082797682393226303948599}{10^{32}}.
\]
The closed projective half-widths about \(1/25\) are
\(1/10315\) and \(1/20630\). The corresponding closed normalized
POVM half-widths about \(1/400\) are \(1/165040\) and \(1/330080\).
The increase in the strict lower bound is \(1/106409540\).

Set \(M=25/10315\) and use the selected-column Gram and product-overlap
responses above. Recompute the geometry and trace budgets on the 58
closed strips with endpoints \(0,108,i/4\) for \(436\le i\le492\)
in \(F_0/M^2\). On a strip \([a,b]\) use \(F=bM^2\),
\(E=\min(129,371-2a)M^2\), and
\[
 z=\left(1+M\left(\frac94+
 \operatorname{up}\sqrt{\min(1266,2597-11a)\,
                      \frac{3576398809}{127200000000}}\right)\right)^2 .
\]
The outward square-root grid is \(10^{-12}\). On the strip domain
\([h,d]\times[0,1]\), use \(w=v\sqrt{2(\delta-h)/g}\).
The three supports are \((1,1)\), \((r,r)\), and
\((r+1/500,r-3/500)\) with \(r=L_{\min}/T\).
Apply the inherited Schur and marginal bounds and all five matched
metrics in each physical orientation, taking the maximum over
orientations. Use at most twelve directed feedback steps.

In ascending strip order, visit the high child first and alternate
midpoint splits in \(\delta\) and \(v\), retaining the shared face in
both children. At depth cap 19 the cover reaches depth 15 with 1,108
splits and 1,166 excluded leaves (260 wing-trace and 906 strict moment
cuts). Every strip is a closed prefix partition with exact excluded
area equal to its domain area. There are zero unresolved leaves.
The least positive unsquared moment margin lies in
\([322611,322612)/10^{12}\) on strip 47. The first of the 38 depth-14
split parents is in strip 39, \([118,473/4]\), at path
`11111111111111` with normalized rectangle
\([127/128,1]\times[127/128,1]\).
In the coordinate \((\delta-h)/(d-h)\), its two closed children
meet at \(255/256\) and have unsquared margins in
\([572600030,572600031)/10^{12}\) and
\([1423319358,1423319359)/10^{12}\), respectively, in high-first order.

The R136 rank-three shared-output Gram bound was audited on that
unsplit parent. Its one-time insertion at feedback iteration seven
improves the best squared gap to \([-30493181,-30493180)/10^{12}\)
and leaves the parent unresolved. The replay certifies the parent
via its two closed children using the selected-column and
product-overlap responses.

The real trace-one PPT purity-floor set is compact and nonempty.
A diagonal state with entries \(29/125\) and 24 copies of \(4/125\)
has purity \(49/625\). Attainment of the continuous width functional
turns closed exclusion into a strict lower bound. Radial mixing with
\(I/25\) preserves PPT and scales width by the mixing parameter and
excess purity by its square, so the floor and exact-purity minima
coincide. The existing R116 witness below gives the same upper
endpoint, including its strict Bob-plane descent.

The second command checks the SHA-256 of the complete replay stdout,
including the exact rational cover and the inherited upper witness.

~~~sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-10315 > ppt-10315.out &&
python3 -IB -c 'from hashlib import sha256; from pathlib import Path; assert sha256(Path("ppt-10315.out").read_bytes()).hexdigest() == "c16ef5fb20e4cb0ca5dda675a7631592249d1f89a21e4cbd4ca5fd0694729ae0"'
~~~


### Strict width \(1/10314\)

The same selected-column Gram and product-overlap bounds exclude the
closed width \(1/10314\) for the registered real trace-one \(5\otimes5\)
PPT model at purity at least \(49/625\). The radial mixing and compactness
argument above applies at exact purity as well. The upper witness
\(w_{116}\) still gives the same upper endpoint, so
\(1/10314 < m_* < w_{116}\).

The closed projective half-widths are \(1/10314\) and \(1/20628\).
The normalized POVM half-widths are \(1/165024\) and \(1/330048\).
The increase over the previous strict lower bound is \(1/106388910\).

The replay recomputes all 58 strips with \(M=25/10314\). It verifies
1,176 closed leaves, including 260 wing-trace exclusions and 916 moment
exclusions. The deepest leaf has depth 15. The least positive margin
among the checked geometric comparisons lies in
\([983904,983905)/10^{12}\). The replay checks the exact cover digest
against the independently reproduced rational certificate.

~~~sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-10314
~~~

### Strict width \(1/10313\)

For the registered real trace-one \(5\otimes5\) PPT model with the
same 48 wide and 352 narrow projectors, the selected-column Gram
and product-overlap bounds give
\[
 \frac{1}{10313}<m_*<w_{139}<w_{116},
\]
where \(w_{139}\) is the exact-purity witness verified below.
The closed exclusion applies at purity at least \(49/625\).
The compactness and radial mixing argument above gives the same
attained minimum at exact purity \(49/625\).

The improvement over \(1/10314\) is \(1/106368282\). The closed
projective half-widths about \(1/25\) are \(1/10313,1/20626\).
The corresponding normalized POVM half-widths about \(1/400\) are
\(1/165008,1/330016\).

At \(M=25/10313\) the replay recomputes all 58 closed strips. It
checks the registered mask digest and reconstructs each closed
midpoint partition of \([h,d]\times[0,1]\). All 1,188 leaves close
after 1,130 splits, with 260 wing-trace and 928 moment exclusions
(894 separate, 28 joint, and 6 split). No cell remains unresolved.
The maximum depth is 16, within the replay limit of 19, and the
least positive geometric margin lies in \([350367,350368)/10^{12}\).
The replay pins the exact rational geometry and terminal paths
against the reproduced certificate.

~~~sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-10313
~~~

### Strict width \(1/10312\)

For the same 48 wide and 352 narrow projectors, the selected-column
Gram and product-overlap bounds give \(1/10312<m_*<w_{139}<w_{116}\)
at the purity floor and at exact purity \(49/625\). The improvement
over \(1/10313\) is \(1/106347656\). The closed projective half-widths
about \(1/25\) are \(1/10312,1/20624\), and the normalized POVM
half-widths about \(1/400\) are \(1/164992,1/329984\).

At \(M=25/10312\) the replay reconstructs the closed midpoint
partitions of \([h,d]\times[0,1]\) in all 58 strips. The 1,144 splits
give 1,202 excluded leaves, with 262 wing-trace and 940 moment
exclusions (907 separate, 26 joint, and 7 split). There are no
unresolved cells. The maximum depth is 17 within the limit of 19,
and the least positive geometric margin is in
\([150446,150447)/10^{12}\). The certificate digest pins the exact
rational geometry, split frontier, and terminal paths.

~~~sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-10312
~~~

### Strict width \(1/10311\)

For the registered 48 wide and 352 narrow projectors, the selected-column
Gram and product-overlap bounds give \(1/10311<m_*<w_{139}<w_{116}\)
at the purity floor and at exact purity \(49/625\). The improvement
over \(1/10312\) is \(1/106327032\). The closed projective half-widths
about \(1/25\) are \(1/10311,1/20622\), and the normalized POVM
half-widths about \(1/400\) are \(1/164976,1/329952\).

At \(M=25/10311\) the exact replay reconstructs each closed midpoint
partition of \([h,d]\times[0,1]\) across all 58 strips. The 1,163 splits
give 1,221 excluded leaves, with 264 wing-trace and 957 moment
exclusions (923 separate, 29 joint, and 5 split). Zero cells remain
unresolved. The maximum depth is 17 within the limit of 19, and the
least positive geometric margin is in \([612980,612981)/10^{12}\).
The certificate digest pins the exact rational geometry, split frontier,
and terminal paths.

~~~sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-10311
~~~

### Strict width \(1/10310\)

For the registered real \(5\times5\) PPT model with 48 wide and 352 narrow
projectors, the selected-column Gram and product-overlap bounds give
\(1/10310<m_*<w_{139}<w_{116}\) at the purity floor and at exact purity
\(49/625\). The increase over \(1/10311\) is \(1/106306410\). The closed
projective half-widths about \(1/25\) are \(1/10310,1/20620\), and the
normalized POVM half-widths about \(1/400\) are \(1/164960,1/329920\).

At \(M=25/10310\), the exact replay covers the closed midpoint partition
of \([h,d]\times[0,1]\) on each of the 58 strips. The 1,180 splits give
1,238 excluded leaves, with 264 wing-trace and 974 moment exclusions
(946 separate, 22 joint, and 6 split). The maximum depth is 17 within
the limit of 19, all leaves are excluded, and the least positive
geometric margin lies in \([90138,90139)/10^{12}\). The certificate
digest pins the rational geometry, split frontier, and terminal paths.

~~~sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-10310
~~~

### Strict width \(1/10309\)

For the registered real \(5\times5\) PPT model with 48 wide and 352 narrow
projectors, the selected-column Gram and product-overlap bounds give
\(1/10309<m_*<w_{139}<w_{116}\) at the purity floor and at exact purity
\(49/625\). The increase over \(1/10310\) is \(1/106285790\). The closed
projective half-widths about \(1/25\) are \(1/10309,1/20618\), and the
normalized POVM half-widths about \(1/400\) are \(1/164944,1/329888\).

At \(M=25/10309\), the exact replay covers the closed midpoint partition
of \([h,d]\times[0,1]\) on each of the 58 strips. The 1,194 splits give
1,252 excluded leaves, with 264 wing-trace and 988 moment exclusions
(957 separate, 27 joint, and 4 split). The maximum depth is 17 within
the limit of 19, all leaves are excluded, and the least positive
geometric margin lies in \([397664,397665)/10^{12}\). The certificate
digest pins the rational geometry, split frontier, and terminal paths.

~~~sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-10309
~~~

### Strict width \(1/10308\)

For the registered real \(5\times5\) PPT model with 48 wide and 352 narrow
projectors, the selected-column Gram and product-overlap bounds give
\(1/10308<m_*<w_{139}<w_{116}\) at the purity floor and at exact purity
\(49/625\). The increase over \(1/10309\) is \(1/106265172\). The closed
projective half-widths about \(1/25\) are \(1/10308,1/20616\), and the
normalized POVM half-widths about \(1/400\) are \(1/164928,1/329856\).

At \(M=25/10308\), the replay covers the closed midpoint partition
of \([h,d]\times[0,1]\) on each of the 58 strips. The 1,207 splits give
1,265 excluded leaves, with 264 wing-trace and 1,001 moment exclusions
(968 separate, 27 joint, and 6 split). The maximum depth is 17 within the
limit of 19. The least positive geometric margin is in
\([711508,711509)/10^{12}\). The certificate digest pins the rational
geometry, split frontier, and terminal paths.

~~~sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-10308
~~~

### Strict width \(1/10307\)

For the registered real \(5\times5\) PPT model with 48 wide and 352 narrow
projectors, the selected-column Gram and product-overlap bounds give
\(1/10307<m_*<w_{139}<w_{116}\) at the purity floor and at exact purity
\(49/625\). The increase over \(1/10308\) is \(1/106244556\). The closed
projective half-widths about \(1/25\) are \(1/10307,1/20614\), and the
normalized POVM half-widths about \(1/400\) are \(1/164912,1/329824\).

At \(M=25/10307\), the replay covers the closed midpoint partition
of \([h,d]\times[0,1]\) on each of the 58 strips. The 1,227 splits give
1,285 excluded leaves, with 264 wing-trace and 1,021 moment exclusions
(990 separate, 26 joint, and 5 split). The maximum depth is 17 within the
limit of 19. The least positive moment margin lies in
\([313977,313978)/10^{12}\). The certificate digest pins the rational
geometry, split frontier, and terminal paths.

~~~sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-10307
~~~

### Strict width \(1/10300\)

For the registered real \(5\times5\) PPT model with 48 wide and 352 narrow
projectors, the selected-column Gram and product-overlap bounds give
\(1/10300<m_*<w_{139}<w_{116}\) at the purity floor and at exact purity
\(49/625\). The increase over \(1/10307\) is \(7/106162100\). The closed
projective half-widths about \(1/25\) are \(1/10300,1/20600\), and the
normalized POVM half-widths about \(1/400\) are \(1/164800,1/329600\).

At \(M=25/10300=1/412\), the replay covers the closed midpoint partition
of \([h,d]\times[0,1]\) on each of the 58 registered \(F_0/M^2\) strips
spanning \([0,123]\). The 1,388 splits give 1,446 excluded leaves
and zero unresolved leaves, with 271 wing-trace and 1,175 moment
exclusions (1,121 separate, 40 joint, and 14 split).
The maximum depth is 19 within the limit of 19. The least positive
moment margin lies in \([73504,73505)/10^{12}\). The 200
recorded frontier splits have depths 14 through 18. The closed cover
includes every shared boundary. Compactness gives the strict lower
endpoint, and radial mixing gives the same minimum at exact purity.

~~~sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-10300
~~~

The complete standard output has SHA-256
`541c5974af4f76036ef12645486b1ce83699107e7a50b40221a30e12ff171559`. The certificate JSON line, including its newline, has SHA-256
`cd87088e33b15cb500a164b24c2736a11090fc1514c790f8ea37217a39055cbd`. It pins the rational geometry, split frontier, and terminal paths.
The compact frontier JSON alone, without a newline, has SHA-256
`20cb5d1bf87fe2d952dd31f08806b4215c50674a840a2b577615146dd4e7aeb3`.

### Strict width \(1/10290\)

For the same real \(5\times5\) PPT model, the complete R154 cover gives
\(1/10290<m_*<w_{139}<w_{116}\) at the purity floor and at exact purity
\(49/625\). The increase over \(1/10300\) is \(1/10598700\). The closed
projective half-widths about \(1/25\) are \(1/10290,1/20580\) and the
normalized POVM half-widths about \(1/400\) are \(1/164640,1/329280\).
The raw scale is \(M=5/2058\).

Recompute the inherited physical response at this width. For cells that
remain, combine the cell-local signed-wing gain \(2K^2\ge 2k^2+G\gamma\)
with the selected two-column bound \(j+\gamma_0\le 2\delta\). Here
\(\gamma_0\) is the contribution to the kernel leakage from the two
rectangle columns with weak Alice factor. The kernel product estimate
gives \(g_2\ge p-\gamma_0\), hence both \(g_2\ge p-\gamma\) and
\(g_2\ge p-2u+j\) on cells with \(\delta\le u\). In the physical
response these give the two planes \(j+(G-1)\gamma\le H\) and
\(2j+G\gamma\le H+2u\). The replay minimizes the common parity and
weak marginal reserve over the resulting closed polygon. On each region
where one affine function attains the complement maximum, it verifies
the rational minimizer by the convex quadratic first-order inequality
at every vertex. Both physical orientations use the same closed-cell
guards and the inherited trace feedback.

The inherited pass excludes 1,784 cells and leaves 79 open at depth 19.
Physical refinement closes all remaining cells outside
\([239/2,479/4]\) in \(F_0/M^2\). Replace this entire parent strip by
\([239/2,957/8]\) and \([957/8,479/4]\). Recompute the geometry
independently on each child and cover its full closed
\([h,d]\times[0,1]\) region in \((\delta,v)\). The children close with
126 and 103 leaves at maximum depth 21. The final 59 strips span
\([0,123]\) and have 2,015 excluded leaves, maximum depth 23, and zero
unresolved cells. The least positive moment margin is in
\([11107,11108)/10^{12}\). Every midpoint subdivision includes its
shared face in both children. Compactness gives strictness for the
closed reading box. Radial mixing toward \(I/25\) gives the same minimum
at exact purity.

~~~sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-10290
~~~

The complete standard output has SHA-256
`44bf81648efa5488ee41b7f173fd31ba1219acbcbc4d78fda1daa5f19908b385`.
It concatenates the pinned inherited and refined parent streams, the
two child streams, and the final composition, in that order. The final
composition has SHA-256
`68bb204b6d5a1f33bdd3160d297d41d9505c321e09c35353e96761c1c4a474b7`.

### Strict width \(1/10289\)

Let \(m_*\) minimize the largest weighted deviation from the projective
center \(1/25\) over real symmetric trace-one states on
\(\mathbb R^5\otimes\mathbb R^5\) with \(\rho\succeq0\),
\(\rho^\Gamma\succeq0\), and \(\operatorname{tr}(\rho^2)\ge49/625\).
Here \(\Gamma\) is Bob partial transpose. Keep the same 400 projectors
and traded mask, with weight 1 on the 48 wide ports and 2 on the 352
narrow ports. The closed projective half-widths excluded below are
\(1/10289,1/20578\). Dividing the projectors by 16 gives normalized POVM
center \(1/400\) and half-widths \(1/164624,1/329248\).

Write \(25\rho=I+V+X\) with Bob-even \(V\) and Bob-odd \(X\).
The readings see only \(V\). With \(F_0=\|V\|_F^2\) and \(M=25m\),
the inherited frame cap is \(0\le F_0/M^2\le123\). At a fixed width,
recompute the projected \([h,d]\times[0,1]\) geometry on each closed
\(F_0/M^2\) strip. Start with the inherited physical response through
depth 17. On its unresolved cells use the signed-wing and coupled
parity and weak-marginal reserve from the \(1/10290\) replay, with
further closed alternating midpoint splits where needed. Each terminal
cell has a strict trace or moment exclusion. Replay each strip to
verify the closed partition, including both sides of shared faces.

The following regions use the coordinate at their respective replay
widths. All retained strips have zero unresolved cells.

| Projective width | Closed range for \(F_0/M^2\) | Strips | Excluded cells |
| --- | --- | ---: | ---: |
| \(1/10280\) | \([0,237/2]\) | 41 | 1360 |
| \(1/10289\) | \([473/4,957/8]\) | 8 | 784 |
| \(1/10289\) | \([957/8,479/4]\) | 2 | 159 |
| \(1/10289\) | \([479/4,241/2]\) | 3 | 167 |
| \(1/10289\) | \([241/2,123]\) | 10 | 194 |

The \(1/10289\) box lies inside the \(1/10280\) box. Writing
\(m=1/10289\) and \(m_0=1/10280\), the same state has
\(F_0/(25m_0)^2=(m/m_0)^2F_0/(25m)^2\). The first row therefore covers
through \((237/2)(10289/10280)^2=25089654477/211356800>473/4\)
in the target coordinate. The five regions cover \([0,123]\).
The 64 strips and 2,664 excluded terminal cells count each replay
separately in the overlap.

The feasible purity-floor set is compact and contains the earlier
exact-purity PPT witness. The weighted maximum of the finitely many
absolute readings is continuous, so exclusion of the closed box
proves \(m_*>1/10289\). Radial mixing toward \(I/25\) preserves PPT,
takes any state at the floor to exact purity, and weakly decreases
every deviation. The minima at the floor and at exact purity
\(49/625\) coincide. The increase over \(1/10290\) is
\(1/105873810\).

~~~sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-10289
~~~

The complete standard output has SHA-256
`0d229b6850e205abd6b36eeab08353a4e8606b24a028b7e8c696c79c9775087d`.
It reproduces the R157 whole-cover JSON. The region labels retain
the names of the original audits for comparison. The replay
recomputes all five regions from the registered code and strip endpoints.

### The original exact PPT ray

Expand the symmetric integer matrix \(B_{\rm ray}\) from the archived upper
triangle, with zero trace and squared Frobenius norm
\(24000092039919209651037354\). For
\(C(\lambda)=I+\lambda B_{\rm ray}/10^{12}\), the replay verifies
\(C(1)-I/10^9\succeq0\) and \(C(1)^\Gamma-I/10^9\succeq0\) by exact Schur
complements. Thus the whole segment \(0\le\lambda\le1\) gives real PPT states
\(C(\lambda)/25\). All 400 product-projector evaluations agree under Bob
transpose. The maxima of the weighted absolute integers
\(4\langle B_{\rm ray},Q_\alpha\rangle\), with weight two on narrow ports and
one on wide ports, are \(354259996034\) and \(354259996059\), respectively.
Thus the true probability width is \(354259996059\lambda/10^{14}\). The raw
purity is \(25+\lambda^2\|B_{\rm ray}\|_F^2/10^{24}\). It reaches 49 at
\(\lambda=\sqrt{24\cdot 10^{24}/\|B_{\rm ray}\|_F^2}<1\). The resulting width
is between \(0.003542593167680\) and \(0.003542593167681\).
[Integer upper triangle](replay/flat-product-four-port-traded-ray.json)

### A refined PPT ray and a rational state at the target purity

Expand the refined integer upper triangle symmetrically in cell order
\(5i+j\) and divide it by \(10^{12}\) to obtain \(H\).
The replay verifies that \(H\) is traceless and that both \(I+H\)
and \(I+H^\Gamma\) remain positive semidefinite after subtracting
\(I/10^9\). The segment \(\rho(\lambda)=(I+\lambda H)/25\) is therefore
PPT for \(0\le\lambda\le1\).
[Integer upper triangle](replay/flat-product-four-port-refined-traded-ray.json)

For a traceless centered matrix \(A\) with \(\rho=(I+A)/25\), the
probability deviation is \(\langle A,Q_\alpha\rangle/25\) and the
purity is \((25+\|A\|_F^2)/625\). At \(\lambda=1\) the replay evaluates
all 400 ports and gives
\[
 \|H\|_F^2=\frac{12000000065073750130793061}{500000000000000000000000}>24,
 \qquad m_{\rm ray}=\frac{44281637401}{12500000000000}.
\]
Here the wide maximum is \(m_{\rm ray}\) and the narrow maximum is
\(177126549583/100000000000000<m_{\rm ray}/2\). At
\(\lambda=\sqrt{24/\|H\|_F^2}<1\) the purity reaches \(49/625\).
The squared width \(24m_{\rm ray}^2/\|H\|_F^2\) gives an upper bound
on \(m_*\), with width between \(0.00354253098247\) and
\(0.00354253098248\).

The same triangle also gives a rational state. Use the symmetric
matrix \(P\) with the following nonzero entries above its diagonal
and zeros elsewhere on and above the diagonal:
\[
\begin{array}{rrrr}
(1,24,-1)&(2,23,1)&(3,22,-1)&(4,21,1)\\
(6,19,-1)&(7,18,-1)&(8,17,1)&(9,16,1)\\
(11,19,1)&(12,18,1)&(13,17,-1)&(14,16,-1).
\end{array}
\]
With \(b=(\|H\|_F^2-24)/\|H-P\|_F^2\), set
\(A=(1-b)H+bP\). The replay checks \(\operatorname{tr}(A)=0\) and
\(\|A\|_F^2=24\) directly and certifies \(I+A-I/10^{10}\succeq0\)
and \(I+A^\Gamma-I/10^{10}\succeq0\). At \(\rho=(I+A)/25\) the wide
and narrow maxima over the same fixed mask are
\[
 m_{\rm rat}=\frac{2248653796736561625494672}{634759105150243753269826525},
 \qquad
 \frac{1124326898234981401007422}{634759105150243753269826525}
 <\frac{m_{\rm rat}}2 .
\]
This gives an explicit rational PPT state at purity \(49/625\) and
width \(m_{\rm rat}\). The refined ray crosses the target purity at a
width smaller than \(m_{\rm rat}\).

### A rational state below both refined witness widths

Split the rational centered matrix \(A\) above into the even and odd
parts \(V=(A+A^\Gamma)/2\) and \(X=(A-A^\Gamma)/2\). Partial transpose
is an orthogonal involution for the Frobenius inner product, so
\(V\perp X\). Write \(v=\|V\|_F^2\), \(x=\|X\|_F^2\), and \(v+x=24\).
With \(t=7/10^{12}\) and \(q=vxt^2\), define
\[
 S=\frac{(1-q-2xt)V+(1-q+2vt)X}{1+q}.
\]
Both parts are traceless. The direction \(vX-xV\) is orthogonal to \(A\)
and has squared norm \(24vx\). Thus
\[
 \|S\|_F^2=24\frac{(1-q)^2+4q}{(1+q)^2}=24.
\]
Every real product projector \(Q_\alpha\) is fixed by partial transpose.
The \(X\) component contributes zero to its probability deviation, so
the deviations are all scaled by \(f=(1-q-2xt)/(1+q)\),
where the exact replay checks \(0<f<1\).

The replay constructs \(S\) from the existing refined triangle and checks
both \(I+S-I/10^{11}\succeq0\) and \(I+S^\Gamma-I/10^{11}\succeq0\)
by exact Schur complements. The state \((I+S)/25\) therefore has
purity \(49/625\) and width \(w_S=fm_{\rm rat}\). Checking all 400
deviations with the fixed traded mask gives \(w_S<3542530982/10^{12}\).
Squaring the positive cap puts it strictly below the refined ray's
width at the purity crossing.

### A tighter rational PPT witness and its local width bound

The [exact replay input](replay/flat-product-four-port-traded-neighborhood.json)
contains the rounded target and the dual data. Reflect the target's integer
upper triangle in cell order \(5i+j\) and divide by \(10^{16}\). Let \(B_0\)
be its traceless part. Using the same \(S\) as above, set
\[
 T=\tfrac12\bigl(B_0-\tfrac{\langle B_0,S\rangle}{24}S\bigr),\qquad
 u=\|T\|_F^2,\qquad W=\frac{(24-u)S+48T}{24+u}.
\]
The Frobenius pairing \(\langle T,S\rangle\) and the trace of \(T\) vanish.
Thus \(W\) is traceless and
\(24(24-u)^2+48^2u=24(24+u)^2\) gives \(\|W\|_F^2=24\).
The replay checks both \(I+W-I/10^{14}\) and \(I+W^\Gamma-I/10^{14}\) by exact
Schur complements. It evaluates all 400 probabilities for \((I+W)/25\)
and obtains
\[
 \frac{3542530827994}{10^{15}}<w_W<\frac{3542530827995}{10^{15}},
 \qquad \frac{1538}{10^{13}}<w_S-w_W<\frac{1539}{10^{13}}.
\]
The unique binding port is wide, with zero-based Alice pair \((0,4)\),
Bob pair \((0,1)\) and signs \((-1,+1)\).

For every real symmetric traceless \(A=25\rho-I\), put
\(w(A)=\max_\alpha k_\alpha|\langle A,Q_\alpha\rangle|/25\), with
\(k_\alpha=1\) on wide ports and \(2\) on narrow ports. Normalize the two
arrays of nonnegative signed weights by their combined sum. Each array
uses Alice pair, Bob pair, Alice sign and Bob sign in lexicographic order,
with signs ordered \((-1,+1)\). The weights give
\(D_0=\sum_\alpha(\alpha_\alpha^+-\alpha_\alpha^-)k_\alpha Q_\alpha\)
and \(25w(A)\ge\langle D_0,A\rangle\).
The two matrix factors, each divided by \(10^{16}\), give the positive
semidefinite row Gram matrices \(P_+\) and \(P_\Gamma\).
If \(I+A,I+A^\Gamma\succeq0\), their nonnegative pairings with these Gram
matrices give
\[
 25w(A)\ge\langle H_0,A\rangle-\operatorname{tr}P_+-\operatorname{tr}P_\Gamma,
 \qquad H_0=D_0-P_+-(P_\Gamma)^\Gamma .
\]
Decompose \(H_0=\lambda W+\nu I+R\), where
\(\lambda=\langle H_0,W\rangle/24\) and \(\nu=\operatorname{tr}(H_0)/25\).
Put \(a=\langle H_0,W\rangle-\operatorname{tr}P_+-\operatorname{tr}P_\Gamma\).
The exact checks give \(0.03704<\lambda<0.03705\) and
\(\|R\|_F<3/200000000\). At purity at least \(49/625\),
\[
 2\langle W,A-W\rangle=\|A\|_F^2-24-\|A-W\|_F^2\ge-\|A-W\|_F^2.
\]
For \(r=\|A-W\|_F\) this yields
\(25w(A)\ge a-\lambda r^2/2-\|R\|_F r\). Substituting the radius
\(10^{-6}\) and the residual cap proves \(w(A)>3542530827960278/10^{18}\)
throughout that closed Frobenius ball in the centered coordinates. The ball
contains \(S\). The lower bound is local.

### Rational PPT upper fixture

The [integer upper triangle](replay/flat-product-four-port-rational-ppt.json)
in zero-based cell order \(5i+j\) specifies the real symmetric matrix \(A_R\).
Reflect the entries across the diagonal and divide by the common positive
denominator. The replay checks \(\operatorname{tr} A_R=0\) and
\(\|A_R\|_F^2=24\), so \(\rho_R=(I+A_R)/25\) has trace one and purity
\(49/625\). Both \(I+A_R\) and \(I+A_R^\Gamma\) strictly dominate
\(I/10^{18}\). The replay checks shifted integer pencils on a grid of
scale \(10^{24}\) by exact Schur complements, allowing for an entrywise
rounding residual of Frobenius norm less than \(25\) in grid units.

On the same 48 wide and 352 narrow ports, the 400 projector probabilities
give the width \(w_R=w(A_R)\), with
\[
 \frac{3542530827976824139108}{10^{24}}<w_R<
 \frac{3542530827976824139109}{10^{24}}.
\]
The normalized effects \(Q_\alpha/16\) sum to probability one. The unique
binding port is narrow, with Alice pair \((1,4)\), Bob pair \((0,4)\),
and signs \((-1,-1)\). Its projector probability is \(1/25-w_R/2\).
The replay also checks \(\|A_R-W\|_F<10^{-6}\), so the local lower bound
above applies to the same ball in which this witness improves the upper
bound.

### R107 tangent PPT upper fixture

The R107 fixture stores the centered matrix \(A_T\) in the same zero-based
cell order \(5i+j\), with Alice first and Bob second. The density is
\(\rho_T=(I+A_T)/25\). The stored entries already include the rational
Cayley rotation on Alice's \((3,4)\) plane, with parameter
\(9/(5\cdot10^{21})\). The replay evaluates the original traded mask in
the fixed product basis. [Exact R107 upper triangle](replay/flat-product-four-port-tangent-ppt.json)

The same shifted Schur checks prove that \(I+A_T\) and \(I+A_T^\Gamma\)
strictly dominate \(I/10^{18}\), where \(\Gamma\) transposes Bob's indices.
The replay checks trace one, purity \(49/625\), all 400 rational
probabilities, and unit total probability after POVM normalization.
The unique binding port remains narrow with Alice pair \((1,4)\), Bob
pair \((0,4)\), and signs \((-1,-1)\).

The width \(w_T=w(A_T)\) satisfies
\[
 \frac{354253082797682395182416}{10^{26}}<w_T<
 \frac{354253082797682395182417}{10^{26}}<w_R,\qquad
 \frac{18728422}{10^{26}}<w_R-w_T<\frac{18728423}{10^{26}}.
\]
Thus \(m_*\le w_T\). The wide normalized POVM cap is
\(354253082797682395182417/(16\cdot10^{26})\), and the narrow cap is half
that value.

### R110 rational PPT upper witness

Derive the witness from the R107 fixture \(A_T\). Set
\(E=(A_T+A_T^\Gamma)/2\), \(O=(A_T-A_T^\Gamma)/2\),
\(e=\|E\|_F^2\), and \(o=\|O\|_F^2\). For \(t=119036/10^{24}\)
and \(q=eo\,t^2\), form
\[
 Y=\frac{1-q-2ot}{1+q}E+\frac{1-q+2et}{1+q}O .
\]
Let \(U\) be the identity off Alice's \((0,1)\) plane, with block
\(\bigl(\begin{smallmatrix}1-r^2&2r\\-2r&1-r^2\end{smallmatrix}\bigr)/(1+r^2)\)
there for \(r=2/10^{22}\), tensored with Bob's identity. Use
\(A_c=UYU^\mathsf{T}\) and \(\rho_c=(I+A_c)/25\). The exact replay checks
trace one and purity \(49/625\). It also certifies both raw pencils
\(I+A_c\) and \(I+A_c^\Gamma\) strictly above \(I/10^{24}\) by shifted
Schur checks on the \(10^{30}\) grid with the same rounding allowance.

The replay evaluates the same 48 wide and 352 narrow ports in the fixed
basis and checks the POVM normalization. The unique binding port is
narrow, with Alice pair \((3,4)\), Bob pair \((0,1)\), and signs
\((-1,+1)\). Its projector probability is \(1/25+w_c/2\). In projective
half-width units,
\[
 \frac{354253082797682393226864981550}{10^{32}}< w_c <
 \frac{354253082797682393226864981551}{10^{32}},\qquad
 \frac{1955551910720}{10^{32}}<w_T-w_c<\frac{1955551910721}{10^{32}} .
\]
Divide the projective cap by \(16\) for the wide POVM cap and by \(32\)
for the narrow POVM cap. The global optimum remains open.

### R114 active-port PPT upper witness

Use the same rational rotation block as in R110, in the ordered
coordinate plane of the indicated factor. Apply these conjugations to
\(A_c\) in order.

| Factor | Plane | Parameter |
| --- | --- | --- |
| Bob | \((0,2)\) | \(612/10^{24}\) |
| Bob | \((2,4)\) | \(600/10^{24}\) |
| Alice | \((0,1)\) | \(200/10^{24}\) |
| Alice | \((1,4)\) | \(200/10^{24}\) |

The first step gives the R112 witness. Local real orthogonal
conjugation preserves trace, purity and both PPT spectra. The replay
also checks the final centered matrix by the shifted Schur test on the
\(10^{30}\) grid. The state has trace one and purity \(49/625\), with
both raw pencils strictly above \(I/10^{24}\). Its 400 projector
probabilities agree with those of its Bob partial transpose and sum
to 16. Its unique binding port is again the positive narrow port
\((34,01,-1,+1)\), with probability \(1/25+w_{114}/2\). The open
intervals below are in projective half-width units.

| Quantity | Interval |
| --- | --- |
| \(w_{114}\) | \((354253082797682393226304205266,354253082797682393226304205267)/10^{32}\) |
| \(w_c-w_{114}\) | \((560776284,560776285)/10^{32}\) |
| \(w_{112}-w_{114}\) | \((263163215,263163216)/10^{32}\) |
| Gap to the next largest weighted deviation | \((46769227,46769228)/10^{32}\) |

Write each signed score as \(g=\sigma\omega(p-1/25)\), with
\(\sigma=\pm1\) and mask weight \(\omega=1\) for wide ports and \(2\)
for narrow ports. The width is the maximum of these scores. For each
fixed Alice setting and Bob pair the mask gives both Bob signs the
same weight. For a rotation through angle \(\theta\) in that Bob
plane, let \(\widehat g\) be the score of the opposite Bob sign with
the same \(\sigma\). The two Bob vectors are an orthonormal plane
basis, so \(g+\widehat g\) is constant. The rotated quadratic form
gives \(g''(0)=2(\widehat g(0)-g(0))\).

If a positive width has a single binding score, its companion has
strict slack and \(g''(0)<0\). Choose a small rotation in the descent
direction if \(g'(0)\ne 0\). If \(g'(0)=0\), either direction
decreases the binding score. The finitely many other scores remain
below the starting width by continuity. The rotation preserves
feasibility, so \(m_*<w_{114}\), and every positive-width local
minimizer has at least two binding scores.

If all bindings use one Bob plane and every same-\(\sigma\) companion
has strict slack, the binding scores must have first derivatives of
both signs at a local minimum. Otherwise a single rotation direction
decreases all scores with nonzero derivative and negative curvature
decreases the stationary scores. In particular, if all bindings
use one Alice setting and one Bob pair, both Bob signs must bind
with the same \(\sigma\). Opposite values of \(\sigma\) would give
equal first derivatives from the constant-sum identity and leave
both companions strictly slack.

~~~sh
python3 -IB experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-active-port
~~~

#### R116 exact-purity PPT upper witness

Write the reconstructed R114 state as \(25\rho_{114}=I+V+X\), with Bob-even
\(V\) and Bob-odd \(X\). Put \(t=10^{-24}\), \(a=1-7t/10\), \(b=1+t/20\),
and \(E=a^2\|V\|_F^2+b^2\|X\|_F^2\). The R116 witness is
\[
\rho_{116}=\frac{I+\sqrt{24/E}\,(aV+bX)}{25}.
\]
The trace is one. The reconstruction gives \(\|V\|_F<1\) and
\(\|X\|_F<5\). Scaling \(V,X\) moves either raw pencil by operator
norm less than \(19t/20\), so \(I+aV\pm bX\succ(t/20)I\). The replay
checks \(E>24+9t/10\). Mixing radially by \(\sqrt{24/E}\) preserves
the strict pencil floor \(t/20\) and gives purity \(49/625\).

All 400 centered readouts scale by \(a\sqrt{24/E}\). The positive
narrow binding port stays unique, so the Bob-plane descent above
makes \(m_*<w_{116}\). Comparing squares in rational arithmetic gives
\[
\frac{354253082797682393226303948598}{10^{32}}
  < w_{116}=a\sqrt{24/E}\,w_{114}
  < \frac{354253082797682393226303948599}{10^{32}}
  < w_{114}.
\]
This uses the registered projective half-width scale. Divide \(w_{116}\)
by \(16\) and \(32\) for the respective wide and narrow POVM half-widths.

~~~sh
python3 -IB experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-radial-upper
~~~

#### R139 improved exact-purity PPT upper witness

Use the reconstructed R114 components \(V,X\) above and put
\(v=\|V\|_F^2\), \(x=\|X\|_F^2=24-v\). Keep \(t=10^{-24}\) and
\(b=1+t/20\), but set \(a'=1-37t/50\). Define
\[
 E'=a'^2v+b^2x,\qquad
 \rho_{139}=\frac{I+\sqrt{24/E'}(a'V+bX)}{25}.
\]
Both R114 raw pencils lie strictly above \(tI\). Since \(0<v<1\)
and \(x<25\), the change in either pencil has operator norm less than
\((1-a')+5(b-1)=99t/100\). Thus \(I+a'V\pm bX\succ(t/100)I\).
The replay also verifies both shifted pencils by exact Schur
complements on the \(10^{32}\) integer grid with a 25-grid-unit
diagonal safety allowance. It checks \(E'>24\), so radial mixing
preserves the strict raw floor \(t/100\) for \(25\rho_{139}\) and
\(25\rho_{139}^{\Gamma}\). Tracelessness and orthogonality of the
even and odd parts give trace one and purity \(49/625\) for both
the state and its partial transpose.

For each of the 400 registered projectors the centered probability
is multiplied by the common positive factor \(a'\sqrt{24/E'}\)
from R114. The replay checks the 48 wide and 352 narrow scores,
their agreement under partial transpose, and the normalized POVM
total of one. The unique binding is still the positive narrow port
with zero-based ordinal 361, Alice pair \((3,4)\) with sign \(-1\)
and Bob pair \((0,1)\) with sign \(+1\). Its projective probability
is \(1/25+w_{139}/2\). The gap in weighted absolute deviations to
the next largest score is in \((46769227,46769228)/10^{32}\).

The exact witness width satisfies
\[
 w_{139}^2=\frac{24w_{114}^2}{v+(b/a')^2x},\qquad
 \frac{354253082797682393226303934909}{10^{32}}
 < w_{139} <
 \frac{354253082797682393226303934910}{10^{32}} .
\]
The R116 square has the same form with \(a=1-7t/10>a'\), so the
gain \(w_{116}-w_{139}\) is strictly positive and lies in
\((13688,13690)/10^{32}\). The single-binding Bob-plane descent
proved above applies, giving \(m_*<w_{139}<w_{116}\) at exact
purity and at the purity floor. The respective normalized POVM
half-widths of this witness are \(w_{139}/16\) and \(w_{139}/32\).

~~~sh
python3 -IBu experiments/quantum-geometry/replay/flat-product-four-port-calibration.py --ppt-r139-upper
~~~

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-four-port-calibration.py
~~~

The exact replay checks the signed outcome identity, the measurement schedule, the sharp even-energy example, the Schmidt-capped rational certificate, its rank-two witness, the shifted port weights, the probability thresholds and the two flagged masks.

The width extension uses a classical proof. The replay checks its finite
identities and rational hypotheses with Python assertions enabled. For the joint
trace extension it checks the registered traded mask hash, the positive margin
at \(1/10687\), and the negative margin of the same test at \(1/10686\).

The weighted mask extension additionally enumerates all 162 invertible
five-row incidence bases for each distinct Bob width pattern, checks the
sharp weighted energy, and verifies the two common-state trace updates.
It checks the strict positive margin at \(5/53308\), the comparison with
the earlier slope, and the negative margin at \(2/21323\). All of these
checks use exact rational arithmetic and outward-rounded square roots.
