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
For distinct rows of \(Z\), the square of their inner product is at most five times the sum of the squared entrywise products. Apply the same inequality to distinct columns and add to obtain \(2u-h\le5(h-2q)\), or \(q\le(3h-u)/5\). Each list of five populations sums to one, so \(h\ge2/5\). Substitution with \(u\le1/2\) bounds the coefficient of \(E\) by \(127/225\). Evaluate \(\pm X\preceq I+V\) on \(z\) and use \(E\le400\epsilon^2\) to conclude
\[
 \|X\|_{\rm op}\le 1+\sqrt{2032/9}\epsilon .
\]
The same estimate holds when \(X=0\).

## Purity and the probability threshold

Put \(s=1+\sqrt{2032/9}\epsilon\). The Gram \(I+X/s\) is exactly real product-flat and PPT. Its raw purity is strictly less than \(12201613/250000\). Orthogonality of the parity spaces gives
\[
 \operatorname{tr}(C^2)
 <25+\frac{5951613}{250000}s^2+400\epsilon^2 .
\]
The right-hand side increases with \(\epsilon\ge0\) and is below 49 at \(\epsilon=25/92611\). Thus a true probability error of at most \(1/92611\) on each of the 400 signed outcomes gives \(\operatorname{tr}(\rho^2)<49/625\). The replay verifies the radical comparison by isolating the square root and squaring a positive rational endpoint. [The exact-flat cutoff](flat-product-ppt-strict-gap.md) · [The real calibration model](flat-product-calibration.md)

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-four-port-calibration.py
~~~

The exact replay checks the signed outcome identity, the measurement schedule, the sharp even-energy example and the rational inequalities at the error threshold.
