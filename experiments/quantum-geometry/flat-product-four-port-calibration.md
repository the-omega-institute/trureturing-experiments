# Calibrating the full PPT purity bound from four real outcomes

Let \(C\) be a real symmetric positive semidefinite Gram on \(\mathbb R^5\otimes\mathbb R^5\) with trace 25 and \(C^\Gamma\succeq0\). The state is \(\rho=C/25\). Write
\[
 D=\operatorname{diag}(V),\qquad
 V=(C+C^\Gamma)/2-I,\qquad X=(C-C^\Gamma)/2 .
\]
For each coordinate pair \(i<k\) and \(j<\ell\), measure the real product ports
\((e_i+s e_k)/\sqrt2\otimes(e_j+t e_\ell)/\sqrt2\), with \(s,t=\pm1\). Denote their probabilities by \(p_{st}\). Suppose the true raw deviations satisfy \(|25p_{st}-1|\le\epsilon\) in all 400 ports. Suppose \(|C_{ij,ij}-1|\le d\) for all 25 coordinate products. The exact-population case has \(d=0\).

The 400 ports fit in 25 product bases. For each local label \(r\) modulo five, use the real sum and difference on each of the pairs \(\{r-1,r+1\}\), \(\{r-2,r+2\}\) and the singleton \(e_r\). Each unordered pair appears once, and each product basis supplies four rectangles and four signed ports per rectangle. [Basis grouping in the signed phase protocol](flat-product-phase-readout.md)

## The even part from the four outcomes

Write \(p=\{i,k\}\), \(q=\{j,\ell\}\) and use the even entries \(a_{p,j}=V_{ij,kj}\), \(b_{i,q}=V_{ij,i\ell}\) and \(c_{p,q}=V_{ij,k\ell}=V_{i\ell,kj}\). Set \(m=(D_{ij}+D_{i\ell}+D_{kj}+D_{k\ell})/4\). The real readout is blind to \(X\), so expansion gives
\[
 25p_{st}-1=m+s(a_{p,j}+a_{p,\ell})/2+
                  t(b_{i,q}+b_{k,q})/2+st c_{p,q}.
\]
The four sign functions are orthogonal. Thus the sum over the four ports of the squared deviation is \(4m^2+(a_{p,j}+a_{p,\ell})^2+(b_{i,q}+b_{k,q})^2+4c_{p,q}^2\). For any five real coordinates \(z_j\), \(\sum_{j<\ell}(z_j+z_\ell)^2=3\sum_jz_j^2+(\sum_jz_j)^2\). Let \(S\) sum all squares of the \(a\) and \(b\) entries, and \(W\) sum the squares of the \(c\) entries. Summing over rectangles gives a lower bound \(3S+4W\) on the sum of squared deviations. The off-diagonal even part has Frobenius norm squared \(2S+4W\). Therefore
\[
 \|V-D\|_{\rm F}^2\le400\epsilon^2,\qquad
 \|V\|_{\rm F}^2\le25d^2+400\epsilon^2 .
\]
For exact coordinate populations the constant 400 is sharp. Take \(V=\epsilon(J-I)\otimes(J-I)\), where \(J\) is the all-ones matrix, and \(X=0\). Each port has deviation \(st\epsilon\), and the 400 off-diagonal entries of \(V\) have magnitude \(\epsilon\). At \(0\le\epsilon\le1/16\) the norm bound verifies positivity of \(I+V\), whose partial transpose is identical.

## A bound using positivity of both signs

If \(M=\|X\|_{\rm op}>0\), choose a real unit vector \(z\) whose eigenvalue for \(X\) is \(M\) or \(-M\), and give \(X\) the corresponding sign so its eigenvalue on \(z\) is \(M\). For each unit real \(u\), the compression of this signed \(X\) to \(u\otimes\mathbb R^5\) is zero by alternation. Let \(v\) be the normalized projection of \(z\) to that subspace if the projection is nonzero. The remaining eigenvalues of signed \(X\) are at least \(-M\), so its Rayleigh quotient at \(v\) is at least \(M(2|\langle v,z\rangle|^2-1)\). The zero quotient bounds the squared projection of \(z\) by \(1/2\). Taking \(u\) to be each left Schmidt vector shows all squared Schmidt coefficients \(\lambda_i\) of \(z\) are at most \(1/2\). They sum to one, so \(\sum_i\lambda_i^2\le1/2\).

For \(P=zz^{\mathsf T}\), its even projection \(P_{\rm e}=(P+P^\Gamma)/2\) satisfies
\[
 \|P_{\rm e}\|_{\rm F}^2=\tfrac12(1+\langle P,P^\Gamma\rangle_{\rm F})
 =\tfrac12(1+\textstyle\sum_i\lambda_i^2)\le3/4 .
\]
The middle identity follows by expanding \(z\) in Schmidt coordinates. The diagonal of \(P_{\rm e}\) consists of the 25 squares of the coordinates of \(z\). Its squared norm is at least \(1/25\) by Cauchy–Schwarz. Pairing \(V-D\) with \(P_{\rm e}\) removes that diagonal. Thus \(z^{\mathsf T}Vz\le d+20\epsilon\sqrt{71/100}\). Evaluating \(\pm X\preceq I+V\) on \(z\) gives
\[
 \|X\|_{\rm op}\le 1+d+\sqrt{284}\epsilon .
\]
The same estimate holds when \(X=0\).

## Purity and the probability threshold

Put \(s=1+d+\sqrt{284}\epsilon\). The Gram \(I+X/s\) is exactly real product-flat and PPT. Its raw purity is strictly less than \(781/16\). Orthogonality of the parity spaces gives
\[
 \operatorname{tr}(C^2)
 <25+\frac{381}{16}s^2+25d^2+400\epsilon^2 .
\]
At \(d=0\) and \(\epsilon\le1/4290\), the right-hand side is below 49. Equivalently, when the coordinate populations are exactly \(1/25\), a true probability error of at most \(1/107250\) on every required signed outcome gives \(\operatorname{tr}(\rho^2)<49/625\). With estimated coordinate populations, use a certified positive \(d\) and the displayed inequality. The deviations in the theorem are bounds on the true probabilities. [The exact-flat cutoff](flat-product-ppt-strict-gap.md) · [The real calibration model](flat-product-calibration.md)

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-four-port-calibration.py
~~~

The exact replay checks the signed outcome identity, the measurement schedule, the sharp even-energy example and the rational inequalities at the error threshold.
