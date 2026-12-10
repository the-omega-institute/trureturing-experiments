# Certifying partial transpose with signed product readouts

Consider a real symmetric positive semidefinite Gram \(C\) with raw trace 25 on \(\mathbb R^5\otimes\mathbb R^5\). Its physical state is \(\rho=C/25\). Split
\[
 C=I+V+X,\qquad V=(C+C^\Gamma)/2-I,\qquad X=(C-C^\Gamma)/2.
\]
Here \(\Gamma\) is the second partial transpose. The finite real settings give bounds on \(V\) alone. In particular, if each of the 225 unit settings has a raw error at most \(\epsilon\), then \(\|V\|_{\rm op}\le81\epsilon\). Exact real product flatness gives \(V=0\). [Real calibration proof](flat-product-calibration.md)

## Measuring one odd coefficient

For a rectangle with \(i<k\) and \(j<\ell\), choose the two outcomes
\[
 u_s=(e_i+s e^{i\phi}e_k)/\sqrt2,\qquad
 v_t=(e_j+t e^{i\psi}e_\ell)/\sqrt2,\quad s,t\in\{-1,1\}.
\]
Complete each pair to an orthonormal local measurement basis. On a copy of \(\rho\), record \(Z=st\) when the two outcomes lie in the selected planes and \(Z=0\) otherwise. Let \(m(\phi,\psi)=(25/4)\mathbb E Z\). Expanding the two local parity observables gives
\[
 m(\phi,\psi)=\tfrac12\big(C_{ij,k\ell}\cos(\phi+\psi)
                         +C_{i\ell,kj}\cos(\phi-\psi)\big)
             =d\cos\phi\cos\psi-x\sin\phi\sin\psi ,
\]
with \(d=V_{ij,k\ell}\) and \(x=X_{ij,k\ell}\). Thus one exact quadrature setting \((\phi,\psi)=(\pi/2,\pi/2)\) gives \(x=-m\). At calibrated phases with nonzero sines, measure \((\phi,\psi)\) and \((\phi,-\psi)\) to obtain \(x=-(m(\phi,\psi)-m(\phi,-\psi))/(2\sin\phi\sin\psi)\). The two readings cancel \(d\) even when \(V\ne0\).

Suppose each measured mean of \(Z\) has absolute error at most \(e\), and \(|\sin\phi\sin\psi|\ge \gamma>0\) for every conjugate pair. Each reconstructed odd coefficient has absolute error at most \(25e/(4\gamma)\). Exact quadrature uses the same bound with \(\gamma=1\). If a detector returns the conditional mean of \(Z\) among plane coincidences, multiply it by the plane probability before applying the scaling \(25/4\). This probability is the sum of the four coordinate populations in the rectangle divided by 25.

## Twenty-five product bases

Label each factor by \(\mathbb Z/5\mathbb Z\). For each label \(r\), form one local orthonormal basis with phase pairs on \(\{r-1,r+1\}\) and \(\{r-2,r+2\}\), plus the singleton \(e_r\). Every unordered pair of coordinates appears once across the five bases. Its midpoint \(r\) is determined by \(2r=i+k\), and the pair is then determined within that basis by its difference from \(r\).

A product of two such local bases gives four rectangle scores from the same outcome labels. For each score, retain its own two selected pairs and record zero on the other outcomes. The 25 products cover the 100 rectangles exactly once. Exact quadrature therefore needs 25 product measurement bases. Conjugating the entire second basis supplies all four second readings at once, so the paired procedure uses at most 50 bases. A product basis built from disjoint coordinate pairs and singletons supplies at most four direct rectangle scores. Consequently 25 is minimal for exact quadrature within this class of bases when each coefficient is read directly.

## A certified spectral interval

Let \(J_{ik}=e_i e_k^{\mathsf T}-e_k e_i^{\mathsf T}\). The 100 matrices \(J_{ik}\otimes J_{j\ell}\) form a Frobenius-orthogonal basis of the odd part of a real symmetric Gram, each with squared norm four. Indeed, partial-transpose oddness and total symmetry force alternation in both pairs of indices. For the linear reconstruction \(\widehat X=\sum\widehat x_{ik,j\ell}J_{ik}\otimes J_{j\ell}\),
\[
 \|\widehat X-X\|_{\rm F}
 =2\sqrt{\sum(\widehat x_{ik,j\ell}-x_{ik,j\ell})^2}
 \le 125e/\gamma .
\]
In the row for cell \((i,j)\), only the 16 cells \((k,\ell)\) with \(k\ne i\) and \(\ell\ne j\) can be nonzero. Each such entry is a signed copy of one coefficient error. The maximum absolute row sum bounds the operator norm of the real symmetric error matrix, giving \(\|\widehat X-X\|_{\rm op}\le100e/\gamma\).

If \(\|V\|_{\rm op}\le\eta\), the smallest eigenvalue of the raw partial transpose lies in
\[
 [1-\lambda_{\max}(\widehat X)-(\eta+100e/\gamma),\
  1-\lambda_{\max}(\widehat X)+(\eta+100e/\gamma)] .
\]
This follows by comparing Rayleigh quotients for \(C^\Gamma=I+V-X\) and \(I-\widehat X\). A nonnegative lower endpoint certifies PPT. A negative upper endpoint certifies NPT. In a numerical application use a certified enclosure for \(\lambda_{\max}(\widehat X)\). For example, exact flatness, exact quadrature and \(e=1/10000\) give radius \(1/100\). An upper bound \(49/50\) on the reconstructed largest eigenvalue certifies a positive raw partial transpose with margin at least \(1/100\).

## Why signs matter

For each \(i<k\), take weight \(s_{ik}/3\) on \(J_{ik}\otimes J_{ik}\). Compare the all-positive signs with signs \(+1\) on pentagon edges and \(-1\) on its other pairs. Both Grams have real product flatness and identical unsigned quadrature data. On each pair of exchanged cells \((i,k),(k,i)\), the centered matrix has eigenvalues \(\pm1/3\). On the five diagonal cells, the all-positive centered matrix is \((\mathbf 1\mathbf 1^{\mathsf T}-I)/3\), with eigenvalues \(4/3\) and \(-1/3\). Its Gram is positive semidefinite and its normalized partial transpose has one negative eigenvalue, \(-1/75\).

For the pentagon signs, the corresponding diagonal-cell matrix is \(S/3\), where \(S\) has zero diagonal, each row sums to zero and \(S^2=5I-\mathbf1\mathbf1^{\mathsf T}\). Its operator norm is \(\sqrt5/3<1\). The pentagon Gram is PPT. The signed data distinguish the two models even though the real product data and unsigned quadrature data agree.

## Why near-flat calibration matters

Take an odd matrix with weight \(1/4\) on every \(J_{ik}\otimes J_{ik}\). Let \(D\) be diagonal, equal to \(1\) on the five cells \((i,i)\) and \(-1/4\) on the other 20 cells. For \(0<t<3/4\), the two trace-25 Grams \(C_\pm=I\pm tD+X\) share all signed parity scores at all phases. The diagonal even perturbation is absent from the off-diagonal entries defining every score.

Both Grams are positive definite. On the diagonal-cell subspace their eigenvalues are \(2\pm t\) and \(3/4\pm t\). The other eigenvalues belong to two-cell blocks and are \(1\mp t/4\pm1/4\), with the two options for the last sign in each block. After partial transpose the diagonal-cell subspace instead has eigenvalue \(\pm t\) on the all-ones line and \(5/4\pm t\) on its orthogonal complement. The two-cell blocks retain their eigenvalues. Thus the positive sign gives PPT and the negative sign gives NPT. Each real unit product deviates from its flat raw value by at most \(t\), since \(\|D\|_{\rm op}=1\). Coordinate populations distinguish these two Grams for every \(t>0\).

The exact replay compares the parity formula against product probabilities, verifies the basis schedule and spectral margin, and checks both pairs of Grams.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-phase-readout.py
~~~
