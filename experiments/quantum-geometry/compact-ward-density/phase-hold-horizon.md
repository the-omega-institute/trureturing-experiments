# The spectral band required by a sequence of exponential returns

Let \(\Delta>0\) be the spacing between holds. For a fixed normalized finite spectral law with centered angular frequencies \(|\delta_j|\le B\), put \(W_j=e^{-i\delta_j\Delta}\) and \(m_k=\sum_j w_j W_j^k\). The weights are nonnegative and sum to one. For \(0\le h=B\Delta\le\pi\) the support satisfies \(\operatorname{Re}W_j\ge c=\cos h\). Each hold uses the same preparation, center, spectrum and weights. Consider the target \(m_k=z^k\) for \(1\le k\le n\), with \(z=x+iy\) and \(D=1-|z|^2>0\). [Two-hold phase threshold](half-hold-phase-band.md)

## Sharp cutoff at any hold count

Matching through hold \(n\ge1\) is possible precisely when
\[
c\le c_n(z)=\lambda_{\min}(J_n),\qquad
J_n=\begin{pmatrix}
 x&\sqrt D/2\\
 \sqrt D/2&0&1/2\\
 &1/2&0&\ddots\\
 &&\ddots&\ddots&1/2\\
 &&&1/2&0
\end{pmatrix}.
\]
Here \(J_1=[x]\). The minimum angular radius is \(\arccos c_n(z)\). Exactly \(n+1\) occupied frequencies suffice, and every realizing spectrum needs at least that many distinct phases. At the sharp cutoff the normalized law is unique. It uses both arc endpoints and \(n-1\) interior phases. This includes \(z=0\), for which \(c_n(0)=-\cos(\pi/(n+1))\).

The Poisson law on the full unit circle with density \(D/|W-z|^2\) relative to uniform probability has moments \(z^k\). This follows by expanding \(1/(1-z/W)\) and its conjugate as geometric series. Its degree-\(n\) Toeplitz Gram matrix is positive definite because the density is strictly positive and a nonzero polynomial cannot vanish on the full circle. For \(-1<c<1\), the frequency-selective Vandermonde theorem reduces existence on the arc to positivity of the degree-\((n-1)\) form \(\mathbb E[(\operatorname{Re}W-c)|p(W)|^2]\) for the prescribed moments. The same theorem gives a decomposition with \(n+1\) phases, which is the rank of the degree-\(n\) Gram matrix. The outer Toeplitz orientation can be conjugated together with the form without changing positivity. For \(c=-1\) the ordinary full-circle decomposition applies. Its arc form is automatically positive semidefinite. For \(c=1\), a singleton arc cannot have an interior mean. [Yang and Xie, Theorem 2 and §5.2](https://arxiv.org/html/1605.02431#S3.Thmtheorem2)

In the Poisson inner product the polynomials
\[
p_0(W)=1,\qquad p_j(W)=W^{j-1}(W-z)/\sqrt D\quad(j\ge1)
\]
are orthonormal. The degree-positive polynomials have mean zero by the prescribed moments. For their pairwise products, \(|W-z|^2\) cancels the denominator of the density, leaving uniform monomial orthogonality. Multiplication by \(W\) sends \(p_0\) to \(zp_0+\sqrt D\,p_1\) and sends \(p_j\) to \(p_{j+1}\) for \(j\ge1\). The Hermitian part, restricted to degrees below \(n\), is exactly \(J_n\). The arc form in this basis is \(J_n-cI\).

At \(c=c_n\), an eigenvector for \(c_n\) gives a nonzero polynomial \(p\) with zero arc form. Every occupied interior phase is a root of \(p\), since all terms of the arc form are nonnegative. The polynomial has at most \(n-1\) roots and there are two endpoints, so the rank condition forces all \(n+1\) phases. The first \(n+1\) moments including \(m_0=1\) fix the weights by a Vandermonde system.

For \(n=2\) the smaller eigenvalue is \((x-\sqrt{1-y^2})/2\), the earlier two-hold cutoff. The smallest eigenvalue decreases strictly with \(n\). A minimizing vector of \(J_n\) has a nonzero last component by the tridiagonal recurrence. Extending it with a sufficiently small opposite-sign last component strictly lowers the Rayleigh quotient of \(J_{n+1}\). Also \(c_n>-1\) by positivity of \((1+\operatorname{Re}W)|p|^2\) under the Poisson law, and for \(n\ge2\) the tail principal block gives \(c_n<-\cos(\pi/n)\) by the same strict extension argument. Thus \(h_n=\arccos c_n\) increases to \(\pi\). Any independently calibrated \(h<\pi\) permits only finitely many exact exponential returns. For \(n\ge2\), matching requires \(n<\pi/(\pi-h)\).

## A witness with finite readout errors

If \(c>c_n\), let \(p\) be the polynomial associated to a unit minimum eigenvector in the Poisson basis. Expand the real function
\[
(\operatorname{Re}W-c)|p(W)|^2
=g_0+2\operatorname{Re}\sum_{k=1}^n g_k W^k.
\]
Its expectation for the target is \(c_n-c<0\), while every law in the calibrated arc gives a nonnegative expectation. If the errors in the complex returns are bounded by \(\epsilon_k\), the two statements are incompatible when \(2\sum_{k=1}^n |g_k|\epsilon_k<c-c_n\). An exactly fixed first return has \(\epsilon_1=0\). This certificate is linear in the measured complex returns and uses a common definition of phase at all holds.

## A sharp last-hold bound when the earlier holds match

For \(n\ge2\), assume \(c\le c_{n-1}\) and fix \(m_k=z^k\) through \(n-1\). Write \(m_n=z^n+\eta\). The ordinary Toeplitz positivity condition is \(|\eta|\le D\). One way to see this is to keep the central span of \(W,\ldots,W^{n-1}\) and subtract the projections of \(1,W^n\) onto it. Their residuals are \(1-\overline z W\) and \(W^n-z W^{n-1}\). Each has squared norm \(D\), each is orthogonal to the central span using the earlier moments, and their cross term is \(\eta\). The central Gram block is positive definite.

For the arc form use the monomial basis \(1,W,\ldots,W^{n-1}\). Only the two opposite corners depend on \(\eta\), with change \(\eta/2\) and its conjugate. Schur-complement the central \(n-2\) indices of the target arc matrix, using the empty block for \(n=2\). The central block is positive definite for \(n>2\), by strictness of \(c_{n-2}>c_{n-1}\) and the lower-degree arc form. In the convention with \(m_k\) in the lower triangle, the two-by-two complement has a real diagonal \(\delta,\delta\) and lower off-diagonal \(s\). The diagonals coincide by conjugation combined with index reversal, and \(\delta\ge0\) follows from positivity of the prefix localizer. Thus the arc criterion is \(|\eta+2s|\le2\delta\).

The two disks exactly characterize attainability by the frequency-selective moment theorem. Their intersection is nonempty because any spectrum realizing the prefix has some next moment. Consequently the closest point to zero in the arc disk belongs to the ordinary disk. The sharp last-hold error is \(2\max(0,|s|-\delta)\). For \(n=2\) this recovers the earlier exact phase residual. At the two-hold cutoff \(c=c_2\), put \(q=x-c\) and \(\nu=z+D/(2q)\). The arc-weighted law has mass \(q\) and mean \(\nu\) with \(|\nu|=1\). It concentrates at \(\nu\), giving the forced third residual \(\eta=D\nu\), of modulus \(D\). [Two-disk phase residual](phase-arc-exact-residual.md)

## Real first return and an explicit third-hold spectrum

For \(z=r\in(-1,1)\), the two-hold prefix is feasible when \(c\le(r-1)/2\). Put
\[
L=\frac{r-\sqrt{r^2+8}}4,\qquad b=\max(c,L),\qquad
D=1-r^2,\qquad a=r+\frac{D}{2(r-b)}.
\]
The exact third-hold mismatch and the cutoff for three exact matches are
\[
\min |m_3-r^3|=\frac{D(1+rb-2b^2)}{r-b},\qquad c_3(r)=L.
\]
Let \(p=(r-b)/(a-b)\). Give the conjugate pair \(b\pm i\sqrt{1-b^2}\) mass \((1-p)/2\) per slot and the pair \(a\pm i\sqrt{1-a^2}\) mass \(p/2\) per slot. The two coordinates satisfy \(-1<b<r<a\le1\). Their real-coordinate mean is \(r\) and their variance is \((r-b)(a-r)=D/2\), which ensures \(m_2=r^2\). At \(a=1\) the two upper slots coincide.

Write \(X=\operatorname{Re}W\) and \(S=\mathbb E X^2=(1+r^2)/2\). For \(c>L\), every feasible law has \(X\ge b=c\), so \(\mathbb E[(X-b)(X-a)^2]\ge0\). Using \((r-b)a=S-br\), this is
\[
\mathbb E X^3\ge(a+b)S-abr.
\]
The real part of \(m_3\) is \(4\mathbb E X^3-3r\). Substituting the lower bound and subtracting \(r^3\) gives the stated positive gap. The constructed spectrum has zero cubic integrand and cancels the imaginary part, so it attains the complex-modulus bound. For \(c\le L\), the construction with \(b=L\) lies in the permitted arc and gives zero gap because \(1+rL-2L^2=0\). At the two-hold cutoff the formula gives \(D\), and the two phases at \(a=1\) merge.

## Replay and physical scope

Run **`python3 ch39-phase-hold-horizon.py`** from this directory. It computes the cutoff in the real tridiagonal basis and independently checks it against the raw complex monomial form. It constructs spectra at the cutoff from the zero-form polynomials, and evaluates negative-arc-form witnesses at narrower bands. It also checks sharp last-hold errors at four hold counts, with witnesses that attain them.

For \(z=0.4\), the minimum angular radii for \(n=1,2,3,4,8\) are approximately \(1.159279481,\ 1.875488981,\ 2.232095718,\ 2.434613928,\ 2.769041994\) radians. At the two-hold cutoff the third mismatch has modulus \(0.84\). For \(z=0.2+0.45i\), the corresponding angular radii are approximately \(1.369438406,\ 1.924648923,\ 2.248972196,\ 2.442729841,\ 2.770697420\).

The readout must recover complex amplitudes with a common phase reference and the band must come from an independent calibration. The comparison distinguishes an exponential law from the specified time-independent closed spectral representation. Its inputs concern preparation, spectral width and amplitude readout. Inferring a gravitational dynamics or a change in measurement laws requires additional physical premises and data.
