# Unequal principal speeds change the coupled transverse representation

With distinct positive transverse speeds, acceleration coupling changes the homogeneous æther–mediator vacuum at order \(1/|k|\). In three spatial dimensions the resulting quasifree representation is inequivalent to the separately matched species Fock representation. In the coupled match itself the local marked-density vacuum column still grows linearly in the squared norm, with an explicit coefficient for both speeds and the coupling. [Research issue #2079](https://github.com/the-omega-institute/trureturing-experiments/issues/2079) · [Equal-speed coupled calculation](https://github.com/the-omega-institute/trureturing-experiments/pull/2078)

## Homogeneous matching

Use the two transverse canonical vectors \(q=(A,Y)^{\mathsf T}\) on the same aligned expanding marked slice. The normalized density on these vectors is
\[
 F_f=\frac1{4h}\int f\left[
   |p|^2+c_A^2|\operatorname{curl} A|^2+c_Y^2|\operatorname{curl}Y|^2
   +q^{\mathsf T}M_0q+\beta p^{\mathsf T}Jq\right]dx,
 \qquad J=\begin{pmatrix}0&-1\\1&0\end{pmatrix}.
\]
Here \(c_A=\sqrt{c_1/c_{14}}/\ell\) and \(c_Y=c_X/\ell\) are the coordinate speeds of the physical fields, \(M_0\) is the real constant symmetric potential at the slice, and \(\beta\) is the acceleration coupling after the canonical half shift. The slice derivation uses transverse data and \(c_{13}=0\); it applies with different curl coefficients in the two fields. Retain all sufficiently large modes and allow any fixed finite low-mode exclusion needed for positivity of the matched block. [Canonical Legendre chart](https://github.com/the-omega-institute/trureturing-experiments/pull/2027) · [Coupled transverse Hamiltonian](https://github.com/the-omega-institute/trureturing-experiments/pull/1677)

In the separate species reference choose frequencies \(w_i(r)=\sqrt{c_i^2r^2+\mu_i^2}\), where \(i\) is one of the two species and \(\mu_i>0\) can be chosen independently. Use one transverse polarization first. As in the equal-speed calculation, write \(B/2\) for the coefficient of the ordered pair creation sum, and set \(\hbar=1\) until the norm formula. In the homogeneous block the leading number matrix is \(r\,\operatorname{diag}(c_A,c_Y)/(2h)\), while the leading anomalous pair block is
\[
 B^{(0)}_{im}
   =\frac{i\beta(c_i-c_m)}{8h\sqrt{c_i c_m}}J_{im}.
\]
The symmetric ground parameter \(Z(r)\) is the graph of the negative-frequency subspace of the doubled evolution matrix. Dividing that matrix by \(r\) leaves an analytic matrix in \(1/r\) near zero, with its positive and negative spectra separated by a fixed gap there. The spectral projection onto the negative part has an analytic expansion, for example by a resolvent contour in that finite matrix. Its lower graph projection is invertible near the limit. The finite Riccati equation in the two species therefore gives
\[
 Z(r)=\frac{\zeta}{r}+O(r^{-2}),\qquad
 \zeta_{im}
 =-\frac{i\beta(c_i-c_m)}{4(c_i+c_m)\sqrt{c_i c_m}}J_{im}.
\]
Indeed the leading Sylvester term is \((c_i+c_m)\zeta_{im}/(2h)\) and cancels \(B^{(0)}_{im}\). The potential contributes at lower order.

The transformation is diagonal in momentum up to its pairing of \(k\) with \(-k\). Its creation block is \(Z(r)+O(r^{-3})\) because the linear normalization is \(I+O(r^{-2})\). If \(\beta(c_A-c_Y)\ne0\), its squared Hilbert–Schmidt norm diverges linearly in radius. With the same Fourier lattice convention and both transverse polarizations,
\[
 \lim_{R\to\infty}\frac{\|P_R Z P_R\|_{\rm HS}^2}{R}
   =\frac{\pi\beta^2(c_A-c_Y)^2}{c_Ac_Y(c_A+c_Y)^2}.
\]
This follows from \(\sum_{0<|k|\le R}|k|^{-2}/R\to4\pi\) and the two off-diagonal species and two polarization entries. If \(\beta(c_A-c_Y)=0\), \(Z=O(r^{-2})\) and the transformation is Hilbert–Schmidt in its creation part. The Shale criterion thus gives the exact unitary implementability boundary relative to this separate species reference. [Shale criterion and natural implementer](https://arxiv.org/pdf/1608.03289#page=22)

## The pair block after the coupled match

Use the reflected momentum notation in which a pair has number labels \(k,j\) and total created momentum \(t=k-j\). Write \(r=|k|\), \(u=k/r\), \(d=u\cdot t\), and \(r'=|j|=r-d+O_t(r^{-1})\). Start with the reference cross-species pair from the gyroscopic term. Suppressing the common \(\widehat f(t)\) and the ordinary polarization overlap, it equals
\[
 \frac{i\beta}{8h}
       \frac{w_i(r)-w_m(r')}{\sqrt{w_i(r)w_m(r')}}J_{im}
  =B^{(0)}_{im}
     +\frac{i\beta(c_i+c_m)d}{16h r\sqrt{c_i c_m}}J_{im}
     +O_t(r^{-2}).
\]
The leading diagonal reference number block between the two momenta is \(c_i(r-d/2)/(2h)\), with the same ordinary polarization overlap. Terms already of order \(r^{-1}\) in that number block can be omitted when multiplying a squeeze of order \(r^{-1}\). The leading matched correction from this diagonal number block is
\[
 \frac{r-d/2}{2h}\left[c_i Z_{im}(r')+c_m Z_{im}(r)\right].
\]
After cancellation of its homogeneous value, its order-\(r^{-1}\) term linear in \(d\) is \((c_i-c_m)d\,\zeta_{im}/(4hr)\).

For completeness, the remaining homogeneous number terms are order zero, their variation between \(r,r'\) is \(O_t(r^{-1})\), and they multiply \(Z=O(r^{-1})\). Mass pairing and the second Taylor coefficient of the squeeze contribute at order \(r^{-1}\) with the same values as at \(t=0\) to this accuracy. These contributions cancel against the exact homogeneous match. The polarization changes proportional to the ordinary overlap multiply both the homogeneous pair and its matching subtraction, so cancel as well. Terms quadratic in the off-diagonal canonical transform can only contribute at order \(r^{-2}\) to the pair block. The remaining order-\(r^{-1}\) diagonal term for each species is the reference curl screen, identical to its one-species expression.

Combining the two terms proportional to \(d\) simplifies the gyroscopic coefficient by
\((c_i+c_m)-(c_i-c_m)^2/(c_i+c_m)=4c_ic_m/(c_i+c_m)\).
Writing \(t_\perp=\Pi_u t\), the coupled matched pair matrix has the leading expression
\[
 \frac{\widehat f(t)}{4hr}\left[
     \left(t_\perp\otimes t_\perp-\tfrac12|t_\perp|^2 I_\perp\right)
                  \otimes \operatorname{diag}(c_A,c_Y)
      +i\beta\,\frac{\sqrt{c_Ac_Y}}{c_A+c_Y}\,
                   (u\cdot t)\,I_\perp\otimes J
 \right].
\]
The two terms are orthogonal in the Hilbert–Schmidt norm.

## The linear vacuum coefficient

For fixed \(t\), the squared norm of the displayed numerator inside brackets is
\(\tfrac12(c_A^2+c_Y^2)|t_\perp|^4+
  4\beta^2 c_Ac_Y(u\cdot t)^2/(c_A+c_Y)^2\).
Sum over the two radial cutoffs. The leading term divided by \(r^2\) has a radial Riemann-sum limit, and deleting the second cutoff affects a shell of bounded thickness. To sum in \(t\), when \(|t|\le r/2\) the expansions and exact homogeneous cancellation bound the pair by \(C|\widehat f(t)|\langle t\rangle^m/r\) for a fixed power \(m\). This follows from the analytic homogeneous matrices, the Lipschitz frequency changes, and the exact screened overlap. When \(|t|>r/2\), both momenta are bounded by a constant times \(1+|t|\). The original quadratic entries and the matching matrices then give a polynomial bound in \(|t|\), which can also be divided by \(\sqrt{w_k^0 w_j^0}\) at the cost of raising its power. Here \(w_k^0\) is any common positive frequency comparable to \(1+|k|\). The intersecting sum of \(1/(w_k^0w_j^0)\) is \(O(1+R)\). Rapid Fourier decay for smooth \(f\) provides the uniform summable majorant.

Restoring \(\hbar\) and the ordered creation factor \(1/2\), the squared projected vacuum column divided by cutoff radius tends to
\[
 \frac{\pi\hbar^2}{h^2}
 \sum_t|\widehat f(t)|^2\!
 \left(
     \frac{c_A^2+c_Y^2}{30}|t|^4+
     \frac{\beta^2 c_Ac_Y}{6(c_A+c_Y)^2}|t|^2
 \right).
\]
It agrees with the equal-speed formula when the speeds coincide. For every nonconstant smooth \(f\) the squared norm grows without bound in the coupled match. The statement is about the transverse two-vector projection. The nonlinear continuum representation of the full marked model remains open.

## Replay

The NumPy replay computes the negative spectral graph of the exact finite homogeneous modes. It checks the leading \(1/r\) squeeze and applies the exact canonical transformation to pair blocks between different momenta. Parallel, perpendicular and mixed directions test the two distinct terms.

    python3 -B ch39-coupled-transverse-unequal.py
