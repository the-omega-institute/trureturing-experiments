# Mixed matter cut of the direct tensor vertex

At zero external spatial momentum, the tensor self-energy coefficient has a strictly positive cut into one heavy and one light matter mode when the positive mass and gradient matrices do not commute. The cut opens with power \(5/2\) at the two-mode threshold and tends to a finite positive constant at high energy. [Direct vertex and matter matrices](https://github.com/the-omega-institute/trureturing-experiments/pull/1563) · [Two-vertex extension](https://github.com/the-omega-institute/trureturing-experiments/pull/1593) · [Research issue #1594](https://github.com/the-omega-institute/trureturing-experiments/issues/1594)

## Conventions and density

Take a real symmetric traceless external spin-two polarization \(e\) of unit Frobenius norm. Its orientation can be held fixed in the zero-spatial-momentum limit. Let
\[
 J_e=\frac{\kappa}{2}e^{ij}:\partial_i\Phi^\mathsf{T}C\partial_j\Phi: .
\]
The Gaussian matter field has modes \(v_\alpha(r)\), where \(v_\alpha\) is a real orthonormal eigenvector of \(M^2+r^2C\) with eigenvalue \(E_\alpha(r)^2>0\). With \(M^2>0,\ C>0\) and \([M^2,C]\ne0\), the two eigenvalues are distinct at every \(r\). Indeed, a repeated real symmetric two-dimensional eigenvalue would make the matrix scalar and kill the commutator.

Define the positive-energy spectral density as the Fourier transform with \(e^{i\Omega t-i\mathbf K\cdot\mathbf x}\) of the connected \(\langle J_e(t,\mathbf x)J_e(0)\rangle\). Each matter contraction contributes \(d^3p/((2\pi)^3 2E_\alpha)\). There are two Wick pairings. The two choices of which contraction line carries the heavy mode give a further factor of two for the mixed cut. At \(\mathbf K=0\) the internal momenta are opposite and have common magnitude \(r\). The angular integral of the squared polarization contraction of a unit direction is \(8\pi/15\). The result is
\[
 \rho_{HL}(\Omega,\mathbf 0)=
 \frac{\kappa^2}{30\pi}
 \frac{r^6\,|v_L(r)^\mathsf{T}C v_H(r)|^2}
 {E_H(r)E_L(r)\,[E_H'(r)+E_L'(r)]},
 \qquad E_H(r)+E_L(r)=\Omega .
\]
For \(\Omega>m_H+m_L\) there is a unique \(r>0\), since \(E_\alpha'(r)=r\,v_\alpha^\mathsf{T}C v_\alpha/E_\alpha>0\) and the energies grow without bound. Below threshold the density is zero. These conventions specify the Wightman spectral coefficient independently of signs used for the retarded self-energy. [On-shell discontinuities](https://doi.org/10.1063/1.1703676)

## The commutator, threshold and high energy

Write \(\mathscr J=|[M^2,C]_{01}|\) in any orthonormal species basis. This is basis invariant because the real two-dimensional commutator is skew-symmetric. In the instantaneous energy basis,
\[
 |v_L^\mathsf{T}C v_H|
    =\mathscr J/(E_H^2-E_L^2).
\]
The same entry determines the classical equal-radius emission certificate. Here it makes the mixed two-particle density strictly positive at every energy above threshold.

Let \(m_\alpha=E_\alpha(0)\), and set
\(B_0=v_H(0)^\mathsf{T}C v_H(0)/m_H+v_L(0)^\mathsf{T}C v_L(0)/m_L>0\).
Near threshold with \(\epsilon=\Omega-m_H-m_L\) one has
\(r^2\sim 2\epsilon/B_0\) and \(E_H'+E_L'\sim rB_0\). The remaining positive factors in the density have nonzero limits. Hence \(\rho_{HL}\) has a strictly positive coefficient of \(\epsilon^{5/2}\).

Let \(c_H>c_L>0\) be the eigenvalues of \(C\). The high-energy behavior is
\[
 E_H^2-E_L^2\sim(c_H-c_L)r^2,\quad
 E_HE_L\sim\sqrt{c_Hc_L}\,r^2,\quad
 E_H'+E_L'\longrightarrow\sqrt{c_H}+\sqrt{c_L}.
\]
The two inverse powers of \(r\) in the mixed gradient matrix element are essential. The limit is
\[
 \lim_{\Omega\to\infty}\rho_{HL}(\Omega,\mathbf 0)=
 \frac{\kappa^2\mathscr J^2}
 {30\pi(c_H-c_L)^2\sqrt{c_Hc_L}(\sqrt{c_H}+\sqrt{c_L})}.
\]
For this mixed cut a symmetric dispersion integral with kernel
\(2s/(s^2-z^2)-2/s\) is ultraviolet convergent, since the kernel is \(O(s^{-3})\). The subtraction concerns this channel. Local polynomials from the full two-vertex normalization preserve this spectral discontinuity.

## Exact fixture

For \(C=\operatorname{diag}(1/4,3/4)\) and the direct-vertex mass matrix, use \(r^2=13/16\). The exact identities are \(E_H=2,E_L=1\), \(v_L^\mathsf{T}C v_H=-1/4\), and \(E_H'+E_L'=3r/4\). They give
\[
 \rho_{HL}(3,\mathbf 0)=\frac{\kappa^2r^5}{720\pi}
        =\frac{169\sqrt{13}\,\kappa^2}{737280\pi}.
\]
The replay checks the coefficient without using floating point square roots. The calculation is for the one-loop spectral weight of this vertex and the flat matter vacuum.

~~~sh
python3 ch39-aether-mixed-cut.py
~~~
