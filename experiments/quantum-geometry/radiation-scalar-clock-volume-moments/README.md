# Scalar-clock volume-moment hierarchy from the reflecting boundary

For the homogeneous charged radiation constraint, self-adjoint scalar-clock evolution gives reflecting generalized eigenfunctions at the infinite-volume end. Their common boundary phase yields a precise hierarchy of volume moments. In particular, for a nonzero compact-energy-band packet the mean volume is infinite at all scalar-clock readings outside a discrete set. At exceptional readings higher finite moments can occur through cancellations of successive boundary coefficients.

## Spectral normalization

Fix the conserved shear \(p\in\mathbb R\), \(\hbar>0\), \(D,C_s,V_*>0\), and a scalar-clock self-adjoint extension \(L_\theta\) of
\[
                  L=-\hbar^2\partial_Q^2-D e^Q
\]
in \(L^2(\mathbb R,dQ)\). The positive scalar-charge subspace has spectral energy \(\mathcal E=E^2>p^2\), with \(J(E)=\sqrt{(E^2-p^2)/C_s}>0\). Here \(Q=(2/3)\log(V/V_*)\). The boundary relation at large \(z=2\sqrt D e^{Q/2}/\hbar\) is \(B=e^{i\theta}A\) in the normalized asymptotic phases \(e^{-iz}/\sqrt{\hbar z}\) and \(e^{iz}/\sqrt{\hbar z}\).

Let \(U_E,V_E\) denote the current-one incoming and outgoing volume modes, respectively, as constructed for the ordinary volume constraint. They satisfy
\[
 U_E=\alpha_E V_E+\beta_E\overline V_E,\qquad
 |\alpha_E|^2-|\beta_E|^2=1 .
\]
[Scalar-clock reflection](https://github.com/the-omega-institute/trureturing-experiments/blob/69ae92b145f15186668d9f3be41349adca4282ee/experiments/quantum-geometry/radiation-scalar-clock-reflection/README.md) · [Ordinary volume frequency basis](https://github.com/the-omega-institute/trureturing-experiments/blob/f87a8566b7ff4851b0a72ba5bfd6f538934a326b/experiments/quantum-geometry/radiation-volume-clock-wdw-frequency/README.md)

The scalar-clock generalized eigenfunction is proportional to \(U_E+r_\theta(E)\overline U_E\), where \(|r_\theta|=1\) and \(r_\theta=(e^{i\theta}\alpha_E-\beta_E)/(\bar\alpha_E-e^{i\theta}\bar\beta_E)\). Its continuum normalization is
\[
 w_E(Q)=\sqrt{\frac{E}{\pi\hbar}}\left(U_E+r_\theta(E)\overline U_E\right).
 \tag{1}
\]
Indeed the past incident plane wave in (1) has amplitude \(1/\sqrt{2\pi\hbar}\). For completeness, put \(h_-=\sqrt{2E}\,U_E\), \(h_+=\bar h_-\), \(w=h_-+r_\theta h_+\). Their constant Wronskian \(W(h_-,h_+)=2iE/\hbar\) is defined by \(W(f,g)=fg'-f'g\). For complex \(E\) approaching the positive axis from above, \(h_-\) is the past square-integrable solution. The future solution satisfying the fixed boundary condition can be represented locally by an analytic continuation of \(w\), since its coefficient denominator is nonzero on the positive real axis. The Green kernel for \((L_\theta-E^2)^{-1}\) on that upper boundary is
\[
 G_+(x,y)=\frac{i}{2\hbar E r_\theta}
                  h_-(\min(x,y))\,w(\max(x,y)).
\]
The lower boundary kernel is its complex conjugate. Using \(\bar w=\bar r_\theta w\) gives
\[
 \frac{G_+-G_-}{2i}=\frac{w(x)\overline{w(y)}}{4\hbar E}.
\]
Stone's formula and \(d\mathcal E=2E\,dE\) therefore give the spectral measure kernel \(w_E(x)\overline{w_E(y)}\,dE\). The limits used in Stone's formula are uniform on compact positive-energy intervals when integrated against compactly supported spatial tests, by the analytic Bessel and boundary coefficient formulas. This also establishes absolute continuity on those intervals. [Dereziński and Lee, negative exponential resolvents](https://arxiv.org/abs/2409.14994)

For an energy interval \(I=[E_1,E_2]\subset(|p|,\infty)\) the spectral transform is an isometry from the range of the interval spectral projection into \(L^2(I,dE)\) by this kernel formula. To establish surjectivity, suppose \(f\in L^2(I,dE)\) is orthogonal to its range. Then \(\int_I w_E(Q)f(E)dE\) vanishes as a distribution, by testing against compactly supported spatial functions. It is a continuous function and hence vanishes everywhere. The full large-\(z\) expansion below forces every polynomial moment in \(E^2\) with the nonvanishing factor \(A(E)f(E)\) to vanish. Since such polynomials are dense among continuous functions on \(I\), this implies \(f=0\). Thus the transform is onto. This establishes the normalization and the availability of all compact-band amplitudes used below.

## Common-phase expansion and moment criteria

For a normalized \(f\in L^2(I)\), the scalar-time packet of positive charge is
\[
 \psi_\varphi(Q)=\int_I w_E(Q)f(E)
                              e^{iJ(E)\varphi/\hbar}\,dE .
 \tag{2}
\]
It has norm one on every scalar-time slice. From the expression (1) and the boundary relation, the coefficient of the future incident phase \(z^{-1/2}e^{-iz}\) is
\[
 A(E)=\sqrt{\frac{E}{\pi\hbar^2}}
                         \big(\alpha_E+r_\theta\bar\beta_E\big).
\]
It is continuous and nowhere zero on \(I\), because \(|\alpha_E|>|\beta_E|\). The other future coefficient is \(e^{i\theta}A(E)\).

Put \(\lambda=2E/\hbar\) and define the real Hankel coefficients
\[
 a_0(\lambda)=1,\qquad
 a_n(\lambda)=\frac{\prod_{j=1}^n[-4\lambda^2-(2j-1)^2]}
                                 {8^n n!}\qquad(n\ge1).
\]
For each positive integer \(N\), the standard fixed-order Hankel expansion for positive real \(z\), uniformly on the compact order interval, gives
\[
 w_E(Q)=\frac{A(E)}{\sqrt z}
 \sum_{n=0}^{N-1}\frac{a_n(\lambda)}{z^n}
        \left[(-i)^n e^{-iz}+e^{i\theta}i^n e^{iz}\right]
                     +O(z^{-N-1/2}).
\]
The phase convention follows directly from the normalized \(H^{(2)}_{i\lambda}\) and its conjugate. [NIST DLMF 10.17](https://dlmf.nist.gov/10.17)

Define the entire functions of scalar-clock reading
\[
 C_n(\varphi)=\int_I A(E)a_n(2E/\hbar)f(E)
                             e^{iJ(E)\varphi/\hbar}\,dE .
\]
The integrals exist because the factors are bounded on a finite interval and \(f\in L^2(I)\). Entire analyticity follows by the power series of the exponential and bounded \(J(E)\). The uniform asymptotic expansion can be integrated in (2), by Cauchy–Schwarz. For each real \(\varphi\) there is a first index \(m\ge0\) with \(C_m(\varphi)\ne0\). Indeed \(a_n\) is a polynomial of degree \(n\) in \(E^2\) with nonzero leading coefficient. If all \(C_n\) vanished, polynomial density, as above, would give \(A(E)f(E)e^{iJ(E)\varphi/\hbar}=0\) almost everywhere. This contradicts the normalization. The same argument, sequentially recovering coefficients from the asymptotic along phases where the relevant oscillating factor is bounded away from zero, justifies the completeness argument preceding (2).

Consequently the packet has the exact leading asymptotic
\[
 \psi_\varphi(Q)= C_m(\varphi)z^{-m-1/2}
          \left[(-i)^m e^{-iz}+e^{i\theta}i^m e^{iz}\right]
                         +O(z^{-m-3/2}).
 \tag{3}
\]
The observable volume on the scalar-clock slice is multiplication by \(V=V_* e^{3Q/2}=c_V z^3\), where \(c_V=V_*\hbar^3/(8D^{3/2})\). Its nonnegative moment \(\langle V^s\rangle\) is defined as the extended expectation of the positive multiplication operator, equivalently its quadratic form. For \(s\ge0\), the past part of the integral is finite because \(V^s\) is bounded there. At the future end \(dQ=2 dz/z\), and (3) gives the sharp condition
\[
                 \boxed{\ \langle V^s\rangle_\varphi<\infty
                                   \quad\Longleftrightarrow\quad
                            s<(2m+1)/3.\ }
 \tag{4}
\]
In particular, the oscillatory squared leading factor in (3) has mean 2 over a period, and exceeds a positive constant on a fixed subinterval of every period. The remainder is smaller by a power \(z^{-1}\), so finiteness and divergence follow by comparison with the positive power weight \(z^{3s-2m-2}\). At the threshold the truncated moment up to \(z=Z\) is
\[
          4c_V^s|C_m(\varphi)|^2\log Z+O(1).
\]
Above it, the leading growth is \(4c_V^s|C_m(\varphi)|^2 Z^{3s-2m-1}/(3s-2m-1)\). These follow by splitting the leading periodic squared factor into its mean and a bounded-primitive oscillatory term and integrating by parts. The remainder gives a lower order contribution.

## Exceptional scalar readings and construction of packets

The function \(C_0\) is not identically zero, since \(J(E)\) is strictly increasing on \(I\) and the integrable density \(A(E)f(E)\) is nonzero. Changing variables to \(J\) expresses \(C_0\) as the Fourier transform of a nonzero compactly supported integrable density. Fourier uniqueness and analyticity imply that its real zeros are isolated. Thus \(m=0\) outside a discrete set of readings. In particular for every such reading the packet has finite \(s\)-moment for \(0\le s<1/3\), and even its mean volume diverges. The exact critical exponent is \(1/3\) for generic readings. At exceptional readings the higher coefficients determine the appropriate exponent. In particular \(m=1\) alone still gives logarithmic divergence of the mean volume.

The entire hierarchy is attainable at any chosen scalar reading \(\varphi_*\). On a fixed interval \(I\), choose the degree \(m\) real polynomial in \(E^2\) orthogonal in \(L^2(I,dE)\) to all lower degrees. Set \(f\) proportional to \(A^{-1}\exp[-iJ(E)\varphi_*/\hbar]\) times that polynomial. It belongs to \(L^2(I)\) because \(A\) is continuous and bounded away from zero, and may be normalized. Then \(C_n(\varphi_*)=0\) for \(n<m\) and \(C_m(\varphi_*)\ne0\), by the leading coefficient of \(a_m\). At that reading (4) realizes the prescribed critical exponent. The cancellations can never hold for all readings of a nonzero packet.

The reflection condition thus determines the sharp tail of this scalar-clock volume measurement. The existence of unitary reflected evolution allows the stated fractional moments and can have infinite ordinary volume expectation on generic slices. A geometric recollapse interpretation requiring a finite mean volume throughout the evolution would fail for this entire class of nonzero compact-band scalar-clock packets.

## Replay

The companion checks the pinned scalar-clock and ordinary volume-frequency sources, the rational Hankel coefficient hierarchy, the reflected boundary phases and finite-dimensional polynomial cancellations, and cutoff scaling of the leading asymptotic model at and above each moment threshold.

~~~sh
python3 -B ch39-radiation-scalar-clock-volume-moments.py
~~~
