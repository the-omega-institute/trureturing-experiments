# Degenerate direct anti-Wick form in logarithmic areal coordinates

The homogeneous material areal constraint has a positive exact reduced Hamiltonian on the expanding branch. Global logarithmic canonical coordinates for this branch give an energy with double-exponential growth in an open phase-space cone. For every nonempty finite real Fourier space in these coordinates, the direct positive oscillator anti-Wick form has domain \(\{0\}\). Its increasing bounded symbol caps have resolvents that converge strongly to zero.

## The global canonical coordinates

Use the smooth fixed-rest-coefficient planar model of the material areal reduction, with volume density \(V=\sqrt{\det\gamma}\), log-volume coordinate \(Q\), metric shape \(u\) and mixed momentum trace \(T\). The area and its conjugate momentum are \(A=Q-u\) and \(T\). The retained canonical pair is \((u,W)\), where \(W=T+p\) and \(p\) is the original shape momentum. In this section the prescribed area is spatially homogeneous, \(A(\eta)=2\log(a(\eta)/a_*)\), for positive \(a_*\) fixed by the area reference, and \(A_\eta=2\mathcal H>0\). Thus
\[
 \gamma_{xx}=a^2e^{3u},\qquad
 \gamma_{yy}=\gamma_{zz}=a^2,\qquad V=a^3e^{3u/2}.
\]
The spatial curvature vanishes, since the transverse metric is independent of the spatial coordinate. Write \(\mathcal E\) for the normal material energy per coordinate volume and
\[
 j=\frac{-2W'/3+Wu'}{\sqrt{\gamma_{xx}}}
\]
for the signed orthonormal momentum density, with primes denoting the material spatial derivatives. The exact scalar equation and its expanding branch satisfy
\[
 \frac{W^2-2WT}{3M^2V}+\mathcal E(j)=0,\qquad W<0.
\]
Consequently
\[
 T=\tfrac12W+\frac{3M^2V}{2W}\mathcal E(j),\qquad
 H_\eta=-2\mathcal H\int T .
\]
This algebraic reduction uses the future timelike area condition, which for spatially constant area is \(W<0\). [Material areal reduction](https://github.com/the-omega-institute/trureturing-experiments/blob/f75c317fe7d7f61fc1fd7703e87fbfbcee43136e/experiments/quantum-geometry/radiation-material-areal-gauge/README.md)

Let \(R=-W>0\), fix a positive constant \(R_*\) independent of time, and introduce the pointwise Darboux coordinates
\[
 q=\log(R/R_*),\qquad P=Ru,\qquad R=R_*e^q,\qquad u=P e^{-q}/R_* .
\]
The canonical one-form changes by an exact differential:
\[
 W\,\delta u=P\,\delta q-\delta P .
\]
Thus the symplectic form \(\int\delta W\wedge\delta u\) equals \(\int\delta P\wedge\delta q\). There is no time-dependent generator from this coordinate change with the chosen fixed \(R_*\).

Restrict \(q,P\) to any common nonzero finite-dimensional real space \(\mathcal F\) of trigonometric polynomials on the material circle. Choose an orthonormal real basis for the coordinate integral. Its coefficient coordinates give finitely many standard canonical pairs. This is a truncation in the logarithmic chart after the exact canonical transformation. In particular the resulting \(u,R\) use the full pointwise exponential of the truncated profiles. The Hamiltonian restricted to this space is
\[
 H(z)=\mathcal H\int
             \left[R+\frac{3M^2V}{R}\mathcal E(j)\right] dx,\qquad
 j=\frac{R}{a e^{3u/2}}\left(\tfrac23q'-u'\right).                \tag{1}
\]
Here \(z\) is the finite-dimensional real coefficient phase point. The positive radiation rest energy at rest in the marked gauge is \(m_0=C_{\rm mat}D_0^{4/3}V^{-1/3}\), and the exact constitutive law is
\[
 \mathcal E(j)=m_0(1+v^2/3)(1-v^2)^{-1/3},\quad
 j=(4m_0/3)v(1-v^2)^{-1/3},\quad |v|<1 .
\]
It specifies a smooth positive finite \(\mathcal E\) for every finite \(j\). Since \(\mathcal E\ge m_0\), equation (1) gives
\[
 H(z)\ge\mathcal H R_*\int e^q\,dx+
       \frac{3M^2\mathcal H C_{\rm mat}D_0^{4/3}a^2}{R_*}
            \int \exp(Pe^{-q}/R_*-q)\,dx .                       \tag{2}
\]
The time and reference coefficients in the second term are positive at every expanding slice. The estimate holds without any restriction on the derivatives of \(q,P\).

## Growth on a cone

Choose \(f\in\mathcal F\) nonzero with positive values on some open spatial interval. Multiplying by \(-1\) permits this choice for an arbitrary nonzero element. Fix a closed subinterval \(I\) of positive length on which \(f\ge d>0\). Take the phase-space direction \((q,P)=(-f,f)\). Continuity of evaluation from the finite coefficient space to the supremum norm supplies an open angular cone about this direction and constants \(c>0,\ r_0>0\) such that for every \(z\) in that cone with \(r=|z|\ge r_0\),
\[
                        q(x)\le-cr,\qquad P(x)\ge cr
                        \quad(x\in I).
\]
For example choose the angular perturbation small enough in coefficient norm that both normalized profiles differ from the central normalized direction by at most half its uniform lower bound on \(I\). The integral in (2) is then at least \(|I|\exp((cr/R_*)e^{cr}+cr)\). On the cone, after decreasing a positive constant if needed, there is a lower bound
\[
                              H(z)\ge\exp(c_1 e^{c_2|z|})
                              \quad (|z|\ge r_1).                \tag{3}
\]
It holds in every smaller cone as well. Either mean-zero spaces or spaces containing the constant mode satisfy the construction. This large-energy lower bound uses only a nonempty common profile space.

## The direct coherent-state form

Fix the oscillator coherent states in the coefficient Darboux chart, with any fixed positive Planck constant and any fixed linear symplectic normalization. The direct positive anti-Wick form of \(H\) would be
\[
             q_H[\psi]=\int H(z)|\mathcal C\psi(z)|^2\,d\mu(z) .
                                                                    \tag{4}
\]
Here \(\mathcal C\) is the coherent-state isometry and \(d\mu\) its flat phase-space measure. This is the same direct positive ordering as for the completed finite-mode exact trace energy in raw coordinates. [Positive coherent-state form](https://github.com/the-omega-institute/trureturing-experiments/blob/869f3b859fb2c732a460b578637d51118e701546/experiments/quantum-geometry/radiation-four-standing-positive-form/README.md)

Use complex oscillator coordinates \(\zeta\in\mathbb C^m\) in which the coherent density is \(|F(\zeta)|^2 e^{-|\zeta|^2}\), up to the constant measure \(\pi^{-m}d^{2m}\zeta\). Here \(m=\dim\mathcal F\), and \(F\) is the entire Bargmann function of \(\psi\). This representation follows from the oscillator coherent expansion in the Hermite occupation basis. In these coordinates the reproducing kernel bound is
\[
                    |F(\zeta)|\le \|\psi\| e^{|\zeta|^2/2},
                                                                    \tag{5}
\]
by Cauchy–Schwarz in that expansion. The coordinate change from the real phase point to \(\zeta\) is invertible real-linear for any of the fixed allowed coherent normalizations. Therefore (3) yields a bound of the same form in an open cone of \(\zeta\)-space, with adjusted positive constants.

Suppose \(\psi\ne0\) and (4) is finite. For any \(\zeta\) far enough along a smaller closed angular cone, the complete unit ball about \(\zeta\) lies in the original cone and has the lower growth bound \(\exp(c'_1 e^{c'_2|\zeta|})\). Since \(|F|^2\) is subharmonic, its mean over this unit ball bounds \(|F(\zeta)|^2\) from above. The finite weighted integral in (4), together with \(e^{-|\xi|^2}\ge e^{-(|\zeta|+1)^2}\) for \(|\xi-\zeta|\le1\), then gives
\[
 \log |F(\zeta)|
       \le C+\tfrac12(|\zeta|+1)^2-c_3 e^{c_4|\zeta|}
                                                                    \tag{6}
\]
on the smaller cone. Zeros of \(F\) satisfy this upper bound with logarithm \(-\infty\).

Choose \(\zeta_0\) with \(F(\zeta_0)\ne0\), and choose a unit complex vector \(e\) lying inside the smaller cone when viewed as a real phase-space direction. Such a choice requires only that the cone contain some real phase-space vector. On the complex affine line \(\zeta_0+w e\), the function \(\varphi(w)=F(\zeta_0+w e)\) is entire and \(\varphi(0)\ne0\). There is an angular arc of fixed positive length about angle zero such that \(\zeta_0+r e^{i\theta}e\) lies in the cone of (6) for all sufficiently large \(r\) and all angles in that arc. Outside the arc, the global estimate (5) controls the logarithm by \(O(1+r^2)\).

The subharmonic mean inequality on the complex line gives
\[
 \log|\varphi(0)|\le \frac1{2\pi}\int_0^{2\pi}
                                    \log|\varphi(r e^{i\theta})|d\theta .
\]
An isolated zero on the circle causes only a locally integrable logarithmic singularity. The right-hand side is at most \(C'(1+r^2)-c'e^{c''r}\) for positive constants \(c',c''\). This tends to \(-\infty\), contradicting the finite value on the left. Thus the domain of (4) is precisely zero.

This argument covers positive fixed Gaussian covariances obtained by linear canonical transformations, including fixed displacements. The double-exponential cone remains an open cone at infinity in each such normalization. The result concerns the direct symbol integral in (4) after the nonlinear logarithmic chart transformation.

## Resolvents of bounded increasing caps

For positive integers \(N\) put \(H_N=\min(H,N)\) and \(A_N=\mathcal C^*H_N\mathcal C\). Each \(A_N\) is a bounded nonnegative self-adjoint operator. Its forms increase pointwise with \(N\), so \(B_N=(1+A_N)^{-1}\) is a decreasing family of positive contractions. It has a strong limit \(B\), by monotone convergence of bounded positive operators.

For any \(\psi\), write \(\psi_N=B_N\psi\), which converges strongly to \(B\psi\). Its form energy satisfies
\[
 \langle\psi_N,A_N\psi_N\rangle
         =\langle\psi_N,\psi-\psi_N\rangle\le\|\psi\|^2 .
\]
For fixed \(M\le N\), positivity and order give \(\langle\psi_N,A_M\psi_N\rangle\le\|\psi\|^2\). Boundedness of \(A_M\) allows the limit \(N\to\infty\) in this inequality. Then monotone convergence under the positive integral (4) gives \(q_H[B\psi]\le\|\psi\|^2\). The zero-domain theorem therefore forces \(B\psi=0\) for every input. Thus
\[
                     (1+A_N)^{-1}\longrightarrow0
                     \quad\text{strongly}.
\]
For any finite \(E\ge0\), the spectral projection \(P_{N,E}=\mathbf1_{[0,E]}(A_N)\) satisfies \(0\le P_{N,E}\le(1+E)B_N\), hence \(P_{N,E}\to0\) strongly as well. There is no densely defined self-adjoint strong-resolvent limit of the caps, since a nonnegative self-adjoint resolvent \((1+A)^{-1}\) has zero kernel. Equivalently one can bound the resolvent at \(i\) by a constant multiple of \(B_N\) in the spectral calculus, obtaining its zero strong limit too.

## Replay

The standard-library companion verifies the pinned areal-reduction and coherent-form sources, the exact Darboux relation, the constitutive lower bound, the strict cone on a cosine profile, and rational lower bounds on the double-exponential growth against Gaussian exponents. The zero form domain and cutoff conclusions follow from the analytic argument above.

~~~sh
python3 -B ch39-radiation-areal-anti-wick-obstruction.py
~~~
