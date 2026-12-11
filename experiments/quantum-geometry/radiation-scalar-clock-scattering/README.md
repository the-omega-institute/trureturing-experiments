# Complete scalar-clock scattering and volume collapse in probability

The scalar-clock self-adjoint realization of the homogeneous Einstein–radiation–scalar constraint reflects at the large-volume end. Its positive-charge sector has complete incoming and outgoing comparisons with freely propagating momentum packets. The actual volume measurement converges in probability to zero at both scalar-time infinities. This holds for every normalizable positive-charge state in a fixed-shear fiber, even in the compact-band states whose mean volume is generically infinite.

## Spectral and free representations

Fix \(p\in\mathbb R\), \(\hbar>0\), \(D,C_s,V_*>0\) and the scalar-clock extension \(L_\theta\) of \(-\hbar^2\partial_Q^2-D e^Q\) in \(L^2(\mathbb R,dQ)\). Here \(V=V_*e^{3Q/2}\) and \(\theta\) is the constant self-adjoint boundary phase in the fiber. On the spectral sector \(L_\theta>p^2\), the positive scalar charge is
\[
 J(E)=C_s^{-1/2}\sqrt{E^2-p^2},\qquad E>|p|.
\]
Use the continuum normalization in the scalar-clock volume-moment model. Its eigenfunctions \(w_E(Q)\) give a unitary spectral representation with measure \(dE\) on \((|p|,\infty)\). The generalized waves have the uniform past expansion on compact positive-energy intervals
\[
 w_E(Q)=\frac{1}{\sqrt{2\pi\hbar}}
           \left(e^{-iEQ/\hbar}+r_\theta(E)e^{iEQ/\hbar}\right)
                     +O(e^Q),\qquad Q\to-\infty,
 \tag{1}
\]
where the reflection amplitude has modulus one. At the future end \(w_E(Q)=O(e^{-Q/4})\), again uniformly on compact energy intervals. These follow from the normalized Bessel series and Hankel asymptotics. [Scalar-clock reflection](https://github.com/the-omega-institute/trureturing-experiments/blob/69ae92b145f15186668d9f3be41349adca4282ee/experiments/quantum-geometry/radiation-scalar-clock-reflection/README.md) · [Scalar-clock volume moments](https://github.com/the-omega-institute/trureturing-experiments/blob/466dcdb9f544ef32d43df4d3361c28ad39e6c739/experiments/quantum-geometry/radiation-scalar-clock-volume-moments/README.md)

The exact positive-charge time evolution for \(f\in L^2((|p|,\infty),dE)\) is
\[
 \psi_\varphi(Q)=\int w_E(Q)f(E)e^{iJ(E)\varphi/\hbar}\,dE ,
\]
interpreted by the unitary inverse transform. Define the two free comparison packets in the same position Hilbert space,
\[
 c_-(\varphi,Q)=\frac{1}{\sqrt{2\pi\hbar}}\int_{|p|}^{\infty}
       f(E)e^{i[J(E)\varphi-EQ]/\hbar}\,dE,
\qquad
 c_+(\varphi,Q)=\frac{1}{\sqrt{2\pi\hbar}}\int_{|p|}^{\infty}
       r_\theta(E)f(E)e^{i[J(E)\varphi+EQ]/\hbar}\,dE.
\]
By Fourier Plancherel each comparison packet has exactly the norm of \(f\). Their free momentum supports are respectively \(T<-|p|\) and \(T>|p|\), where \(T=-i\hbar\partial_Q\) is the free line momentum.

## Free rescaled position laws

For either free packet, let \(\mu_\varphi\) be its normalized position probability. Under the incoming packet the law of \(Q/\varphi\) converges weakly to the pushforward of \(|f(E)|^2dE\) by \(J'(E)\) as \(|\varphi|\to\infty\). For the outgoing packet the pushforward is by \(-J'(E)\). Both follow by testing with the characteristic multiplier \(e^{isQ/\varphi}\). In the Fourier representation it translates the wave amplitude by a momentum increment of size \(\hbar s/\varphi\). The phase difference tends to \(sJ'(E)\) or \(-sJ'(E)\), respectively, while translations converge strongly on \(L^2\). Initially one can take compact smooth amplitudes supported inside the open continuum, where \(J\) is differentiable, and then use density and the norm-one characteristic operators. The modulus-one reflection multiplier preserves the underlying energy probability.

In particular
\[
 J'(E)=\frac{E}{\sqrt{C_s}\sqrt{E^2-p^2}}
                \ge C_s^{-1/2}>0 .
\]
For every fixed finite \(Q_*\) the incoming free packet therefore has norm tending to zero on \(Q>Q_*\) as \(\varphi\to-\infty\), and on \(Q\le Q_*\) as \(\varphi\to+\infty\). The outgoing packet has the reverse properties. This is a consequence of weak convergence tested on closed half-lines separated from the respective limiting velocity support.

## Strong incoming and outgoing comparison

It suffices first to consider \(f\) supported on a compact interval inside \((|p|,\infty)\). On a fixed left half-line \(Q\le Q_*\), (1), with the bound enlarged on the compact remainder of that half-line if necessary, implies
\[
 |\psi_\varphi(Q)-c_-(\varphi,Q)-c_+(\varphi,Q)|
          \le C e^Q\|f\|_{L^1}.
\]
For each fixed \(Q\) the difference tends to zero as \(|\varphi|\to\infty\). Indeed its integrand is an integrable function supported on the compact energy interval, and a change from \(E\) to \(J(E)\) gives a Fourier transform at scalar-time frequency \(\varphi/\hbar\). Riemann–Lebesgue and dominated convergence give convergence of the difference to zero in \(L^2(Q\le Q_*)\).

On the right half-line the exact packet is bounded uniformly by \(C e^{-Q/4}\|f\|_{L^1}\), using the large-\(z\) estimate and continuity on finite volume intervals. Pointwise convergence to zero is again Riemann–Lebesgue. Thus its norm on \(Q>Q_*\) tends to zero. Combining these two estimates with the free velocity laws of the preceding section yields
\[
 \lim_{\varphi\to-\infty}\|\psi_\varphi-c_-(\varphi)\|_2=0,\qquad
 \lim_{\varphi\to+\infty}\|\psi_\varphi-c_+(\varphi)\|_2=0 . \tag{2}
\]
The same limits hold for all \(L^2\) amplitudes by approximation on increasing compact energy intervals. The three maps in (2) are isometries, so their difference on the approximating error is bounded by twice its norm. These comparisons are complete: every state in the selected scalar-charge sector has a unique incoming free amplitude \(f\) and a unique reflected outgoing amplitude \(r_\theta f\), and conversely every free incoming and outgoing amplitude in the respective supports occurs. The scattering map on energy amplitudes is exactly multiplication by \(r_\theta(E)\).

## Volume probability and moments

Equation (2) transfers the rescaled position limits to exact states because each characteristic multiplier has norm one. For every normalized state in the scalar-charge sector,
\[
 \begin{split}
 \frac{Q(\varphi)}{\varphi}&\ \xrightarrow{\mathrm{law}}\ J'(E),
                           &&\varphi\to-\infty,\\
 \frac{Q(\varphi)}{\varphi}&\ \xrightarrow{\mathrm{law}}\ -J'(E),
                           &&\varphi\to+\infty ,
 \end{split}
\]
where the random energy on the right has distribution \(|f(E)|^2dE\). Here \(Q(\varphi)\) means the spectral measurement of position in the equal-scalar-reading evolved state. Since \(J'(E)\ge C_s^{-1/2}\), these limits imply
\[
           \mathbb P_\varphi(V\ge\epsilon)\longrightarrow0
           \quad\text{as }\varphi\to-\infty
                  \text{ and as }\varphi\to+\infty
           \qquad (\epsilon>0).
\]
For example \(V\ge\epsilon\) is the fixed-position half-line \(Q\ge(2/3)\log(\epsilon/V_*)\), and the limiting velocity support on either end is separated from zero in the required direction.

Thus both scalar-time tails approach zero volume in probability. The intermediate large-volume behavior still depends on the state and the self-adjoint extension. In particular, a compact-band nonzero packet generically has infinite mean volume at each finite scalar reading, by the volume-moment hierarchy. These facts are compatible since convergence in probability does not give convergence of an unbounded moment without uniform integrability. No mean-volume trajectory is used in (2) or its probability consequence.

The limiting laws establish scattering and probabilistic return in the specified homogeneous scalar-clock quantum representation. A spacetime extension through infinite volume and equivalence with another clock ordering remain open.

## Uniform volume probability and the cutoff tail

The compact-energy Hankel estimate also gives a uniform-in-reading bound. With \(f\) supported on a compact interval \(I\subset(|p|,\infty)\), the bound \(|w_E(Q)|\le C_I e^{-Q/4}\) on a sufficiently large right half-line gives
\[
 \sup_{\varphi\in\mathbb R}\mathbb P_\varphi(V\ge v)
       \le C'_I v^{-1/3}\|f\|_2^2\qquad(v\ge v_I).
\]
Here Cauchy–Schwarz in \(E\) and integration in \(Q\) supply a finite constant depending on \(I\) and the fixed model. For arbitrary normalized \(f\), approximate it in norm by such compact-band amplitudes. The norm of their evolved difference is independent of \(\varphi\); the difference between their projected norms is at most this error. It follows that
\[
    \lim_{v\to\infty}\sup_{\varphi\in\mathbb R}
                  \mathbb P_\varphi(V\ge v)=0 .
\]
Every positive-charge state therefore admits a bounded upper volume quantile uniformly over the entire scalar-time evolution. For fixed \(v>0\), the probability \(\mathbb P_\varphi(V\ge v)\) is continuous in \(\varphi\) by strong continuity, and it tends to zero at both ends by (2). Its supremum is attained whenever that supremum is positive.

For compact-band states the leading coefficient of the volume-moment expansion determines the large-volume probability more precisely. Write \(c_V=V_*\hbar^3/(8D^{3/2})\) and \(C_0(\varphi)=\int_I A(E)f(E)e^{iJ(E)\varphi/\hbar}\,dE\), using the same asymptotic amplitude \(A\) as in the moment analysis. For \(v=c_V Z^3\) and \(Z\to\infty\),
\[
 \mathbb P_\varphi(V\ge v)
       =4c_V^{1/3}|C_0(\varphi)|^2 v^{-1/3}+O(v^{-2/3}).
\]
The expansion is uniform in real \(\varphi\): the leading coefficient and remainder of the first Hankel expansion are bounded using the compact energy interval and \(\|f\|_1\), and the scalar-time factor has modulus one. The integral of the squared leading oscillation over \(z\ge Z\), with measure \(2dz/z\), differs from its mean contribution \(4|C_0|^2/Z\) by \(O(Z^{-2})\), by integration by parts. The squared-amplitude remainder contributes at the same smaller order. Since \(C_0\) is continuous, tends to zero at time infinity, and is nonzero at some reading for every nonzero compact-band \(f\), the coefficient of the maximal tail probability is strictly positive:
\[
 \lim_{v\to\infty}v^{1/3}\sup_{\varphi\in\mathbb R}
          \mathbb P_\varphi(V\ge v)
       =4c_V^{1/3}\max_{\varphi\in\mathbb R}|C_0(\varphi)|^2 .
\]
This supplies a uniform probability description even where an unbounded volume moment fails.

## Replay

The companion checks pinned scalar-clock reflection and moment analysis, the dispersion velocities, normalized free comparison phase and the Fourier multipliers for finite compact-band diagnostics and the leading tail coefficient. The isometric scattering comparison itself follows from the norm proof above.

~~~sh
python3 -B ch39-radiation-scalar-clock-scattering.py
~~~
