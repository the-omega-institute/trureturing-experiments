# Simultaneous spectral-floor bounds for radiation growth readings

Work at a fixed finite positive late-volume ratio \(r\) in the radial Fock representation of the prescribed radiation response. The one-particle space is \(\mathcal H=L^2((0,\infty),d\nu)\), with \(d\nu(k)=ck^2\,dk\), and the dispersion is multiplication by \(k\). For two real nonzero nonnegative compact switch profiles \(\phi_j\), use \(\beta_j=4b_0\int\phi_j\) and \(v_j=\sqrt{2}\,\overline{\widehat\phi_j}/(r\beta_jk)\). The transform convention is \(\widehat\phi(k)=\int e^{-ikt}\phi(t)\,dt\). For the centered growth reading \(Q_j\), the nonnegative operator
\[
 K_j=\frac{Q_j+E_j}{r\beta_j}=W(-v_j)d\Gamma(k)W(v_j),
 \qquad E_j=\int r\beta_jk|v_j|^2\,d\nu
\]
is the energy above its spectral floor in common units. Its zero eigenspace is the coherent ground ray \(W(-v_j)\Omega\). Denote by \(\Delta v=v_2-v_1\) the difference and by \(\delta^2=\|\sqrt{k}\Delta v\|^2\) its weighted norm. Write \(h=\sqrt2(\phi_2/\beta_2-\phi_1/\beta_1)\), so \(\Delta v=\overline{\widehat h}/(rk)\). [Radial Fock representation](https://github.com/the-omega-institute/trureturing-experiments/blob/b2f9977b71284aba6713b4197c6811c67d1a84ab/experiments/quantum-geometry/radiation-fock-order-contrast/README.md)

## Exact region of mean excesses

The possible finite expectations \(a=\langle K_1\rangle\), \(b=\langle K_2\rangle\) in a common normal state are exactly the nonnegative pairs satisfying
\[
 |\sqrt a-\sqrt b|\le\delta\le\sqrt a+\sqrt b .
 \tag{1}
\]
For a normalized vector \(\Psi\), the form of \(K_j\) is the squared norm of
\[
 k\longmapsto \sqrt{k}\,[a(k)\Psi+v_j(k)\Psi]
\]
in \(L^2(d\nu;\Gamma_s(\mathcal H))\). In this formula \(a(k)\Psi\) is the annihilation field, whose \(n\)-particle component is \(\sqrt{n+1}\Psi_{n+1}(k,\cdot)\). Its weighted norm is the quadratic form of \(d\Gamma(k)\) by symmetry of each component. Weyl translation adds \(v_j(k)\Psi\) after removing the common unitary \(W(v_j)\) from the norm. This identity follows on exponential vectors from the annihilation eigenvector property and extends in the form norm. Finite linear combinations of exponential vectors with one-particle labels in the form domain of \(k\) give a core, by differentiation in each finite particle sector. As \(\sqrt{k}v_j\in\mathcal H\), the displacement preserves that form domain. The two form vectors differ by \(\sqrt{k}\Delta v(k)\Psi\), of norm \(\delta\). The triangle and reverse triangle inequalities give (1). For a mixed normal state the same argument acts on a purification with an extra tensor factor.

For sufficiency, coherent displacement \(f\in\mathcal H\) gives the squared distances from \(\sqrt{k}f\) to the centers \(-\sqrt{k}v_1\), \(-\sqrt{k}v_2\). If \(\delta>0\), the real span of their difference and an orthogonal direction, both in \(\operatorname{Ran}\sqrt{k}\), realizes the triangle with sides \(\sqrt a,\sqrt b,\delta\). Multiplying the center difference by \(i\) gives one such real-orthogonal direction in the same range. When \(\delta=0\) the two distances coincide and any common value is realized by scaling a direction in the same range. All pairs in (1) are therefore realized by pure coherent states.

For \(0<\theta<1\), completing the square in these form vectors gives
\[
 \theta K_1+(1-\theta)K_2
 = W(-v_\theta)d\Gamma(k)W(v_\theta)+\theta(1-\theta)\delta^2 I,
 \qquad v_\theta=\theta v_1+(1-\theta)v_2 ,
\]
as a quadratic form. Thus the sharp minimum of the weighted excesses is \(\theta(1-\theta)\delta^2\), attained only by the coherent ground ray at \(-v_\theta\). The common minimum of \(\max(a,b)\) is \(\delta^2/4\), attained only at the midpoint coherent ray. Since \(\delta^2=c r^{-2}\int_0^\infty k|\widehat h(k)|^2\,dk\), this energy cost is strictly positive for distinct normalized switches and scales exactly as \(r^{-2}\) in the common units.

## Sharp confidence near the two floors

Let \(P_j(\varepsilon)=\mathbf1_{[0,\varepsilon]}(K_j)\) at a common threshold \(\varepsilon>0\). Split the Fock space at the one-particle momentum \(k=\varepsilon\). Any nonvacuum vector from \(k>\varepsilon\) has spectral support above \(\varepsilon\) for the positive dispersion. After Weyl translation, each \(P_j\) is the product of a displaced soft spectral projection and the projection onto its corresponding hard coherent ground state. Put \(q_\varepsilon=\|\mathbf1_{k\le\varepsilon}\Delta v\|^2\). The hard ground overlap gives an exact factor \(e^{-(\|\Delta v\|^2-q_\varepsilon)/2}\) in \(\|P_1P_2\|\), while the soft factor is at most one. The overlap of the two full ground rays also gives the bound
\[
 e^{-\|\Delta v\|^2/2}\le\|P_1(\varepsilon)P_2(\varepsilon)\|
             \le e^{-(\|\Delta v\|^2-q_\varepsilon)/2}.
 \tag{2}
\]

The soft factor has sharper bounds in terms of
\[
 q=q_\varepsilon,\qquad q_+=q_\varepsilon-q_{\varepsilon/2},\qquad
 C(q)=\exp[\operatorname{arsinh}(q/2)-q/2].
\]
For the lower bound, retain the vacuum and all one-particle states in the soft space. Each has energy at most \(\varepsilon\). The overlap between this subspace and its Weyl translate by a vector of squared norm \(q\) is \(C(q)\). In the displacement direction the overlap matrix on vacuum and one particle is
\[
 e^{-q/2}\begin{pmatrix}1&-\sqrt q\\\sqrt q&1-q\end{pmatrix}.
\]
Every perpendicular one-particle direction contributes a scalar block \(e^{-q/2}\). Before the exponential factor, the two-dimensional block has determinant one and squared singular values summing to \(2+q^2\). Its largest singular value is \(\exp[\operatorname{arsinh}(q/2)]\), which proves the overlap formula. For the upper bound, split the soft space again at \(\varepsilon/2\) and ignore all energy below that split. At most one particle with \(\varepsilon/2<k\le\varepsilon\) fits the original energy threshold. Relaxing both soft projections to that one-particle restriction gives overlap \(C(q_+)\). The product norm of two orthogonal projections is the supremum of the absolute overlaps between unit vectors in their ranges, so these subspace restrictions and relaxations give
\[
 \frac{q_+}{2}-\operatorname{arsinh}(q_+/2)
 \ \le\ 
 -\log\|P_1(\varepsilon)P_2(\varepsilon)\|
       -\frac{\|\Delta v\|^2-q_\varepsilon}{2}
 \ \le\
 \frac{q_\varepsilon}{2}-\operatorname{arsinh}(q_\varepsilon/2).
 \tag{3}
\]
If \(h\ne0\), its zeroth moment vanishes by the normalization of the two profiles. There is a first nonzero moment \(\mu_m=\int t^m h(t)\,dt\) at some \(m\ge1\), since its Fourier transform is entire and nonzero. Taylor expansion at zero gives
\[
 q_\varepsilon
 =\frac{c}{r^2}\int_0^\varepsilon|\widehat h(k)|^2\,dk
 \sim\frac{c\mu_m^2}{r^2(2m+1)(m!)^2}\,\varepsilon^{2m+1}.
 \tag{4}
\]
Since \(q_+/q_\varepsilon\to 1-2^{-(2m+1)}\) and \(q/2-\operatorname{arsinh}(q/2)=q^3/48+O(q^5)\), the loss from the soft factor in (3) is of exact order \(q_\varepsilon^3\). Its normalized lower and upper bounds tend to \((1-2^{-(2m+1)})^3/48\) and \(1/48\), respectively. Thus the leading logarithmic correction to the full ground overlap is \(q_\varepsilon/2\). For example, translated copies of one normalized profile have \(m=1\), whereas two different centered even profiles with different second moments have \(m=2\).

For any threshold, the supremum of the smaller of the two state probabilities \(\langle P_j\rangle\) is \((1+\|P_1P_2\|)/2\). The upper bound follows from \(\|P_1+P_2\|=1+\|P_1P_2\|\). For a matching lower bound take unit vectors \(u_j\in\operatorname{Ran}P_j\) whose real overlap approaches \(\|P_1P_2\|\). Their normalized sum has each projection probability at least \((1+\langle u_1,u_2\rangle)/2\) by its overlap with \(u_j\). At zero threshold the optimizing state is the phase-aligned sum of the two coherent ground states. The limiting common confidence is therefore \((1+e^{-\|\Delta v\|^2/2})/2\), with its leading threshold correction from (3)–(4). All probabilities here are for choosing either of the two readings on the same state preparation. [Projection probability bound, Miyadera and Imai](https://arxiv.org/abs/0707.4450)

## Replay

The companion checks finite-dimensional coherent realizations of the full mean region, the minimum of positive weighted means and the projection probabilities at zero threshold. It also evaluates soft momentum integrals for profiles whose first nonzero moments occur at orders one and two. A finite soft Fock matrix checks how the one-particle sector changes the approach of the projection norm to its limiting value. The analytic proof covers the continuous momenta and unrestricted particle numbers.

~~~sh
python3 -B ch39-radiation-fock-floor-compatibility.py
~~~
