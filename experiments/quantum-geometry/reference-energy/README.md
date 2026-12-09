# Energy-constrained locality for a massive torus reference

For fixed smooth metric-spacelike windows on the curved LRS torus, the free relative curl commutator has matrix elements of order \(1/M\) on fixed particle-number sectors with bounded expected reference kinetic energy. The rate is sharp even between states with field and reference momenta individually zero. The model uses the positive-energy test reference on the prescribed geometry with the joint translation constraint. [Relativistic reference model](https://github.com/the-omega-institute/trureturing-experiments/tree/335550e6965add047ad2b296c52e8fecce32fa82/experiments/quantum-geometry/relativistic-reference) · [Research issue #1821](https://github.com/the-omega-institute/trureturing-experiments/issues/1821)

## Exact split by signed momentum transfer

Use a compact interior proper-time interval and \(G(t)=\operatorname{diag}(s,s,s^{-4})\) with \(s=1+\varepsilon t>0\). Write \(H_M(t,p)=\sqrt{M^2+p^{\mathsf T}G(t)p}\), \(I_t(p)=\int_{t_0}^t H_M(u,p)\,du\), and \(C_G=\sup_u\|G(u)\|\). After identifying the translation-invariant space with the field Fock space, a term \(A_k(t)\) transferring field momentum by \(k\) is dressed as
\[
 A_{M,k}(t)=A_k(t)e^{i\Delta_k I_t(P)},\qquad
 \Delta_k I_t(p)=I_t(p+k)-I_t(p).
\]
Here \(A(t)\) and \(B(t')\) are the bare local curl fields smeared with the spatial tests at their indicated times. Signed transfers collect both creation and annihilation terms. For each group let \(h_k(A,t)\) be the sum of absolute coefficients. All its spatial transfer moments are summable uniformly in time because the tests are smooth and the mode amplitudes are polynomially bounded. The finite-particle sectors support the absolutely convergent sums and their products.

With all momentum multipliers to the right, the products have phases
\[
 \Phi_{AB}=\Delta_k I_t(p+\ell)+\Delta_\ell I_{t'}(p),\qquad
 \Phi_{BA}=\Delta_\ell I_{t'}(p+k)+\Delta_k I_t(p).
\]
Thus the exact commutator is the sum of \(A_k(t) B_\ell(t')(e^{i\Phi_{AB}}-e^{i\Phi_{BA}})\) and \([A_k(t),B_\ell(t')]e^{i\Phi_{BA}}\). The first phase difference is \(\Delta_k\Delta_\ell(I_t-I_{t'})(p)\). The Hessian of \(H_M\) satisfies \(0\le\nabla_p^2 H_M(t,p)\le G(t)/M\). Integrating the Hessian over the transfer parallelogram bounds this first phase difference by \(C_G|t-t'||k||\ell|/M\) for every incoming \(p\).

The bare commutator is scalar and supported on pairs with \(\ell=-k\). There \(\Phi_{BA}=\Delta_k(I_t-I_{t'})(p)\). Write
\[
 d_q(t)=\int_{t_0}^t\frac{G(u)q}{\sqrt{1+q^{\mathsf T}G(u)q}}\,du.
\]
Replacing the scalar phase by \(k\cdot(d_{p/M}(t)-d_{p/M}(t'))\) incurs an error at most \(C_G|t-t'||k|^2/(2M)\) by the same Hessian bound. For fixed \(q\), the resulting scalar is the bare commutator of the tests shifted at each time by the displacement of the reference with momentum \(-Mq\). In the convention \(U_f(a)=e^{-ia\cdot P}\), its spatial test is \(f_q(t,x)=f(t,x+d_q(t))\), with support shifted by \(-d_q(t)\). Denote its integrated commutator by \(iE_q(f,g)\).

For \(Q_N\) the projection onto at most \(N\) particles, these formulas give
\[
 [A_M(f),B_M(g)]=iE_{P/M}(f,g)+R_M,\qquad
 \|R_M Q_N\|\le C_N(f,g)/M.
\]
For example take \(b_N=\sqrt{N+1}+\sqrt N\) and \(L_1(A,t)=\sum_k |k|h_k(A,t)\). The two fields pass through sectors \(Q_N,Q_{N+1},Q_{N+2}\), and \(\|A_k B_\ell Q_N\|\le b_{N+1}b_N h_k(A,t)h_\ell(B,t')\). The scalar commutator is bounded by \(2h_k(A,t)h_\ell(B,t')\) on the opposite-transfer pairs. Integrating \(C_G|t-t'|(b_{N+1}b_N+1)L_1(A,t)L_1(B,t')\) bounds both remainders, using \(|e^{i\theta}-e^{i\varphi}|\le|\theta-\varphi|\). The sum of the zeroth transfer moments bounds \(B=\sup_q|E_q(f,g)|\). No spatial momentum moments of the input state enter these bounds.

## The kinetic-energy form controls the tail

Fix compact test supports with a positive buffer inside the metric-spacelike region of the product spacetime. Uniformly on the interval, \(|d_q(t)|\le C_G|t-t_0||q|\). Hence there is a fixed \(\delta>0\) for which the shifted supports are still metric-spacelike when \(|q|\le\delta\). The local curl causal kernel gives \(E_q(f,g)=0\) there.

Take the energy at an interior slice \(t_*\) and subtract the rest energy,
\[
 K_M(P)=\sqrt{M^2+P^{\mathsf T}G(t_*)P}-M.
\]
If \(|P|>\delta M\), then \(K_M(P)\ge M e_\delta\) with
\[
 e_\delta=\sqrt{1+\lambda_{\min}(G(t_*))\delta^2}-1>0.
\]
For any \(\psi,\phi\in Q_N\operatorname{Dom}(K_M^{1/2})\) the diagonal multiplier \(E_{P/M}\) is supported on this high-momentum projection on both sides. Applying Cauchy–Schwarz there yields
\[
 |\langle\psi,[A_M(f),B_M(g)]\phi\rangle|
 \le \frac{1}{M}
 \left(C_N(f,g)\|\psi\|\|\phi\|+
       \frac{B}{e_\delta}\|K_M^{1/2}\psi\|\,\|K_M^{1/2}\phi\|\right).
\]
The constant \(e_\delta\) depends on the fixed support buffer and the time interval. In particular a mass-independent kinetic-energy budget gives uniform convergence of these matrix elements on the chosen particle-number sector. The estimate is on forms. The unrestricted norm can retain the nonzero drift of states with momentum of order \(M\).

## Sharpness with zero reference kinetic energy

Choose a nonaxial mode \(k=(1,0,0)\) on the \(2\pi\)-period torus. Choose a real even nonnegative spatial bump \(f\) supported in \(|x|<\pi/4\), constant in \(y,z\), and take \(g(x)=f(x-\pi)\). Both Fourier coefficients at \(\pm k\) are nonzero, and translation multiplies them by \(-1\) for \(g\). Positive nonaxial curl covariance allows the selection of an oscillator with nonzero creation amplitude at each of \(k\) and \(-k\). Write \(a_\pm(t)\) and \(b_\pm(t')\) for those coefficients of the corresponding bare readouts. Take the ket to be the vacuum and the bra to be the two-particle state with one excitation of each oscillator. Both have \(P=0\) and \(K_M=0\).

Write \(u(t)=I_t(k)-I_t(0)=I_t(-k)-I_t(0)\). Both assignments of opposite transfers to the two operators have the same phase, by evenness of \(H_M\). Their exact unequal-time matrix element is
\[
 -2i\sin(u(t)-u(t'))\bigl(a_+(t)b_-(t')+a_-(t)b_+(t')\bigr).
\]
At \((t_0,t_0)\) the coefficient in parentheses is \(-2a_+(t_0)a_-(t_0)\ne0\). Choose two short, ordered, nonnegative real smooth time windows near \(t_0\) with \(t>t'\). The corresponding spacetime supports remain metric-spacelike. On these windows the coefficient remains in one complex sector of opening less than \(\pi\). At fixed \(k\), \(M\) times the sine prefactor tends uniformly to \(-i\int_{t'}^t k^{\mathsf T}G(u)k\,du\). Integrating against the time weights gives a nonzero leading matrix element because the integral is strictly positive before multiplication by \(-i\). Hence the \(1/M\) form bound cannot improve in general, even with zero energy budget and \(N=2\).

## Replay

Run the standard-library script with Python 3 from this directory.

    python3 -B ch39-reference-energy.py

The replay integrates the signed-transfer formulas on an anisotropic slab and checks the two Hessian bounds for low momentum, momentum of order \(M\), and higher momentum. It checks the energy-form cutoff and the zero-momentum opposite-transfer phase coefficient against a rational integral. The free-field support and the fixed smooth-window sharpness follow from the proof above.
