# Virtual TT exchange from a staggered quantum time step

For a prescribed staggered scalar–graviton kick, the two one-graviton paths in a free phase block combine to give the inverse staggered transverse-traceless (TT) wave symbol. With one real unit TT oscillator retained, two period-four spatial examples give order-\(\kappa^2\) effective Hamiltonian entries \(-1/(32\sqrt3)\) and \(-1/[36\sqrt3(1+\sqrt3)]\) per unit time. [Research issue #1450](https://github.com/the-omega-institute/trureturing-experiments/issues/1450)

## Second order in a free phase block

Take \(U_\kappa=U_0\exp(-i\kappa\tau V)\) with a finite Hermitian occupation truncation and time step \(\tau\). Let \(U_0\) have eigenvalues \(z_\beta=e^{-i\epsilon_\beta}\) and corresponding projectors \(P_\beta\), where each projector includes the entire block for its phase modulo \(2\pi\). Fix \(P=P_\epsilon\) with \(z=e^{-i\epsilon}\), and assume \(PVP=0\). Put \(Q=I-P\). Eliminating the \(Q\) component of an eigenvector with eigenvalue \(\zeta\) yields the effective operator
\[
 P U_\kappa P+P U_\kappa Q(\zeta-Q U_\kappa Q)^{-1}Q U_\kappa P .
\]
The resolvent exists near \(z\) for sufficiently small \(\kappa\). At order two its leading value suffices because both off-diagonal factors start at order one. The direct term in the kick contributes \(-\tau^2 PV^2P/2\) after dividing the effective operator by \(z\). The resolvent term contributes \(-\tau^2\sum_{\beta\ne\epsilon} z_\beta PVP_\beta VP/(z-z_\beta)\). Together the second-order coefficient is
\[
 -\frac{\tau^2}{2}\sum_{\beta\ne\epsilon}
 \frac{1+e^{-i(\epsilon_\beta-\epsilon)}}{1-e^{-i(\epsilon_\beta-\epsilon)}}\,PVP_\beta VP.
\]
The ratio is \(-i\cot((\epsilon_\beta-\epsilon)/2)\). With effective phase \(\epsilon P+\kappa^2 H^{(2)}_{\rm step}\), the Hermitian coefficient of \(\kappa^2\) is therefore
\[
 H^{(2)}_{\rm step}=-\frac{\tau^2}{2}\sum_{\beta\ne\epsilon}
 \cot\bigl((\epsilon_\beta-\epsilon)/2\bigr)\,PVP_\beta VP,\qquad
 H^{(2)}_{\rm time}=H^{(2)}_{\rm step}/\tau .
\]
The finite-truncation calculation uses all states reached in one application of \(V\) from the external states. A total occupation cutoff of at least five retains these states for the two-scalar examples. The results below give matrix entries of a degenerate phase block.

## The two orderings and the TT inverse

Use the counting-average spatial inner product and define \(V=\langle h,T'[\phi]\rangle/2\) with the prescribed normal-ordered staggered scalar cubic. Quantize each nonzero spatial massless mode with time phase \(\theta\in(0,\pi)\) and oscillator amplitude \(|A_\theta|^2=\tau/(2\sin\theta)\). This normalization sets the discrete Wronskian \((2\sin\theta/\tau)|A_\theta|^2\) to one. At strict CFL, a resonance of a cubic monomial would give a real massless triad with nonzero inputs and output. The strict triad identity rules this out once zero modes are omitted, so \(PVP=0\) for the retained normal-ordered cubic. [Staggered Ward coupling](../offshell-staggered-ward/README.md) · [Strict-CFL massless triads](../scalar-spin2-cfl/README.md)

For the transfer \(p\to q,\ r\to s\), write \(k=p-q=s-r\) modulo the spatial periods and \(\Omega=\theta_p-\theta_q=\theta_s-\theta_r\). The two orderings start by creating a graviton and transferring one of the scalars. Their phase gaps are \(\theta_k-\Omega\) and \(\theta_k+\Omega\). Use TT bases with matching staggered phases at the two vertices. Write \(g_1,g_2\) for the two scalar vertices contracted against the unit TT polarization, including the scalar oscillator factors. The graviton amplitude is a common additional factor at each vertex. For distinct scalar legs the two scalar orderings inside \(T'\) cancel the factor \(1/2\) in the vertex. In the two retained-oscillator examples each intermediate matrix-element product is \(|A_{\theta_k}|^2 g_1g_2\).

Off resonance the sum of weights is
\[
 \cot\frac{\theta_k-\Omega}{2}+\cot\frac{\theta_k+\Omega}{2}
 =\frac{2\sin\theta_k}{\cos\Omega-\cos\theta_k}.
\]
Indeed the sum has numerator \(\sin\theta_k\) over the product of the two half-angle sines. The free graviton dispersion gives
\[
 R^2=-\frac{4\sin^2(\Omega/2)}{\tau^2}+
       \sum_j\frac{4\sin^2(k_j/2)}{a_j^2}
     =\frac{2(\cos\Omega-\cos\theta_k)}{\tau^2}.
\]
Multiplying the cotangent sum by the graviton normalization and by \(-\tau/2\) gives the effective entry \(-g_1g_2/R^2\). The same coefficient follows from algebraic elimination of the retained quadratic TT variable with symbol \(R^2\). Eliminating it gives \(-\kappa^2 J_{\rm TT}R^{-2}J_{\rm TT}/2\) in quadratic-form notation, and the product of the two distinct polarized scalar vertices occurs twice. This comparison uses the TT projection of the inverse. The full tensor exchange also includes the metric constraint sectors, and the zero Fourier mode has a separate charge constraint. A separately supplied order-two contact interaction can contribute to the same phase-block entry. [Projected tensor exchange and contact terms](../staggered-scalar-exchange/README.md) · [Constant-lapse constraint](../strict-lapse-obstruction/README.md)

## Period-four spatial examples

Use four cells in each spatial direction, \(\tau=1\) and \(a_j=2\). The CFL sum is \(3/4\). Time is advanced by the step \(U_\kappa\). Take the normalized two-boson states \(|p,r;0\rangle\) and \(|q,s;0\rangle\), with spatial angles
\[
 p=(\pi,0,0),\quad q=(0,\pi,0),\quad r=(\pi,0,\pi),\quad s=(0,\pi,\pi).
\]
Their common free phase is \(5\pi/6\). The scalar phases are \(\theta_p=\theta_q=\pi/3\) and \(\theta_r=\theta_s=\pi/2\). All four scalar momenta are distinct, so the contributing Fock occupation factors are one.

For a number transfer \(m\to n\) with unwrapped spatial angles \(m,n\), the spatial point-split factor is \(B_j=\sin((m_j+n_j)/2)/a_j\). The stress contracted with a unit TT polarization is \(B^{\mathsf T} E B\). Transversality and trace-freeness remove the double-difference improvement, and the scalar modes are on shell so the Ward trace correction vanishes. [Staggered point-split kernel and phase convention](../staggered-point-split-source/README.md)

### Static transfer

Retain one polarization at \(k=(\pi,-\pi,0)\), with
\[
 E=\frac1{\sqrt8}
 \begin{pmatrix}1&1&0\\1&1&0\\0&0&-2\end{pmatrix}.
\]
It is trace-free and transverse to the spatial symbol \((1,-1,0)\). The momentum is self-inverse on the box and this polarization has real cell amplitudes. Both \(p\to q\) and \(r\to s\) give \(B=(1,1,0)/2\) and \(B^{\mathsf T}EB=1/\sqrt8\). The two intermediate states are \(|q,r;1_k\rangle\) and \(|p,s;1_k\rangle\), both with gap \(\theta_k=\pi/2\). The other transfer pairing requires a momentum with nonzero \(z\) component. Pair annihilation and creation reaching the specified external states would require \(p+r=q+s=(0,0,\pi)\) modulo \(2\pi\), which is a different mode.

Here \(\Omega=0,\ R^2=2\). The scalar oscillator products at the two vertices are \(1/\sqrt3\) and \(1/2\), giving \(g_1g_2=1/(16\sqrt3)\). Thus the static contribution is \(-1/(32\sqrt3)\).

### Nonstatic transfer

Retain instead one real oscillator at \(k'=(\pi,-\pi,-\pi)\). The transfers \(p\to s\) and \(r\to q\) are opposite modulo reciprocal shifts. For the first unwrapped transfer the spatial symbol is \((1,-1,-1)\). Let \(a=(1,1,0)\), \(b=(1,-1,2)\), and take
\[
 E_1=\frac{aa^{\mathsf T}/2-bb^{\mathsf T}/6}{\sqrt2}.
\]
The second unwrapped transfer is \((\pi,-\pi,+\pi)\). On component \(ij\), a reciprocal shift in \(z\) multiplies the half-grid phase by \((-1)^{\mathbf1_{i=z}+\mathbf1_{j=z}}\). The same real oscillator in the second vertex convention therefore has \(E_2=J E_1 J\) for \(J=\operatorname{diag}(1,1,-1)\). This gives transversality to the second spatial symbol \((1,-1,+1)\). At both vertices \(B=(1,1,1)/2\) and \(B^{\mathsf T}E_i B=1/(3\sqrt2)\).

The intermediate states are \(|r,s;1_{k'}\rangle\) and \(|p,q;1_{k'}\rangle\). The momentum restriction again excludes the other number-transfer pairing and the pair terms. The graviton phase is \(2\pi/3\), the transfer is \(\Omega=-\pi/6\), and the two phase gaps are \(5\pi/6\) and \(\pi/2\). Their cotangent weights sum to \(3-\sqrt3\). The four external scalar amplitudes again multiply to \(1/(2\sqrt3)\), so \(g_1g_2=1/(36\sqrt3)\). With \(R^2=1+\sqrt3\), the nonstatic contribution is \(-1/[36\sqrt3(1+\sqrt3)]\).

## Exact replay

The standard-library replay enumerates the momentum-allowed normal-ordered scalar monomials at each retained graviton momentum and joins the one-vertex Fock states from both external states. It verifies the two paths in each example, their occupation factors, the TT contractions with alias phases, and equality of the cotangent and TT inverse coefficients using exact rational and quadratic-surd arithmetic.

~~~sh
python3 experiments/quantum-geometry/staggered-virtual-tt/ch39-staggered-virtual-tt.py
~~~
