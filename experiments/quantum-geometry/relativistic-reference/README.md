# Relativistic reference recoil on the curved LRS torus

A free massive position reference on the curved LRS torus has a timelike classical velocity at every momentum. The relative curl algebra with this reference still has a nonzero commutator for suitable metric-spacelike test windows at each finite mass. At large mass, bounded momentum recovers the bare local field, while states with momentum of order the mass see a finite spatial shift. That shift can move a pair of originally metric-spacelike windows onto an acoustic propagation relation. [Curved local curl sector](https://github.com/the-omega-institute/trureturing-experiments/pull/1788) · [Coordinate kinetic reference](https://github.com/the-omega-institute/trureturing-experiments/issues/1810) · [Coordinate heavy-mass limit](https://github.com/the-omega-institute/trureturing-experiments/issues/1812)

## Positive-energy reference on a fixed background

Take \(g=-dt^2+\gamma_{ij}(t)dx^i dx^j\), with \(G(t)=\gamma(t)^{-1}=\operatorname{diag}(s,s,s^{-4})\) and \(s=1+\varepsilon t>0\). Work on a compact interior time interval. An independent massive test particle with action \(-M\int\sqrt{1-\dot x^{\mathsf T}\gamma\dot x}\,dt\) has canonical Hamiltonian
\[
H_M(t,p)=\sqrt{M^2+p^{\mathsf T}G(t)p},\qquad M>0.
\]
Quantize its spatial momentum on the marked torus and use the positive square root. This is a prescribed test reference on the homogeneous geometry. The field is the free linear curl sector of the finite mediator model with distinct speeds \(0<c_A,c_X<1\). The constraint here is the total spatial translation constraint of the reference and that field.

With normalized Haar measure on the reference torus, the invariant-space identification is \(\psi\mapsto[a\mapsto U_f(a)\psi]\), where \(U_f(a)=e^{-ia\cdot P}\). It sends the reference momentum to \(-P\), with \(P\) the field momentum. Consequently the reference energy on this space is \(H_M(t,P)\). Its values at distinct times commute. Put
\[
I_M(t,p)=\int_{t_0}^t H_M(u,p)\,du,\qquad
A_M(t)=\operatorname{Ad}e^{iI_M(t,P)} A(t),\qquad A(t)=j(t,f).
\]
The field \(j\) is one normalized local curl component and \(A(t)\) denotes its bare Heisenberg readout. This formula uses the given translation-covariant field on its Fock space and the separate recoil unitary. The conjugation needs only the field translations and the time-dependent reference momentum multiplier.

## Every finite mass has a spacelike witness

Let \(A(t)=j(t,f)\) and \(B(t')=j(t',g)\) have smooth spatial tests. Write \(a_k(t)=\langle1_k|A(t)|0\rangle\) and \(b_k(t')=\langle1_k|B(t')|0\rangle\) for the same chosen oscillator of nonzero horizontal momentum \(k\). Define
\[
u(t)=I_M(t,k)-I_M(t,0),\qquad
v(t)=I_M(t,2k)-I_M(t,k),\qquad
\chi_M(t)=v(t)-u(t).
\]
A creation operator taking momentum \(p\) to \(p+k\) acquires the factor \(e^{i(I_M(t,p+k)-I_M(t,p))}\). Thus the exact vacuum-to-two-quanta matrix element is
\[
\langle2_k|[A_M(t),B_M(t')]|0\rangle
=\sqrt2\,a_k(t)b_k(t')\,e^{i(u(t)+u(t'))}
            \big(e^{i\chi_M(t)}-e^{i\chi_M(t')}\big).
\]
The derivation uses the three consecutive total momenta \(0,k,2k\). At \(t'=t_0\) the two products have factors \(e^{iv(t)}\) and \(e^{iu(t)}\), respectively.

For all positive \(M\), \(p\mapsto H_M(t,p)\) is strictly convex, so \(\dot\chi_M(t)>0\). The triangle inequality applied to the Euclidean vectors \((M,G(t)^{1/2}p)\) gives \(0\le H_M(t,(n+1)k)-H_M(t,nk)\le |k|_{G(t)}\) for \(n=0,1\). As a result
\[
0<\dot\chi_M(t)\le |k|_{G(t)},\qquad
  0\le \dot u(t),\dot v(t)\le |k|_{G(t)} .
\]
These bounds give near-coincidence witnesses uniformly in the choice of mass. On the \(2\pi\)-period torus choose a real nonnegative even bump in \(x\), supported in \(|x|<\pi/4\), constant in \(y,z\). Take \(g(x)=f(x-\pi)\) and \(k=(1,0,0)\). The Fourier coefficient of \(f\) at \(k\) is nonzero because \(\cos x>0\) on the support. The corresponding coefficient of \(g\) differs by a sign. A canonical mode of the chosen curl has a nonzero creation row at \(t_0\) by the positive nonaxial covariance of that component. Choose an oscillator with a nonzero entry in that row. Continuity makes \(a_k(t)b_k(t')\) nonzero on time windows close to \(t_0\). The disjoint spatial supports have a positive torus gap and remain metric-spacelike for short time separations.

The same smooth spacetime smears can be chosen for all \(M>0\). Choose short ordered windows with \(t>t'\). The matrix element is \(2\sqrt2 i\,a_k(t)b_k(t')\sin((\chi_M(t)-\chi_M(t'))/2)\) times the phase \(e^{i(u(t)+v(t)+u(t')+v(t'))/2}\). The sine is strictly positive for sufficiently short windows. The phase approaches one uniformly in \(M\) as the windows approach \(t_0\), by the increment bound. The ratio \(a_k(t)b_k(t')/(a_k(t_0)b_k(t_0))\) also approaches one, by smooth field-mode evolution. Integrating against fixed nonnegative real smooth time weights in those windows preserves a strictly positive real part after division by \(i a_k(t_0)b_k(t_0)\). The unmodified local curl commutator vanishes on the original windows. At fixed \(k,t,t'\) the recoil element is of order \(M^{-1}\) at large \(M\), with leading factor \(i\sqrt2 a_k(t)b_k(t') \int_{t'}^t |k|_{G(u)}^2\,du/M\), from the Taylor expansion of the exact energy.

## Heavy mass and momentum bands

For a fixed rescaled momentum \(q\in\mathbb R^3\), the limiting displacement is
\[
d_q(t)=\int_{t_0}^t\frac{G(u)q}{\sqrt{1+q^{\mathsf T}G(u)q}}\,du .
\]
The effective readout is \(A^q(t)=\operatorname{Ad}e^{id_q(t)\cdot P} A(t)\). In the convention \(U_f(a)j(t,x)U_f(a)^*=j(t,x+a)\), its spatial test is \(f(x+d_q(t))\) and its support moves by \(-d_q(t)\). With reference momentum \(-Mq\), this is the displacement of the reference trajectory itself. Its instantaneous speed is strictly submetric because
\[
|\dot d_q(t)|_{\gamma(t)}^2=\frac{q^{\mathsf T}G(t)q}{1+q^{\mathsf T}G(t)q}<1 .
\]

The momentum Hessian is
\[
\nabla_p^2 H_M(t,p)=\frac{G(t)}{H_M(t,p)}
-\frac{(G(t)p)(G(t)p)^{\mathsf T}}{H_M(t,p)^3}.
\]
It is strictly positive by Cauchy–Schwarz in the \(G(t)\) form and is bounded above by \(G(t)/M\). With \(C_G=\sup_u\|G(u)\|\) on the compact interval and \(D=p-Mq\), integration of the first derivative along the transfer \(k\) gives
\[
\left|I_M(t,p+k)-I_M(t,p)-d_q(t)\cdot k\right|
\le\frac{|t-t_0|C_G}{M}|k|\left(|D|+\frac{|k|}{2}\right).
\]
The formula applies to either signed momentum transfer, including annihilation. It uses a bound on the Hessian along the whole transfer and requires no restriction on \(k\).

For a linear smooth smear \(A(t)=a^\dagger(h(t))+a(h(t))\), use the Euclidean lattice norm and write \(L_j(A,t)=\sum_{k,\ell}|k|^j |h_{k,\ell}(t)|\) for \(j=0,1,2\), summing over polarizations \(\ell\). These sums are finite uniformly on a compact time interval by the spatial Fourier decay of the test and the polynomial mode bounds. Let \(Q_N\) be the projection onto at most \(N\) particles and \(D=P-Mq\) on Fock space. On \(Q_N\operatorname{Dom}|P|\), apply the increment bound and \(|e^{i\theta}-e^{i\varphi}|\le|\theta-\varphi|\) to each creation and annihilation term. The individual operator norms on this input sector are at most \(\sqrt{N+1}\) and \(\sqrt N\). The weighted sums yield
\[
\|(A_M(t)-A^q(t))\psi\|
\le \frac{|t-t_0|C_G(\sqrt{N+1}+\sqrt N)}{M}
     \left(L_1(A,t)\||D|\psi\|+\tfrac12L_2(A,t)\|\psi\|\right).
\]
This proof works by first summing finitely many momentum transfers and passing to the weighted sum. It supplies the estimate directly from the diagonal phases.

For two fields, the weighted one-field bound also gives
\[
\||D|B^q(t')\psi\|\le
(\sqrt{N+1}+\sqrt N)\left(L_0(B,t')\||D|\psi\|+
                                      L_1(B,t')\|\psi\|\right)
\]
by the identity \(D B_k^q=B_k^q(D+k)\) for each transfer term \(B_k^q\). The terms \(A_M(B_M-B^q)\) and \((A_M-A^q)B^q\) each have intermediate sector \(Q_{N+1}\). This proves an \(O((R+1)/M)\) bound for both products and their commutator on the input band \(Q_N\mathbf 1_{\{|P-Mq|\le R\}}\). Smooth time integration preserves the bounds, including tests with smooth time-dependent spatial profiles on compact windows. At \(q=0\) this gives uniform-in-time strong convergence on every fixed finite-particle sector, by the graph core and uniform field norms. The same reasoning gives convergence of the commutators on fixed vectors in these sectors.

For \(t\ne t_0\), choose a fixed nonzero mode of \(A(t)\) with \(a_k(t)\ne0\). A small nonzero \(q\) parallel to \(k\) gives \(k\cdot d_q(t)\notin 2\pi\mathbb Z\), by the nonzero derivative in \(q\) at zero. Let a one-particle spectator have nonaxial momentum \(p_M=Mq+O(1)\), with \(p_M\ne k\). Rounding on the reciprocal lattice and adding a bounded horizontal offset when needed gives such a sequence. The matrix element from that spectator to the spectator plus one \(k\)-quantum of \(A_M-A\) tends to \(a_k(t)(e^{ik\cdot d_q(t)}-1)\), which is nonzero. It witnesses failure of operator-norm convergence with a one-particle input and two-particle output. With both inputs and outputs compressed to \(Q_N\), the same witness applies for \(N\ge2\).

## Timelike drift and a shifted acoustic null pair

Take \(q=q_x e_x\) with \(q_x>0\), fix \(t_1>t_0\), and write
\[
L_g=\int_{t_0}^{t_1}\sqrt{s(u)}\,du,\qquad L_c=c L_g
\]
for one of the nonaxial curl speeds \(c\). A metric causal curve can cover at most \(L_g\) in the horizontal \(x\) direction, since \(|\dot x|\le\sqrt{s(t)}\). Positive horizontal acoustic null propagation for this branch covers exactly \(L_c\). Choose \(q_x\) large enough that \(q_x\sqrt{s}/\sqrt{1+s q_x^2}>1-c\) throughout the interval. Then \(d_q^x(t_1)+L_c>L_g\) by a strict margin. The two original centers at \(x=0\) at \(t_0\) and \(x=d_q^x(t_1)+L_c\) at \(t_1\) can be chosen within the injectivity range of the horizontal circle. They have metric-spacelike neighborhoods. Their images under \((t,x)\mapsto(t,x-d_q^x(t))\) are separated by exactly \(L_c\) at the selected times. The map is a smooth diffeomorphism and takes source supports to their translated supports, with spatial Jacobian one at each time.

The shifted centers lie on the distinct-speed acoustic characteristic at a nonzero horizontal covector. The matching local curl component has a nonzero principal amplitude there. Its future and past covector sheets have opposite temporal signs, so they do not cancel in the commutator. The commutator distribution is therefore nonzero on every product neighborhood of these shifted centers. Finite sums of products of smooth tests in the two neighborhoods are dense among test functions there. At least one pair of real smooth tests has nonzero commutator pairing, since the signed causal kernel is real. Pull each test back by the drift to its original metric-spacelike neighborhood. A definite-momentum one-particle spectator with \(p_M=Mq+O(1)\) sees that nonzero scalar commutator in the limit by the band estimates. [Curved local curl amplitudes and signed propagation](https://github.com/the-omega-institute/trureturing-experiments/pull/1788)

For an explicit \(2\pi\)-period fixture set \(s=1+t\), \(t_0=0\), \(s(t_1)=2025/1024\), \(q_x=4/3\), and speeds \(c=1/2\) and \(3/4\). At the endpoints \(\sqrt{s}\) equals \(1,45/32\) and \(\sqrt{1+s q_x^2}\) equals \(5/3,17/8\). The metric, acoustic and drift lengths follow by integrating \(\sqrt{s}\), \(c\sqrt{s}\) and \(s q_x/\sqrt{1+s q_x^2}\). They are
\[
L_g=\frac{58357}{49152},\qquad
L_c=\frac{58357}{98304},\qquad
d_q^x(t_1)=\frac{49643}{49152}.
\]
The unshifted separation is \(157643/98304<2<\pi\). Its margin above metric reach is \(13643/32768>0\). The physical squared drift speed rises from \(16/25\) to \(225/289\). Smaller neighborhoods preserve the strict margin and avoid wraparound. The fixture fixes the characteristic pair and the separation margins. The existence of compact smears with nonzero commutator follows from the curved propagation relation and its symbol.

The reference uses the positive-energy test-particle dispersion with the homogeneous background supplied. The relative readouts share that one position reference. Their commutator describes this constrained fixed-background algebra.

## Replay

The standard-library replay uses rational arithmetic for the anisotropic Hessian fixture, the strict second-difference enclosures, the momentum-band phase estimate and the timelike acoustic pair.

~~~sh
python3 -B ch39-relativistic-reference.py
~~~
