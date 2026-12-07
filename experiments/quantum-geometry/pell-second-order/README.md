# High-frequency transport for the finite second-order volume constraint

The charge-normalized positive-frequency evolution of the 17-state Pell compression has the same limiting tensor conversion as its square-root Schrödinger evolution on a fixed log-volume interval. The negative-frequency amplitude is \(O(w^{-1/2})\), where \(w\) is the Pell wave number. The estimate uses a symmetric finite second-order prescription for the expanding volume clock. [17-state square-root evolution](https://github.com/the-omega-institute/trureturing-experiments/pull/1775) · [Research issue #1776](https://github.com/the-omega-institute/trureturing-experiments/issues/1776)

## Finite constraint and its charge

Use the marked \(4\pi\) torus, \(c_{13}=0,\ c_2=13/12\), and one polar mediator with zero acceleration coupling, squared speed \(1/4\), and squared mass \(M^2=D^2/2\) for a fixed positive integer \(D\). Take successive positive Pell pairs \(x+y\sqrt3=(1+\sqrt3)(2+\sqrt3)^j\). Set \(w=Dy\) and retain the six modes \(K,-K,p,-p,q,-q\), where \(K=(0,0,2w),\ p=(Dx,0,w),\ q=(-Dx,0,w)\). Use the plus tensor and the \(dy\) mediator polarizations of the mixed vertex. Select zero spatial momentum and total occupation from one through five. Within this occupation range a label \(n\) has zero momentum exactly when
\[
n_K-n_{-K}+n_p-n_{-p}=n_K-n_{-K}+n_q-n_{-q}=0 .
\]
Its weight \(W_n=2(n_K+n_{-K})+n_p+n_{-p}+n_q+n_{-q}\) lies in \(\{2,4,6,8\}\), with counts \(2,6,6,3\). These labels are fixed while varying log volume \(a\). [Mixed cubic Pell resonance](https://github.com/the-omega-institute/trureturing-experiments/pull/1771)

Let \(H_{2,w}(a),H_{3,w}(a)\) be the normally ordered constraint energies compressed to those labels in the instantaneous oscillator basis. Set the common energy offset to zero. Let \(S_w\) be the compression of the anti-Hermitian oscillator connection in the real polarization convention, \(D_a=\partial_a+S_w\), and \(b=[18M_P^2V_0(2/3+c_2)]^{-1}\), with \(V_0\) the coordinate volume. The finite equation is
\[
D_a^2\psi+Q^2\psi=0,\qquad
Q=b^{-1/2}(H_{2,w}+\lambda H_{3,w})^{1/2}.
\]
Here \(D_a^2\) composes the compressed covariant derivative with itself. For comparison, compressing the full derivative squared to a fixed projector \(P\) on occupation labels would add \(P S_{\rm full}(1-P)S_{\rm full}P\). If this term and its first two derivatives are uniformly bounded, it gives an \(O(w^{-1/2})\) change in the positive matrix frequency. The finite prescription keeps the selected occupation space as its entire evolution space. The size of the uncompressed coupling to omitted occupations requires a separate analysis.

Write \(U=Q^{1/2}\), \(D_a^{\rm End}U=\partial_aU+[S_w,U]\), and \(B=(D_a^{\rm End}U)U^{-1}\). With \(x_1=U\psi\), \(x_2=U^{-1} iD_a\psi\), define \(\theta_\pm=(x_1\pm x_2)/\sqrt2\). The Hermitian derivative \(D_a^{\rm End}U\) and the second-order equation give
\[
D_ax_1=Bx_1-iQx_2,\qquad D_ax_2=-B^*x_2-iQx_1 .
\]
Thus
\[
i\partial_a\theta_\pm
=\left(\pm Q-iS_w+\frac{i}{2}(B-B^*)\right)\theta_\pm
 +\frac{i}{2}(B+B^*)\theta_\mp .
\]
The diagonal blocks are Hermitian and the two off-diagonal blocks are anti-Hermitian with the same sign. The conserved charge on a solution is
\[
\|\theta_+\|^2-\|\theta_-\|^2
=i\big(\psi^*D_a\psi-(D_a\psi)^*\psi\big).
\]
In the constant-frequency, zero-connection case \(e^{-iQa}\) carries the positive sign.

## Uniform matrix frequencies

Let \(s=e^{2a}\), \(r=\sqrt{w^2+M^2(s-1)}\), and use a fixed compact interval \([a_0,a_1]\). The tensor and mediator oscillator frequencies in the rescaled constraint are \(2sw\) and \(sr\). Consequently \(H_{2,w}/w=s\operatorname{diag}W+O_{C^2}(w^{-1})\). The cubic comes from the restricted mediator Legendre transform
\[
H_{3,w}=\left[\int Q_T\left(-s\Pi_Y^2+\frac{s}{4}Y_z^2+M^2s^2Y^2\right)d^3x\right]_{\rm comp},
\]
where \(Q_T\) is the plus polarization amplitude in the logarithmic metric. The cubic of three tensor legs has no momentum-conserving triangle among \(\pm K\). The linear lapse and shift solutions vanish on the retained tensor and mediator data, so their second-order corrections multiply zero linear auxiliary rows in this cubic restriction. The factors in this formula have \(C^2\) bounds of order \(w^{-1/2}\) for \(Q_T,Y\) and \(w^{1/2}\) for \(\Pi_Y,Y_z\), by the instantaneous oscillator formulas. The ladder factors are bounded on the 17 states. Thus \(H_{3,w}/\sqrt w=O_{C^2}(1)\). [Oscillator and vertex normalizations](https://github.com/the-omega-institute/trureturing-experiments/pull/1773)

Put \(A(a)=e^a\operatorname{diag}\sqrt{W/b}\) and \(\epsilon=w^{-1/2}\). Uniformly for bounded real \(\lambda\), the matrix \((H_{2,w}+\lambda H_{3,w})/(bw)\) lies in a compact positive spectral region for large \(w\). It is \(A^2+\epsilon\lambda H_{3,w}/(b\sqrt w)+O_{C^2}(\epsilon^2)\). The positive matrix square root is smooth on that region. Indeed differentiating \(X^2=Y\) at \(X=Y^{1/2}\) gives the Sylvester map \(Z\mapsto XZ+ZX\), whose eigenvalues on entries in an eigenbasis are the positive sums of pairs of eigenvalues of \(X\). The inverse and all needed derivatives of the root on compact positive regions are bounded by the finite-dimensional implicit function theorem. Taylor's formula, applied also to the first two \(a\)-derivatives, gives
\[
Q=\sqrt w\,A+\lambda V_w+O_{C^2}(\epsilon),
\qquad
(V_w)_{fi}=\frac{(H_{3,w})_{fi}}
{b\sqrt w\,(A_{ff}+A_{ii})}.
\]
The same root estimate gives \(w^{-1/4}U=e^{a/2}(D_0+O_{C^2}(\epsilon))\) for \(D_0=\operatorname{diag}(W/b)^{1/4}\). The oscillator squeeze coefficients are \(1\) for the tensor and \(M^2s/(2r^2)\) for the mediator. They and their first derivatives are bounded on the fixed interval. With the finite occupation factors this gives \(S_w=O_{C^1}(1)\) and
\[
B=\tfrac12 I+[S_w,D_0]D_0^{-1}+O_{C^1}(\epsilon).
\]
The leading term of \(B-B^*\) has zero equal-weight blocks. So does \(S_w\). Its tensor squeezes create or annihilate an opposite-momentum pair of weight four, and its mediator squeezes change the weight by two. The real oscillator phase convention introduces no diagonal phase term. The leading sign-mixing block has a diagonal \(\tfrac12 I\) contribution before multiplication by \(i\).

## Averaging and endpoint readout

Denote by \(V_\infty\) the limit of the equal-weight part of \(V_w\). Only \(b_p^\dagger b_q^\dagger a_K\), the opposite-momentum conversion, and their adjoints conserve weight and momentum. For a conversion at common weight \(W\), the cubic coefficient before its ladder factor is
\[
\frac{\sqrt{s}[\tfrac34 w^2+M^2(2s-1)]}{2\sqrt2 M_P\sqrt{V_0}\,r\sqrt w}.
\]
Dividing by \(b\sqrt w(A_{ff}+A_{ii})\) gives the limit \(3/(16\sqrt{2b}\,M_P\sqrt{V_0}\sqrt W)\), with a uniform \(O(w^{-2})\) error for this formula. The two \(W=4\) states containing just one type of mediator pair are isolated. The other four form the two independent binary conversions, so their limiting block is \(g(\sigma_x\otimes I+I\otimes\sigma_x)\) with \(g=9\sqrt7/64\).

In each sign sector \(\sigma=\pm1\) and weight \(W\), remove the fast phase \(\exp[-i\sigma\sqrt{wW/b}(e^a-e^{a_0})]\). The difference of signed phase derivatives for two labels is \(\sqrt{w/b}\,e^a(\sigma\sqrt{W_f}-\tau\sqrt{W_i})\). Opposite signs always have a nonzero gap because all retained weights are positive. Equal signs have a nonzero gap at unequal weights. The remaining slowly varying generator is \(\operatorname{diag}(\lambda V_\infty,-\lambda V_\infty)\). Every other leading entry is oscillatory with phase derivative bounded below in magnitude by a positive multiple of \(\sqrt w\) and second derivative \(O(\sqrt w)\). Its coefficient is uniformly \(C^1\). Integration by parts gives an \(O(w^{-1/2})\) bound for the primitive of each entry, uniformly up to either endpoint. The finite dimension gives the same bound in matrix norm. Pointwise \(O(w^{-1/2})\) remainders have primitives of the same order.

The full interaction-picture generator is uniformly bounded, so its propagator and its first derivative are bounded on the fixed interval by the linear evolution equation and Gronwall's inequality. In the Duhamel formula for its difference from the slow block propagator, integrate by parts using the primitive of the generator error. Both boundary terms and the integrals with derivatives on the propagators are \(O(w^{-1/2})\). If \(\mathcal U_w^I\) denotes the full interaction-picture propagator starting at \(a_0\), then
\[
\sup_{a_0\le a\le a_1}
\big\|\mathcal U_w^I(a)-
\operatorname{diag}(e^{-i\lambda(a-a_0)V_\infty},e^{i\lambda(a-a_0)V_\infty})\big\|
=O(w^{-1/2})
\]
uniformly for bounded \(\lambda\).

Initialize \(\theta_+(a_0)\) as the unit tensor-pair vector and \(\theta_-(a_0)=0\), equivalently \(iD_a\psi(a_0)=Q(a_0)\psi(a_0)\) with charge one. Then \(\|\theta_-(a_1)\|=O(w^{-1/2})\). Charge conservation gives \(\|\theta_+(a_1)\|^2=1+O(w^{-1})\), so normalizing the positive endpoint vector changes it by \(O(w^{-1})\). After removing the common \(W=4\) phase, the amplitude of one specified conversion is
\[
-i\sin(\lambda g L)\cos(\lambda g L)+O(w^{-1/2}),
\qquad L=a_1-a_0 .
\]
This comparison uses instantaneous positive-frequency endpoint conventions and the stated finite second-order ordering. The compact interval and occupation compression are fixed as the Pell wave number increases.

## Replay

The replay checks the block transformation and charge identity over the rationals, and tests the signed phase selection and resonant \(W=4\) graph using the actual 17 occupation labels. The convergence rate follows from the matrix-root and oscillatory estimates.

~~~sh
python3 -B ch39-pell-second-order.py
~~~
