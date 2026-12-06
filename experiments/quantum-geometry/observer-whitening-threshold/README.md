# Observer calibration at the Walsh whitening threshold

Run `python3 ch39-observer-whitening-threshold.py` from this directory. This test uses the carried-clock encoding and the relative feasibility threshold, the reduction to retaining acceptance effects, and the controlled-record definition of visibility. It uses a supplied physical observer, whose frame determines the conditioning of the prepared density matrices. [Relative threshold #1091](https://github.com/the-omega-institute/trureturing-experiments/pull/1091) · [Joint and side-first operations #1083](https://github.com/the-omega-institute/trureturing-experiments/pull/1083) · [Controlled visibility #1092](https://github.com/the-omega-institute/trureturing-experiments/pull/1092)

## Optimal success and pre-pinching visibility

Fix \(0<\eta<1\), \(L=(2-\eta)/\eta\), and \(q=L+L^{-1}-2\). The two carried clock matrices \(h_0,h_1\) are positive Hermitian with determinant one and have equal trace in the common laboratory frame. Normalizing by trace gives states of equal spectrum. In a common rotated spin basis their Bloch vectors are \((x,0,z)\), \((-x,0,z)\), where \(x>0\) and \(b^2=x^2+z^2<1\). In these coordinates
\[
q=\operatorname{tr}(\sigma_0^{-1}\sigma_1)-2
  =\frac{4x^2}{1-b^2}.
\]

The retaining reduction in #1083 uses the minimum mass on the wrong spectators, which the normalized whitening target attains. This applies throughout \(0<\eta<1\). The input true-spin mass is \(P=1-\eta/2\), and the wrong-spectator fraction \(3\eta/(8P)\) is strictly less than \(3/4\). After symmetrizing over the spectator labels, the accepting effects for measured spins are \(F_0,F_1\). Set \(m_0=\operatorname{tr}(\sigma_0F_0)\) and \(m_1=\operatorname{tr}(\sigma_1F_1)\). Exact balance requires \(\operatorname{tr}(\sigma_0F_1)=Lm_0\) and \(\operatorname{tr}(\sigma_1F_0)=Lm_1\).

At threshold the two generalized eigenvalues are \(L,L^{-1}\). Thus \(C_s=\sigma_s-\sigma_{1-s}/L\) is positive of rank one for each \(s\). The balance equations give \(\operatorname{tr}(C_0F_0)=m_0-m_1\) and \(\operatorname{tr}(C_1F_1)=m_1-m_0\). Both are nonnegative, so both vanish. Positive effects with zero trace against \(C_s\) are supported on its kernel. Put \(k=(L+1)/(L-1)\). The normalized support matrices \(C_s/\operatorname{tr}(C_s)\) have Bloch vectors \((\pm kx,0,z)\), hence \(k^2x^2+z^2=1\). The two kernel projectors have Bloch vectors \((\mp kx,0,-z)\) and overlap amplitude \(|z|\). Their matching expectations are equal to
\[
m=\frac{1-kx^2-z^2}{2}=\frac{(L+1)x^2}{(L-1)^2}>0 .
\]
Consequently \(F_s=\alpha P_s\) for the two kernel projectors \(P_s\) and a shared \(\alpha>0\).

A joint operation attains \(\alpha=1\) by conditioning its side effect on the measured specimen spin. A fixed side-first POVM can implement the two effects precisely when their sum is at most \(I\). Indeed, the effect for accepting both spins has support in the intersection of the two distinct kernel rays, which is zero. The largest eigenvalue of \(P_0+P_1\) is \(1+|z|\), giving \(\alpha=(1+|z|)^{-1}\) for the best fixed measurement. Both circuits accept every true label with probability \(2P\alpha m\). Thus the two optimal worst-label rates and the maximum squared visibility are
\[
 S_{\mathrm{joint}}=\frac{1-b^2}{2},\qquad
 S_{\mathrm{side}}=\frac{1-b^2}{2(1+|z|)},\qquad
 v_{\max}^2=\frac{z^2}{b^2}.
\]
The last value is the squared overlap of the large-eigenvalue spinors, as used for the phase-optimized controller in #1092. Eliminating \(b\) at fixed \(q\) gives
\[
 S_{\mathrm{joint}}
 =\frac{2(1-v_{\max}^2)}{q+4(1-v_{\max}^2)}.
\]

## Which physical observers give equal traces

Identify positive determinant-one Hermitian matrices with future unit timelike vectors under the Pauli representation, with the sign convention that the timelike Minkowski square is positive. Write the two clocks in their midpoint frame as \(h_\pm=aI\pm cX\), with \(a^2-c^2=1\) and \(q=4c^2\). This follows because the half-sum and half-difference of two equal Minkowski lengths are orthogonal. The half-sum is timelike, and the half-difference is spacelike. For a physical observer with matrix \(O\) of determinant one, the two measured trace weights are \(\operatorname{tr}(O^{-1}h_\pm)\). They coincide exactly when the observer is Minkowski-orthogonal to the half-difference, which permits every spatial boost direction orthogonal to \(X\) in the midpoint frame.

Let \(r\) be the magnitude of this relative rapidity. In the observer's laboratory coordinates a common output rotation can put the mean Bloch vector along \(Z\), giving \(x=c/(a\cosh r)\) and \(|z|=\tanh r\). Every \(0\le |z|<1\) is reached by such a timelike observer. Both success rates are largest at the midpoint observer and decrease toward zero as \(|z|\) approaches one. In this limit \(v_{\max}^2\) tends to one. A passive coordinate change applies the same congruence to \(O,h_+,h_-\) and preserves both measured weights. The change of physical observer in the experiment keeps the clocks fixed and varies \(O\). The model supplies the two clocks and the observer. Their dynamical construction remains open.

At \(\eta=2/5\), \(h_\pm=(5/4)I\pm(3/4)X\) give \(q=9/4\) and joint and side-first success \(8/25\), with zero visibility. An orthogonal boost with \(\cosh r=5/3,\ \sinh r=4/3\) gives laboratory matrices \((25/12)I\pm(3/4)X+(5/3)Z\). The same \(q\) now yields joint success \(72/625\), side-first success \(8/125\), and squared visibility \(400/481\). The rational replay verifies all eight targets in both settings, the threshold kernels and compatibility bound, the passive trace check, and the earlier half-pinching example.
