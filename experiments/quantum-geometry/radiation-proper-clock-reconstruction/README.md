# Proper-time curvature probes of the radiation covariance

Use the exact expanding spatially flat radiation background \(a_0(\eta)=A\eta\) for \(\eta\ge\eta_0>0\), the common positive Einstein coupling, and the Gaussian state class of the covariance reconstruction. The two incoming states have common late Wick profile, incoming energy and radiation normalization. Fix \(\eta_0<i<s_*<T\) and identify the comoving clocks and incoming metric data on the slice \(i\). The background proper clock is \(\tau_0(\eta)=\tau_i+\int_i^\eta a_0(s)ds\). Prescribe one fixed signed smooth profile \(S_{\rm p}(\tau)\) with exact onset at \(\tau_0(s_*)\). Its energy increment is \(a^4\rho_{\rm ext}=\lambda S_{\rm p}(\tau)\). The observation is the scalar curvature \(R_\lambda(\tau)\) through the fixed proper deadline \(\tau_0(T)\). [Causal constraint](https://github.com/the-omega-institute/trureturing-experiments/blob/b923cbcb493200148923529f98eaec84f6a4e1e1/experiments/quantum-geometry/radiation-nonlinear-causal-constraint/README.md) · [Conformal covariance windows](https://github.com/the-omega-institute/trureturing-experiments/blob/55624f248e8ab2ec8903c8f88cabdb82b920e873/experiments/quantum-geometry/radiation-covariance-reconstruction/README.md)

## A conserved source in the comoving clock

Given a trial potential \(Q=a''/a\) in conformal time, solve \(a''=Qa\) with fixed incoming values, then set \(\tau_Q(\eta)=\tau_i+\int_i^\eta a_Q(s)ds\). On a small neighborhood of the expanding background on a slightly larger finite interval, both \(a_Q\) and the proper Hubble function \(H_Q\) are positive. Conservation fixes the pressure to
\[
 p_{\rm ext}=\rho_{\rm ext}/3-\frac{\lambda S_{\rm p}'(\tau_Q)}{3 H_Q a_Q^4}.
\]
This follows by differentiating the conformal energy in proper time and using \(d\rho/d\tau+3H(\rho+p)=0\).

In the integrated conformal energy equation, the new source term is \(\lambda\int_i^\eta S_{\rm p}(\tau_Q(s))ds\). This is a smooth causal map of \(Q\) in the Hölder spaces used for finite-interval existence. There is a common incoming silent interval because \(i<s_*\) and the clock is continuous in \(Q\). Its derivative with respect to \(Q\) at \(\lambda=0\) vanishes. The same preconditioned causal implicit-function argument gives a unique nearby solution for each state. One can shift the conformal time by an auxiliary smooth parameter on the enlarged interval, including the incoming clock data in the shift. The translated source remains smooth in this parameter and in \(\lambda\), with the same incoming gap. Applying the implicit-function argument as in the conformal proof gives joint smoothness on the regular smaller interval. This allows forward and inverse clock differentiation. By causality the metric is freely incoming up to \(s_*\), with identical onset time on both clocks.

## The first two curvature derivatives identify the same windows

The proper Hubble function and scale factor satisfy
\[
 \frac{dH}{d\tau}=\frac R6-2H^2,\qquad \frac{d\log a}{d\tau}=H .
\]
Their incoming values are fixed. Differentiation of these two ODEs in \(\lambda\) gives a triangular system, so equality of the first two proper-time curvature derivatives is equivalent to equality of the first two proper metric derivatives. In either direction the corresponding time derivatives are obtained from the smooth histories. Integrating \(d\eta/d\tau=1/a\) and inverting the resulting monotone clock converts these metric derivatives to conformal derivatives and back. The conversion up to order two uses only derivatives of the common background and amplitude derivatives up to that order, on the background clock interval.

Write \(\tau_1(\eta)=\partial_\lambda\tau_Q(\eta)|_{\lambda=0}\). On the conformal interval the prescribed energy expands as
\[
 \lambda S_{\rm p}(\tau_Q(\eta))
   =\lambda S_{\rm p}(\tau_0(\eta))
      +\lambda^2 S_{\rm p}'(\tau_0(\eta))\tau_1(\eta)+O(\lambda^3).
\]
The leading profile \(S=S_{\rm p}\circ\tau_0\) has exact onset \(s_*\). If the first histories agree, the additional order-two term is common to the two states. It cancels when subtracting the integrated equations. Thus the first and second proper-time curvature derivatives agree through \(\tau_0(T)\) if and only if
\[
 \Delta I_E=0\text{ on }[0,T-s_*],\qquad G=0\text{ on }[2s_*-T,T].
\]
For necessity use the first-order and shifted quadratic convolutions of the single conformal probe. For sufficiency their two forcings vanish, and the common finite-interval linear operator is invertible with fixed incoming values. This gives an equivalent comparison with the local Weyl data on the background. [Single conformal probe](https://github.com/the-omega-institute/trureturing-experiments/blob/6e8fe506eaa3c74315938ffbc9af4f6bb93fd4d8/experiments/quantum-geometry/radiation-single-probe-reconstruction/README.md)

## The moving conformal endpoint

For a common trial metric, the proper-time source evaluates equally in the two equations. If the windows vanish through \(T+\delta\) for some fixed \(\delta>0\), the exact conformal histories therefore agree through \(T+\delta\) for all sufficiently small amplitudes, by the shared-metric stress argument and local uniqueness. Their common clock reaches \(\tau_0(T)\) before \(T+\delta\) for sufficiently small amplitudes. Hence all exact proper-time curvature histories agree through that deadline.

Without the buffer, one still gets equality through conformal time \(T\) for every small amplitude. Joint smoothness makes all mixed conformal-time and amplitude derivatives of the two metric families agree there, including at the endpoint by continuity from below. Because each derivative of a proper-time history involves only these derivatives and the clock integral up to the background event, all finite amplitude derivatives agree through the closed proper deadline. Exact proper-time histories involve the clock at the actual amplitude. [Causal uniqueness for the two windows](https://github.com/the-omega-institute/trureturing-experiments/blob/55624f248e8ab2ec8903c8f88cabdb82b920e873/experiments/quantum-geometry/radiation-covariance-reconstruction/README.md)

To exhibit an exact endpoint departure, take \(2s_*-\eta_0<T<2s_*\). The equal-energy mixed pairing construction allows \(G\) with rightmost positive support endpoint \(b=2s_*-T\), positive just below \(b\) and with its compensating negative bump strictly earlier. Fix a small neighborhood of \(T\) on which all newly accessible arguments of \(G\) are nonnegative in value. For a positive small parameter \(\epsilon\), prescribe the trial potential \(Q=-\epsilon v\), where \(v\) is smooth, zero through \(s_*\), and strictly positive thereafter on the finite interval. The positive trial scale factor satisfies \(a_Q''<0\) after onset. It lies strictly below \(a_0\) there, so \(\tau_Q(T)<\tau_0(T)\) and the fixed proper deadline occurs at a conformal time strictly greater than \(T\). Apply the exact energy residual of the first state to this trial metric to obtain the required smooth conformal energy source. This uses the derivative of the integrated equation and its fixed incoming constants. Pull it back along \(\tau_Q\) to a prescribed proper-time energy and cut it off after the observation interval. This yields a small smooth family of prescribed sources as \(\epsilon\to0\), each used for both states. Smoothness in the family follows from the forward Wick and energy maps on these smooth trial potentials, by the same time-translation argument for their time derivatives. The construction varies the source profile as well as its size. [Equal-energy pairing construction](https://github.com/the-omega-institute/trureturing-experiments/blob/6c9e373aa826cf8f4438e0c5d3b8766fcd7fb52d/experiments/quantum-geometry/radiation-pairing-sector-observability/README.md)

Here the departure can be proved for all sufficiently small positive \(\epsilon\) at the shifted deadline, even though \(G\) is flat at \(b\). At a conformal time \(t\) just above \(T\), write the signed propagation measure as its free Dirac mass plus the sum of the Dyson densities \(\rho_n(t,r)\), \(n\ge1\). The first density is
\[
 \rho_1(t,r)=-B(t,r),\qquad B(t,r)=\tfrac12\int_{s_*}^{(r+t)/2}|Q(s)|ds>0
\]
for \(2s_*-t<r<t\). Let \(D\) bound the total elapsed conformal time from onset on this interval. For the degree-\(n\) term, condition on the earliest interaction \(s_1\). The convolution of interval kernels has density bounded by \(1/2\) times the product of the remaining \(n-1\) interval masses, each at most \(D\). Its support requires \(s_1\le(r+t)/2\). The remaining ordered time simplex has volume at most \(D^{n-1}/(n-1)!\). This proves \(|\rho_n(t,r)|\le B(t,r)(D^2\|Q\|_\infty)^{n-1}/(n-1)!\). The full non-Dirac density is strictly negative in the interior for sufficiently small \(\epsilon>0\). On the sum window the Dirac cross terms evaluate only late zero values of \(G\). The product of the two remaining densities is positive, and the accessible region includes an open set of mean arguments where \(G>0\). The common-metric Wick difference is strictly positive at every such \(t>T\). If the proper curvature histories were equal through the fixed proper deadline, their ODE and clock reconstructions would force the metrics to agree through the shifted conformal deadline. The common stress trace and zero incoming Wick difference would force the propagated Wick difference to vanish there, a contradiction. This is an exact departure for arbitrarily small smooth proper-time sources. It is compatible with equality of all amplitude derivatives along the constructed smooth family.

## Replay

~~~sh
python3 -B ch39-radiation-proper-clock-reconstruction.py
~~~

The replay checks the curvature and clock conversion, conservation of the prescribed energy and the sign of the shifted endpoint in elementary fixtures. It also checks the relative Dyson bound used at the flat threshold. Supply the pinned single-probe, causal constraint, covariance reconstruction and pairing experiment README paths in that order if the neighboring files differ from those revisions.
