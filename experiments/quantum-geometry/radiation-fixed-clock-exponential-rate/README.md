# Exponential rate of the fixed proper-clock curvature separation

Use the fixed proper-time probe and the two equal-energy Gaussian states of the endpoint counterexample. Keep its observation interval \([\tau_i,\tau_0(T)]\), with \(2s_*-\eta_0<T<2s_*\), and write \(b=2s_*-T\). Choose the first potential response to be \(V(t)=-e^{-a/(t-s_*)}\) after onset, with \(a>0\). Choose the positive right edge of the free pairing difference to be \(G(q)=c e^{-g/(b-q)}\) immediately below \(b\), where \(c,g>0\), and zero to the right. A Gevrey-order-two cutoff and a compensating earlier bump give the even, zero-integral pairing profile of the equal-energy construction. Write \(\tau_1(T)=\partial_\lambda\tau_\lambda(T)|_0\), which is common to both states, and put \(\beta=-\tau_1(T)/a_0(T)>0\). For every fixed integer \(m\ge0\),
\[
 \lim_{\lambda\downarrow0} \lambda\log
 \|R_{1,\lambda}-R_{2,\lambda}\|_{C^m([\tau_i,\tau_0(T)])}
 =-\frac{(2\sqrt a+\sqrt g)^2}{\beta}.
 \tag{1}
\]
The rate concerns the difference of the proper-time histories on the interval. [Fixed-source construction](https://github.com/the-omega-institute/trureturing-experiments/blob/38d609006dd735ab449cbdf73fff0aa92d91a372/experiments/quantum-geometry/radiation-fixed-clock-probe-endpoint/README.md) · [Proper-time curvature and causal propagation](https://github.com/the-omega-institute/trureturing-experiments/blob/b66d6add2a6b8c89925b86cc7559d71962cf6ca3/experiments/quantum-geometry/radiation-proper-clock-reconstruction/README.md)

## Rate of the Wick difference on a shared metric

The fixed-source estimate extends to any \(a>0\), since every fixed negative power of \(t-s_*\) times \(e^{-a/(t-s_*)}\) is bounded. In particular, on the first state's solution \(Q_1\), \(|Q_1(t)|\) lies between fixed positive multiples of \(\lambda e^{-a/(t-s_*)}\) after onset for small \(\lambda>0\). The relative Dyson estimate makes the full non-Dirac propagation density negative and comparable in magnitude to its first term. With \(x=(r-2s_*+t)/2\), its absolute value times \(dr\) is therefore comparable to \(\lambda P_a(x)\,dx\), with
\[
 P_a(x)=\int_0^x e^{-a/u}\,du.
\]
Write \(\delta=t-T>0\). The common-metric Wick difference \(F(t)=\Delta J_{Q_1}(t)\) has no stationary contribution at equal energy and has no term containing the free Dirac mass. When \(\delta\) is small enough, the newly sampled pairing arguments only see the positive right edge. Thus \(F(t)\) lies between positive constants times \(\lambda^2\) times
\[
 \mathcal I(\delta)=\int_{\substack{x,y>0\\x+y<\delta}}
 P_a(x)P_a(y)e^{-g/(\delta-x-y)}\,dx\,dy .
 \tag{2}
\]
The constants can be fixed independently of \(\delta\) and \(\lambda\) near zero. The arguments of the pairing term are \(b-\delta+x+y\). The factors of two in the change of variables cancel the halves in the density. This yields the phase constants in (2) in the original conformal coordinates.

For small \(x\), \(P_a(x)\le x e^{-a/x}\) and \(P_a(x)\ge c_1 x^2 e^{-a/x}\), the latter by integrating only over \([x-c_2x^2,x]\) for a fixed small \(c_2>0\). Scale \((x,y)=\delta(X,Y)\) and let \(Z=1-X-Y\). Cauchy's inequality gives
\[
 \frac{a}{X}+\frac{a}{Y}+\frac{g}{Z}\ge C_*=(2\sqrt a+\sqrt g)^2,
 \qquad
 (X,Y,Z)=\frac{(\sqrt a,\sqrt a,\sqrt g)}{2\sqrt a+\sqrt g}
\]
at equality. The upper integral bound follows across the whole triangle. For every \(\epsilon>0\) the lower bound follows on a compact subtriangle around the minimizer where the phase is at most \(C_*+\epsilon\). Thus \(\delta\log\mathcal I(\delta)\to-C_*\). The comparison integral is increasing in \(\delta\), from its positive integrand and increasing domain. Since \(F=0\) through \(T\), for any fixed \(B>0\) the supremum over \(I_{\lambda,B}=[i,T+B\lambda]\) has
\[
 \lim_{\lambda\downarrow0}\lambda\log\|F\|_{C^0(I_{\lambda,B})}=-C_*/B .
 \tag{3}
\]

## Preserve the rate under nonlinear metric inversion

Define \(D(t)\) as the physical integrated energy residual of state 2 evaluated on \(Q_1\), with geometry minus \(\kappa\) times matter. The residual of state 1 there is zero. The proper-time source and pure geometry cancel on the shared metric. With \(F=J_2[Q_1]-J_1[Q_1]\), the state-dependent part, after a time integration by parts in the Wick energy formula, is
\[
 -D/\kappa=-\frac{\mathcal H_1 F}{2}
   +\int_T^t\left[Q_1(s)-\frac{t-s}{2}Q_1'(s)\right]F(s)\,ds
 \quad (t\ge T).
\]
The boundary terms vanish because \(F(T)=0\) and the upper term has \(t-s=0\). The history contribution has supremum bounded by \(O(B\lambda)\|F\|_\infty\), whereas \(\mathcal H_1\) has a fixed positive lower bound. Evaluating at the maximum of \(|F|\) and using the triangle inequality gives comparability of \(\|D\|_\infty\) and \(\|F\|_\infty\). [Integrated Wick energy](https://github.com/the-omega-institute/trureturing-experiments/blob/b923cbcb493200148923529f98eaec84f6a4e1e1/experiments/quantum-geometry/radiation-nonlinear-causal-constraint/README.md)

Let \(\alpha\) be the Hölder exponent of the causal local existence proof. The physical integrated residual of state 2 is locally Lipschitz from \(C^\alpha\) to \(C^0\), by the finite-part and Young bounds, including the smooth proper-clock source map. Therefore \(\|D\|_{C^0}\le C\|Q_1-Q_2\|_{C^\alpha}\). Conversely, preconditioning \(D\) uses a bounded smooth multiplier proportional to \(1/\mathcal H_1\) followed by the fixed causal convolution. The uniform prefix inverse from the fixed-source experiment and continuity of the derivative give \(\|Q_1-Q_2\|_{C^\alpha}\le C\|D\|_{C^\alpha}\) for small \(\lambda\). This last estimate compares the preconditioned residual at \(Q_1\) to its zero at \(Q_2\), absorbing the derivative error as in the fixed-source proof.

All these norms take the same prefix \(I_{\lambda,B}\). The two potentials and \(D\) have bounded derivatives of each fixed finite order on a common enlarged interval by joint regularity of the solution and of the Wick difference on \(Q_1\). The window lengths are bounded above and below by positive constants. Interpolation therefore gives \(\|h\|_{C^\alpha}\le C_k\|h\|_{C^0}^{1-\alpha/k}\) for either \(D\) or \(Q_1-Q_2\) using its respective uniform \(C^k\) bound. The two residual estimates and (3) bound the liminf of \(\lambda\log\|Q_1-Q_2\|_{C^0}\) below by \(-C_*/[B(1-\alpha/k)]\) and the limsup above by \(-C_*(1-\alpha/k)/B\). Letting \(k\) grow gives the limit \(-C_*/B\). This transfer controls the full coupled response, including the common metric's changes to the propagation.

## Convert to the observed proper clock

For any \(0<\epsilon<\beta\), both conformal endpoints corresponding to the fixed proper deadline lie between \(T+(\beta-\epsilon)\lambda\) and \(T+(\beta+\epsilon)\lambda\) for small positive amplitude. In fact implicit differentiation of the common background clock gives the same first derivative \(\beta\) for both endpoints. On the longer conformal prefix, the scale-factor ODE bounds the scale and clock differences by the supremum of the potential difference. The clock slopes are positive and bounded away from zero. Their inverse time differences are consequently bounded by the same supremum on the proper interval. Using \(R_j=6Q_j/a_j^2\) composed with its own clock inverse, with uniform bounds on the first conformal derivatives, gives
\[
 \|R_1-R_2\|_{C^0([\tau_i,\tau_0(T)])}
 \le C\|Q_1-Q_2\|_{C^0(I_{\lambda,\beta+\epsilon})}.
\]
For the reverse inequality on the shorter prefix, use the proper Hubble and scale-factor equations with fixed incoming values. They bound the scale factors and conformal clocks in proper time by the proper curvature difference. Both clocks cover this shorter prefix, and inversion and the same curvature identity bound the potential difference there by \(C\|R_1-R_2\|_{C^0}\). Joint smoothness supplies the derivative bounds used in either composition. The longer and shorter prefix limits, followed by \(\epsilon\downarrow0\), give (1) for \(m=0\). For general fixed \(m\), bound below by \(C^0\) and interpolate the upper bound with the uniform \(C^k\) bounds in proper time for \(k>m\). Letting \(k\) grow removes the interpolation loss. This proves (1).

## Replay

Run the companion with Python 3. It checks the phase minimum, the integration by parts in the residual and the logarithmic rate of the model integral. To pass exact input files, use the fixed-source, proper-clock and nonlinear constraint READMEs in that order.
