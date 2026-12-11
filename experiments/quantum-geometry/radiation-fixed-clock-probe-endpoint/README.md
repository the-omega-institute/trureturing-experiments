# A fixed proper-time probe with a flat curvature difference

Use the two equal-energy Gaussian states and the common expanding radiation background of the proper-clock experiment. Fix a common incoming slice \(\eta_0<i<s_*\) and a deadline \(2s_*-\eta_0<T<2s_*\). Choose the Wick difference \(G\) with rightmost support endpoint \(b=2s_*-T\), positive just below \(b\) and with the compensating negative lobe farther to the left. The two conformal histories agree through \(T\) for all sufficiently small proper-time sources. We construct one fixed smooth proper-time source \(S_{\rm p}\) such that the curvature histories through \(\tau_0(T)\) agree for sufficiently small negative amplitudes and differ somewhere in the interval for every sufficiently small positive amplitude. Their amplitude derivatives of all orders at zero agree throughout that closed interval. [Moving proper-time endpoint and relative Dyson estimate](https://github.com/the-omega-institute/trureturing-experiments/blob/b66d6add2a6b8c89925b86cc7559d71962cf6ca3/experiments/quantum-geometry/radiation-proper-clock-reconstruction/README.md)

## Prescribe the first response

Work on a regular conformal interval slightly larger than \([i,T]\). Take \(v(t)=e^{-1/(t-s_*)}\) for \(t>s_*\) and zero before onset. Set \(V=-v\). If \(\mathcal L\) is the common linear integrated conformal operator, take
\[
 S(t)=\frac{d}{dt}\left(\frac{\mathfrak h}{4t}\mathcal L V(t)\right),
 \qquad S_{\rm p}=S\circ\tau_0^{-1}.
\]
Cut off the source beyond the enlarged interval. The flat incoming data make the finite part and its derivatives smooth. The first potential response is \(V\) by causal uniqueness. If \(S\) vanished beyond \(s_*\), then \(V\) would vanish on that same initial interval, so the source has exact onset \(s_*\) on the background clock. [Linear forward operator](https://github.com/the-omega-institute/trureturing-experiments/blob/68cc6682a36d19ec61d467cbeffccf4e5d171720/experiments/quantum-geometry/radiation-exact-background-growth/README.md)

## Keep the potential negative even near the flat onset

Use the \(C^\alpha\) exponent of the causal existence proof. Denote the \(C^{j,\alpha}([i,t])\) norm by \(\|\cdot\|_{j;t}\). The preconditioned residual \(\mathscr E(Q,\lambda)\) has a source term of the form
\[
 \lambda\mathcal J* [M(Q)I(Q)],\qquad
 I(Q)(\eta)=\int_i^\eta S_{\rm p}(\tau_Q(s))ds.
\]
Here \(\mathcal J\) is the fixed causal convolution inverse used in preconditioning. The multiplier \(M(Q)\) is proportional to \(1/\mathcal H_Q\), with the constant and sign of the integrated equation. Its \(C^\alpha\) difference from \(M(0)\) is bounded by \(C\|Q\|_{0;t}\). The preconditioned linear derivative \(L=D_Q\mathscr E(0,0)\) has a uniformly bounded inverse on all prefixes. Indeed constant extension at the right endpoint is bounded in \(C^\alpha\) and preserves the early silent interval, and the full causal inverse restricts to the prefix inverse. This extension and causality also give uniform restrictions of the smooth nonlinear estimates. [Nonlinear causal inverse and finite-part estimates](https://github.com/the-omega-institute/trureturing-experiments/blob/b923cbcb493200148923529f98eaec84f6a4e1e1/experiments/quantum-geometry/radiation-nonlinear-causal-constraint/README.md)

For positive \(\lambda\), the trial \(Q_*=\lambda V\) gives \(\tau_{Q_*}\le\tau_0\) since \(a_{Q_*}''=Q_*a_{Q_*}\le0\) and the incoming data match. The trial clock difference on a prefix is bounded in supremum norm by \(C\lambda\|V\|_{0;t}\) by the scale-factor ODE. To estimate the source composition on that prefix, only values of \(S_{\rm p}'\) up to \(\tau_0(t)\) are needed. The forward constraint, the finite-part bound on incoming-flat derivatives and \(d\tau_0/dt=a_0>0\) give \(\sup|S_{\rm p}'|\le C\|V\|_{2;t}\) on this proper interval. With one less derivative they give \(\|I(0)\|_{0;t}\le C\|V\|_{1;t}\). Integration takes the bounded composition difference to \(C^\alpha\). Thus
\[
 \lambda\|M(Q_*) I(Q_*)-M(0)I(0)\|_{0;t}
 \le C\lambda^2\|V\|_{0;t}\|V\|_{2;t}.
\]
The two terms use \(M(Q_*)[I(Q_*)-I(0)]\) and \([M(Q_*)-M(0)]I(0)\). The fixed convolution is bounded uniformly on prefixes by its mass up to the enlarged endpoint. The remaining nonlinear terms contribute at most \(C\lambda^2\|V\|_{0;t}^2\). The first-order residual vanishes by the choice of \(S\).

For the true small solution \(Q_\lambda\), subtract the residual at \(Q_*\) and use \(L^{-1}\). The integral of the derivative error \(D_Q\mathscr E-L\) along the segment between \(Q_*\) and \(Q_\lambda\), composed with the prefix inverse, has norm below \(1/2\) for sufficiently small amplitude. This follows from smoothness on a fixed enlarged interval, since both arguments tend to zero there, and from the uniform prefix extensions. Absorbing the error gives
\[
 \|Q_\lambda-\lambda V\|_{0;t}
 \le C\lambda^2\big(\|V\|_{0;t}^2+\|V\|_{0;t}\|V\|_{2;t}\big).
\]
For \(r=t-s_*>0\) small, the first three derivatives of \(v\) have the form \(e^{-1/r}\) times polynomials in \(1/r\). Their supremum on the prefix is bounded by \(C e^{-1/r}r^{-N}\) for a fixed power \(N\), since \(x^{-N}e^{-1/x}\) increases near zero. The next derivative bounds each required Hölder seminorm. Products of two such prefix bounds are at most \(C v(t)\), since \(r^{-2N}e^{-1/r}\) is bounded. Away from onset use the positive lower bound of \(v\) on the remaining compact interval. Hence \(Q_\lambda(t)\le-\lambda v(t)/2<0\) throughout the enlarged interval after \(s_*\) for sufficiently small positive \(\lambda\).

## A full-history difference with all Taylor responses equal

For positive \(\lambda\), the first state's negative potential makes \(\tau_\lambda(T)<\tau_0(T)\). The fixed proper deadline occurs beyond conformal \(T\). The relative Dyson bound applies to this negative potential and gives a negative non-Dirac density on the interior of its support. Its two copies have positive product where the newly visible part of \(G\) is positive. The Wick difference on this metric is strictly positive at every conformal time in a short interval immediately after \(T\). If the two proper curvature histories agreed through the proper deadline, the Hubble and clock ODEs with common incoming data would force a shared conformal metric through that later time. The common field equation and zero incoming Wick difference would then force the propagated Wick difference to vanish, a contradiction.

For negative \(\lambda\), the first derivative of \(\tau_\lambda(T)\) at zero is negative, since the first scale-factor variation solves \(a_1''=a_0 V<0\) after onset with zero incoming data. Thus \(\tau_\lambda(T)>\tau_0(T)\) for sufficiently small negative \(\lambda\), and the two histories agree exactly up to the proper deadline.

The two conformal families are jointly smooth. In the time-translation argument, anchor the translated clock at \(\tau_0(i+\theta)\) on the silent incoming interval so the proper-time source profile stays fixed. All mixed derivatives of the conformal metric difference vanish through \(T\), with the endpoint included by continuity. Differentiating the inverse clock and curvature propagates this equality to every amplitude derivative at zero through \(\tau_0(T)\). On the compact proper interval Taylor's formula gives \(\|R_{1,\lambda}-R_{2,\lambda}\|_{C^m}\le C_{m,n}|\lambda|^n\) for every fixed pair of nonnegative integers \(m,n\). The strict departure for positive amplitude concerns the history on the interval.

## Replay

Run the companion with Python 3. It checks the two preconditioned corrections, the flat factor in the prefix bound and both signs of the shifted proper endpoint. If passing exact source files as positional arguments, use the proper-clock, nonlinear constraint and linear operator READMEs in that order.
