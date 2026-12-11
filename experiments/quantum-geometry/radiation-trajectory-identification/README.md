# Identifying the radiation spectrum from one metric trajectory

Use the spatially flat continuum radiation solution with the same incoming minimally coupled massless scalar model, classical radiation normalization and local gravitational couplings. Restrict the incoming states to a conformal vacuum plus a smooth nonnegative radial Gaussian velocity spectrum \(f\) with all nonnegative moments finite. Require the same late conformal Wick square \(J_f(\eta)=D\eta-\gamma/\eta^2\) for \(\eta\ge\eta_0>0\) and the same conformal energy \(\tfrac12\int f\). Set \(I_f(\tau)=\int_0^\tau J_f(\xi)\,d\xi\). The exact-background linear constraint for \(V=u''+2u'/\eta\) has a common operator except for the ordinary causal kernel \(-4I_f(\eta-s)/\mathfrak h\), with \(\mathfrak h=\hbar/(4\pi^2)\). [Exact-background operator](https://github.com/the-omega-institute/trureturing-experiments/blob/c89032848851efab7fe7944eef9e239d5623f699/experiments/quantum-geometry/radiation-exact-background-growth/README.md) · [Positive spectrum construction](https://github.com/the-omega-institute/trureturing-experiments/blob/e7b7e06e7f466343517e087b74a98a56bc945c2c/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md)

## Exact observation horizon

Fix a nonzero compact smooth conformal-energy source \(S\le0\) and \(s_*=\inf\operatorname{supp}S\). Start late enough that the positive Volterra comparison applies for the candidate states. For either candidate the response \(V\), extended by zero in its incoming history, has \(\inf\operatorname{supp}V=s_*\). This follows from causality and the strictly negative integrated source at each time after \(s_*\).

Suppose the two relative metric trajectories \(u_1,u_2\) agree up to \(R\). Their \(V\) agree there. Subtracting the two constraints with that common history yields \((Q*V)(t)=0\) for \(t\le R\), with \(Q=I_{f_1}-I_{f_2}\) on positive lags and zero on negative lags. To apply the Titchmarsh convolution theorem, truncate \(V\) beyond \(R\) and truncate \(Q\) beyond \(R-s_*\). These compactly supported \(L^1\) functions give the same convolution up to \(R\). The theorem adds the left support endpoints of the two functions. Thus \(Q=0\) on \(0<\tau<R-s_*\). The zero case for either truncated factor gives the same conclusion when \(R>s_*\). [Titchmarsh's convolution theorem](https://doi.org/10.1112/plms/s2-25.1.283)

At \(R=s_*+\eta_0\) this forces \(Q\equiv0\). Indeed \(Q\) is continuous and \(Q'=J_{f_1}-J_{f_2}=0\) after \(\eta_0\). The identity \(J_f''(\tau)=2\int_0^\infty f(k)\cos(2k\tau)\,dk\) and Fourier uniqueness give \(f_1=f_2\).

For each \(R<s_*+\eta_0\), place a nonzero smooth Gevrey order-two bump in \((\max(0,R-s_*),\eta_0)\) and use it as a prescribed positive-lag difference of \(I_f\). Its odd extension makes its derivative even. Cosine inversion of its third derivative gives a signed spectral perturbation. The Gevrey decay \(O(e^{-c\sqrt{k}})\) lets a sufficiently small multiple preserve positivity against the infrared construction's positive envelope. The perturbation has zero integral and leaves the late \(J_f\) unchanged. The responses agree through \(R\) by the causal equation because the lag difference cannot act by that time. Hence the identification horizon is sharp over this family.

## Instability at the identifying horizon

Choose a baseline spectrum from the exact construction with \(f\ge f_0>0\), where \(f_0(k)\ge c e^{-Ck^{1/4}}\) for \(k\ge1\). Fix a nonzero Gevrey order-two bump \(h\) supported inside \((0,\eta_0)\). Prescribe the positive-lag differences
\[
 Q_N(\tau)=\varepsilon_N h(\tau)\cos(N\tau),\qquad
 \varepsilon_N=c_0 e^{-N^{1/3}},
\]
and extend them oddly for cosine inversion of \(Q_N'''\). This extension is smooth since \(h\) vanishes near zero. The perturbation has zero integral and the family shares the same late Wick square and energy. To retain positivity, divide the absolute spectral perturbation by \(f_0\). Frequency modulation gives two shifts by \(\pm N\) of the transform of the odd envelope. The third derivative increases the transform by at most \(C(1+k)^3\). The estimate
\[
 \sup_{k\ge0}\frac{(1+k)^3e^{-c|2k\pm N|^{1/2}}}{f_0(k)}
 \le C_1(1+N)^3 e^{C_2(1+N)^{1/4}}
\]
follows from \(k\le (N+|2k\pm N|)/2\) and the bound on \(f_0\). A fixed sufficiently small \(c_0>0\) makes the new spectra positive. The \(Q_N\) tend to zero in every fixed derivative norm.

On any fixed finite observation interval, \(V_N\) are uniformly bounded in every fixed \(C^j\) norm. The common exponentially weighted fixed point of the causal inverse gives this estimate. In each such norm only finitely many kernel derivatives enter, and they are uniformly bounded for the perturbed kernels. The vanishing incoming jets give smooth zero extension before the starting time. For \(t\) in the observation interval, the compact lag integral can be written
\[
 (Q_N*V_N)(t)=\varepsilon_N\int h(\tau)\cos(N\tau)V_N(t-\tau)\,d\tau .
\]
Integrating by parts in \(\tau\) any fixed number \(j\) of times bounds its \(C^m\) norm by \(C_{m,j}\varepsilon_N N^{-j}\), since \(h\) is compactly supported and the smooth zero extension handles \(t-\tau\) in the incoming region. The difference \(V_N-V\) is the causal inverse for the baseline equation applied to a fixed multiple of this integral. That inverse is bounded in the stated \(C^m\) norms on a finite interval. Applying the fixed positive integral for \(u\) yields the same estimate for \(u_N-u\).

The envelope is bounded away from zero on some lag subinterval, which contains a maximum of \(|\cos(N\tau)|\) for every sufficiently large \(N\). Thus \(\|Q_N\|_\infty\ge c\varepsilon_N\). There is no local Lipschitz estimate from a fixed finite \(C^m\) trajectory norm to the uniform norm of the recovered \(I_f\), even for any fixed finite observation window extending beyond the identifying horizon.

## Replay

The companion checks the delayed onset in an exact rational convolution and tests finite-order oscillatory averaging on a compact envelope. The proof uses the positive radiation operator and the compact-support convolution theorem for the continuous observation horizon.

~~~sh
python3 -B ch39-radiation-trajectory-identification.py
~~~
