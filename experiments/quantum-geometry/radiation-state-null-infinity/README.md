# The pure radiation state restores inverse-square Wick decay at null infinity

Consider the exact spatially flat late radiation solution \(a_0(t)=At\) with the anomaly-cancelling unrotated pure Hadamard state of the massless minimally coupled scalar. Its conformal Wick profile is \(J(t)=Dt-\gamma/t^2\) for \(t\ge\eta_0>0\). Use a compact smooth conformal metric variation \(a_\lambda=a_0(1+\lambda u)\), with \(\operatorname{supp}u\subset\{t>\eta_0\}\). Let \(P=\partial_t^2-\Delta\), and write \(V=t^{-1}P(tu)\) for the first conformal potential variation. We compare the first derivatives of the normalized Wick square \(a_\lambda^2\langle\phi^2\rangle_{\rm ren}\) from this pure incoming state and from the incoming conformal vacuum on the same trial metrics. [Pure exact radiation state](https://github.com/the-omega-institute/trureturing-experiments/blob/4524362b2971de8ba6f0ac5e77aae3be58abdd20/experiments/quantum-geometry/radiation-pure-infrared-anomaly/README.md)

Write \({\cal T}V(v,\omega)=\int_{\mathbb R^3} V(v+\omega\cdot y,y)\,dy\) for the null transform. At \(X=(r+v,r\omega)\), the total first variation from the pure state is
\[
 F_{\rm pure}(r+v,r\omega)
 =r^{-2}\left[c_\hbar\,\partial_v{\cal T}V+
             \frac1{2\pi}{\cal T}\big((\beta-\gamma/t)V\big)\right](v,\omega)
  +o(r^{-2}),
 \qquad c_\hbar=\frac{\hbar}{32\pi^3}.
\]
The constant \(\beta=\int_0^\infty(Dq-J(q))\,dq\) is finite and depends on the state. Compact conformal metric pulses can have every vacuum leading decay exponent \(m+2\), \(m\ge2\), and still have a nonzero inverse-square coefficient in the pure state. [Vacuum null-infinity expansion](https://github.com/the-omega-institute/trureturing-experiments/blob/41e21cd34edf085941772f65ae83b8ae9df48508/experiments/quantum-geometry/radiation-wick-null-infinity/README.md)

## The smooth covariance at null separation

Use \(C\) for the two-point difference of the conformal field \(\chi=a_0\phi\) between the pure state and the conformal vacuum. The commutator is common, so \(C\) is smooth, real and symmetric. For the unrotated pure state denote the radial position departure by \(a_\Delta(k)=A_k-\mathfrak h k\) and the diagonal difference by \(d(k)=B_k-A_k\). The cross entry is zero. The free Wick profile at all real conformal time arguments is
\[
 J(q)=\int_0^\infty\left[a_\Delta(k)+d(k)\sin^2(kq)\right]\,dk .
\]
At two times the mode covariance difference is
\[
 a_\Delta(k)\cos(k(t-s))+
 \frac{d(k)}2\left[\cos(k(t-s))-\cos(k(t+s))\right].
\]
Write it as a stationary profile plus the pairing profile using
\(\mathcal F(q)=\int a_\Delta(k)\cos(2kq)dk-J(q)\). Angular averaging supplies the normalized integral over the centered interval of length \(\rho=|x-y|\) in each profile. This follows from \(\rho^{-1}\int_{q-\rho/2}^{q+\rho/2}e^{2ikz}dz=e^{2ikq}\sin(k\rho)/(k\rho)\). The subtracted cosine provides two factors of \(k\) near zero on any fixed finite interval, which justifies the averaging with the infrared density \(d\). On the future null relation \(t=s+\rho\) the intervals are exactly \([0,\rho]\) and \([s,s+\rho]\), giving
\[
 C(t,x;s,y)=\frac1\rho\left[\int_0^\rho\mathcal F(q)\,dq+\int_s^{s+\rho}J(q)\,dq\right].
\]
The angular identity only uses the moment and infrared assumptions of the individual covariance and the vacuum. [Covariance profile and angular averaging](https://github.com/the-omega-institute/trureturing-experiments/blob/5506ac4fd1383770671a20622a3280fcf7836800/experiments/quantum-geometry/radiation-causal-weyl-observation/README.md)

In this pure reference, \(A_k=O(k^4)\) at zero, so \(a_\Delta(k)/k\) is bounded there and integrable at infinity by the vacuum-subtracted moment estimates. Hence the integral up to \(\rho\) of the cosine term in \(\mathcal F\) is \(\frac12\int(a_\Delta/k)\sin(2k\rho)\,dk=o(1)\). The exact tail of \(J\) gives
\[
 \int_0^\rho\mathcal F(q)\,dq=-D\rho^2/2+\beta+o(1),\qquad
 \int_s^{s+\rho}J(q)\,dq=D(s\rho+\rho^2/2)-\gamma/s+\gamma/(s+\rho).
\]
Therefore \(C(t,x;s,y)=Ds+(\beta-\gamma/s+o(1))/\rho\) along the future null relation, uniformly for \(s\) in the compact time range of the source.

## Cancel the Wick-slope term

Subtracting the two state responses cancels the geometric Wick subtraction. In conformal variables their difference solves the perturbed flat-potential equation in both slots with the same smooth incoming covariance difference. Linearizing the two slots and taking coincidence gives \(2\int G_0(X,Y)V(Y)C(X,Y)\,dY\), where \(G_0\) is the flat retarded wave kernel \(\delta(t-s-\rho)/(4\pi\rho)\). The products and the diagonal are defined directly on smooth \(C\). Integrating in \(s\) leaves \(1/(2\pi)\) times the spatial integral of \(VC/\rho\) evaluated at \(s=t-\rho\).

The term \(Ds\) in \(C\) gives \(2D G_0*(tV)\) exactly. Because \(tV=P(tu)\), its retarded value is \(2Dtu\) by uniqueness and vanishes outside the compact pulse. The remaining integrand has a \(\rho^{-2}\) factor. At fixed \(v\), \(\rho/r\to1\) and \(t-\rho\to v+\omega\cdot y\) uniformly over the compact spatial support. The covariance error is uniform when \(V(t-\rho,y)\) is nonzero. Compact support and dominated convergence now give the state correction \(\frac1{2\pi}{\cal T}((\beta-\gamma/t)V)\) at inverse-square order. Adding the vacuum coefficient proves the formula. This first-order smooth state correction samples only null-related source points.

For \(m\ge2\), choose a nonnegative nonzero smooth compact \(h\) supported in \(t>\eta_0\) and use the compact metric pulse
\[
 tu=P^{m-1}(th)-2m P^{m-2}\partial_t h .
\]
Then \(V=P^m h\) and \({\cal T}V=0\). The first vacuum coefficient occurs at \(r^{-m-2}\), because \({\cal T}h\ne0\). The pure state has the coefficient \(-\gamma\, {\cal T}(V/t)/(2\pi)\) at \(r^{-2}\). In fact at every \(\omega\),
\[
 \int_{\mathbb R}{\cal T}(V/t)(v,\omega)\,dv
 =\int_{\mathbb R^{1+3}}h(t,y)\frac{(2m)!}{t^{2m+1}}\,dt\,dy>0.
\]
Here the null transform's time shift preserves the integral, \(P^m\) is moved to \(1/t\) by integration by parts on the compact support, and the spatial derivatives vanish. This proves the coefficient is nonzero for each observation direction. Its contribution comes from the inverse-square term in the exact radiation Wick profile.

## Replay

Run `python3 -B ch39-radiation-state-null-infinity.py`. The companion checks the null covariance cancellation and verifies the sign for compact time and space fixtures in the wave-operator range. Supply the pinned pure reference, angular covariance and vacuum null-infinity READMEs in that order if the neighboring files have changed.
