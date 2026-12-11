# Recovering the covariance windows with compact conformal metric pulses

Consider the same radiation background and centered homogeneous isotropic quasifree states as in the one-event Wick reconstruction. In particular the two states have a common late free Wick profile and smooth conformal covariance difference \(C\). Fix the observation event \(X=(T,0)\) and onset \(s_*<T\) after the common late profile begins. Use prescribed metrics
\[
 a_{\lambda,\mu}=At(1+\lambda u+\mu w),
 \qquad u,w\in C^\infty_c((s_*,T)\times\mathbb R^3),
\]
and measure the normalized Wick square at \(X\). The perturbation is compact in spacetime and its conformal factor agrees exactly with the background outside its support. Both covariance windows are determined by the first and mixed second amplitude derivatives for these restricted directions. Vanishing of the two windows also suffices for equality of the Wick readout for all small finite compact metric pulses. [One-event reconstruction with prescribed potentials](https://github.com/the-omega-institute/trureturing-experiments/blob/1efb50e732adffe1e6ae44febca9bad01b737b54/experiments/quantum-geometry/radiation-one-point-wick-inverse/README.md)

## Potentials from directions vanishing on the cone

Write \(r=|x|\), \(\omega=x/r\), \(v=T-t-r\), and \(P_0=\partial_t^2-\Delta\). The linear conformal potential of a metric direction \(u\) is \(V_u=t^{-1}P_0(tu)\). On the past null cone of \(X\), use \(s=t\) and \(r=T-s\), with \(s_*<s<T\). For directions \(u=v b\) in a compact collar away from the vertex and onset, the trace of \(V_u\) is
\[
 V_u|_\Gamma=-\frac{2}{s(T-s)}\frac{d}{ds}
    \left[s(T-s)b(s,T-s,\omega)\right].
 \tag{1}
\]
Indeed \(P_0v=2/r\) and \(P_0(vtb)|_{v=0}=-2(\partial_t-\partial_r)(tb)+2tb/r\). The derivative in (1) holds the angular coordinate fixed and follows \(r=T-s\).

Every smooth compact trace \(f(s,\omega)\) with \(\int_{s_*}^T s(T-s)f(s,\omega)\,ds=0\) at each \(\omega\) is realized. Integrate \(-s(T-s)f/2\) up from \(s_*\), divide by \(s(T-s)\), and use this value of \(b\) on the cone. The integral condition makes the result compact in the open time interval. Extend in the normal coordinate with a cutoff supported in a collar of the compact trace support. The collar can stay away from \(r=0\), \(s_*\) and \(T\), so \(u=v b\) is a smooth compact spacetime function. Its trace is zero and (1) applies.

## Compensated cone measurements

On the cone, \(G_0(X,Y)dY=(T-s)ds\,d\omega/(4\pi)\) with \(G_0\) the flat retarded wave kernel. Given a shell concentrating near time \(s_0\in(s_*,T)\), normalize it to have unit integral against \(s(T-s)\,ds\). Subtract another unit shell supported arbitrarily close to \(T\) and multiply by a smooth angular test. The resulting trace obeys (1). For the first derivative, the normalized shell samples \(C(X,Y)/s_0\). The compensating shell samples \(C(X,X)/T=0\) as its support approaches the vertex, because the late diagonal is common. By concentrating the angular test near any \(\omega\) as well, the first-order data determine \(C(X,Y)\) on the whole open cone. Each pulse is fixed when taking its amplitude derivative. The argument uses no uniform bound on the pulse norms as the compensator moves to the vertex.

The recovered \(C(X,Y)\) determines the stationary lag window from the null average \((T-s)C(X,Y)=\int_0^{T-s}F(q)dq\). In particular if the first readouts vanish, \(F=0\) on \([-(T-s_*),T-s_*]\), and \(C(X,Z)=0\) for every \(Z\) in the causal past after onset by the angular formulas and the common late \(G\). The terms with both perturbations in the same covariance slot now vanish. The potential of the exact metric is \((\lambda V_u+\mu V_w)/(1+\lambda u+\mu w)\). Its mixed derivative is \(-uV_w-wV_u\), which vanishes on the cone since each chosen metric direction vanishes there. Its contribution to the first-order Wick functional therefore vanishes as well.

The remaining mixed derivative is \(2\iint G_0(X,Y)G_0(X,Z)V_u(Y)V_w(Z)C(Y,Z)\,dYdZ\). Use a separately compensated test in each variable. In the limit the terms involving either compensator vanish by \(C(X,Z)=C(Y,X)=0\). The surviving term is a nonzero known multiple of \(C(Y,Z)/(su)\) for cone times \(s,u\). Thus vanishing mixed data imply \(C=0\) on the product of the open cone surface with itself. For nonzero data this reconstruction works by subtracting the contributions already known from \(F\), including the same-slot terms and the vertex limits in the compensated measurement. Angular averaging then gives \(\int_{2s-T}^T G(q)dq=0\) from equal-time antipodes and the vanishing lag profile. Differentiating in \(s\) and taking endpoint limits gives \(G=0\) on \([2s_*-T,T]\).

If both windows vanish, \(C\) vanishes on the product of the entire causal cone after onset. The finite trial comparison from the one-event construction applies because the exact compact metric potential is retarded and zero before onset, and the factor is positive for sufficiently small amplitudes. This proves equality of the finite readouts. The converse follows by differentiating at zero. [Angular averaging and the two covariance windows](https://github.com/the-omega-institute/trureturing-experiments/blob/5506ac4fd1383770671a20622a3280fcf7836800/experiments/quantum-geometry/radiation-causal-weyl-observation/README.md)

## Replay

Run `python3 -B ch39-radiation-compact-metric-wick.py`. The companion checks the trace identity, the compensated cone weights, and the first and second readout limits in rational fixtures. Supply the pinned one-event and Weyl observation READMEs in that order if the neighboring copies have changed.
