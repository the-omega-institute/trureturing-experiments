# Massive state preparation on the anomaly-corrected radiation tail

Let \(u=\eta-\eta_*>0\), and let \(a_{\mathrm{conf},\beta}\) denote the expanding radiation branch sourced by ideal classical radiation and the conformal anomaly, with zero total cosmological constant and zero total \(\Box R\) coupling. Here \(A>0\) is fixed and \(\beta=-16\pi G b'\) multiplies \(H^4\) in \(H^2-\beta H^4=A^2/a^4\). Normalize the late conformal translation so that, at fixed \(u\),
\[
 a_{\mathrm{conf},0}=Au,\qquad
 \left.\partial_\beta a_{\mathrm{conf},\beta}\right|_0=-\frac{1}{6Au^3}.
\]
This is the branch already used for compact tensor returns. [Exact homogeneous branch and its conformal-time expansion](https://github.com/the-omega-institute/trureturing-experiments/blob/67b742017742393aace6a7346c0afe0bcc6469d3/experiments/quantum-geometry/anomaly-radiation-tt-return/README.md)

Fix \(0<u_0<u_1<u_2\) and a real smooth ramp \(g\) that equals zero on \(u\le u_1\), equals one on \(u\ge u_2\), and has values in \([0,1]\). On \(u>u_0\) prescribe
\[
 a_\beta=Au+g(u)(a_{\mathrm{conf},\beta}-Au).
\]
For sufficiently small \(|\beta|\), the scale factor is positive and agrees with the branch on the late tail. A fixed massive scalar \((m,\xi)\) uses the classical radiation out-vacuum Cauchy data on the open initial strip where \(a_\beta=Au\). Propagate to the late tail and compare this state with its exact future out vacuum. For some ramps the relative energy has a strictly positive late \(a_\beta^{-3}\) coefficient at order \(\beta^2\). The smooth ramp enters the state prescription and the coefficient. The metric here is prescribed for the massive test field.

## First variation and the exact mixing coefficient

The rescaled mode equation has frequency squared
\[
 \omega_\beta^2=k^2+m^2a_\beta^2+(6\xi-1)a_\beta''/a_\beta .
\]
Put \(\omega=\omega_0=\sqrt{k^2+(mAu)^2}\) and \(h=\partial_\beta a_\beta|_0=-g/(6Au^3)\). The potential derivative is
\[
 V_1=2m^2Au\,h+(6\xi-1)\frac{h''}{Au}.
\]
It vanishes on the initial strip, and on \(u\ge u_2\) it equals \(-m^2/(3u^2)-2(6\xi-1)/(A^2u^6)\). Put \(V_\beta=\omega_\beta^2-\omega^2\). It is \(C^2\) in \(\beta\) in \(L^1(du)\) and its first two \(\beta\) derivatives have \(u\) derivatives \(O(u^{-2-j})\) at order \(j\). For the tail this follows from the analytic expansion in \(\beta/(A^2u^4)\) of the rationalized Friedmann root and its conformal-time quadrature. The inverse near the classical branch follows by the implicit function theorem, uniformly for \(u\ge u_0\) after reducing the parameter interval. The ramp supplies a smooth compact transition.

Let \(v\) be the classical unit-Wronskian out mode, with \(v\bar v'-v'\bar v=i\). Use time-dependent coefficients \(a_{\rm mode},b_{\rm mode}\) with \(y=a_{\rm mode}v+b_{\rm mode}\bar v\) and \(a_{\rm mode}'v+b_{\rm mode}'\bar v=0\). The exact equations are \(a_{\rm mode}'=-iV_\beta\bar v y\), \(b_{\rm mode}'=iV_\beta v y\). Their initial data are \((1,0)\). The Volterra kernel is integrable because \(V_\beta\in L^1\) and \(|v|^2\lesssim\omega^{-1}\) for large \(u\). On compact \(u\) intervals this bound holds at large \(k\) by the outgoing estimate and at bounded \(k\) by continuity. Thus the coefficient vector has a finite future limit and is differentiable in \(\beta\). The exact perturbed out basis may have its phase matched to \(v\) at infinity because \(\omega_\beta-\omega\) is integrable. Its coefficient vector tends to \((1,0)\). Therefore, writing \(B_\beta\) for the in state's exact negative-frequency coefficient in that phase convention,
\[
 \left.\partial_\beta B_\beta(k)\right|_0=i\int_{u_0}^\infty V_1(u)v(u,k)^2\,du.
\]

## Uniform high-momentum control

For the exact out solutions of both frequencies, use arbitrarily high even-order trial frequencies \(W_\beta=\omega_\beta(1+O((u\omega_\beta)^{-2}))\) with WKB residual of relative order \((u\omega_\beta)^{-2J-2}\) at truncation order \(2J\). Here \(\omega_\beta\asymp\omega\), \(\partial_u^l\omega_\beta=O(\omega_\beta u^{-l})\), and the same differentiated bounds hold for the residual through two \(\beta\) derivatives. These estimates follow by recursively canceling WKB orders as on pure radiation, since each \(u\) derivative costs \(u^{-1}\) and the recursion only divides by positive powers of the frequency. The exact modes and their first derivatives, normalized by \(W_\beta^{1/2}\) and \(W_\beta^{-1/2}\) respectively, have outgoing WKB errors \(O((u\omega)^{-2J-1})\) uniformly for large \(k\). Indeed the future kernel of the Liouville equation has a coefficient with integral bounded by \(C\int_u^\infty s^{-2J-2}\omega(s)^{-2J-1}\,ds\). This controls the sine row and its cosine derivative row. [Uniform radiation Volterra comparison](https://github.com/the-omega-institute/trureturing-experiments/blob/9edbd64f9b1e9eff28f1f4d9fee0eec01247a0c0/experiments/quantum-geometry/radiation-out-vacuum/README.md)

In \(u\) coordinates the WKB phase has bounded first and second \(\beta\) derivatives because \(\partial_\beta^j W_\beta\) is integrable for \(j=1,2\). Differentiating the same future integral equation gives its error bound for both parameter derivatives. At an initial time inside the shared strip the local WKB frequencies and their derivatives agree exactly, and the phases may be set equal there. The Wronskian projection of the exact mode pair therefore gives \(\sup_{|\beta|<\beta_0}|\partial_\beta^jB_\beta(k)|=O_N((1+k)^{-N})\) for \(j=0,1,2\) and any \(N\). It is equivalent to work with the phase matched at infinity since the phase change has bounded parameter derivatives. The incoming state is Hadamard on the initial strip and hence on the glued metric by propagation. The outgoing state's two-point function differs smoothly on compact time intervals, because \(B_\beta\) is rapid and the modes and their time derivatives grow at most polynomially. [Hadamard local to global theorem](https://inspirehep.net/literature/429538) · [Radiation out vacuum](https://arxiv.org/pdf/2204.05404#page=5)

## A ramp can produce nonzero mixing

Vary \(h\) by a small real compactly supported bump within an open part of the ramp where \(0<g<1\). This can be done by varying \(g\) because \(-1/(6Au^3)\) has no zeros there. The induced change of the Born integral, after two integrations by parts, pairs the bump with
\[
 G(u,k)=2m^2Au\,v^2+(6\xi-1)(v^2/(Au))'' .
\]
For each fixed \(k\) the function \(G\) is complex real-analytic in \(u>0\). Let \(\mu=mA\). The classical WKB expansion at fixed \(k\) gives \(v'/v=-i\mu u+(-ik^2/(2\mu)-1/2)/u+O(u^{-3})\), and the mode equation gives
\[
 \frac{(v^2/(Au))''}{v^2/(Au)}
      =-4\mu^2u^2-4k^2+6i\mu+O(u^{-2}).
\]
The \(u^2\) coefficient of \(G/(v^2/(Au))\) is \(2\mu^2(3-12\xi)\). At its only zero \(\xi=1/4\), the next coefficient is \(-2k^2+3i\mu\ne0\). Hence \(G\) cannot vanish identically on any open interval. A small real bump can change the integral at a fixed \(k>0\). Some admissible ramp then has a nonzero integral at that \(k\), and by continuity on an open set of momenta.

For fixed small \(\beta\), the outgoing estimate on the glued tail gives the same leading nonrelativistic energy per particle \(m\) and a coherence energy smaller by \(O(a_\beta^{-2})\), uniformly after polynomial momentum weights. This follows from the time-uniform WKB bounds, \(\omega_\beta/a_\beta=m+O((1+k^2)a_\beta^{-2})\), and cancellation of the leading complex squares \(v_\beta'^2+\omega_\beta^2v_\beta^2\). The relative density is \(D(\beta)a_\beta^{-3}+O(a_\beta^{-5})\), with
\[
 D(\beta)=\frac{\hbar m\beta^2}{(2\pi)^3}
     \int_{\mathbb R^3}\left|\left.\partial_\beta B_\beta(k)\right|_0\right|^2\,d^3k
          +O(|\beta|^3).
\]
The differentiated rapid estimates justify the integrated Taylor remainder. This establishes a state-dependent massive contribution on the anomaly-corrected conformal tail. Evolution of the metric with this massive stress included is open.

## Replay

Run from this directory.

    python3 ch39-radiation-glued-massive-born.py

The replay compares finite-interval Born quadrature with the change of the negative-frequency Wronskian coefficient under the linearized potential. It checks two smooth ramps with the same late potential. This finite-window verification uses a normalized leading WKB condition at the terminal time. The infinite-time coefficient and its rapid momentum decay follow from the proof.
