# Radiation covariance from equal-time Wick-square pairs

Use the centered homogeneous isotropic Gaussian states and common exact radiation background \(a(t)=At\) of the local Weyl comparison. The spectral moment and incoming-energy hypotheses are the same. The states have a common conformal Wick profile \(J_{\rm late}\) for \(t\ge\eta_0\). On this background, the exact trace equation with radiation gives
\[
 J_{\rm late}(t)=C t^2+D t-\gamma/t^2,\qquad \gamma=\frac{\mathfrak h}{360}>0,\quad \mathfrak h=\frac{\hbar}{4\pi^2}.
\]
In particular \(J_{\rm late}'\) cannot vanish identically on any open interval, since \(J_{\rm late}'''=24\gamma/t^5\). The argument below uses exactly this property of the common late profile. [Radiation trace equation](https://github.com/the-omega-institute/trureturing-experiments/blob/e7b7e06e7f466343517e087b74a98a56bc945c2c/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md) · [Local Weyl observations](https://github.com/the-omega-institute/trureturing-experiments/blob/91f88eb5c0c2d6234f43035c15db590238058d63/experiments/quantum-geometry/radiation-causal-weyl-observation/README.md)

Fix \(\eta_0<i<s_*<T\) and let \(C_T=\{(t,x):s_*<t<T,\ |x|<T-t\}\). The centered connected two-point functions of \(:\!\phi^2\!:\) agree at every equal-time separated pair in \(C_T\) if and only if the local Weyl expectations agree in \(C_T\). By the covariance reconstruction this is also equivalent to agreement of all nearby retarded homogeneous metric histories through \(T\) for signed smooth prescribed energy probes.

## The squared correlation determines the sign

Write \(W_j(t,R)\) for the physical scalar two-point function at equal conformal time \(t\) and comoving separation \(R>0\), with \(j=1,2\). It is real at distinct equal-time points because the commutator vanishes at spacelike separation. With the common normal-ordering convention the connected Wick-square two-point function is \(2W_j(t,R)^2\). Subtracting the product of the one-point expectations leaves the two cross contractions. Either point may be surrounded by a small spacetime neighborhood that is spacelike separated from the other. The cross contractions are then smooth and point values can be obtained by shrinking separated smears. There is no coincident-point product in the observable.

To recover the sign, set \(\delta=R/2\), \(q=t-\delta\), and write
\[
 M_j(q,\delta)=2\delta\,a(q+\delta)^2 W_j(q+\delta,2\delta),
 \qquad \Omega=\{\delta>0,\quad q+\delta>s_*,\quad q+2\delta<T\}.
\]
Every point of \(\Omega\) is realized by two opposite points of spatial radius \(\delta\) in the equal-time slice. The absolute conformal-vacuum covariance at separation \(R\) is \(\mathfrak h/R^2\). Apply the two-profile angular formula to each state's vacuum-subtracted covariance. This yields
\[
 M_j(q,\delta)=\frac{\mathfrak h}{2\delta}+2\int_0^\delta F_j(v)\,dv+\int_q^{q+2\delta}J_j(v)\,dv,
 \qquad F_j(v)=\frac12\int_0^\infty\!\frac{E_j(k)}{k^2}[\cos(2kv)-1],dk . \tag{1}
\]
Here \(J_j\) is the free conformal Wick profile relative to the conformal vacuum, used at all real transform arguments. The constant of vacuum subtraction is fixed by the convention \(J_{\rm vac}=0\). The integral for \(F_j\) is absolutely convergent by \(|1-\cos(2kv)|\le2k^2v^2\). Its first two derivatives are controlled by \(2|v| E_j(k)\) and \(2E_j(k)\), respectively. The pairing profile is regular by the same radial moment and low-frequency hypotheses as in the two-point formula. Consequently (1) can be differentiated on \(\Omega\).

Equality of the connected pair correlations gives \(M_1^2=M_2^2\). If the signs differ at some point where \(M_1\ne M_2\), continuity gives an open neighborhood on which \(M_1+M_2=0\). But on \(\Omega\), with \(q+2\delta>s_*\), (1) implies
\[
 \partial_\delta\partial_q(M_1+M_2)(q,\delta)=4J_{\rm late}'(q+2\delta).
\]
The image of that open neighborhood under \((q,\delta)\mapsto q+2\delta\) contains an open interval, contradicting the late trace profile. Thus \(M_1=M_2\) on the entire chart, including their zeros. The equal-time covariance recovery then gives the full two-window equivalence. In the other direction the common local scalar covariance immediately gives equality of the separated Wick-square correlations. [Equal-time inverse and Weyl equivalence](https://github.com/the-omega-institute/trureturing-experiments/blob/91f88eb5c0c2d6234f43035c15db590238058d63/experiments/quantum-geometry/radiation-causal-weyl-observation/README.md)

The result uses only separated pair correlations of the Wick square.

## Replay

~~~sh
python3 -B ch39-radiation-wick-square-observation.py
~~~

The replay checks the Wick factor, the mixed derivative of (1), and an exact sign test using a finite rectangle inside the accessible chart. Supply the pinned local Weyl and infrared README paths in that order if the neighboring files differ from the cited revisions.
