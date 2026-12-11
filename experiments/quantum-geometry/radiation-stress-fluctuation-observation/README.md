# Transverse stress fluctuations recover the radiation covariance

Use the common exact spatially flat radiation background and centered homogeneous isotropic Gaussian states of the local Weyl comparison. The free scalar is massless and minimally coupled. The states share the late conformal Wick profile and incoming energy under the same spectral moment conditions. Fix the observation cone \(s_*<t<T,\ |x|<T-t\). [Weyl and metric comparison](https://github.com/the-omega-institute/trureturing-experiments/blob/5506ac4fd1383770671a20622a3280fcf7836800/experiments/quantum-geometry/radiation-causal-weyl-observation/README.md) · [Late radiation trace](https://github.com/the-omega-institute/trureturing-experiments/blob/e7b7e06e7f466343517e087b74a98a56bc945c2c/experiments/quantum-geometry/radiation-infrared-anomaly-cancellation/README.md)

Take two distinct equal-time points with separation along the first spatial axis. Let \(W_j(t,R)\) be the physical scalar two-point function. At spacelike separation it is real and smooth. The point-split transverse shear component in comoving coordinates is \(T_{23}=:\!(\partial_2\phi)(\partial_3\phi)\!:\) up to a local scalar term, since the spatial metric has \(g_{23}=0\). Centering removes that term. Isotropy gives
\[
 D_{22}^{(j)}=D_{33}^{(j)}=-\frac{\partial_R W_j}{R},\qquad D_{23}^{(j)}=D_{32}^{(j)}=0,
\]
where \(D_{ab}=\partial_{x^a}\partial_{y^b}W_j\). The two Wick cross contractions therefore give
\[
 \langle T_{23}(x)T_{23}(y)\rangle_{j,c}=
 D_{22}^{(j)}D_{33}^{(j)}+D_{23}^{(j)}D_{32}^{(j)}=
 \left(\frac{\partial_R W_j(t,R)}{R}\right)^2. \tag{1}
\]
The value is recovered using spacetime smears in separated spacelike neighborhoods. The ordinary and half-anticommutator connected values agree there under the common point-splitting convention. Measurements restricted to null projections can also recover (1). Use \(\ell=\partial_t+\partial_2\) at the first point, and in turn \(m=\partial_u+\partial_2,\partial_u-\partial_2,\partial_u+\partial_3\) at the second. All projected time-space mixed derivatives vanish by isotropy at this separation. With \(A=\partial_t\partial_u W\) and \(B=-\partial_R W/R\), the three connected correlations are \(C_+=2(A+B)^2\), \(C_-=2(A-B)^2\), \(C_\perp=2A^2\). Hence \(B^2=(C_++C_--2C_\perp)/4\).

The equal-time covariance formula from the Wick-square experiment, with \(\delta=R/2\) and \(q=t-\delta\), is
\[
 M_j(q,\delta)=2\delta a(t)^2W_j(t,2\delta)=\frac{\mathfrak h}{2\delta}+2\int_0^\delta F_j(v)dv+\int_q^{q+2\delta}J_j(v)dv . \tag{2}
\]
This formula is absolutely defined by the energy density and the regular pairing profile. Write \(\Omega=\{\delta>0,\ q+\delta>s_*,\ q+2\delta<T\}\). If (1) agrees for both states and the signed radial derivatives differ at a point in \(\Omega\), continuity gives an open rectangle in \((t,\delta)\) on which \(\partial_R(W_1+W_2)=0\). Thus the left side of (2) summed over the states has the form \(\delta L(t)\) on that rectangle. Applying \(\partial_q\) and then \(\partial_\delta\) at fixed \(q\) gives \(L'(t)+\delta L''(t)\), because \(t=q+\delta\). Two more derivatives in \(\delta\) at fixed \(t\) annihilate this expression. However, the same first mixed derivative applied to the right side gives \(4J_{\rm late}'(q+2\delta)\), whose second \(\delta\) derivative at fixed \(t\) equals \(4J_{\rm late}'''(t+\delta)=96\gamma/(t+\delta)^5>0\). The exact inverse-square anomaly term therefore rules out an open sign disagreement. [Wick-square and absolute covariance formula](https://github.com/the-omega-institute/trureturing-experiments/blob/9157a6c1275fbf71950f6f22b5a1cc096f1a37a0/experiments/quantum-geometry/radiation-wick-square-observation/README.md)

The two states have equal signed radial derivatives throughout the allowed interval at each \(t\). The smooth difference \(W_1-W_2\) at \(R=0\) is fixed by the common diagonal Wick profile and vanishes. Integrating in \(R\) thus gives equality of the separated equal-time covariance. The equal-time inverse gives equality of the entire local Weyl restrictions and the nearby finite-horizon homogeneous metric maps under the same source hypotheses. Conversely, equality of the local Weyl states gives equality of the two-point distributions there and hence of their separated shear correlations by Wick's rule. This result concerns stress correlations of the free field on the common classical background.

## Replay

~~~sh
python3 -B ch39-radiation-stress-fluctuation-observation.py
~~~

The replay checks the transverse derivative contraction, null projection identity and nonvanishing mixed derivative of the late inverse-square trace profile. Supply the pinned Weyl, Wick-square and infrared README paths in that order if the neighboring files differ from the cited revisions.
