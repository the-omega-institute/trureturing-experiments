# Spatial diameter determines the radiation covariance threshold

Consider the spatially flat radiation background \(g_0=(At)^2(-dt^2+dx^2)\) for \(t>\eta_0>0\), and the massless minimally coupled scalar. Compare two centered homogeneous isotropic quasifree Hadamard states of the radial covariance reconstruction class with common incoming normalization and late free Wick profile. Write \(F\) for their even stationary profile difference, \(G\) for their pairing profile difference, and \(C(Y,Z)\) for their smooth conformally scaled two-point difference. For \(Y=(s,y)\), \(Z=(u,z)\), and \(\rho=|y-z|>0\), the kernel is
\[
 C(Y,Z)=\frac{1}{\rho}\left[
 \int_{(s-u-\rho)/2}^{(s-u+\rho)/2}F(q)\,dq+
 \int_{(s+u-\rho)/2}^{(s+u+\rho)/2}G(q)\,dq
 \right].
\]
It has its continuous value at zero separation, and \(G(q)=0\) for \(q\ge\eta_0\). [Radial covariance formula](https://github.com/the-omega-institute/trureturing-experiments/blob/5506ac4fd1383770671a20622a3280fcf7836800/experiments/quantum-geometry/radiation-causal-weyl-observation/README.md)

Fix \(s_*>\eta_0\) and a nonempty bounded open set \(U\subset\mathbb R^3\), with diameter \(D=\sup_{y,z\in U}|y-z|\). A metric trial is smooth and globally hyperbolic with common temporal Cauchy time \(t\), and it agrees with \(g_0\) off \(\mathcal U=[s_*,\infty)\times\overline U\). Transport the two scalar states from an incoming slice before onset. The following are equivalent.

1. \(F\equiv0\) and \(G(q)=0\) for all \(q\ge s_*-D/2\).
2. Every trial gives equal local Weyl expectations near each observation event at or after onset and equal point-split mean stress there.
3. Every trial gives equal renormalized one-point Wick-square expectation at each observation event after onset.

For the converse from condition 3, it suffices to use the first and mixed second Wick-square variations of compact conformal metric perturbations supported in the interior of \(\mathcal U\). The observation event can be anywhere in space. The result includes disconnected \(U\).

## Finite-prefix causal geometry

On each finite prefix the compactness of \(\overline U\) and the temporal coordinate give a finite coordinate speed bound \(V\ge1\), with bound \(1\) outside \(\mathcal U\). For a causal curve from \(Y=(s,y)\in\mathcal U\) to \(X=(t,x)\), take its last point \(E=(s+d,e)\) in \(\mathcal U\). Both \(y,e\) belong to \(\overline U\), so \(|e-y|\le D\). Also \(|e-y|\le Vd\), and \(|x-e|\le t-s-d\). Optimizing over \(d\ge0\) gives
\[
 |x-y|\le t-s+D(1-1/V),\qquad
 (t+s-|x-y|)/2\ \ge\ s_*-D/2+D/(2V).
\]
This argument permits arbitrarily many exits and reentries on the prefix. The diameter of \(\overline U\) equals \(D\). For pairs in \(\mathcal U\times\mathcal U\) the lower pairing endpoint is at least \(s_*-D/2\).

Under condition 1, the free \(C\) vanishes on \(\mathcal U\times\mathcal U\), including all derivatives there by smoothness and density of \((s_*,\infty)\times U\). It vanishes near pairs \((X',Y)\) with \(X'\) sufficiently near \(X\) and \(Y\in J^-_g(X)\cap\mathcal U\), by the strict finite-prefix margin. It also vanishes near the diagonal at \(X\). These three conditions give the exact retarded transport conclusion of the fixed-ball proof. Its argument cuts off each retarded correction beyond the observation prefix and expands the exact Cauchy transport in the two covariance slots. The cutoff corrections still have compact spatial support, now in \(\overline U\). The zero kernel on an open product near each diagonal gives equality of all the derivatives used in the common point-split prescription. [Fixed-ball Cauchy transport and local stress](https://github.com/the-omega-institute/trureturing-experiments/blob/e0a4d4d5aa519ab082c48c82cc2a6234205a4aa1/experiments/quantum-geometry/radiation-spatial-tube-covariance/README.md)

## Inversion using patches in separate components

For each observation \(X=(T,x)\), let \(\Gamma\) be its background past cone. Set \(v=T-t-|y-x|\). For a compact conformal metric direction \(u=vh\) in a cone collar away from the vertex, the first potential direction is \(V_u=t^{-1}P_0(tu)\), where \(P_0=\partial_t^2-\Delta\). On \(\Gamma\), with \(r=T-t\), it obeys
\[
 V_u|_\Gamma=-\frac{2}{tr}\partial_t(trh|_\Gamma),\qquad
 d\mu_X=\frac{r}{4\pi}\,dt\,d\omega.
 \tag{1}
\]
Here \(\partial_t\) along the cone holds the direction \(\omega\) fixed. Any smooth trace of \(h\) supported in a compact cone patch over \(U\) is realizable by a transverse collar extension. The first variation is \(2\int_\Gamma V_u(Y)C(X,Y)\,d\mu_X(Y)\). It therefore imposes \(\partial_t[C(X,Y)/t]=0\) on that patch. Choose \(y_0\in U\) and, for arbitrary \(s>s_*,\ell>0\), set \(Y=(s,y_0)\) and \(X=(s+\ell,y_0+\ell e_1)\). As \(Y\) varies along that generator with \(X\) fixed, \(C(X,Y)=c(T-t)\), where \(c(l)=l^{-1}\int_0^l F\). The pairing interval lies above \(\eta_0\). The identity becomes \(s c'(\ell)+c(\ell)=0\). Applying it at two \(s\) for each \(\ell\) gives \(F=0\). [Compact cone directions and Wick variations](https://github.com/the-omega-institute/trureturing-experiments/blob/e0a4d4d5aa519ab082c48c82cc2a6234205a4aa1/experiments/quantum-geometry/radiation-spatial-tube-covariance/README.md)

With \(F=0\), \(C(X,Y)=0\) for every \(Y\) in the background causal past of \(X\) after onset. Same-slot second variations vanish for that reason. For two conformal directions \(u=vh,\ w=vj\), the mixed potential direction \(-uV_w-wV_u\) has zero cone trace. Only the cross-slot variation \(2\int V_u(Y)V_w(Z)C(Y,Z)\,d\mu_X(Y)d\mu_X(Z)\) survives. Substitute (1) twice and integrate by parts in the two independent times \(s,u_2\). Here \(u_2\) denotes the time of \(Z\). The factors \(s(T-s)h\) and \(u_2(T-u_2)j\) are arbitrary compact tests in their respective patches. Vanishing of all readings implies
\[
 \partial_s\partial_{u_2}\!\left(\frac{C(Y,Z)}{s u_2}\right)=0.
 \tag{2}
\]
This holds for all angular pairs of the patches, since the cone kernel difference is smooth there. The two directions vary independently, with each collar staying in its own patch of \(U\).

Take spatial points \(y_0,z_0\in U\) with distance \(d>0\). Define \(x=(y_0+z_0)/2\) and \(e=(y_0-z_0)/d\). On opposite rays of the cone from \(X=(T,x)\), put
\[
 Y=(s,x+(T-s)e),\qquad Z=(u_2,x-(T-u_2)e).
\]
For such rays \(\rho=2T-s-u_2\), so the pairing interval is \([q,T]\) with \(q=s+u_2-T\). Define \(I(q)=\int_q^\infty G(p)\,dp\), which is finite for each finite \(q\) by the upper support. On the chosen cones \(T>s_*>\eta_0\), and
\[
 C(Y,Z)=h_T(q),\qquad h_T(q)=I(q)/(T-q).
\]
Multiplying (2) by \(s^2u_2^2\) gives the equation
\[
 s u_2 h_T''(q)-(q+T)h_T'(q)+h_T(q)=0.
 \tag{3}
\]

For an arbitrary \(q_0>s_*-D/2\), choose the two interior points with \(d>0\) large enough that \(s_0=q_0+d/2>s_*\), and put \(T_0=q_0+d\). At \(s=u_2=s_0\) the two rays pass through \(y_0,z_0\) respectively at positive separation \(T_0-s_0=d/2\) below the vertex. By openness, there are product intervals around \((T_0,q_0,0)\) in \((T,q,z)\) for which
\[
 s=(T+q)/2+z,\qquad u_2=(T+q)/2-z
\]
keep the two cone points over \(U\), after onset and strictly below their vertex. Fix \(T,q\) in these intervals. Taking \(z=0\) and any fixed sufficiently small nonzero \(z\) changes \(s u_2\) in (3) without changing its other coefficients. Subtraction gives \(h_T''(q)=0\). Thus \(h_T\) is affine on a common open \(q\) interval. The remaining equation in (3) gives \(h_T(q)=c_T(q+T)\), and hence
\[
 I(q)=c_T(T^2-q^2).
\]
Two distinct positive values of \(T\) from the product interval give the same \(I\) there. Comparing polynomial coefficients forces both \(c_T\) to vanish. Thus \(I=0\) near \(q_0\), and \(G(q_0)=-I'(q_0)=0\). Continuity gives the closed endpoint. This proves necessity for every bounded open \(U\).

## Disconnected replay

Take \(U=B_{1/2}(-2e_1)\cup B_{1/2}(2e_1)\), \(s_*=3\), and \(\eta_0=2\). Its diameter is \(5\), so the visible pairing endpoint is \(1/2\). Each individual ball has diameter \(1\) and its endpoint is \(5/2\). The exact replay uses opposite patches in the two distinct balls to reach \(q=1\). The local sample primitive near \(1\) has \(I(q)=T_1^2-q^2\) with \(T_1=11/2\). It makes (3) vanish on the first observation cone. Taking \(T_2=45/8\) and using the same primitive, the equation responds to both the shift of vertex time and the imbalance of the two source times. All source samples stay in the two open balls. A smooth cutoff equal to one near the sample pairing time extends the primitive to vanish above \(\eta_0\). The replay checks the local primitive and the causal bounds with rational arithmetic.

Run `python3 ch39-radiation-spatial-diameter.py` from this directory.
