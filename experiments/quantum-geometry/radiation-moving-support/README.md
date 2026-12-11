# Pairing intervals for moving radiation probes

Use the exact spatially flat radiation metric \(g_0=(At)^2(-dt^2+dx^2)\) for \(t>\eta_0>0\). Compare two centered homogeneous isotropic quasifree Hadamard states of the massless minimally coupled scalar in the radial covariance class, with common late free Wick profile and incoming normalization. Let \(F\) be their even stationary profile difference and \(G\) their pairing profile difference, so \(G=0\) on \([\eta_0,\infty)\). Set
\[
 I(q)=\int_q^\infty G(p)\,dp.
\]
For background events \(Y=(s,y)\), \(Z=(u,z)\) and \(\rho=|y-z|>0\), the conformally scaled two-point difference \(C(Y,Z)\) is the sum of the normalized averages of \(F\) on the interval of length \(\rho\) centered at \((s-u)/2\) and of \(G\) on the interval of length \(\rho\) centered at \((s+u)/2\). Take the continuous limit at zero separation. [Radial two-point formula](https://github.com/the-omega-institute/trureturing-experiments/blob/5506ac4fd1383770671a20622a3280fcf7836800/experiments/quantum-geometry/radiation-causal-weyl-observation/README.md)

Fix \(s_*>\eta_0\) and a nonempty open spacetime region \(\mathcal B\subset (s_*,\infty)\times\mathbb R^3\). Assume \(\overline{\mathcal B}\cap\{t\le T\}\) is compact for every finite \(T\). A trial metric \(g\) is smooth and globally hyperbolic with common temporal Cauchy time \(t\). It equals \(g_0\) off \(\overline{\mathcal B}\). Transport from a common incoming slice at \(i\in(\eta_0,s_*)\). Define the attained lower pairing endpoints
\[
 \mathcal V=\left\{\frac{s+u-|y-z|}{2}:
          (s,y),(u,z)\in\mathcal B,\quad
          \frac{s+u-|y-z|}{2}<\eta_0\right\}.
\]
The trials give equal local Weyl states near each observation event at or after onset, and hence equal local Wick expectations and point-split mean stresses, exactly when
\[
 F=0,\qquad I|_{\mathcal V}=0 .
 \tag{1}
\]
Continuity extends the constraint to \(\overline{\mathcal V}\). The converse needs only equality of first and mixed second Wick-square response to compact conformal metric directions. The observation events range over all space. The set \(\mathcal V\) can have gaps even when the infimum of attainable endpoints is finite.

## Retarded sufficiency

With \(F=0\), any pair \(Y,Z\) after onset sees the \(G\) integral between \(q=(s+u-\rho)/2\) and \((s+u+\rho)/2>\eta_0\). Thus the kernel is \(I(q)/\rho\) when \(q<\eta_0\), and is zero for \(q\ge\eta_0\). The same conclusion holds at \(\rho=0\) by continuity. Condition (1) makes \(C\) vanish on \(\mathcal B\times\mathcal B\), hence on its closure with every derivative by smoothness.

Write \(P_g=a_0^3(-\Box_g)a_0^{-1}\) for the operator on the field scaled by the background factor, \(P_0=\partial_t^2-\Delta\), and \(D=P_g-P_0\). The operator difference is supported in \(\overline{\mathcal B}\). On each finite prefix the exact transport of a free solution is \(f-K_g(Df)\), with \(K_g\) the retarded inverse of \(P_g\). Cut off the source beyond the prefix so it is compact. Finite propagation and Cauchy uniqueness give the formula from the incoming data. [Two-slot retarded Cauchy transport](https://github.com/the-omega-institute/trureturing-experiments/blob/3466375c5b316711803f01d5070f8378c7fca8a3/experiments/quantum-geometry/radiation-spatial-tube-covariance/README.md)

If \(I=0\) everywhere, then \(G=0\) and the result follows immediately. Otherwise let \(b=\sup\{q:I(q)\ne0\}\le\eta_0\). In particular \(I=0\) on \([b,\infty)\), including by continuity at \(b\). For a source point \(Y=(s,y)\in\overline{\mathcal B}\), define
\[
 q_Y(t,x)=\frac{t+s-|x-y|}{2}.
\]
Choose \(q_n\to b\) with \(I(q_n)\ne0\). For each \(t\ge s\), the sphere \(|x-y|=t+s-2q_n\) is disjoint from \(\overline{\mathcal B}\). In fact \(C(Y,(t,x))=I(q_n)/|x-y|\ne0\) on that sphere, while condition (1) gave zero on \(\overline{\mathcal B}\times\overline{\mathcal B}\). The same exclusion holds for a neighborhood of each sphere by continuity of \(I\). It follows that \(g=g_0\) on these spheres, and by continuity on the limiting sphere \(|x-y|=t+s-2b\). Its radius is positive since \(s\ge s_*>\eta_0\).

On a fixed finite prefix ending at \(L\), write the conformally rescaled metric \(a_0^{-2}g\) with lapse \(\alpha\), shift \(\beta\), and spatial metric \(h\). A causal curve parametrized by \(t\) obeys
\[
 |\dot x|\le v_g(t,x)=|\beta|+\frac{\alpha}{\sqrt{\lambda_{\min}(h)}} .
\]
This speed bound equals \(1\) on the limiting sphere. It is uniformly spatially Lipschitz on the prefix. The metric equals the rescaled background outside a compact spatial region, and on that region its lapse, shift and spatial metric are smooth, with the minimum eigenvalue bounded away from zero. The minimum eigenvalue is Lipschitz in the spatial matrix. Project \(x\) radially onto the limiting sphere at the same time \(t\). The distance to the sphere is \(2|q_Y(t,x)-b|\), also at \(x=y\) by taking any radial direction. Thus \(v_g(t,x)\le 1+2K|q_Y(t,x)-b|\), where \(K\) is the common Lipschitz constant independent of \(Y\) on the prefix.

Along a \(g\)-causal curve starting at \(Y\), \(q_Y\) is absolutely continuous, with \(q_Y'\ge (1-|\dot x|)/2\) almost everywhere. As long as \(q_Y\ge b\), this implies \(q_Y'\ge-K(q_Y-b)\). At the start, \(q_Y=s>b\). Integration excludes a first hit of \(b\) and gives a uniform margin at every \(X=(t,x)\) reached on the prefix:
\[
 q_Y(X)-b\ \ge\ (s-b)e^{-K(t-s)}\ \ge\ (s_*-b)e^{-K(L-s_*)}>0 .
 \tag{2}
\]
Here the fixed positive \(s_*-\eta_0\) suffices even if \(b=\eta_0\). In the conformal special case the coordinate speed is already at most \(1\), so \(q_Y\ge s\) directly.

For \(X,X'\) in a sufficiently small common neighborhood of an observation event, replacing \(X\) by \(X'\) loses at most \((|t'-t|+|x'-x|)/2\) from (2). Thus \(q_Y(X')>b\) whenever \(Y\in J_g^-(X)\cap\overline{\mathcal B}\). This gives \(C(X',Y)=0\) on an open product neighborhood of each such pair, along with the derivatives used by \(D\). For these nearby observations the upper pairing endpoint exceeds \(\eta_0\). The free kernel also vanishes on the square of a sufficiently small neighborhood of any diagonal event at or after onset.

Apply the exact retarded transport in each slot. The two terms with one correction vanish by the causal inequality. The double term vanishes because \(D_1D_2 C=0\) on the product of metric supports, including the boundaries. The transported physical difference therefore vanishes on the square of a neighborhood of each observation event. Real polarization gives the local Weyl assertion. Common Hadamard subtraction and curvature counterterms give equal Wick squares and point-split mean stress. The last equality applies to the matter term of the semiclassical residual on each common prescribed trial with common classical sources. [Finite-prefix local stress comparison](https://github.com/the-omega-institute/trureturing-experiments/blob/3466375c5b316711803f01d5070f8378c7fca8a3/experiments/quantum-geometry/radiation-spatial-tube-covariance/README.md)

## Necessity from two local cone patches

Let \(X=(T,x)\) be an observation vertex. For conformal metric direction \(u=v h\), where \(v=T-t-|y-x|\), take \(h\) supported in a compact cone collar inside \(\mathcal B\), away from the vertex. Along the cone, \(r=T-t\), the induced first potential direction and cone measure are
\[
 V_u=-\frac{2}{tr}\partial_t(trh),\qquad d\mu_X=\frac{r}{4\pi}\,dt\,d\omega .
\]
Here the time derivative follows a cone generator. The first Wick variation is \(2\int V_u(Y)C(X,Y)\,d\mu_X\). Integration by parts shows that vanishing in each compact cone patch gives \(\partial_t[C(X,Y)/t]=0\). Choose a spatial point \(y_0\) and two distinct times \(s\) with \((s,y_0)\in\mathcal B\), possible by openness. For an arbitrary fixed lag \(\ell>0\), choose \(X=(s+\ell,y_0+\ell e_1)\) in each trial. The null covariance is \(c(\ell)=\ell^{-1}\int_0^\ell F(q)\,dq\). The derivative along the cone at fixed vertex imposes \(s c'(\ell)+c(\ell)=0\), and the two choices of \(s\) force \(c(\ell)=0\). Thus \(F=0\). [Compact conformal Wick inversion](https://github.com/the-omega-institute/trureturing-experiments/blob/3466375c5b316711803f01d5070f8378c7fca8a3/experiments/quantum-geometry/radiation-spatial-tube-covariance/README.md)

Once \(F=0\), every background causal pair after onset has zero \(C(X,Y)\). The same-slot mixed Wick terms therefore vanish, and the mixed potential direction has zero cone trace because both metric directions vanish on the cone. The cross-slot term is \(2\int V_u(Y)V_w(Z)C(Y,Z)\,d\mu_X(Y)d\mu_X(Z)\). Two integrations by parts show that equality for all independent compact collar directions imposes
\[
 \partial_s\partial_u\left(\frac{C(Y,Z)}{su}\right)=0
\]
for patch pairs at fixed angles on a common cone. [Mixed derivative with separate spatial patches](https://github.com/the-omega-institute/trureturing-experiments/blob/2f64585cc64b9ebed7d516db23737b99f044bd77/experiments/quantum-geometry/radiation-spatial-diameter/README.md)

Take any \(q_0\in\mathcal V\), represented by two interior events \(Y_0=(s_0,y_0)\), \(Z_0=(u_0,z_0)\) of distance \(\rho_0\). Since \(q_0<\eta_0<\min(s_0,u_0)\), the pair is spacelike. There is a future vertex \(X_0\) on the straight spatial line between them with its times and radii set by
\[
 T_0=\frac{s_0+u_0+\rho_0}{2},\qquad
 r_1=T_0-s_0,\qquad r_2=T_0-u_0 .
\]
Both radii are positive and sum to \(\rho_0\), so the events lie on opposite rays. Fix the spatial vertex and these ray directions. Vary the vertex time \(T\), the endpoint \(q\), and the time imbalance \(z\), with \(s=(q+T)/2+z\), \(u=(q+T)/2-z\). A product neighborhood of \((T_0,q_0,(s_0-u_0)/2)\) keeps both events in \(\mathcal B\) and below the vertex. On these rays \(C(Y,Z)=h_T(q)=I(q)/(T-q)\). The mixed derivative equation gives
\[
 su\,h_T''(q)-(q+T)h_T'(q)+h_T(q)=0 .
\]
For fixed \(T,q\), two choices of imbalance with distinct squares vary \(su\), so \(h_T''=0\) on the common \(q\) interval. The remaining equation gives \(I(q)=c_T(T^2-q^2)\) there. Comparing two distinct positive vertex times forces \(I=0\) on the interval. Since \(q_0\in\mathcal V\) was arbitrary, this proves (1).

## A gap and two pure states

Set \(\eta_0=2\), \(s_*=3\), and take two spacetime boxes \(|t-4|<1/8,\ |x\mp8e_1|<1/8\). Pairs from the same box have lower endpoints above \(\eta_0\). Cross-box times have sum in \((8-1/4,8+1/4)\) and separations range independently over \((16-1/4,16+1/4)\). Thus \(\mathcal V=(-17/4,-15/4)\).

The pure phase-delay construction takes a smooth compact odd seed \(w\) and gives \(G(t)=2\varepsilon[(1-\ell\partial_t)^{2n}w](t+M)\), with \(\ell=M/(2n)\) and nonzero \(\varepsilon\). The finite differential operator preserves the support, and each compact lobe keeps its integral because every positive-order derivative integrates to zero. Its Fourier symbol has no real zeros, so the output is nonzero. Choose \(M=2\) with the seed supported in \((-1/4,1/4)\). The output lies in the gap between \(\mathcal V\) and \(\eta_0\) and has integral zero. Its primitive \(I\) vanishes on \(\mathcal V\) although \(G\) is nonzero in the gap. The pure states have identical radial energy and a common exact radiation normalization. Their two-point kernels differ at some separated background events. [Pure states from shifted profiles](https://github.com/the-omega-institute/trureturing-experiments/blob/329be39f19c6e937cbc2a7ff0adf209e36c7f883/experiments/quantum-geometry/radiation-pure-arbitrary-horizon/README.md)

A signed profile with two lobes on opposite sides of \(\mathcal V\) can have \(G=0\) throughout \(\mathcal V\) and nonzero \(I\) there. In the same pure construction, choose \(M=4\) and an odd seed made of two smooth lobes of masses \(1,-1\) near \(\pm2\). Their shifted supports lie near \(-2,-6\), avoiding \(\mathcal V\), while the upper lobe retains its nonzero integral. This gives \(I\ne0\) on \(\mathcal V\) even though \(G\) vanishes there. The exact replay checks the profile and primitive distinction with rational piecewise polynomial samples and averages at the central box events. It also gives an exact radial speed sample that approaches the limiting sphere with a positive margin on every finite prefix.

Run `python3 ch39-radiation-moving-support.py` from this directory.
