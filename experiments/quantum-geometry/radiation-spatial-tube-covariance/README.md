# Radiation covariance under spatially confined metric trials

Fix \(a_0(t)=At\) on the spatially flat radiation background \(g_0=a_0^2(-dt^2+dx^2)\) for \(t>\eta_0>0\). Compare two centered homogeneous isotropic quasifree Hadamard states of the massless minimally coupled scalar in the radial covariance reconstruction class. Their incoming radiation normalization and late free Wick profile are common. Write \(F,G\) for the even stationary profile and the pairing profile of their difference, with \(G(q)=0\) for \(q\ge\eta_0\). If \(Y=(s,y)\), \(Z=(u,z)\), and \(\rho=|y-z|>0\), the smooth symmetric conformal two-point difference is
\[
 C(Y,Z)=\frac{1}{\rho}
 \left[\int_{(s-u-\rho)/2}^{(s-u+\rho)/2}F(q)\,dq
       +\int_{(s+u-\rho)/2}^{(s+u+\rho)/2}G(q)\,dq\right].
 \tag{1}
\]
At \(\rho=0\) this formula has its continuous value. Divide by \(a_0(s)a_0(u)\) for the physical covariance difference. [Radial covariance formula and local Weyl equivalence](https://github.com/the-omega-institute/trureturing-experiments/blob/5506ac4fd1383770671a20622a3280fcf7836800/experiments/quantum-geometry/radiation-causal-weyl-observation/README.md)

## Exact observation threshold

Fix \(s_*>\eta_0\) and \(0<R<\infty\), and put \(b=s_*-R\). A metric trial is a smooth globally hyperbolic Lorentz metric \(g\) on \((\eta_0,\infty)\times\mathbb R^3\) with common temporal Cauchy time \(t\), equal to \(g_0\) outside the fixed tube
\[
 \mathcal U=\{(t,x):t\ge s_*,\ |x|\le R\}.
\]
Transport each state from a common incoming slice \(i\in(\eta_0,s_*)\) by the free scalar equation on \(g\). The following conditions are equivalent.

1. \(F\equiv0\) and \(G(q)=0\) for \(q\ge b\).
2. For every metric trial and every event \(X\) with \(t(X)\ge s_*\), the two states agree on the Weyl algebra of some open neighborhood of \(X\). Their smooth two-point difference vanishes on that neighborhood squared, so all local quadratic Wick observables and the point-split mean stress agree there.
3. The renormalized Wick-square differences vanish at every event after \(s_*\) for every metric trial. The implication from this condition to the first condition needs only the first and mixed second amplitude derivatives for compact conformal metric directions inside the tube.

For each prescribed \(R,s_*\), distinct pure states satisfying these conditions exist with a common radiation normalization and incoming energy. They give the same local matter contribution to the semiclassical residual on each trial \(g\) with common classical sources and local gravitational counterterms. This conclusion is conditional on the prescribed metric and concerns the residual evaluated on that metric.

## Causal bound on a finite prefix

Fix \(g\) and a finite time \(L>s_*\). Temporal \(t\) ensures that future causal curves can be parametrized by \(t\). Their coordinate speed is bounded by some \(V\ge1\) on this prefix. In the tube this follows from compactness of \([s_*,L]\times\overline B_R\) and the smooth lapse, shift and positive spatial metric. Outside the tube the bound is \(1\).

Let \(Y=(s,y)\in\mathcal U\) precede \(X=(t,x)\), with \(t\le L\), along a \(g\)-causal curve. Take its last point \(E=(s+d,e)\) in \(\overline B_R\), allowing \(E=X\) if \(X\) lies in the ball. The spatial displacement to \(E\) is at most \(\min(2R,Vd)\), including curves that leave and reenter the ball. After \(E\) the displacement is at most \(t-s-d\). The function \(\min(2R,Vd)-d\) reaches its maximum at \(d=2R/V\) (for \(V=1\) the maximum is zero). Consequently
\[
 |x-y|\le t-s+2R(1-1/V),\qquad
 \frac{t+s-|x-y|}{2}\ge b+R/V.
 \tag{2}
\]
In particular, the second bound is strictly above \(b\) on each finite prefix. For another observation \(X'=(t',x')\) on the prefix, the triangle inequality bounds the loss in the second inequality by \((|t'-t|+|x'-x|)/2\).

Suppose the profile condition holds. Around each \(X_0\) at or after \(s_*\), choose a neighborhood \(O\) on a finite prefix slightly larger than \(t(X_0)\). Shrink it so that \(|t'-t|+|x'-x|<R/V\) for all \(X,X'\in O\). For every \(Y\in J_g^-(X)\cap\mathcal U\), (1) and (2) give \(C(X',Y)=0\) with a strict margin in the lower sum endpoint. Thus \(C\) vanishes in the product spacetime near each \((X',Y)\) of this form. Also \(C=0\) on \(\mathcal U\times\mathcal U\), since for those pairs the lower sum endpoint is at least \((2s_*-2R)/2=b\). Smoothness and density of the interior give vanishing of every derivative there, including on the boundary. Finally \(C=0\) on \(O\times O\), after further shrinking \(O\) so its lower sum endpoints exceed \(b\). This uses \(t(X_0)\ge s_*>b\).

## Exact Cauchy transport

Scale the field by the background factor on every trial. Its operator and retarded inverse in these variables are
\[
 P_g=a_0^3(-\Box_g)a_0^{-1},\qquad
 K_g=a_0 K_{-\Box_g}a_0^{-3}.
\]
For \(g_0\), the operator is \(P_0=\partial_t^2-\Delta\), since \(P_0a_0=0\). Write \(D=P_g-P_0\), whose coefficients are supported in \(\mathcal U\). If \(f\) is a smooth free solution, its exact transport on a finite prefix is \(f-K_gDf\). Here one may cut off \(Df\) in time above the prefix, making the source compact, since its spatial support lies in the ball and it vanishes before \(s_*\). Its image on the prefix is independent of that cutoff by retarded support. Applying \(P_g\) gives zero there, and the correction vanishes in the incoming collar. Cauchy uniqueness identifies this map with transport. These arguments require a speed bound only on each chosen finite prefix. [Retarded Green operators and Cauchy support](https://arxiv.org/abs/1310.0738)

Acting on \(C\) in each slot gives the exact scaled difference
\[
 C_g=C-K_g^{(1)}D_1 C-K_g^{(2)}D_2 C
             +K_g^{(1)}K_g^{(2)}D_1D_2 C .
 \tag{3}
\]
Each retarded operation uses a compact cutoff as above. Smooth dependence on the unused variable follows from continuity of the retarded solution map on smooth sources with a common compact support. Applying the Cauchy uniqueness statement separately in the two slots identifies (3) from the common incoming evolution. It also applies to the difference of the Hadamard states since that difference is smooth on the incoming background and its incoming Cauchy data determine the smooth evolved bisolution. Hadamard wavefront propagation on each trial preserves the common short-distance singularity. [Cauchy evolution of the scalar field](https://arxiv.org/abs/0806.1036)

For \(X,X'\in O\), the first term is zero by the free near-diagonal equality. The support condition and the strict margin in (2) give zero single-slot terms, since \(D\) differentiates only at tube points and the source in each slot vanishes at all its causal predecessors. The double term is zero because \(D_1D_2C=0\) everywhere on the tube product, including both boundaries. Thus \(C_g=0\) on \(O\times O\). Dividing by \(a_0(t)a_0(t')\) gives a zero physical difference there. Local covariant subtraction and finite curvature counterterms are common for the same metric, so coincidence limits of the relevant derivatives give equal Wick squares and mean stresses. The common commutator and equality of the symmetric covariance give the local quasifree Weyl equality by polarization. The same mean stress gives the stated equality in the semiclassical residual. [Finite-region Cauchy transport by a common spatial footprint](https://github.com/the-omega-institute/trureturing-experiments/blob/16d886738030e047aef94030b5725d3dcd3ae479/experiments/quantum-geometry/radiation-inhomogeneous-domain/README.md)

## Converse using compact conformal metrics

For an observation \(X=(T,x)\), write \(r=|y-x|\) and \(v=T-s-r\). Use a metric \(g=a^2(-ds^2+dy^2)\) with \(a=a_0(1+\lambda u+\mu w)\) and directions of the form \(u=v h,\ w=v j\). Take \(h,j\) smooth and compactly supported in cone collars inside \(\{s>s_*,|y|<R\}\) away from the vertex. Small amplitudes give positive conformal factors and hence admissible metrics. The scalar equation for \(\chi=a\phi\) is \((P_0-Q)\chi=0\), with \(Q=P_0a/a\). For \(\Gamma\) the past null cone of \(X\), \(Y=(s,x+(T-s)\omega)\) on \(\Gamma\), the first potential direction is
\[
 V_u=\frac{P_0(su)}s,\qquad
 V_u|_\Gamma=-\frac{2}{s(T-s)}\partial_s[s(T-s)h|_\Gamma].
 \tag{4}
\]
The derivative on the right follows the cone generator at fixed \(\omega\). Indeed \(P_0(vH)|_{\Gamma}=-2(\partial_s-\partial_r)H+2H/r\) for \(H=sh\) and \(P_0v=2/r\). With \(\lambda=\mu=0\), the retarded cone measure is \(d\mu_X=r\,ds\,d\omega/(4\pi)\). The first Wick derivative for the normalized difference \(a(X)^2\Delta\langle\phi^2(X)\rangle_{\rm ren}\) is \(2\int_\Gamma V_u(Y)C(X,Y)\,d\mu_X(Y)\). This formula follows by differentiating the smooth two-slot retarded Cauchy map. The same map gives the two-slot and same-slot terms at the next order. These directions vanish near \(X\), and common local subtractions cancel in the difference. [First and mixed second Wick variations](https://github.com/the-omega-institute/trureturing-experiments/blob/110c50157c3b7e6e597fe875743d1ed53d47c1d9/experiments/quantum-geometry/radiation-one-point-wick-inverse/README.md)

For the first data choose \(Y=(s,0)\) and \(X=(s+\ell,\ell e_1)\) with \(s>s_*\), \(\ell>0\). The trace of \(h\) can be any smooth function compactly supported in a small cone patch about \(Y\), by extension in the transverse \(v\) coordinate. Substitute (4) and integrate by parts in \(s\) to obtain \(\partial_s[C(X,Y)/s]=0\) locally on the cone with \(X\) fixed. At this \(Y\), (1) gives \(C(X,Y)=c(\ell)\), with \(c(\ell)=\ell^{-1}\int_0^\ell F(q)\,dq\), since the sum interval is \([s,s+\ell]\). The equation at the target is \(s c'(\ell)+c(\ell)=0\), because the lag \(T-s\) decreases at unit speed along the cone. Two different \(s>s_*\) at fixed \(\ell\) force \(c(\ell)=0\). This works for all positive lags. Differentiating the primitive and using evenness and continuity gives \(F=0\).

With \(F=0\), \(C(X,Y)=0\) whenever \(Y\in J^-_{g_0}(X)\) is after onset. The lower sum endpoint is then at least \(s(Y)>\eta_0\). This removes all contributions from two insertions in one covariance slot, since the earlier insertion is still in this causal past. The mixed derivative of \(Q\) is \(-uV_w-wV_u\), whose cone trace is zero. The surviving mixed derivative is
\[
 2\int_{\Gamma\times\Gamma}V_u(Y)V_w(Z)\, C(Y,Z)\,d\mu_X(Y)d\mu_X(Z).
 \tag{5}
\]
The retarded kernels in (5) act on separate variables with a smooth covariance difference.

Fix \(X=(s+r,0)\), \(Y=(s,r e_1)\), \(Z=(s,-r e_1)\) with \(s>s_*\) and \(0<r<R\). Choose any short angular patch about each of the two directions. The generator segment from a small neighborhood of its target time \(s\) to a compensating shell just below \(T=s+r\) is strictly inside the tube. Formula (4) realizes a compact trace on that segment whenever its weighted integral \(\int \sigma(T-\sigma)V(\sigma,\omega)\,d\sigma\) vanishes for each \(\omega\). To find \(h|_\Gamma\), integrate the weighted trace from before the first shell, multiply by \(-1/2\), and divide by \(\sigma(T-\sigma)\). The primitive vanishes again after the second shell. A transverse extension with a compact cutoff produces \(u\).

On each patch use a positive shell of weighted mass \(4\pi\) times a normalized angular bump at its target time, and a shell of the opposite weight and the same angular bump near \(T\). As both target supports shrink to their events and the compensating shells approach the vertex, the trace measures \(V_u d\mu_X,V_w d\mu_X\) tend to \(s^{-1}\delta_Y-T^{-1}\delta_X\) and \(s^{-1}\delta_Z-T^{-1}\delta_X\), respectively. For each approximation the collars are compact and exclude the vertex. The weights have bounded total variation, so the product limit applies to the smooth \(C\). Every term with a vertex slot vanishes, since \(C(X,Y)=C(X,Z)=C(X,X)=0\). Vanishing of (5) gives \(2s^{-2}C(Y,Z)=0\).

For those antipodes,
\[
 2r\,C(Y,Z)=\int_{s-r}^{s+r}G(q)\,dq.
\]
The upper endpoint is above \(\eta_0\). The lower endpoints fill \((b,\infty)\). For a specified \(q>b\), take \(\max(s_*,q)<s<q+R\) and \(r=s-q\). Thus \(\int_q^{s+r}G=0\) gives a zero primitive on the open visible range, and the late vanishing of \(G\) permits a fixed upper endpoint there. Differentiation and continuity yield \(G(q)=0\) for all \(q\ge b\).

## Pure states and a distant measurement

The pure phase-delay construction gives \(F=0\) and a nonzero smooth \(G\) supported in a compact interval that can lie as far in the negative pairing-time direction as needed. Use a phase delay with the whole support strictly below \(b\). The two states can have equal energy and common late Wick and radiation normalizations as in the fixed-normalization construction. These particular states work for the whole trial family and all future finite times once \(R\) and \(s_*\) are chosen. [Pure phase delay](https://github.com/the-omega-institute/trureturing-experiments/blob/329be39f19c6e937cbc2a7ff0adf209e36c7f883/experiments/quantum-geometry/radiation-pure-arbitrary-horizon/README.md), [fixed normalization](https://github.com/the-omega-institute/trureturing-experiments/blob/315d73b57bf9d4196e65e598ed737c1f93e89cb9/experiments/quantum-geometry/radiation-pure-fixed-normalization/README.md)

On the background at any fixed \(s>s_*\), equal-time antipodes with radius \(r\) have covariance difference \((2r)^{-1}\int_{s-r}^{s+r}G\). A nonzero compact \(G\) has a nonzero primitive somewhere. Choosing \(s-r\) there yields a nonzero separated covariance, which real test smearing and Weyl polarization can detect. For the pure pair just constructed this requires \(r>R\).

## Exact replay

Run `python3 ch39-radiation-spatial-tube-covariance.py` from this directory. The standard-library replay evaluates the travel-time guard and sharp finite-speed margin on exact rational examples. It checks the angular-average covariance and the signed-shell limit using explicit piecewise polynomial profiles. The displayed samples have zero local covariance and nonzero distant covariance. A second profile within the visible interval gives a nonzero mixed Wick limit. The replay uses piecewise speed bounds and sample profile functions. The cited phase construction supplies the continuum pure pair.
