# Timelike orbit area and local Einstein–Euler development of the planar radiation slice

Every strictly negative periodic Lipschitz viscosity trace of the exact planar radiation constraint has a strictly timelike orbit-area differential on the marked initial slice. Its normal derivative points toward increasing area. The reconstructed fluid initial data have bounded variation, even when the trace has forced reflection corners. These facts allow a local conformal-coordinate weak development of the same gravitational and radiation stress data under the barotropic law \(p_{\rm fluid}=\rho/3\). The development uses the Einstein–Euler stress equations in a conformal gauge. The persistence of the material current and of the homogeneous volume clock is a separate condition.

## The area differential

Write \(a\) for the constant slice scale, \(H>0\) for the homogeneous reference expansion rate, \(S=\sqrt X e^{-u}\), and \(\Pi_*=M^2a^3H\). The smooth periodic spatial profiles are \(u,p\), with constraint data
\[
 \gamma=a^2\operatorname{diag}(e^{2u},e^{-u},e^{-u}),\qquad
 P=\Pi_*p\,\operatorname{diag}(2,-1,-1)/6,\qquad
 T=-\Pi_*y .
\]
Here \(p\) is the normalized gravitational momentum profile, distinct from the fluid pressure. The trace magnitude \(y\) is strictly positive and Lipschitz. In the planar chart \(P\) is also the trace-free mixed momentum. Take \(K=\frac12\mathcal L_N\gamma\) with future unit normal \(N\). The normalization \(\pi^i{}_j=\tfrac12 M^2a^3(K^i{}_j-\operatorname{tr}K\,\delta^i{}_j)\) gives
\[
                   K^2{}_2+K^3{}_3=\frac{2H}{3}(y-p).
\]
The orbit area per fixed coordinate area is \(\mathcal R=a^2e^{-u}\). With \(E\) the unit longitudinal vector on the slice, \(E\log\mathcal R=-HSu'\), where \(\sqrt X\) includes the spatial wave number divided by \(aH\) if \(\theta\) is a scaled angular coordinate. Put \(d=3Su'/2\) and \(b=y-p\). Thus the two future null directional derivatives of \(\log\mathcal R\) are \(\tfrac23H(b\pm d)\), in either ordering. These are continuous functions determined by the initial metric and curvature, including at a reflection corner. [ADM normalization and exact momentum](https://github.com/the-omega-institute/trureturing-experiments/pull/2239) · [Planar trace reduction](https://github.com/the-omega-institute/trureturing-experiments/pull/2407)

In the exact constraint,
\[
 w'= -pd/S-b',\quad V=p^2-2S d'+d^2,\quad
 y^2=V+R(z),\quad z=S^2(w')^2/36=\ell^2-\ell^{-1},\quad
 R(z)=12\ell-3\ell^{-2},\quad \ell\ge1 .
\]
These identities hold almost everywhere. The nonnegative pressure margin obeys the strict inequality
\[
 R(z)-2 S|w'|=R(z)-12\sqrt z\ge3\ell^{-2},
\]
by \(\sqrt{\ell^2-\ell^{-1}}\le\ell-\ell^{-2}/2\). At fixed bounded periodic data the Lipschitz bound makes \(\ell\) essentially bounded and \(S\) has positive minimum. In particular the right side has a positive uniform lower bound. Define \(m_-=b-d\) and \(m_+=b+d\). Direct substitution using \(b^2+2pb=-2Sd'+d^2+R\) gives
\[
 \begin{aligned}
 m_-'&=\frac{2y-m_-}{2S}m_--\left(\frac{R}{2S}+w'\right),\\
 m_+'&=-\frac{2y-m_+}{2S}m_++\left(\frac{R}{2S}-w'\right).
 \end{aligned}                                                       \tag{1}
\]
Each forcing in parentheses is strictly positive with a uniform lower bound. If \(m_-\) has a zero, integrate the linear equation \(m_-'=\alpha m_--g_-\) over a period starting at that zero, with the continuous coefficient \(\alpha=(2y-m_-)/(2S)\) evaluated on the given trace. Its integrating factor makes the value at the end of the period strictly negative, contrary to periodicity. The same argument for the reversed equation excludes zeros of \(m_+\). If \(m_-\) were everywhere negative, \(2y-m_->0\) and its derivative would be strictly negative almost everywhere, again contradicting periodicity. For \(m_+\) the derivative would be strictly positive. Thus both are strictly positive. In particular
\[
 g^{-1}(d\log\mathcal R,d\log\mathcal R)
           =-\frac{4H^2}{9}\,m_-m_+<0,\qquad
                         N\log\mathcal R>0 .                         \tag{2}
\]
This is a statement about the area and its prescribed first derivatives on the initial slice. It needs the strict negative trace and the full pressure law, and the proof needs no differentiability at the cusp. Existence of the trace itself is supplied for the four-standing large-amplitude cones and along the pure-shape paths. [Pure-shape traces](https://github.com/the-omega-institute/trureturing-experiments/pull/2772) · [Four-standing periodic traces](https://github.com/the-omega-institute/trureturing-experiments/pull/2730)

## Bounded variation of the physical fluid data

Write \(w=r-y\) with the smooth periodic primitive \(r=p-\tfrac32\int p u'\), and put \(G=y^2-V-9\). It is nonnegative everywhere by the almost-everywhere constraint and continuity. At each differentiability point,
\[
 |w'|=s(\theta):=\frac{6}{S}\sqrt{R^{-1}(9+G)},\qquad
 G'=g_0-2yw',\qquad g_0=2yr'-V' .
\]
On the bounded range in question \(R'\) is smooth and positive. Thus \(|w'|\le C\sqrt G\) almost everywhere, and \(g_0\) is Lipschitz. This forces \(|g_0|\le C_1\sqrt G\) pointwise. Indeed take \(a_0=|g_0(\theta_0)|>0\), \(L=\max(1,\operatorname{Lip}g_0)\), and write \(|G'-g_0|\le D\sqrt G\). If \(D\sqrt{G(\theta_0)}\ge a_0/4\) the assertion follows. Otherwise move against the sign of \(g_0(\theta_0)\) for distance \(a_0/(2L)\) on the periodic lift. The directional \(g_0\) stays at most \(-a_0/2\). Continuity and the integrated differential inequality show \(G\le G(\theta_0)\) throughout, since the derivative in that direction is at most \(-a_0/4\) whenever \(G\) stays in a sufficiently small neighborhood of or below its initial value. Nonnegativity at the end gives \(G(\theta_0)\ge a_0^2/(8L)\). This also excludes a nonzero \(g_0\) at a zero of \(G\). Therefore \(|G'|\le C_2\sqrt G\) almost everywhere. Applying the absolutely continuous chain rule to \(\sqrt{G+\varepsilon}\) and taking \(\varepsilon\downarrow0\) gives Lipschitz \(\sqrt G\), and \(s\) is Lipschitz because \(R^{-1}(9+G)/G\) extends to a smooth positive function at zero.

On each component of \(G>0\), a constant lower test would give residual \(-G<0\), hence \(w\) has no local minimum. A continuous function with that property is increasing up to at most one maximum and decreasing thereafter, allowing a monotone component. To see this, if \(w(\theta_2)<\min(w(\theta_1),w(\theta_3))\) for \(\theta_1<\theta_2<\theta_3\), its minimum on the interval is attained in the interior. If a monotone interval is flat there is also a local minimum. Thus \(w'=\pm s\) on each of the at most two monotone pieces, with at most one downward jump. The case of no zeros of \(G\) on the circle is impossible because periodic \(w\) has a minimum. At the endpoints of each component the speed \(s\) vanishes. The variation of the signed slope within the smooth-sign pieces is at most \(\operatorname{Lip}s\) times the component length. A jump has size at most the same bound, by comparing its amplitude with the closer zero endpoint. On \(G=0\) the slope is zero almost everywhere. Summing the component-variation bounds proves \(w'\in BV\), including if the set of components is infinite.

The signed Eulerian fluid velocity is \(v=-S w'/(6\ell)\), as follows either from the ADM momentum constraint or from the normal derivative of the material label. At a downward reflection corner the Eulerian velocities separate. The bounded slope and \(S>0\) give uniformly subluminal speeds at each fixed input. The rest material density \(n=(D_0/a^3)\sqrt{1-v^2}\) and rest energy density \(\rho=C_{\rm mat}n^{4/3}\) are strictly positive and bounded away from zero on that input range. The transform from the signed slope to these densities, velocity and the normal stress-energy densities is smooth on a compact range, so all belong to \(BV\). The initial mixed curvature is Lipschitz. The ADM Hamiltonian and momentum constraints hold as distributions, since the scalar equation holds almost everywhere and the momentum row uses only the first weak trace derivative. [Lipschitz reflection trace and velocity recovery](https://github.com/the-omega-institute/trureturing-experiments/pull/2412)

## A local development of the stress data

Use conformal orbit-space coordinates \((\tau,\theta)\) and the metric
\[
  g=e^{2\alpha}(-d\tau^2+d\theta^2)
                  +e^{2\beta}(e^{2\Gamma}d\xi^2+e^{-2\Gamma}d\zeta^2).
\]
We take \(\theta\) here with the same coordinate units as those in \(\gamma_{\theta\theta}\). The fixed coordinate rescaling for a dimensionless angle, if used, equally rescales the initial conformal lapse and the coordinate derivatives. Set \(\Omega=\sqrt{\gamma_{\theta\theta}}=a e^u\) in the displayed slice convention. The data in the conformal formulation of Barnes, LeFloch, Schmidt and Stewart are
\[
 \begin{array}{lll}
 \alpha(0)=\log\Omega,& \beta(0)=\log a-u/2,& \Gamma(0)=0,\\
 \alpha_\tau(0)=\Omega H(y+2p)/3,&
 \beta_\tau(0)=\Omega H(y-p)/3,&\Gamma_\tau(0)=0 .
 \end{array}                                                        \tag{3}
\]
Indeed the initial normal is \(e^{-\alpha}\partial_\tau\), and the specified derivatives recover exactly the ADM mixed curvature under \(K=+\tfrac12\mathcal L_N\gamma\). The fluid components are its normal energy \((4\rho/3)(1-v^2)^{-1}-\rho/3\) and longitudinal momentum \((4\rho/3)(1-v^2)^{-1}v\). The conformal constraints (3.9)–(3.10) of the cited formulation are the projections of the same Einstein constraints onto the unit normal and longitudinal direction, with coupling \(M^{-2}\). They hold with (3), since (3) fixes the same \(\gamma,K\) and stress data. There is no initial surface measure from \(K\), which is Lipschitz.

For the augmented Cauchy system of that work, the six initial second spatial and mixed metric derivatives are bounded, since the initial metric is smooth and the normal metric derivatives in (3) are Lipschitz. The first metric variables are Lipschitz and the fluid variables are \(BV\), with positive lower bounds for the rest density and a strict subluminal margin. These are the regularity and physical bounds used by its Glimm construction at sound speed \(1/\sqrt3\). The initial augmented variables are actual derivatives and satisfy the two constraints in that system. The theorem therefore supplies a short-time solution with bounded first and indicated second metric derivatives, distributional Einstein equations, and the initial fluid trace in the \(L^1\) sense of the construction. [Conformal equations and BV construction, Sections 3, 5, 6 and 8](https://pure.mpg.de/rest/items/item_151283_1/component/file_151282/content)

For the periodic direction one uses that construction over one period. Here is the adaptation to its real-line statement. Take \(2N\) equal cells of length \(r=\pi/N\), and a time step \(s<r\) at a fixed ratio. The staggered indices, identical local Riemann and source solvers, and the random sample shared across each time row preserve translation by \(2N\) grid indices. In the total variation estimate sum the interaction diamonds over one period. The spatial flux terms on the period seam cancel by periodicity, so the same interaction inequalities bound the variation by a constant depending on its single-period initial value. The random row resets enter the weak formulation through the same equidistribution consistency estimate over a finite period. The pointwise source and geometry bounds use the same time interval, since the finite wave speeds and sup norm bounds are unchanged. Compactness and consistency on the period are the corresponding local arguments, using finitely many intervals and periodic test functions. Use the actual spatial derivative of the first-order metric equations for the augmented metric variables, as in the homogeneous wave blocks of the Riemann construction. In the notation of the source, the differentiated second equation of (5.2) has \(U_{2,\tau}-U_{1,\theta}=0\), and the nonlinear source of the first equation of (5.3) is \(-4 W_4 U_3+4 W_5 U_4\), obtained by differentiating \( -2W_4^2+2W_5^2\). These component corrections leave the homogeneous Riemann solver and its linear-in-\(U\) source bounds applicable.

To see why the weak differential relations identify a metric, subtract the augmented variables from the distributional derivatives \(\partial_\theta(W_2,\dots,W_7)\). The whole distribution \(\partial_\theta(W_1\rho)\) cancels in the subtraction. The chain rule for functions of bounded variation expresses the remaining source differences as linear combinations of these derivative differences with bounded coefficients. One can take the same bounded chain-rule coefficients on the absolutely continuous and singular parts. The differences obey constant-speed transport after passage to the wave variables, and their initial measure is zero. Translation of the source measures and the total variation Gronwall estimate give zero derivative differences. The same argument for \(\partial_\theta W_1-2W_1W_3\) uses the time equation of \(W_1\), the first wave block and the initial metric identity. Thus the first metric variables have the asserted weak derivatives and the reconstructed metric satisfies the constraint propagation of the conformal construction. These arguments apply across the periodic seam. The two Killing directions can be quotiented by their fixed translations. This gives a short-time development with the marked slice as a spacelike initial surface and the same fluid stress initial data. The orbit area on that surface is generally nonconstant. The conformal construction uses the given surface directly. Equations (1)–(2) show why its orbit area defines a consistent future direction on the slice.

The barotropic evolution uses rest energy density and velocity as its fluid variables. Its conservation equations permit shocks. Equality of the incoming marked rest coefficient \(C_{\rm mat}\) as an initial relation fixes the initial material density, while imposing conservation of that current in the continuation is a separate evolution requirement. The local frozen-metric comparison at a downward reflection corner has two separating rarefactions and conserves the material current with its fixed coefficient \(C_{\rm mat}\). The curved weak development here concerns the geometry and barotropic stress system. Propagating the marked current with a specified thermodynamic law across later shocks, and maintaining the original volume clock, require additional analysis. [Fixed-law jump obstruction](https://github.com/the-omega-institute/trureturing-experiments/pull/2737) · [Eulerian sign and reflection rarefactions](https://github.com/the-omega-institute/trureturing-experiments/pull/2799)

## Replay

The standard-library companion pins the exact ADM and periodic trace inputs. It checks the pressure margin, the two null-expansion equations, and the curvature normalization in (3) with rational data. The regularity and development arguments are in the written proof.

~~~sh
python ch39-radiation-planar-areal-development.py
~~~
