# Collisionless stress prevents a compact tensor return

Take the linear transverse trace-free tensor sector on the flat radiation background \(a(t)=At\). A positive fraction of the radiation is collisionless and massless. Start with zero incoming tensor data and no independent perturbation of the incoming distribution. A prescribed external anisotropic stress enters the Einstein equation. If this stress and the metric perturbation both have compact time support, they vanish at every nonzero spatial frequency. A joint open interval of vanishing external stress and Weyl curvature already forces triviality when the external stress has ended. A purely homogeneous mode is an explicit exception. [Weinberg's tensor equation and collisionless response, equations (2) and (16)–(18)](https://arxiv.org/abs/astro-ph/0306304)

## The late memory term

For a fixed spatial Fourier mode \(q\ne0\) and one tensor component write \(k=|q|\), \(h=h(t,q)\), and \(g=\partial_t h\). In conformal time the retarded collisionless stress is

\[
 \Pi_{\rm fs}(t,q)=-4\bar\rho_{\rm fs}(t)\int_{t_0}^t K(k(t-u))g(u)\,du,
 \qquad K(s)=\frac1{16}\int_{-1}^1(1-\mu^2)^2 e^{i\mu s}\,d\mu .
\]

The tensor equation is \(h''+2h'/t+k^2h=16\pi G a^2(\Pi_{\rm ext}+\Pi_{\rm fs})\). The external term does not drive the collisionless distribution separately. Let \(b\) be past the support of \(h\) and suppose \(\Pi_{\rm ext}\) vanishes on an open interval of \(t>b\). The tensor equation and strictly positive \(\bar\rho_{\rm fs}\) force the memory integral to vanish on that interval. With \(g\) supported on \([t_0,b]\), its extension for all complex \(t\) is

\[
 M(t)=\frac1{16}\int_{-1}^1 (1-\mu^2)^2 e^{ik\mu t}\widehat g(k\mu)\,d\mu,
 \qquad \widehat g(\omega)=\int_{t_0}^b e^{-i\omega u}g(u)\,du .
\]

The outer integral is entire in \(t\) by bounded frequency support. Its vanishing on an open interval forces it to vanish everywhere. Fourier injectivity on the integrable frequency density then gives \((1-\mu^2)^2\widehat g(k\mu)=0\) for \(-1<\mu<1\). The weight is positive there. Since \(k>0\), \(\widehat g\) vanishes on an open frequency interval. Compact time support makes \(\widehat g\) entire, so it vanishes everywhere. Fourier injectivity now gives \(g=0\), and the initial value \(h(t_0)=0\) gives \(h=0\). The external source vanishes by the tensor equation. For a spatially square-integrable disturbance the isolated value \(q=0\) has no effect. For a smooth spatially compact disturbance the transforms also agree at \(q=0\) by continuity.

For a separately admitted homogeneous mode, \(K(0)=1/15\). Its memory integral is \((h(t)-h(t_0))/15\) and vanishes after any compact return. Any smooth homogeneous compact-time amplitude can thus be paired with the external source defined by the tensor equation. The mode is spatially constant. This example gives the scope of the nonzero-frequency assumption.

## A late interval of zero Weyl curvature

For an exact transverse trace-free direction, the flat linearized Ricci components with a time-space index vanish. Thus \(C'_{0ijk}=R'_{0ijk}\). Contracting the spatial Fourier expression for this block with \(q^k\) gives \(i|q|^2 h'_{ij}/2\) up to the overall Fourier or curvature sign. At \(q\ne0\), zero Weyl therefore gives \(h'=0\) on the interval. The electric block is \(C'_{0i0j}=-(h''-|q|^2h)_{ij}/4\) in the convention of the crossed-curvature calculation, so \(h=0\) there as well.

If the external source has ended and the Weyl tensor vanishes on such an interval, choose a cutoff time inside it. The entire-function argument with this cutoff gives zero metric history up to that point. The external source also vanishes in that history by the field equation. For later times the homogeneous retarded equation with zero data and zero past memory has the unique zero solution. This follows from the ordinary Volterra integral form on each finite interval, whose coefficients and memory kernel are bounded away from the initial singularity \(t=0\). The closed model hence prevents a return to zero linearized Weyl on any open time band after a nontrivial compact external source. [Compact prescribed-source example without a collisionless component](https://github.com/the-omega-institute/trureturing-experiments/pull/3425)

## Replay

For the rational example take \(k=1\), \(h(u)=u^2(1-u)^2\) on \([0,1]\) and zero elsewhere. At \(t=2\), integration by parts makes \(M(2)=\int_0^1 K'(2-u)h(u)\,du\). For \(1\le s\le2\) the integral formula for \(K'\) and the bounds \(y-y^3/6\le\sin y\le y\) for \(0\le y\le2\) give

\[
 -\frac{s}{105}\le K'(s)\le -\frac{s}{105}+\frac{s^3}{3780}.
\]

The companion integrates both bounds exactly against \(h\). It checks that the nonzero mode has a strictly negative memory tail and the homogeneous example has zero late memory. The proof above uses arbitrary smooth compact-time data and a common post-pulse zero interval.

    python3 ch39-radiation-collisionless-return.py
