# The static force of the retuned material references

The retuned positive-energy flat model has an attractive Newtonian limit at short distance. At finite reference weight its exact static potential is exponentially screened and oscillates in radius. A compact positive source with small enough support has alternating attractive and repulsive radial force samples in the exterior. [Retuned flat model](https://github.com/the-omega-institute/trureturing-experiments/pull/1579) · [Homogeneous density bound](https://github.com/the-omega-institute/trureturing-experiments/pull/1616) · [Research issue #1625](https://github.com/the-omega-institute/trureturing-experiments/issues/1625)

## Static scalar constraints

Use $m=M_P^2=1/(8\pi G)>0$, $\eta>0$, $\Delta=c_{14}=1$ and rod strain coefficient $a=1/2$ on the retuned flat background. In the flat linearization prescribe a minimally coupled time-independent source $T^{00}=\rho(\mathbf x)$, with the other components zero. This source obeys the linear Ward identity. Let $n$ be the lapse perturbation and $\zeta$ the scalar spatial metric perturbation, with the spatial shear and longitudinal æther component fixed as in the energy calculation. For the static solution the shift and clock displacement vanish at each $k>0$, and the rod equation gives $k\chi=\zeta$. The static Lagrangian at fixed spatial Fourier mode, per real amplitude, becomes
$$
 (m k^2-\eta a)\zeta^2+2m k^2n\zeta+
       (\eta+m\Delta k^2)n^2/2-\rho n .
$$
The last sign follows from $\delta g_{00}=-2n$. Set $y=mk^2/\eta$. Solving the two equations gives
$$
 \frac{\widehat n}{\widehat\rho}=\frac{1-2y}{\eta(2y^2-y+1)},\qquad
 \frac{\widehat\zeta}{\widehat\rho}=\frac{2y}{\eta(2y^2-y+1)}.
$$
The denominator is strictly positive for real $y$. At $y=1/2$ the lapse response crosses zero while the spatial response stays finite. The static linear tidal tensor is $R_{0i0j}=\partial_i\partial_j n$ in the convention of positive outward radial derivative of the lapse for an attractive point-source Newtonian force. The material lapse agrees here because the solution has $\dot\theta=0$.

## Decaying kernel and the force

Write $\beta=\eta/m$. The two poles in $k^2$ are $z_\pm=\beta(1\pm i\sqrt7)/4$. Define $\mu=p-iq$ by $\mu^2=-z_+$ and $p,q>0$, so that
$$
 p^2=\frac{\beta(2\sqrt2-1)}8,\qquad
 q^2=\frac{\beta(2\sqrt2+1)}8.
$$
The lapse Fourier multiplier is $-m^{-1}\operatorname{Re}[(1+i/\sqrt7)/(k^2+\mu^2)]$. The decaying Green kernel of $-\Delta+\mu^2$ in three spatial dimensions is $e^{-\mu r}/(4\pi r)$. For a point source of mass $M$ the lapse at $r>0$ is therefore
$$
 n(r)=-\frac{M e^{-pr}}{4\pi m r}
       \left(\cos(qr)-\frac{\sin(qr)}{\sqrt7}\right).
$$
The point kernel describes the linear response away from its singular source. The short-distance leading coefficient corresponds to the attractive Newton constant $G_N=1/(4\pi m)=2G$, in agreement with the pure æther static coefficient at $\Delta=1$. The kernel and its derivatives converge to their Newtonian values on compact positive-radius annuli as $\eta\downarrow0$. At every fixed positive $\eta$ the radial profile has exponential screening. Thus the fixed-radius weak-reference Newtonian limit and the positive-density homogeneous test require different observables. [Pure æther Newton constant](https://arxiv.org/abs/gr-qc/0509083)

The force on a linear test trajectory in this static frame has radial component $-\partial_r n$. At $r_j=j\pi/q$ with $j\ge1$, $\partial_r n$ has sign $(-1)^j$ because the prefactor multiplies $(p+1/r_j)+q/\sqrt7>0$. Thus odd $j$ gives outward acceleration and even $j$ inward acceleration. The mass-independent integral of the point Green kernel over space is $1/\eta$, as also follows from its zero-momentum Fourier value after dividing by $M$.

For a spherical nonnegative density of support radius $R$ and total mass $M>0$, the exterior formula replaces $M$ within the complex representation by
$$
 M_\mu=4\pi\int_0^R s^2\rho(s)\frac{\sinh(\mu s)}{\mu s}\,ds .
$$
This follows by averaging the complex Yukawa kernel over the spherical source angles. If $|\mu|R\le1$, the series bound $|\sinh(z)/z-1|\le10/57$ for $|z|\le1$ yields $|M_\mu-M|\le(10/57)M$. Hence the complex coefficient $(1+i/\sqrt7)M_\mu$ has positive real and imaginary parts. The same alternating signs of the radial acceleration follow at the exterior sample radii $r_j$. The signs also hold without spherical symmetry if the nonnegative source is supported in a centered ball with $qR\le 1/4$. On a sample sphere of radius $r_j$, each source-point distance differs from $r_j$ by at most $R$. For the resulting phase shift $|\delta|\le1/4$, both $\cos\delta-\sin\delta/\sqrt7$ and $\sin\delta+\cos\delta/\sqrt7$ are strictly positive. The pointwise radial derivative therefore keeps its sign under convolution, since the source-point distance increases with the outward radial coordinate outside the ball.

The replay tests the exact scalar multiplier, compares its numerical transform against the explicit point response, and checks several radial force signs.

~~~sh
python3 ch39-aether-screened-static.py
~~~
