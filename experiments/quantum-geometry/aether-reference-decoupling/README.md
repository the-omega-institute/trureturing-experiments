# Material shear in the massless tensor limit

In the retuned flat clock-and-rod model, reducing the reference weight makes the free tensor mass tend to zero. For any fixed nonzero band of spatial momenta, a transverse material metric shear has vacuum variance growing inversely with that mass squared. A sharp bound holds for every positive reference weight. [Positive flat branch](https://github.com/the-omega-institute/trureturing-experiments/pull/1579) · [Gaussian ground state](https://github.com/the-omega-institute/trureturing-experiments/pull/1587) · [Research issue #1607](https://github.com/the-omega-institute/trureturing-experiments/issues/1607)

## A material metric observable

Keep $M_P^2>0$, $c_{14}=1$, $c_1=3/5$, $a=1/2$, and $s^2=1/8$ fixed. Let the reference action weight $\eta$ vary. The tensor mass is $\mu_T^2=\eta a/M_P^2$. The material metric is the pullback of $g$ by the inverse of the clock-and-rod map $Y$. Its spatial linearization at $Y=x$ is
$$
 \mathfrak h_{ij}=h_{ij}-\partial_i\pi_j-\partial_j\pi_i ,
$$
where $\pi_i$ is the spatial reference displacement and $h$ is the perturbation of the metric in metric units. This combination is invariant under simultaneous infinitesimal diffeomorphisms of the metric and references. For a wave vector $\mathbf k=k\hat n$, choose a spatial unit vector $\hat e\perp\hat n$. The readout is $\mathfrak h_{en}=\hat e^i\hat n^j\mathfrak h_{ij}$. In the transverse spatial vector gauge $h_{en}=0$, it equals $-ik\chi$, with $\chi=\hat e^i\pi_i$. Longitudinal and tensor components of the spatial metric do not enter this contraction. The variance is a statement about the material metric. [Material-coordinate action](https://github.com/the-omega-institute/trureturing-experiments/pull/1591) · [Reference fields and metric observables](https://arxiv.org/abs/1503.03754)

## Exact covariance with the velocity mixing

Write $U=M_P^2 c_1k^2+\eta s^2-r_k$, where $r_k=\eta M_P^2 k^2/(2\eta+M_P^2k^2)$ is the effective transverse rod kinetic coefficient after solving the shift. In the normalization $Q_1=M_P W$ and $Q_2=\sqrt{r_k}\chi$, the gyroscopic term of the Lagrangian is $gQ_1\dot Q_2$ with $g^2=r_k/M_P^2$. The kinetic terms are normalized to one and the potential coefficients are $\omega_1^2=U/M_P^2$ and $\omega_2^2=\eta a k^2/(2r_k)$. Both are positive. The positive normal frequencies obey
$$
 \Omega_+\Omega_-=\omega_1\omega_2,\qquad
 \Omega_++\Omega_-=\sqrt{(\omega_1+\omega_2)^2+g^2}.
$$
Their half-sum is the oscillator ground-state energy. Its derivative at fixed $\omega_1,g$ with respect to $\omega_2^2$ is half the ground-state variance of $Q_2$, since that parameter occurs only in the potential term $\omega_2^2 Q_2^2/2$. This gives
$$
 \operatorname{Var}_0(Q_2)=
 \frac{\omega_1+\omega_2}{2\omega_2\sqrt{(\omega_1+\omega_2)^2+g^2}} .
$$
The same expression follows by integrating $(\nu^2+\omega_1^2)/[(\nu^2+\Omega_+^2)(\nu^2+\Omega_-^2)]$ over Euclidean frequency with measure $d\nu/(2\pi)$. The replay compares these two computations for a rational coefficient fixture.

## Sharp spatial-band bound

Let $\lambda=\eta/(M_P^2k^2)>0$. The ratio of the mass-squared times the per-mode shear variance to $k/(2M_P^2)$ is
$$
 \frac{\mu_T^2 k^2\operatorname{Var}_0(Q_2)/r_k}{k/(2M_P^2)}
 =
 \frac{\sqrt{1+2\lambda}}
      {\sqrt{1+g^2/(\omega_1+\omega_2)^2}}.
$$
Here $g^2/k^2=\lambda/(1+2\lambda)$, $\omega_1^2/k^2=3/5+\lambda/8-\lambda/(1+2\lambda)>1/10$, and $\omega_2^2/k^2=(1+2\lambda)/4$. Consequently $(\omega_1+\omega_2)^2/k^2>(1/4+1/2)^2>1/2$. It follows that $g^2/(\omega_1+\omega_2)^2<2\lambda$ and the displayed ratio exceeds one. As $\lambda\downarrow0$ the ratio tends to one.

Choose a fixed nonzero Fourier test for this shear with support on a band $0<k_{\min}\le|\mathbf k|\le k_{\max}<\infty$, with a smooth transverse unit polarization on the tested directional patches and the reality condition for the metric readout. With variance measured using $d^3\mathbf k/(2\pi)^3$, the ratio tends to one uniformly over this band as $\eta\downarrow0$. Thus
$$
 \lim_{\eta\downarrow0}\mu_T^2
 \operatorname{Var}_0\bigl(\mathfrak h_{en}(f)\bigr)
 =
 \frac1{2M_P^2}
 \int \frac{d^3\mathbf k}{(2\pi)^3}\,|\mathbf k|\,|\widehat f(\mathbf k)|^2>0 .
$$
The corresponding strict lower bound holds at every positive $\eta$. This isolates a limit of a physical free-vacuum readout of the fixed model. Other reference actions, states and tests whose bandwidth changes with the reference weight remain open.

~~~sh
python3 ch39-aether-reference-decoupling.py
~~~
