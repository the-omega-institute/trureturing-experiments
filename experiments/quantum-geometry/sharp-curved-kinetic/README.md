# Sharp uniform kinetic coercivity on the curved LRS torus

On the aligned curved LRS torus, the exact reduced metric kinetic form has a sharp lower bound over all nonzero spatial modes. A fundamental horizontal or axial mode attains it. Mixed modes have a strict gap at nonzero expansion. The worst axis can switch as the volume changes. [Full curved reduction and state](https://github.com/the-omega-institute/trureturing-experiments/pull/1789) · [Research issue #1791](https://github.com/the-omega-institute/trureturing-experiments/issues/1791)

For an exact background with \(s=1+\epsilon t_{\rm proper}>0\), \(\epsilon>0\), write \(K=\epsilon/s\), \(c_2=7/2\) and \(\alpha=c_{14}>0\). Let \(\rho\) be the physical spatial frequency, \(e\) its direction and \(y=e_z^2\). In the reduced metric velocity space with positive quadratic form \(G_0\), lapse elimination subtracts a rank-one term,
\[
G_{\rm red}(F)=G_0(F)-
 \frac{|\langle \bar K_\perp,F\rangle_{G_0}|^2}
      {\alpha \rho^2+G_0(\bar K_\perp)},\qquad
G_0(\bar K_\perp)=\frac{25K^2}{14}(4-11y+8y^2).
\]
Here \(\bar K_\perp\) is the restriction of the homogeneous curvature matrix to the plane perpendicular to \(e\), and \(G_0\) is the metric form after eliminating the shift. The lower factor relative to \(G_0(F)\) is exactly \(\alpha \rho^2/(\alpha\rho^2+G_0(\bar K_\perp))\), attained at \(F=\bar K_\perp\). The curvature polynomial is positive on \(0\le y\le1\), with minimum \(7/32\), and \(K\ne0\), so this velocity is nonzero.

Let \(\kappa_\perp=2\pi/L_\perp\) and \(\kappa_z=2\pi/L_z\) for the square transverse torus and the axial circle. The physical squared frequencies for \((n_x,n_y,n_z)\in\mathbb Z^3\) are
\[
r=r_0(n_x^2+n_y^2),\quad
u=u_0 n_z^2,\quad
r_0=s\kappa_\perp^2,\quad u_0=s^{-4}\kappa_z^2,\quad
\rho^2=r+u,\quad y=\frac{u}{r+u}.
\]
The quantity to maximize is \(P(y)/(r+u)\), \(P(y)=4-11y+8y^2\). On \(0\le y\le1\), the chord bound is \(P(y)\le4(1-y)+y\). Write \(M=\max(4/r_0,1/u_0)\). The lattice spacing gives \(r\ge r_0\) whenever \(r>0\), and \(u\ge u_0\) whenever \(u>0\). Therefore \(4r\le M r^2\) and \(u\le M u^2\), including the axes. It follows that
\[
\frac{P(y)}{r+u}\le\frac{4r+u}{(r+u)^2}
\le M\,\frac{r^2+u^2}{(r+u)^2}\le M.
\]
The last inequality is strict for \(r,u>0\). On the two axes the fundamental values are exactly \(4/r_0\) and \(1/u_0\). Hence the minimum reduced kinetic factor is \(\bigl(1+[25K^2/(14\alpha)]M\bigr)^{-1}\). Only the minimizing axes can attain it at a fundamental wave vector, with both axes permitted at equality.

The horizontal branch wins for \(s^5<4\kappa_z^2/\kappa_\perp^2\), and the vertical branch wins above that value. When all periods agree, the crossover is \(s^5=4\). On a compact volume interval \(s\in[s_-,s_+]\subset(0,\infty)\), the sharp ratio including curvature and the lapse gradient coefficient is
\[
\max_{s,k\ne0}\frac{G_0(\bar K_\perp)}{\alpha\rho^2}
 =\frac{25\epsilon^2}{14\alpha}
  \max\!\left(\frac{4}{\kappa_\perp^2s_-^3},
                     \frac{s_+^2}{\kappa_z^2}\right).
\]
The first branch decreases with \(s\), and the second increases. This gives the exact slab-wide factor by evaluating one of the endpoint fundamental modes.

The bound concerns the reduced velocity form. The potential and the nonlinear evolution have additional stability requirements.

## Replay

The standard-library replay checks exact rational mode ratios, strictness for mixed directions, the crossover including a rational rectangular tie, and the endpoint maximizer on compact volume samples.

~~~sh
python3 -B ch39-sharp-curved-kinetic.py
~~~
