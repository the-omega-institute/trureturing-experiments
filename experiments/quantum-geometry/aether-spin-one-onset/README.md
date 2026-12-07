# First heavy–light cut of the physical spin-one wave

The mixed matter cut first opens on the free spin-one shell at a unique \(K_*\) with \(8<K_*<9\) in the direct-vertex example. Both momentum magnitudes at the opening are unequal. The positive-energy spectral density is strictly positive for all \(K>K_*\), with onset proportional to \((K-K_*)^{3/2}\). [Physical vector mode and explicit shell](https://github.com/the-omega-institute/trureturing-experiments/pull/1638) · [Research issue #1639](https://github.com/the-omega-institute/trureturing-experiments/issues/1639)

## Locate the first opening with rational bounds

Take the original matter doublet and \(s_1=1/\sqrt 2\), \(c_{14}=1/2\), \(c_{13}=0\). For type \(a=H,L\) the dispersion comes from \(M^2+r^2C\) with \(C=\operatorname{diag}(1/4,3/4)\). Write
\[
 G_K(\mathbf p)=E_H(|\mathbf p|)+E_L(|K\hat z-\mathbf p|),\qquad
 F(K)=\min_{p\in[0,K]}\big(E_H(p)+E_L(K-p)\big).
\]
Positive radial slopes force the minimum to be collinear. The endpoint derivatives are strictly opposite, so the minimum is interior. At each stationary split the frozen curvature certificate gives \(E_H''(p)+E_L''(K-p)>0\). A second stationary split would require the derivative to cross back through zero with nonpositive slope. This proves uniqueness, and the implicit-function theorem gives a smooth minimizing split. The transverse eigenvalues of the three-dimensional Hessian are both \(v(1/p+1/q)>0\), where \(q=K-p\) and \(v=E_H'(p)=E_L'(q)\). [Stationary-split proof and calculation](https://github.com/the-omega-institute/trureturing-experiments/pull/1599) · [Frozen radial curvature certificate](https://github.com/the-omega-institute/trureturing/pull/41164)

For \(K\in[8,9]\), the minimizer obeys \(1<p<2\) and \(q>6\). When \(q\ge6\), the explicit derivative of \(E_L^2\) with respect to \(q^2\), together with \(q/2<E_L(q)\le\sqrt{147/64+q^2/4}\), gives \(11/25<E_L'(q)<51/100\). The lower bound uses the increasing function \(q/[4\sqrt{147/64+q^2/4}]\), and the upper bound uses
\[
 \frac{q^2-13/16}{\sqrt{(q^2-13/16)^2+36}}>49/50 .
\]
The exact replay gives \(E_H'(1)<13/50\) and \(E_H'(2)>51/100\), so the derivative of the objective is negative at \(p=1\) and positive at \(p=2\).

On each of eight rational subintervals \([a,b]\) of \([1,2]\), \(E_H(a)+E_L(8-b)\) is a lower bound for the energy at \(K=8\). Exact outward rounding of the nested roots gives \(F(8)\ge568537869/10^8>8s_1\). At \(K=9\) the trial \(p=2\) gives \(F(9)\le24834151/4000000<9s_1\). The ratio \(F(K)/K\) is strictly decreasing because the squared phase energies of each split fraction decrease with \(M^2/K^2\), and a minimizing split fraction can be held fixed when comparing two momenta. Thus the crossing in this bracket is unique.

## Strictly positive above threshold

For \(r=|\mathbf p|\), \(s=|K\hat z-\mathbf p|\), the amputated canonical vector current is
\[
 \mathcal M_e =
 \frac{(E_L(s)-E_H(r))\,e\cdot\mathbf p}
      {M_P\sqrt{c_{14}}}
       v_H(r)^\mathsf T(I-C)v_L(s).
\]
Here \(e\) is a unit transverse vector. Use \(v_H(r)\propto(1,u(r))\), \(v_L(s)\propto(-u(s),1)\) with \(u(r)=(\sqrt{(r^2-13/16)^2+36}+r^2-13/16)/6\). The species factor has the sign of \(u(r)-3u(s)\), and \(u\) strictly increases. Above the threshold an energy level intersects noncollinear radii by increasing the transverse displacement at the minimizing longitudinal split. The strict triangle inequalities hold on an open segment in radius space. Along that segment \(r\) can increase with \(s\) decreasing, so the species factor increases through at most one zero, while \(E_L(s)-E_H(r)\) strictly decreases through at most one zero. Rotating the pair about \(K\hat z\) gives an open set of nonzero \(e\cdot\mathbf p\). The energy level is regular away from its unique minimum, since a stationary point needs parallel forward momenta and equal radial velocities. The heavy–light phase space with this vertex is therefore strictly positive whenever \(s_1K>F(K)\).

## Onset at the threshold

At the crossing split use \(p<2\), \(q>6\). The bounds \(E_H(2)<5/2\) and \(E_L(6)>3\) imply nonzero energy difference, and \(u(p)<u(q)\) implies nonzero species factor. The transverse dependence of the vertex is exactly linear to leading order. Write \(\alpha=E_H''(p)+E_L''(q)>0\), \(\beta=v(1/p+1/q)>0\) and \(\epsilon=\Omega-F(K)\). The linear change from the Hessian to an isotropic quadratic form has volume factor \(1/(\sqrt\alpha\,\beta)\) and adds another factor \(1/\beta\) from the squared polarization. The radial delta integral and angular average give \((2\epsilon)^{3/2}\cdot4\pi/3\). More precisely, the leading coefficient multiplying \((2\epsilon)^{3/2}\) at the crossing is
\[
 \frac{(E_L-E_H)^2|v_H^\mathsf T(I-C)v_L|^2}
 {16\pi^2 M_P^2 c_{14} E_HE_L}\,
 \frac{4\pi}{3\sqrt\alpha\,\beta^2}.
\]
The normalization uses distinguishable daughters and the Wightman convention of the original matter cut. Coefficients are evaluated at the minimizing radii. The threshold value is zero by the same local estimate. Finally \(F'(K)=v\), and for each radial dispersion
\[
 E_a(r)-rE_a'(r)=\frac{v_a(r)^\mathsf T M^2v_a(r)}{E_a(r)}>0 .
\]
Hence \((s_1K-F(K))'|_{K_*}=(F(K_*)-K_*F'(K_*))/K_*>0\). Substitution into the excess-energy asymptotic gives the power \(3/2\) on the free spin-one shell. The location of the dressed pole requires its full retarded self-energy.

~~~sh
python3 ch39-aether-spin-one-onset.py
~~~
