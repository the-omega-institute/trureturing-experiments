# Fixed-shear timelike comparisons at and after first conjugacy

Run `python3 ch39-post-conjugate-spin-shear.py` from this directory. The replay verifies a pair of polynomial paths with the same endpoints and proper times, and an endpoint budget below the bounds for a centered pair or a central reference. [Experiment #1153](https://github.com/the-omega-institute/trureturing-experiments/issues/1153) · [Coercive regime #1151](https://github.com/the-omega-institute/trureturing-experiments/issues/1151)

## Timelike lifts and shear

Fix the marked Brinkmann metric
\[
g=-2\,du\,dv+|dx|^2+x^{\mathsf T}Kx\,du^2,\qquad K=\operatorname{diag}(k,-k),\qquad 0\le u\le1.
\]
The first axis is defocusing and the second focusing. Take \(\partial_v\) future null. Each controlled path starts at \((0,0,0)\) and ends at \((1,\Delta v,0)\) in coordinates \((u,v,x)\). Parameterize by the increasing \(u\). For a transverse path \(x\), write the action density \(a_x=|x'|^2+x^{\mathsf T}Kx\) and the action \(E[x]=\int_0^1 a_x\). The squared tangent is \(g(\gamma',\gamma')=a_x-2v'\). A smooth transverse path has a future timelike lift with the prescribed endpoints exactly when \(E[x]<2\Delta v\). Necessity follows by integration. Sufficiency follows by setting \(v'=(a_x+2\Delta v-E[x])/2\). This gives constant proper-time rate and total proper time \(\sqrt{2\Delta v-E[x]}\), the maximum for that transverse path by Cauchy–Schwarz. [Flores and Sánchez, *Causality and Conjugate Points in General Plane Waves*, §6](https://arxiv.org/abs/gr-qc/0211086)

In the null frame \(e_u=\partial_u+(x^{\mathsf T}Kx/2)\partial_v\), \(e_v=\partial_v\), \(e_i=\partial_{x_i}\), the connection along a path is the null-rotation generator with transverse coefficient \(-Kx\). In components a parallel vector has constant \(U^u\), with \((U^\perp)'=U^uKx\) and \((U^v)'=(Kx)\cdot U^\perp\). Integrating gives the null rotation \(N_s\) with \(s=\int_0^1 Kx\,du\). The generators commute. For the comparison that traverses path 1 and returns along path 2, the common endpoint gauge gives \(P_2^{-1}P_1=N_z\), where
\[
z=K\int_0^1 d\,du,\qquad d=x_1-x_2.
\]
Thus the shear fixes both means of the difference. Write \(c=(x_1+x_2)/2\). Expanding the quadratic form gives
\[
\frac{E[x_1]+E[x_2]}2=E[c]+\frac14E[d].
\]
A centered pair has \(c=0\). A central reference has \(x_2=0\), hence \(x_1=d\). [Integrated null transport #959](https://github.com/the-omega-institute/trureturing-experiments/pull/959)

## At the first conjugate phase

The transverse Jacobi equations on the two axes are \(x_+''=kx_+\) and \(x_-''=-kx_-\). With zero initial position and unit velocity, the solutions are \(\sinh(\sqrt{k}\,u)/\sqrt{k}\) and \(\sin(\sqrt{k}\,u)/\sqrt{k}\), respectively. The first conjugate phase is \(u=\pi/\sqrt{k}\) and has multiplicity one. [Harte and Drivas, *Caustics and Wave Propagation in Curved Spacetimes*, Eq. (3.3)](https://arxiv.org/abs/1202.0540)

At \(k=\pi^2\), the focusing action \(\int_0^1 (w'^2-kw^2)\,du\) is nonnegative by the Dirichlet Poincaré inequality. A multiple of \(\sin(\pi u)\) supplies any focusing mean at zero cost. The defocusing minimum for mean \(m\) is \(m^2/S_+\), where, with \(r=\sqrt{k}\),
\[
G_+(u)=\frac{1-\cosh(r(u-\tfrac12))/\cosh(r/2)}{k},\qquad
S_+=\int_0^1G_+(u)\,du=\frac{1-2\tanh(r/2)/r}{k}>0 .
\]
Indeed \(G_+\) has zero endpoints and satisfies \((-\partial_u^2+k)G_+=1\). The path \(mG_+/S_+\) has the required mean. Every zero-mean variation pairs to zero with this path in the action bilinear form, leaving the minimum \(m^2/S_+\).

Let \(z_+\) be the defocusing component of the prescribed shear. The least possible maximum of the two actions for freely chosen paths is \(z_+^2/(4k^2S_+)\). The average-action identity gives the lower bound since \(E[c]\ge0\). The bound is attained by \(c=0\) and a difference built from the defocusing minimizer and the focusing ground mode. This also gives the centered minimum. With a central reference the least maximum is \(z_+^2/(k^2S_+)\). Thus in each case \(2\Delta v\) must strictly exceed the stated minimum. In particular a pure focusing shear is possible for any positive budget at \(k=\pi^2\).

## Beyond the first conjugate phase

For \(\pi^2<k<4\pi^2\), fix any smooth difference \(d\) with the specified means and let \(c=A\sin(\pi u)e_-\), where \(e_-\) is the focusing axis. Both actions of \(x_{1,2}=c\pm d/2\) are quadratics in \(A\) with leading coefficient \((\pi^2-k)/2<0\). The shear is independent of \(A\). Both actions go to \(-\infty\), so every prescribed shear is reachable for every real \(\Delta v\). At fixed endpoints both proper times can grow arbitrarily under the constant-rate lifts. This argument uses the global Brinkmann plane wave with unrestricted transverse excursions and freely controlled accelerated paths. The bounded replay below uses a finite excursion.

With centered paths or a central reference, the focusing means are fixed by the shear. For any zero-mean variation \(w\) vanishing at both endpoints, its periodic extension is in periodic \(H^1\). The periodic Fourier expansion has no constant mode and gives \(\int w'^2\ge4\pi^2\int w^2\). Consequently the focusing action is positive on nonzero zero-mean variations for \(k<4\pi^2\). For \(\pi^2<k<4\pi^2\), the function
\[
G_-(u)=\frac{\cos(r(u-\tfrac12))/\cos(r/2)-1}{k},\qquad
S_-=\int_0^1G_-(u)\,du=\frac{2\tan(r/2)/r-1}{k}<0
\]
has zero endpoints and satisfies \((-\partial_u^2-k)G_-=1\). Hence the focusing path \(mG_-/S_-\) of prescribed mean \(m\) has action \(m^2/S_-\). Integration by parts makes every zero-mean variation orthogonal to it in the action. Positivity on those variations proves this is the finite minimum, which can be negative.

Write \(C=z_+^2/(k^2 S_+)+z_-^2/(k^2 S_-)\), the minimum action of the difference \(d\). For \(c=0\) the least maximum individual action is \(C/4\). With a central reference it is \(\max(0,C)\), since the reference action is zero. The respective conditions are \(2\Delta v>C/4\) and \(2\Delta v>\max(0,C)\). These formulas use the centered condition \(x_1+x_2=0\) and the central reference \(x_2=0\) in the supplied coordinates.

## Bounded rational witness

Set \(k=16\) and \(p(u)=u^2(1-u)^2\). Choose \(x_1=(p,3p)\), \(x_2=(-p,3p)\), and the same \(v\) on both paths by setting \(v'=(a_{x_1}+1/36)/2\), \(v(0)=0\). Each action is \(-4/315\), so both have \(\Delta v=19/2520\) and proper time \(1/6\). The squared tangent is constantly \(-1/36\). At both endpoints \(x'=0\) and \(v'=1/72\). The two paths stay within the screen radius \(\sqrt{10}/16<1/5\) since \(0\le p\le1/16\).

The relative shear is \(z=(16/15,0)\). At the same shear a centered path on each branch must have defocusing mean of magnitude \(1/30\). Its focusing mean is zero. Cauchy–Schwarz and the zero-mean focusing bound give each action at least \(16(1/30)^2=4/225>2\Delta v\). The path compared to the central reference instead has defocusing mean \(1/15\) and action at least \(16/225\). The positive longitudinal budget permits the central reference itself to be timelike.

For a supplied future unit vector \(T\) used to mark the clock, the relative Levi-Civita transport has squared displacement \(-2[g(T,N_zT)+1]=(T^u)^2|z|^2\). The common initial unit tangent in this example has \(T^u=6\), giving \(1024/25\) despite equal elapsed proper times. This compares a parallel transported clock mark. The accelerated proper-time readings use the respective worldline tangents. [Clock displacement under null transport #1001](https://github.com/the-omega-institute/trureturing-experiments/pull/1001)
