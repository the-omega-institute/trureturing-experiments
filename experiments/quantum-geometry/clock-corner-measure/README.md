# Positivity selects the weak lapse measure at a strict radiation trace corner

The exact one-dimensional marked radiation trace can have a strict corner at the reflection point. The [integrable lapse construction](https://github.com/the-omega-institute/trureturing-experiments/pull/2411) then gives a nonnegative density that vanishes on both sides of the corner, possibly diverging at the other reflection point. Here we prove uniqueness among **all finite nonnegative measures**, classify the signed kernel, and prove convergence under smooth drift regularization.

## Weak measure equation and interface signs

Use angular spatial coordinate \(\theta\in[-\pi,\pi]\) with endpoints identified, set \(\beta=N_{\mathrm{wave}}b^1\), and write the adjoint of the trace linearization in the material gauge as

\[
 a\mu-\partial_\theta(\beta\mu)=\nu .
\]

Here \(a=2hy/3>0\) is continuous. The clock source \(\nu=L\,d\theta\) is positive and diffuse, with \(L=2a_{\mathrm{scale}}h\). Here \(a\) always denotes the damping coefficient. The analysis also permits a nonnegative \(L^1\) source, or a finite source measure. On \(0<\theta<\pi\) we have \(\beta=-k(\theta)<0\), with \(k>0\), \(k(0^+)>0\) and \(k(\pi-s)\sim\kappa s\), \(\kappa>0\). Inversion gives the opposite sign on the other half. The coefficient is bounded, with a jump at 0. Its value there may be any fixed finite Borel representative. At the other reflection point it is zero.

Suppose \(\mu\) is a finite signed measure. Since \(\partial_\theta(\beta\mu)=a\mu-\nu\) is a finite measure, \(\beta\mu=F\,d\theta\) with \(F\in BV\). For example, subtract the periodic BV primitive of its mean-zero derivative; a distribution with derivative zero on the circle is constant. Where \(\beta\neq0\), division gives \(d\mu=(F/\beta)d\theta\). The singular part of \(\mu\) is therefore confined to the two reflection points. No singular continuous part is possible.

Near \(\pi\), the one-sided flux limits must be zero because \(F/\beta\) is integrable and \(|\beta|\) vanishes linearly. Distributional jump balance gives

\[
 a(\pi)\mu\{\pi\}=\nu\{\pi\}.
\]

At the strict corner set \(c_+=-F(0^+)\) and \(c_-=F(0^-)\). The jump relation is

\[
 a(0)\mu\{0\}+c_++c_-=\nu\{0\}.
\]

An atom at 0 must vanish if the chosen \(\beta(0)\ne0\), since \(\beta\mu\) has a density.

Use outward half coordinates \(s=|\theta|\), and set \(q_\pm(s)=k(s)N(\pm s)\) for the density \(N\). The half-cycle equation with the appropriate pushforward source \(\nu_\pm\) is

\[
 dq_\pm+\frac{a(\pm s)}{k(s)}q_\pm\,ds=d\nu_\pm,
 \qquad q_\pm(0^+)=c_\pm .
\]

For a diffuse source this is an ordinary first-order equation in the weak sense. For an arbitrary finite source restricted to the open half use the right-continuous solution on that interval

\[
 q_\pm(s)=c_\pm E_\pm(0,s)+\int_{(0,s]} E_\pm(u,s)\,d\nu_\pm(u),
 \qquad E_\pm(u,s)=\exp\left[-\int_u^s\frac{a(\pm r)}{k(r)}dr\right].
\]

At the far endpoint \(a/k\) has a divergent integral. For every fixed \(u\), the identity \(\int_u^\pi(a/k)(s)E_\pm(u,s)\,ds=1\) shows that these half densities are integrable, also for finite signed source and signed initial values. They have zero far flux by dominated convergence. This proves existence for all interface choices compatible with the jump balances.

## Positive and signed solutions

For the physical diffuse source and a nonnegative \(\mu\), both outgoing half fluxes \(c_+,c_-\) and the corner atom are nonnegative. Their sum with positive damping is zero. The corner atom and both fluxes must vanish. The other reflection atom must also vanish. The resulting nonnegative density is uniquely given by the above formula with initial values zero, independently of the value assigned to \(\beta\) at the jump. In particular, this extends the earlier integrable-density argument to every nonnegative finite measure. An atom cannot repair the vanishing lapse at a strict corner.

For a nonnegative source with an atom at the strict corner, the same formula describes all nonnegative solutions by the interface condition \(c_++c_-+a(0)m_0=\nu\{0\}\), with three nonnegative variables and \(m_0\) required to be zero when \(\beta(0)\ne0\). Thus axial reflection symmetry alone does not select a sticking atom for a corner-atomic source.

The signed homogeneous equation has a different answer. Both half densities can be homogeneous profiles with arbitrary real initial values. If \(\beta(0)=0\), the corner atom is \(-(c_++c_-)/a(0)\), so the kernel has dimension two. If \(\beta(0)\ne0\), the atom vanishes and \(c_++c_-=0\), giving a one-dimensional kernel. The signed kernel therefore depends on the drift representative at the corner. A smooth signed-resolvent argument cannot be directly applied to this discontinuous weak trace.

## Stability of the positive solution

Let \(\beta_\epsilon\) be periodic \(C^1\) drifts, uniformly bounded and converging uniformly to \(\beta\) on compact sets off the two reflection points. Let positive \(C^1\) damping coefficients \(a_\epsilon\) converge uniformly to \(a\) with a common strictly positive lower bound, and use nonnegative source densities with \(\nu_\epsilon\rightharpoonup\nu\) a finite diffuse source measure. For the classical radiation application this limit is absolutely continuous. The smooth drift positive resolvent gives a unique nonnegative \(\mu_\epsilon=N_\epsilon d\theta\). Its total mass is uniformly bounded by the exact identity \(\int a_\epsilon d\mu_\epsilon=\nu_\epsilon(\mathbb T)\).

Set \(F_\epsilon=\beta_\epsilon N_\epsilon\). Both its \(L^1\) norm and the total variation of its derivative are uniformly bounded, because \(F_\epsilon'=a_\epsilon\mu_\epsilon-\nu_\epsilon\). Compactness of bounded BV subsets in \(L^1\) and weak compactness of finite positive measures give subsequential limits \(F\) and \(\mu\) with

\[
 F'=a\mu-\nu,\qquad F\,d\theta=\beta\mu
 \quad\text{off the reflection points}.
\]

In the limit, the same flux and sign arguments force both endpoint atoms to vanish, as the source is diffuse there. They force zero outgoing corner flux. The unique positive weak solution is therefore the limit independently of the approximation. On compact subsets off the reflection points, the density convergence is strong in \(L^1\) by dividing the convergent fluxes by uniformly nonvanishing drifts. Since the limit measure is nonatomic at the two reflection points, their neighborhoods have arbitrarily small limiting mass and the approximating measures have uniformly small mass there for sufficiently small \(\epsilon\). This extends the convergence to strong \(L^1\) globally. The convergence statement concerns the fixed weak lapse equation; the consistency of a regularized time-dependent spacetime remains open.

## Periodic replay

On the circle \([-1,1]\), take damping \(a=1/2\), constant source \(f=1\), and \(\beta(s)=s-\operatorname{sign}(s)\) away from 0. On the positive half the exact limit is

\[
 k(s)=1-s,\qquad q_0(s)=2(\sqrt{1-s}-(1-s)),\qquad
 N_0(s)=2((1-s)^{-1/2}-1).
\]

The signed homogeneous half profile is \(q(s)=c\sqrt{1-s}\), whose lapse has integral \(2c\) on that half.

For \(0<\epsilon<1\), set \(g(x)=(3x-x^3)/2\) on \([-1,1]\) and extend it constantly as \(\pm1\) outside. The \(C^1\) periodic drift \(\beta_\epsilon(s)=s-g(s/\epsilon)\) matches the original for \(|s|\ge\epsilon\), has positive-to-negative drift through zero and vanishes at \(\pm1\). On the positive half its positive coefficient is \(k_\epsilon(s)=g(s/\epsilon)-s\). Integrating the half equation on \((0,\epsilon)\) gives \(0\le q_\epsilon(\epsilon)\le\epsilon\) and \(\int_0^\epsilon N_\epsilon\le2\epsilon\); the same holds for the limiting density. On \([\epsilon,1)\) the difference of fluxes is the homogeneous profile with initial value \(q_\epsilon(\epsilon)-q_0(\epsilon)\). Its absolute lapse integral is \(2|q_\epsilon(\epsilon)-q_0(\epsilon)|\le2\epsilon\). Using the inner mass identities, the total-circle \(L^1\) bound is \(8\epsilon-8\min(q_\epsilon(\epsilon),q_0(\epsilon))\le8\epsilon\).

Run the standard-library replay with

```sh
python3 ch39-clock-corner-measure.py
```

It checks the exact half and corner mass identities and evaluates the regularized inner Green integral numerically, comparing the analytic outer-profile difference and the convergence bound.
