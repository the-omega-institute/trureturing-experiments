# Exact trace admissibility on a flat planar momentum slice

Fix a positive-volume, expanding reference in the marked ADM model for radiation, with material equation of state \(\rho_{\rm f}(n)=C_{\rm mat}n^{4/3}\). Work in material spatial coordinates on the coordinate \(2\pi\)-torus with fixed homogeneous material density \(D_0\) and spatial volume density \(V=a^3\). Keep the logarithmic metric shape identically zero and prescribe the scalar trace-free momentum
\[
   P=\frac{\Pi_*\delta\cos\theta}{6}\operatorname{diag}(2,-1,-1),
   \qquad \theta=Nx^1,\quad \Pi_*=M^2Vh,\quad X=(N/(ah))^2 .
\]
Here \(h>0\) is the reference expansion, \(M\) is the ADM mass normalization, \(N\ge1\) is an integer and the amplitude \(\delta\ge0\). Seek a negative trace in the inversion-even planar section, \(T=-\Pi_* y(\theta)\), with \(y>0\) and periodic. The longitudinal material momentum is an exact gradient on this slice, so the zero-circulation requirement is satisfied. [Exact radiation pressure and quartic row](https://github.com/the-omega-institute/trureturing-experiments/blob/3c5167241d8781eb5fc4d76409361b7f7b03894c/experiments/quantum-geometry/marked-radiation-quartic-jet/README.md) · [Negative quartic Taylor coefficient](https://github.com/the-omega-institute/trureturing-experiments/blob/1879582951ad41c181ab686f4e009acc3037d844/experiments/quantum-geometry/radiation-collinear-negative-quartic/README.md)

Any such regular negative-trace solution has a positive integrated Hamiltonian that grows at least linearly in \(\delta\) along any family of existing branches with unbounded amplitude. For \(X>6\) a nonempty range of amplitudes has no even \(C^2\) trace solution. On the Hessian branch connected continuously to the homogeneous trace, there is also a fourth-derivative obstruction at \(X=9/2,\ \delta=\sqrt3\), even though the second-order compatibility condition holds there.

## Exact constraint and energy

The flat metric has zero spatial curvature. The gravitational momentum constraint is
\[
      C_1=-\tfrac23(\Pi_*\delta\cos\theta+T)_{,1},
      \qquad C_2=C_3=0 .
\]
For the fluid let \(u\in[0,1)\) denote physical speed squared. At fixed material density the exact normal energy \(\mathcal E\) satisfies
\[
       z=u(1-u)^{-2/3},\qquad
       \mathcal E=3M^2Vh^2(1+u/3)(1-u)^{-1/3},
       \qquad z=\frac{X}{36}(\delta\sin\theta+y')^2 .
\]
Indeed, the reference pressure normalization is \(s=4M^2Vh^2\) and \(z=\gamma^{ij}C_iC_j/s^2\). The constitutive relation \(u\mapsto u(1-u)^{-2/3}\) is strictly increasing from zero to infinity and so specifies one physical speed for every finite nonnegative \(z\). The exact negative-trace constraint becomes
\[
                y^2=\delta^2\cos^2\theta+
                          9(1+u/3)(1-u)^{-1/3}.
\]
The last term is at least \(9\), with equality exactly when \(z=0\). Denote the coordinate volume by \(\mathcal V\) and the periodic mean by angle brackets. The conformal Hamiltonian \(H_\eta=-2ah\int T\) satisfies
\[
 \frac{H_\eta}{2ah\Pi_*\mathcal V}
      =\langle y\rangle\ge
      \left\langle\sqrt{9+\delta^2\cos^2\theta}\right\rangle
      \ge \max(3,2\delta/\pi).
\]
The first bound is strict for \(\delta>0\). Equality of continuous integrands would force the pointwise equality and hence \(y=\sqrt{9+\delta^2\cos^2\theta}\). The condition \(z=0\) would also require \(y'=-\delta\sin\theta\) everywhere, which fails for this pointwise square root, for example at \(\theta=\pi/2\). Thus the exact energy bound holds for every admitted regular branch. The negative quartic coefficient lies in a local Taylor expansion of this energy.

## Reflection-point domain obstruction

At \(\theta=0\), inversion symmetry gives \(y'(0)=0\). Thus \(z(0)=0\), and the constraint fixes \(y_0=y(0)=\sqrt{9+\delta^2}\). Near \(z=0\) the exact matter term expands as
\[
       9(1+u(z)/3)(1-u(z))^{-1/3}
           =9+6z-z^2+O(z^3).
\]
Using only \(C^2\) regularity and evenness, the equation at order \(\theta^2\), with \(w=y''(0)\), is
\[
                   6(y_0w+\delta^2)=X(\delta+w)^2.
\]
Set \(\ell=\delta+w\) and \(t=\delta/y_0\in(0,1)\) for \(\delta>0\). The quadratic condition is
\[
             X\ell^2-6y_0\ell+6\delta(y_0-\delta)=0.
\]
Its discriminant is \(36y_0^2[1-(2X/3)t(1-t)]\), which requires
\[
                    X t(1-t)\le\frac32 .
\]
Since \(t(1-t)\le1/4\), the first value of \(X\) where the inequality can fail is \(6\). At \(X=6\) equality occurs at \(t=1/2\), equivalently \(\delta=\sqrt3\). When \(X>6\), define
\[
 t_\pm=\frac{1\pm\sqrt{1-6/X}}2,\qquad
 \delta_\pm=\frac{3t_\pm}{\sqrt{1-t_\pm^2}}.
\]
For \(\delta_-<\delta<\delta_+\), the quadratic has no real Hessian. The exact even \(C^2\) negative-trace equation has no solution on this fixed slice. At \(X=10\), for example, the interval is approximately \((0.560869,4.238454)\). The necessary condition uses only the reflection point, so it does not imply periodic existence outside that interval.

The smaller root of the Hessian equation connects to the homogeneous solution \(y=3\) as \(\delta\to0\). It is
\[
    w=\frac{3y_0-\sqrt{9y_0^2-6X\delta(y_0-\delta)}}{X}-\delta.
\]
In particular \(w=(X-6)\delta^2/18+O(\delta^3)\), matching the quartic experiment's second-order trace profile.

## A fourth-derivative resonance

Suppose that an even \(C^4\) solution exists, and let \(v_4=y^{(4)}(0)\). The coefficient of \(\theta^4\) in the same exact row gives
\[
       \frac{y_0v_4}{12}+\frac{w^2}{4}-\frac{\delta^2}{3}
          =\frac{X\ell(v_4-\delta)}{18}
                            -\frac{X^2\ell^4}{1296}.
\]
The coefficient multiplying \(v_4\) after bringing both sides together vanishes precisely if \(X\ell/y_0=3/2\). This occurs on the smaller Hessian branch when \(Xt(1-t)=9/8\). At \(X=9/2,\ \delta=\sqrt3\), one has \(y_0=2\sqrt3\), \(\ell=2\sqrt3/3\), \(w=-\sqrt3/3\). The Hessian equation holds with a strictly positive discriminant, but the two constant terms of the fourth-order equation are \(-11/12\) and \(-19/36\), respectively. Their difference is \(-7/18\). There is no fourth derivative that satisfies this equation.

For every \(\delta\ge0\) at \(X=9/2\), the second-order discriminant is at least \(9y_0^2>0\). A \(C^2\)-continuous family from the homogeneous solution therefore cannot switch from the smaller Hessian root to the larger one. If it reaches \(\delta=\sqrt3\), the member there cannot be \(C^4\).

More generally on the fourth-order resonance curve \(Xt(1-t)=9/8\) the residual constant, divided by \(y_0^2\), simplifies to
\[
   \frac{t(t-1)(16t^3+24t^2+4t-3)}{36(1+t)}.
\]
In particular it is nonzero for every \(1/2\le t<1\). For \(9/2\le X<6\), this proves that the branch continuously connected to the homogeneous root cannot remain \(C^4\) through every amplitude. The periodic existence problem, lower regularity and higher-order compatibility at other parameters remain open.

## Replay

    python3 -B ch39-radiation-exact-momentum-domain.py

The standard-library replay computes the forbidden amplitude intervals, tests the small-amplitude Hessian expansion against the published trace jet, and uses exact rational arithmetic for the fourth-order residual at the resonance and for the displayed factorization at sample points. It also evaluates the integrated lower bound by midpoint quadrature. These computations check the local and pointwise identities without solving the full periodic trace equation. The proof establishes necessary conditions and the bound directly from the exact fluid law.
