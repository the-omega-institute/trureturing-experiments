# Periodic viscosity traces for curved planar marked radiation data

Fix a positive-volume reference and a dimensionless spatial scale \(X>0\). In the inversion-even planar sector of the marked radiation ADM model, take smooth real \(2\pi\)-periodic even profiles \(u,p\). The metric and mixed trace-free momentum on a constant-volume slice are
\[
 \gamma=a^2\operatorname{diag}(e^{2u},e^{-u},e^{-u}),\qquad
 P=\Pi_* p\,\operatorname{diag}(2,-1,-1)/6,\qquad
 \Pi_*=M^2a^3h.
\]
The argument includes a single standing Fourier mode as well as arbitrary smooth even profiles in this commuting planar sector. Under a strictly positive pointwise lower-trace condition specified below, the exact negative-trace constraint has a unique periodic Lipschitz viscosity trace. It depends continuously on the prescribed data. [Exact planar row](https://github.com/the-omega-institute/trureturing-experiments/blob/7d368e095daf704ab6fdaf58b83363f429dc1967/experiments/quantum-geometry/radiation-single-standing-quartic/README.md) · [Flat viscosity trace](https://github.com/the-omega-institute/trureturing-experiments/pull/2401) · [Research question](https://github.com/the-omega-institute/trureturing-experiments/issues/2406)

## The exact primitive

In the dimensionless spatial coordinate \(\theta\), the scalar curvature and longitudinal momentum row are
\[
 \mathcal R=Xe^{-2u}\left(2u''-\tfrac72(u')^2\right),\qquad
 C=\sqrt X\left[p u'-\tfrac23(p+\widehat T)'\right],
 \qquad \widehat T=T/\Pi_* .
\]
The evenness assumption makes \(pu'\) odd with zero period integral. Consequently \(J(\theta)=\int_0^\theta p(s)u'(s)\,ds\) is even and periodic. Let
\[
 y=-\widehat T,\qquad r=p-\tfrac32J,\qquad w=r-y,\qquad
 A=Xe^{-2u}/36,\qquad V=p^2-\tfrac32\mathcal R .
\]
Then \(C=-2\sqrt X\,w'/3\). The squared normalized fluid momentum is \(z=e^{-2u}C^2/16=A(w')^2\), using the exact fixed-density radiation pressure normalization. The negative-trace constraint is
\[
             y^2=V+R(z),\qquad
 R(z)=12\lambda-3\lambda^{-2},\qquad z=\lambda^2-\lambda^{-1},\quad\lambda\ge1 .
\]
This is the exact constitutive relation, with \(R(0)=9\), \(R\) increasing and \(R'(z)=6/\lambda\le6\). The material momentum covector is longitudinal and an exact derivative of periodic \(w\), up to slice constants. Thus even in the Lipschitz formulation the circulation and its periods vanish in the distributional interpretation. Adding a constant to the primitive \(J\) translates \(r,w\) by the same constant and leaves \(y\) invariant.

Assume
\[
                  V(\theta)+9\ge m^2>0
\]
uniformly for some \(m>0\). This is an open condition on the smooth shape and momentum data when expressed with a strict positive lower bound. It holds at the homogeneous reference. Every regular negative-trace solution on this set has \(y\ge m\).

## Proper Hamilton-Jacobi equation

Use the continuous, continuously differentiable extension
\[
 G_m(y)=\begin{cases}y^2&y\ge m,\\2my-m^2&y<m.\end{cases}
\]
Its derivative is at least \(2m\). The viscosity equation is
\[
             F(\theta,w,w')=R(A(\theta)(w')^2)+V(\theta)-G_m(r(\theta)-w)=0.
\]
It is strictly increasing in the unknown, with properness bound \(2m\). It is coercive in the derivative uniformly on the circle because \(A\) has positive minimum and \(R(z)\to\infty\). Its upper barrier is the algebraic profile
\[
       W_*(\theta)=r(\theta)-\sqrt{9+V(\theta)} .
\]
Indeed every test from below has nonnegative residual there, since \(R(z)\ge9\). The constant \(b=\min_\theta W_*(\theta)\) is a subsolution, since \(r-b\ge\sqrt{9+V}\). Comparison follows by doubling the angular variables. If a bounded continuous subsolution exceeds a supersolution somewhere, the maximizing points in the usual squared-distance penalty coalesce. The subsolution inequality and uniform coercivity bound the common test derivative. Uniform continuity in position on this bounded set and strict increase in the unknown then contradict the positive difference. This proves uniqueness and the ordering \(b\le w\le W_*\). In particular \(r-w\ge m\), so the extension in \(G_m\) does not enter the physical equation.

An elementary existence construction uses the periodic monotone grid. With \(h=2\pi/M\), let
\[
   L_i(w)=\max\{0,(w_i-w_{i-1})/h,(w_i-w_{i+1})/h\},
   \qquad
   F_i=R(A_i L_i(w)^2)+V_i-G_m(r_i-w_i).
\]
Each scalar equation \(F_i=0\) with the neighbors fixed is strictly increasing from negative to positive values as the center varies, has a unique root, and its root increases when either neighbor increases. The sampled upper barrier is a discrete supersolution and the constant lower barrier is a subsolution. Iterating the simultaneous scalar-root map down from the upper barrier gives decreasing vectors bounded by the lower barrier. Their grid-wise limits satisfy all scalar equations by continuity. The discrete solution is unique by the maximum-difference argument using the same strict properness. Sequential forward and backward updates from the upper barrier also converge by the same monotonicity.

Set \(D=\max_\theta[G_m(r-b)-V]\ge9\). At a grid solution the constituent energy \(R(A_i L_i^2)\) is at most \(D\), hence
\[
           L_i\le \sqrt{R^{-1}(D)/\min A}.
\]
Every edge occurs in one of its two adjacent positive differences, so the piecewise linear interpolants have this uniform Lipschitz bound. Compactness gives uniformly convergent subsequences. At a strict local maximum or minimum of the difference with a smooth test, choose grid maxima or minima of that difference in a small neighborhood. The monotonicity of the two neighbor arguments and consistency of the positive-difference slope \(L_i\) on the test function yield the viscosity inequality in the limit. Strictness can be obtained by a vanishing higher-order test perturbation. Thus every cluster point solves the same periodic proper equation. Comparison gives uniform convergence of the whole mesh sequence and establishes existence. The solution inherits evenness from reflection by uniqueness. It is Lipschitz and satisfies the exact trace equation at almost every point of differentiability. Any regular negative-trace solution on this data set coincides with it.

## Stability under changes of classical data

For two coefficient sets \(A_i,V_i,r_i\) on a uniformly bounded family of such data with common lower constants \(m>0\) and \(\min A_i>0\), let \(L\) be a common Lipschitz bound of their solutions and \(Y\ge m\) an upper bound of the arguments \(r_i-w_j\) across both families. For any common test derivative of magnitude at most \(L\), the deviation of one residual from the other is bounded by
\[
 \varepsilon=6L^2\|A_1-A_2\|_\infty+\|V_1-V_2\|_\infty
                            +2Y\|r_1-r_2\|_\infty .
\]
The factors follow from the derivative bounds of \(R\) and \(G_m\) on the relevant arguments. A viscosity test of a Lipschitz profile has gradient bounded by its Lipschitz constant. Thus the solution of the second problem is a subsolution of the first after subtraction of \(\varepsilon/(2m)\), and a supersolution after addition of the same amount. Comparison implies
\[
 \|w_1-w_2\|_\infty\le \varepsilon/(2m),\qquad
 \|y_1-y_2\|_\infty\le \|r_1-r_2\|_\infty+\varepsilon/(2m).
\]
Since \(r\) only involves the periodic primitive of \(pu'\), and \(V\) involves \(u\) through its first two derivatives, this gives local continuity of the exact trace in the \(C^2\) shape and \(C^0\) momentum topology, for even smooth data staying in a uniformly positive lower-trace set. Here \(X\) also varies over a compact subset of the positive line. The integrated conformal Hamiltonian \(H_\eta=2ah\Pi_*\int y\) is continuous in these reduced data at a fixed volume and reference scale.

## Replay

    python3 -B ch39-radiation-planar-viscosity.py

For \(u=U\cos\theta\), \(p=P\cos\theta\), the primitive is \(J=-UP\sin^2\theta/2\), so \(r=P\cos\theta+3UP\sin^2\theta/4\). The standard-library solver uses the exact scalar constitutive inversion for each local monotone update and sweeps both directions on the circle. It checks the reflection symmetry and discrete residual of the exact constitutive law at every node. Three curved planar standing-wave fixtures at \((X,U,P)=(1,0.1,0.5),(3,0.08,0.75),(2,-0.12,0.55)\) refine from 128 to 1024 cells. The discrete residual is at most \(2.1\times10^{-13}\) at 1024 cells. The maximum shared-node refinement changes for the largest two grids are approximately \(2.53\times10^{-5},1.38\times10^{-4},1.12\times10^{-4}\). All fixtures maintain positive trace bounds. The analytic construction applies to general even planar profiles satisfying the stated lower bound. The full weak Einstein-matter equations, extension beyond the planar sector, and quantization of the resulting Hamiltonian remain open.
