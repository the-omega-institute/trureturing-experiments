# Exact viscosity traces on three-dimensional constant-volume ADM slices

Fix a positive-volume marked radiation slice on the coordinate three-torus in the material spatial gauge \(Z=x\), with smooth positive definite spatial metric \(\gamma\) of constant volume density \(V_{\rm vol}=\sqrt{\det\gamma}\). Prescribe smooth trace-free gravitational momentum in the exact symmetric-frame chart and positive homogeneous material density \(D_0\). The general marked material gauge permits a material momentum with nonzero circulation. We prove a unique periodic Lipschitz negative scalar trace under a pointwise positive lower-trace condition, with continuous dependence on the prescribed data. This extends the planar viscosity construction to sources with nonvanishing curl. [Exact ADM scalar row](https://github.com/the-omega-institute/trureturing-experiments/blob/3c5167241d8781eb5fc4d76409361b7f7b03894c/experiments/quantum-geometry/marked-radiation-quartic-jet/README.md) · [Smooth near-reference graph](https://github.com/the-omega-institute/trureturing-experiments/pull/2131) · [Curved planar viscosity trace](https://github.com/the-omega-institute/trureturing-experiments/pull/2407)

## Normalization of the full momentum covector

Use reference \(h>0\) with \(3M^2V_{\rm vol}h^2=V_{\rm vol}\rho_{\rm f}(D_0/V_{\rm vol})\) and put \(\Pi_*=M^2V_{\rm vol}h\), \(t=T/\Pi_*\). Write \(J=\pi\gamma-TI/3\) for the trace-free mixed momentum and \(P_{\rm sym}\) for its symmetric-frame representative. The trace-free part of the gravitational momentum covector and the full covector are
\[
 (C_{\rm tf})_i=-2\partial_jJ^j{}_i+2\Gamma^k_{ji}J^j{}_k,\qquad
 C_i=(C_{\rm tf})_i-\tfrac23\partial_iT .
\]
Define
\[
 B=\frac{3C_{\rm tf}}{2\Pi_*},\qquad
 Q=\frac{\gamma^{-1}}{36h^2},\qquad
 V=\frac{6\operatorname{tr}(P_{\rm sym}^2)}{\Pi_*^2}
       -\frac{3R_\gamma}{2h^2}.
\]
The scalar curvature is \(R_\gamma\). The pressure normalization is \(4h\Pi_*\), so the normalized squared material momentum and exact trace constraint are
\[
 z=(B-\nabla t)^\mathsf T Q(B-\nabla t),\qquad
 t^2=V+R(z),\qquad R(z)=12\lambda-3\lambda^{-2},\quad z=\lambda^2-\lambda^{-1},
 \quad\lambda\ge1 .
\]
This follows by multiplying the scaled gravitational scalar row by three and substituting the exact radiation normal energy. The material label momentum is the negative of \(C\) in the fixed spatial gauge. The derivation retains the full covector \(B\), including its transverse and harmonic components.

Assume \(9+V\ge m^2>0\) pointwise and require the expanding negative-trace branch \(t<0\). Let
\[
       G_m(y)=\begin{cases}y^2&y\ge m,\\2my-m^2&y<m.\end{cases}
\]
The proper equation is
\[
 F(x,t,\nabla t)
    =R\big((B-\nabla t)^\mathsf TQ(B-\nabla t)\big)
                    +V-G_m(-t)=0 .
\]

## Periodic existence, uniqueness and exact a.e. constraints

The pressure is increasing, unbounded and satisfies \(0<R'(z)=6/\lambda\le6\). On the compact torus \(Q\) is uniformly positive definite. Consequently \(F\) is coercive in its gradient variable on bounded ranges of \(t\), and \(F\) increases in \(t\) with properness constant \(2m\).

Define
\[
 D=\max_x [V+R(B^\mathsf TQ B)],\qquad
 \ell=-\sqrt D,\qquad s(x)=-\sqrt{9+V(x)}.
\]
The constant \(\ell\) is a subsolution and \(s\) is a supersolution, since \(R(z)\ge9\). Both are negative and \(\ell\le s\le-m\). For comparison of bounded upper semicontinuous subsolutions and lower semicontinuous supersolutions, use the squared-distance doubling of the spatial variables. At a hypothetical positive maximum of their difference, the test gradient is uniformly bounded by the subsolution inequality and coercivity. The maximizing points coalesce. Uniform continuity of \(F\) in position over the bounded gradient and value ranges then contradicts the properness inequality \(2m\) times the positive difference. The compact periodic version of Perron's construction now gives a continuous viscosity solution between \(\ell,s\), and comparison makes it unique. The upper semicontinuous envelope of the supremum of bounded subsolutions is a subsolution by test-function stability, and its lower envelope is a supersolution by the local upper-bump argument of Perron's method. Comparison identifies these envelopes. [Crandall, Ishii and Lions on comparison and Perron's method](https://doi.org/10.1090/S0273-0979-1992-00266-5)

Let \(q_{\min}>0\) be a uniform lower eigenvalue bound of \(Q\). The subsolution test gradients obey
\[
     |p|\le L_0=\|B\|_\infty+
             \sqrt{R^{-1}(D-\min V)/q_{\min}},
\]
because \(t^2\le D\). This gives a global Lipschitz bound for the periodic lift to Euclidean space. For fixed \(x_0\) and \(L'>L_0\), a positive maximum of \(t(x)-t(x_0)-L'|x-x_0|\) would be attained away from \(x_0\), by boundedness on the lift. The radial test there would have gradient magnitude \(L'>L_0\), contradicting the subsolution bound. Then let \(L'\downarrow L_0\) and interchange the points.

The solution is differentiable almost everywhere. At differentiability points the viscosity equation holds in the usual gradient sense. This follows by approximating the linear tangent from above and below with smooth penalized tests whose contact points and gradients converge to the given point and gradient. Since \(t\le-m\), the extension \(G_m\) is inactive and the exact trace relation holds almost everywhere. The material momenta defined by the exact full covector are bounded and satisfy the spatial rows in the distributional sense. The bound on \(z\) keeps the fluid speed uniformly below light speed. A classical negative trace must satisfy \(t\le s\), so any such smooth solution is also this unique viscosity solution. In particular this agrees with the local smooth trace graph wherever that graph exists on the same branch.

## Continuous dependence and a nonplanar grid

Consider two coefficient sets on a bounded family with common lower constants \(m,q_{\min}\). Let \(L_0\) bound the Lipschitz constants, \(B_{\max}\) bound both covectors, and \(q_{\max}\) bound the operator norms of both matrices. Write \(L=L_0+B_{\max}\). For every relevant test gradient, the difference of the quadratic momentum arguments is bounded by
\[
        L^2\|Q_1-Q_2\|_\infty
             +2q_{\max}L\|B_1-B_2\|_\infty .
\]
The pressure derivative bound and comparison after a constant shift therefore give
\[
 \|t_1-t_2\|_\infty\le
   \frac{\|V_1-V_2\|_\infty+6L^2\|Q_1-Q_2\|_\infty
                            +12q_{\max}L\|B_1-B_2\|_\infty}{2m}.
\]
The coefficients are continuous in the \(C^2\) metric and \(C^1\) trace-free momentum topology on bounded regular constant-volume data families. The exact integrated trace Hamiltonian at fixed volume and reference scale is consequently continuous.

The replay uses a constant isotropic metric with \(M=a=h=1\) and the symmetric off-diagonal trace-free momentum entries
\[
 J_{12}/\Pi_*=\alpha\cos x,\qquad
 J_{23}/\Pi_*=\beta\cos y,\qquad
 J_{31}/\Pi_*=\gamma_0\cos z .
\]
The other entries follow by symmetry, with zero diagonal. The covector and potential are
\[
 B=3(\gamma_0\sin z,\alpha\sin x,\beta\sin y),\qquad
 V=12(\alpha^2\cos^2x+\beta^2\cos^2y+\gamma_0^2\cos^2z).
\]
Thus \(B\) has nonzero curl when the amplitudes are nonzero. For example \(\partial_x B_2=3\alpha\cos x\) whereas \(\partial_y B_1=0\). It cannot be removed by a scalar primitive.

For \(Q=I/36\) use a Cartesian periodic Godunov stencil for each shifted component,
\[
 a_j(t)=\max\{0,D_j^-t-B_j,B_j-D_j^+t\},\qquad
 z_{\rm grid}=\sum_j a_j(t)^2/36.
\]
It converges to the exact momentum expression on smooth tests and increases with the central value while decreasing with each neighbor. The sampled upper and lower barriers remain discrete super- and subsolutions, including the constant lower value because the stencil then gives \(|B_j|\). The coordinate scalar-root iteration from the upper barrier is monotone decreasing to a unique finite grid solution. Each component bound \(|a_j|\le 6\sqrt{R^{-1}(D-\min V)}\) controls both signed nearest-neighbor differences after adding \(\|B\|_\infty\). Piecewise multilinear interpolation gives uniformly Lipschitz profiles. Monotonicity and consistency at discrete test-function maxima and minima identify each uniform mesh limit as the unique viscosity solution. This proves convergence of the whole mesh sequence in the isotropic replay setting.

## Replay

    python3 -B ch39-radiation-three-dimensional-viscosity.py

The NumPy script uses \((\alpha,\beta,\gamma_0)=(0.12,0.09,0.07)\) and resolves every node via scalar bisection of the exact constitutive law. On the \(64^3\) periodic mesh the mean of \(-t\) is approximately \(3.030659752\), the maximum normalized square momentum is \(0.007009386\), and the computed discrete residual is \(1.15\times10^{-12}\). The maximum change at shared grid points between the last two meshes is \(6.68\times10^{-5}\). The analytic existence and data-stability theorem permits general positive definite constant-volume spatial metrics. Full weak Einstein-matter evolution, preservation of the material gauge in time, and quantization remain open.
