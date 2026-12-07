# Metric-cone support for flat constrained evolution

The same first-order tetrad reduction has a superluminal constraint-violating branch. On the Minkowski vacuum, its constrained linearized solutions enjoy metric-cone support for the local connection, frame, æther and matter variables in the fixed gauges. The argument uses the linear constraint kernel and local differential operators. [Nonlinear reduction and its larger cone](README.md) · [Research issue #1566](https://github.com/the-omega-institute/trureturing-experiments/issues/1566)

## Linear constraint kernel

Linearize at the Minkowski solution in the constant adapted frame with the coordinate and angular gauges fixed. The connection variables \(V=(K,N,a)\) obey
\[
 \partial_t V=\sum_j P_j \partial_j V .
\]
At this vacuum the matter sources are quadratic in their perturbations, and the remaining geometric terms are quadratic in the connection or vanish with the fixed inertial gauge terms. The linear curvature constraints are the first-order operators \(L(\partial_x)V=0\) from the sourced reduction. For each unit \(n\), \(P(n)=\sum_j n_j P_j\) preserves \(\ker L(n)\) by the subsidiary equations.

The exact replay in the third direction produces 13 independent rational vectors spanning that kernel. With \(P=P_3\) its matrix identity is
\[
 P(P^2-I)(P^2-I/2)(P^2-3I/11)\big|_{\ker L(e_3)}=0.
\]
Spatial rotation preserves the connection equations, their constraints and their symmetrizer. Consequently the identity holds along every spatial unit covector after replacing \(P_3\) and \(L(e_3)\) by the directional symbols. The transverse trace-free datum \(K=\operatorname{diag}(1,-1,0),\ N=a=0\) lies in the constraint kernel in the third direction and obeys \(P_3^2V=V\). The largest remaining characteristic speed in the constrained kernel is exactly one.

## From the symbol to support of local fields

For smooth compactly supported initial data satisfying all linearized constraints, the symmetric-hyperbolic reduction first gives a solution with bounded support on each finite time interval. Spatial Fourier transformation is therefore legitimate. Applying the annihilator to \(\partial_t\widehat V=i|\xi|P(\xi/|\xi|)\widehat V\) on the constraint kernel gives the local differential equation
\[
 \partial_t(\partial_t^2-\Delta)
       (\partial_t^2-\tfrac12\Delta)
       (\partial_t^2-\tfrac3{11}\Delta)V=0 .
\]
The zero spatial frequency satisfies the same equation directly.

To obtain the sharper support, put \(W=(\partial_t^2-\Delta)(\partial_t^2-\Delta/2)(\partial_t^2-3\Delta/11)V\). Then \(W\) is constant in time. Its initial value, together with the initial values and time derivatives of the other nested wave fields, is obtained from \(V(0)\) by local spatial differentiation using the first-order evolution equation. Thus every one of these initial data vanishes wherever the original connection data vanish. Solving the nested scalar wave equations inward, the wave speed of each factor is at most one. The retarded support of each factor remains in the metric expansion of the original support. The same argument applied to the difference of two solutions gives the regional domain of dependence for smooth finite-energy data.

The linear frame coefficients obey the transport equations in the inertial gauge with a local algebraic connection source. Time integration preserves the same bound for their perturbations and hence for the metric and æther. The linear matter equation is \(\partial_t^2\Phi-C\Delta\Phi+M^2\Phi=0\). Its local energy density is the sum of the positive time, gradient and mass forms, with factor \(1/2\). The flux is \(-(\partial_t\Phi)^\mathsf{T}C\nabla\Phi\); the bound \(0<C\preceq I\) makes the magnitude of its flux through a unit normal at most the energy density. This proves the metric-cone energy estimate for the doublet even when \(M^2\) and \(C\) fail to commute.

The proof covers the constant-coefficient constrained linearization. A local differential identity extends the domain-of-dependence bound to pairs of smooth constrained solutions on varying backgrounds. [Smooth nonlinear domain of dependence](curved-domain.md)

~~~sh
python3 ch39-aether-flat-domain.py
~~~
