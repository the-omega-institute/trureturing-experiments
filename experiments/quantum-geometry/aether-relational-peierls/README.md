# Classical Peierls support for a nonlinear relational matter smear

On the retuned Einstein–æther reference branch, the nonlinear matter smear in material coordinates has a compact, gauge-compatible first variation. On a supplied smooth constrained solution near the reference state, its classical Peierls bracket with another such smear vanishes if their material support preimages are spacelike separated. The result is local to a common causal slab containing the relevant source supports and compact advanced–retarded intersections. [Reference action and material coordinates](https://github.com/the-omega-institute/trureturing-experiments/pull/1575) · [Retuned local evolution](https://github.com/the-omega-institute/trureturing-experiments/pull/1583) · [Research issue #1584](https://github.com/the-omega-institute/trureturing-experiments/issues/1584)

## Exact material source

Let \(Y=(T,X^1,X^2,X^3)\) be an oriented coordinate map on the patch. Put \(J_Y=\det(\partial_\mu Y^A)>0\) and \(E_A^\mu\partial_\mu Y^B=\delta_A^B\). For a compact target-space test \(f\), assume \(K_f=Y^{-1}(\operatorname{supp} f)\) is compact in the patch. Use \(O_f=\int f(Y)\Phi J_Y\,d^4x\) for one real matter component. In reference coordinates \(y=Y(x)\), its integrand is \(f(y)\Phi(Y^{-1}(y))\). Vary the inverse map at fixed \(y\) to get
\[
 \delta O_f=\int f(Y)J_Y
       \bigl(\delta\Phi-\delta Y^A E_A^\mu\partial_\mu\Phi\bigr)\,d^4x .
\]
The functional derivative pairs with the invariant volume \(d{\rm vol}_g\). Its nonzero entries are
\[
 s_\Phi=f(Y)J_Y/\sqrt{-g},\qquad
 s_A=-s_\Phi E_A^\mu\partial_\mu\Phi .
\]
The action of the variation on \(g,u\) is zero because the integrand was defined using the pullback volume form. These covectors have support in \(K_f\) and satisfy the exact source identity
\[
   s_\Phi\partial_\nu\Phi+s_A\partial_\nu Y^A=0.
\]
The identity fails in general if the reference source \(s_A\) is erased. The exact replay uses a tilted rational material chart and a nonzero matter gradient.

## Linearized retarded and advanced evolutions on a nonlinear background

Work on a smooth solution of all field equations with frame and gradient states in the hyperbolic neighborhood. Choose the same local coordinate and triad gauges for both evolutions. Take a causally well-posed local slab with a common spacelike chart and end slices before and after the compact source supports. Restrict the comparison to regions where the requisite backward and forward causal sets fit inside the slab and intersections of advanced and retarded supports are compact in its interior.

A perturbing functional contributes its first variation to the linearized Euler equations, with the overall sign fixed by differentiating the stationary equations for \(I+\epsilon O_f\). At a solution the linearized Noether identity for this source reads
\[
 \nabla_\mu(2J^\mu{}_\nu-u^\mu b_\nu)
       =b_\mu\nabla_\nu u^\mu
          +s_\Phi\partial_\nu\Phi+s_A\partial_\nu Y^A ,
\]
where \(J,b\) are the metric and æther covectors. For this functional \(J=b=0\), and the right-hand side cancels pointwise. The lapse, shift and first-order scalar-gradient constraints are therefore compatible with the forcing. In the unmodified tetrad evolution the subsidiary equations for the *sourced residuals* are homogeneous under the same Ward identity. The extra spatial covariant curl used in the material reduction contributes only a term proportional to torsion when \(Z=dY,d\Phi\). Consequently zero constraint data on the initial or final end slice give a solution of the full sourced Hessian equation. [Forced flat covariance check](../aether-peierls/README.md) · [Constraint propagation for the retuned evolution](https://github.com/the-omega-institute/trureturing-experiments/pull/1583)

The response equations are linear with smooth coefficients given by the background and the same coupled principal symbol as the local evolution. Their zero end-slice solutions are supported in the metric future or past of \(K_f\) in the chosen causal region. One can see the support bound locally from the first-order domain-of-dependence theorem with smooth microlocal gravity symmetrizer and a material cone inside the metric cone. The field and multiplier reconstruction from the first-order variables is local and preserves the bound. A change to the fixed flow coordinates is the linear gauge equation \([u,\xi]=\delta u\) with zero \(\xi\) on the appropriate end slice. This is a transport equation along \(u\). The triad rotation uses a corresponding time transport. Both preserve the end condition. Differences of admissible response gauges pair to zero against compact sources by the covector Ward identity.

## Classical Peierls bracket

The formal Hessian of the action is symmetric on the background solution. Its Green identity applied to the advanced response of one source and retarded response of the other gives reciprocity, since their interaction region is compact. The Peierls pairing of \(O_f,O_g\) uses the difference of retarded and advanced responses. If \(K_f\) and \(K_g\) are metric-spacelike separated, the two response pairings both vanish on their support. The result concerns classical nonlinear functionals evaluated on supplied solutions within the local branch. Quantized material reference fluctuations and the interacting operator algebra remain open. [Peierls bracket for constrained gauge theories](https://arxiv.org/abs/1402.1282)

~~~sh
python3 ch39-aether-relational-peierls.py
~~~
