# The saturated acceleration family fails the transverse metric-locality test

Consider the scalar-reference action with a saturated coupling between the rod-time residual and æther acceleration. For the full transverse parameter family below, a regular positive-energy mode at every nonzero wave number entails a noncontact vorticity pairing. It occurs for vanishing and for positive clock spatial-gradient coefficients. [Saturated fixture](https://github.com/the-omega-institute/trureturing-experiments/pull/1620) · [Research issue #1621](https://github.com/the-omega-institute/trureturing-experiments/issues/1621)

## Exact transverse covariance

Use $m=M_P^2>0$, $\eta>0$, $a>0$, $s^2\ge0$, $\Delta=c_{14}>0$, and $c_{13}=0$. The coupling obeys $\gamma^2=\eta m\Delta$. Let $\beta=\gamma/\eta$, $x=k^2>0$, and work in spatial-vector gauge. The saturated rod-time square uses $Q=\chi+\beta W$, with $W$ the covariant transverse æther perturbation. After eliminating the shift put
$$
 B=\frac{\eta a x}{2},\quad C=m c_1x+\eta s^2,\quad
 r=\frac{\eta m x}{2\eta+m x},\quad
 T=C+\beta^2B,\quad D=T-r.
$$
The Lagrangian is $r\dot Q^2/2-BQ^2/2+(r\dot Q+\beta BQ)W-DW^2/2$. When the auxiliary equation is invertible, the remaining kinetic and potential coefficients are $K=rT/D$ and $V=B(C-r)/D$. Assume this reduction is regular with $K,V>0$ at each $k>0$.

An external source $jW$ gives the common instantaneous response $j/D$ in both the advanced and retarded maps. The difference of the maps acts with the reconstruction $(r\partial_t+\beta B)/D$ and its adjoint on the propagating oscillator. With $\omega^2=V/K$, the equal-time derivative of the causal pairing is
$$
 \{W,\dot W\}=\frac{\beta^2 B^2+r^2\omega^2}{D^2K}
              =\frac{B(\beta^2 B+r)}{r T^2}.
$$
The second identity follows from $\beta^2 B T+r(C-r)=(\beta^2 B+r)D$. Both transverse polarizations contribute to the local curl of the æther one-form. Its bracket multiplier is $f(x)P_T(\mathbf k)$, where $P_T=I-\mathbf{k}\mathbf{k}^{\mathsf T}/x$. Write $b=\eta a/2>0$, $d=m\Delta a/2>0$, $S=\eta s^2$, and $t=m c_1+d$. Then
$$
 f(x)=\frac{b\,x^2[d(2\eta+m x)+\eta m]}{\eta m(S+t x)^2}.
$$

## The noncontact part

If $s^2=0$, regularity requires $t\ne0$. Then $f(x)$ is affine with strictly positive constant term. Multiplication by $P_T$ makes that constant term nonsmooth as $\mathbf k\to0$. The linear term is a polynomial multiplier. The constant term gives the inverse-Laplacian Hessian contribution away from coincidence, for either sign of $t$ on a positive-energy branch.

If $s^2>0$, $T$ begins positive at small $x$. Since $K>0$ everywhere and the auxiliary coefficient stays invertible, $T$ cannot cross zero, so $t\ge0$. The conditions also give $D>0$ and $C>r$ for every $x>0$. The latter excludes $c_1<0$ by its large-$x$ limit, so $t\ge d>0$. The denominator in $f$ has a double root at $x=-S/t$. The $x^2$ factor is nonzero there. The remaining nonconstant affine factor can cancel at most one power of the root. Thus $f$ is a genuine rational function. In particular, on the line $\mathbf k=k\hat z$ the $xx$ component of $f P_T$ is $f(k^2)$, which cannot be a polynomial in $k$.

A spatial distribution supported only at coincidence has a polynomial Fourier transform. In either case the bracket multiplier therefore has a noncontact part. The vorticity is a local linear gauge-invariant observable because a scalar gradient shift of the æther one-form has zero curl. The transverse projection is an intermediate computation, and tensor and scalar perturbations do not contribute to that curl. Spatial smearing makes the time derivative of its causal pairing well defined, since the positive pole and its derivative multipliers have polynomial growth and integrable behavior near zero momentum. Choose separated spatial tests on which the displayed derivative is nonzero. Small time displacements and time smearing preserve spacelike separation and give a nonzero causal pairing.

The theorem here concerns the specified saturated derivative family with the same transverse reconstruction. Its failure of metric locality persists after the instantaneous response common to the two Green functions has been removed. A different degenerate action can have different local observables and constraints.

~~~sh
python3 ch39-aether-saturated-locality.py
~~~
