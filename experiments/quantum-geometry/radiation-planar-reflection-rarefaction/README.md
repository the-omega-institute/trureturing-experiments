# Separating Eulerian velocities at the planar radiation reflection corner

The exact downward reflection corner of the marked planar radiation slice gives separating Eulerian velocities. In the local Minkowski comparison, these states generate two rarefaction fans and a positive central radiation density. The flat solution conserves the marked material current with the same rest coefficient \(C_{\rm mat}\) throughout.

## Signed fluid recovery

Let \(N\) be the future unit normal and \(E\) the unit longitudinal vector in the increasing spatial direction. Let \(v\) be the fluid velocity defined by \(U=\gamma(N+vE)\). For the longitudinal material label \(Z\), the identity \(U(Z)=0\) gives \(N(Z)=-v E(Z)\). Thus the signed normalized normal label derivative is \(-v\). The positive Legendre derivative in the label velocity gives the sign of the canonical label momentum, and the gravitational momentum constraint gives \(C_x^{\rm grav}=-(2/3)\Pi_* k_0 w'\) when \(\theta=k_0 x\). The compensating label momentum has the opposite sign of \(C_x^{\rm grav}\). [Material velocity and canonical momentum](https://github.com/the-omega-institute/trureturing-experiments/pull/1844) · [Exact planar momentum row](https://github.com/the-omega-institute/trureturing-experiments/pull/2407)

Equivalently, in the convention \(K=\frac12\mathcal L_N\gamma\), the Codazzi equation gives
\[
 C_i^{\rm grav}=-M^2 V G(N,\partial_i)
              =-V T(N,\partial_i)
              =V\|\partial_i\|(\rho+p_{\rm fluid})\gamma^2 v
\]
for the increasing longitudinal coordinate. Put \(S=\sqrt X e^{-u}\), where \(\sqrt X=k_0/(aH)\), and let \(\ell\ge1\) satisfy \(\ell^2-\ell^{-1}=S^2(w')^2/36\). The rest energy and Lorentz factor are
\(\rho=3M^2H^2\ell^{-2}\) and \(\gamma^2=\ell^3\). The unique signed velocity compatible with the momentum constraint is therefore
\[
                           v=-\frac{S w'}{6\ell}.
\]
The conformal momentum constraint gives the same sign. The adjoint lapse drift uses the label sign and is proportional to \(w'\). At the corner \(w'(0-)>0>w'(0+)\), hence \(v(0-)=-v_0\) and \(v(0+)=+v_0\) for some \(0<v_0<1\). The single-interface stress flux obstruction uses only that the limiting speeds are opposite and nonzero. [Local reflection traces](../radiation-four-standing-weak-reflection/README.md) · [Conformal momentum constraint, Eq. (3.10)](https://pure.mpg.de/rest/items/item_151283_1/component/file_151282/content) · [Single-interface obstruction](https://github.com/the-omega-institute/trureturing-experiments/pull/2737)

## The frozen-metric fan

Use Minkowski coordinates with the initial rest-frame pair \(N,E\) as coordinate directions. The initial states have density \(\rho_1>0\) on both sides and velocities \((-v_0,+v_0)\). Put \(c_s=1/\sqrt3\), \(k=c_s/(1+c_s^2)=\sqrt3/4\), and \(\mu=\operatorname{arctanh}v_0\). For \(p_{\rm fluid}=\rho/3\), the characteristic speeds and Riemann invariants are
\[
 \lambda_\pm(v)=\frac{v\pm c_s}{1\pm c_s v},\qquad
 I_\pm(v,\rho)=\operatorname{arctanh}v\pm k\log\rho .
\]
The left wave keeps \(I_+\) constant and the right wave keeps \(I_-\) constant. Both are rarefactions because the corresponding characteristic speed increases across each wave. By reflection the common intermediate state is at rest. Equality of \(I_+\) between the left and central states gives
\[
      \rho_{\rm center}=\rho_1 e^{-\mu/k}
               =\rho_1\left(\frac{1-v_0}{1+v_0}\right)^{2/\sqrt3} .
\]
This density is positive at each finite amplitude. The intermediate constant interval in the similarity variable \(\zeta=x/t\) is \([-c_s,c_s]\). The left fan occupies \(\lambda_-(-v_0)\le\zeta\le-c_s\) and has
\[
             v(\zeta)=\frac{\zeta+c_s}{1+c_s\zeta},\qquad
             \rho(\zeta)=\rho_1
                      \exp\!\left(\frac{-\mu-\operatorname{arctanh}v(\zeta)}{k}\right).
\]
The right fan is its reflection, with \(v\) odd and \(\rho\) even. The invariants give the smooth conservation laws within each fan, and the matching states are continuous at the four fan edges. Integration by parts therefore gives a weak stress solution with the given Riemann initial trace. These are the two centered waves of the radiation Riemann solver. [Smoller–Temple characteristic fields and rarefaction curves](https://www.math.ucdavis.edu/~temple/!!!PubsForWeb/cv33.pdf)

In each smooth state define \(n=(\rho/C_{\rm mat})^{3/4}\). The energy equation contracted with \(U\) is \(U(\rho)+(\rho+p_{\rm fluid})\nabla\cdot U=0\), so \(U(n)+n\nabla\cdot U=0\). The current \(nU\) is continuous across the fan edges and therefore is conserved distributionally in this comparison, with \(C_{\rm mat}\) fixed and \(n_{\rm center}/n_1=(\rho_{\rm center}/\rho_1)^{3/4}\). The planar reflection corner has no continuing single discontinuity in this solution. The conclusion is local to the flat Riemann problem at one corner. Coupling the fan to evolving curvature and the material gauge requires the spacetime equations. [Converging-velocity shock comparison](../radiation-planar-entropy-release/README.md)

## Replay

The script checks the signed constraint, characteristic speeds, exact matching and current identity. It also evaluates representative central densities and fan profiles.

~~~sh
python ch39-radiation-planar-reflection-rarefaction.py
~~~
