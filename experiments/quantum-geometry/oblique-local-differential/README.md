# Spatial differential transport of the odd oblique material readings

On the aligned marked LRS solution, the odd tensor produces a metric wave in the material strain. For \(k=(k_x,0,k_z)\) with \(k_xk_z\ne0\), an exact spatial differential equation for the strain and vorticity closes the tensor–material evolution on intervals with unequal horizontal and vertical expansion rates. Two independent tensor data enter the strain's first and second proper-time derivatives. The propagating characteristic is the background metric cone in the \(x,z\) plane. [Research issue #1936](https://github.com/the-omega-institute/trureturing-experiments/issues/1936) · [Four material readings](https://github.com/the-omega-institute/trureturing-experiments/pull/1935)

## The reduced metric and material action

The marked model has \(c_{13}=0\) and zero background mediator. Write \(Y=\gamma_{yy}=\gamma_{xx}\), \(I_j=\gamma^{jj}\), \(v=\sqrt{\det\gamma}\), \(m=M_P^2\), and
\[
 \kappa=mvY/2,\qquad M=\kappa I_x I_z,\qquad
 H_j=\tfrac12\partial_t\log\gamma_{jj},\qquad
 \sigma=H_x-H_z,\qquad \Lambda=\dot M/M=2H_x-H_z.
\]
Along \(y\)-independent perturbations use the circle form \(ds^2=g_{ab}dx^adx^b+Y(dy+a_a dx^a)^2\) with \(a,b=t,x,z\). At first order \(a_t=B^y\) and \(a_j=h_{jy}/Y\). Relative to a linear ADM perturbation this parametrization adds even terms at second order. The Hessians agree because their difference is the first variation on the background solution. Set
\[
 E_j=\dot a_j-\partial_j a_t,\qquad F=\partial_z a_x-\partial_x a_z,\qquad D_j=\kappa I_j E_j.
\]
The Einstein circle reduction gives the quadratic density \((\kappa I_x E_x^2+\kappa I_z E_z^2-M F^2)/2\). Its normalization follows from the \(-Y F_{ab}F^{ab}/4\) term in the unreweighted scalar curvature. With covariant æther tilt fixed to zero the unit æther is the normal to \(t=\mathrm{constant}\). The shift is \(y\)-directed and all fields are \(y\)-independent, so its divergence in the expansion vanishes. Acceleration and vorticity of this normal vanish, and the æther–mediator block separates at quadratic order. [Circle reduction, Appendix A](https://arxiv.org/abs/1201.2417) · [Odd action split](https://github.com/the-omega-institute/trureturing-experiments/pull/1935)

For the displaced label \(Z^y=y+q(t,x,z)\) with \(Z^x=x\) and \(Z^z=z\), the spatial material Jacobian is one. The squared relative velocity uses \(Y(\dot q-a_t)^2\) and is independent of \(a_x,a_z\). The quadratic material density is \(D_0\mathfrak hY(\dot q-a_t)^2/2\), where \(D_0=v\bar n\) is the conserved coordinate particle density. At fixed conjugate momentum \(p\) its partial Legendre transform \(L-p\dot q\) is \(-p a_t-p^2/(2D_0\mathfrak hY)\). Varying these densities gives
\[
 \partial_x D_x+\partial_z D_z=p,\qquad
 \dot D_x=M\partial_z F,\qquad \dot D_z=-M\partial_x F,\qquad
 \dot F=\partial_z\!\left(\frac{D_x}{\kappa I_x}\right)
        -\partial_x\!\left(\frac{D_z}{\kappa I_z}\right),\qquad \dot p=0 .
\]
The last curl equation is the field-strength identity. The gravitational curl orientation agrees with \(F=T/Y\) for the metric reading \(T=\partial_z h_{xy}-\partial_x h_{zy}\).

## A wave equation made from the material readings

Let \(P=-I_x\partial_x^2-I_z\partial_z^2\) with symbol \(r=I_xk_x^2+I_zk_z^2\). In the \(e^{ik\cdot x}\) convention, Gauss and the field-strength identity give
\[
 D_x=-\frac{i}{r}(I_xk_xp+Mk_z\dot F),\qquad
 D_z=-\frac{i}{r}(I_zk_zp-Mk_x\dot F).
\]
Use either nonzero wave component in the corresponding time equation to get
\[
 r\ddot F+(\Lambda r-\dot r)\dot F+r^2F
     =\frac{2\sigma}{\kappa} k_x k_z p .
\]
\(\partial_t(I_z/r)=2\sigma I_x I_z k_x^2/r^2\) with the opposite sign if the ratio differentiated is \(I_x/r\) and \(k_x\) is exchanged with \(k_z\). The Gauss and field-strength rows reconstruct \(D_x,D_z\) from \(F,\dot F,p\), and the two time equations follow from the curl equation and conservation of \(p\). On each nonzero mode, \(F\) fixes the remaining spatial metric position after fixing the odd spatial gauge. Gauss then solves for the shift.

In the marked gauge the material strain and vorticity are \(A=ik_xr q\), \(V=-ik_xp/D_0\). Their first derivative identity gives the spatial differential combination
\[
 C=\frac{P\dot A-\dot P A+
       \left(P^2/(\mathfrak h Y)+2D_0P/(mvY)\right)V}
        {2\sigma I_x I_z}
   =\partial_x^2\partial_z F .
\]
Apply \(\partial_x^2\partial_z\) to the differential version of the curl equation and use \(\partial_x p=-D_0 V\). The closed equations are
\[
 \dot V=0,\qquad
 \bigl(P\partial_t^2+(\Lambda P-\dot P)\partial_t+P^2\bigr)C
     =\frac{2\sigma D_0}{\kappa}\,\partial_x^2\partial_z^2 V .
\]
The second row is third order in the proper-time derivatives of \(A\). On oblique modes and an interval where \(\sigma\ne0\), \(C,\dot C,V,A\) are equivalent to \(F,\dot F,p,q\). Every solution of these material equations on those modes lifts to the original tensor–material equations. Reconstructing the data from the readings uses inverse spatial multipliers. In particular the PDE and modal equivalence are compatible with the obstruction to a differential projection based on a temporal history of only the original readings. [First derivative identity](https://github.com/the-omega-institute/trureturing-experiments/pull/1932) · [History projection obstruction](https://github.com/the-omega-institute/trureturing-experiments/pull/1930)

At a fixed anisotropic time, the order two multiplier \(P\) of \(\partial_t^2 C\) is minimal for a second-order row \(U\partial_t^2 C+S\partial_t C+LC=JV\) using finite-order spatial differential coefficients, with \(U\) nonzero on the oblique sector. Take \(C=V=0\) with arbitrary \(\partial_t C\) on each oblique mode. Pointwise in the spatial coefficients, the multipliers satisfy \(r(S-\Lambda U)=-U\dot r\). The two binary quadratics \(r,\dot r\) are coprime when \(\sigma\ne0\) since \(\dot r\) is nonzero on both complex null lines of \(r\) away from the origin. The equality on the oblique lattice is a polynomial identity, so \(r\) divides \(U\).

## A third-order law directly for the strain

After substituting the expression for \(C\), both copies of the elliptic symbol \(r\) cancel from the strain row, including its vorticity source. To see this write
\[
 \ell=(2\sigma I_x I_z)^{-1},\quad d=(\mathfrak hY)^{-1},\quad
 e=D_0/\kappa,\quad n=\ell(d r^2+e r),\quad
 b=(\ell d)' r+2\ell d\,r'+(\ell e)' .
\]
Here primes denote time derivatives with wave vector fixed. The quotient \(\nu=(\ell r')'/r\) is independent of the wave vector. In fact, with \(\mu=\ell'/\ell=-\sigma'/\sigma+2(H_x+H_z)\), the coefficients \(H_j'+(\mu-2H_j)H_j\) of \(I_j k_j^2\) agree for \(j=x,z\). Also \(e'+\Lambda e=-2(H_x+H_z)e\). For \(C=\ell(r A'-r' A)+nV\) the derivative of its first term is \(r(\ell A''+\ell'A'-\nu A)\), and \(n'=rb+\ell e r'\). Since \(V'=0\), the only rational remainder after dividing the \(C\) row by \(r^2\) is
\[
 \frac{-\ell e(r')^2+\ell(e'+\Lambda e)r r'-2\sigma e k_x^2 k_z^2}{r^2}
   =4\ell e H_x H_z.
\]
The remaining identity uses \(X=I_xk_x^2\), \(Z=I_zk_z^2\), \(r=X+Z\), \(r'=-2(H_xX+H_zZ)\), and
\((H_xX+H_zZ)(H_zX+H_xZ)=H_xH_zr^2+\sigma^2 XZ\).
The resulting differential strain row, in symbols, is
\[
 \ell A'''+(2\ell'+\Lambda\ell)A''
 +(\ell''+\Lambda\ell'-\nu+\ell r)A'
 -(\nu'+\Lambda\nu+\ell r')A
 +(b'+\Lambda b+n+e\nu+4\ell e H_xH_z)V=0 .
\]
To read it in space, replace \(r,r',r''\) by \(P,\dot P,\ddot P\). The leading homogeneous strain symbol is proportional to \(\omega(r-\omega^2)\). The vorticity equation is first order and has zero speed. The strain row has order three in time, which is minimal at fixed \(V\) on oblique modes because \(A,A',A''\) are freely prescribable there. This equation concerns evolution of the readings. Full Cauchy reconstruction still has the mode restrictions and inverse multipliers stated above.

## The metric characteristic and the zero-speed data

There is a local electric metric reading \(\Psi=-\partial_x\partial_z D_z\) with
\[
 \dot\Psi=MC,\qquad \ddot\Psi-\Lambda\dot\Psi+P\Psi
     =-D_0 I_z\partial_z^2 V.
\]
Indeed differentiating the \(D_z\) time row and substituting the field-strength identity and Gauss gives \(\ddot D_z-\Lambda\dot D_z+PD_z=-I_z\partial_zp\). The principal wave symbol is \(r-\omega^2\), the restricted background metric null cone. The two material data are the conserved \(p\) and the first-order displacement, giving two zero-speed branches. The system of material readings has the same propagating pair on oblique modes after the invertible spatial multiplier \(r\) in the \(C\) row is removed. The readout \(C\) can lose information on the excluded axes or when \(\sigma=0\). The directly measured electric variable uses the metric and shift. From the material readings alone the differential formula recovers \(P\Psi=-D_0 I_z\partial_z^2 V-M\dot C\), so recovering \(\Psi\) requires \(P^{-1}\).

## Replay

The standard-library script starts with Gauss-constrained electric data. It computes their evolution from the reduced field equations, checks the curl and material PDE symbols and the local electric wave equation, verifies the primitive row on each independent strain and vorticity jet, and tests the minimal multiplier's coprimality condition on exact rational coefficient jets.

~~~sh
python3 -B ch39-oblique-local-differential.py
~~~
