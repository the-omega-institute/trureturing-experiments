# A stress-free reference chart for relational matter readouts

Four dynamical reference fields can supply a full-rank clock and spatial chart on the flat vacuum of the directly coupled model. Their action vanishes to first order on the reference background. Their principal speeds are positive and remain inside the metric cone. Their spatial strain changes the tensor pole by a mass, which can be included in the direct emission kinematics. [Direct emission without the reference sector](../aether-direct-emission/README.md) · [Research issue #1574](https://github.com/the-omega-institute/trureturing-experiments/issues/1574)

## Reference action and characteristics

Let \(w=u/\sqrt{-u^\mu u_\mu}\) be the normalized timelike direction in the open region around the unit æther sector, and set \(P^{\mu\nu}=g^{\mu\nu}+w^\mu w^\nu\). Add a scalar \(T\) and three scalars \(X^I\), with a Euclidean species metric for the three rods. The reference Lagrangian density divided by \(\sqrt{-g}\) is
\[
 \begin{aligned}
 \mathcal L_{\rm ref}=\eta\Big[
 &\tfrac12(w^\mu\partial_\mu T-1)^2
 -\tfrac{s^2}{2} P^{\mu\nu}\partial_\mu T\,\partial_\nu T\\
 &+\tfrac12\sum_I(w^\mu\partial_\mu X^I)^2
 -\tfrac{a}{8}\sum_{I,J}(B^{IJ}-\delta^{IJ})^2\Big],
 \qquad
 B^{IJ}=P^{\mu\nu}\partial_\mu X^I\partial_\nu X^J .
 \end{aligned}
\]
Use \(\eta>0\), \(0<s^2\le 1\), and \(0<a\le 1\). On \(g=\eta_{\rm flat},w=\partial_t,T=t,X^I=x^I\), each displayed square is zero. The projected clock term is the squared norm of the spatial projection of \(dT\), whose projection is zero there. Its first variation therefore vanishes, including variations of \(g,u\) off the unit constraint. As a result the reference Euler derivatives, metric stress and æther current all vanish exactly on that background. The original solution with the matter doublet zero remains a solution. This is a derivative-only reference sector with independent time kinetics and spatial strain. [Brown and Kuchař, material reference coordinates](https://arxiv.org/abs/gr-qc/9409001) · [Endlich, Nicolis and Wang, scalar description of a solid](https://arxiv.org/abs/1210.0569)

Write \(T=t+\theta\) and \(X^I=x^I+\pi^I\). At the principal level on the flat solution the test covectors enter the reference quadratic form as
\[
 \frac{\mathcal L_{\rm ref}^{(2)}}{\eta}
 =\tfrac12\dot\theta^2-\tfrac{s^2}{2}|\nabla\theta|^2
    +\tfrac12|\dot\pi|^2-\tfrac{a}{8}
                  \sum_{i,j}(\partial_i\pi_j+\partial_j\pi_i)^2
       +\text{terms involving metric or æther perturbations}.
\]
Metric and æther variations enter the reference equations with at most one derivative on either metric or æther perturbation. The reference source has at most one derivative of the reference perturbations in the gravity equations. Thus the physical second-order principal blocks decouple at this background. In direction \(n\), the rod squared-speed matrix is \(\frac a2(I+nn^\mathsf T)\), so the transverse and longitudinal values are \(a/2\) and \(a\). The clock squared speed is \(s^2\). The positive time kinetic coefficient of each reference is \(\eta\). These are principal statements. The coupled scalar spectrum at finite wave number remains open.

## The finite-wave-number vector test

For a transverse polarization at \(k\ne0\), use the spatial vector gauge \(h_{xz}=0\) with the wave vector along \(z\). Let \(S=h_{0x}\), \(W=v_x+S\), and \(\chi=\pi^x\). Write \(M_P^2=1/(8\pi G)\). Since \(c_{13}=0\), the Einstein shift term is \(M_P^2 k^2 S^2/4\), and the æther term is \(M_P^2(c_{14}\dot W^2-c_1 k^2 W^2)/2\). The reference sector contributes
\[
 \tfrac{\eta}{2}(\dot\chi+W-S)^2-\tfrac{\eta s^2}{2}W^2
       -\tfrac{\eta a k^2}{4}\chi^2 .
\]
Eliminating the shift replaces its Einstein term and the rod time term by \(r_k(\dot\chi+W)^2/2\), with \(x=M_P^2 k^2/(2\eta)\) and \(r_k=\eta x/(1+x)\). The reduced kinetic coefficients are positive. In addition to the positive rod strain, the static stiffness in \(W\) is
\[
 U_k=\eta\bigl(s^2+2c_1 x-x/(1+x)\bigr).
\]
The mixed velocity term \(r_k W\dot\chi\) cancels in the energy. If \(U_k>0\), the transverse energy is positive. If \(U_k<0\), the polynomial for squared frequency is
\[
 (U_k-M_P^2c_{14}\omega^2)(\eta a k^2/2-r_k\omega^2)-r_k^2\omega^2=0 ,
\]
with a positive quadratic coefficient and negative constant term. It has a negative root.

For the fixed \(c_1=1/4\), nonnegative stiffness at every finite nonzero wave number is equivalent to \(s^2\ge(1-1/\sqrt2)^2\). Thus the chosen \(s^2=1/8\) gives strictly positive transverse energy. The alternative \(s^2=1/16,\ x=2/5\) gives \(U_k/\eta=-13/560\) while retaining positive principal characteristic speeds. This is an exact finite-wave-number test of the constraints and tilt mixing.

## Relational observable

Let \(Y=(T,X^1,X^2,X^3)\). In a patch on which \(Y\) is an orientation-preserving diffeomorphism, choose a smooth compact test function \(f\) in its target and require the support preimage to stay in the patch. For a matter component \(\Phi\), the integral
\[
 {\cal O}_f=\int \Phi\ f(Y)\,dT\wedge dX^1\wedge dX^2\wedge dX^3
\]
equals the target-space smear of \(\Phi\circ Y^{-1}\). As an integral of a four-form it is invariant under simultaneous orientation-preserving diffeomorphisms of the fields and the integration patch. It is also invariant under compactly supported gauge deformations of the fields within that patch. For \(Y=x+\epsilon \zeta\), \(\Phi=\epsilon\varphi\), its expansion is
\[
 {\cal O}_f=\epsilon\int f\varphi\,d^4x
             -\epsilon^2\int f\,\zeta^\mu\partial_\mu\varphi\,d^4x
             +O(\epsilon^3).
\]
The second term follows by expanding the test function and Jacobian and integrating their sum by parts. The background reference gradient supplies the undifferentiated gauge parameter in \(\delta\zeta^\mu\). At quadratic order the variation of this term cancels the Lie-derivative variation of the first smear. [Khavkine, generalized local observables](https://arxiv.org/abs/1503.03754)

## Tensor pole and emission

In the flat spin-two sector the reference perturbations and æther perturbation vanish in the pure TT external mode. At the linear level the symmetric-gradient cross term with a rod has zero contraction with a transverse polarization. The trace and time-gradient terms also give zero in that sector. Write \(g_{ij}=\delta_{ij}+\kappa h_{ij}\) in the canonical TT normalization. The strain term contributes \(-\eta a\kappa^2\|h\|^2/8\), so the TT frequency obeys
\[
 \omega_T^2=k^2+\mu_T^2,\qquad \mu_T^2=\eta a\kappa^2/4 .
\]
The front speed remains one. The spectator matter doublet has zero background, so its flat free modes and direct TT vertex are unchanged. At a common matter radius with gap \(\Delta E=E_H-E_L>\mu_T\), use \(k^2=(\Delta E)^2-\mu_T^2\) for the emitted momentum and keep the two matter longitudinal components at \(\pm k/2\). The condition \(k<2r\) leaves a transverse component and the mixed vertex is nonzero whenever the spatial gradient matrix fails to commute with the mass-squared matrix.

The exact replay uses \(s^2=1/8,\ a=1/2,\ \eta\kappa^2=72/25\) and the same two matter energies \(2,1\) at \(r^2=13/16\). It gives \(\mu_T^2=9/25,\ k=4/5,\ p_\perp^2=261/400\). The normalized plus coefficient is \(-261\kappa/(1600\sqrt2)\), up to the external phase convention. The radial energy residual at fixed incoming momentum has derivative \(-1\), so the shell persists for an open set of directions.

The fixture supplies compatible reference data and a covariant relational integrand. Its coupled scalar stability and interacting relational commutators remain open.

~~~sh
python3 ch39-aether-reference.py
~~~
