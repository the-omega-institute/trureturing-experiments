# Transverse modes of the saturated acceleration coupling

The saturated reference model has one positive-energy mode per transverse polarization at each \(k>0\), with \(\omega^2=(3k^2+1)/17\). The local æther vorticity has a nonzero spacelike causal pairing. These statements apply at \(c_{13}=0,\ c_1=3/5,\ c_{14}=1,\ a=1/2,\ s^2=0,\ M_P^2=\eta=\gamma=1\). The trace coupling \(c_2\) drops out of the transverse quadratic action, including for \(c_2=-1/2\). [Reference model](https://github.com/the-omega-institute/trureturing-experiments/pull/1575) · [Research issue #1619](https://github.com/the-omega-institute/trureturing-experiments/issues/1619)

## Auxiliary equations and energy

For a Fourier wave vector \(k\hat z\), choose a transverse polarization along \(x\) and fix the spatial shear \(h_{xz}=0\). Set \(x=k^2>0\) in the coefficients below, and write \(S=h_{0x}\), \(W=\delta w_x\) and \(\chi=\delta X^x\) for the shift, the covariant æther perturbation and the rod displacement. The linear rod-time residual is \(\dot\chi+W-S\) and the transverse acceleration is \(\dot W\). The coupling \(\gamma Z_I a^\mu\partial_\mu X^I\) contributes \(\dot W(\dot\chi+W-S)\). The original æther supplies \(\dot W^2/2\), so the saturation condition makes the three time terms the single square \((\dot Q+W-S)^2/2\) with \(Q=\chi+W\). The complete transverse quadratic Lagrangian per polarization is
\[
 L=\frac{xS^2}{4}+\frac{(\dot Q+W-S)^2}{2}
     -\frac{3x W^2}{10}-\frac{x(Q-W)^2}{8}.
\]

The shift equation gives \(S=2(\dot Q+W)/(x+2)\). Put \(r=x/(x+2)\), \(B=x/4\), and \(D=3x/5+B-r=x(17x+14)/(20(x+2))>0\). The Lagrangian after the shift equation is
\[
 L=\frac{r\dot Q^2}{2}-\frac{BQ^2}{2}+(r\dot Q+B Q)W-\frac{DW^2}{2}.
\]
Thus the remaining auxiliary equation is \(W=(r\dot Q+B Q)/D\). Substituting both auxiliaries gives the reconstruction
\[
 W=\frac{20\dot Q+5(x+2)Q}{17x+14},
 \qquad
 S=\frac{2(17\dot Q+5Q)}{17x+14}.
\]
The reduced mixed term \(rB Q\dot Q/D\) is a time derivative for each mode. The reduced kinetic and potential coefficients are
\[
 K_Q=r+\frac{r^2}{D}=\frac{17x}{17x+14},
 \qquad
 V_Q=B-\frac{B^2}{D}=\frac{x(3x+1)}{17x+14}.
\]
They are strictly positive for every \(x>0\), and the squared frequency is \(V_Q/K_Q=(3x+1)/17\). The squared characteristic speed of the reduced Klein–Gordon equation is \(3/17\).

## Local vorticity and the causal difference

Let \(jW\) be a source term after eliminating the shift. It changes the auxiliary solution to \(W=(r\dot Q+B Q+j)/D\). The effective source terms are \(j R Q+j^2/(2D)\), with
\[
 R=\alpha\partial_t+\beta,\qquad
 \alpha=\frac{20}{17x+14},\qquad
 \beta=\frac{5(x+2)}{17x+14}.
\]
Both responses contain the instantaneous term \(j/D\), so that term cancels upon subtracting advanced from retarded response. The remaining response difference uses \(R E_Q R^\ast\), where \(E_Q\) is the oscillator causal propagator. The two terms linear in \(\partial_t\) cancel because \(R^\ast=-\alpha\partial_t+\beta\), and \(\partial_t^2 E_Q=-\omega^2 E_Q\). In the convention \(\{Q,\dot Q\}=K_Q^{-1}\), its equal-time derivative gives
\[
 \{W,\dot W\}
 =\frac{\beta^2+\alpha^2\omega^2}{K_Q}=\frac{25+150/x}{289}
\]
per polarization. The same identity follows by evaluating the canonical bracket of \(W=\alpha\dot Q+\beta Q\) and \(\dot W=-\alpha\omega^2 Q+\beta\dot Q\).

In Cartesian spatial coordinates the local vorticity observable is \(B_i^{\rm vort}=\epsilon_{ijk}\partial_j\delta w_k\). Under a diffeomorphism of the flat background, \(\delta w_i\) changes by \(-\partial_i\xi^0\), whose curl vanishes. Scalar and tensor perturbations contribute zero to this curl. The two transverse polarizations give the multiplier of the equal-time bracket \(\{B_i^{\rm vort},\partial_t B_j^{\rm vort}\}\):
\[
 \frac{25|\mathbf k|^2+150}{289}
 \left(\delta_{ij}-\frac{k_i k_j}{|\mathbf k|^2}\right).
\]
For spatial separation \(r=|\mathbf x-\mathbf y|>0\) its noncontact kernel is
\[
 \frac{150}{289}\,\partial_i\partial_j\frac{1}{4\pi r}
 =\frac{150}{289}\frac{3\hat r_i\hat r_j-\delta_{ij}}{4\pi r^3}.
\]
For the first component and separated small spatial test supports aligned along that axis, the derivative is strictly positive for nonnegative tests. After spatial smearing the causal pairing is differentiable in time, because its oscillator kernel and time derivatives are polynomially bounded at high momentum and locally integrable at low momentum. It vanishes at equal time and has this nonzero first derivative. Small nonzero time separation and then smooth time smearing keep the supports spacelike and give a nonzero causal pairing of the local observables. The chosen \(k>0\) reduction determines the continuum spatial multiplier as a locally integrable function. The computation uses the flat linearized action in unbounded spatial volume.

~~~sh
python3 transverse-vorticity.py
~~~
