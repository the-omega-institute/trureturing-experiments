# A degenerate acceleration coupling evades a kinetic sign test and fails metric locality

A rod-time coupling to æther acceleration can saturate the scalar lapse-gradient term and the transverse æther kinetic term. At an exact flat fixture with positive homogeneous expansion coefficient, the scalar kinetic form becomes positive if the clock spatial-gradient coefficient vanishes. The scalar Hamiltonian then has a spatially flat direction. Moreover the local æther vorticity has a nonzero spacelike Peierls pairing, although the transverse mode has a subluminal dispersion. [Expansion-only obstruction](https://github.com/the-omega-institute/trureturing-experiments/pull/1618) · [Research issue #1619](https://github.com/the-omega-institute/trureturing-experiments/issues/1619)

## Saturated scalar constraint

Start with the stress-free clock-and-rod action and add $\gamma Z_I a^\mu\partial_\mu X^I$ summed over the three rods, with $a^\mu=w^\nu\nabla_\nu w^\mu$ and $Z_I=w^\mu\partial_\mu X^I$. This term and its first variation vanish at the flat reference vacuum. Use $M_P^2=\eta=c_{14}=\gamma=1$, $c_{13}=0$, $c_1=3/5$ and rod stiffness $a=1/2$. The saturation $\gamma^2=\eta M_P^2c_{14}$ permits completion of the rod square. On the homogeneous aligned ansatz the acceleration vanishes, so the homogeneous coefficient is $D=1+3c_2/2$.

In the scalar gauge of the first-gradient calculation the acceleration amplitude is $-kn$. The original rod residual and lapse-gradient square combine with the new coupling to give $\tfrac12(\dot\chi-S-kn)^2$. Set $\xi=\chi-k\theta$ and $n'=n-\dot\theta$, where $\theta$ is the clock displacement. The two time residuals then give $n'^2/2+(\dot\xi-S-kn')^2/2$. Put $x=k^2$, $v=\dot\zeta$ and $Y=k\xi-\zeta$, where $\zeta$ is the scalar metric variable. The part of the spatial curvature term involving $\dot\theta$ is $2x\zeta\dot\theta$, which integrates to $-2x\theta v$. Thus the remaining terms involving the clock coordinate are
$$
 -\frac{a}{2}(Y+x\theta)^2-\frac{s^2x}{2}\theta^2-2x\theta v .
$$
For $k>0$ and $s^2\ge0$, the coefficient $s^2x+ax^2$ of the clock equation is positive. The clock equation is auxiliary after the redefinition. Its exact elimination adds $2x^2v^2/(s^2x+ax^2)$ to the kinetic part. The other changes are to the terms linear in velocities and the potential.

Take $c_2=-1/2$, so $D=1/4>0$. If $s^2>0$, the induced metric kinetic term tends to zero as $k\to0$. In the independent components $(v,S)$ the determinant of the augmented gravity block after this elimination is $x[-1+2x/(s^2+ax)]$, negative for sufficiently small $x>0$. The remaining lapse and rod-residual squares are positive, and the lapse–shift auxiliary block is positive. Hence the two physical scalar velocities have one negative kinetic direction in a small nonzero band. The replay tests $s^2=1/8$ and $k=1/16$.

## Vanishing clock gradient

At $s^2=0$ the exact clock equation gives
$$
 \theta=-Y/x-2v/(ax).
$$
Substitution removes the entire longitudinal rod stiffness and leaves the terms $2v^2/a+2Yv$. The resulting gravity block in $(v,S)$ has diagonal entries $13/2$ and $x/2$ and off-diagonal entry $k/2$. Its determinant is $3x>0$. Together with the positive lapse and rod-residual squares, this makes the full augmented kinetic form positive at every $k>0$. The lapse and shift Schur complement is positive there. By comparison, setting $c_2=0$ makes the rod kinetic diagonal vanish after eliminating lapse and shift, leaving a negative determinant $-4x$.

For $c_2=-1/2$ the lapse stiffness after solving the shift at zero velocity is $J=1+x^2/(x+2)$. The potential coefficient of $\zeta^2$ in the Hamiltonian is
$$
 a-x+2x^2/J=\frac{x^3+(7/2)x^2-(3/2)x+1}{x^2+x+2}>0 .
$$
The quadratic part of the numerator is strictly positive by its discriminant. The potential is independent of $\xi$. The remaining antisymmetric velocity term can be written as a coefficient times $\xi\dot\zeta$ up to a total derivative. With positive kinetic form and only one potential direction, the reduced equations have a zero frequency. They admit solutions with $\xi$ linear in time and $\zeta$ constant, so the positive kinetic form does not give the strictly positive oscillator Hamiltonian needed for the earlier flat vacuum construction.

## Transverse response

The same saturation leaves one positive-energy transverse mode per polarization, with $\omega^2=(3k^2+1)/17$. The spacelike failure occurs in the curl of the local æther one-form. The spatial Fourier multiplier for the equal-time derivative of its causal pairing is $(25k^2+150)P_T/289$, where $P_T$ is the transverse projector. Its noncontact spatial kernel is
$$
 \frac{150}{289}\partial_i\partial_j\frac{1}{4\pi r}.
$$
The derivation includes the source-dependent instantaneous part of the auxiliary reconstruction. That part cancels in the causal difference. The displayed tail remains and produces a nonzero pairing for separated compact spacetime tests. [Transverse reduction and source calculation](transverse-vorticity.md)

The result concerns the flat quadratic theory and this particular saturated acceleration coupling. Other possible degenerate actions, and any full interacting causal theory, remain open.

~~~sh
python3 ch39-aether-acceleration-scalar.py
python3 transverse-vorticity.py
~~~
