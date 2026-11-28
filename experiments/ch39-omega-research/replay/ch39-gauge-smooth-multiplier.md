# Reading the center-even mass multiplier at finite momentum

Fix one of the fourteen cut-9 spectra, $\kappa=\bar M_P/724^2$, and the same low-energy inputs. Use the one-loop finite-momentum subtraction at $M_Z$ with sixteen heavy scalars, conjugate-paired heavy fermions and the neutral vector spectrum. At any specified external scale $Q>M_Z$, the gap $D(M)=A_1(Q)-A_2(Q)$ is strictly increasing in the common center-even multiplier $M>0$. Across $28.940\le\log(Q/M_Z)\le29.140$ on all fourteen spectra,
$$
  0.07211<D(32)-D(23)<0.10281.
$$
The comparison uses the same $Q$ for the two multipliers. Both multipliers give identical sharp-threshold flow to the previously [calibrated three-way crossing](ch39-gauge-even-multiplier.md). The result here measures the response of a one-loop subtracted coupling.

The center-even Dirac levels at $q=2,4,6$ are weak singlets with positive hypercharge weight. They have $w=b_1-b_2=2b_1^{\mathrm{Weyl}}>0$. Neutral vectors give $w=0-(-7)=7$. The odd levels and heavy scalars cancel from the difference between multipliers. For each retained even level $h$ define $z_P=P^2(1-u^2)/(4\kappa^2h^2)$. Up to an $M$-independent term, the gap is
$$
 D(M)=-\frac1{2\pi}\sum_h w_h\int_0^1 K_h(u)
             \log\frac{M^2+z_Q}{M^2+z_{M_Z}}\,du .
$$
The angular weight is $K_F=3(1-u^2)/4$ for a Dirac level and $K_V=(8-3u^2)/14$ for a vector. Integrating the two angular moments of $1,u^2$ gives the [closed shell kernels](ch39-smooth-two-stiffness-crossing.py). All weights are positive in the interior. Since $z_Q>z_{M_Z}$ there, increasing $M$ decreases the logarithm strictly. The difference $D(32)-D(23)$ also increases strictly with $Q$, because the derivative of $\log[(23^2+z)/(32^2+z)]$ with respect to $z=z_Q$ is positive. Evaluating the two endpoint scales therefore bounds the entire scale interval. [Interval evaluation on all fourteen spectra](ch39-gauge-smooth-multiplier.py)

For large $M$, expansion of the finite sum on the compact angular interval gives
$$
 D(\infty)-D(M)= C(Q)M^{-2}+O(M^{-4}),\qquad
 C(Q)=\frac{Q^2-M_Z^2}{8\pi\kappa^2}\sum_h\frac{w_h}{h^2}
                                      \int_0^1 K_h(u)(1-u^2)\,du>0 .
$$
Consequently one exact gap at known $Q$ and fixed spectrum identifies at most one finite $M$. The inverse sensitivity grows as $M^3/(2C(Q))$ at large $M$. Fitting the external scale as an additional unknown would require a further observable.
