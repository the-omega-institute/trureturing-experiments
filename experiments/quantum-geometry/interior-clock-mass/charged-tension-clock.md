# Surface tension in a charged shell clock

A flat spherical interior can have the central clock lapse $k_0=17/28$ and strictly negative shell pressure throughout eight finite clock histories, provided the exterior Reissner–Nordström mass and charge may satisfy $|Q|>M$. The same exterior parameters, carrier mass and time-independent neutral scalar potential work in every branch of the example. These are classical spherical solutions with deliberately prepared initial material states. [Neutral scalar-shell construction](scalar-shell.md)

## Static threshold and the extremal boundary

Use geometrized units $G=c=1$ with the charge normalization $f(R)=1-2M/R+Q^2/R^2$. At a static radius let $k=\sqrt f\in(0,1)$ and $q=|Q|/R$. For a flat interior matched outward to infinity, the Israel conditions give
$$
4\pi R\sigma=1-k,\qquad 16\pi R k\,p=(1-k)^2-q^2,\qquad
M/R=(1-k^2+q^2)/2 .
$$
On the subextremal branch outside the outer horizon, $q<1-k$ and the pressure is positive. The extremal ordinary outer branch has $p=0$. Strict tension and the surface dominant energy condition $\sigma\ge|p|$ together require
$$
1-k<q\le\sqrt{(1-k)(1+3k)} .
$$
Every member of this interval is overcharged. The equality on the right gives $p=-\sigma$, so a strictly increasing scalar with a positive dust component needs a strict margin. This classification concerns the asymptotically accessible exterior. Static locations inside an inner horizon have different causal access. [Lemos and Luz, electrically charged thin shells](https://doi.org/10.1103/PhysRevD.103.104046)

At $M=|Q|$ the proper shell mass $\mu=4\pi R^2\sigma$ at each outer-branch turning point is $M$. On a monotone radial leg, zero tangential energy flux gives $d\mu/dR=-8\pi Rp$. If $p\le0$ throughout, $\mu$ is monotone in $R$ and has the same value at the two endpoints, hence $\mu=M$ throughout that leg. The moving energy junction
$$
M=\mu\sqrt{1+v^2}+(Q^2-\mu^2)/(2R),\qquad v=dR/ds
$$
then forces $v=0$, where $s$ is shell proper time. The extremal turning points cannot bracket a nontrivial radial pulse with nonpositive pressure everywhere.

## Charge, neutral scalar and the eight phases

Take $M=1$, $R_0=1568/691$ and $Q=784/691$. Then $q=1/2$ at rest, the central lapse is $17/28$, and $-p/\sigma=75/748$. The spacetime uses flat space inside a timelike shell and horizonless electrovac outside. The central RN singularity is excised. A charged pressureless surface species of fixed proper mass $\mu_d=0.35$ comoves with the neutral scalar on the same shell. Its density is $\sigma_d=\mu_d/(4\pi R^2)$ and its charge density is $Q/(4\pi R^2)$. Carrier confinement, a common embedding, and this charge per unit carrier mass are material assumptions. Even the total material charge-to-energy density ratio at rest is $14/11$ in these units. An extra condition $|\sigma_e|\le\sigma$ would exclude the example.

The radial Maxwell field gives zero flux $T_{un}$ in the comoving orthonormal frame. Consequently the intrinsic equation is $\dot\sigma+2v(\sigma+p)/R=0$. Its outward electric force per area is $Q^2/(8\pi R^4)$, obtained by multiplying surface charge by the average normal electric field. The normal junction already includes this force through $f$ and $f'/2=M/R^2-Q^2/R^3$. With $\beta_-=\sqrt{1+v^2}$, $\beta_+=\sqrt{f+v^2}$ and $a=\dot v$, the angular and pressure conditions read
$$
4\pi\sigma=(\beta_--\beta_+)/R,\qquad
8\pi p=a(1/\beta_+-1/\beta_-)+f'/(2\beta_+)-4\pi\sigma .
$$
The dust has zero pressure and conserved mass. The scalar therefore uses $\dot\varphi^2=\sigma+p-\sigma_d$ and $V=(\sigma-p-\sigma_d)/2$. Each design orbit fixes the potential on its own field interval. The shared reconstruction joins the eight intervals with constant gaps. The forward solver uses this one potential and changes only the initial field position.

Use the neutral replay's two radius pulses $R_0+A[1-(1-2u)^2]^4$ per bin with $H=8$, $|A|\le0.003$ and clock frequency $\omega=4000$ in ADM units. Bounding the exterior-time radial speed by 0.003 and acceleration by 0.006 and using the extremal radii to enclose the junction terms yields, for every allowed amplitude and time,
$$
-0.04677<8\pi p<-0.02266,\qquad 4\pi(\sigma+p-\sigma_d)>0.08117 .
$$
These inequalities ensure positive material density, strictly positive scalar kinetic and potential energies, and the strict material dominant energy condition. The endpoint phase coverage includes $[-4.9504,4.9504]$ rad. The numerically integrated endpoints are $-5.55044$ and $+5.24858$ rad. Continuity realizes all eight target phases $j\pi/4$, $j=-3,\ldots,4$.

At 512 material intervals per history the forward trajectories have maximum full phase error $2.81\times10^{-7}$ rad, angular junction residual $4.63\times10^{-13}$ and return-radius error $1.80\times10^{-10}M$. With weight $5/64$ for each phase and an additional $3/8$ at zero, all seven coherences agree with $3/8$ within $3.83\times10^{-7}$. The midpoint gap-two coherence is $0.3750000068+3.4\times10^{-9}i$.

Strict tension gives a positive coefficient $c_T^2=-p/\sigma$ for the leading local transverse bending equation of the material membrane. Coupled gravitational and electromagnetic perturbations, motion of charged carriers within the shell, global modes and nonlinear stability need separate dynamics. The finite observation interval and scalar initial-state encoding are the same ones as in the neutral experiment. [Local transverse dynamics of a material membrane](https://www.numdam.org/article/RCP25_1992__43__181_0.pdf#page=10)

Run `python3 experiments/quantum-geometry/interior-clock-mass/charged_tension_clock.py`. [Experiment registration](https://github.com/the-omega-institute/trureturing-experiments/issues/1183)
