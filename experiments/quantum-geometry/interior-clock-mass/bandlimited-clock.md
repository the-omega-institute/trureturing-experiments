# Four clock holds with a calibrated band of shell vibrations

A passive radial source can reproduce the first three visibilities $s,s^2,s^3$ and the first two equal second differences of a conditional clock phase. If all its contributing frequencies lie between zero and the Nyquist frequency and its initial modes share a Gibbs temperature, those measurements force the fourth visibility to be $s^2$. A stationary two-shell junction can realize the first three holds exactly.

## The thermal and frequency assumptions

Use the [joint phase and fringe experiment](clock-noise-response.md) with equal signed forces on the two logical occupations, a fixed hold Hamiltonian and the same preparation at every hold duration $k\Delta$. Let $L_k=-\log V_k$, $d_k=\Theta_{k+1}-2\Theta_k+\Theta_{k-1}$, $C_k=L_{k+1}-2L_k+L_{k-1}+i d_k/2$ and $C_0=2L_1$, with $L_0=\Theta_0=0$. A constant direct interaction cancels in $d_k$. Isolate the common force contribution to the visibility in the calibration.

Suppose independent spectroscopy puts all contributing positive frequencies in $0<u=\omega\Delta\le\pi$. The equilibrium temperature refers to the common exterior time used for $\omega$. Let $\beta>0$ be its inverse temperature and define the ground state by the $\beta\to\infty$ limit. Put $w=A(2\bar n+1)(1-\cos u)$ for each mode's nonnegative measured weight and $g(u)=\tanh[\beta\hbar u/(2\Delta)]$. Then
$$
 \Re C_k=\sum w\cos ku,\qquad \Im C_k=\sum w g(u)\sin ku .
$$
Take $g_*=g(\pi/3)$. A local material thermometer needs its redshift for conversion to the same temperature convention. An uncalibrated band, a different inverse temperature in each mode or frequency-dependent flips of one clock's force need extra measurements.

## Three holds determine the fourth

Write $t=\cos u$, $T_k(t)=\cos(ku)$ and $f(t)=\sqrt{1-t^2}(1-2t)=\sin u-\sin2u$. Since $g$ decreases with $t$, $g(u)f(t)\ge g_*f(t)$. The polynomial $P(t)=-(t+T_2(t))/\sqrt3$ gives
$$
 f(t)-P(t)=(1-2t)\left[\sqrt{1-t^2}-\frac{1+t}{\sqrt3}\right]\ge0 .
$$
Its equality set is exactly $t=-1,1/2$. In fact rationalizing the bracket gives
$$
 f(t)-P(t)\ge\frac{2}{3\sqrt3}(1+T_3(t))
$$
because $\sqrt{1-t^2}+(1+t)/\sqrt3\le\sqrt3$. At $t=-1$ both sides vanish by direct substitution.

If $L_k=k\ell$ for $0\le k\le3$, with $\ell>0$, then $\Re C_1=\Re C_2=0$. Consequently $d_1-d_2\ge0$. Equality forces every mode of nonzero weight to have $u=\pi/3$ or $u=\pi$, since $g_*>0$. Zero first cosine moment fixes the two weights as $2C_0/3$ and $C_0/3$. For these two frequencies
$$
 d_1=d_2=\frac{4\ell}{\sqrt3}\,g_*,\qquad d_3=0,\qquad L_4=2\ell.
$$
The Nyquist endpoint contributes to the visibility and has zero sampled sine. If the independently established upper frequency lies strictly below that endpoint, the exact three-hold equality is already impossible. These statements concern the force-weighted support. Uncoupled modes are invisible.

Summing the stronger pointwise bound gives a fourth-hold test directly in observed quantities,
$$
 3\Theta_2-3\Theta_1-\Theta_3\ \ge\
 \frac{2g_*}{3\sqrt3}\big(2L_4-7L_3+5L_2+7L_1\big).
$$
For a four-hold geometric loss, the phase-curvature gap on the left must therefore reach at least $8\ell g_* /(3\sqrt3)$. This bound need not be the strongest one at a specified temperature. It tolerates imperfect relative force calibration. Measure the loss $L_1^-$ of the coherence between branches $01$ and $10$, and use the mean of the two single-clock losses on the right. The lower bound on the phase gap then decreases by at most $4L_1^-$. For signed amplitudes $f_A,f_B$, their cross product differs from the mean squared amplitude by $-(f_A-f_B)^2/2$. The difference-branch loss measures that squared difference with the same thermal weighting, and $|g(u)(\sin u-\sin2u)|\le2$. Equal single-clock fringe histories alone leave this relative orientation unknown.

## A stable spherical realization

In units $G=c=1$ choose the flat-center two-shell family $R_1=1$, $R_2=2$, inner outgoing root $x=0.7$, and outer incoming root $y=\sqrt{0.745}$. With outer outgoing root $v$ and mass-normalized force strengths $k_i=F_i^2/I_i$ from the [moving-shell junction](released-shell-clock.md), one finds
$$
 \frac{k_2}{k_1}=\frac{x^2(1-x)}{32 y^2}\frac{v}{y-v}.
$$
Use the material slopes to set exterior frequencies $\omega_1=0.15$ and $\omega_2=0.05$, and $\Delta=\pi/\omega_1$. Thus the outer shell supplies the lower frequency. Choose the positive ratio $k_2/k_1=8g_*/[27g(\pi)]$, which fixes $0<v<y$, and set the load scale so the single-clock retention is $s$. The replay recomputes both inertias and all radial-force and stiffness derivatives against the complete junction. It checks positivity of the material curvatures and causal sound speeds. The coherent state-dependent force description and the independent preparation and readout of radial modes remain experimental assumptions.

At $s=3/8$, choosing $g_*=\sqrt3/(4\ell)=0.441476129\ldots$ gives $v=0.828378367\ldots$ and a phase second difference of precisely one radian at each of the first two interior points. The next second difference is zero. The fourth visibility is $9/64=0.140625$ while four independent applications of the pinching law would give $(3/8)^4=0.019775390625$. At the chosen temperature four geometric holds instead require a phase-curvature gap of at least $2/3$ rad. With $g_*\ge0.4$, simultaneous errors of 0.02 in each target phase and log visibility give a gap at most 0.140 against a required 0.53937, before any force-mismatch correction. A calibrated $L_1^-\le0.05$ still leaves positive separation. The one-radian curvature lift is unique under the common-source two-by-two bound $|d_k|\le4(\ell+0.02)$ and these phase errors. The table and tolerances are prospective. No frequency band or temperature of an actual gravitating clock has been measured here.

## What out-of-band or mirrored weight would be required?

A separate band check uses the full positive moment measure on the sampled circle, including its thermal mirror. For a ground state confined to the upper semicircle, $S_{ab}=(C_{a-b+1}-C_{a-b-1})/(2i)$, $0\le a,b<N-1$, is positive because it weights each atom by $\sin u\ge0$. For $L_k=k\ell$ and constant $d_k=d$, this tridiagonal matrix has diagonal $h=d/2$ and first off-diagonals $(h\pm i c)/2$, $c=2\ell$. Its smallest eigenvalue is $h-\sqrt{h^2+c^2}\cos(\pi/N)$. A general moment measure with fraction $\eta$ on the lower semicircle satisfies $\lambda_{\min}\ge-(N-1)c\eta$ since the squared norm of the length-$(N-1)$ Fourier vector is $N-1$. Four geometric holds at $s=3/8,d=1$ need at least $0.158276$ (rounded) of the effective weight there. This can include high-frequency aliasing or the thermal mirror. Sampling at one spacing cannot establish the physical upper cutoff. [Frequency-selective moment matrices](https://arxiv.org/abs/1605.02431)

Run `python3 experiments/quantum-geometry/interior-clock-mass/bandlimited_clock.py` from the repository root. The replay reconstructs three shell sources, checks the thermal inequality on 640 individual modes, and verifies the signed-force correction and the finite-error exclusion. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1263)
