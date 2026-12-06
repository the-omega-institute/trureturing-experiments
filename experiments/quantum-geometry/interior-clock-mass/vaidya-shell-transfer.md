# Can neighboring arrival times predict the energy of an outgoing shell?

A spherical outgoing null shell crosses an ingoing pulse of finite duration. An observer can measure how much energy the outgoing shell retains from the vacuum masses on its two sides after the encounter. A separate timing experiment varies its launch time while keeping the incident mass profile fixed. In the model below the energy fraction and the stretching of retarded arrival times are reciprocals. This gives a joint test even when the infalling radiation has no single crossing radius.

## Smooth flux and transparent junction

Use $G=c=1$. Just outside the outgoing shell the metric is ingoing Vaidya, with advanced time $v$, mass $m(v)$ and $f=1-2m(v)/r$. Take a smooth nondecreasing profile constant before $v_i$ and after $v_f$. The shell and the neighboring trajectories must stay in $r>2m(v)$ throughout. Let $e(v)>0$ be the outer minus inner Misner–Sharp mass on the shell, with a nonnegative initial inner mass. Use radial null dust, transparent crossing and no additional emission.

An infinitesimal infalling layer of mass $dm$ multiplies the outgoing mass jump by $[1-2(m+dm)/r]/[1-2m/r]$. Equivalently, let $m_-(v_-)$ be the interior Vaidya mass and $f_-=1-2m_-/r$. Continuity of the areal radius on the outgoing null surface gives $dv_-/dv=f/f_-$. Continuity of the ingoing null-dust flux contracted twice with the shell tangent then gives $(dm_-/dv_-)(dv_-/dv)^2=dm/dv$. Both routes yield
$$
 r'=f/2,\qquad (\ln e)'=-\frac{2m'}{r-2m}.
$$
Here primes denote derivatives with respect to the exterior $v$. The outgoing energy remains positive and decreases for positive incident flux. The analysis uses the ordinary untrapped branch of the junction. Ori's use of two Vaidya regions was for a charged black-hole interior. [Vaidya null matching](https://doi.org/10.1103/PhysRevLett.67.789) · [Two-shell junction](https://arxiv.org/abs/gr-qc/0112060)

## The independent timing prediction

Vary the initial radius $r_i$ of the outgoing shell on the common cut $v_i$, keeping all exterior functions and masses fixed. This varies the launch time. The Jacobi factor $J(v)=\partial r(v;r_i)/\partial r_i$ obeys $(\ln J)'=m/r^2$, $J(v_i)=1$. Along the ray, $(\ln f)'=-2m'/(r-2m)+m/r^2$. On the stationary initial and final cuts use $u=v-2r_*^{(m)}(r)$ with $dr_*^{(m)}/dr=1/f$. For the ray map $u_f=F(u_i)$ this gives
$$
 F'(u_i)=J(v_f)\frac{f_i}{f_f},\qquad
 \frac{e_f}{e_i}=\frac{1}{F'(u_i)}.
$$
The individual time origins drop out. The derivative compares launches in different runs with the same incident pulse. It can be estimated by two neighboring launches, with their finite spacing included in the error budget. At fixed source and receiver radii $R_i,R_f$, register the outgoing shell's passages while the respective stations are in the initial and final stationary exterior immediately before each passage. Align each elapsed clock reading to the same exterior preparation in the corresponding runs. The derivative of their proper-time readings is $\sqrt{f_{m_f}(R_f)/f_{m_i}(R_i)}\,F'$, which supplies the finite-radius conversion. The energy channel requires independently calibrated mass jumps. [Null-ray maps and redshift](https://arxiv.org/abs/1011.5593)

## Numerical check and quantum interpretation

Run `python3 vaidya_shell_transfer.py`. It integrates the smooth flux and neighboring rays, then independently replaces the infall by discrete shells. Each discrete crossing uses an exact lapse ratio and each vacuum segment uses Schwarzschild null travel time. With initial radius 5, advanced duration 6 and exterior mass increasing smoothly from 1 to 1.5, the final energy fraction is 0.744365885. Neighboring arrivals give a retarded-time stretch of 1.343425350. With 128 layers the larger of the error in the energy fraction and the relative radius error is $2.6\times10^{-7}$. Two other positive-energy pulses and the zero-infall limit are checked. These are synthetic calculations.

On one outgoing branch the timing map defines a candidate wave-packet map on $L^2(du)$ by transporting amplitudes with the square root of the inverse Jacobian. For an invertible measured map this preserves the norm between its initial and final intervals. Multiplying the result by any smooth phase $e^{i\phi(u_f)}$ gives exactly the same arrival probability distribution. For a packet with time dependence $e^{-i E u/\hbar}$, the extra phase shifts its local frequency energy by $-\hbar\phi'(u_f)$. A measurement sensitive to that phase or to this order in the energy is required. Norm preservation on this full time-coordinate space does not establish preservation of the positive-energy sector, a four-dimensional field scattering law, or a quantum inner product for self-gravitating shells. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1299)

If a weak outgoing state-dependent flux also gravitates, the same energy-transfer factor weights the change of the enclosed mass along the pulse. Two vacuum windows can test that response. [Linearized mass constraint and discrete crossing check](radial-flux-mass.md)
