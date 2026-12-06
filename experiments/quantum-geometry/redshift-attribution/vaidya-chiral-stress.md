# Outgoing flux from a calibrated null-ray map

On a prescribed ingoing Vaidya exterior, a pair of neighboring, escaping radial light pulses measures the change in their retarded-time separation. A chiral field prepared in a specified conformal vacuum gives an independent prediction for the outgoing stress. The replay below uses a simulated positive ingoing mass pulse. It predicts both the sign of the stress over the escaping fan and a lower bound on a weighted energy using a finite set of stretches. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1303) A [two-window current measurement](vaidya-current-noise.md) tests the state against the future-vacuum fluctuations.

## Calibration and field state

Use $G=c_{\rm light}=1$ and the same normalized Schwarzschild retarded times $u_i,u=u_f$ before and after the pulse, with stationary clocks tied to infinity. On the fan write $u_i=p(u)$, $p'>0$. Independent pulse timing measures the map. The classical comparison with transparent outgoing shells gives $p'=e_f/e_i$ when the outer mass profile and ray coincide in every run. A finite self-gravitating shell changes the geometry on its inner side. Prepare the **test field on one common reference exterior**, free of the massive outgoing probe, for the quantum comparison. [Classical ray calibration](https://github.com/the-omega-institute/trureturing-experiments/issues/1301)

Assume a massless outgoing $1+1$-dimensional conformal sector with no backscatter. Compare the $u_i$ vacuum with the $u$ vacuum on that same geometry. Writing $g=\ln p'$, the conformal stress transformation gives

$$
Q(u)=\frac{48\pi}{\hbar c_{\rm CFT}}\Delta T_{uu}
=-2\{p,u\}=g'^2-2g'' .
$$

For a real free scalar the outgoing sector has $c_{\rm CFT}=1$. Additional independent outgoing fields contribute their own central charges. An arbitrary incoming state adds its transported stress. At a finite stationary radius even the outgoing difference in proper time gains $(du/d\tau)^2=1/(1-2M/r)$. Absolute energy density also depends on the ingoing sector and local vacuum polarization. A four-dimensional detector requires its response, angular modes, propagation and scattering. [Fulling and Davies](https://doi.org/10.1098/rspa.1976.0045) · [Davies, Fulling and Unruh](https://doi.org/10.1103/PhysRevD.13.2720)

## Positive ingoing mass and escaping rays

For a thin positive jump $i=M-m$, the two static retarded coordinates on the shell give $p'=(r-2M)/(r-2m)$ and $\partial_u=-(r-2M)\partial_r/(2r)$. Differentiation gives

$$
Q_i(r)=\frac{i^2r+2i(r-2M)(r-m)}{r^3(r-2m)^2}.
$$

This is positive for $r>2M$ and tends to $1/(16M^2)$ as $r\downarrow2M$ with $i>0$. For successive layers the Schwarzian chain rule adds the earlier layer's $Q_i$ multiplied by the **square** of the stretch from that layer to the final coordinate. In the smooth limit, along $dr/dv=1/2-m(v)/r$,

$$
Q(u)=\int \frac{2m'(v)[r(v)-m(v)]}{r(v)^3[r(v)-2m(v)]}
             \left(\frac{e_f}{e(v)}\right)^2\,dv .
$$

Indeed the first-order term of $Q_i$ is $2i(r-m)/(r^3(r-2m))$. On any compact fan separated from $r=2m$, the stepwise mass, null flow and its first three derivatives in the launch radius converge to the smooth ones by continuous dependence of the ray equations. The quadratic jump terms vanish in the Riemann sum for a smooth profile. Thus $m'\ge0$ implies $Q\ge0$ on rays crossing the entire pulse in the ordinary exterior. A finite observation on this fan supplies neither a global flux history nor a thermal spectrum.

A check uses only two endpoint stretches and the interval travel times. The function $y=1/\sqrt{p'}$ obeys $4y''=Qy$, so it lies below its endpoint chord when $Q\ge0$. Integrating the inverse square of the chord gives $\bar p'=\Delta p/\Delta u\ge\sqrt{p'_1 p'_2}$. Equality holds when $y$ is affine throughout the interval, equivalently when $p$ there is Möbius. For one chiral vacuum interval and matched endpoint UV cutoffs, the two replica twist fields of weight $h_2=c_{\rm CFT}/16$ give a purity ratio $(p'_1p'_2/\bar p'^2)^{h_2}\le1$. An operational purity comparison requires a regulated two-copy readout. [Calabrese and Cardy](https://arxiv.org/abs/hep-th/0405152) · [Endpoint test on a second pulse](https://github.com/the-omega-institute/trureturing-experiments/issues/1303#issuecomment-7459709430)

## Energy from finite timing samples

Choose a smooth nonnegative compact weight $w$ with $\int w'^2/w$ finite. Integration by parts gives $\int wQ+\int w'^2/w=\int w[(\ln(wp'))']^2$ on its positive components. For any disjoint cell interiors $[a_j,b_j]\subset\{w>0\}$, Cauchy–Schwarz gives

$$
\int wQ\,du\ \ge\ -\int \frac{w'^2}{w}\,du+
\sum_j\frac{\big[\ln(wp')(b_j)-\ln(wp')(a_j)\big]^2}
                 {\int_{a_j}^{b_j}du/w}.
$$

The first term is the chiral quantum energy inequality in this normalization. The sample correction uses the specified conformally transformed vacuum. Experimental endpoint errors can be incorporated by minimizing each squared log difference over its calibrated interval. [Flanagan](https://doi.org/10.1103/PhysRevD.56.4922) · [Fewster and Hollands](https://arxiv.org/abs/math-ph/0412028)

## Run the pulse

Run `python3 experiments/quantum-geometry/redshift-attribution/vaidya_chiral_stress.py` from the repository root with Python 3.11 or later. In units of the initial mass, the smooth step rises from 1 to 1.3 over $0<v<3$ with profile $B(s)/(B(s)+B(1-s))$, $s=v/3$, $B(s)=e^{-1/s}$ for $s>0$ and zero otherwise. Values outside the pulse are constant.

| Radius at $v=3$ | $Q$ in inverse initial-mass squared |
| ---: | ---: |
| 6 | 0.0039043827 |
| 8 | 0.0015541568 |
| 12 | 0.0004261703 |

The replay compares the first three ray variations, a 50-digit five-ray finite difference, and 1,024 exact thin mass jumps with Schwarzschild propagation between them. Static geometry gives zero. At endpoint radii 6 and 12 the mean stretch is 0.8976605859 and the geometric endpoint mean is 0.8828553685, giving purity ratio 0.9979233295 for $c_{\rm CFT}=1$.

Use $w=\exp(1-1/(1-x^2))$ for $|x|<1$ with $x=(u-u_8)/4$, where $u_8$ is the future label at radius 8. Outside the window $w=0$. Fifteen equally spaced stretch samples from $x=-7/8$ to $7/8$ raise the computed lower bound from −3.794789482 to −1.045153360. Direct integration gives +0.007707455 in inverse initial-mass units. The timing samples tighten the lower bound, while the positivity proof uses the independent monotone-mass input. The numbers are numerical quadratures, with the 512- and 1,024-panel results compared in the replay. [Source](vaidya_chiral_stress.py)
