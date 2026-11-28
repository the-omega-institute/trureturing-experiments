# All fourteen fitted strong inputs differ even at independently fitted scales

For each common electroweak input in the [joint box](ch39-gauge-ew-box.md), let $(L_n,a_n)$ denote the calibrated three-way crossing of spectrum $n$ in the original rectangle. Allow each spectrum to choose its own $L_n$. The fitted low-energy strong couplings increase strictly in the following order.

$$
58214, 12886, 13699, 12336, 12207, 28325, 11661, 19872, 13291, 22027, 95478, 48067, 11934, 12610 .
$$

All 91 unordered pairs satisfy $|a_m-a_n|>4.6\times10^{-7}$ uniformly over the electroweak box. The smallest certified lower bound is above $4.6173\times10^{-7}$, for spectra 11934 and 12610. At common electroweak inputs the fitted strong coupling alone therefore selects at most one of these spectra within the prescribed model.

Write $v_i=1/a_i$, and take spectrum $m$ as the rival. Let $F=A_1-A_2$, $G=A_3-A_2$ denote its two inverse-coupling gaps. The [synchronized flow](ch39-gauge-difference-flow.md) supplies their values $f,g$ at the reference crossing $(L_n,v_n)$, because the corresponding gaps of spectrum $n$ vanish there. Move first from $v_n$ to $v_m$ at fixed $L_n$, then from $L_n$ to $L_m$ at fixed $v_m$. At the endpoint both gaps vanish. On these two segments let bars denote the averages of the corresponding derivatives. Write $\rho=\overline{G_L}/\overline{F_L}$. Subtracting $\rho$ times the first gap equation from the second eliminates the scale displacement and gives

$$
a_m-a_n=\frac{g-\rho f}{v_n v_m(\overline{G_v}-\rho\overline{F_v})}.
$$

The time derivatives are bounded piecewise across sharp thresholds. The replay first bounds all possible crossing times for each spectrum. Between any two candidate crossing times, $F_L>0$ on each smooth piece of the rival flow. Hence $\rho$ lies in the hull of the values of $G_L/F_L$ there, by integration with positive weight $F_L$. If the two scales coincide, any slope in that hull gives the same elimination. The derivatives with respect to $v$ come from the six-variable variational equation for the rival at the possible reference times. The resulting interval for $\overline{G_v}-\rho\overline{F_v}$ is positive for each pair. Together with the signed synchronized gap enclosures this gives both the strict ordering and its margin.

Run `python3 ch39-gauge-floating-scales.py` with Python 3.12 and python-flint 0.9.0. [Floating-scale interval replay](ch39-gauge-floating-scales.py)
