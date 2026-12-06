# How much passive mode weight do two clock fringes require?

Hold two clocks with the same constant force difference on the same independent, stationary harmonic modes. Prepare the same initially uncorrelated thermal state on every run. At durations $k\Delta$ measure the single-transfer visibility $V_k$ and the signed, unwrapped conditional phase $\Theta_k$, for $k=0,\ldots,N$. An independent upper bound on the available mode weight can exclude a source even when its measured moment matrix is positive. [Clock noise and phase response experiment](https://github.com/the-omega-institute/trureturing-experiments/pull/1255)

## A minimum weight from the measured holds

Write $L_k=-\log V_k$, with $L_0=\Theta_0=0$. Use even extension for $L$, odd extension for $\Theta$, and put $C_k=\delta^2 L_k+i\delta^2\Theta_k/2$ for $0\le k<N$, where $\delta^2 f_k=f_{k+1}-2f_k+f_{k-1}$. Set $C_{-k}=\bar C_k$. A mode with angular frequency $\omega>0$, inertia $I$, force difference $F$, occupation $n$ and sampled angle $u=\omega\Delta$ gives positive circle masses $A(n+1)$ at $u$ and $An$ at $-u$, with $A=F^2/(\hbar I\omega^3)$. This follows from $L(t)=A(2n+1)(1-\cos\omega t)/2$ and the mixed phase $A(\omega t-\sin\omega t)$, up to a constant direct phase rate. The dimensionless total mass $B=\sum A(2n+1)$ includes thermal occupation. A calibrated extra visibility loss must be separated before using this model.

Let $\mu$ be that positive measure folded around the circle and $m_j=\int e^{iju}\,d\mu$. Then $m_0=B$ and

$$
C_k=\int(1-\cos u)e^{iku}\,d\mu=m_k-(m_{k-1}+m_{k+1})/2 .
$$

Use the $N$ by $N$ Toeplitz matrix $T_{jk}=C_{j-k}$, $0\le j,k<N$. Define $b_j(t)=-C_0-2\sum_{\ell=1}^{j}C_\ell+it$, with $t$ real. A finite budget exists exactly when $T\succeq0$ and some $t$ gives $b(t)\in\operatorname{ran}T$. Its minimum is

$$
B_{\min}=\min_{t:\ b(t)\in\operatorname{ran}T} b(t)^\dagger(2T)^+b(t).
$$

To see the sign and the range condition, write $x_j=e^{iju}$, $d_j=x_{j+1}-x_j$, and use the Gram convention $\int v_j\bar v_k\,d\mu$. In the basis $(x_0,d_0,\ldots,d_{N-1})$ the top-left entry is $B$, the lower-left column is $b_j=m_{j+1}-m_j$, and the difference block is $2T$. The moment equation gives $\Re b_0=-C_0$, $b_j-b_{j-1}=-2C_j$. A positive block matrix requires its off-diagonal column to be perpendicular to the lower block's kernel. Completing the square on its range then gives precisely the displayed budget. The allowed real parameters form a point or the whole line when nonempty. On the whole line the quadratic has positive leading coefficient, since its nonzero slope vector is in the range. This also handles a zero history with $t=0$ and $B_{\min}=0$.

Conversely, build $m_1,\ldots,m_N$ from $m_0=B$ and those differences, extending by conjugation. The invertible change of basis gives a positive Toeplitz Gram matrix on $x_0,\ldots,x_N$. Its shift $x_j\mapsto x_{j+1}$ for $j<N$ preserves all inner products, so it extends to a unitary in the finite Gram space. Its eigenphases and the squared projections of $x_0$ give a positive atomic representing measure. At the minimum the Schur complement vanishes, so at most $\operatorname{rank}T$ atoms suffice. Each visible atom has a positive-frequency vacuum realization by choosing a representative of its angle and setting $A$ to its weight. The free direct phase rate fixes the first phase. Prescribed temperatures, an independently fixed direct rate or restrictions on the mode frequencies can require additional conditions. [Finite Toeplitz spectral decomposition](https://arxiv.org/abs/1605.02431)

Mass at angle zero contributes nothing to $C$. It can always be removed from a minimum or supplied at a positive integer multiple of $2\pi/\Delta$ to raise the budget. Discrete holds give no upper bound on that invisible mass. If $C_0=C_1>0$, the two-by-two $T$ is positive, yet $\int(1-\cos u)^2\,d\mu=0$ forces $C_0=0$. No finite source attains this history.

## An exact two-hold test with an error margin

Write $D=C_0-\Re C_1$. Since $D=\int(1-\cos u)^2 d\mu$, Cauchy–Schwarz gives $BD\ge C_0^2$. For $C_0>0$, $|C_1|\le C_0$ and $\Re C_1<C_0$, the exact minimum is **$C_0^2/D$**. Set $\cos u=\Re C_1/C_0$. On the two points $\pm u$, choose masses totaling $C_0^2/D$ with fractions $(1\pm\Im C_1/(C_0\sin u))/2$. Positivity of $T$ keeps these fractions in $[0,1]$. For $u=\pi$ use the single atom. The zero history costs zero.

A synthetic thermal example has $\Delta=1$ ms, $\omega=\arccos(3/5)/\Delta$, $A=5/4$ and $n=1/2$. It gives $L_1=0.5$, $L_2=1.6$ and $C_1=0.6+0.4i$, with $C_0=1$ and $B_{\min}=2.5$. For any measured history in the simultaneous intervals $C_0\in[0.99,1.01]$, $\Re C_1\in[0.59,0.61]$, a separate calibrated ceiling $B\le2.25$ would exclude the model, since $B\ge0.99^2/(1.01-0.59)>2.3335$. The direct error test avoids numerical decisions about ranks close to zero.

## Fixed retention and a continuous-time calibration

For $L_k=k\ell$ and constant phase curvature $\delta^2\Theta_k=d$ at $1\le k<N$, every source needs $B\ge L_N=N\ell$ since $1-\cos(Nu)\le2$. For $N\ge2$ and $|d|\le4\ell\tan(\pi/(2N))$, the existing half-grid construction uses vacuum modes at $u_j=(2j+1)\pi/N$ with weights $[2\ell+(d/2)\cot(u_j/2)]/[N(1-\cos u_j)]$. All modes have $\cos(Nu_j)=-1$, so the minimum is exactly $N\ell$ throughout the feasible interval, including its singular endpoints. At $s=3/8$, $\ell=-\log s$ and seven holds cost $6.865804771$. This is the budget for one force difference. In the four-label fixed-bin protocol each pair has squared force-vector separation 2, so its effective weight at each frequency is $4(g_j/\omega_j)^2=2\ell/[N(1-\cos u_j)]$, exactly the zero-curvature construction. The three force directions in that protocol are shared across pairs. [Fixed-bin finite-mode protocol](finite-clock-process.md)

An independent calibration can use the same one-clock force held for continuously varied times, with a known physical lower frequency $\omega_{\min}>0$ on **all** contributing modes. Define $\overline L=T_{\rm cal}^{-1}\int_0^{T_{\rm cal}}-\log V(t)\,dt$. For each mode the time average of $\cos\omega t$ is $\sin(\omega T_{\rm cal})/(\omega T_{\rm cal})$. Consequently $|2\overline L-B|\le B/(\omega_{\min}T_{\rm cal})$. If $h=1/(\omega_{\min}T_{\rm cal})<1$, the compatible budget lies in $[2\overline L/(1+h),2\overline L/(1-h)]$. For a window starting at a later time the uniform estimate uses $2/(\omega_{\min}T_{\rm cal})$. The physical frequency floor also applies to modes aliased on the hold grid. Sparse sampling of the same grid can miss them indefinitely. Measured intervals for the average must include acquisition and quadrature errors.

In the thermal example, a 20 ms window beginning at zero with $\omega_{\min}=\omega=927.2952$ rad/s gives $2\overline L=2.5403063$ and $2.41034\le B\le2.68509$. The program integrates the time series and checks the analytic average independently. All example values are predictions from specified oscillator models.

Run the NumPy replay with `python3 experiments/quantum-geometry/interior-clock-mass/clock_mode_budget.py`. It also checks a rank-three, five-hold record, the positive but unattainable record, and 55 finite spectra against the optimum. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1258)
