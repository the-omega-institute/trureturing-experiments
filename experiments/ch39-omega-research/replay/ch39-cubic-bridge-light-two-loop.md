# Light two-loop running in the cubic bridge benchmark

For the fixed three-copy cubic branch, the light SM gauge-coupling terms increase the projected inverse coupling $J=(115A_1-333A_2+218A_3)/201$ by strictly between $0.6581468$ and $0.6582171$ at the one-loop matching scale. Here $A_i=\alpha_i^{-1}$. At the six published zero-index samples the increase is $0.6581745930081$ to the displayed precision. The same term enters the matching equation written at $1\,\mathrm{TeV}$ with negative sign. Even after including the conditional light Yukawa term below, the magnetic-shell trial still requires an additional negative contribution with magnitude greater than $3.61276$ in these units. These are analytic and interval results within the fixed benchmark and perturbative prescription. [Fixed bridge projection][projection] · [Cubic branch and its endpoint enclosure][cubic]

## Inverse-coupling normalization

Take $\mu_0=1\,\mathrm{TeV}$, $t=\log(\mu/\mu_0)$ and $g(\mu_0)=(0.467453,0.63811,1.0583)$ as exact decimal inputs. Use the $\overline{\mathrm{MS}}$ SM EFT with three generations and one Higgs doublet throughout the light running integral. The coupling order is $(g_1,g_2,g_3)=(\sqrt{5/3}\,g',g,g_3)$. With $\kappa=(16\pi^2)^{-1}$, the SM gauge beta function through two loops is

$$
\frac{dg_i}{dt}=\kappa b_i g_i^3+
   \kappa^2 g_i^3\left(\sum_j B_{ij}g_j^2-\sum_f D_{if}y_f^2\right).
$$

In the third-family truncation $f=(t,b,\tau)$. The gauge-coupling matrix includes the light SM matter contributions to the gauge beta function. SMDR uses $g'$ for its first component. With $H=\operatorname{diag}(3/5,1,1)$, the conversion is $b=H b_{\rm SMDR}$, $B=H B_{\rm SMDR}H$, and $D=H D_{\rm SMDR}$. The first factor of $3/5$ in row 1 comes from the conversion of the cubic prefactor in $dg_1/dt$. The factor in column 1 of $B$ comes from $g'^2=(3/5)g_1^2$. For instance $B_{11}=(3/5)^2(199/18)=199/50$, $B_{13}=(3/5)(44/3)=44/5$, and $B_{31}=(11/6)(3/5)=11/10$. The conversion gives

$$
b=(41/10,-19/6,-7),\quad
B=\begin{pmatrix}199/50&27/10&44/5\\9/10&35/6&12\\11/10&9/2&-26\end{pmatrix},\quad
D=\begin{pmatrix}17/10&1/2&3/2\\3/2&3/2&1/2\\2&2&0\end{pmatrix}.
$$

[SMDR one-loop coefficients][smdr1] · [SMDR two-loop coefficients][smdr2] · [Luo and Xiao, SM two-loop beta functions][luo] · [Antusch, Hinze and Saad, Table 2][table]

Differentiating $A_i=4\pi/g_i^2$ gives $-b_i/(2\pi)$ at one loop and $(-\sum_j B_{ij}g_j^2+\sum_f D_{if}y_f^2)/(32\pi^3)$ at two loops. The bridge uses $L=(115,-333,218)$, with $L\cdot(1,1,1)=L\cdot b=0$. The normalization $201=L\cdot(4/5,0,1/2)$ is the original color–color bridge index, so the mass-dependent contribution to the normalized $2\pi A_i$ matching equation is $-4\log R_{\rm eff}$. The other vector used in the source, $(5,3,-8)$, eliminates the unsplit bridge threshold and has a nonzero one-loop slope. Projecting the two-loop coefficients gives

$$
L^{\mathsf T}B=(1989/5,-651,-8652),\qquad
L^{\mathsf T}D=(132,-6,6).
$$

[Bridge indices and matching equation][projection]

## Integration and sign

Let $q_j=g_j(\mu_0)^2$ and $T=\log(v/\mu_0)$, with $v$ the original one-loop matching scale. The one-loop trajectory is $g_{j,1\ell}^2(t)=q_j/(1-b_jq_j t/(8\pi^2))$. Inserting it into the two-loop term gives the first correction in loop order. This inserts the one-loop evolution throughout the integral and leaves the two-loop feedback on that trajectory to higher order. The integral is elementary.

$$
I_j(T)=\int_0^T g_{j,1\ell}^2(t)\,dt
=-\frac{8\pi^2}{b_j}\log\!\left(1-\frac{b_jq_jT}{8\pi^2}\right),\qquad
\Delta J_{\rm g}^{\uparrow}(T)=
\frac{-(1989/5)I_1(T)+651I_2(T)+8652I_3(T)}{201\cdot32\pi^3}.
$$

For every $0\le t\le28$, use $\pi>3$ and the exact decimal starting couplings. Then $g_{1,1\ell}^{-2}(t)\ge q_1^{-1}-(41/10)28/(8\pi^2)>2$ and $g_{3,1\ell}^{-2}(t)\le q_3^{-1}+7\cdot28/(8\pi^2)<4$. All three inverse squares are positive there. Thus the numerator of $d\Delta J_{\rm g}^{\uparrow}/dt$ is greater than $8652/4-(1989/5)/2>0$ even after dropping the positive weak term. The full matching window has $0<T<28$. Strict increase then makes evaluations at the two published scale bounds sufficient for the entire cubic branch.

| Original one-loop scale in GeV | $\Delta J_{\rm g}^{\uparrow}$ | $2\pi\Delta J_{\rm g}^{\uparrow}$ |
| --- | ---: | ---: |
| $7.59\times10^{14}$ | $0.658146830286037$ | $4.13525849402004$ |
| $7.63\times10^{14}$ | $0.658217056673356$ | $4.13569973942502$ |

Using the source's $u=1-1/[2(\gamma_n^2+1/4)]$ and $g_{10}/g_5=1$ at $n=11485,\ldots,11490$, the six one-loop scales all lie strictly between $760578745020976$ and $760578745020977$ GeV. The replay reuses the fixed scalar spectrum, bridge fit and cubic response to enclose them. For any matching point in this narrower interval the pure-gauge shift lies strictly between $0.65817459$ and $0.65817460$. [Original fit and zero-index prescription][cubic]

## Conditional light Yukawa contribution

Use only the third-family $t,b,\tau$ Yukawas, set the first two families and flavor mixing to zero, and use the Table 2 central $1\,\mathrm{TeV}$ inputs $(0.8616,0.01401,0.010101)$ at the same fixed gauge boundary. Let $x_f=\log y_f^2$ and let $G_f$ be the three linear gauge forms appearing in the one-loop Yukawa beta functions. In order $(t,b,\tau)$, their coefficients acting on $g_{j,1\ell}^2$ are $(17/20,9/4,8)$, $(1/4,9/4,8)$ and $(9/4,9/4,0)$. Then

$$
\dot x=\frac{1}{8\pi^2}\left[
 \frac12\begin{pmatrix}9&3&2\\3&9&2\\6&6&5\end{pmatrix}
 \begin{pmatrix}e^{x_t}\\e^{x_b}\\e^{x_\tau}\end{pmatrix}-G
 \right],\qquad
\Delta J_{\rm Y}^{\uparrow}=\frac{\int_0^T(132e^{x_t}-6e^{x_b}+6e^{x_\tau})\,dt}{201\cdot32\pi^3}.
$$

The bound uses 4,096 equal log-scale steps up to the upper matching endpoint. Each starting state interval is enlarged by $0.001$ in every coordinate. The maximum step length times the interval slope is strictly smaller than this padding throughout the enlarged box. A first-exit argument encloses the trajectory over that step. Integrating the interval slopes encloses the next state. Over each step the projected Yukawa integrand is in $(0,100)$, so the same boxes enclose the signed integral. A bound by $100$ times the distance between the two matching endpoints accounts for the short remaining time interval. This gives $0.00689<\Delta J_{\rm Y}^{\uparrow}<0.00692$ across the published matching window. [SMDR one-loop Yukawa equations][smdr1] · [1 TeV central inputs][table]

## Contribution to matching and scope

Running upward gives $A(v)=A(\mu_0)-bT/(2\pi)+\delta A^{\uparrow}$. In the fixed bridge matching equation with $2\pi A(\mu_0)$ on the left, the running term added to the right is therefore $-2\pi\delta A^{\uparrow}$. Its projection divided by $2\pi$ is $-\Delta J_{\rm g}^{\uparrow}$ and, under the Yukawa assumptions, an additional $-\Delta J_{\rm Y}^{\uparrow}$. At the original high-side coupling and boson inputs, the one-loop shell trial has a required negative projection of magnitude greater than $4.2779$. Adding light pure-gauge running leaves a required negative correction of magnitude greater than $3.61968$. With the stipulated Yukawas the remaining magnitude is greater than $3.61276$. These inequalities use the same $L/201$ normalization and inverse-coupling units as the magnetic-mass benchmark. [One-loop shell deficit and its hypotheses][projection]

This is the isolated light SM beta-function contribution in the decoupled EFT extrapolated to the benchmark matching point. Full two-loop matching requires the heavy vector, scalar and bridge-fermion contributions in the same subtraction convention, including mixed heavy–light diagrams and mass-dependent logarithmic and finite decoupling terms. A calculation with resolved heavy thresholds also needs the evolution and decoupling in each appropriate EFT. The numerical bounds here are for the light terms of the stated perturbative order. They supply one contribution to Question 1. Deriving the spectrum, gauge and Higgs matching and their common normalization from the microscopic action remains open. Questions 2–4 still require the interacting lattice chiral index and three generations, flavor and baryon-operator dynamics, and the gravitational continuum and vacuum-energy derivation. All four common-action questions remain open. [Original four questions][questions]

## Replay

Run with Python 3 and python-flint. The replay uses exact rational arithmetic for coefficient identities and Arb ball arithmetic for the logarithms and Yukawa enclosures.

~~~sh
python3 -B ch39-cubic-bridge-light-two-loop.py
~~~

To include the original zero-index matching calculation, install NumPy and SymPy as well. Set `PINNED_SOURCE_DIR` to a directory containing these four files from the fixed commit. The replay checks their SHA-256 hashes before using them. [Cubic response][cubic] · [Shell fit][fit] · [Coupling match][match] · [Scalar spectrum][scalar]

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  python3 -B ch39-cubic-bridge-light-two-loop.py --cubic-sources "$PINNED_SOURCE_DIR"
~~~

[projection]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-bridge-magnetic-mass.md
[cubic]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-weighted-arc-zero-phase.py#L59-L83
[fit]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-shell-zero-mass-hierarchy.py
[match]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-locking-coupling-match.py
[scalar]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-locking-scalar-spectrum.py
[smdr1]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-smdr/betas.c#L105-L124
[smdr2]: https://github.com/the-omega-institute/trureturing-experiments/blob/595e9ed7cb09718209d1ae8fc0561b05ca8ed9ed/experiments/ch39-omega-research/replay/ch39-smdr/betas.c#L160-L168
[luo]: https://doi.org/10.1103/PhysRevLett.90.011601
[table]: https://arxiv.org/html/2510.01312v2#Sx1.T2
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/e33dd73f5629185880dcaddedbee0b9573fafc5f/books/quantum-geometry/zh/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
