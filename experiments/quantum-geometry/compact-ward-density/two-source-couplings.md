# Two retarded couplings with a common three-cell input

At half pinching, the same logical −Z preparation and prescribed source give
the same retarded metric perturbation in two linear laws. The native logical +X
preparation distinguishes the laws in a calibrated cross-tidal measurement.
This is a fixed-scale model for books #10341 Q3 under #8453.

## Readouts and prescribed source

Use zero-based computational slots and the native columns
$v_+=(3,0,0,0,1,1,1,1)$ and $v_-=(0,1,2,2,1,-1,i,-i)$, each with squared
norm 13. For a seed $v$, set $\rho=vv^\dagger/\|v\|^2$ and
$\Omega=(\rho+\operatorname{diag}\rho)/2$. The native binary effect $E$ is
$3/4$ times the diagonal with entries $233/468,425/468,425/468,425/468$ and
four entries of $3/4$. Supply the two affine coordinates
$s=\operatorname{Tr}(E\Omega)-1455/2704$ and
$d=\operatorname{Tr}((P_4-P_5)\Omega)$, with $P_i$ the projector onto slot $i$.

| Preparation | Seed | Binary probability | $s$ | $d$ |
| --- | --- | ---: | ---: | ---: |
| −Z | $v_-$ | $1743/2704$ | $18/169$ | $0$ |
| +Z | $v_+$ | $1167/2704$ | $-18/169$ | $0$ |
| +X | $v_++v_-$ | $1455/2704$ | $0$ | $2/13$ |

At −Z the purity is $70/169$. The two laws use the same full density and
upstream apparatus, which gives equality for each shared Born effect. The
three blind antipodal mixtures have the same full density and $s=d=0$.

Take Minkowski signature $(-,+,+,+)$ and $c=1$. Set $\phi(x)=(1-x^2)^8$
on $|x|<1$ and zero elsewhere. Let
$W(t,y)=\phi(t-y_1)\phi(y_1)\phi(y_2)\phi(y_3)$ and
$W_8(t,y)=W(t-8,y)$. With $D_i=\partial_{y_i}$ at fixed source time,
define $a=(D_2,-D_1,0)$ and $b=(D_1D_3,D_2D_3,-D_1^2-D_2^2)$.
Set $S[V]^{0\mu}=S[V]^{\mu0}=0$ and $S[V]_{ij}=(a_i b_j+b_i a_j)V$.

For either potential, symmetry is immediate and the trace is
$2(a\cdot b)V=2(D_2D_1D_3-D_1D_2D_3)V=0$. For the spatial divergence,
$\sum_iD_i S[V]_{ij}=[(D\cdot a)b_j+(D\cdot b)a_j]V=0$, since
$D\cdot a=D_1D_2-D_2D_1$ and
$D\cdot b=(D_1^2+D_2^2)D_3-D_3(D_1^2+D_2^2)$.
The zero time row and column give the full spacetime conservation law.
The clipped bump is $C^7$. These identities also hold distributionally
across every support face. The stress has time support contained in
$[-2,2]$ or $[6,10]$, respectively. The nonzero cross tide below proves
both templates are nonzero, so their disjoint supports imply independence.

## Retarded solve and calibrated cross tide

Both laws receive the same tensor history $T=sS[W]+dS[W_8]$ for each
preparation. Fix $G>0$, the background, frame and length units, the detector
marks, vanishing past data and no incoming wave. Law 1 uses
$\Box\bar h=-16\pi G T$. Law 2 uses $\Box\bar h=-16\pi G L(T)$ with
$L(sS[W]+dS[W_8])=sS[W]+2dS[W_8]$. The map $L$ is linear on this marked
two-dimensional domain and both effective sources are conserved. At −Z
and +Z, $d=0$ implies equality of the entire retarded solution and its
linearized curvature. Marked transports agree when computed from the
common metric representative. The separately supplied round unit
$S^3$ triangle $(1,(3+4i)/5,(3+4j)/5)$ also gives identical holonomy in
both models. Shortest-arc transport sends $i$ to $(15i+8j)/17$, sends $j$
to $(-8i+15j)/17$, and fixes $k$.

The trace and time components of the retarded field vanish because their
sources and past data vanish. Thus $h=\bar h$ and
$R_{0203}^{(1)}=-\partial_t^2h_{23}/2$ in the linearized sign convention.
At $R e_1$ put $r=|R e_1-y|$, $u=t-R$ and use the unit-template tide
$K_R(u)=R R_{0203}^{(1)}(R+u,R e_1)/(4G)$. The retarded kernel gives
$K_R=-(1/2)\int (R/r)\partial_t^2 S[W]_{23}(R+u-r,y)\,d^3y$.

Direct expansion gives $S[W]_{23}=(D_1^3+D_1D_2^2)W$. Apply the derivatives
before putting $t=u+y_1$ in the limiting integral. Every term with a
derivative left on a spatial bump integrates to zero. The surviving term
is $-M^3\phi^{(5)}(u)$ in the integral before the factor $-1/2$, where
$M=\int_{-1}^{1}\phi=65536/109395$. At $u=1/8$ the fifth derivative is
$-279956371905/67108864$, so $K_\infty=-161072994582528/359165724775$.

The replay also certifies the continuum tide at a finite radius.
Over the spatial cube, $r\ge R-1$ and $|R/r-1|\le 2/(R-1)$.
The argument shift of the temporal bump is
$\delta=r-(R-y_1)=(y_2^2+y_3^2)/(r+R-y_1)\le 1/(R-1)$.
For $R\ge 9$, it stays in the interval $[0,1/8]$ at the chosen phase.
If $B_n$ bounds $\partial_t^n S[W]_{23}$ in absolute value over that
phase interval and spatial cube, the integral and the mean value theorem
give $|K_R-K_\infty|\le 4(2B_2+B_3)/(R-1)$. The replay computes $B_2,B_3$
from the product rule, temporal polynomial coefficients, and the bounds
$(1,16,240,3360)$ for the first four spatial bump derivatives starting at
order zero. At $R=1000000$ it gives $-460<K_R(1/8)<-437$.

The stationary kernel translates the delayed unit tide by exactly eight
time units. At the same detector, compare −Z at $u=1/8$ with +X at
$u=65/8$. The reference is $(18/169)K_R(1/8)$ in both models. The +X tide
is $(2/13)K_R(1/8)$ in law 1 and $(4/13)K_R(1/8)$ in law 2, so their
ratios to the reference are exactly $13/9$ and $26/9$ at any common
radius with a nonzero reference. The changed leading coefficient is
$-322145989165056/4669154422075$. A common weak-source prefactor scales
all readings together and cancels from the ratios.

## Reproduction and scope

From this directory, run **python3 -B ch39-two-source-couplings.py**. It
uses the Python standard library and exact rational arithmetic. The
pinned inputs are the [native affine calibration][calibration], the
[compact retarded stress][stress], and the [round triangle][triangle].
The laws, time delay, source contrast and metric and detector calibration
are supplied model data. The construction covers signed perturbative
stress contrasts and retarded linear response on one flat background.
A covariant matter model with a physical stress realization, nonlinear
backreaction, and an empirical link to spacetime curvature remain open.

[calibration]: https://github.com/the-omega-institute/trureturing-experiments/blob/49c118c7b5ac8434088cf4938535040f90656584/experiments/quantum-geometry/world-operator-curvature-ensemble/README.md#best-single-copy-calibration-on-a-rank-two-support
[stress]: https://github.com/the-omega-institute/trureturing-experiments/blob/49c118c7b5ac8434088cf4938535040f90656584/experiments/quantum-geometry/compact-ward-density/README.md#signed-comparison-across-preparations-and-orientations
[triangle]: https://github.com/the-omega-institute/trureturing-experiments/blob/c31d44fd9210349a6658eb397bf7f7693c5a503d/experiments/ch39-omega-research/replay/ch39-hopf-holonomy-channel.md
