# A moving spherical shell that reproduces pinching at the sampling times

A passive eight-level clock in a flat interior can have precisely the seven equal Ramsey responses of the chapter's channel at a sequence of distant observation times. The exterior has a fixed Schwarzschild mass. Across different runs the spherical matter shell follows different controlled radial histories. Its surface stress obeys local energy conservation and the dominant energy condition along the whole trajectory. A measurement halfway through one interval separates this model from continuous exponential dephasing.

## What two clocks compare

Use $G=c=M=1$, with exterior Schwarzschild time $t$ normalized at infinity, $f=1-2/R$, and interior Minkowski time $T$. The shell has areal radius $R(t)$, exterior radial speed $w=dR/dt$ and proper time $\sigma$. Continuity of its induced metric gives
$$
 (d\sigma/dt)^2=f-w^2/f,\qquad (dT/dt)^2=f-(1/f-1)w^2 .
$$
The center clock measures $T$. At the ends and midpoint of each sampling bin the shell returns to the same radius $R_0$ at rest. Outgoing light crossing the shell at each such event left the center at $T-R_0$. Its travel from $R_0$ to any one static exterior receiver takes the same Schwarzschild coordinate time on every occasion. Center-emission intervals and exterior-arrival intervals can therefore be compared operationally. At a finite receiver its proper time differs from $t$ by the known constant factor $\sqrt{f(R_{\rm rec})}$. For a real-time intervention, a static external transmitter can send an inward trigger to cross the shell at the same scheduled radius-return event. The exterior travel time to that event is fixed. It arrives at the center at $T+R_0$, giving the same interval differences. Choose all clock boundaries using the inward triggers in such a sequence. Use identical pulses, calibrate their phases and transmission delays, and isolate the clock controls from the sampled radial amplitude. [Israel's junction conditions](https://doi.org/10.1007/BF02712210) · [Dynamical shells and the surface conservation law](https://arxiv.org/abs/gr-qc/0507063)

Take $k_0=17/28$ and $R_0=2/(1-k_0^2)$, the radius of the fourth equilibrium indexed from zero as branch 3 in the [empty-shell calculation](../world-operator-shell-clock.md). Only its radius and resting lapse enter this construction. In each interval of exterior length $H=100$, use two identical radial excursions. In each half put $u\in[0,1]$ proportional to exterior time and let $R=R_0+A b(u)$, $b=64u^3(1-u)^3$, $|A|\le0.05$. The position, velocity and acceleration join continuously between independently chosen intervals. Give the clock energies $j\hbar\omega$, $j=0,\ldots,7$, with $\omega=10$ in inverse mass time units. The fundamental excess phase, measured against the same resting shell, is
$$
 \phi(A)=\omega\int_0^H [\sqrt{f-(1/f-1)w^2}-k_0]\,dt .
$$
In physical units the mass time is $GM/c^3$, the radius unit is $GM/c^2$ and $\omega$ is an angular frequency.

## Stress and calibration along the entire motion

Let $v=dR/d\sigma$, $a=dv/d\sigma$, $\beta_-=\sqrt{1+v^2}$ and $\beta_+=\sqrt{f+v^2}$. With the ordinary outward normal and vacuum on both sides, the junction equations give surface density $\varepsilon$ and tangential pressure $p$ through
$$
 D=4\pi\varepsilon=(\beta_--\beta_+)/R,\quad
 K=a(1/\beta_+-1/\beta_-)+1/(R^2\beta_+),\quad 8\pi p=K-D .
$$
Differentiating $4\pi R^2\varepsilon=R(\beta_--\beta_+)$ gives $d(4\pi R^2\varepsilon)/d\sigma=-p\,d(4\pi R^2)/d\sigma$. This holds also at a turning point by continuity. The flat and Schwarzschild regions plus this stress solve the spherically symmetric distributional Einstein equations. Spherical symmetry keeps the exterior mass fixed.

Here are bounds that hold between sampled points. The waveform satisfies $|b'|\le12$ and $|b''|\le120$, giving $|w|\le0.012$ and $|dw/dt|\le0.0024$. Put $R_\pm=R_0\pm0.05$, $f_\pm=f(R_\pm)$ and $g=d\sigma/dt$. Then $g\ge\sqrt{f_- -0.012^2/f_-}>0.5984$. Bounding
$$
 g'=\frac{2w(1+w^2/f^2)/R^2-2w w'/f}{2g},\qquad
 a=w'/g^2-wg'/g^3
$$
and using $D=(1-f)/[R(\beta_-+\beta_+)]$ gives $D>0.1195$ and $0.1455<K<0.1833$. Hence $-D<K<3D$, or $\varepsilon>|p|$.

The full calibration covers at least $[-\pi,\pi]$. Throughout the radius range the derivative of the resting lapse is at least $1/(R_+^2\sqrt{f_+})$. The speed correction to the core rate is nonnegative and at most $(1/f_- -1)0.012^2/(\sqrt{f_-}+0.5984)$. Using the exact mean $\int_0^1 b\,du=16/35$ gives $\phi(0.05)>\pi+0.23$ and $\phi(-0.05)<-\pi-0.23$. Continuity gives every requested intermediate phase. Each half contributes exactly half of the full phase. The replay locates the amplitudes and checks them with a separately refined integral.

## Same readout at the ends, different readout halfway

Choose $j=-3,\ldots,4$ independently once per **full** bin and set $\phi(A_j)=j\pi/4$. The pulse amplitude is shared by the two halves of its bin. For a target $s=3/8$, use probability $s+(1-s)/8$ for zero and $(1-s)/8$ for each of the other seven angles. The calibrated amplitudes range from $-0.031033$ to $+0.042536$ in radius units. A finite Fourier sum gives $\mathbb E e^{ik\phi}=s$ for each gap $1\le k\le7$. Thus the full-bin clock channel acts as $s\rho+(1-s)\Delta\rho$. Independent choices repeat the channel on successive bins, including when an independent clock intervention is inserted at a bin boundary. In the simulation the controls and probe have negligible influence on the choice of the next shell trajectory.

At the midpoint, measure the gap $2\hbar\omega$ with respect to the same resting reference. Its excess phase is $2\phi/2=\phi$, so the signed Ramsey coherence is **0.375**. A homogeneous exponential channel calibrated only at $H$ gives **$\sqrt{3/8}=0.612372436$** there. Both measurements have common-radius null endpoints. The difference specifies a finite observation that can reject one of these two models after source motion, clock coherence and readout are independently calibrated. [Phase-process comparison](https://github.com/the-omega-institute/trureturing-experiments/pull/1163)

A passive single-variable material cannot start these pulses from their specified initial data if its equation of state $p=p(\varepsilon)$ is locally Lipschitz. The static data have precisely the equilibrium pressure since $v=a=0$. The junction equation solves smoothly for $a$ near these data because $1/\beta_+-1/\beta_->0$. Together with $dR/d\sigma=v$ it gives a locally unique autonomous evolution, with the static solution through the initial point. The prescribed pulses also show the obstruction directly. At departure $R-R_0$ is of order $t^3$ with nonzero cubic coefficient for $A\ne0$, and $a$ has a nonzero linear term. Conservation gives $\varepsilon-\varepsilon_0=-2(\varepsilon_0+p_0)(R-R_0)/R_0+o(R-R_0)$. The pressure has a linear term $(1/k_0-1)a/(8\pi)$. Consequently the pressure change is too large for any bounded barotropic slope at departure. Realizing the same stress requires an independent material degree of freedom or a control protocol.

In this construction the pressures and sampling probabilities are controlled inputs. A single passive equation of state, a device that drives these histories, a quantum measurement law selecting the histories, and the backreaction of an energetic clock would require additional physics. The mechanism exhibits a classical ensemble of source geometries consistent with the full-bin clock data. The material source is the shell even though curvature vanishes throughout the common interior.

Run *python3 experiments/quantum-geometry/interior-clock-mass/timed_shell.py*. The replay computes the uniform bounds, directly integrates each clock phase, and independently checks the work integral on a segment where the shell changes area. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1162)

A [canonical scalar field on the shell](scalar-shell.md) supplies the needed internal degree of freedom for a prescribed finite family of clock histories.
