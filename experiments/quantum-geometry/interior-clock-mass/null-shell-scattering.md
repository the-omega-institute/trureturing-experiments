# Can two measured exit energies carry a proposed four-amplitude shell phase?

Prepare two orthogonal incoming energy packets coherently within one total ADM energy sector. Count every trial in two common outgoing energy channels or a third outcome for everything else. Varying the input phase gives two complex fringes. Their vector sum puts a lower bound on the missing probability in any quantum scattering experiment. A proposed phase from the classical two-shell crossing can fail this test even when both fringe magnitudes are physically achievable.

## Which four classical histories can be compared?

Consider two transparent, spherically symmetric null shells with a flat central vacuum, fixed exterior mass $M$ and the same asymptotic time reference. Write $d=M_d$ and $u=M_u$ for the masses between the shells before and after crossing. Restrict the whole rectangle of four packet centers and their supports to $0<d,u<M$ and $D=d+u-M>0$. The crossing radius $R=2du/D$ satisfies $R>2M$, and both external shells are unbound in their respective incoming and outgoing segments. The energy escaping to future infinity is $M-u$. The four corners specify initial and final energies of a scattering amplitude. Choosing the corner can change the conjugate launch times. The four clock labels of a diagonal gate, or four independently measured classical arrival delays, do not by themselves supply those amplitudes. [Kouletsis and Hájíček, solution space, Eqs. (12)–(13)](https://arxiv.org/pdf/gr-qc/0112060) · [Finite-radius delay experiment](https://github.com/the-omega-institute/trureturing-experiments/issues/1268)

At fixed $M$, the generating function from Eq. (72) of the canonical treatment reduces in this exterior chart to

$$
F=2du-2M^2\log\frac{(M-d)(M-u)}{MD}
  +2d^2\log\frac{M-d}{D}+2u^2\log\frac{M-u}{D}.
$$

Differentiation gives $F_d=2R+4d\log[(M-d)/D]$ and $F_{du}=-4du/D^2$. Hence for increasing centers $d_0,d_1$ and $u_0,u_1$ the four-corner difference $\Delta F=F(d_1,u_1)-F(d_0,u_1)-F(d_1,u_0)+F(d_0,u_0)$ is the integral of $-4du/D^2$ over that rectangle. It is negative and invariant under any incoming and outgoing basis rephasing $F\mapsto F+f(d)+g(u)$. Here masses are lengths. For lengths in units of $GM_0/c^2$, divide the dimensionless action by $h=\hbar c/(GM_0^2)$ to obtain the phase. The original result concerns a classical symplectic map. Its authors describe a quantum crossing operator as a further problem. [Canonical action, Eq. (72) and §§3–4](https://arxiv.org/pdf/gr-qc/0112062) · [Follow-up on quantum crossing and cross-streaming null dust](https://arxiv.org/pdf/gr-qc/0308013)

## Two exit fringes and their inclusive probability bound

Prepare $(|0\rangle+e^{i\varphi}|1\rangle)/\sqrt2$ from the same orthogonal incoming packets and phase reference. Let $E_b$ be the effect of each of two disjoint exit outcomes, pulled back through the same channel. Write $p_{ba}=\langle a|E_b|a\rangle$ and $z_b=\langle0|E_b|1\rangle$. The measured probability per preparation is $(p_{b0}+p_{b1})/2+\Re(e^{i\varphi}z_b)$. Four input phases $0,\pi/2,\pi,3\pi/2$ recover its real and imaginary parts. Separately measure the diagonal probabilities with each input. Assign all other outcomes, including absent detections, to the complement with probabilities $\epsilon_a=1-p_{0a}-p_{1a}$.

The positive effect $I-E_0-E_1$ has off-diagonal entry $-(z_0+z_1)$. Its two-dimensional determinant gives

$$
\epsilon_0\epsilon_1\ \ge\ |z_0+z_1|^2
=(|z_0|-|z_1|)^2+4|z_0z_1|\cos^2(\chi/2),\qquad
\chi=\arg(z_1\bar z_0).
$$

Unobserved degrees of freedom, coarse energy windows and mixed environments are allowed if the inputs, channel, phase reference and detector stay fixed. The probabilities use the original trial count. For two exhaustive exit channels, nonzero fringes have equal magnitude and opposite phase. Three equally likely outcomes attain the bound with a different phase. The first two columns of the three-dimensional Fourier unitary give $p_{ba}=1/3$ and $z_b=e^{2\pi ib/3}/3$. Retain $b=0,1$. Then $|z_0+z_1|=\sqrt{\epsilon_0\epsilon_1}=1/3$.

## When can the action predict the measured phase?

Suppose a single semiclassical branch has kernel $a(u,d)e^{+iF(d,u)/h}$ in the specified energy convention. Take real positive input and output packet envelopes after calibrating their reference phases. Project each output onto the **same normalized mode** for both inputs. With a common residual state for the two alternatives, the measured fringe is $z_b=K_{b0}^*K_{b1}$, where $K_{ba}$ is the integrated packet amplitude. In this convention the center prediction is $\chi_F=\Delta F/h$ modulo $2\pi$. Complex conjugating the kernel changes the sign. A phase depending on only the input or only the output cancels in the four-corner result. Across a finite packet a change of basis also rephases its envelope.

If every integrand in one packet rectangle has phase within $\eta_{ba}<\pi/2$ of its center prediction after calibration, positive weighting confines its integral to the same angular sector. Bound each packet's action variation, transducer phase, prefactor and higher-order phase independently. Bound any additional coherent amplitude with modulus at most $\rho<1$ times the modeled amplitude by the extra angle $\arcsin\rho$. Summing the four per-amplitude bounds gives a circular error $E$ on $\chi_F$. An inclusive energy bin with orthogonal final modes instead gives $z_b=\sum_m K_{bm,0}^*K_{bm,1}$ in a dilation. Its phase requires a common angular sector for all contributing products, or independent calibration of their sum. Several classical paths, an uncontrolled preparation record, or different reference clocks can change it. Without a phase-error bound the inclusive probability inequality still tests the measured fringes.

For example take $M=1$, $(d_0,d_1)=(0.650,0.653)$, $(u_0,u_1)=(0.700,0.703)$, $h=10^{-4}$. Direct action subtraction and integration of the mixed derivative give $\chi_F=-1.320399667$ rad. For real top hats of half-width $10^{-7}$, both absolute first derivatives of $F$ are below 8 throughout their supports, by the displayed $F_d$ and its $d,u$ swap. The action variation contributes at most $0.016$ rad per corner. Integrating the one-branch kernel with positive prefactor $\sqrt{|F_{du}|/(2\pi h)}$ gives fringe magnitudes about $9.4\times10^{-10}$ and $9.3\times10^{-10}$. These narrow filters illustrate the low acceptance price of that phase resolution.

A separate synthetic detector illustrates the exclusion margin. Suppose simultaneous calibrations on a candidate setup give $|z_b|\ge0.285$, $\epsilon_a\le0.21$ and $E\le0.12$ rad in total. Then $|\chi|\le1.44040$ on the principal arc and the phase assignment requires $|z_0+z_1|\ge2(0.285)\cos(1.44040/2)>0.4284$. The inclusive bound allows at most $0.21$. The magnitudes and loss alone are achievable. Two effects with diagonal entries $(0.4,0.4)$ and off-diagonal entries $+0.3$ and $-0.3$, together with the complement $0.2I$, give exactly those fringe and loss margins. Their phase is $\pi$. Applying the numerical exclusion to a shell requires the high-throughput detector and an independent simultaneous phase calibration on that same setup. The narrow top-hat example supplies only its own amplitudes.

The [distant-crossing packet experiment](far-crossing-packets.md) evaluates the two-exit inequality for an explicit positive-frequency quantum model, including its absolute acceptance and a phase control.

## An escaping energy record can limit clock visibility

In a tagged two-history interference experiment the escaping shell can itself keep which-history information. Use equal input amplitudes and trace out this record with all outcomes included. If separate one-history calibrations give energy-bin distributions $P_0,P_1$, then the normalized tag visibility satisfies $V\le\sum_y\sqrt{P_0(y)P_1(y)}$. To prove it, purify the conditional records, insert the positive energy measurement effects summing to identity in their overlap, and apply Cauchy–Schwarz separately in each bin. Any other unobserved record may be included in the purification. A bin labeling the same exit energy for both interfering alternatives need not reveal the input history. Erasing or conditioning on the record changes the measurement protocol. [Englert, fringe visibility and which-way information](https://doi.org/10.1103/PhysRevLett.77.2154)

For two separate input histories at a fixed crossing radius $R=5M$, classical matching gives escaping energy $d(R-2M)/(R-2d)$. At $d/M=0.6,0.8$ its values are $9M/19$ and $12M/17$. A common threshold detector calibrated to assign each history with error at most $e=0.02$ gives $V\le2\sqrt{e(1-e)}=0.28$, excluding unconditional retention $3/8$ on that tag pair. Indeed the binary affinity is the cosine of the angle between the square roots of the two distributions and increases as their errors approach $e$. Classical central energies alone supply no such error bound. These two fixed-radius preparations constitute a separate visibility test from the four energy amplitudes.

Run the standard-library replay with `python3 experiments/quantum-geometry/interior-clock-mass/null_shell_scattering.py`. All numerical counts are synthetic. [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/1271)

A phase-compensated input packet gives a separate test of the proposed scattering dynamics when every frequency projection is conserved. A measurement of its full coordinate spread bounds the error of every coherent readout on an interior band. [Packet calibration and the cost of eight records](compensated-shell-packet.md)
