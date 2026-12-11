# Two-register singlet herald with calibrated transport

The model supplies two oriented three-cut complex registers, a common-past joint source, local controls, and separate readout regions on a common clock. It gives a singlet herald with probability $16/25$. The finite protocol identifies what the folded geometry must realize to supply the same joint source and transport. [Chapter composition issue #8449](https://github.com/the-omega-institute/trureturing-books/issues/8449)

## Joint preparation and local readout

Let $G_{ij}=e_i e_j$ be the signed octonion table column for $0\le i,j<5$. Use the first five basis states of each three-cut register. A three-cut environment carries the eight signed output coordinates. Prepare
$$
 \Psi=\frac15\sum_{i,j=0}^4 |i\rangle_A|j\rangle_B|G_{ij}\rangle_E .
$$
Its squared norm is one and its reduced state is $\rho=G^\dagger G/25$. Both local marginals are $I_5/5$, and the eight environment populations are $(5,4,4,4,2,2,2,2)/25$. Their positive values and orthogonality give rank eight, so an eight-dimensional environment is minimal for a pure preparation of this state.

The source can prepare this vector if the common-past controls include the two real reflections along $h=v-\Psi$ and $ih$, where $v$ is a unit basis vector outside the occupied support. Their product on the complex register is $I-hh^\dagger$ because $h^\dagger h=2$. It sends $v$ to $\Psi$. This is a joint operation on the source registers. The product state $I_{25}/25$ has the same local marginals and flag probabilities for the protocol below, and produces the mixed state $I_4/4$ at every success pair. Thus calibration of the flags and local marginals alone cannot determine the preparation.

Write $|uvw\rangle$ for the basis index $4u+2v+w$, and set
$$
 D=\frac{1+i}{2}\begin{pmatrix}1&1\\i&-i\end{pmatrix}.
$$
Alice applies $D_w^\dagger$. Bob applies $X_vD_w^\dagger CZ_{v,w}$, with the rightmost gate first. Both measure $u,w$ and retain the middle qubit. For $u=0$, the measured last bit is the success sign. Apply $XZ$ on the retained qubit when the sign bit is one. Merge the two $u=1$ outcomes into a single failure flag and discard the retained qubit. On the five-dimensional input code that merged effect is the projection onto $e_4$.

The four joint sign pairs each have probability $4/25$. Before sign correction, equal signs give the singlet and opposite signs give $|\Phi^+\rangle$. Each corrected branch is the singlet. The nine joint probabilities are these numerators over $25$.

| Alice / Bob | $+$ | $-$ | failure |
| --- | ---: | ---: | ---: |
| $+$ | 4 | 4 | 2 |
| $-$ | 4 | 4 | 2 |
| failure | 2 | 2 | 1 |

## Causal setting schedule

As one explicit coordinate model, work in $1+1$ Minkowski spacetime with light speed one. The wing centers are $x=0,1$, and each event represents a box of half-width $1/64$ in both time and space.

| Event | Time and position |
| --- | --- |
| Common source | $(-6,1/2)$ |
| Deliver to the two wings | $(-9/2,0),(-9/2,1)$ |
| Local flags and corrections | $(-4,0),(-4,1)$ |
| Send Alice's flag, receive on Bob's wing | $(-15/4,0),(-5/2,1)$ |
| Fix joint acceptance on Bob's wing | $(-9/4,1)$ |
| Optional acknowledgement, send and receive | $(-2,1),(-3/4,0)$ |
| Draw settings | $(0,0),(0,1)$ |
| Local readouts | $(1/8,0),(1/8,1)$ |
| Match records | $(2,1/2)$ |

The causal edges without acknowledgement have a uniform timelike slack of $1/16$ after allowing for the boxes. The acknowledgement path has slack $3/16$. All four pairs between the two wings' setting and readout boxes have spacelike slack at least $13/16$. In the one-way schedule only the receiver holds the final accept bit before settings. Both wings draw on every trial and later match their records by the identifier.

Condition on the entire upstream record, including acceptance and any transport data. Draw fresh local settings with the prescribed product distribution at the scheduled times. This keeps the same accepted transport law for every setting pair.

## Sharp tolerance for relative spin transport

On each successful retained qubit, assume a phase-preserving local unitary transport with the flags and trial identifiers preserved. Let a homogeneous real quaternion $q=(w,x,y,z)$ represent the relative transport, and use the active convention $U(q)=(wI-i(xX+yY+zZ))/\sqrt N$, where $N=w^2+x^2+y^2+z^2$. Write $R$ for its proper rotation of Bloch vectors. The correlator is $E(a,b)=-a^{\mathsf T}Rb$, using the two local preparation frames and the marked readout frames. In a known relative rotation the axes may be compensated in the corresponding frame.

Use the chapter's asymmetric Pythagorean settings $a_0=z,\ a_1=x,\ b_0=(3z+4x)/5,\ b_1=(4z-3x)/5$, where $x,z$ here denote coordinate axes. The CHSH score is
$$
 S=-\frac{2}{5N}\bigl[7(w^2-y^2)-2wy\bigr].
$$
Indeed $R_{zz}+R_{xx}=2(w^2-y^2)/N$ and $R_{zx}-R_{xz}=-4wy/N$. The setting-independent distribution of accepted transports replaces the term in brackets divided by $N$ by its conditional mean.

For a projective rotation angle $\theta$, take $w/\sqrt N=\cos(\theta/2)$ and $y/\sqrt N=n_y\sin(\theta/2)$ after choosing $w\ge0$. The bracket divided by $N$ is at least $7\cos\theta-\sin\theta$, with equality on the positive $y$ axis. This decreases up to the first threshold $\theta=2\arctan(1/3)$. There its value is five, so $q=(3,0,1,0)$ yields $S=-2$. A uniform projective angle cap $\delta$ guarantees strict violation precisely when $\delta<2\arctan(1/3)$. This also bounds setting-independent mixtures with the same cap. For example, the Cayley norm cap $1/4$ gives $|S|\ge194/85$.

A product of endpoint frame changes telescopes on every closed path. As an example of a specified edge law, send each unit Bloch vector $a$ to a nonantipodal $b$ by the shortest rotor represented by $(1+a\cdot b,a\times b)$. On a triangle based at $a$ the projective product is $(S_0,D_0a)$ with $S_0=1+a\cdot b+b\cdot c+c\cdot a$ and $D_0=a\cdot(b\times c)$. This gives a computable relative transport in the supplied gate model. The folded substrate still needs a common source control, regional readout embeddings, and an actual edge law on their retained qubits. [Canonical Cayley rotation](https://github.com/the-omega-institute/trureturing/blob/c477af399162a1551c3ca7e7eae42fe091b4a5b7/D5/S3/Quantum/AURICOmega/OmegaCayleyRotation.lean)


## Joint tolerance for herald and analyzer errors

Keep the fixed circuit with two local corrected success maps \(H_A,H_B\)
and the same-trial joint acceptance rule. The normalized reference source
\(\rho\) has local success probabilities \(4/5\) and joint success \(16/25\).
Allow a subnormalized reference \(W_0=t\rho\) and scaled maps
\(D_A^0=s_AH_A,D_B^0=s_BH_B\), with \(t,s_A,s_B>0\) at most one. The joint
reference success mass is \(p_0=(16/25)ts_As_B\).

Let the actual source \(W\) satisfy \(\|W-W_0\|_1\le t\delta\).
The actual maps are completely positive and trace-nonincreasing, with
\(\|D_X-D_X^0\|_\diamond\le s_X\eta_X\) for \(X=A,B\). The diamond norm
bounds the error when the other register is retained. Both systems use
the same flag-preserving unitary transport in matched frames and a common
upstream accepted population for all four setting pairs. If the maps
depend on a record, the bounds apply to its blocks before summing those
blocks and conditioning.

A telescoping comparison of the joint success states gives the trace-norm
distance bound \(ts_As_B L\), where
$$
 L=(1+\eta_A)(1+\eta_B)\delta
   +\frac45(\eta_A+\eta_B)+\eta_A\eta_B .
$$
The source difference passes through the two actual maps with norms at
most \(s_X(1+\eta_X)\). On \(W_0\), the first map difference retains the
other wing's actual success trace at most \(ts_B(4/5+\eta_B)\).
The other difference retains the reference trace \(ts_A(4/5)\).
The same unitary transport preserves the trace norm.

If the two unnormalized outcome laws have \(\ell^1\) distance at most \(D\),
the total variation between the two laws completed with an erasure
outcome is at most \(D\), including the difference of their success masses.
For positive actual mass \(p\), the conditional total variation is at most
\(D/\max(p,p_0)\le D/p_0\), by adding and subtracting the smaller successful
law with the larger denominator. In this comparison \(D\le ts_As_BL\).
Each binary correlator changes by at most twice that total variation.
The actual accepted law uses \(p\) exactly once. In a sequential run the
joint mass is the source mass times \(P(A)P(B\mid A)\).

If the relative Cayley norm is at most \(\kappa<1/3\), the nominal oriented
score \(-S\) is at least
\[
 m(\kappa)=\frac25\,\frac{7(1-\kappa^2)-2\kappa}{1+\kappa^2}.
\]
Let \(d_A,d_B\) be the sums of the two analyzer chord errors on each wing.
Changing the axes lowers the bound by at most
\[
 L_{\rm axes}=\min\!\bigl(2(d_A+d_B),\sqrt2(d_A+d_B)+d_Ad_B\bigr).
\]
The first bound expands one correlator at a time using unit axes. For the
second, the linear terms use the sums and differences of the nominal
orthogonal axes, which have length \(\sqrt2\). The terms bilinear in the
axis changes are bounded by \(d_Ad_B\). Thus, whenever \(ts_As_B L<p_0\),
the actual oriented accepted score is at least
\[
 m(\kappa)-L_{\rm axes}-\frac{25}{2}L .
\]
The right-hand side exceeding two gives a sufficient joint tolerance.

For an exact example, square the normalized quaternion ray \((9,0,1,0)\)
on one wing and use the identity on the other. The relative normalized
quaternion is \((40,0,9,0)/41\), inside \(\kappa=1/4\).
Rotate the four nominal axes by the rays \((50,0,1,0)\), \((50,0,-1,0)\),
\((50,1,0,0)\), and \((50,0,0,1)\) in the order \(a_0,a_1,b_0,b_1\).
Each chord error is less than \(1/25\). Take \(t=s_A=s_B=1/2\) and
\(\delta=\eta_A=\eta_B=1/1000\). Using \(\sqrt2<3/2\), the bound is
\(2724644983/1360000000>2\).

The example is realized by \(W=(1-\delta)W_0\) and local maps
\(D_X=s_X H_X+s_X\eta_X J\), where \(J\) traces its input and returns
\(I_2/2\) with a plus success flag. Both are trace-nonincreasing since the
sum of their local success effects is bounded by \(s_X(1+\eta_X)I\).
The mixed reset terms have zero Pauli correlators and add to the actual
success mass. The replay checks that this mass is
\(640959399/8000000000\) and that the exact conditional score exceeds the
uniform bound. These are finite-model calculations with the prescribed
source, certified local operations, transported qubits, and timing.


## Distributed local gates and a later acceptance record

Each wing can commit its own success bit and trial identifier, correct
its local sign, and gate its local measurement payload before the setting
draws. Both settings are still drawn independently on every trial. A
later matcher computes the AND of the two committed bits for the same
trial, admitting both outcomes this way or reporting erasure. The two
local success maps on the admitted trial are the same corrected maps
\(D_A,D_B\) as above. The grouped conditional state is proportional to
\((D_A\otimes D_B)(\rho)\) in both record interfaces.

In a \(1+1\)-dimensional Minkowski example with \(c=1\), use sites 0 and
32 for Alice and Bob and site 16 for the common source and the matcher.
One clock tick is \(1/16\) of the earlier coordinate unit. The intervals
are the two tips of each support's causal diamond.

| Operation | Alice | Bob | Midpoint |
| --- | ---: | ---: | ---: |
| Source | | | \([-60,-59]\) |
| Delivery | \([-42,-41]\) | \([-42,-41]\) | |
| Flag and local correction | \([-3,-1]\) | \([-3,-1]\) | |
| Commit the flag | \([0,1]\) | \([0,1]\) | |
| Gate the local payload | \([2,4]\) | \([2,4]\) | |
| Draw setting and read output | \([8,11]\) | \([36,39]\) | |
| Match the two records | | | \([64,65]\) |

Each ordered operation pair has at least one tick of margin after travel
between sites. Across the two full measurement diamonds the minimum
null-coordinate gaps are 57 and 1 tick, so the regions are strictly
spacelike. Both local two-tick gates fit. Even with zero routing padding,
the earliest point that can receive both raw flags is at time 15, after
Alice's draw at time 8. With one tick of padding and the committed flags,
Bob can start a joint decision at time 34 and must finish by time 35 to
use it before his draw. If the decision at Bob must also precede Alice's
draw causally, it must finish by time \(-25\). The distributed protocol
keeps the local payloads available on the stated schedule, with the
joint decision at the later matcher.

On the corrected source the two committed success bits have the four
probabilities \(1/25,4/25,4/25,16/25\) in \(00,01,10,11\) order.
Given a setting pair, the accepted outcomes have the singlet
probabilities \((1-ab\,a_x\cdot b_y)/4\) at identity transport. With
uniform setting draws, a later AND and a mathematical reference that
erases on the same AND give the same 20 labelled probabilities.
Each setting pair has one erasure atom of mass \(9/100\). The accepted
CHSH score is \(-14/5\). A rejected trial can have a single local
outcome prior to this erasure, so the equality concerns the completed
record with the prescribed erasure. This model requires local
instruments, matched trial identifiers and setting independence.

## A common decoder with finite support

A different schedule can make the joint accept bit available before
both measurement gates. Keep the finite source, same-trial flags and
accepted output from the distributed experiment. Use a stationary
decoder with duration \(d\) and require its entire causal diamond to
lie within a specified spatial interval. The following feasibility
condition uses the common decoder position in every leg of the test.

Let input release tips be \((f_i,y_i)\), with time first, and output
deadlines be \((s_j,z_j)\). Use ingress and egress padding \(p_i,q_j\).
Set
\[
 L_\pm=\max_i(f_i\pm y_i+p_i),\qquad
 U_\pm=\min_j(s_j\pm z_j-q_j).
\]
For a decoder starting at \((t,x)\), put \(u=t-x\) and \(v=t+x\).
The padded causal conditions are exactly
\(u\in[L_-,U_--d]\), \(v\in[L_+,U_+-d]\).
Ordering these tips orders every event in the corresponding
diamonds by transitivity. When both null intervals are nonempty,
the possible center positions comprise
\[
 \left[(L_+-U_-+d)/2,\ (U_+-L_--d)/2\right].
\]
The extrema are attained at opposite corners of the rectangle.
Every intermediate position is attained by convexity. To fit the
full support inside \([\ell,r]\), intersect with
\([\ell+d/2,r-d/2]\) and require that interval nonempty.
At an admissible center \(x\), the decoder start times are exactly
\[
 \left[
 \max_i(f_i+p_i+|x-y_i|),\
 \min_j(s_j-q_j-|x-z_j|)-d
 \right].
\]

For the chart above, advance preparation through flag commitment
by 37 ticks. Keep Alice's local gate at \([2,4]\) and put Bob's
at \([30,32]\), keeping the setting and join supports unchanged.
Use the two commitment future tips as releases and the two gate
past tips as deadlines, with one tick of padding on all four legs.
Take the spatial interval \([3,17]\). The null bounds are
\((L_-,L_+)=(-35,-3)\) and \((U_-,U_+)=(-3,1)\).
Every \(x\in[5,15]\), \(v\in[-11/4,-9/4]\), and \(d\in[2,3]\)
gives a feasible decoder with \(t=v-x\). At \(x=10\), for example,
it can run from \(-25/2\) to \(-19/2\).
The full spatial support has at least half a tick of clearance.
The four padded legs have strictly positive extra slack, and
the two measurement diamonds retain the strict null gaps 57 and 1.

The maximum duration is four ticks, attained with \(v=-3\) and
centers in \([5,15]\). Padding equality is allowed in this endpoint
test. If the four legs need strictly positive extra slack,
four ticks is the supremum. Charging the maximum travel distance
of each leg independently would exclude the displayed open region.
For Bob's release through the decoder to Alice's gate, the travel
sum at a shared \(x\in[5,15]\) is \((32-x)+x=32\).
Taking separate maxima would charge \(27+15=42\) using two
different centers.

At each allowed decoder the shared bit is the AND of the two
committed local success flags. It reaches both gates before their
settings, which are freshly drawn on every trial. The finite
record has the same all-flags acceptance mass \(16/25\) and
identity-transport accepted CHSH value \(-14/5\). The replay
checks the strict schedule, the maximum duration, and the
common-bit record law. Physical realization of the assumed
source, controls and support regions in the chapter's folded
geometry remains open.


## Ordered coherent routes with a diagonal control

Use the same committed AND and its accepted Bob marginal \(I_2/2\),
with accepted mass \(p=16/25\) per trial. After Bob's gate keep two
path modes in a phase-stable common return frame. Prepare equal
coherent amplitudes in the modes, or use their equal diagonal
mixture as a control. Fix the signs of spin \(Z\) and path \(X,Y\)
and the analyzer's mode order across both route assignments.
Record a fresh fair \(X/Y\) choice in the scheduled post-return
slot on every attempt, independently of the upstream flags and
route assignment. If no heralded payload returns, record that
basis and the erasure.

Let the three Bloch marks be \(a=(0,0,1), b=(1,0,0)\), and
\(c=(0,3/5,4/5)\). On each directed edge apply the positive
normalized lift of \((1+n_i\cdot n_j,n_i\times n_j)\) in the
convention \(q_0 I-i\boldsymbol q\cdot\boldsymbol\sigma\).
The return routes are \(a\to b\to c\to a\) and
\(a\to c\to b\to a\). Their products are
\[
 U_+=(3I-iZ)/\sqrt{10},\qquad U_-=(3I+iZ)/\sqrt{10}.
\]
For spin \(Z=z\), the ideal measured path moments satisfy
\[
 m_z=\mathbb E[o\mid X,z,\mathrm{accept}]
        +i\,\mathbb E[o\mid Y,z,\mathrm{accept}]
     =(4+3iz)/5 .
\]
The spin-relative phase \(m_-/m_+\) is \((7-24i)/25\).
Exchange the routes between the fixed physical modes to get
\((7+24i)/25\). Both assignments use future-directed paths.

The replay derives the following all-attempt row weights in
denominator 125, conditional on the selected basis. The row order
is \((z+,o+),(z+,o-),(z-,o+),(z-,o-),\mathrm{erasure}\).

| Preparation and assignment | \(X\) weights | \(Y\) weights |
|---|---|---|
| Coherent \(+,-\) | \((36,4,36,4,45)\) | \((32,8,8,32,45)\) |
| Coherent \(-,+\) | \((36,4,36,4,45)\) | \((8,32,32,8,45)\) |
| Diagonal mixture, either assignment | \((20,20,20,20,45)\) | \((20,20,20,20,45)\) |

With basis recorded and chosen fairly, the total variation from
the diagonal control is \(28/125\) for either coherent assignment.
The all-attempt statistic \(zo\,\mathbf 1_{\{Y,\mathrm{accept}\}}\)
has mean \(+24/125\) or \(-24/125\), and zero for the control.

For a shared accepted dilation with route maps \(V_0,V_1\) and
input spin state \(\rho\), the retained spin and path cross block is
\(C=\alpha^*\beta\operatorname{Tr}_E(V_1\rho V_0^\dagger)\).
The equal diagonal control preserves the two diagonal blocks.
Interference requires \(C\ne0\). Orthogonal route tags in the
environment set \(C=0\). A spin-dependent environmental overlap
can reproduce the ideal rows even with identity spin gates.
Inferring the spin transport phase from the rows therefore
requires independent calibration of route coherence, signed
analyzers and the common return frame.

### Phase-invariant comparison with detection erasures

Let \(s=+1\) denote the ordered routes and \(s=-1\) the swapped routes.
Start with the committed mass \(p=16/25\) and spin marginal \(I_2/2\).
Suppose the accepted route map preserves both arm and spin. In sector
\(z\), let \(r_0,r_1\in[0,1]\) be the two arm survival probabilities and
let \(c_{s,z}\) be the complex coherence with \(|c_{s,z}|\le1\).
The unnormalized path state in that sector is
\[
 \frac{p}{4}
 \begin{pmatrix} r_0 & \sqrt{r_0r_1}\,\overline{c_{s,z}}\\
                 \sqrt{r_0r_1}\,c_{s,z}&r_1\end{pmatrix}.
\]
The Born rule for the signed Pauli projectors \((I+oB)/2\) gives the
all-attempt masses conditional on the scheduled basis \(B\),
\[
 P(z,o\mid s,B)=\frac p8(r_0+r_1+2o\sqrt{r_0r_1}\,q_B),\qquad
 q_X=\Re c_{s,z},\quad q_Y=\Im c_{s,z}.
\]
The two outcomes in each sector sum to \(p(r_0+r_1)/4\), so
\(\widehat p_s=(p/4)\sum_{j,z}r_j\). Each basis row includes an
erasure of mass \(1-\widehat p_s\). The model completes herald and route
survival before the fresh basis draw. Detector losses included in
\(r_j\) must admit the same basis- and outcome-independent model.
With fair \(X/Y\), each labelled erasure has joint mass
\((1-\widehat p_s)/2\).

Take the signed outcome in the indicated spin sector and assign zero
to erasures and the other sector. The two expectations per basis cell
give \(M_{s,z}=X_{s,z}+iY_{s,z}=(p/2)\sqrt{r_0r_1}\,c_{s,z}\).
The orientation is
\[
 J_s=-\Im(M_{s,-}\overline{M_{s,+}})
     =Y_{s,+}X_{s,-}-X_{s,+}Y_{s,-}.
\]
If \(c_{s,z}=\lambda_s(4+3isz)/5\), the common phase cancels and
\[
 J_s=s\,\frac{1536}{15625}\,|\lambda_s|^2
         \sqrt{\prod_{j,z}r_j}.
\]
The gain may differ between route assignments. The diagonal control
has \(J_s=0\). The replay reproduces the ideal rows above and tests
unequal losses with \((\widehat p_+,J_+)=(9/20,576/15625)\) and
\((\widehat p_-,J_-)=(13/25,-192/15625)\).
Either basis alone can be spin-even for both assignments under an
unknown common phase. Record both quadratures in each assignment to
verify each sign under this nuisance model.

When gains or survivals depend on the paid history, these determinant
bounds use the moments conditional on that history. Pooling moments
across histories can reverse the sign of \(J_s\) even with a common gain
across spin sectors within each history.

For a calibration bound, assume \(|\lambda_s|\ge\ell>0\) and
\(|c_{s,z}-\lambda_s(4+3isz)/5|\le\varepsilon<3\ell/5\).
After division by \(\lambda_s\), both real parts are positive and
the imaginary parts have signs \(sz\). This gives \(sJ_s>0\) if all
four arm survivals are positive. The union bound for the product of
four numbers in \([0,1]\) gives
\(\prod_{j,z}r_j\ge\max(0,4\widehat p_s/p-3)\).
Thus \(\widehat p_s>12/25\) suffices when only total retention is known.
At equality one arm can be absent. At \(\varepsilon=3\ell/5\) with
\(\lambda_s=\ell=1\), both overlaps can equal \(4/5\) with full retention.
Either boundary can give \(J_s=0\).

Expanding the coherence product gives a signed lower bound
\((24/25)|\lambda_s|^2-2|\lambda_s|\varepsilon-\varepsilon^2\) before
multiplying by \((p/2)^2\sqrt{\prod_{j,z}r_j}\). For
\(\widehat p_s\ge13/25\), \(\ell\ge4/5\), and \(\varepsilon\le1/10\),
the product square root is at least \(1/2\) and the quadratic is
increasing over the allowed gain magnitudes. These conditions give
\(sJ_s\ge8888/390625\).

A deterministic readout perturbation bound uses total variation
\(d\) on each completed basis row. Each signed coordinate changes by
at most \(h=2d\) since its score lies in \([-1,1]\).
Expanding the two products in \(J_s\) bounds its change by
\(h\sum_z(|X_{s,z}|+|Y_{s,z}|)+2h^2\), using the reference row
moments. A strict bound below \(|J_s|\) preserves the sign.

Outcome-dependent detection can fake both signs on the diagonal
control. Keep only \(o=+1\) in \(X\) and only \(zo=s\) in \(Y\).
Each basis retains \(8/25\) and gives the same two sector masses as the
other basis, yet the completed laws give \(J_s=s\,32/625\). Signed
analyzer handedness, detection timing and spin-dependent environmental
overlap require independent calibration to attribute the sign to spin
transport. The replay gives probabilities for the finite instrument model.

### Relative gain calibration

In a fixed assignment write \(m_{s,z}=(4+3isz)/5\) and
\(c_{s,z}=m_{s,z}g_z\). Put \(K=(p/2)^2\sqrt{\prod_{j,z}r_{j,z}}\) and
\(w=g_-\overline{g_+}\). Since
\(m_{s,-}\overline{m_{s,+}}=(7-24is)/25\), the same completed determinant gives
\[
 sJ_s=K\bigl[(24/25)\Re w-s(7/25)\Im w\bigr].
\]
If \(|g_+|\ge\ell>0\) and \(|g_-/g_+-1|\le\delta<24/25\), then
\[
 sJ_s\ge K\ell^2(24/25-\delta).
\]
Indeed, \(w/|g_+|^2=g_-/g_+\), and the functional on the two real
coordinates has unit normal \((24/25,-7s/25)\). Its minimum on the disk
of radius \(\delta\) about \(1\) is \(24/25-\delta\). The same bound holds
if \(|g_--g_+|\le\delta\max(|g_-|,|g_+|)\) with that maximum at least
\(\ell\). Divide by the larger gain and conjugate the ratio when the
larger gain is \(g_-\). Positive survival of all four arms gives a strict
sign. In particular, total retention \(\widehat p_s>12/25\) suffices.

The radius \(24/25\) is sharp even with all four survivals equal to one.
For \(|g_+|=1\), set \(g_-/g_+=1-t(24-7is)/25\). This ratio has modulus
at most one for \(0\le t\le1\), and \(sJ_s/K=24/25-t\). At \(t=24/25\)
the ratio is \((49+168is)/625\), with modulus \(7/25\). The sign reverses
for \(24/25<t\le1\).

For \(\widehat p_s\ge13/25\), the survival product is at least \(1/4\)
and \(K\ge32/625\). With \(|g_+-1|\le1/10\) and \(\delta\le1/4\), this
gives \(sJ_s\ge11502/390625\). If the gains are nominal and the calibration
also allows \(|c_{s,z}-m_{s,z}g_z|\le\varepsilon_z\), expand the coherence
product and subtract
\(K(|g_-|\varepsilon_++|g_+|\varepsilon_-+\varepsilon_-\varepsilon_+)\)
from the nominal bound. A positive remaining margin certifies the sign.

### Fixed-sample test of the calibrated \(Y\) projection

Fix the ordered assignment \(s=+1\) and the cell with \(z=+1\) and
\(B=Y\) before collecting the batch. Score \(T=o\) on a retained shot in
this cell and \(T=0\) on every other paid attempt. Keep the trial ID,
assignment, committed herald flags, return and basis records, the
physical raw \(z,o\) where present, and the basis-labelled erasure
otherwise. The fair basis draw follows herald and survival on every
attempt, including empty returns.

Let \(q=P(|T|=1)\) and \(\mu=E[T]\). The completed law and the fair draw
give \(q=p(r_{0,+}+r_{1,+})/8\le4/25\) and
\(\mu=(p/4)\sqrt{r_{0,+}r_{1,+}}\Im c_{+,+}\). The null is \(\mu\le0\),
which includes the matched diagonal control. For the signal, independently
certify \(|g_+-1|\le1/10\) and \(\widehat p_s\ge13/25\), or certify
\(r_{0,+}r_{1,+}\ge1/4\) directly in place of the total retention bound.
The product bound above implies this sector bound since the other sector's
product is at most one. The absolute anchor gives
\(\Im c_{+,+}\ge3/5-1/10=1/2\), hence \(\mu\ge1/25\).

For \(a=9/8\), the ternary score has
\(E[a^{\pm T}]=1+q/144\pm17\mu/144\). Thus the null upper bound for
\(E[a^T]\) is \(901/900\) and the signal upper bound for \(E[a^{-T}]\)
is \(3587/3600\). Independent stationary attempts suffice. The same
calculation applies when the corresponding bounds hold conditional on
every past record, by iterating conditional expectation. In that case
the fresh draw and the survival and calibration premises also apply
conditionally.

Preregister \(N=3700\) paid attempts in this assignment and report a
positive result when \(S_N=\sum_{i=1}^N T_i\ge74\). Markov's inequality
bounds the false-positive and false-negative probabilities, respectively, by
\[
 (901/900)^{3700}(8/9)^{74}<9981/10^6,\qquad
 (3587/3600)^{3700}(9/8)^{74}<9379/10^6.
\]
On the false-negative event \(S_N<74\), one has \(a^{-S_N}\ge a^{-74}\).
Every herald failure, loss, \(X\) draw and other-spin outcome counts
toward \(N\). Debit calibration and control attempts separately. For an
independent calibration gate with failure probability at most \(\beta\),
add \(\beta\) to the applicable bound on a false call and certify that the
calibration applies to the active routes. A retention point estimate
alone supplies no such certificate.

The test detects the specified \(Y\) projection. For example, a common
gain \(g_+=g_-=(4-3i)/5\) gives zero selected \(Y\) mean with a positive
determinant. The determinant uses both quadratures and both spin sectors
in each assignment. The causal schedule and the exact rational replay
describe the finite model. A physical deployment still requires the
joint source fidelity, causal herald and loss receipts, separate coherent
modes at the crossing, signed analyzer and overlap calibration on the
active gates, and measured data. Source marginals, matched flag
probabilities and completed counts alone cannot establish those premises.
The hosted run covers the merged baseline.
[Baseline experiment #2740](https://github.com/the-omega-institute/trureturing-experiments/pull/2740) ·
[Hosted CodeQL run for the #2740 merge](https://github.com/the-omega-institute/trureturing-experiments/actions/runs/48604409581)

### Capped sparse test of the calibrated \(Y\) projection

Use the same preregistered ordered assignment \(s=+1\) and cell
\((Y,z=+1)\). Retain each paid attempt's ID, assignment, committed
same-ID herald flags and timing, return and fresh fair basis, and raw
\((z,o)\) or basis-labelled erasure. Each of the ten raw atoms has the
basis included. At total retention \(R=\widehat p_+=13/25\) the two
erasure atoms each have joint mass \(6/25\). Erasures, \(X\) and the
other spin sector all score zero and consume a paid attempt.

Stop at the first 132 informative attempts (\(|T|=1\)) and report
positive if at least 80 of their signs are positive. If fewer than
132 informative attempts are seen within 1662 paid attempts, report
negative. The null is \(\mu\le0,\ q\le4/25\). Under the signal assume
the same committed source and arm- and spin-preserving,
basis- and outcome-independent survival model, \(R\ge13/25\), and
the absolute anchor \(|g_+-1|\le1/10\) in the signed return frame.
All bounds used below must hold conditional on the previous paid
records and usable calibration information. A stationary independent
batch with valid transferred premises suffices.

Put \(x=r_{0,+}, y=r_{1,+}, v=\sqrt{xy}\). The other two arm
survivals sum to at most two, so \(x+y\ge5/4\). Also
\((1-x)(1-y)\ge0\) gives \(x+y\le1+v^2\), hence \(v\ge1/2\).
The completed raw law gives \(q=2(x+y)/25\ge1/10\).
Since \(m_{+,+}=(4+3i)/5\) has unit modulus, the anchor implies
\(\Im c_{+,+}\ge1/2\). Thus for the conditional sign probability
\(w=P(T=+1\mid |T|=1)\),
\[
 w=\tfrac12+\frac{v\Im c_{+,+}}{x+y}
 \ge\tfrac12+\frac{v}{2(1+v^2)}\ge\tfrac7{10}.
\]
Here \(v/(1+v^2)\) is increasing on \([0,1]\). A direct certificate
of \(xy\ge1/4\) alone still gives \(w\ge7/10\), and AM-GM gives
\(q\ge2/25\). With that rate floor the same count and sign
thresholds give a sufficient cap of 2082. In fact, \(x=y=1/2\)
and \(\Im c_{+,+}=1/2\) give \(q=2/25,\ w=3/4\), whose exact
miss probability exceeds \(1\%\) at 1662.

Write \(U(n,k,p)=P(\operatorname{Bin}(n,p)\ge k)\), with value
one for \(k\le0\) and zero for \(k>n\). With \(n\) paid attempts
left, \(\ell\) informative attempts needed and \(d\) positive signs
needed, consider \(U(n,\ell,q_0)U(\ell,d,w_0)\).
At an informative attempt, larger \(w\) increases its expected continuation.
At \(w=w_0\) the sign average gives \(U(\ell,d,w_0)\) by the
binomial recursion. The resulting informative continuation has
count factor \(U(n-1,\ell-1,q_0)\), at least as large as the
zero-score factor \(U(n-1,\ell,q_0)\). Using the count recursion
and the decision boundaries yields a lower bound on the probability
of a positive call for the floors \((q_0,w_0)=(1/10,7/10)\).
Reversing both inequalities gives an upper bound under the null
ceilings \((4/25,1/2)\). This argument also covers varying
history-conditional rates.
Consequently the false-positive and false-negative bounds are
\[
 U(1662,132,4/25)U(132,80,1/2)<9216/10^6,\qquad
 1-U(1662,132,1/10)U(132,80,7/10)<9959/10^6 .
\]
Each paid attempt contributes conditional expected informative count
at least \(1/10\) under the signal, and the observed count at stop
is at most 132. Thus the expected number of paid attempts is at most
1320. Full-survival diagonal control attains the null bound under
independent trials. The stationary anchor-edge fixture with gain
\((47-4i)/50\) and survivals \((1/4,1,1,1)\) has raw score law
\((P(T=+1),P(T=-1),P(T=0))=(7/100,3/100,9/10)\) and
attains the signal bound. At 1661 its miss exceeds \(1\%\), proving
minimality for the fixed count and sign thresholds.

A nominal anchor radius \(a\) and an effective coherence residual
\(\varepsilon\) suffice when \(a+\varepsilon\le1/10\).
Relative gain agreement allows a common phase that makes the selected
\(Y\) mean zero. Matching retention and even matching spin totals
across bases can still allow outcome-dependent loss to spoof the
sparse score, as the replay shows. Physical use requires independent
source, signed phase-reference and loss controls with transfer to the
active instrument. If a bad transfer or calibration no-call counted
as a miss has probability at most \(\eta\), the total miss is at most
\(\eta+(1-\eta)b\) for the conditional miss bound \(b\). The 1662 rule
leaves between 42 and 43 parts per million for \(\eta\) in this bound.
Calibration and control attempts have separate costs.

#### A hard-cap lower bound for all rules on these records

Any randomized rule with both errors at most \(1/100\) on the registered
sparse-test classes needs at least 1282 active paid attempts in its
deterministic cap. Fix the transferred calibration information in common
under the two hypotheses. Take independent copies of the anchor-edge signal
above. For the null use the same source, survivals and coherences except set
\(\Im c_{+,+}=0\), which gives \(\mu=0\) and \(q=1/10\).
Every return is heralded, and under either law the herald probability
conditional on either labelled erasure is \((16/25-13/25)/(12/25)=1/4\).
Use the same conditional flag law given herald status and the same timing
and ID schedule. This gives both hypotheses a common conditional metadata
law given the ten-atom record.

The full one-attempt likelihood ratio is \(7/5,3/5,1\) on \(T=+1,-1,0\),
respectively. A rule capped at \(n\) can be simulated on \(n\) attempts by
ignoring records after it stops, including when its stopping and decision
use the full record and private randomization. By Neyman–Pearson the
most powerful test of size \(1/100\) fills the size budget in decreasing
order of likelihood ratio, with a randomized decision at the boundary.
Given \(k\) informative attempts and \(a\) positive signs the ratio is
\(7^a3^{k-a}/5^k\). The replay sums the integer-weighted binomial tails
above or at ratio 2 and sorts the remaining candidates in \([1,2)\).
There is at most one candidate per \(k\), since increasing \(a\) by one
multiplies the ratio by \(7/3\).

The exact optimum power at 1281 is between \(0.989952378374\) and
\(0.989952378375\), below \(99\%\). At 1282 it is between
\(0.990001578991\) and \(0.990001578992\) for this pair. The two-point
calculation and the registered 1662-attempt rule bracket the composite
optimal cap in \([1282,1662]\). Calibration and controls have separate
costs.

Run the [exact replay](replay/folded-singlet-hard-cap.py) with
`python3 -IB experiments/quantum-geometry/replay/folded-singlet-hard-cap.py`.

### Adaptive first-passage test with a cap of 1404

Use the registered sparse-test source, signed return frame, survival,
fair basis draw, score and paid records above. Under the null the
conditional rates satisfy \(q\le4/25\) and \(w\le1/2\) whenever
\(q>0\). Under the signal, same-ID committed herald mass \(p=16/25\),
total retention \(R\ge13/25\) and the transferred absolute anchor give
\(q\ge1/10\) and \(w\ge7/10\). These bounds apply given each past paid
record and usable calibration information. In particular,
\(\Im c_{+,+}\ge3/5-|g_+-1|\ge1/2\). If the anchor is nominal with radius
\(a\) and the effective coherence has residual at most \(\varepsilon\)
relative to \(m_{+,+}g_+\), the same proof uses
\(a+\varepsilon\le1/10\). A common rotation of both gains can satisfy
relative gain agreement and make the selected \(Y\) mean zero.

Before the first active attempt, draw a fair integer from 1 through
200, independently of the usable calibration and active instrument.
Use the permissive threshold table on values 1 through 51 and
the strict table otherwise. The two tables differ only at the 125th
informative sign, where the permissive threshold is 77 and the strict
threshold is 78. Preregister the tables generated by the replay. After
each informative sign, stop and report positive at the first sign count
\(k\) whose positive count reaches the chosen threshold for \(k\).
Process the record at paid attempt 1404 and report negative if there has
been no crossing. Every paid record counts. If the instrument learns the
coin, require the conditional rate bounds for each choice.

To compare with stationary trials, use a fresh uniform per paid
attempt for occupancy and a separate fresh uniform per informative
sign for its direction. The two streams are independent. Each
conditional experiment can generate the rest of its record conditional
on the resulting score. Using the same ordered streams, the iid null
with \((q,w)=(4/25,1/2)\) has at least as many available signs at the
deadline as any registered null. Each shared sign is at least as large
as its actual counterpart. The iid signal with \((q,w)=(1/10,7/10)\)
has at most as many available signs as any registered signal and
each shared sign is at most as large as its actual counterpart.
A first crossing survives extra available signs and increases in
individual signs. This gives both error comparisons conditional on
each coin value, even when the rates vary with the previous records.
Full-survival diagonal control and the anchor-edge signal above
attain the two bounds.

The exact mixed size is in \((9996832089,9996832090)/10^{12}\) and the
exact mixed miss probability is in \((9996971775,9996971776)/10^{12}\).
Both are below \(1\%\). Let \(G\) denote usable calibration and transfer.
Charging each failure as an error gives a bound equal to the
preregistered weighted average of \(\eta_j+(1-\eta_j)b_j\), where
\(\eta_j=P(G^c\mid j)\) and \(b_j\) bounds the error conditional on
\(G\) and table \(j\). If \(P(G^c)\le\eta\) and the table weights
conditional on \(G\) are the preregistered weights, or if
\(\eta_j\le\eta\) for every table, the bound is at most
\(\eta+(1-\eta)b\), where \(b\) is the preregistered average of the
\(b_j\). The common allowable \(\eta\) in this bound lies in
\((3058803,3058804)/10^{12}\). Calibration and controls have separate
costs. The product-only signal with selected survivals \(1/2,1/2\),
other survivals one, and the anchor-edge coherences has \(q=2/25\),
\(w=3/4\), and misses with probability in
\((10946149548,10946149549)/10^{12}\) under this rule.

The cap 1404 is optimal for rules with a fixed paid deadline whose
positive decisions occur on informative arrivals and depend only
on the sign prefix and private randomization. This family also allows
a randomized positive call before sampling and early negative
decisions. Together with the two-point converse, this gives the
preliminary all-rule enclosure \([1282,1404]\).

For the restricted converse, fix common usable information and compare
the two attaining iid laws. Write \(U_j(n,k)\) for the probability of
at least \(k\) informative signs by cap \(n\) under law \(j\), and
\(m_j(k,h)\) for the mass of one ordered sign prefix with \(h\) positives
among \(k\) signs. Stopping there contributes
\(G(k,h)=U_1(n,k)m_1(k,h)-cU_0(n,k)m_0(k,h)\) to power minus \(c\)
times size. The two continuations add because these are unconditional
prefix masses. The exact maximum at a node is the larger of stopping
and summing the two child maxima, starting with zero beyond the cap.
Rejection gives zero and the continuation is nonnegative. At the root
also allow value \(1-c\) for an initial positive call. Linearity covers
randomization, and backward induction applies to every ordered prefix
with the indicated counts. At \(n=1403\) and \(c=1015336/10^6\) the
optimum plus \(c/100\) lies in \((989959712400,989959712401)/10^{12}\),
below \(99\%\).

For any smaller deadline \(n'\), emulate its sign policy at 1403 and
keep a proposed positive at sign \(k\) with probability
\(U_0(n',k)/U_0(1403,k)\). Rejected positives become terminal negatives.
This preserves size and weakly improves power. Indeed, for fixed \(k\)
the signal-to-null likelihood ratio of the time of the \(k\)th arrival
increases with that time because \(q_1<q_0\). Its average through the
deadline under the null arrival law, \(U_1(n,k)/U_0(n,k)\), therefore
increases with \(n\) wherever defined. A call before sampling is
unchanged. At deadline zero power is at most size.

Run the exact [first-passage replay](replay/folded-singlet-first-passage.py)
with `python3 -IB experiments/quantum-geometry/replay/folded-singlet-first-passage.py`.
Add `--thresholds` for the preregistration tables. The exact verification
computes the policy by backward induction and independently weights
the remaining uncrossed sign prefixes by final occupancy to evaluate it.

### Adaptive full-record lower bound of 1289 paid attempts

Keep the calibrated experiment above, including both herald flags, the
precommitted shot schedule, the fair post-survival basis, and signed raw
spin and outcome ports. Condition on usable pre-active calibration and fix
the ordered assignment \(+1\). The paid cap excludes calibration and
control trials. With both conditional errors at most \(1/100\), every
randomized rule requires a deterministic paid cap of at least 1289. The
first-passage rule gives the upper endpoint 1404 before the paid-clock
improvements below.

Use the stationary anchor-edge signal with selected-arm survivals
\((1/4,1)\), selected overlap \((4/5,1/2)\), other-arm survivals
\((1,1)\), and other overlap \((396/625,-1413/2500)\). Its selected gain
\((47-4i)/50\) is at distance \(1/10\) from one and its total
retention is \(13/25\). The null uses 287 admissible actions. An action
\((q,b)\) has selected arms with survival \(25q/4\) and overlap
\((16/25,0)\). The other arms have survival \(25b/8\) and the same
overlap as the signal. Each action obeys the null selected rate bound
\(q\le4/25\) and has zero selected conditional \(Y\) mean. A hidden
classical record of simulated refinement labels can select the next
action. Given any visible history, the resulting null is a mixture of
admissible actions. Its selected rate and mean still obey the null
conditions. The signal law is identical at every such history.

In the order \(Y,+,+\), \(Y,+,-\), returned \(X\) on the selected
spin, heralded erasure, other-spin return, and unheralded erasure,
the signal bin masses are
\[
 (7/100,3/100,1/10,3/25,8/25,9/25).
\]
The null masses are
\[
 (q/2,q/2,q,16/25-2q-b,b,9/25).
\]
On each bin the full-record kernel is shared by signal and null,
including the labelled herald flags and basis, with the common fixed
schedule. The replay verifies this at fine-flag, signed-flag and
flag-bit resolutions. Keeping the two erased bins separate is necessary
because their likelihood ratios can differ.

For the first five bins, refine a null mass \(a\) and signal mass \(d\)
into adjacent exact likelihood ratios \(B^j,B^{j+1}\) bracketing
\(d/a\), with \(B=401/400\). Use nonnegative null masses whose sum is
\(a\) and weighted sum is \(d\). The refinement preserves the original
laws after the added labels are discarded. The ratio on the remaining
bin is one. Fix a policy that maximizes the rounded recurrence at each
remaining time and accumulated ratio exponent, using a fixed tie order.
The policy depends on the refinement labels but is fixed independently
of any tester.

For the two complete refined laws put \(c=128/125\) and
\(D=\sum_x\min(P_1(x),cP_0(x))\). A size-\(1/100\) test has power at most
\(1+c/100-D\), by summing \((P_1-cP_0)_+\) against its rejection
probabilities. The terminal row at exponent \(j\) is a downward-rounded
version of \(\min(1,c/B^j)\). The recurrence takes the maximum over
actions of the previous row averaged against downward-rounded signal
weights. It uses unit \(2^{31}\), zero continuation off the retained
range, and unsigned accumulators bounded by \(2^{62}\). Nonnegative
weights and downward rounding prove by induction that the recurrence
lower bounds the chosen policy's deficit. At cap 1288 this gives
\(D\ge43521554/2147483648\) and hence
\[
 \text{power}\le3321800510243/3355443200000<99/100.
\]
The bound applies to earlier stopping by ignoring the unused records
in a length-1288 sequence. The adaptive feasibility question at cap 1289
remains open.

The [exact replay](replay/folded-singlet-adaptive-converse.py)
requires Python 3.10 or later with assertions enabled and a C++17
compiler named g++.
The driver generates the transition table and executable in a temporary
directory.

~~~sh
python3 -IB experiments/quantum-geometry/replay/folded-singlet-adaptive-converse.py
~~~

### Deterministic paid-clock cap of 1399

Keep the same history-conditional calibration scope. Under the null the
informative rate is at most \(4/25\) and its conditional plus probability
is at most \(1/2\). Under the signal the informative rate is at least
\(1/10\) and at most \(4/25\), and the conditional plus probability is
at least \(7/10\). The bounds apply at each supported live full paid
history, including the original herald flags and signed ports.

Generate the sign-prefix thresholds using the existing optimizer at
horizon 1403 and penalty \(51/50\). Use the first 477 table entries.
The later thresholds make crossing impossible. At an informative
arrival with count \(k\), lower its threshold by one when \(k\) is in
the following table and the current paid time is at least the listed
value.

| Informative count | 103 | 104 | 106 | 108 | 109 | 111 | 113 | 115 | 117 | 120 | 125 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| First paid attempt | 1376 | 1384 | 1372 | 1372 | 1383 | 1372 | 1372 | 1372 | 1360 | 1372 | 1365 |

Stop positive at the first crossing, including on the 1399th paid
attempt. A zero score only advances the paid clock. A history still live
at the deadline stops negative. Late arrival can change the call on a
fixed sign prefix. For example, 36 minus signs and 66 plus signs
followed by another plus at attempt 1376 can cross at count 103. If
that same plus arrives one attempt earlier, the prefix remains live.

The proof uses the convex hull of allowed ternary step laws. In the
order plus, minus, zero, their null vertices with denominator 1000
are \((0,0,1000),(0,160,840),(80,80,840)\). The signal vertices are
\((70,30,900),(100,0,900),(112,48,840),(160,0,840)\). These hulls
follow from the rate and sign intervals by separately affine
interpolation. The completed input law can depend on all prior
records.

At each paid time, a backward calculation bounds the positive-call
probability at every live informative-count and plus-count pair.
Use the maximum over null vertices with upward rounding and the
minimum over signal vertices with downward rounding, in units of
\(10^{-12}\). A crossing has value one and the terminal live values
are zero. Inductively these are valid bounds conditional on any full
history reaching the relevant counts. The rounded root values give
size at most \(9992769348/10^{12}\) and miss at most
\(9994975587/10^{12}\), both strictly below \(1/100\).

This policy gives the intermediate enclosure \([1289,1399]\) with the
full-record converse. If calibration failure is counted as an
error, each hypothesis can allow failure probability at most
\(5024413/990005024413\) while preserving the \(1/100\) guarantee for
this policy.

### Deterministic paid-clock cap of 1395

Use the same finite hop laws, paid score, base threshold table and
crossing convention. The following activation times replace the
1399 table. An unlisted count uses its base threshold throughout.

| Informative count | 103 | 104 | 106 | 108 | 109 | 111 | 113 | 115 | 117 | 120 | 124 | 125 | 129 | 131 | 133 | 134 | 139 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| First paid attempt | 1298 | 1384 | 1372 | 1331 | 1383 | 1340 | 1372 | 1364 | 1360 | 1372 | 1391 | 1365 | 1387 | 1389 | 1392 | 1383 | 1389 |

Process attempt 1395 before the negative deadline. A sequence of 57
plus scores, 1337 zeros and one plus first crosses on that attempt.
The all-zero and all-minus sequences end negative at the deadline.
At count 103, the 36-minus, 67-plus prefix crosses when its last
plus arrives on attempt 1298. With the last plus on attempt 1297
and only zeros afterward, the decision is negative.

The same rounded recurrence gives conditional size at most
\(9999979441/10^{12}\) and miss at most \(9999682792/10^{12}\).
Both bounds are strictly below \(1/100\). Counting calibration failure
as an error gives a common sufficient failure bound
\(20559/990000020559\) for the two hypotheses.

With these activations and a deadline of 1394, the stationary
anchor-edge signal from the full-record converse gives miss at least
\(10063420887/10^{12}>1/100\). For a threshold-crossing rule with a
deadline at most 1394 and pointwise no lower thresholds, a positive call
implies a crossing by that truncation on the same path.

For the registered finite folded signed-\(Y\) experiment, condition on
common usable transferred pre-active calibration and impose the stated
rate bounds at every supported live full paid history. With conditional
size and miss each at most \(1/100\), the minimum deterministic active
paid cap over all full-record rules, including rules with private
randomization, is bounded by \([1289,1395]\) using this policy. The
1395 rule uses no randomization. Calibration and control trials have
separate costs.

The exact replay regenerates the threshold table, checks the original
1399 rule and examples, exercises all 17 paired activation traces at
1395, and evaluates the recurrence for those two caps and the frozen
1394 truncation. It requires Python 3.10 or later with assertions
enabled and a C++17 compiler named g++.

~~~sh
python3 -IB experiments/quantum-geometry/replay/folded-singlet-paid-clock.py
~~~

### Deterministic paid-clock cap of 1394

Keep the registered folded experiment with ordered assignment \(+1\)
and usable transferred pre-active calibration. At each supported live
full paid history the arms are equally and coherently prepared, the
accepted spin marginal is \(I/2\), and the committed same-ID joint
herald mass is \(16/25\). Arm- and spin-preserving survival is basis-
and outcome-independent and precedes the fresh fair \(X/Y\) draw.
The signed score is \(T=o\) on returned \(Y,z=+1\) records and zero
otherwise. Under the null require \(q\le4/25\) and \(E[T]\le0\).
Under the signal require total retention \(R\ge13/25\) and the
absolute anchor \(\lvert g_+-1\rvert\le1/10\) in the signed return
frame. These are conditional premises.

Write \(u=x+y\) for the sum of the two selected-arm survivals. The four
survivals sum to \(25R/4\) and the other two sum to at most two, so
\(5/4\le u\le2\). The Born law, including the fair basis draw, gives
\[
 q=P(|T|=1)=\frac{2u}{25},\qquad
 p_+=P(T=+1)=\frac{u+2\sqrt{xy}\,\Im c_{+,+}}{25}.
\]
Here \(c_{+,+}=(4+3i)g_+/5\), so \(\Im c_{+,+}\ge1/2\).
The survivals satisfy \(xy\ge u-1\). Also
\(\sqrt{u-1}\ge(2u-1)/3\) because both sides are nonnegative and
\(9(u-1)-(2u-1)^2=(4u-5)(2-u)\ge0\). It follows that
\[
 \frac{5u-1}{75}\le p_+\le q.
\]
Both bounds are affine in \(u\). Interpolating between the endpoints of
each bound and then between the two bounds gives the signal hull with
vertices \((70,30,900),(100,0,900),(120,40,840),(160,0,840)\), in
plus, minus, zero order and with denominator 1000. The two lower
vertices occur at selected survivals \((1/4,1)\) and \((1,1)\) with
the anchor-edge overlaps and full survival in the other sector.

Use the same base threshold table and replace the 1395 activation
times at counts 124 and 125 with 1385 and 1369. Add activation at count
118 on attempt 1386 and at count 136 on attempt 1388. Each gate lowers
its threshold by one starting on its activation attempt. Check for
crossing only on an informative arrival, including attempt 1394.
A history still live after that attempt stops negative.

The same outward-rounded recurrence with the coupled hull gives
conditional size at most \(9999485100/10^{12}\) and miss at most
\(9997451045/10^{12}\). The continuation bounds hold at every
supported full history by conditional expectation, with extrema over
vertices of its allowed law. Both errors are strictly below \(1/100\).
Charging every calibration failure as an error gives the common
sufficient failure allowance \(5149/9900005149\).

At count 118 the new rule crosses after 45 minuses, 72 pluses, 1268
zeros and one plus on attempt 1386. With zeros afterward, the frozen
1395 rule truncated at 1394 calls this record negative. The stationary
miss bound above still applies to that truncation.

The minimum deterministic active paid cap for the registered full-record
experiment, allowing private randomization, lies in \([1289,1394]\).
The 1394 policy is deterministic. Calibration and control costs are
separate. The paid-clock replay checks both conditional errors, the
coupled Born endpoints, all 19 paired activation traces, and the
inclusive deadline.

### R97 public charged no-call at the calibrated allowance

At the calibrated allowance \(a_*=3058803/10^{12}\), the minimum
deterministic active paid cap for the public charged no-call model,
allowing privately randomized rules, lies in **[1290,1394]**. The
original good-transfer problem with two conditional error budgets of
\(1/100\) has enclosure **[1289,1394]** and feasibility at **1289 is open**.
The common allowance \(a_*\) is the rational value taken from the
previous cap-1404 calibration guarantee.

#### Registration and retained observations

Use the original ordered assignment \(+1\), common precommitted shot
schedule, and signed return frame. Before any active attempt report
whether the transferred calibration is usable, \(G\), and retain any
public calibration label \(J\). Under hypothesis \(h=0,1\), assume
\(\eta_h=P_h(G^c)\le a_*\). On \(G^c\) issue a forced public no-call,
with unit loss under each hypothesis. On \(G\) the decisions are
positive or negative. The two unconditional losses are
\[
  \alpha=P_0(G^c)+P_0(G,\text{positive}),\qquad
  \beta=P_1(G^c)+P_1(G,\text{negative}).
\]
Require each to be at most \(1/100\). Count every active attempt on
\(G\), including herald failure and survival erasure. Calibration and
controls are costed separately.

On \(G\) a paid record consists of the trial ID and assignment, both
committed flags with their timing, the basis even on erasure, the
return bit, and the signed raw spin \(z\) and outcome \(o\) when
returned. Given \(G\), every supported live history of these full paid
records, including its public calibration information \(J\), has a
committed same-ID joint herald mass of \(16/25\), accepted spin marginal
\(I/2\), and equal coherent arms. Arm- and spin-preserving survival is
basis- and outcome-independent and precedes a fresh fair \(X/Y\)
draw. The original score map has \(T=o\) on returned \(Y,z=+1\)
records and \(T=0\) elsewhere. The null requires \(q=P(|T|=1)\le4/25\)
and \(E[T]\le0\). The signal requires \(R\ge13/25\) and
\(\lvert g_+-1\rvert\le1/10\) with \(c_{+,+}=(4+3i)g_+/5\).
These are premises at each supported live good history. The class
contains the causal good-law pair below with a common fixed public
label and \(\eta_0=\eta_1=a_*\). The transfer and the per-hypothesis
failure allowance are premises of the registered model.

For a fixed public label \(j\), write \(P_h^j(x)\) for the conditional
good law of the complete paid record \(x\) and \(w_h(j)=P_h(G,J=j)\).
The unconditional good mass at \((j,x)\) is \(w_h(j)P_h^j(x)\). Thus
on \(G\) the observation and paid-kernel premises are those of the
good-transfer problem, with \(j\) available to the decision rule.
Every bound uniform in good histories and public labels also holds
after averaging over the good labels. For a common failure rate \(a\),
the unconditional budget on each side is equivalent to the
conditional target \((1/100-a)/(1-a)\), which equals
\(9996941197/999996941197\) at \(a=a_*\).

#### The 1289-attempt converse uses the full paid record

For a null parameter \(q\) and signal parameter \(s\), use the six paid
bins \(Y,+,+\), \(Y,+,-\), selected \(X\) return, heralded erasure,
other-spin return, and unheralded erasure. In this order the two
probability vectors are
\[
\begin{aligned}
 \mu_0&=(q/2,q/2,q,16/25-2q-b,b,9/25),\\
 \mu_1&=(5s/6-1/75,s/6+1/75,s,3/25,13/25-2s,9/25),\\
 b&=\min\{8/25,(13/25-2s)(16/25-2q)/(16/25-2s)\}.
\end{aligned}
\]
The null uses balanced survivals within each spin sector and zero
selected \(Y\) bias, matching the signal's selected \(X\) and
other-spin conditional output laws. The signal mixes the endpoint
survivals \(((1/4,1),(1,1))\) and
\(((1,1),(5/8,5/8))\) in selected/other spin order, with high-endpoint
weight \((s-1/10)/(3/50)\). Both have retention \(13/25\), selected
overlap \(4/5+i/2\), selected gain \(47/50-2i/25\), and other-spin
overlap \(396/625-1413i/2500\). The gain has distance exactly
\(1/10\) from one. A uniform guarantee for fixed private seeds also
holds after averaging over the private coins used for the endpoints
and tags by the instrument.

The registered null grid is \(q=i/20000\) for \(1200\le i\le3100\).
The signal grid is \(s=j/100000\) for
\(j\in\{10000,10001,10003,10007,10015,10030,10060,10120,10250,10750,16000\}\).
For each of the 20,911 grid actions, the lower replay checks an
explicit common conditional kernel from a bin to the 64 fine atoms
of the paid record. It uses the two fine herald labels, the basis and
the return data. The common ID, assignment and timing from the
precommitted schedule can be adjoined to those atoms. For each atom
\(x\) in bin \(i\), the check is
\(P_0(x)\mu_1(i)=P_1(x)\mu_0(i)\).
Thus the raw flags, erasure basis, and returned \(X\) and other-spin
outputs are available even to a full-record tester. The two erasure
bins have their own paid masses, and the three-valued score projection
merges them with the other zero-score bins only for the upper policy.

In each bin, split the null-to-signal likelihood ratio into adjacent
powers of \(1001/1000\) by adding a private tag. The split preserves
both paid marginals. Future actions depend causally on the tags and
paid history, with the policy fixed before the decision rule is
chosen. For accumulated null-to-signal likelihood \(B^e\) with
\(B=1001/1000\), the terminal value under the signal law is
\(\min(1,CB^e)\). The integer recurrence, scaled by \(2^{32}-1\), uses
downward-rounded signal weights, downward-rounded terminal weighted
overlap, and zero continuation outside the retained exponent range.
At each state it selects an actual admissible action from the ones
evaluated. Exact maximization over all actions is unnecessary for a
lower enclosure. Marginalizing the tags can only increase overlap
because the sum of the minima is at most the minimum of the summed
masses. Padding with the prescribed further paid observations covers
earlier stopping.

Set \(C=1026072070023/10^{12}\). For any randomized good-branch rule
with positive-call probability \(r(x)\), the good weighted loss at
\(x\) is
\(C P_0(x)r(x)+P_1(x)(1-r(x))\ge\min(C P_0(x),P_1(x))\).
With several public labels the same bound uses the weighted good
masses \(w_h(j)P_h^j(x)\) on each \((j,x)\).
The replay certifies a cap-1289 good-branch weighted overlap of at
least \(L=87002789/4294967295\). For the fixed-label witness with equal
failure masses \(a_*\), the forced loss contributes exactly
\((1+C)a_*\), and the good contribution is at least \((1-a_*)L\).
Consequently
\[
 (1-a_*)L+(1+C)a_*-\frac{1+C}{100}
 =\frac{2001506686264904808109890271}
 {858993459000000000000000000000000}>0.
\]
All caps through 1289 are excluded in the charged model. At zero
charge the good overlap enclosure \(L\) lies below \((1+C)/100\).
The original full-record converse excludes caps through 1288 at its
original conditional budgets.

#### The 1394-attempt policy uses a projection of the paid record

On \(G\), apply the preceding paid-clock rule to the score \(T\) with
the same \(477\)-entry base threshold table from the horizon-1403
optimizer at penalty \(51/50\). Starting from the registered
cap-1394 activation map, replace these five activation attempts.

| Informative count | 103 | 104 | 106 | 111 | 118 |
|---|---:|---:|---:|---:|---:|
| First attempt with lowered threshold | 1338 | 1376 | 1364 | 1344 | 1385 |

For each informative arrival, increment the sign count and the plus
count as appropriate. Call positive if the plus count reaches the
threshold for that sign count, lowered by one from its activation
attempt onward. Process attempt 1394, including a possible crossing,
and call negative if still live. A zero advances the paid clock.

The null score hull has vertices \((0,0,1000),(0,160,840),(80,80,840)\).
For selected survivals \(x,y\) and \(u=x+y\), the retained Born law
on \(G\) gives \(5/4\le u\le2\), \(q=2u/25\), and
\(p_+=(u+2\sqrt{xy}\,\Im c_{+,+})/25\). The anchor gives
\(\Im c_{+,+}\ge1/2\), and \((1-x)(1-y)\ge0\) gives \(xy\ge u-1\).
Since \(9(u-1)-(2u-1)^2=(4u-5)(2-u)\ge0\), the affine bounds are
\((5u-1)/75\le p_+\le q\). They give the signal hull with vertices
\((70,30,900),(100,0,900),(120,40,840),(160,0,840)\).
Both lists are in
plus, minus, zero order with denominator 1000. The same score map
applies to every full paid history. Conditional expectation at
each such history bounds its continuation by the vertex extrema,
even if its next paid kernel depends on the full record and on \(J\).
The backward replay uses paid time, informative count and plus count.
It maximizes and rounds up for null positive-call probability, and
minimizes and rounds down for signal positive-call probability, in
units of \(10^{-12}\). Crossing has value one and live terminal states
have value zero.

The conditional size and miss are at most \(9996588590/10^{12}\) and
\(9995031251/10^{12}\). For either conditional bound \(b_h\), the
unconditional error is at most
\(\eta_h+(1-\eta_h)b_h\le a_*+(1-a_*)b_h\), using only the marginal
failure bound on that side. The respective unconditional bounds are
\[
 \frac{999961681540483114223}{10^{23}},\qquad
 \frac{9998059481168424347447}{10^{24}}.
\]
Each is strictly below \(1/100\). The same lower and upper
certificates give the charged enclosure for a common allowance in
\[
 \left(\frac{326875612346979557}{172298209781234697955700},\
       \frac{341141}{99000341141}\right].
\]
The lower endpoint comes from strict positivity of the weighted
gap for the equal-failure witness, and the upper endpoint comes from
the larger conditional error bound. The exact minimum inside the
charged enclosure is open.

Run the [full-record overlap replay](replay/folded-singlet-charged-overlap.py)
and [paid-clock policy replay](replay/folded-singlet-charged-clock.py)
from the experiments checkout with Python
3.10 or later, assertions enabled, and a C++17 `g++` compiler.

~~~sh
python3 -IB experiments/quantum-geometry/replay/folded-singlet-charged-overlap.py
python3 -IB experiments/quantum-geometry/replay/folded-singlet-charged-clock.py
~~~

### Public charged no-call at the larger allowance

At \(a=809539/13750809539\), the minimum hard cap on active paid
attempts is **1292** with private controller randomness in the
registered class admitting the equal-failure full-record pair below.
The three registrations have different budgets.

| Registration | Minimum active paid cap | Open endpoint |
|---|---|---|
| Good-transfer branch with both errors conditional on \(G\) at most \(1/100\) | \([1289,1394]\) | 1289 |
| Public charged no-call at \(a_*=3058803/10^{12}\) (#2914) | \([1290,1394]\) | 1290 |
| Public charged no-call at \(a=809539/13750809539\) | Deterministic \([1292,1294]\), private randomness \(1292\) | Exact deterministic minimum |

Use the registration above with the larger allowance in the marginal
premise \(P_h(G^c)\le a\) for each hypothesis. The public calibration
flag \(G\) and any public label \(J\) precede the active phase. On
\(G^c\), a forced no-call incurs unit loss on both sides. On \(G\), the
tester makes a binary decision. Each unconditional loss is bounded
by \(1/100\). Calibration and control costs are separate from the active
cap. Every active attempt counts, including unheralded and heralded
erasures. The tester retains trial ID, ordered assignment \(+1\), both
committed flags and their timing, basis even on erasure, return status,
and signed \(z,o\) on return.

At each supported live full history given \(G,J\), use the common
precommitted schedule and signed return frame above, same-ID committed
joint herald mass \(16/25\), accepted spin marginal \(I/2\), and equal
coherent arms. Arm- and spin-preserving survival is basis- and
outcome-independent and precedes a fresh fair \(X/Y\) draw. The score
is \(T=o\) on returned \(Y,z=+1\) records and zero otherwise. The null
requires \(P(|T|=1)\le4/25\) and \(E[T]\le0\). The signal requires
\(R\ge13/25\) and \(\lvert g_+-1\rvert\le1/10\) with
\(c_{+,+}=(4+3i)g_+/5\). At common failure probability \(a\), the
effective conditional target is
\((1/100-a)/(1-a)=1242714149/125000000000\).

The allowance is a mathematical upper bound on the pre-active
failure probability \(\eta_h=P_h(G^c)\) for each hypothesis. It is
separate from erasures within the active phase. The upper policy
applies throughout \(0\le\eta_h\le a\), allowing different failure
probabilities under the two hypotheses. The lower certificate uses
admission of the replayed pair at \(\eta_0=\eta_1=a\). In the
finite-dimensional source-and-instrument model a selectable pre-active
two-port transfer realizes this common failure rate. It sends the
occupied calibration reference to the receiver and an orthogonal loss
port with amplitudes \(\sqrt{1-a}\) and \(\sqrt a\), acting as the
identity on the internal state. The receiver-occupancy effects are
\((1-a)I\) and \(aI\). Success therefore preserves each normalized
full good law, even with a retained reference. The send at \(x=16\)
during \([-160,-159]\) and the public occupancy read at \(x=10\)
during \([-150,-149]\) precede the first active source at \(x=16\)
during \([-97,-96]\), with timelike slacks \(3\) and \(46\) in the
schedule below. An already specified apparatus requires its own
pre-active state and failure effect or an equivalent calibration
measurement. Attainment in the chapter's folded substrate remains open.

#### Cap 1291 is excluded

Assume the class admits the replayed full-record causal pair with a
common fixed public label \(J\) and equal pre-active failure masses
\(a\). The replay reuses the 20,911 actions on six paid bins, the
common conditional lift to all 64 fine atoms, and the likelihood
recurrence above with one extra paid layer. The private instrument
tags preserve the paid marginals and may determine later instrument
actions. Marginalizing the tags can only increase overlap. Padding to
1291 paid attempts handles early stopping. For any tester with
conditional positive-call probability \(r(x)\) on paid record \(x\),
including a tester using private coins, the weighted loss density is
\(C P_0(x)r(x)+P_1(x)(1-r(x))\ge\min(CP_0(x),P_1(x))\).

At \(C=1025047023/10^9\), the replay gives overlap at least
\(L=86540024/(2^{32}-1)\). The charged weighted loss is at least
\((1-a)L+(1+C)a\), which exceeds \((1+C)/100\) for
\(a>8701666924422557/172219414212442255700\). The exact excess at the
registered allowance is \(19763367812575802374751077/
1181185544995580540100000000000\).

#### R106 attains deterministic cap 1309

On \(G\), project each of the first 1304 paid attempts to one of six
bins in this order. A selected return means \(z=+1\).

1. Selected \(Y\) return with \(o=+1\)
2. Selected \(Y\) return with \(o=-1\)
3. Selected \(X\) return
4. Joint-herald erasure
5. Other-spin return
6. Nonjoint-herald erasure

At any supported full history given \(G,J\), let \(q\) be the selected
return mass in either basis, \(p\) the first bin's mass, and \(b\) the
other-spin return mass. The fresh basis draw equates the selected
return masses in \(X\) and \(Y\), and the six-bin law is
\[
 (p,\,q-p,\,q,\,16/25-2q-b,\,b,\,9/25).
\]
Under the null, \(0\le q\le4/25\), \(0\le p\le q/2\), and
\(0\le b\le8/25\). Under the signal,
\[
 1/10\le q\le4/25,\qquad
 5q/6-1/75\le p\le q,\qquad
 13/25-2q\le b\le8/25.
\]
Indeed, if the selected arm survivals are \(x,y\) with \(u=x+y\),
then \(q=2u/25\). The other-spin mass is at most \(8/25\), so the
retention floor forces \(u\ge5/4\). The gain disk gives
\(\operatorname{Im}c_{+,+}\ge1/2\). By the Born law and
\(xy\ge u-1\),
\[
 p\ge\frac{u+\sqrt{u-1}}{25}\ge\frac{5u-1}{75}
   =5q/6-1/75 .
\]
The second inequality follows from
\(9(u-1)-(2u-1)^2=(4u-5)(2-u)\ge0\).
For either hypothesis, take the endpoints of \(q\) and the endpoints
of the affine \(p,b\) intervals there. Interpolating in \(q,p,b\)
gives the convex hull of the six distinct resulting laws, represented
by integer weights of denominator 1000 in the native replay.

The policy starts at state \(j=164\) on a grid \(0\le j\le N=16500\).
For each state and number of remaining core attempts, it assigns the
six children
\[
 C=(j+d+h-r,\ j-d+h-r,\ j-h-r,\ j-r,\ j+r,\ j).
\]
The replay searches integer directions \((d,h,r)=(km,lm,fm)\) with
\(m\ge0\), \(l=-2,\ldots,2\), \(f=0,1,2\), and \(k=16\) except
\(k=1\) when \(l=f=0\). It keeps the first admissible action attaining
the smallest evaluated worst signal continuation, starting with the
identity action. Every child lies on the grid. Under any null law the
conditional expected child is \(j+d(2p-q)+r(2b-16/25)\le j\).

After the core, pay for five further attempts and keep their basis
bits, including on erasures. Read \(X=0,Y=1\) in arrival order as a
five-bit integer \(K\), with the first bit most significant.
Freshness at every full history makes \(K\) uniform on
\(\{0,\ldots,31\}\) conditional on the core history. Call positive
exactly when \(K<\lfloor32j/N\rfloor\). The terminal probability of
a positive call is at most \(j/N\), and the null expected-child
bound propagates it through the core.

For the miss bound, set \(U=10^{12}\) and initialize
\(V_0(j)=\lceil U(1-\lfloor32j/N\rfloor/32)\rceil\).
For the chosen children at layer \(t\), set
\[
 V_t(j)=\left\lceil\max_{v}\sum_i v_i V_{t-1}(C_i)/1000\right\rceil ,
\]
where \(v\) runs over the six signal weight vectors. The native
replay checks the chosen action against every null vertex and
recomputes the maximum over the signal vertices before rounding
up. Each recursion bound holds at every supported full history
given \(G,J\), so the policy permits adaptive instruments. The
policy is determined by the recorded bins and the five paid basis
bits. [Native six-bin replay](replay/folded-singlet-charged-budget.cpp)

At the root, the conditional size and miss are at most \(41/4125\)
and \(9921067383/10^{12}\), respectively. Averaging over the good
public labels and charging each hypothesis by its own marginal
failure bound gives \(a+(1-a)b_h\) for conditional bound \(b_h\).
The resulting size and miss bounds are
\[
 \frac{412428617}{41252428617},\qquad
 \frac{109779372413}{11000647631200}.
\]
Both are strictly below \(1/100\). The upper policy supports
allowances through \(1/16336\), inclusive. With the cap-1291
converse, the deterministic interval \([1292,1309]\) holds for
\[
 \frac{8701666924422557}{172219414212442255700}<a\le\frac{1}{16336}
\]
when the class admits the equal-failure witness at the allowance in
question. Attainment of cap 1292 by a deterministic rule remains open.

#### R108 attains the private cap 1292

On \(G\), use the six bins and full-history hulls above for exactly
1292 paid attempts. Every erasure consumes a slot. Start with budget
\(j_0=\lfloor 2^{30}(1/100-a)/(1-a)\rfloor=10674833\) in units of
\(1/B\), where \(B=2^{30}\). The symmetric grid has unit spacing
below \(2^9\) and spacing \(2^{e-8}\) on the lower-half intervals
\([2^e,2^{e+1}]\) for \(e=9,\ldots,28\). Include the midpoint and
reflect the lower half to cover \([0,B]\). This gives 11265 nodes.

At remaining count \(t\) and grid node \(j\), the fixed computed
action uses integers \(d,h,r,k\) with \(d,r\ge0\). With \(A=j+9k\),
the child budgets in bin order are
\[
 (A+d+h-r,\ A-d+h-r,\ A-h-r,\ A-r,\ A+r,\ j-16k).
\]
The children lie in \([0,B]\). The common joint and nonjoint masses
cancel the shifts involving \(k\) since \(640\cdot9=360\cdot16\).
The expected null child is \(j+d(2p-q)+r(2b-16/25)\le j\).

For a child \(x\) between consecutive nodes \(\ell<u\), let \(I_x\)
allocate fractions \((u-x)/(u-\ell)\) and \((x-\ell)/(u-\ell)\)
to the two nodes. At a node, \(I_x\) assigns all mass to that node.
Use the same notation \(I_x f\) for the weighted average of a function
on the nodes. Initialize the controller's probability vector with
\(I_{j_0}\). When bin \(i\) arrives at count \(t\), apply \(I_{c_i(t,j)}\)
to the mass at every node \(j\) and add the incoming masses. The whole
vector is a deterministic function of the observed history. The
interpolation preserves the mean budget.

After the final record, call positive with probability equal to the
vector's mean budget divided by \(B\). This uses one fresh private
draw, independent of the completed record and the instrument, with
zero additional paid attempts. Each interpolation has dyadic
denominator dividing \(2^{20}\), so the final probability has
denominator dividing \(2^{30+20(1292+1)}=2^{25890}\). A uniform
25890-bit integer compared with the scaled threshold implements
the terminal draw exactly. On \(G^c\) the policy makes the forced
no-call and uses zero active attempts.

The native replay computes the actions in order of increasing \(t\),
then increasing \(j\), using only integer arithmetic. It starts each
choice at the identity action. It tries the action from the preceding
layer at the same node, the scaled action already selected at the
left neighbor, and a pure signed-score offset. At each of up to
13 successively finer step sizes, it evaluates the offsets in the
fixed order in the source and keeps the first at ties. The actions
can be streamed from the compiled replay with \(\texttt{--actions}\).
Each line gives \(t,j\) followed by the six child budgets in bin
order. Retain these by layer and use them in decreasing \(t\) during
the paid run. The replay itself needs two value layers and one action
row. [Native fixed policy and verifier](replay/folded-singlet-charged-private-1292.cpp)

Set \(U=10^{12}\), \(V_0(j)=\lceil U(1-j/B)\rceil\), and
\[
 V_t(j)=\left\lceil
     \frac{\max_v\sum_i v_i\lceil I_{c_i(t,j)} V_{t-1}\rceil}{1000}
     \right\rceil ,
\]
where \(v\) ranges over the six signal weight vectors. At all
14554380 node-layer pairs, the verifier checks the six child ranges
and the null inequalities at all six vertices. It independently
locates the interpolation cells by binary search, rounds their
continuations upward, and computes the signal maximum by direct
weighted sums. The root miss bound is \(\lceil I_{j_0}V_{1292}\rceil/U\).

At every supported full history given \(G,J\), the law of the next
bin applies to the entire deterministic vector. The null mean-budget
bound and the signal \(V_t/U\) bound therefore propagate by weighting
each node's bound with its current mass. The same policy works for
all admissible causal instruments, including ones using the full
history, private instrument tags, and knowledge of the policy.
The risk averages over the single independent terminal draw and the
instrument's law, then over the good public labels.

The conditional size and miss upper bounds are \(10674833/1073741824\)
and \(4962793511/500000000000\). Applying \(\eta_h+(1-\eta_h)b_h\)
to the conditional bound \(b_h\) on each side gives charged upper
bounds \(1153501481503587/115350150905331712\) and
\(54914544221/5500323815600\) at the registered allowance. Both are
strictly below \(1/100\). The expected active paid count under
hypothesis \(h\) is \(1292(1-\eta_h)\), in
\([17765000000000/13750809539,1292]\). With the admitted cap-1291
converse, the registered minimum with private randomness is 1292.

#### A record-deterministic cap of 1294

At every supported full good history, refine each of the joint
erasure, other-spin return and nonjoint erasure bins by its recorded
basis. Each such bin's mass is fixed before the fresh fair basis
draw. The other-spin return mass sums over the signed outcome. Thus
the last three bins each split into two equiprobable sub-bins.
The first three stay single. A causal instrument may see everything
in the current record before choosing its next conditional law.

For \(t\) attempts left and budget node \(j\), store one grid child
for each single bin and one \(X/Y\) child pair for each refined bin.
For a child statistic \(f\), write \(S_i(f)\) for twice the child value
on a single bin, or the sum of the \(X/Y\) values on a refined bin.
The local action must satisfy
\[
 \max_{v\in\mathcal V_0}\sum_i v_i S_i(j)\le2000j .
\]
Here \(\mathcal V_0,\mathcal V_1\) are the six null and six signal
vertices of the registered hulls, with integer bin weights of
denominator \(1000\). The rounded-up signal miss bound is
\[
 M_t(j)=\left\lceil
 \frac{\max_{v\in\mathcal V_1}\sum_i v_i S_i(M_{t-1})}{2000}
 \right\rceil .
\]
The replay also propagates a rounded-up null positive bound using
\(\mathcal V_0\) and the same selected action. At zero attempts the
terminal output is positive exactly at the largest budget node.
Each child bound applies to all later histories. Averaging two such
bounds within the current bin is valid because its current rate
precedes the fair draw.

For two attempts left the search includes deterministic short
policies built from all \(512\) acceptance masks for the nine
terminal outcomes. A dominated child mask or child pair can be
replaced because the vertex weights are nonnegative. The replay
checks every selected short policy by direct expansion of the
vertex sums. With up to four attempts left it can also use the
joint-herald and basis projection of the remaining trials. Its
conditional one-record weights are \((16,16,9,9)/50\) under either
hypothesis at every full history, so its word weights are exact
products. Subset sums give the largest attainable positive mass
within the current budget. Choosing the first subset of that mass
in a fixed word order makes the terminal rule deterministic.
Every continuation uses an actual grid node.

Use the native replay's dyadic grid of \(21{,}505\) nodes and budget
denominator \(2^{30}\). At the verified root label \(10{,}665{,}984\)
the good size and miss bounds are respectively
\(9933257669/10^{12}\) and \(9929320990/10^{12}\). Applying the
registered pre-active charge gives
\(109913465559/11000647631200\) and \(10987016209/1100064763120\),
each strictly below \(1/100\). The policy uses exactly \(1294\) paid
attempts on \(G\) and zero on a forced no-call.

#### Selective deterministic converses at caps 1292 and 1293

Fix a common admitted public label \(J\), a precommitted schedule, the
signed frame and assignment \(+1\). Use the selectable registered model
at \(a=809539/13750809539\). Admit the common R112 pre-active transfer
with success effect \((1-a)I\), failure probability \(a\) under either
hypothesis and a forced unit-loss public no-call at zero paid cost.
On success the tester gives a binary decision. Each active attempt
costs one, including erasures.

At every supported full good history the same-ID herald has probability
\(16/25\), the accepted spin marginal is \(I/2\), and the input arms are
equal and coherent. Arm- and spin-preserving survival is committed
before a fresh conditional fair \(X/Y\) draw. The record includes this
basis on erasure. The null obeys \(q=P(|T|=1)\le4/25\) and
\(2p-q=E[T]\le0\), with \(p=P(T=1)\). On signal the total return is
at least \(13/25\) and the selected coherence is \(c=(4+3i)g/5\)
with \(|g-1|\le1/10\). The witness uses the fresh fine-flag mass
matrix \((8,8,2,2)^\mathsf{T}(8,8,2,2)/400\).

A raw atom has coordinates \((i,j,B,z,o)\) for two fine flags, basis,
spin and signed outcome. In the 64-atom raw alphabet a projection of
\(m\) pairs identifies only \((i,j,Y,+1,-1)\) with \((i,j,Y,0,0)\)
in the first \(m\) cells of \((0,0),(0,1),(1,0)\), keeping the
merged labels distinct. One pair is the R116 projection. The nine
symbols are selected \(Y+\), selected \(Y-\), selected \(X\) summed
over signs, joint erasure split by basis, other-spin return split by
basis and summed over signs, and nonjoint erasure split by basis.
It distinguishes the two atoms in every projected pair.

For every controller deterministic given \(J\) and the entire retained
history in one of the following schedules, there exist an admissible
null law and an admissible signal law for which at least one charged
error exceeds \(1/100\). The tester can use the listed observations or
any deterministic coarsening of them. Padding and ignoring unused slots
covers earlier stopping. The instruments may depend on the fixed tester
and adapt to the complete prior raw history. The tester's active
observations are the retained records and fixed public information.

| Cap | Fully raw slots | Projected slots | Remaining slots | Weighted good-error lower numerator over \(U\) |
|---|---|---|---|---:|
| 1292 | 1–1291 | | 1292 nine symbols | 5670757493346 |
| 1293 | 1–1280 | 1281–1291 one pair each | 1292–1293 refined nine symbols as below | 5666839076256 |
| 1293 | 1–1268 and 1291–1293 | 1269–1290 one pair each | | 5667433430059 |
| 1293 | 1–1280 and 1292–1293 | 1281–1290 two pairs each, 1291 three pairs | | 5667661983473 |

For the refined suffix, read the nine symbols at each slot. At 1292
also read the complete raw atom on a nonjoint erasure. At 1293 also
read it if both suffix observations are nonjoint erasures.

This refinement contains the original R118 cap-1293 observation
schedule at the same bound. The schedule with three fully raw final
records strictly contains the deterministic R117 schedule, which
projected one pair at each of 1269–1293. R117's randomized result
has its own scope. The three cap-1293 schedules in the table are
pairwise incomparable. The three-raw schedule trades raw distinctions
at 1269–1280 for distinctions at 1291 and later. The two-raw schedule
loses extra distinctions at 1281–1290 and restores suffix distinctions
relative to the refined nine-symbol schedule.

##### Attained suffix laws and support

The returned mass conditional on a joint cell for spin \(z\), basis
\(B\) and sign \(s\) is
\((r_0+r_1+2s\sqrt{r_0r_1}\,c_{z,B})/16\), where \(c_{z,B}\) is
the corresponding real or imaginary component. Each joint cell has
mass \(4/25\). The joint erasure mass is equal across its eight
atoms, and the nonjoint law is common. Each listed coherence and
survival is attainable by the R112 arm-spin isometry. In spin \(z\)
use returned environment vectors with overlap \(d_z=c_z/m_z\),
where \(m_z=(4+3iz)/5\). The vectors can be taken as \(|0\rangle\)
and \(d_z|0\rangle+\sqrt{1-|d_z|^2}|1\rangle\), with orthogonal
loss labels and independently programmed spin blocks.

For a fixed retained prefix and deterministic continuation let
\(A\) be its maximum good size and \(B\) its maximum good miss over
the respective finite witness families. Both extrema are attained.
For two records, optimize the children independently by the observed
label and then maximize the parent dot product. This gives the
actual separate worst risks for each fixed continuation.

For nine symbols, write the six bins as selected \(Y+\), selected
\(Y-\), selected \(X\), joint erasure, other-spin return and nonjoint
erasure. The attained null rows over 1000 are
\((0,0,0,640,0,360)\), \((0,0,0,320,320,360)\),
\((0,160,160,320,0,360)\), \((0,160,160,0,320,360)\),
\((80,80,160,320,0,360)\), and \((80,80,160,0,320,360)\).
The signal rows are \((70,30,100,120,320,360)\),
\((120,40,160,120,200,360)\), and \((120,40,160,0,320,360)\).
The null selected balanced survivals in the three row pairs are
\(0,1,1\) with coherences \(0,-i,0\), respectively. Within each
pair the other-spin arms are both zero or both one, with coherence
\(396/625-1413i/2500\). The signal selected survival pairs are
\((1/4,1),(1,1),(1,1)\) at coherence \(4/5+i/2\) and gain
\(47/50-2i/25\). The other-spin balanced survivals are \(1,5/8,1\)
at the same other-spin coherence. Split the last three bins evenly
by basis. The Born replay checks these lifts.

Enumerate the \(512\) one-record acceptance masks, computing the two
worst risks for each before pruning. The one-record lower hull has
vertices \((0,1),(1,0)\). For two records the joint contributions
use any of the 22 Pareto children for each unsplit bin and any of the
57 Pareto sums of pairs for each split bin. Nonnegative vertex masses
justify this pruning. Add the two independent nonjoint contributions.
The resulting lower convex hull has integer vertices
\((0,4000000),(640000,3280000),(3564800,355200),(4000000,0)\)
over \(4000000\). The support \(\min(xA+B)\) over these vertices
bounds every deterministic suffix at weight \(x\ge0\).

For the refined suffix, a last-record nonjoint raw refinement only
changes the common contribution \((c,9/25-c)\) with
\(0\le c\le9/25\). Its lower support uses the two endpoints already
available on nine symbols, so the one-record hull is identical.
The penultimate nonjoint labels likewise give the lower support
\((9/25)\min(x,1)\), attained by constant continuations, even if
each raw label has a different child. The joint branches use the
original nine-symbol child sets. The two-record support is therefore
identical to the original R118 support at every \(x\ge0\).

For the full-raw terminal record use the following finite settings.
The null selected arms are both zero or both one. At full survival
use coherences from \(\{1,-1,-i,0,(3-4i)/5,(4-3i)/5,
(-3-4i)/5,(-4-3i)/5\}\). The other arms are both zero or both one.
For signal, use the three pairs of selected and other survival
settings listed for the nine symbols, with selected coherence
\((x+iy)/100\) for all integers \(69\le x\le91\), \(50\le y\le70\),
\((x-80)^2+(y-60)^2\le100\) and \(x^2+y^2\le10000\).
For both hypotheses choose the other-spin coherence independently
from \(\{1,-1,i,-i,0,396/625-1413i/2500\}\) at nonzero survival.
These ranges give the null score inequalities and the signal gain
disk with returns \(13/25,13/25,16/25\).

The four joint flag cells are equal at each returned basis, spin and
sign. Thus accept counts from 0 to 4 for each basis and sign in
each spin, and from 0 to 8 for joint erasure, exhaust the joint
decisions. In units of \(D=4000000\), let \(n_s\) be the maximum
selected null accept numerator at full survival, \(s_l,s_h\) the
minimum selected signal accept numerators at low and high survival,
and \(n_o,s_o\) the maximum null and minimum signal accept numerators
on the other spin at full survival. With \(e\) accepted joint erasure
atoms the joint null maximum and signal minimum accepted numerators are
\[
 \max(320000e,160000e+n_o,n_s+\max(160000e,n_o)),\qquad
 \min(s_l+60000e+s_o,s_h+\min(60000e+5s_o/8,s_o)).
\]
The signal miss numerator is \(D\) minus the minimum accepted
numerator after including nonjoint mass. Its common nonjoint term
has the same endpoint support as above. Integer enumeration yields
the lower hull \((0,D),(640000,3280000),(3520000,400000),(D,0)\)
over \(D\). The last slot uses this hull in each fully raw endgame.
Any earlier raw slots, including the other final raw slots, are
handled by the prefix recurrence.

##### Directed prefix bounds and charging

In the prefix choose signal S0 throughout, the first signal row
above. The null actions use \(q=i/20000\) for \(1200\le i\le3100\)
and \(b=\min(8/25,(8/25)(16/25-2q)/(16/25-1/5))\).
The balanced survivals are \(25q/4\) and \(25b/8\), with selected
coherence \(16/25\) and the same other-spin coherence as S0.
The six masses are \((q/2,q/2,q,16/25-2q-b,b,9/25)\).
The replay checks proportionality of the two laws within each raw
bin, including signed outcomes. For every pair merged, remove one
quarter of the selected \(Y-\) bin and one eighth of joint erasure
to form its distinct merged label. Merged labels have the same
likelihood ratio as one another and can be grouped for calculation.

For each grouped null/signal pair \((d,s)\), bracket \(d/s\) by
\(B_0^j,B_0^{j+1}\) at \(B_0=1001/1000\). Split signal mass
as \(s=s_0+s_1\) with \(d=s_0B_0^j+s_1B_0^{j+1}\). Split
retained labels proportionally within each group. At projected
slots recover each constituent raw atom in its hypothesis-specific
Born proportions. These auxiliary tags are absent from the test
history. The suffix depends only on the retained prefix, so its
separately maximizing laws apply to every compatible auxiliary
prefix. To realize the prefix without the tags, set the null
controls at each full raw history using the conditional means
of \((q,b)\). The raw Born law is affine in these parameters at
the fixed coherences, and the mean settings remain admissible.

The split shifts the likelihood state \(x_k=(1023/1000)B_0^k\)
by \(j\) or \(j+1\). On \(|k|\le16000\), round the terminal
likelihood arguments down on \(2^{72}\) and cap them at 100.
Round terminal support, split signal weights and each backward
step down in units of \(1/U\) for \(U=2^{48}-1\). Use zero
outside the grid. For integer weights \(W_\ell\) and previous
values \(V\), evaluate each examined action by
\(\lfloor\sum_\ell W_\ell V(k+j_\ell)/U\rfloor\) and take the
largest evaluated lower value. Each term is nonnegative and the
128-bit sum is at most \(U^2\). Global search optimality is
unnecessary because every selected action belongs to the checked
family. Apply the banks in reverse slot order.

At \(k=2\), the weight on size is \(w=1025047023/10^9\).
For a table numerator \(r\), the weighted charged excess over
\((1+w)/100\) is at least
\[
 (1-a)\left[r/U-(1+w)t\right],\qquad
 t=\frac{1/100-a}{1-a}=\frac{1242714149}{125000000000}.
\]
The replay verifies strict positivity in all four rows. Enclosures
below target for other schedules give no feasibility decision.

With the full-record cap-1291 converse and the accepted cap-1294
policy, the **full-raw deterministic bracket is \([1292,1294]\)**.
The cap-1292 row also excludes all-nine-symbol controllers, while
the accepted cap-1294 policy uses nine symbols throughout, giving
the **nine-symbol deterministic bracket \([1293,1294]\)**.
Unrestricted full-raw caps 1292 and 1293 and unrestricted
nine-symbol cap 1293 remain open. The suffix argument requires a
fixed deterministic continuation. The private-randomness minimum has
the separate proof above. An installed apparatus requires its own
admission of the selectable settings and common pre-active transfer.

Run the [composed selective converse replay](replay/folded-singlet-charged-nine-symbol-converse.py)
with Python 3.10 or later, assertions enabled, and C++17 `g++`.
Use `--ubsan` for the same certificate with undefined-behavior
sanitization in the native recurrence.

~~~sh
python3 -IB experiments/quantum-geometry/replay/folded-singlet-charged-nine-symbol-converse.py
~~~

#### A cap-1293 charged miss tolerance interval

Fix the common supported public label \(J\), signed frame, assignment \(+1\)
and precommitted schedule in the larger-allowance registration. The
deterministic controller retains all nine symbols at every paid attempt.
Each of the two composite risks is maximized over its own admissible causal
law, conditional on every supported full raw past. The instrument commits
before a fresh fair \(X/Y\) draw. Every active attempt costs one, including
erasures. The admitted pre-active effects \((1-a)I,aI\), with
\(a=809539/13750809539\), give the charge \(C(r)=a+(1-a)r\). The forced no-call
has unit loss under each hypothesis and costs zero attempts.

Write \(A,B\) for worst good null size and signal miss of the same policy.
At good size budget \(t=1242714149/125000000000\), one has \(C(t)=1/100\).
The cap-1293 deterministic nine-symbol optimum
\(T_{1293}=\min_{\pi:\,C(A_\pi)\le 1/100} C(B_\pi)\) satisfies
\[
 \boxed{\frac{771836853351221200356357573262693}
 {77410175894853552338760900000000000}
 \le T_{1293}\le
 \frac{1101844744543}{110006476312000}}.
\]
The interval is approximately \([0.009970741500441,0.010016180696652]\).
It contains \(1/100\), so simultaneous \(1/100\) feasibility at cap 1293
remains open.

##### Deterministic cap-1293 witness

Use the 66,564 exact three-record frontier rows and 707 depth-two witnesses.
At horizon three choose the last frontier row with size at most the current
dyadic node. Its witness maps the next record to a depth-two row, whose
witness maps the following record to a one-record acceptance mask. Read
the final symbol's bit. For remaining horizons \(h=4,\dots,1292\), use the
prefix replay with grid depth nine, 21,505 dyadic nodes over \(2^{30}\),
ten search passes and alignment 16. The selected nine children must meet
all six nominal null budget inequalities. Propagate both risk numerators
over \(Q=10^{12}\) by ceiling division of the maximum row dot by 2000.
The null rows \(N\) are the six attained rows above. The signal hull uses
the three attained rows \(S_0,S_1,S_2\) above and the outer rows
\[
 (200,0,200,120,120,320,320,360,360),\quad
 (320,0,320,120,120,200,200,360,360),\quad
 (320,0,320,0,0,320,320,360,360).
\]
The same selected transition determines both risk enclosures.

On the first paid record use the following zero-based horizon-1292 state
indices. Each later observed symbol selects one child of the current state.
The controller uses exactly 1293 paid attempts on the good branch, so its
mean paid cost under either hypothesis is \(17778750000000/13750809539\)
at the fixed common \(a\).

| Symbol | State index | Nominal node numerator over \(2^{30}\) | Good size upper numerator over \(Q\) | Good miss upper numerator over \(Q\) |
|---|---:|---:|---:|---:|
| selected Y+ | 7961 | 12992512 | 12100183563 | 8140195396 |
| selected Y− | 7634 | 8011776 | 7461523874 | 13285793822 |
| selected X, signs summed | 7825 | 10764288 | 10024993592 | 9921404830 |
| joint erasure X | 7817 | 10633216 | 9902923599 | 10046732200 |
| joint erasure Y | 7817 | 10633216 | 9902923599 | 10046732200 |
| other-spin return X | 7821 | 10698752 | 9963958595 | 9983728507 |
| other-spin return Y | 7821 | 10698752 | 9963958595 | 9983728507 |
| nonjoint erasure X | 7821 | 10698752 | 9963958595 | 9983728507 |
| nonjoint erasure Y | 7820 | 10682368 | 9948699846 | 9999415269 |

All six null and all six outer signal dots in row order are
\[
\begin{aligned}
 d_N&=(19844299245480,19883361642920,19102113731240,\\
     &\quad19141176128680,19844299281480,19883361678920),\\
 d_S&=(19915789682600,19789998836560,19774877950240,\\
     &\quad19607053777040,19378350962480,19363230076160).
\end{aligned}
\]
Divide by \(D=2000Q\). The maxima give the fixed policy's upper pair
\[
 \big(C(A^+),C(B^+)\big)=
 \left(\frac{5500306021703}{550032381560000},
       \frac{1101844744543}{110006476312000}\right).
\]
Its certified size slack is \(17793897/550032381560000\).

The terminal risks are exact on \(Q\). In the selected prefix transitions
the \(Y+\) child has at least the \(Y-\) index, and the enclosing misses
are nonincreasing in index. At those enclosing values each signal outer
row is dominated by its attained counterpart. The induction uses the
conditional upper hull at every supported raw history and separately
pastes attained maximizing rows on the retained prefixes of the fixed
policy. Each row is a probability vector and its dot product is
1-Lipschitz in the maximum norm. The 1,289 prefix ceilings therefore give
\(\varepsilon=1289/Q\) for each risk. At the first-record dot no extra
ceiling is taken, and both maximizing rows there are attained.
The fixed policy's exact charged enclosures are
\[
 \begin{aligned}
 C(A)&\in[5500305312753/550032381560000,\,
           5500306021703/550032381560000],\\
 C(B)&\in[1101844602753/110006476312000,\,
           1101844744543/110006476312000].
 \end{aligned}
\]
The prior R126 port of the R125 first-record vector
`(7962,7636,7826,7818,7818,7820,7820,7821,7820)`
has the same certified size upper and the miss upper
\(11018475743403/1100064763120000\). The new upper is lower by
\(28297973/1100064763120000\). Comparing the prior lower to the new
upper proves an actual miss improvement of at least
\(26880073/1100064763120000\).

##### Exact minimum of the finite catalogue proxy

Any size-feasible choice of nine listed continuations has maximum rounded
null dot at most \(D(t+\varepsilon)=19883428962000\). The stricter rounded
size cap is \(Dt=19883426384000\). Write \(U_i,V_i\) for a state's rounded size
and miss numerators. For each coordinate \(j\), assign costs
\[
 c_j(i)=(3928426N_{1j}+6385480N_{5j})U_i+10^7S_{0j}V_i
\]
using zero-based rows. For either rounded cap \(H\) and row-0 objective
at most \(M=19915789682600\), subtract the sum of the nine individual
cost minima from \((3928426+6385480)H+10^7M\). Each individual and each
partial sum of nonnegative reduced costs must fit the resulting budget.

The enumeration checks all surviving selected-\(Y+\), selected-\(Y-\)
and selected-\(X\) triples. Put
\(P=\max(320U_{-},160(U_{+}+U_{-}))+320U_X\). For the three basis pairs
let \(E,O,J_0\) be the sums of their size numerators. The maximum null dot
is \(360J_0+\max(640E,320(E+O),P+320\max(E,O))\). Row 0 depends on the
three pairs through their miss sums, with coefficients 120, 320 and 360.
Every row has equal coefficients within each pair, so unordered pairs
with repetition suffice. For each admissible triple and the first two
pairs, a Pareto list finds the least-miss nonjoint pair fitting the
remaining size. Every improving tuple has a nonjoint pair within the
reduced-cost bound. The minimum-miss replacement fits the remaining size. Both caps give
the exact row-0 proxy minimum \(M\). The exhibited minimum attains its
maximum over the full six-row signal hull on row 0, so at the stricter
cap it also minimizes the rounded outer signal objective.

All 21,505 state indices and all 21,505 dyadic budget labels are unique.
There are 11,613 distinct rounded \((U_i,V_i)\) pairs. Equal rounded
pairs give the same proxy contributions at every coordinate, while the
deterministic policy retains each original state label and its transition.
The winning vector uses index 7817 twice and index 7821 three times.
Those are assignments to separate observed symbols.

Attainment of signal row 0 gives the actual lower bound
\(C(M/D-\varepsilon)\) for every true size-feasible catalogue selection.
Together with the exhibited policy, this encloses the optimum of this
restricted class in
\[
 [1101844602753/110006476312000,\,
  1101844744543/110006476312000]
\]
and excludes \(1/100\) for this class.

##### Preservation of the unrestricted lower certificate

For the terminal Pareto recurrence, choose one actual child per
symbol. The R121 ordered exchanges on nondominated child pairs allow
\(A_P\ge A_M\) for the selected \(Y+\), \(Y-\) children and
\(A_E\le A_O\) for the basis averages on joint erasure and other-spin
return. Write \(X\) for the selected-\(X\) child and \(C_0\) for the
basis average on nonjoint erasure. The two risks compose as
\[
\begin{aligned}
 D_s&=.08(A_P+A_M)+.16A_X,\\
 L_s&=.07B_P+.03B_M+.10B_X,\\
 H_s&=.12B_P+.04B_M+.16B_X,\\
 A&=.36 A_{C_0}+\max(.32(A_E+A_O),D_s+.32A_O),\\
 B&=.36 B_{C_0}+\max(L_s+.12B_E+.32B_O,
                         H_s+.12B_E+.20B_O).
\end{aligned}
\]
The lower-p attained signal rows attain the outer-row maxima in this
ordered frontier. Dominance of a block is checked for both errors in
every completion. Each basis-average pair retains both contributing
child indices. The full three-record lift has 2,824 nondominated
basis pair sums of the 707 depth-two rows. The exact directed join
and an independent Cartesian join in the R123 computation obtained
the same 66,564 Pareto pairs. Minimizing \(xA+B\) over these pairs
forms the deterministic lower support at nonnegative weight \(x\). At the 32,001 directed grid cells the exact
three-record support tightens 1,311 of the previous two-record
propagated terminal cells. Use the maximum of the ordinary one-step
lower enclosure and the exact three-record lower support, then apply
1,290 full unprojected prefix layers with the admissible 1,901-action
bank and directed arithmetic above. The affine conditional-mean
marginalization of auxiliary likelihood tags and the selectable
conditional terminal laws are essential here. There are zero projected
slots. At weight \(w=1025047023/10^9\) the certified all-nine lower
bound is
\[
 wA+B\ge L=\frac{5658541131746}{2^{48}-1}.
\]
For \(A\le t\) this gives \(C(B)\ge C(L-wt)\), precisely the lower
endpoint of the tolerance interval. The weighted lower target is
\((1+w)t=2516554587872428427/125000000000000000000\).
The directed support is below this target by a charged weighted
shortfall of \(2264905597314323031251426737307/ 77410175894853552338760900000000000\). All evaluated prefix actions
are admissible, which certifies the lower direction without exhaustive
action search.

| Witness | Paid attempts on the good branch | Charged miss upper |
|---|---:|---:|
| #3014 fixed cap-1293 candidate | 1293 | \(110404648273/11000647631200\) |
| R124 three-record-seeded policy, recorded with a root ceiling | 1293 | \(110277822893/11000647631200\) |
| Prior R126 port of the R125 witness | 1293 | \(11018475743403/1100064763120000\) |
| R127 witness | 1293 | \(1101844744543/110006476312000\) |
| #3014 accepted cap-1294 policy | 1294 | \(10987016209/1100064763120\) |

The #3014 fixed cap-1293 policy has charged size upper
\(109913464107/11000647631200\) and attained miss lower bound
\(2208092681/220012952624\). Its accepted cap-1294 policy has charged
size upper \(109913465559/11000647631200\) and remains within both charged
thresholds. At this fixed \(a\), the cap-1294 policy has mean paid cost
\(17792500000000/13750809539\). The preceding #3040 cap-1292 final-nine
converse covers nine-symbol controllers, since the earlier slots in that
converse are fully raw. The three positive selective cap-1293 rows merge
observations on intermediate attempts and apply to their specified
schedules. The deterministic nine-symbol cap bracket is \([1293,1294]\).
The deterministic full-raw cap bracket is \([1292,1294]\).
Private controller randomness has the separate cap-1292 result.

##### Replay inputs

The prefix generator emits a full 21,505-row catalogue when run with
`9 3 1293 10 16` and the exact frontier path and snapshot destination.
The snapshot at argument `h` has risk columns at horizon \(h-1\) and
transition columns at \(h\). Apply the R127 first-record vector explicitly
when starting at horizon 1293. The horizon-1293 snapshot's final nine
columns archive the R124 action for each node.

Use the [prefix generator](replay/folded-singlet-charged-nine-symbol-tolerance.cpp),
[baseline checker](replay/folded-singlet-charged-nine-symbol-tolerance.py),
[exact catalogue enumerator](replay/folded-singlet-charged-nine-symbol-catalogue.cpp),
and [catalogue endpoint checker](replay/folded-singlet-charged-nine-symbol-catalogue.py)
with assertions enabled. The baseline checker takes the depth-two witnesses,
three-record frontier, regenerated catalogue and directed support output.
The exact catalogue enumerator takes the catalogue. The endpoint checker
takes the catalogue, directed support output, enumeration output and
baseline checker's JSON, in that order. The directed prefix lower bound
and terminal completeness use the admitted R121/R123 premises above.


The [replay inputs](replay/folded-nine-symbol-inputs/inputs.tar.gz) contain
the exact finite terminal tables and the directed support capture.
The [archive digest](replay/folded-nine-symbol-inputs/archive-sha256.txt)
and [per-file digests](replay/folded-nine-symbol-inputs/input-sha256.txt)
pin those inputs. Run from the root of the experiment repository in a
POSIX shell with Python 3 and a C++17 compiler.

```sh
set -eu
replay="$PWD/experiments/quantum-geometry/replay"
inputs="$replay/folded-nine-symbol-inputs"
scratch=$(mktemp -d)
(cd "$inputs"; sha256sum -c archive-sha256.txt)
tar -xzf "$inputs/inputs.tar.gz" -C "$scratch"
(cd "$scratch"; sha256sum -c "$inputs/input-sha256.txt")
c++ -std=c++17 -O3 "$replay/folded-singlet-charged-nine-symbol-tolerance.cpp" -o "$scratch/prefix"
c++ -std=c++17 -O3 "$replay/folded-singlet-charged-nine-symbol-catalogue.cpp" -o "$scratch/catalogue"
"$scratch/prefix" 9 3 1293 10 16 "$scratch/frontier3.tsv" "$scratch/root-input.tsv"
"$scratch/catalogue" "$scratch/root-input.tsv" >"$scratch/enumeration.out"
python3 -IB "$replay/folded-singlet-charged-nine-symbol-tolerance.py" \
  "$scratch/depth2-witness.tsv" "$scratch/frontier3.tsv" "$scratch/root-input.tsv" \
  "$scratch/support-prefix-recomputed.out" >"$scratch/baseline.json"
python3 -IB "$replay/folded-singlet-charged-nine-symbol-catalogue.py" \
  "$scratch/root-input.tsv" "$scratch/support-prefix-recomputed.out" \
  "$scratch/enumeration.out" "$scratch/baseline.json"
```

The procedure regenerates the 1293-layer policy catalogue and the
enumeration. It verifies the endpoint arithmetic from the pinned
terminal tables and directed support output. The derivation above
specifies the model and the separate directed-support computation.

#### Exact deterministic four-record pilot

Use the same fixed supported public label, signed frame, assignment \(+1\),
precommitted schedule and nine ordered symbols. The null and signal
choose their rectangular conditional laws after the full raw past.
Every attempt counts, including erasure. A deterministic early stop
can be padded with ignored records.

At good-branch null size at most \(4968/6250000\), the exact minimum
worst signal miss is \(99918268/100000000\). The ordered zero-based
three-record child indices are `(28, 0, 0, 0, 7, 0, 7, 0, 0)`. They give
size \(4928/6250000\) and attain the minimum against all six enclosing
signal rows. On the attained banks the four-record denominators are
\(50^4\) and \(100^4\). The largest null weight in each column is
at least \(4/50\), so the size cap limits every child to size count
1242 at depth three. The complete terminal frontier supplies 57
eligible rows after Pareto replacement on the attained banks. In the
ordered product of these rows, each box has a size lower bound at its
low-index corner and a miss lower bound at its high-index corner.
Splitting into adjacent boxes covers both selected Y orders and excludes miss
\(99918267/100000000\) or lower. The attained miss lattice then
excludes every budget below the witness.

The once-only charge gives size cap \(11739139/13750809539\), witness
size \(11651139/13750809539\) and minimum miss \(13739571389/13750809539\).
The witness covers both marginal allowances up to \(a\), and the
equal-failure no-call experiment gives the converse, including the
charged excluded miss cap \(27479142503/27501619078\). Simultaneous
charged one-percent feasibility at paid cap 1293 remains open.

Verify and extract the archive as above, then replay the finite query
from its two terminal tables with Python 3.10 or later.

~~~sh
python3 -IB "$replay/folded-singlet-charged-nine-symbol-tolerance.py" --four-record \
  "$scratch/depth2-witness.tsv" "$scratch/frontier3.tsv"
~~~

#### Exact deterministic six-record frontier

Under the four-record pilot's model, use a paid cap of six and a
good-branch null size cap of \(79488/50^6\). The exact minimum worst
signal miss is \(999995894290/100^6\), attained first at size
\(78848/50^6\). The adjacent pairs of size and miss caps
\((79488,999995894289)\) and \((78847,999995894290)\) are infeasible
in count units. At size count at most \(78847\) the minimum miss count
rises to \(999996022572\).

Start with the two terminal decisions. Rectangularity gives each
parent's two risks as separate row maxima of the weighted sums of
the ordered child risks. All weights are nonnegative, so replacing a
child by a Pareto-dominating child preserves feasibility. The largest
attained null weight in each column is at least \(4/50\). In count
units the bound on each child is therefore one quarter of the parent
count cap, rounded down and bounded by the full child denominator.
The resulting count caps from depth one through six are
\(50,310,1242,4968,19872,79488\).

On a Pareto frontier the larger-size child has smaller miss. The
attained null weight at selected Y+ is at most its Y− weight in every
row, and the attained signal weight at Y+ is at least its Y− weight.
Placing the larger-size child at Y+ therefore improves both risks
weakly. Each erasure or return pair has identical weights within the
pair, so its Pareto-minimal sums suffice. The verifier enumerates
these combinations, checks every retained dispatch against the
enclosing signal rows, and compares the reconstructed depth-three
prefix with the archived one. The six-record frontier certifies both
exclusions, and its witness follows ordered child indices to the
terminal decisions.

Applying the once-only charge gives size cap
\(21987211/343770238475\), least size \(21973131/343770238475\), and
minimum miss \(1100060246839/1100064763120\). The simultaneous charged
one-percent question at paid cap 1293 remains open.

Use the same verified two terminal tables as in the four-record
replay.

~~~sh
python3 -IB "$replay/folded-singlet-charged-nine-symbol-tolerance.py" --six-record \
  "$scratch/depth2-witness.tsv" "$scratch/frontier3.tsv"
~~~

#### A stronger deterministic dispatch at paid cap 1293

Keep the registered fixed label, nine-symbol observation, larger-allowance
schedule, and pre-active charge. On the good pre-active port use the
first two ordered observations to select one of the certified remaining
tail controllers. The selector and all subsequent transitions are fixed
before observing the data. On pre-active failure retain the public
no-call rule.

The exact checker bounds the charged size by
\(275016130755427431530762447/27501619078000000000000000000\),
strictly below \(1/100\). The charged miss is at least
\(1101840508420499522872063819/110006476312000000000000000000\)
and at most
\(275460127105124955124535557/27501619078000000000000000000\).
The lower endpoint exceeds \(1/100\). The miss improves over the
previous certified dispatch by at least
\(1023583125044875464443/27501619078000000000000000000\).
The optimum paid cap remains in \([1293,1294]\).

After verifying and extracting the pinned inputs and compiling the
prefix generator as above, request the optional dispatch certificate.
The last Python argument makes the exact checker replay both
hypothesis-wise risks.

~~~sh
"$scratch/prefix" 9 3 1293 10 16 "$scratch/frontier3.tsv" "$scratch/root-input.tsv" "$scratch/dispatch-risk.tsv"
python3 -IB "$replay/folded-singlet-charged-nine-symbol-tolerance.py" \
  "$scratch/depth2-witness.tsv" "$scratch/frontier3.tsv" "$scratch/root-input.tsv" \
  "$scratch/support-prefix-recomputed.out" "$scratch/dispatch-risk.tsv"
~~~

##### Cap 1293 with the first five R137 continuations free

Keep the registered model and the padded R137 dispatch decisions
after first-record slots 5–8, in zero-based nine-symbol order. These
slots are other-spin returns and nonjoint erasures, each split by
basis. Allow arbitrary deterministic continuations after slots 0–4,
including earlier stops represented by ignored legal records. At
charged size at most \(1/100\), the charged miss is at least
\[
 \frac{7742336370664233702706524150985480034206409743}
      {774101758948535523387609000000000000000000000000}
 = 0.01000170362767379546\ldots .
\]
The previous certificate gave
\[
 \frac{96769475784656417383966737865796219431349}
      {9676271986856694042345112500000000000000000}
 = 0.01000069819410808765\ldots .
\]
Thus any deterministic repair meeting both caps must change at least
one of the four fixed continuations. Unrestricted deterministic
cap-1293 feasibility remains open.

Let \(A,B\) be the good-port worst size and miss, with continuation
risks \(A_j,B_j\). For each hypothesis and each attained root row,
choose near-worst continuation laws independently after every
compatible full raw first record. The rectangular conditional
constraints allow this pasting and each next instrument is chosen
before the fresh fair basis draw. Taking the supremum gives the
root row inequalities. Set
\(u=387867/10^6,\ v=632699/10^6,\ w=u+v,\ q=uN_1+vN_5,\ s=S_0\),
with probability rows indexed from zero. The positive combination
of the two null inequalities and the signal inequality gives
\(wA+B\ge\sum_j(q_j A_j+s_j B_j)\).

Each free continuation has at most 1292 paid attempts. The same
conditional model holds after each compatible full raw first
record, so the unprojected support applies with the same
deterministic decision rule under both hypotheses. Set
\(x_k=(1023/1000)(1001/1000)^k\) and \(U=2^{48}-1\).
The cells certify \(x_k A_j+B_j\ge c(1292,k)/U\). For
\(x_k\le y=q_j/s_j<x_{k+1}\), set \(\theta=(y-x_k)/(x_{k+1}-x_k)\).
Both endpoint inequalities hold for the same risk pair. Their
convex combination gives
\[
 y A_j+B_j\ge
 \frac{\lfloor(1-\theta)c(1292,k)+\theta c(1292,k+1)\rfloor}{U}.
\]
The exact left indices for slots 0–4 are \((-348,500,-11,11,11)\).
Multiply each bound by \(s_j\) and add the four fixed contributions.
For a fixed slot \(j\), apply the attained rows to the directed
lower risk columns of its ordered second-record R137 tails. The
separate row maxima give lower bounds \(\underline A_j,\underline B_j\)
and the fixed contribution is at least
\(q_j\underline A_j+s_j\underline B_j\).

Write \(C(r)=a+(1-a)r\) and \(t=(1/100-a)/(1-a)\).
The combined lower bound on \(wA+B\) exceeds \((1+w)t\) by
\[
 \delta=\frac{119889198079860802766740998680003109673613}
              {70368744177663750000000000000000000000000000000}>0.
\]
With \(A\le t\), this gives \(B\ge t+\delta\). The attained
equal-failure no-call transfer applies the charge once at the root
and gives \(C(B)\ge 1/100+(1-a)\delta\).

After regenerating the R137 dispatch certificate above, reuse the
registered [native support grid](replay/folded-singlet-cap1293-seven-feasible-grid/support-output.cpp).
With its two-record terminal seed, 1290 unprojected updates reach
horizon 1292. Supply the capture as the final checker argument.
The checker pins the R137 certificate and the complete horizon-1292
support row, then verifies both floors with exact fractions. The output
records the original left-cell calculation as `R213_first_five_repair`
and the directed interpolation as `R217_first_five_repair`.

~~~sh
grid="$replay/folded-singlet-cap1293-seven-feasible-grid"
c++ -std=c++17 -O3 "$grid/support-output.cpp" -o "$scratch/repair-support"
"$scratch/repair-support" 1290 0 2 "$grid/support.in" \
  <"$grid/certificate.in" >"$scratch/repair-support.tsv"
python3 -IB "$replay/folded-singlet-charged-nine-symbol-tolerance.py" \
  "$scratch/depth2-witness.tsv" "$scratch/frontier3.tsv" "$scratch/root-input.tsv" \
  "$scratch/support-prefix-recomputed.out" "$scratch/dispatch-risk.tsv" \
  "$scratch/repair-support.tsv"
~~~

#### R109 attains deterministic cap 1296

Use the R108 six-bin core and offset selector for 1292 paid attempts,
with 13 refinement passes per node, the same first-on-ties order, and
grid depth 9 in place of 8. The depth-9 grid has unit spacing below
\(2^{10}\), lower-half spacing \(2^{e-9}\) for \(e=10,\ldots,28\),
and 21505 nodes after reflection. Set \(B=2^{30}\),
\(\delta=(9/50)^4=6561/6250000\), and start with budget
\(j'=\lfloor10674833(1-\delta)\rfloor=10663626\).
Use exact linear allocation updates and denote the final allocation's
mean budget divided by \(B\) by \(u\). The
[native replay](replay/folded-singlet-charged-private-1292.cpp)
checks all 27,784,460 core transitions against the six null and six
signal vertices, with upper-rounded miss bound \(9930352323/10^{12}\)
at the new root. The null expectation of \(u\) is at most \(j'/B\).

Pay for four additional scheduled attempts on \(G\). On each, read
only the committed same-ID joint herald \(F\) and the recorded basis,
including the basis on erasure. Given the complete past and \(G,J\),
each of the two hypotheses gives \(P(F)=16/25\), and the basis draw
is fair conditional on that past and the current commitments. Thus in
symbol order \((F,X),(F,Y),(F^c,X),(F^c,Y)\) the probabilities are
\((16,16,9,9)/50\) at every such history. Applying this identity
successively, averaging over omitted tail fields, gives the product
law on all 256 tail words conditional on the completed core history.
The tail uses four fair basis bits and four biased herald indicators.
The chronological order matters. A core basis bit can influence an
adaptive instrument's later core bins and become biased conditional on
the completed core word.

Put \(x=\min(1,u/(1-\delta))\). Process the 256 words in descending
mass order, with lexicographic ties in the symbol order above. Starting
with residual \(x\), include a word exactly when its mass fits, then
subtract its mass. Call positive exactly when the observed word is
included. The replay checks normalization and checks in increasing
mass order that every mass \(w\) satisfies \(w\le S+\delta\), where
\(S\) is the sum of the preceding masses. For a target within the
available total, descending greedy either takes the largest remaining
mass and recurses, skips it and recurses if the smaller total covers
the target, or takes all smaller masses and leaves a deficit less than
\(w-S\le\delta\). This proves \(0\le x-p(x)<\delta\) for the selected
mass \(p(x)\), with \(p(0)=0\) and \(p(1)=1\).

The null positive mass is bounded by \(u/(1-\delta)\). If
\(u\ge1-\delta\) the signal miss is zero. Otherwise
\[
1-p(x)\le 1-\frac{u}{1-\delta}+\delta\le(1+\delta)(1-u).
\]
Thus the good size and miss are at most
\(2082739453125/209495049371648\) and
\(62129855060341203/6250000000000000000\), respectively. Charging
\(G^c\) at the registered allowance gives upper bounds
\(225056733540953316799/22505675963069791207424\) and
\(687476100663753233/68754047695000000000\). Both are below \(1/100\).
The recorded fields determine the terminal call without a private
tester draw. Paid count is 1296 on \(G\) and zero on \(G^c\), with
expectation \(1296(1-\eta_h)\) under hypothesis \(h\). Together with the
admitted cap-1291 converse the bracket is \([1292,1296]\). The exact
deterministic minimum remains open.

#### Earlier private cap-1303 policy

Use the same six-bin budgets and initial state \(j=164\) but draw
a private uniform integer \(K\) in \(\{0,\ldots,16499\}\) after the
last of 1303 paid attempts on \(G\). The controller declares positive
when \(K<j\). Conditional on the completed record, \(K\) remains uniform.
The null supermartingale bounds conditional size by \(41/4125\).
The rounded recurrence, with terminal miss \(1-j/16500\), bounds
conditional miss by \(9901118612/10^{12}\). Charging the publicly visible
no-call event gives size at most \(412428617/41252428617\) and miss at
most \(27389983983/2750161907800\), both below \(1/100\). The bound averages
over the private terminal draw for every admissible causal instrument.
It requires a draw independent of the completed record and private to
the controller. It uses zero extra physical copies on \(G\).

#### Earlier R104 cap-1394 policy

Use the larger-allowance base table through informative rank 476,
including the base threshold 80 at rank 128. Replace the activation
map with the 44 R104 gates in the charged-clock replay. At rank 128
the threshold is 80 before paid attempt 1379 and 79 from that
attempt onward. Check for a crossing only on informative arrivals
through and including paid attempt 1394, including a possible
crossing on a minus arrival. A zero still advances paid time.
There is no boundary beyond rank 476. Make a negative call after
attempt 1394 if still live.

Using the same null and coupled Born score hulls and directed
integer recurrence, the conditional size and miss are at most
\(9924286677/10^{12}\) and \(9940761977/10^{12}\), respectively.
The replay bounds continuation at every supported full history and
gives these initial bounds for each public label. Averaging over
labels and charging the marginal failure on each side gives size
and miss at most
\[
 \frac{109814784647}{11000647631200},\qquad
 \frac{109996012947}{11000647631200}.
\]
Each is strictly below \(1/100\). With the cap-1291 exclusion, this
gives **[1292,1394]** for common allowances in
\[
\left(\frac{8701666924422557}{172219414212442255700},\,
      \frac{59238023}{990059238023}\right]
\]
when the class admits the equal-failure witness at the allowance in
question. The 241 registered cap-1292 overlap
enclosures give a best charged gap of
\(-12526680025387234641/393728514998526846700000\) at
\(C=1023/1000\). Attainment of the calibration allowance in the fixed folded apparatus
also remains open.

#### Original R101 cap-1397 observations

R101 improved the upper bound from 1410 to 1397. The original
policy and observed bounds are recorded here for replay.
Use the charged cap-1394 base threshold table and add four paid
attempts to each of its 19 activation times. At informative count
128, raise the base threshold from 79 to 80 and activate its one-unit
reduction at attempt 1360. Apply the threshold on each informative
arrival, including attempt 1397. A zero advances paid time alone.
Call negative if still live after the deadline.

The replay uses the same coupled Born score hull and directed
paid-clock recurrence as above, so the bounds hold at every supported
full history and good label, including for adaptive kernels. The
conditional size and miss are bounded by \(9935839249/10^{12}\) and
\(9929669546/10^{12}\), respectively. For either bound \(b_h\), the
corresponding charged error is at most \(a+(1-a)b_h\) using the
marginal failure bound on that side. The charged bounds at the
registered larger allowance are \(109941862939/11000647631200\) and
\(54936998103/5500323815600\), each below \(1/100\). The size bound
gives the inclusive upper allowance \(21386917/330021386917\).
Together, the certificates give **[1292,1397]** for common allowances in
\[
\left(\frac{8701666924422557}{172219414212442255700},\,
      \frac{21386917}{330021386917}\right].
\]
Attainment of the pre-active calibration allowance in the fixed folded apparatus remains
open.

With the same Python and compiler requirements as above, run the
full-record converse and the cap certificates from the experiments
checkout.

~~~sh
python3 -IB experiments/quantum-geometry/replay/folded-singlet-charged-overlap.py --larger-allowance
python3 -IB experiments/quantum-geometry/replay/folded-singlet-charged-clock.py --larger-allowance-1292-private
python3 -IB experiments/quantum-geometry/replay/folded-singlet-charged-clock.py --larger-allowance-1294
python3 -IB experiments/quantum-geometry/replay/folded-singlet-charged-clock.py --larger-allowance-1296
python3 -IB experiments/quantum-geometry/replay/folded-singlet-charged-clock.py --larger-allowance-1309
python3 -IB experiments/quantum-geometry/replay/folded-singlet-charged-clock.py --larger-allowance-1303-private
python3 -IB experiments/quantum-geometry/replay/folded-singlet-charged-clock.py --larger-allowance
python3 -IB experiments/quantum-geometry/replay/folded-singlet-charged-clock.py --larger-allowance-1397
~~~

### A schedule in two spatial dimensions

In a local Minkowski chart, use light speed one. Let Alice be at
\((0,0)\), and take \(a=(32,0), b=(65/2,0), c=(32,1/2)\) as
spatial sites for Bob and two relays. These coordinates specify
sites, while the Bloch marks specify the controlled spin gates.
Use the source and matcher at \((16,0)\) and common decoder at
\((10,0)\). Each operation occupies a stationary causal diamond
with the indicated past and future tip times.

| Operation | Past tip | Future tip |
|---|---:|---:|
| Source | \(-97\) | \(-96\) |
| Both deliveries | \(-79\) | \(-78\) |
| Both flags | \(-40\) | \(-38\) |
| Both commits | \(-37\) | \(-36\) |
| AND | \(-25/2\) | \(-19/2\) |
| Alice gate, Bob gate | \(2,30\) | \(4,32\) |
| Launch | \(129/4\) | \(259/8\) |
| Early visits at \(b,c\) | \(133/4\) | \(267/8\) |
| Late visits at \(b,c\) | \(137/4\) | \(275/8\) |
| Return | \(141/4\) | \(283/8\) |
| Bob basis draw | \(285/8\) | \(287/8\) |
| Alice read, Bob read | \(8,36\) | \(11,39\) |
| Matcher | \(64\) | \(65\) |

Both triangle routes use the same launch, an early relay followed
by the opposite late relay, and the same return. A reference
route uses the late \(c\) relay alone. The replay checks 23 causal
links with timelike slack at least \(1/8\), and the minimum squared
Minkowski interval on either triangle is \(17/64\). The middle
links cross at \((t,x,y)=(541/16,129/4,1/4)\). The device model
requires separate coherent modes at that crossing. The Bob route
and readout supports are spacelike from Alice's readout. This
schedule specifies the finite protocol whose source preparation,
edge lifts, coherence and readout a folded realization must supply.

~~~sh
python3 -I -B experiments/quantum-geometry/replay/folded-singlet-herald-transport.py
~~~
