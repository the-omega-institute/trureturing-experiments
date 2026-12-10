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

~~~sh
python3 -B experiments/quantum-geometry/replay/folded-singlet-herald-transport.py
~~~
