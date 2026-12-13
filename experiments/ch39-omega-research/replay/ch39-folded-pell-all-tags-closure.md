# Fixed-retention Pell closures at every accepting tag

In the fixed Pell protocol, at every retention
\(c\in C=[16257/20000,203233/250000]\), the positive part of the
joint accepted closure fiber equals the positive part of the
fixed-strength accepted closure at the same \(c\). The equality
holds separately at each accepting DFA tag \(a\in\{0,2,4,10\}\)
and also holds for the depth tails. For a positive depth-tail
limit, the fixed-strength approximants can preserve the exact
terminal tag and any finite suffix of a limiting row itinerary.

Use the definite-sheet seed \((2,1,1,-2)\), all 64 native gate
addresses, the fixed sheet-blind Bell readout, and one common
retention \(c=1-\eta\) per history. The accepted row words start
at tag 0. Each has a native address lift realizing the positive
Bell arm \(L=2(u+v)/(1+t)\). Rejected and auxiliary forms give
\(|S|\le2\). [Native language and Bell lifts](ch39-folded-pell-native-language.md)

For a tag \(a\) and depth cutoff \(n\), take the closure of the
co-moving payloads of all words of length at least \(n\) ending at
\(a\), at fixed \(c\). The ordinary closure uses \(n=0\). The
depth tail is the intersection over all \(n\). The joint versions
close the graph over \(C\) at each cutoff before taking the fiber
at \(c\). Positive payloads have \(u,v>0\), with coordinates
\(R=v/u\), \(x=\log R\), and \(z=(s,t,h)\), where
\(s=\sqrt{1-u^2-v^2}\) and \(h=d/v\). The result retains the exact
quotient tag. Boundary payloads with a vanishing plus coordinate
and exact native address frames are outside this chart.

The recurrence, its signed auxiliary rectangle
\(\mathcal D=[-1/4,1/4]\times[0,M]\times[-M,M]\) with
\(M=137/10000\), the matched-terminal contraction, and the
terminal-component steering lemma are from #3769. Physical
trajectories satisfy \(s\ge0\). We use
\((\alpha,\beta,\gamma,q)=(16/25,4/25,11/100,7/10)\)
for the derivative bounds and contraction rate.
[Recurrence and terminal matching](ch39-folded-pell-fixed-retention.md#recurrence-and-terminal-matching)

## Steering before any cut tag

The DFA has initial component \(I=\{0,2,3,7,8,13\}\), middle
component \(\{1,5,6,11,12,15\}\), and closed terminal component
\(Q=\{4,9,10,14\}\). All tags are reachable from 0. The new
ingredient is to steer at tag 0 while staying inside \(I\).
For every finite continuation \(w\) and every one fixed \(c\in C\),
the terminal log ratios of the chronological words
\[
D^n W_m^j W_{m+1}^k G^\ell w,\qquad
D=31,\quad W_m=32(31)^m,\quad G=21,\quad m\ge1
\]
are dense in \(\mathbb R\), even if all four counts \(n,j,k,\ell\)
must exceed a prescribed bound. The variable prefix ends at 0.
The paths of \(D,G\) are \(0\to3\to0\) and \(0\to2\to0\).
In \(W_m\), \(32\) reaches 8 and the first \(31\) returns to 0.
Row 2 from the seed followed by the side-exchanged loops
\(D'=32,\ W'_m=31(32)^m,\ G'=12\) gives the corresponding
family at tag 2. The exchange is the conjugacy \(h\mapsto-h\).
It preserves the ratio and the boundary drifts, while the initial
row changes the physical inlet. Row 1 from tag 2 returns to 0.

### Boundary drift of the initial-component loops

The recurrence extends in the transverse variables to \(R=0\).
Let \(P=R^2/(1+R^2)\) and \(e=(1-c)/(1+c)\). The bound
\(\|\partial_P z'\|_\infty<2\) gives transverse forcing at most
\(2R^2\) relative to the boundary and
\(\|\partial_x z'\|_\infty\le\min(\beta,4R^2)\). A side row
multiplies \(R\) by a factor in \([11/10,6/5]\) and row 3
multiplies it by \(c\). Thus each center–side pair shrinks \(R\)
by a factor at most \(609699/625000<1\), and every row of \(G\)
grows \(R\) by a factor at least \(11/10\).

At \(P=0\) the center–side \((s,t)\) map is independent of which
side row is used and contracts by \(\alpha^2\). At its fixed point
let \(d_0\) be the pair-inlet trace \(t\), and set
\(J=(e+t_c)/(1+et_c)\), where \(t_c\) is the trace after row 3.
The side update makes \(d_0>0\) and the box gives \(0<Jd_0<1\).
For side sign \(\sigma\), the center–side pair induces the
projective action of
\[
M_\sigma=
\begin{pmatrix}1&\sigma e d_0\\ \sigma J e&Jd_0\end{pmatrix}
\quad\text{on }(1,h)^{\mathsf T},
\qquad
\frac{R'}{R}=\frac{c}{1-e}(1+\sigma e d_0 h).
\]
At a boundary block fixed point, the positive first-coordinate
scale of the matrix product is its larger eigenvalue. The
projective derivative is the determinant divided by the square of
that scale and has magnitude at most \(\alpha^{2p}<1\) for \(p\)
pairs. The other eigenvalue is the determinant divided by the scale.

A common positive diagonal similarity makes both \(M_\sigma\)
symmetric positive definite, with diagonal \((1,Jd_0)\) and
off-diagonal \(\sigma e\sqrt{Jd_0}\). They have positive determinant
\(Jd_0(1-e^2)\) and their commutator is nonzero. In an orthonormal
eigenbasis for \(M_+\), write its eigenvalues as \(\lambda>\mu>0\)
and the diagonal and off-diagonal entries of \(M_-\) as \(a,d_1\)
and \(b\ne0\). With \(\rho=\mu/\lambda\) and \(u>0\), let \(f(u)\)
be the larger root of
\[
p_u(y)=(y-a)(y-u d_1)-u b^2 .
\]
It satisfies \(f(u)>a\) and tends to \(a\) as \(u\downarrow0\).
For \(v>u\), \(p_v(f(u))=-(v-u)(d_1(f(u)-a)+b^2)<0\),
so \(f(v)>f(u)\).

Let \(B,B_m\) be the periodic boundary log gains of \(D,W_m\).
The chronological \(W_m\) product is \(M_+^m M_-\). Its larger
eigenvalue is \(\lambda^m f(\rho^m)\), so, with
\(L_0=\log(c/(1-e))\),
\[
 B=L_0+\log\lambda,\qquad B_m=mB+L_0+\log f(\rho^m),\qquad
 \Delta_m=B+B_m-B_{m+1}=\log\frac{f(\rho^m)}{f(\rho^{m+1})}>0 .
\]
Both drifts \(B,B_m\) are negative by pair shrinkage.
At every fixed \(c\), \(\Delta_m\to0\). The boundary fixed point
of \(G\) gives a positive block log gain \(A\).

### Steering with physical finite words

Fix \(m\). The shrinking runs satisfy
\[
x_{\rm in}=C_m+nB+jB_m+kB_{m+1}+o(1),\qquad
z_{\rm in}\longrightarrow z_{m+1}
\]
as \(n,j,k\to\infty\), where \(z_{m+1}\) is the boundary fixed point
of \(W_{m+1}\) and the inlet is immediately before \(G^\ell\).
In the first run the discrepancy \(d_i\) from the periodic boundary
trajectory satisfies \(d_{i+1}\le\alpha d_i+2R_i^2\).
Pair shrinkage makes the forcing summable, so the log-increment
corrections converge and the transverse endpoint tends to the
boundary fixed point. At the beginning of each following run the
ratio tends to zero and the transverse inlet tends to the last
block's boundary fixed point. Compare to the new boundary orbit
started there. Its summed discrepancy is bounded by
\((d_0+2\sum_i R_i^2)/(1-\alpha)=o(1)\), uniformly in the new
count. The boundary transient also sums by contraction. The three
convergent transient sums give \(C_m\).

For a target \(y\), let \(I_\ell(y,z)\) be the inverse inlet log
ratio for \(G^\ell w\) with transverse inlet \(z\). The inverse
exists, increases strictly in \(y\) and changes by at most
\(\gamma\|z-\bar z\|_\infty/(1-q)\) when the transverse inlet
changes. These facts follow from the bounded row increments
and backward telescoping at matched terminal ratio in #3769.

On any compact interval of target \(y\), the ratios in the growing
run are bounded geometrically backward from its exit. The exit
ratio is bounded by the maximum target ratio times
\((16257/20000)^{-|w|}\), by the row multiplier bounds. Consequently
\(\sum_{i<2\ell}R_i^2\le S\) uniformly in \(\ell,z\).
Comparing \(G^\ell\) with its periodic boundary orbit gives a
summed transverse discrepancy at most \((1/2+2S)/(1-\alpha)\).
The suffix has bounded increments, so \(I_\ell(y,z)+\ell A\)
is uniformly bounded.

Inverse values at distinct target endpoints are uniformly separated
for a common \(z\). For two such trajectories let \(\delta_i\) be
their log-ratio difference in absolute value and \(d_i\) their
transverse distance. Then
\(d_{i+1}\le\alpha d_i+\beta_i\delta_i\) and
\(\delta_{i+1}\le\delta_i+\gamma d_i\), with \(d_0=0\).
Use \(\beta_i=\min(\beta,4\max(R_i,\bar R_i)^2)\) during
growth and \(\beta_i=\beta\) in \(w\). Summing the first inequality
and iterating the second gives
\[
\delta_{\rm out}\le
\delta_0\prod_i\left(1+\frac{\gamma\beta_i}{1-\alpha}\right)
\le\delta_0\exp\left(\frac{\gamma}{1-\alpha}(8S+\beta|w|)\right).
\]
Thus each endpoint of a target interval about \(y\) has an inverse
margin about \(I_\ell(y,z)\) bounded away from zero.

Choose \(m\) so \(\Delta_m\) is smaller than this margin. Set
\(T=B+B_m+B_{m+1}<0\) and choose \(\ell\) nearest to \(-NT/A\).
For \((n,j,k)=(N+p,N+p,N-p)\) the ideal inlet phase after adding
\(\ell A\) is \(C_m+NT+\ell A+p\Delta_m\). The phase at \(p=0\)
and the required phase \(I_\ell(y,z_{m+1})+\ell A\) are both
bounded independently of \(N\). A bounded integer \(p\) puts
them within \(\Delta_m/2\). All counts grow with \(N\) and the
phase and transverse inlet errors vanish. The actual terminal
ratio is therefore in the target interval at the original \(c\).

## Exact tags and closure transfer

For a finite chronological suffix \(b\), its reverse preimage
of \(\{a\}\) consists of the cut tags from which \(b\) ends at
\(a\). If this set is nonempty, choose a cut tag and a fixed
connector from 0. Apply initial steering with \(w\) equal to
that connector followed by \(b\). This gives arbitrarily deep
histories at any prescribed \(c\), with ratios dense in
\((0,\infty)\) and exact suffix \(b\) and tag \(a\). In particular
the six middle exits cause no obstruction, even when the
suffix itself contains middle-component residence and the exit.
The reverse preimages for tags 0 and 2 lie in \(I\) whenever
nonempty. For tags 4 and 10 each nonempty preimage also intersects
\(Q\). In \(Q\) each row switches between \(\{4,14\}\) and
\(\{9,10\}\), with a final row 1 from the latter reaching 4 and a
final row 2 from the former reaching 10. The terminal steering
of #3769 and a connector from 9 give a separate construction
for these two tags.

For a fixed suffix \(b\), let \(Z_b(c,x)\) be the transverse
output of its guide started at \(z=0\) and matched to terminal
log ratio \(x\). It is continuous in \((c,x)\). The finite
inverse is unique and bounded row increments keep inverse inlets
bounded when \((c,x)\) converges, so every subsequential inlet
limit is the same inverse. For a physical history ending in
\(b\), its transverse distance from its own matched guide is
at most \(q^{|b|}/4\).

Take a positive joint depth-tail limit at \((c,x)\) and fixed
tag \(a\). Choose a sequence of unbounded depth converging to
it, then pass to a diagonal subsequence to fix every finite
suffix of one left-infinite itinerary. For each stabilized
suffix \(b\) of length \(m\), pass to the limit in the guide
comparison for that fixed \(b\). The limiting transverse
distance to \(Z_b(c,x)\) is at most \(q^m/4\). At exactly \(c\),
the steering argument supplies histories of arbitrarily large
depth with the same suffix and tag and terminal log ratio as
close to \(x\) as desired. Their matched guides approach
\(Z_b(c,x)\), and their transverse distance from it is at most
\(q^m/4\) plus the matching error. Let \(m\) increase and choose
the ratio accuracy at each length so that the matching error
tends to zero. The sum of the two transverse bounds is
\(q^m/2\). The reverse inclusion uses constant-strength
sequences. For the ordinary closure, a bounded-depth sequence
has a constant-word subsequence and its value at \(c\) follows
from continuity. The unbounded-depth case uses the depth-tail
argument.

## Suffix profiles and a finite-depth score envelope

Let \(\Sigma_a\) be the left-infinite chronological row
itineraries whose every finite suffix has a nonempty reverse
preimage of \(\{a\}\). This is a closed subset of the compact
product of the three row symbols, ordered from the newest
row backward. Write \(\Sigma=\bigcup_a\Sigma_a\) and let
\(\mathcal S_m\) be the set of length-\(m\) suffixes of accepted
words. Every \(b\in\mathcal S_m\) extends to an itinerary at
its accepting tag by arbitrarily deep realizations and a
diagonal subsequence.

At each \(c\in C\), each \(\tau\in\Sigma_a\) and every \(R>0\),
there is a unique transverse profile at this ratio for the given
itinerary. To see existence, choose fixed-\(c\) histories ending
in successively longer suffixes of \(\tau\), with ratios tending
to \(R\). The transverse states have a convergent subsequence.
Every resulting limit lies within \(q^m/4\) of
\(Z_b(c,\log R)\) for the length-\(m\) suffix \(b\). This
gives uniqueness and uniform convergence of the guides to the
profile, including over compact ratio intervals with variable
\(c\in C\). Continuous finite guides give continuity in
\((c,\tau,R)\). The preceding closure argument gives the same
profiles in both depth tails, and suffix stabilization puts
every positive point of either tail on one of the profiles.

Write \(P_\tau(c,R)\) for the squared score of the profile
and \(Q_b(c,R)\) for its finite guide counterpart. At fixed \(R\),
\[
 H(R,z)=L^2=\frac{4(1+R)^2(1-s^2)}{(1+R^2)(1+t)^2}
\]
is \(20\)-Lipschitz in the transverse maximum norm. The absolute
partial derivatives in \(s,t,h\) are at most \(4,16,0\) on
\(\mathcal D\). So \(\varepsilon_m=5q^m\) bounds the change in
squared score from a physical word to its matched guide or
from a profile to the guide of its last \(m\) rows. It also bounds
the change from a physical word to any profile with those same
last \(m\) rows at equal \(c,R\). For this last comparison take
a subsequential physical inlet limit through the fixed suffix
from the histories realizing the profile. Positive finite
terminal \(R\) and the row bounds keep the inlet ratio bounded
away from zero and infinity. Both physical inlets have
transverse distance at most \(1/4\), so matching uses one
contraction estimate.

Let \(I_R=[1/2,2]\). For \(R\) outside \(I_R\), \(H\le36/5\)
by the disk bound. At \(R=1\), every profile and every guide
has \(H\ge(15/2)/(1+M)^2>36/5\). Thus the tail envelope
\[
 M(c)=\max_{\tau\in\Sigma,\ R\in I_R}P_\tau(c,R)
\]
is attained and keeps all tail maximizers. For \(m\ge1\) let
\(E_m(c)=\max_{b\in\mathcal S_m,\ R\in I_R}Q_b(c,R)\) and
let \(D_m(c)\) be the squared-score supremum over accepted
words of length at least \(m\). Then
\[
 |E_m(c)-M(c)|\le\varepsilon_m,\qquad
 M(c)\le D_m(c)\le\min\{M(c),E_m(c)\}+\varepsilon_m.
\]
The first bound uses the guide estimate in both directions
and extension of every admissible suffix. The lower bound
on \(D_m\) uses the approximants realizing the profiles. For
the upper bound, compare a word in \(I_R\) with both its guide
and a profile completing its suffix. The \(36/5\) bound handles
the other ratios. Taking the maximum with the finitely many
shorter nonempty words gives a two-sided bound for the full
accepted nonempty supremum. The short and deep rejected scores
are bounded by 4 after squaring, below the accepted tail maximum.
A bound \(E_m(c)+\varepsilon_m<196/25\) certifies a strict gap
for all words of depth at least \(m\). It persists on a relative
neighborhood of \(c\) in \(C\), by continuity of the finite
maximum \(E_m\).

At squared threshold \(196/25\) the disk inequality forces
\(R\in[3/4,4/3]\). On \(C\), a threshold tail must end in
\(132\) at tag 2 or 10, or in
\(231\) at tag 0 or 4. This follows by approximating a tie with
physical histories above the strict upper bound on scores with
other suffixes in that band. The envelope reduces the remaining
tail question to these profile values. The established period
bound excludes positive returns shorter than 26, and at length
26 requires 17 side rows and nine row-3 steps. In particular,
the period-26 class \((2,3)\) is excluded at the critical strength
by #3763. For the remaining suffixes, membership follows from the
profile theorem, while determining their threshold scores is a
separate optimization problem.
[Critical return exclusion](ch39-folded-pell-critical-return.md#exclusion-at-the-global-critical-strength)

The active threshold
proof and the question of nonempty finite attainment are in
the predecessor. [Threshold suffix restriction](ch39-folded-pell-periodic-attainment.md) · [Active threshold in the fixed-strength closure](ch39-folded-pell-fixed-retention.md#the-untagged-threshold-fibers)

## Replay

Run from the repository root with Python assertions enabled.

```sh
python3 -B experiments/ch39-omega-research/replay/ch39-folded-pell-all-tags-closure.py
```

The replay reconstructs the native language, audits the
component transitions and the full reverse preimage orbit of
each accepting singleton, reuses the signed steering checks,
and checks the rational score bounds in the envelope argument.
The boundary drift, density and closure limits are proved above.
