# Native rooted Pell phase condition

The native ratio window admits an exact integer phase test at every depth. A signed bound on the phase excludes words using the order of the side rows and the gaps between them. Applied to depth 124, the bound and one direct evaluation leave at most **317,140,711** joins across 24 suffix pairs. A length-preserving use of the archived steering estimates also proves that every sufficiently large depth of the compatible parity admits a ratio hit for each fixed suffix orientation.

## Hypotheses

Use the definite-sheet seed \((2,1,1,-2)\), all 64 native J.5 addresses, chronological rows, pinching followed by trace-normalized squaring, and the fixed sheet-blind readout \(ZZ+ZX+XZ-XX\). Each word uses one retention \(c=1-\eta\). Its physical chart starts at \((R,s,t,h)=(3/4,0,0,0)\), and its DFA starts at 0 and accepts at \(0,2,4,10\). Use the archived positive-arm chart and invariant box \(|s|\le1/4,\ 0\le t\le M,\ |h|\le M\), where \(M=137/10000\). Other absolute score forms are at most 2. [Pinned DFA](../../8453-pell-global-tail-threshold.H1DC2RwT/landed-tree/experiments/ch39-omega-research/replay/ch39-folded-pell-native-language.md) [Pinned chart](../../8453-pell-global-tail-threshold.H1DC2RwT/landed-tree/experiments/ch39-omega-research/replay/ch39-folded-pell-fixed-retention.md#recurrence-and-terminal-matching)

Assume the full accepted fixed-strength depth-tail maximum equals \(T=196/25\) at the crossing \(\tau\) in the exact closed bracket
\[
\begin{aligned}
a&=0.1871010966621635361442339354994812366283408444686970436993084599703193,\\
b&=0.187101096662163536144233935499481236628340844486726034276229843177192744057248 .
\end{aligned}
\]
Use the R529 necessary terminal window \(J=[R_0/(1+2r),R_0(1+2r)]\), where \(R_0=1.00155661247005355152590421080527037820301919654065\) and \(r=4.627\cdot10^{-29}+3.4\cdot10^{-42}\). The depth-124 census assumes the R529 cover by 58 canonical length-74 suffixes and their mirrors, the 29 signed pair exclusions, and the outward inlet cut \([L_v,U_v]\) for each canonical suffix \(v\) conditional on \(R\in J\) at its end. The ratio bounds below hold throughout \([a,b]\). [R529 signed cut and window](../../sshx-r529-tight-signed-and-delivery.E22D2tGn/first-depth-87/proof.md) [R5322 finite relation](../../sshx-r532-depth101-and-gate-parity.PSvUmRzC/remaining-depths-mod-three/derivation.md)

## Exact ratio and tag conditions

Set \(e=(1-c)/(1+c),\ g=(1-e)^{-1},\ q=g/c\). Let \(K\) be the number of row-3 letters of a word \(w\) of length \(d\). Let \(\sigma_j\in\{1,-1\}\) denote its side rows in order, with \(1\) for row 1 and \(-1\) for row 2. Let \(b_j\) be the number of centers between sides \(j-1\) and \(j\) for \(j\ge2\).

The row ratio multipliers are \(c\) on 3 and \(g(1+\sigma eh)\) on a side. The corresponding updates of \(h\) are \(th\) and \(\sigma A(e+\sigma h)/(1+\sigma eh)\), where \(A=(e+t)/(1+et)\) on a side. The first side sees \(h=0\). Each side outputs nonzero \(h\) of its own sign because \(e>M\). The trace coordinate \(t\) is positive after a side and remains positive through any finite center run, so centers preserve the sign. Write \(H_{j-1}\) for the absolute output \(h\) of the preceding side and \(t_{j,i}\) for the inlet \(t\) at center \(i\) of gap \(j\). Then
\[
F(w)=\prod_{j\ge2}\left(1+\sigma_{j-1}\sigma_j eH_{j-1}
                           \prod_{i=1}^{b_j}t_{j,i}\right),
\qquad R(w)=\tfrac34 g^d q^{-K}F(w).
\]
Empty products are 1. Equivalently, apply the chronological matrices \(\operatorname{diag}(1,t)\) on 3 and \(\begin{pmatrix}1&\sigma e\\ \sigma A e&A\end{pmatrix}\) on a side to \((1,0)^{\mathsf T}\). The ratio of the second coordinate to the first equals \(h\) at each cut. The first coordinate at the end equals \(F(w)\). Each matrix uses \(t\) from the actual trajectory.

With
\[
\Theta(w)=\frac{d\log g+\log F(w)+\log(3/4)-\log R_0}{\log q},
\qquad \delta=\frac{\log(1+2r)}{\log q},
\]
the ratio window condition is exactly \(|\Theta(w)-K|\le\delta\). The rational check \(J_{\rm hi}/J_{\rm lo}<q\) gives \(2\delta<1\) throughout the bracket, so the phase interval contains at most one integer. A ratio hit requires that integer to equal the actual center count. Strict excess also requires the Bell score inequality.

The 48 pinned DFA edges switch parity class at every letter. Each of the 58 canonical suffixes sends the odd class to 10 and the even class to 14. Its mirror sends the even class to 4 and the odd class to 9. Thus an accepted physical suffix in this cover is canonical at odd depth and reflected at even depth. Reflection of a complete word exchanges side signs and flips \(h\) while preserving \(R,s,t,F\). A canonical computation at even depth gives the physical history by reflecting the entire word. [Native parity and suffix maps](../../sshx-r530-structural-classification.PRNsQqOe/rooted-depth-period/depth-arithmetic.md)

## Signed obstruction at every depth

The cap \(M'=0.01361\) on \(t,|h|\) is invariant from the zero transverse inlet for all strengths in the bracket. On a side the chart gives \(t'=(A^2+G^2Y)/(1+Z)\), where \(G=(e+\sigma h)/(1+\sigma eh)\) and \(0\le Y\le Z\), and \(|h'|=|AG|\). Both are bounded above by \(((e+M')/(1+eM'))^2<M'\). On a center both are bounded by the square of their common inlet cap. After \(b\) centers the cap is \((M')^{2^b}\). Thus the next side phase factor differs from 1 by at most \(e(M')^{2^b}\), with sign given by the product of the two neighboring side signs.

On adjacent sides, the preceding side outputs \(|h|\ge e(e-M)/(1-eM)\) using \(A\ge e\) and monotonicity of \(z\mapsto(e+z)/(1+ez)\). Exact uniform constants over the bracket are
\[
L_0=0.000954<e^2(e-M)/(1-eM),\qquad
U_0=0.001405>eM',\qquad U_1=0.00001912>e(M')^2 .
\]
For a word or native prefix with \(m\ge1\) sides, let \(z\) be the number of zero internal gaps and \(u\) the number of those gaps with equal neighboring side signs. Then
\[
(1+L_0)^u(1-U_0)^{z-u}(1-U_1)^{m-1-z}
\le F(w)\le
(1+U_0)^u(1-L_0)^{z-u}(1+U_1)^{m-1-z}.
\]
Multiplication by the baseline gives an all-depth obstruction when the resulting interval is disjoint from \(J\), or disjoint from the required suffix inlet cut for a prefix. It depends on ordered side adjacencies beyond the total row-3 count.

The R5322 offset also has all-depth drift. Write \(\Delta=d-3K,\ p=cg^2,\ \epsilon=0.001414\). Using \(g^3=pq\) and \(3(d-K)=2d+\Delta\) gives
\[
R(w)^3\ge (3/4)^3[p(1-\epsilon)^2]^d[q(1-\epsilon)]^\Delta.
\]
Both bases exceed 1. At \(d=151,\Delta=-1\), uniform rational lower bounds already exceed \(J_{\rm hi}^3\). Every hit at \(d\ge151\) therefore has \(d-3K\le-2\). Taking logarithms gives an upper bound on the offset that decreases linearly with \(d\) at each fixed strength.

## Depth-124 calculation

Even with word-independent per-side correction bounds, the minimum ratio at \(K=41\) exceeds \(J_{\rm hi}\) and the maximum at \(K=43\) is below \(J_{\rm lo}\). Replacing a side with a center reduces each bounding product. Thus \(K=42\) is necessary at depth 124. Each canonical R529 surviving suffix \(v\) then has a 50-row prefix with \(k=42-\#_3(v)\) centers and \(m=50-k\) sides.

The exact number of prefixes of class \((z,u)\) is
\[
2\binom{m-1}{z}\binom{k+1}{m-z}\binom{z}{u}2^{m-1-z}.
\]
Choose the zero gaps, place one center in every positive internal gap, and distribute the remaining centers among the positive gaps and both end gaps. Choose the first side sign, the \(u\) adjacent repeats, and the side-sign relation at each positive gap. Each prefix has exactly one physical orientation for its suffix pair. The signed phase interval times its baseline intersects the archived cut for only 24 of the 29 pairs. The retained classes contain 317,140,712 of the 2,389,419,341,829,465,555,599,360 joins with \(K=42\).

The R5322 example has canonical prefix \(3^{15}1^{35}\). In the physical mirror the exact outward prefix ratio lies in \((1.5877470499376129,1.5877470499376130)\), above the inherited cut upper endpoint rounded upward to \(1.5871804570385652\). The terminal ratio lies in \((1.0019141141025814,1.0019141141025815)\) throughout the strength bracket, above \(J\). This word lies in a surviving phase class. Its removal leaves at most 317,140,711 joins.

## Ratio hits at every sufficiently large compatible depth

Fix a single \(c\) in the pinned steering band and a finite continuation \(v\). The archived real steering estimates for root-0 loops \(D=31,\ W_m=32(31)^m,\ W_{m+1},\ G=21\) give asymptotic boundary log gains \(B<0,\ B_m<0,\ B_{m+1}<0,\ A>0\), respectively. Their combination \(\Delta_m=B+B_m-B_{m+1}>0\) tends to zero. In the boundary calculation \(\Delta_m=\log(f(\rho^m)/f(\rho^{m+1}))\), where \(0<\rho<1\) and \(f>0\) is strictly increasing.

After \(D^n W_m^j W_{m+1}^k\) the physical log ratio is \(C_m+nB+jB_m+kB_{m+1}+o(1)\) and the transverse state tends to \(z_{m+1}\) as \(\min(n,j,k)\to\infty\). The inverse inlet \(I_\ell(y,z)\) for \(G^\ell v\) has \(I_\ell(y,z)+\ell A\) bounded uniformly in \(\ell\) and is uniformly Lipschitz in \(z\). For \(y\) in the interior of a fixed finite log-ratio interval, the inverse images of the two endpoints have a positive distance from \(I_\ell(y,z)\) uniformly in \(\ell\) and in the inlet box. These estimates use geometric ratio decreases in the shrinking runs and backward geometric ratio decrease in the growing run. [Pinned drift, transient, and inverse estimates](../../8453-pell-global-tail-threshold.H1DC2RwT/landed-tree/experiments/ch39-omega-research/replay/ch39-folded-pell-all-tags-closure.md#steering-before-any-cut-tag)

Prescribe an arbitrary large number \(S\) of row pairs before \(v\). Choose \(m\) so that \(\Delta_m\) is smaller than the inverse margin. Set \(H=2m+4,\ T'=B+B_m+B_{m+1}<0\), choose \(N\) nearest to \(AS/(AH-T')\), and set \(\ell=S-HN\). Both \(N\) and \(\ell\) grow linearly with \(S\). Take
\[
(n,j,k)=(N+p,N+p,N-p).
\]
The three shrinking runs use \(HN\) pairs exactly because \(1+(m+1)-(m+2)=0\). Varying \(p\) preserves both depth and row-3 count. At \(p=0\) the ideal inlet log ratio plus \(\ell A\) is \(C_m+AS+(T'-AH)N\), bounded by the rounding choice. The target inverse inlet plus \(\ell A\) is also bounded. A bounded integer \(p\) makes their mismatch at most \(\Delta_m/2\). All three counts tend to infinity. The transient and inverse-inlet errors due to the transverse displacement tend to zero. Thus for every sufficiently large \(S\) the terminal log ratio lies in the chosen interval. The physical histories start at the seed and reach tag 0 before \(v\).

For any canonical length-74 suffix use row 2 followed by that suffix as the continuation, which reaches tag 10 from 0. For its mirror use the mirrored suffix as the continuation, which reaches tag 4 from 0. Choose an open interval in the interior of \(\log J\). This gives a ratio hit at every sufficiently large depth of each respective parity even for a fixed suffix pair. The sufficient depth bound can depend on \(c\), interval and suffix.

At the crossing there are misses with the same depth, center count, suffix and terminal tag as these hits. Let \(K_s=HN\). The variable prefix has \(K_s+2\ell\) sides. Its phase factor is at most \((1+U_1)^{K_s-1}(1+U_0)\), because successive shrinking sides have center gaps and the growing sides alternate after the first growing side. Replace that prefix by \(3^{K_s}1^{K_s+2\ell}\) and keep the fixed continuation. Its phase factor is at least \((1+L_0)^{K_s+2\ell-1}\). The baseline factors coincide, and the fixed continuation multiplies each phase by a factor between \((1-U_0)^{|v|}\) and \((1+U_0)^{|v|}\). Since \(L_0>U_1\), the replacement ratio divided by the hit ratio tends to infinity. It misses above \(J\) for all sufficiently large \(S\) while the suffix parity gives the same native terminal tag. The ratio conclusions apply at a single strength and do not decide the strict Bell sign.

## Replay and bounded open point

From this scratch directory compare the checker output with the original receipt.

~~~sh
set -o pipefail
python3 -IBS verify_phase_word.py | cmp - phase-word-receipt.json
~~~

The receipt binds the R529 and R5322 inputs and all seven original joined batch reports. The checker verifies 70 carrier/status bindings, all 48 DFA edges and suffix actions, the rational bounds, the depth-124 class counts, the original outward-grid anchor evaluation, and exact phase matrix and reflection identities on 121 short words. The all-depth conclusions follow from the proofs above. [Checker](verify_phase_word.py) [Receipt](phase-word-receipt.json)

**Open point.** At depth 124, does any of the at most 317,140,711 surviving physical root-0 joins reach \(J\) at \(\tau\)? These joins have \(K=42\), a 50-row prefix, one of the 24 surviving length-74 suffix pairs, and physical terminal tag 4.
