# Walsh whitening at threshold for unequal-trace observers

Run `python3 ch39-unequal-trace-whitening.py` from this directory. The exact replay verifies all eight Walsh labels for axial, oblique, and transverse physical observers at a common rapidity. The supplied carried-clock encoding and single-copy Walsh targets are the ones used in the earlier experiments. [Feasibility #1091](https://github.com/the-omega-institute/trureturing-experiments/pull/1091) · [Equal-trace threshold #1099](https://github.com/the-omega-institute/trureturing-experiments/pull/1099)

## Prepared states and threshold acceptance

Fix \(0<\eta<1\), \(P=1-\eta/2\), and \(L=(2-\eta)/\eta\). In the clock midpoint frame write \(h_\pm=aI\pm cX\), with \(a^2-c^2=1\), \(c>0\), and \(4c^2=L+L^{-1}-2\). Equivalently \(a+c=L(a-c)\). A future unit timelike observer has positive determinant-one matrix \(O=o_tI+\mathbf o\cdot\boldsymbol{\sigma}\). Write \(o_x\) for the component along the clock half-difference. The two unnormalized records in this observer's frame are \(G_\pm=O^{-1/2}h_\pm O^{-1/2}\), of trace \(T_\pm=2(ao_t\mp c o_x)\). Prepare the side densities \(\sigma_\pm=G_\pm/T_\pm\). The projective spectral ratio is invariant under these congruences and normalizations, so all observers remain at the whitening threshold.

The retaining reduction applies because both side densities have full rank and the target saturates the minimum wrong-spectator fraction. Symmetrize over spectator labels to use one effect \(F_+\) and one effect \(F_-\) for each measured spin. The exact spin-balance equations for the true \(+\) and \(-\) inputs are \(\operatorname{tr}(G_+F_-)=L\operatorname{tr}(G_+F_+)\) and \(\operatorname{tr}(G_-F_+)=L\operatorname{tr}(G_-F_-)\). Each equation cancels the corresponding common scalar \(T_\pm\). The positive rank-one slacks \(C_\pm=G_\pm-G_\mp/L\) then have opposite expectations on their respective accepting effects. Both expectations must vanish. [Retaining reduction #1083](https://github.com/the-omega-institute/trureturing-experiments/pull/1083)

The kernel of \(C_\pm\) is the line of \(v_\pm=O^{1/2}|\mp\rangle_X\). These vectors obey \(\|v_\pm\|^2=o_t\mp o_x\) and \(\langle v_\pm,G_\pm v_\pm\rangle=a-c\). Positivity restricts \(F_\pm\) to the corresponding line, and the balance equations require their unnormalized matching weights to agree. Thus \(F_\pm=m v_\pm v_\pm^\dagger\) for a common \(m>0\). The probability for every label with true spin \(s\) is
\[
 S_s(m)=\frac{2P(a-c)m}{T_s}.
\]

## Optimal scales and observer orientation

A joint operation may use either acceptance effect conditional on the measured specimen spin. The only remaining constraint is \(F_\pm\le I\) individually, so the optimal common scale is \(m_{\rm joint}=1/(o_t+|o_x|)\). With a fixed side-first measurement, a common both-accept effect must be dominated by both \(F_\pm\). The kernel rays are distinct because \(O^{1/2}\) is invertible, so that common effect vanishes. The remaining condition is \(F_++F_-=mO\le I\), giving \(m_{\rm side}=1/(o_t+\|\mathbf o\|)\). Choosing the largest scale therefore optimizes both input probabilities at once. The optimal worst-label success in either order is
\[
 S_{\min}
 =\frac{P(a-c)m}{a o_t+c|o_x|},
\]
with its corresponding scale. The two orders agree exactly for \(|o_x|=\|\mathbf o\|\), the axial observer orientations, including the midpoint at zero rapidity.

For a fixed nonzero rapidity, \(o_t\) and \(\|\mathbf o\|=\sqrt{o_t^2-1}\) are constant. The worst-label success for each order strictly decreases as \(|o_x|\) increases and is maximal for transverse observers. Both optimal values at nonzero rapidity are below the midpoint values. An axial observer maximizes the spectral asymmetry at that rapidity and closes the ordering gap.

A passive change of spin coordinates applies a common congruence to \(O,h_\pm\), preserving both generalized trace weights \(T_\pm=\operatorname{tr}(O^{-1}h_\pm)\). A physical observer change varies \(O\) with the clocks held fixed. For \(o_x\ne0\), the two prepared densities have different determinants \(T_\pm^{-2}\) and thus different spectra. A fixed initial side qubit followed by the branch-unitary controller of #1092 supplies a common spectrum, so those two densities fall outside that preparation model. [Controlled-unitary record #1092](https://github.com/the-omega-institute/trureturing-experiments/pull/1092)

## Exact oblique control

For \(\eta=2/5\) take \(a=5/4\), \(c=3/4\), and the oblique observer \(O=(5/3)I+(4/5)X+(16/15)Z\). Its trace weights are \(T_+=89/30\) and \(T_-=161/30\). The joint operation succeeds with probabilities \(360/3293\) and \(360/5957\) for the two true spins, and the side-first operation succeeds with \(8/89\) and \(8/161\). The replay checks the exact normalized outputs and compares with axial and transverse observers at the same rapidity. Its rational computation uses \(O^{1/2}=(O+I)/\sqrt{\operatorname{tr}O+2}\), whose square-root denominator cancels in congruence.
