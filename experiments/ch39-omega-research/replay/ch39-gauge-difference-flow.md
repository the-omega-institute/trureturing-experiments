# All fourteen joint crossing readouts differ at common inputs

Fix the fourteen spectra, the joint electroweak input box and the unique three-way crossing $(L_n,a_n)$ for each spectrum in the [scale rectangle](ch39-gauge-ew-box.md). At a crossing of spectrum $n$, use precisely the same scale, low-energy electroweak inputs and low-energy strong coupling to evaluate spectrum $m$. For every $m\ne n$,

$$
\max\bigl(|A_1^{(m)}-A_2^{(m)}|,|A_3^{(m)}-A_2^{(m)}|\bigr)>0.00009 .
$$

This separates all 91 unordered spectrum pairs, including the six whose independently enclosed [scale and coupling rectangles](ch39-gauge-joint-readout.md) overlap. Hence for every common electroweak input the fourteen ordered readouts $(L_n,a_n)$ are distinct. The displayed margin is in inverse-coupling gaps evaluated on the rival trajectory at the reference crossing.

Let $Z$ consist of the three inverse gauge couplings and the logarithms of the three third-family Yukawa couplings. Comparing two spectra from the same low-energy state gives $\Delta=Z_m-Z_n=0$ initially. Split at the union of both threshold sets. On each smooth segment define $q=F_m(Z_n)-F_n(Z_n)$, where $F_m,F_n$ are the segment velocity fields. With $J_m$ the rival Jacobian, the exact difference satisfies

$$
\Delta'=q+\left(\int_0^1 J_m(Z_n+u\Delta)\,du\right)\Delta .
$$

The forcing $q$ has zero Yukawa components. Its three gauge components contain the one-loop coefficient difference and the two-loop gauge-matrix difference evaluated on the reference trajectory. In particular, before the first threshold both flows coincide exactly. On a step of length $d$, the replay encloses $\Delta$ by its initial enclosure plus $[0,d]q$ and a symmetric padding. It encloses the Jacobian on all straight lines between the reference and candidate rival states. It then verifies that $d$ times each component of the Jacobian drift fits strictly inside the padding. This both validates the step and encloses its terminal state. Continuity carries the difference through each fixed threshold.

On any step where the reference can have both gauge gaps zero, the rival gaps at that zero equal $\Delta_1-\Delta_2$ and $\Delta_3-\Delta_2$. Checking their whole-step enclosures gives the displayed lower bound for all 182 ordered comparisons. The smallest lower bound obtained by this discretization exceeds $0.0000900764$ and occurs for reference 12610 and rival 11934. Run `python3 ch39-gauge-difference-flow.py` with Python 3.12 and python-flint 0.9.0. [Paired flow replay](ch39-gauge-difference-flow.py)
