# A one-loop third-turn test after selecting three light levels at every charge

Use the same pair of clock angles $p,q$ for the magnetic shell spectrum and the holonomies of its oriented paths. Select configurations with exactly three light levels at each of the five charges $1,2,3,4,6$ under the native cut $\lambda|\lambda-c|<9$ and the fourth strictly above the cut. Use the unit-conductance model or the stated radial corrections above zero height $10000$. Before selection the two unit-winding triangle holonomies have independent Haar phases under the limiting clock law. [Five-charge cut and radial scope](ch39-gauge-coset-torus-area.md) · [Actual winding triangles](ch39-proton-clock-word-triality.md)

Subdivide the entire two-clock torus into squares, starting at $32^2$. For each charge use the certified inertia intervals on the **whole square** to bound the count. Remove a square whenever three lies outside one of those intervals and subdivide the surviving squares. At $256^2$ exactly 948 squares survive. In either coordinate their zero-based bin indices are precisely $0$ through $9$, $118$ through $137$, and $246$ through $255$. The surviving squares may include false positives, so their projections give a support bound. Each selected angle is within $5\pi/64$ of either zero or $\pi$ modulo $2\pi$. [Projection replay](ch39-gauge-selected-triality.py)

For either unit-winding triangle of the preceding construction, write its phase as $H=e^{i(\beta+p)}$ or $e^{i(\beta+q)}$, with $\beta$ the fixed geometric offset. The centers of the two allowed arcs are $\pi$ apart. Shifting both by $2\pi/3$ brings their centers no closer to the original centers than $\pi/3$. The original arcs and their translates are therefore at angular distance at least
$$
 \pi/3-2(5\pi/64)=17\pi/96.
$$
For **any** probability weighting supported on this selection, the one-site phase law and its third-turn translate have total variation distance one. Even if each possible angular reading has error bounded by a fixed $\eta<17\pi/192$, the two enlarged supports are still disjoint. The bounded charged observable $H^2$ gives a separate consequence,
$$
 \operatorname{Re}\!\left(e^{-2i\beta}\,\mathbb E[H^2]\right)
 \ge\cos(5\pi/32)>0.88192 .
$$
These conclusions persist under any further nonempty selection by the gauge-coupling fit. The uniform inner square guarantees examples for all electroweak inputs in the specified box. A law of primary current phases requires a derivation of their dependence on the same clocks and paths. [Simultaneous fit with positive inner area](https://github.com/the-omega-institute/trureturing-experiments/blob/20eb363622ab00e722e2ed134b3e770c72c30193/experiments/ch39-omega-research/replay/ch39-gauge-joint-area.md)
