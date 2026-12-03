# The grounded 19:1 shell separates two actual zeros with overlapping geometric returns

The two positive zeta zeros with multiplicity ordinals **2,852,211,511** and **766,838,725,799** share a possible five-return observation when each reading has absolute error at most $10^{-5}$. The existing neutral grounded shell has an exact top-to-bottom eigenvalue ratio $19:1$. Its normalized real Mellin readout at the two zeros is approximately $-0.882453126129$ and $+0.826326457425$. Their strict separation exceeds $1.70$. Together with the published census, this sixth reading identifies the reference ordinal 2,852,211,511 within $(0,300\,000\,000\,000]$. [Five-return census](https://github.com/the-omega-institute/trureturing-experiments/blob/ff96ff0f69548b4e759fb0ce6e395c471e931b14/experiments/ch39-omega-research/replay/ch39-shell-zero-alias-height-300b.md)

## Two zeta zeros and a shared five-return reading

The replay evaluates the all-strip count $N(t)$ and the real Hardy $Z(t)=e^{i\vartheta(t)}\zeta(1/2+it)$ at each exact endpoint. The count increases by one in each cell. Hardy $Z$ has strict signs $(-1,+1)$, so the zero in each cell is on the critical line and has multiplicity one. The reference cell also strictly encloses the narrower dyadics from the pinned outer gauge data, whose Hardy signs are independently checked. The alias cell agrees with the original hybrid part 825, whose raw SHA-256 and internal commitment agree with the published census. All endpoints in the table are multiplied by $2^{-52}$.

| Ordinal | Left tick | Right tick | $N(t)$ at the ends |
| --- | ---: | ---: | --- |
| 2,852,211,511 | 4512085085374660267600152 | 4512085085374660267600153 | 2,852,211,510 and 2,852,211,511 |
| 766,838,725,799 | 934484258580389246494100978 | 934484258580389246494100979 | 766,838,725,798 and 766,838,725,799 |

The original Hermitian hopping matrix uses unit edge amplitudes with the published Berry and clock phases. The five readings are its raw cubic diagonal entries at sites $0,6,9,11,14$. Multiply the $19\times19$ matrix directly at both certified height intervals. The maximum absolute coordinate difference lies in $(0.00001912202918,0.00001912202931)$, below $2\cdot10^{-5}$. The certificate gives an exact shared observation on the $2^{-44}$ lattice and checks that it is strictly within $10^{-5}$ of both values in every coordinate. In general the five closed error boxes intersect exactly when the maximum coordinate difference is at most $2\cdot10^{-5}$. Necessity follows by the triangle inequality, and the coordinatewise midpoint gives sufficiency. [Reference dyadics](https://github.com/the-omega-institute/trureturing-experiments/blob/688242e13c1839bb6661f45864855ebe06b970bf/experiments/ch39-omega-research/replay/ch39-outer-actual-zero-exact-gauge.json) · [Hopping matrix](https://github.com/the-omega-institute/trureturing-experiments/blob/b0ad5e756167bdccf9670916d32b80f50c5a932c/experiments/ch39-omega-research/replay/ch39-arc-relative-determinant.py) · [FLINT zero-count contract](https://flintlib.org/doc/acb_dirichlet.html#c.acb_dirichlet_zeta_nzeros)

## Exact shell ratio and Mellin transport

Take the original unweighted graph on the nineteen sites and ground the pole $(17,17,17)$. Each of the eighteen outer sites has a unit edge to that pole. If $A$ is the outer graph Laplacian and $\bar A$ the outer complement Laplacian, the grounded Laplacian is $B=A+I$. Its constant outer mode has eigenvalue $1$. On its orthogonal complement,
$$
B=19I-\bar A,\qquad A+\bar A=18I-\mathbf 1\mathbf 1^\top.
$$
The complement is positive semidefinite, and the exact characteristic polynomial and kernel dimensions verify the top eigenvalue $19$ of multiplicity three. They also verify the levels $11,17$ of multiplicity three. The ratios $11/1,17/1$ therefore give grounded controls. Prime $2$ supplies an arithmetic control. [Pre-existing grounded spectrum](https://github.com/the-omega-institute/trureturing-experiments/blob/0f66ffb57accee8b1a209ce261d3259de86f0de1/experiments/ch39-omega-research/replay/ch39-grounded-shell-prime-transitions.md)

For spectral projections $P_p,P_1$ of $B$, orient a transition as $X=P_p X P_1$. The action $B^{-s}XB^s$ multiplies that block by $p^{-s}$. Equivalently, for the full unit graph Laplacian $L$, the common outer subspace perpendicular to the constant mode cancels in the relative spectral trace. The two remaining full modes have eigenvalues $0,19$, and the remaining grounded mode has eigenvalue $1$. Omitting the full zero mode gives $1+\operatorname{Tr}'L^{-s}-\operatorname{Tr}B^{-s}=19^{-s}$. Both forms use the exact ratio from the geometry, with no parameter fitted to the two zeros.

For a critical-line zero $\rho=1/2+i\gamma$, the oriented Mellin readout is $p^{-\rho}=p^{-1/2}U_p(\gamma)$, where $U_p(\gamma)=e^{-i\gamma\log p}$. The normalized cosine is $\Re U_p$. The reverse orientation conjugates $U_p$. The table gives rounded values. Its certified complex components and distances, including those in the $p^{-\rho}$ normalization, are in the JSON.

| Prime | Reference $U_p$ | Alias $U_p$ | Cosine gap | Unit complex distance |
| ---: | ---: | ---: | ---: | ---: |
| 2 | $-0.720785-0.693158i$ | $+0.007470+0.999972i$ | 0.728255 | 1.843108 |
| 11 | $+0.752768+0.658286i$ | $+0.485235-0.874384i$ | 0.267533 | 1.555843 |
| 17 | $-0.651180-0.758924i$ | $-0.408562+0.912731i$ | 0.242617 | 1.689169 |
| 19 | $-0.882453-0.470400i$ | $+0.826326+0.563191i$ | 1.708780 | 1.997058 |

Write $c_*,c_a$ for the two cosines at 19 and $G=c_a-c_*$. Arb certifies $1.7087795835542<G<1.7087795835544$. With independent closed absolute error radii $e_*,e_a$, the sixth intervals are disjoint exactly when $e_*+e_a<G$. In particular, both radii may be strictly below $G/2\approx0.854389791777$. At equality the intervals touch, and the five geometric intervals already share a point, so the combined closed boxes also touch. For a reproducible fixed rule, both radii may be $109/128$, with decision threshold $-7/256$. The sign test uses zero as its threshold. It is guaranteed for both zeros when the common error is strictly below $c_a\approx0.826326457425$, with the exact per-zero lower bounds $225/256$ and $105/128$ certified in the replay. For a unit complex reading with Euclidean error, the same sum-of-radii rule uses complex distance $1.997057738503\ldots$. At 19, the raw weighted readout $19^{-\rho}$ scales that distance by $1/\sqrt{19}$ to $0.458156466660\ldots$. [Dyadic certificate](ch39-prime19-zero-alias.json)

## Uniqueness at the original finite height

Take the observations of the reference ordinal, allowing absolute error $10^{-5}$ in each raw return and absolute error $109/128$ in the sixth normalized cosine. Compare with the same closed error boxes for every other positive zero of height at most $300\,000\,000\,000$. Below and at $1\,100\,000\,000$, the pinned nearest-neighbor certificate gives a lower bound of more than $2.95\cdot10^{-5}$. From $1\,100\,000\,000$ through $300\,000\,000\,000$, the public 1,196-strip census lists only ordinal 766,838,725,799 in the five-return compatibility set. The sixth reading eliminates that ordinal by the strict gap above. The admissible set relative to the reference box is therefore exactly $\{2\,852\,211\,511\}$. The same proof holds for a common sixth error strictly below $G/2$. [Low-height certificate](https://github.com/the-omega-institute/trureturing-experiments/blob/7c3fa614bab5b3b8a351c55cc3b3a1bc02b5052c/experiments/ch39-omega-research/replay/ch39-raw-moment-zero-id.md) · [Continuation certificate](https://github.com/the-omega-institute/trureturing-experiments/blob/ff96ff0f69548b4e759fb0ce6e395c471e931b14/experiments/ch39-omega-research/replay/ch39-shell-zero-alias-height-300b.json)

This is a written finite inference from the published census and independently replayed Arb pair bounds. The replay checks the census pin, contiguous coverage, reported hits and commitments. The census supplies the prior strip computations and uses its pinned critical-line theorem for hybrid window exclusions. The inference concerns the reference ordinal under the specified finite zero prior and calibrated observables. All four common-action problems remain open. They still require the gauge thresholds and Higgs scale, four-dimensional chirality and family count, flavor and baryon selection rules, and the gravitational continuum limit and scales to follow from the same unfitted microscopic action. [Census evidence model](https://github.com/the-omega-institute/trureturing-experiments/blob/ff96ff0f69548b4e759fb0ce6e395c471e931b14/experiments/ch39-omega-research/replay/ch39-shell-zero-alias-height-300b.md) · [Chapter 39 research map](../../README.md#统一问题研究图谱)

## Replay

Use Python 3.12, python-flint 0.9.0 and FLINT 3.6.0. Run from this experiment directory. The fetch mode reads five SHA-256-pinned files totaling under 500 kB. Offline mode takes those files in one directory. The optional part-825 argument additionally verifies the original 54 kB receipt against both published commitments. Readout and error enclosures in the JSON use signed integer endpoints times $2^{-44}$, except the height cells, which specify $2^{-52}$.

~~~sh
python3 -B ch39-prime19-zero-alias.py --fetch | diff - ch39-prime19-zero-alias.json
python3 -B ch39-prime19-zero-alias.py --inputs ./pins --part-825 ./part-0825.json \
  | diff - ch39-prime19-zero-alias.json
~~~

[Replay program](ch39-prime19-zero-alias.py) · [Dyadic certificate](ch39-prime19-zero-alias.json)
