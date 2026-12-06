# Can a selective path record supply a causal gravitational source?

Section 39.13 has diagonal entries $p_i=\psi_i^2/\|\psi\|^2$ in eight slots. Its pinching channel $\Phi_\eta(\rho)=(1-\eta)\rho+\eta\Delta(\rho)$ preserves every $p_i$. To get a testable mass-source law, add a physical map from labels to specified disjoint spatial cells, a total mass $M$, and a rule that each run starts with mass profile $Mp$ and has profile $Mq_h$ after reporting outcome $h$. The world operator alone specifies none of the distances, durations, or independent mass readings needed for this test. [Chapter §39.13](https://github.com/the-omega-institute/trureturing-books/blob/394602c00cfee0f6b3d5fd23bc67113b30fe65d3/books/quantum-geometry/zh/ch39-s43-world-operator-complementarity-and-quantum-gravity-closure.md)

## The causal budget of an outcome

Let $iRj$ mean that a causal trajectory could carry material from initial cell $i$ to final cell $j$ in the measurement window. For every set of final cells $B$, let $R^-B$ contain all its possible source cells. Assume a conserved positive mass current with future-causal flow and a closed, fully accounted budget. The largest unsupported fraction of a proposed final profile is
$$
D_R(p,q)=\max_B\{q(B)-p(R^-B)\}.
$$
It vanishes exactly when a causal coupling exists on the discrete graph. More generally, $1-D_R$ is the maximum fraction that can be coupled on allowed edges: connect a source to initial vertices with capacities $p_i$, connect allowed edges with unbounded capacity, and connect final vertices to the sink with capacities $q_j$. A minimum cut has capacity $\min_B[p(R^-B)+1-q(B)]$. A positive deficit excludes this source law for these cells even if the graph conservatively includes extra edges. A feasible cell coupling certifies only consistency at the resolution of the graph.

The zero-deficit case also follows from the repository's frozen finite ordered Strassen theorem. Put the initial and final vertices in a two-layer poset, with cross-layer order $R$ and otherwise only equality. Extend the two measures by zero to the other layer. Upper-set inequalities become the causal neighborhood inequalities by taking complements. Strassen supplies a coupling supported on the order. In a globally hyperbolic continuum, Miller relates causal couplings on all slices to a measure on causal trajectories and to a continuity equation. Ordinary stress-tensor conservation does not alone supply this scalar current on arbitrary time-dependent metrics. Rest-mass or number conservation with causal velocity suffices, as does positive conserved Killing energy under its additional hypotheses. [Frozen declaration](https://github.com/the-omega-institute/trureturing/blob/478028c4e6b30a52cb954462a7def18b5f3e15e6/D5/S3/Analytic/Probability/FiniteOrderedStrassen.lean#L539) · [Freeze record](https://github.com/the-omega-institute/trureturing/blob/478028c4e6b30a52cb954462a7def18b5f3e15e6/Golden/Frozen/state/D5/S3/Analytic/Probability/FiniteOrderedStrassen.lean.json) · [Causal evolution and continuity](https://arxiv.org/abs/2104.02552)

For eight ideal point cells on the vertices of a cube of side $\ell$, local flat coordinates and a window $T$ allow Hamming distances $k$ satisfying $k\ell^2\le(cT)^2$. Starting uniformly and assigning all final mass to a selected vertex gives deficits $7/8,1/2,1/8,0$ as the reachable shells grow from zero to three. If only the identity edges are available, $D_R=\frac12\sum_i|q_i-p_i|=\mathrm{TV}(p,q)$. For a sharp path measurement the expected deficit is $1-\sum_i p_i^2$, equal to the chapter's linear entropy at complete pinching of a pure seed. The equality links two numbers under the proposed source interpretation. A classically hidden but stationary path label gives exactly the same posterior update with zero physical transport upon revealing the label.

## What the same channel allows a record to say

Write $s=1-\eta$. The path-preserving isometry $|i\rangle\mapsto|i\rangle|e_i\rangle$ realizes the channel when the unit marker vectors have pairwise overlap $s$. A measurement of this environment is described by positive effects $E_h$ summing to identity. Its record has joint probability $p(i,h)=p_i\langle e_i|E_h|e_i\rangle$ and posterior $q_h$. Tracing over all records restores $p$. The calculation below allows every such measurement on the pure marker, with no pre-existing correlation to the input path. Access to only part of the marker can lower the attainable maximum.

For two paths of probabilities $p,1-p$, the largest average $\mathrm{TV}(p,q_h)$ is $2p(1-p)\sqrt{1-s^2}$. Indeed the average is $p(1-p)$ times the sum over outcomes of the absolute difference between the two conditional record distributions. Measuring the positive and negative eigenspaces of the difference of the two pure marker states attains their trace norm. In particular, on the equal Bell seed the square of the maximal average deficit is half the chapter's linear entropy $\eta(2-\eta)/2$. This is the binary which-path distinguishability relation in the normalization used here. [Which-path distinguishability](https://doi.org/10.1103/PhysRevLett.77.2154) · [Atomic marker and fringe experiment](https://doi.org/10.1103/PhysRevLett.81.5705)

For eight equal paths at half pinching, the **sharp range is $[0,841/1280]$**. A record of random diagonal phase flips is independent of the path and attains zero. An instrument that with probability $1/2$ reveals the path and otherwise reports an idle outcome gives $7/16$. Both implement the same channel. Random choice between valid instruments with the choice included in the record interpolates their expected deficits.

To prove the upper bound, let $G$ be the eight-dimensional Gram matrix with diagonal one and off-diagonal $1/2$, and take $|e_i\rangle=G^{1/2}|i\rangle$. For a posterior, total variation is the maximum excess over a subset of paths. Group record outcomes by a maximizing subset $S$ and write its coordinate projector as $P_S$, $a=|S|/8$. The reward operators are $A_S=G^{1/2}(P_S-aI)G^{1/2}/8$. Every Hermitian $Y\ge A_S$ bounds the expected reward by $\operatorname{tr}Y$. With $P$ the projector onto the uniform vector, choose
$$
Y=G^{1/2}[xP+y(I-P)]G^{1/2}/8,\qquad x=5/16,\quad y=11/10.
$$
For $0<|S|<8$, compress $P_S-aI$ to the uniform vector and the normalized centered indicator of $S$. Its diagonal there is $(0,1-2a)$ and its off-diagonal is $\sqrt{a(1-a)}$. On the remaining within-group contrasts its eigenvalues are $1-a$ and $-a$ when those subspaces exist. Thus the only nontrivial determinant to check is $x(y-1+2a)-a(1-a)$. For $|S|=1,\ldots,7$ these are $0,0,1/32,3/32,3/16,5/16,15/32$. The empty and full rewards vanish. Since $G$ has eigenvalues $9/2$ and $1/2$ (multiplicity seven), the bound is $[(9/2)x+(7/2)y]/8=841/1280$.

An explicit record attains this value. Use one diagonal Kraus operator for each singleton or pair $S$. For size $k$, assign its orbit total probability $w_k$. Let its unscaled amplitude vector $v_S$ have one value inside $S$ and another outside. Normalize the diagonal Kraus amplitudes to $\sqrt{8w_k/(\binom{8}{k}\|v_S\|^2)}\,v_S$. The two choices are

| $k$ | Inside to outside amplitude | $w_k$ | Posterior TV |
|---|---|---|---|
| 1 | $49:9$ | $5883/8000$ | $145/212$ |
| 2 | $27:7$ | $2117/8000$ | $85/146$ |

Summing all 36 entrywise Kraus products gives unit diagonal and every off-diagonal $1/2$. Thus these are normalized measurement branches of precisely the stated channel. Each $S$ collects all positive posterior excess for its record. Their weighted total is $841/1280$, reaching the upper bound. For comparison the output linear entropy is $21/32$, smaller by $1/1280$. The marker geometry also occurs in symmetric quantum-state discrimination. Its usual guessing-probability and Shannon-information objectives differ from this posterior total-variation objective. [Symmetric marker ensemble](https://arxiv.org/abs/0905.0510)

### Increasing the available travel time

Allowing transport changes the record that maximizes the average unsupported fraction. At half pinching the sharp values for the same cubic arrangement are

| Reachable from each vertex | Largest $\mathbb{E}_h D_R(p,q_h)$ | An attaining record |
|---|---:|---|
| Only itself | $841/1280$ | Singleton and pair records above |
| Also its three edge neighbors | $7/24$ | Singleton amplitude ratio $7:1$ with total weight $7/9$, otherwise idle |
| Also its three face diagonals | $49/768$ | Singleton amplitude ratio $49:1$ with total weight $301/576$, otherwise idle |
| All eight | $0$ | Every record |

For a cut $S$, write $b=|R^-S|/8$. The reward operator now uses $P_S-bI$. The contrast block of the dual slack has diagonal entries $x+b-a$ and $y+b+a-1$, and squared off-diagonal $a(1-a)$. The within-set and outside-set contrast conditions are $y\ge1-b$ and $y\ge-b$ whenever the respective subspaces exist. For the edge-neighbor case choose $(x,y)=(0,2/3)$, and for the face-diagonal case choose $(0,7/48)$. The replay checks positivity on every one of the 256 subsets in each geometry. Tracing the dual gives $7y/16$ in both cases.

For the lower bounds the idle record is proportional to the identity. For each singleton record use the stated amplitude ratio and uniform probability within its orbit, normalized as above. The attained posterior exceeds the causal supply of its singleton by $7/8-1/2$ or $2401/2408-7/8$, respectively. Averaging with the idle branch gives the displayed dual value. This supplies four distinct timing regimes for a fixed quantum channel under the proposed source law.

## What observations could exclude the source law?

Mass must be measured in the same outcome-conditioned ensemble at both times, or the common objective initial profile must be independently established for every run. The ordinary difference between an undisclosed prior and a disclosed posterior can be arbitrarily large for stationary matter. In a physical test use a lower bound on final mass in $B$ and an upper bound on initial mass in the entire possible causal past, enlarged for cell extent, time and localization error. Include any allowed inflow, conversion or apparatus contribution. A positive gap with simultaneous uncertainty control rules out that budget. If the strongest cut is selected from data, its uncertainty must cover that selection. A retarded gravitational response and a calibrated inverse model are required if fields or clocks are used to infer local mass. A single static acceleration or atomic fringe does not resolve both profiles.

There is also a budget for a proposed local compensator. With only identity edges, the same positive hidden stock in cell $i$ before every outcome must cover $M[\max_h q_h(i)-p_i]_+$ if it may convert locally into the tagged mass. This bound is attainable as a bookkeeping model by keeping the total in each cell equal to the larger of the initial and maximal tagged amounts. For eight equiprobable sharp outcomes it requires $7M$ of total extra stock, compared with $7M/8$ of unsupported mass in one branch. It leaves all total cell masses fixed. A field coupled to all this stock would respond to the totals. The model therefore needs a specified physical observable distinguishing the tagged component. The source rule, a qualifying pair of mass measurements and a dynamics for the metric remain open. [Classical-source gravimetry](https://doi.org/10.1038/s41586-021-03250-7) · [Newtonian stochastic-source model](https://doi.org/10.1103/PhysRevD.93.024026) · [Experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/987)

The Python standard-library replay enumerates the 36 measurement records and all 64 channel entries, checks the dual blocks in rational arithmetic, and tests the causal cuts.

~~~sh
python3 experiments/quantum-geometry/replay/world-operator-causal-mass.py
~~~

## Can a continually updated posterior be the local source?

In a fixed inertial laboratory put the two sites at $x=0,L$ and choose $f(x)=\min(1,\max(0,x/L))$. The normalized mass reading $X=\int f\,d\mu$ equals the right-site fraction for matter supported at the endpoints. The definition also includes matter in flight. For a closed positive current with causal trajectories, $|f(x(t+h))-f(x(t))|\le ch/L$ on every trajectory. Integrating gives $|X(t+h)-X(t)|\le ch/L$ on each realization. This argument measures mass on laboratory time slices. Its use for a gravitational probe requires a model of the probe's retarded response. [Causal measures](https://arxiv.org/abs/2104.02552)

Consider one quantum nondemolition binary readout of duration $h$ with $P(+|R)=(1+e)/2$ and $P(+|L)=(1-e)/2$. Use positive diagonal Kraus amplitudes equal to the square roots of the two likelihood rows. The unselected coherence multiplier is $s=\sqrt{1-e^2}$. From a balanced input each readout has probability $1/2$, with posterior $p_\pm=(1\pm e)/2$. Identifying the source reading $X$ with this posterior before and after the measurement predicts a change of magnitude $e/2$ on either outcome. For example, $e=3/5$ retains $4/5$ of the coherence. At $ch/L=1/8$ this exceeds the transport budget by **$7/40$ of the normalized mass reading**. A simultaneous independent uncertainty bound on the difference must be smaller than that margin for the ideal observation to exclude the joint assumptions. If the initial and final values share the error allowance equally, each absolute error must be below $7/80$. The time window must include preparation of the initial source and any earlier motion allowed by the model. Strict endpoint support at both times strengthens this test because no path can change endpoints in less than $L/c$.

For an instrument family with $s(h)=e^{-\gamma h}$ and the calibrated efficient binary readout above, the margin is
$$
g(h)=\tfrac12\sqrt{1-e^{-2\gamma h}}-ch/L .
$$
For $\gamma>0$ it is strictly concave, positive at sufficiently short positive times and negative at long times. Put $b=\gamma L/c$. The unique maximizer obeys $b(1-e_*^2)=2e_*$, so
$$
e_* = \frac{b}{1+\sqrt{1+b^2}},\qquad h_* = -\frac{\log(1-e_*^2)}{2\gamma}.
$$
For $b\ll1$, $h_*\sim\gamma L^2/(8c^2)$ and $g(h_*)\sim b/8$. A minimum resolvable bin $h_{\min}>0$ replaces $h_*$ by $\max(h_*,h_{\min})$ when optimizing over available durations. With $L=1$ metre and $\gamma=1$ per second, the ideal optimum is about $1.39\times10^{-18}$ seconds and the maximum margin about $4.17\times10^{-10}$. Both the calibrated instrument and the independent source readout would need to resolve that scale to exploit this optimum. Integrating a continuous noisy signal and recording its sign can give a different likelihood. Fringe decay alone does not determine the information actually read out. The finite-bin inequality can use the directly calibrated $e$.

For an arbitrary right-site prior $p$, Bayes' rule gives zero conditional mean increment and
$$
\mathbb E[(\Delta p)^2\mid p]=\frac{4e^2p^2(1-p)^2}{1-e^2(2p-1)^2}.
$$
This holds for $0\le e<1$, including pure priors. Repeated independent instruments with $e^2=1-e^{-2\gamma h}$ have local variance rate $8\gamma p^2(1-p)^2$. Their diffusion limit has innovation $dp=\sqrt{8\gamma}\,p(1-p)\,dW$. Its quadratic variation on $[0,T]$ is the integral of that rate. A causal source reading above has zero quadratic variation, since the sum of squared increments over a partition of mesh $h$ is at most $(c/L)^2Th$. Assigning the diffusive posterior to the instantaneous source throughout an interval is therefore incompatible with the stated causal current for an interior prior and positive measurement rate. A stationary hidden path read through precisely the same noisy likelihoods gives the same posterior and a constant physical $X$ in each run. A finite-bandwidth test needs independent source measurements conditioned on the same outcome, a bound on readout error and a calibrated instrument window. [Continuous quantum measurement](https://arxiv.org/abs/quant-ph/0611067) · [Finite-bin experiment record](https://github.com/the-omega-institute/trureturing-experiments/issues/992)

A delayed transport model predicts a further observable. Suppose an excess fraction $\delta>0$ actually arrives at the right endpoint, with support at the endpoints at the initial and final times. At least $\delta$ of the trajectories crossed the whole gap. For $0<u<1/2$ each spends at least $(1-2u)L/c$ in the slab $uL\le x\le(1-u)L$, including its full transverse extent. Integrating the slab mass fraction over time gives at least $\delta(1-2u)L/c$ in units of time. Conversely a causal response after the measurement can keep the untransferred mass fixed and send $\delta$ from one site to the other at speed $v<c$ after the departure site receives the record. This gives transit time $L/v$ and slab integral $\delta(1-2u)L/v$. For $\delta=3/10$ and the central half of the gap the lower bound is $3L/(20c)$. The construction supplies conserved mass transport in this laboratory. A field equation for the force that accelerates the mass and gravitational backreaction still require additional dynamics.
