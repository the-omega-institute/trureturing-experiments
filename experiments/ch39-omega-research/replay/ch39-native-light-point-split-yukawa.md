# Minimum support of a unit point-split top vertex on the nineteen-site shell

At the positive zeta zero numbered \(2\,852\,211\,511\), two independently adjustable normalized fermion rows with the same allowed support can attain the full \(1\,\mathrm{TeV}\) reference interval \([0.862106278470,0.862106278474]\). The least support has **four** sites in the native single-step \(3\times3\) bands, or **five** if the sites themselves must induce a connected subgraph. In the alternative native two-step \(5\times2\) bands the minimum is **two** in either case. These are exact finite-model minima, with an analytic variational proof and interval certificates for the comparisons. The \(5\times2\) cutoff supplies two right light modes. [Reference root][target] · [Numerical certificate][certificate]

## Gauge-covariant endpoint and the extremum

Use the all-left-handed top convention \(Q_L,u^c,H\) with integer charge \(q=6Y\), hence charges \(1,-4,+3\). The color representations of \(Q_L,u^c\) are \(\mathbf 3,\overline{\mathbf 3}\), and \(Q_L,H\) are weak doublets. At a shell endpoint \(o\), transport each field from \(i\) along a chosen path to \(o\) using its own representation. In a unitary gauge convention the path operator \(T_r(o\leftarrow i)\) transforms as \(g_r(o)T_r(o\leftarrow i)g_r(i)^{-1}\). Thus
\[
Q_L^{(a)}(o)=\sum_{i\in S}c_i\,T_Q(o\leftarrow i)Q_L(i),
\qquad
u^{c,(b)}(o)=\sum_{i\in S}d_i\,T_{u^c}(o\leftarrow i)u^c(i)
\]
transform in the endpoint representations. Contract the color indices, the two Weyl spinor indices and the two weak indices of \(Q_L^{(a)}\) and \(H(o)\) using the corresponding invariants. The abelian charges sum to zero. The product uses the all-left-handed bilinear convention, and its Hermitian conjugate gives the conjugate term. The scalar magnetic shell factor is computed for a unit Higgs value at \(o\) and fixed unit internal components with invariant contraction of modulus one. In a right-handed convention one must conjugate the \(u^c\) spatial field and its transport together.

For the magnetic factor, transport to \(o\) is multiplication by a unit phase on each site. As \(c,d\) independently range over complex Euclidean unit rows on \(S\), these phases give a bijection onto the same unit spheres. Write the resulting effective rows as \(a^*,b^*\) with Riesz columns \(a,b\) padded by zero outside \(S\). Then for native unit states \(u\in\operatorname{ran}P,\ v\in\operatorname{ran}Q\) the normalized modulus is \(\lvert a^*u\rvert\,\lvert b^*v\rvert\). For any fixed rows its maximum is \(\|Pa\|\|Qb\|\), attained by \(Pa/\|Pa\|\) and \(Qb/\|Qb\|\) when both projections are nonzero. A zero projection makes all amplitudes zero. Rayleigh–Ritz now gives the optimum over rows
\[
M(S)=\sqrt{\lambda_{\max}(P[S,S])\,\lambda_{\max}(Q[S,S])}.
\]
In particular, top eigenvectors of the two compressions furnish independent maximizing rows. A gauge rephasing conjugates each projector by a diagonal unitary and preserves both compression spectra. A change of path phases can be absorbed by the corresponding free coefficients. Fixed coefficients generally depend on the chosen transport for their effective rows.

The two projected states can be assigned arbitrary independent overall phases. With fixed rows at a positive witness, a unit left state orthogonal to \(Pa\) exists because the native left rank exceeds one. Replacing \(Pa/\|Pa\|\) by \(tPa/\|Pa\|+\sqrt{1-t^2}\,w\), where \(w\) is such a unit orthogonal state and \(0\le t\le1\), realizes every modulus from zero through the witness value. Thus a strict witness above the upper reference endpoint guarantees exact realizability throughout the band. The maximum uses supports contained in \(S\). The retained integer trial columns have no zero component on their displayed sets, so the attaining threshold witnesses also use \(S\) as an exact support on each leg. The native fermion states themselves live on the full shell.

## Matrix convention and inputs

Use the nonnegative integer triples of squared norm \(R=867\) in the archived order. Start with the permutations of \((1,5,29)\), then those of \((13,13,23)\), then the remaining triples, ordered lexicographically within each group. All numbering starts at zero, so \(p=(17,17,17)\) is site 14. For \(i<j\) write \(x=x_i,\ y=x_j,\ D=2(R-x\cdot y)\), and keep the 135 pairs with \(D\le804\). Define \(\theta_D=\arccos(1-D/(2R))\). Off the pole the magnetic phase is
\[
 \phi_{ij}=\frac{R(R+p\cdot x+x\cdot y+y\cdot p)-\mathrm i\sqrt R\det(p,x,y)}
 {|R(R+p\cdot x+x\cdot y+y\cdot p)-\mathrm i\sqrt R\det(p,x,y)|}\;s_D f_D .
\]
Here \(s_{200}=-1\) and all other \(s_D=1\). For \(D=724,804\) take \(f_D=\exp(\mathrm i\gamma(\theta_D-\theta_{244}))\), with \(f_D=1\) otherwise. Pole edge phases are one. In the Laplacian the entry \(i,j\) transports from \(j\) to \(i\). Add \(w_{ij}\) to both diagonal entries and put \(-w_{ij}\phi_{ij}^q\) in the upper triangle, with its conjugate below. The three spokes to the cyclic orbit of \((1,5,29)\) have weight \(1-\delta\) and all other edges have weight one, where
\[
\delta=\frac{(23/25)2^{-20}}{\gamma^2+1/4+30+2/15}.
\]
Use \(P\) from \(q=1\) and \(Q\) from \(q=-4\), in the Hermitian counting inner product. The single-step selection is \(\lambda<9\). The two-step selection is \(\lvert\lambda(\lambda-(15-\delta/3))\rvert<9\) on the same Laplacian eigenbasis. The replay verifies the Hardy \(Z\) signs and full-strip endpoint counts and recomputes both sets of native projections over the entire dyadic height enclosure. The same matrix model, height inputs and reference inputs have identical Git blob identities in both requested archives. [Single-step and two-step source][local] · [Arithmetic][zero] · [Older archive][old] · [Newer archive][new]

## Interval exclusion and witnesses

Each entry below is an outward interval for the largest \(M(S)\) in the specified class. Connectivity uses the original undirected edges on the occupied subset. The enumeration includes all sets of the listed sizes.

| Bands | Size | All sets | Best all | Connected sets | Best connected |
| --- | ---: | ---: | --- | ---: | --- |
| Single step | 1 | 19 | [0.33775343, 0.33775344] | 19 | [0.33775343, 0.33775344] |
| Single step | 2 | 171 | [0.67483845, 0.67483846] | 135 | [0.67483845, 0.67483846] |
| Single step | 3 | 969 | [0.73299673, 0.73299674] | 817 | [0.73299673, 0.73299674] |
| Single step | 4 | 3,876 | [0.86435184, 0.86435185] | 3,519 | [0.78214488, 0.78214489] |
| Two step | 1 | 19 | [0.62914839, 0.62914840] | 19 | [0.62914839, 0.62914840] |
| Two step | 2 | 171 | [0.94374588, 0.94374589] | 135 | [0.94374588, 0.94374589] |

For each compression \(A\) the approximate eigenpair proposes a rational ceiling \(t\) and a Gaussian-integer trial column \(z\). The proof of \(\lambda_{\max}(A)<t\) uses strictly positive leading principal minors of \(tI-A\) with outward complex-ball arithmetic and the Hermitian Sylvester criterion. The Rayleigh quotient \(z^*Az/(z^*z)\) gives an attainable squared lower bound after normalization and projection. The bounds include the underlying height uncertainty. A separate certified eigensolver check encloses the top eigenvalue directly for each of the six threshold-crossing sets at the unrestricted minima. All compared intervals lie on one side of the full reference band. [Replay][code]

| Bands | Witness support \(S\) | Certified modulus from trial rows and their maximizing light states |
| --- | --- | --- |
| Single step, unrestricted | \(\{0,1,2,3\}\) | [0.86435184, 0.86435185] |
| Single step, connected | \(\{0,1,2,3,6\}\) | [0.89394972, 0.89394973] |
| Two step, connected | \(\{11,12\}\) | [0.94374588, 0.94374589] |

For a literal witness use either Gaussian-integer column in the machine certificate divided by its Euclidean norm. Return from the resulting effective conjugate-transpose row to the endpoint coefficients by dividing by the respective path phases. The corresponding native unit states are the normalized projections. Upper endpoints above also bound the optimized modulus on the same sets. [Integer trial columns][certificate]

## Direct geodesic stars

The star condition here requires a direct retained edge from the endpoint to each member of \(S\) other than itself. The squared chord cap orders the geodesic radii by \(\theta_D\) and is an exact integer. The entire calculation counts fermion support \(S\), with endpoint membership stated separately.

All three successful single-step four-sets are disconnected. Their least direct-star cap over shell endpoints is \(544\), attained at pole 14, which lies outside each set. The best internal hub for each has cap \(1376>804\) and hence lacks a required native edge. Site 6 is an internal hub for the five-site witness with cap \(804\). The internal-hub minimum at the native cap is therefore five. If the Higgs endpoint is counted in total spatial support, the unrestricted four-site witness at pole 14 occupies five sites in total, and the five-site internal-hub witness also occupies five sites in total.

The three successful two-step pairs lie in \(\{11,12,18\}\). Each has an internal endpoint with cap \(392\), or can use external pole 14 with cap \(136\). Two thus suffice even counting the Higgs endpoint. The stated cap optima for four-sets and pairs refer to supports of minimum unrestricted cardinality. [Set-by-set star certificates][certificate]

The pole is the unique equal-coordinate site. Fix it geometrically and take equal positive weights after direct parallel transport, either on the pole plus all 18 spokes or on all 18 spoke tips. The rule uses no orientation, fitted weights or measured targets. In the fixed archived gauge all spoke phases are one. Maximizing the **states** for these fixed rows gives single-step intervals \([0.96347564,0.96347565]\) and \([0.90025354,0.90025355]\), respectively. Both two-step overlaps are strictly below \(10^{-24}\). Geometry fixes the coefficients and paths, while the indexed zeta height, model weights and spectral cutoff enter the light projections. The reference value enters only when comparing results, or when choosing \(t\) in the exact-amplitude realization. Choosing physical states and matching the effective coupling require separate dynamics.

## Comparison with published results and physical scope

The sparse-six-site computation uses the \(43\)rd actual zero, a six-site Wilson kernel and local \(3\times3\) Higgs blocks \(X_i\). Its variation keeps the entire up-type matrix fixed and strictly decreases a specified sextic trace action. The flavor dictionary at zero \(11431\) uses a common onsite profile \(h\), linearly mapped to two full flavor matrices. It proves fourteen-site reachability for four flavor targets and eighteen-site reachability for arbitrary matrix pairs with a freely adjusted overall normalization. The separate two-prime fit at this zero uses positive amplitudes in a two-column flavor Gram matrix. None of those objects is a common support of two normalized fermion endpoint rows with the Higgs at a single endpoint. The nearest source here treats an onsite diagonal vertex \(U^\mathsf{T}\operatorname{diag}(h)V\), including the later heavy-admixture analysis for that same local vertex. This calculation uses the rank-one bilinear \((a^*u)(b^*v)\), whose spatial kernel has outer-product form on \(S\times S\). [Six-site descent][six] · [Onsite profile dictionary][dictionary] · [Two-prime flavor fit][prime] · [Local top vertex][local] · [Heavy admixture][heavy]

For Chapter 39's third question this supplies a necessary support threshold and an existence example in a specified point-split probe class. The independently selected sparse rows are variational choices. The unit endpoint coupling and the allowed paths are probe assumptions. Deriving a physical top Yukawa requires a common microscopic action to choose the interaction, the rows or fixed probe, the Higgs and fermion states, and the canonical normalization and matching to \(1\,\mathrm{TeV}\). The single comparison with the gauge-flow reference root does not derive the gauge running or any of the four answers from a common action.

## Replay

With Python 3.12 and python-flint 0.9.0, keep the program alongside these three archive members.

- `ch39-native-local-top-overlap.py`
- `ch39-outer-actual-zero-exact-gauge.json`
- `ch39-prime-two-top-uniqueness.json`

Run the following from that directory with assertions enabled.

~~~sh
python3 -B ch39-native-light-point-split-yukawa.py > recomputed.json
cmp ch39-native-light-point-split-yukawa.json recomputed.json
~~~

[code]: ch39-native-light-point-split-yukawa.py
[certificate]: ch39-native-light-point-split-yukawa.json
[target]: https://github.com/the-omega-institute/trureturing-experiments/blob/3837bd7401d3c9c4262b35a31ae67034f001dae8/experiments/ch39-omega-research/replay/ch39-prime-two-top-uniqueness.md
[zero]: https://github.com/the-omega-institute/trureturing-experiments/blob/3837bd7401d3c9c4262b35a31ae67034f001dae8/experiments/ch39-omega-research/replay/ch39-outer-actual-zero-exact-gauge.json
[local]: https://github.com/the-omega-institute/trureturing-experiments/blob/3837bd7401d3c9c4262b35a31ae67034f001dae8/experiments/ch39-omega-research/replay/ch39-native-local-top-overlap.md
[heavy]: https://github.com/the-omega-institute/trureturing-experiments/blob/ee71494d2519ba25a5d556633d86c2fc6d3a045c/experiments/ch39-omega-research/replay/ch39-native-top-heavy-probability.md
[six]: https://github.com/the-omega-institute/trureturing-experiments/blob/ee71494d2519ba25a5d556633d86c2fc6d3a045c/experiments/ch39-omega-research/replay/ch39-sparse-six-site-all-amplitudes-yukawa.md
[dictionary]: https://github.com/the-omega-institute/trureturing-experiments/blob/ee71494d2519ba25a5d556633d86c2fc6d3a045c/experiments/ch39-omega-research/replay/%CE%A9%E5%A4%8D%E7%AE%97%E8%AF%B4%E6%98%8E.md#%E4%BB%BB%E5%8F%96%E5%8D%81%E5%9B%9B%E4%B8%AA%E7%AB%99%E7%82%B9%E5%9D%87%E5%8F%AF%E8%B0%83%E5%87%BA%E4%B8%8A%E4%B8%8B%E4%B8%A4%E7%A7%8D%E5%A4%B8%E5%85%8B%E5%B1%82%E7%BA%A7
[prime]: https://github.com/the-omega-institute/trureturing-experiments/blob/ee71494d2519ba25a5d556633d86c2fc6d3a045c/experiments/ch39-omega-research/replay/ch39-2852211511-two-prime-ckm.md
[old]: https://github.com/the-omega-institute/trureturing-experiments/tree/3837bd7401d3c9c4262b35a31ae67034f001dae8/experiments/ch39-omega-research
[new]: https://github.com/the-omega-institute/trureturing-experiments/tree/ee71494d2519ba25a5d556633d86c2fc6d3a045c/experiments/ch39-omega-research
