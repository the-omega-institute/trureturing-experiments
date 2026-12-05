# How many terminal queries attain the complete Landau decision at each angular resolution?

Use the [persistent native-pulse Fejér experiment](native-persistent-landau.md) on the base-2 and base-3 clocks. The same hidden bilateral pulse is used throughout a trial. Both route hypotheses have prior one half. Let $d_{ij}(H,M)$ be direct minus split probability for pulse $(i,j)$ with clock resolution $M$, and $D_{ij}^M$ the limit of $d_{ij}(H,M)N(H)/H$ at fixed $M$. We count the ordinary forward queries necessary to attain the entire leading advantage $\sum_{ij}|D_{ij}^M|/4$. All resolutions below are integer Fejér orders.

| Angular order | Minimum number of queries | Achieving protocol |
| --- | --- | --- |
| $M=0$ | 0 | Uniform hidden law gives zero advantage |
| $1\le M\le101$ | 2 | Two parallel calls and two axis tests |
| $M\ge102$, or the successive height-then-resolution limit | 3 | Three parallel calls with the full pulse decoder |

Write $A=\{2,5\}$ and use zero-based lexicographic sign-triple indexing, negative first. At orders 1 through 101 the height coefficient favors the direct arm exactly when $i\in A$ or $j\in A$. The four cells $\{3,4\}^2$ tie and every other address favors the split arm. The replay checks every nonfixed cell at each of these orders from the finite Fejér harmonic sums using Arb enclosures. At 102 the four cells $A\times\{0,7\}$ switch from positive to negative. The [permanent-cutoff certificate](native_fejer_cutoff.py) proves that the new signs persist at all higher orders and in the ordered limit.

## Two queries test a body diagonal

The four-dimensional bilateral quaternion gate factors, in fixed spin coordinates, as two qubit gates with one factor complex conjugated. Group the two left qubits of two parallel calls together, and group the two right qubits together. For each side its copy-pair representation is the direct sum of the invariant singlet and the spin-one rotation representation. For the conjugated factor use the conjugate preparation and measurement. Let $n=(-1,1,-1)/\sqrt3$ and $|n\rangle$ be its unit vector in the Cartesian spin-one coordinates. In each pair use the normalized state
$$
|\phi\rangle=\tfrac12|\mathrm{singlet}\rangle+
\tfrac{\sqrt3}{2}|n\rangle
$$
and test the return to that state. The two label axes in $A$ are $n$ and $-n$. Either rotation preserves $|n\rangle$, giving return amplitude one. For every other unit axis $m$ in the alphabet, $(m\cdot n)^2=1/9$ and the spatial rotation has cosine $-1/2$. Thus $n^\top R_m n=-1/2+(3/2)(m\cdot n)^2=-1/3$. The return amplitude $1/4+(3/4)n^\top R_m n$ vanishes. The two tests report membership in $A$ without error and their logical OR implements the complete low-order decision.

One call cannot attain the leading advantage in this range. Labels $(0,2)$ and $(0,0)$ have opposite coefficient signs and the same left gate. The relative unit quaternion on the right has scalar component $1/2$, so its two eigenvalues both have real part $1/2$. No state on signal and reference can have zero overlap between these two outputs.

## Why the minimum changes

To attain the full-label advantage a terminal binary decision must be certain on every positive and negative cell. At order 102 and above those cells agree exactly with the ones in the [two-query adaptive obstruction](two-query-native-pulse.md); the causal Gram equations depend only on this sign partition. Hence two forward queries are insufficient even with unrestricted known intermediate control and memory. The three-query decoder of the underlying persistent experiment identifies the pulse. At order zero all bin weights are uniform.

Allowing measurements to depend on height or on resolution gives the same minima for the respective leading coefficients. For fixed query count and finite input dimension the set of terminal decision vectors is compact: purify the initial state using Schmidt rank at most the signal dimension, purify each intermediate instrument, and keep only the span of the finite set of memory vectors indexed by the preceding input/output histories. One may therefore bound the memory dimension in terms of query count and signal dimension and use compact finite-dimensional isometries and effects. Equivalently use positive normalized query testers. Taking maxima of the linear decision functional is continuous under coefficientwise changes on the finite alphabet. Thus failure of exact saturation gives a strict gap in the optimum of that coefficient. The result concerns the leading term of the prescribed successive limits.

Run **python3 fejer_query_transition.py** with python-flint to check the low-order sign partition, the four-cell switch at 102, the two-copy detector and its one-call witness. For the high-order tail and the exact two-query obstruction, the linked companion replays use the checksummed zeros1 table.
