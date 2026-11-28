# Third-turn sectors of the coherent Schur boundary loops

Use the specified nineteen-vertex scalar Gaussian shell at zero energy with its two clocks. Retain the seven coordinate-reflection wall vertices and integrate out the twelve interior variables. Write $M$ for its Hermitian matrix and $W,I$ for the retained and eliminated vertices. The effective bond is the off-diagonal entry of
$$
 -K=-M_{WW}+M_{WI}M_{II}^{-1}M_{IW}.
$$
The positive-definite interior block is clock independent. The inverse term coherently sums interior propagation before taking a phase. For each outward-oriented face $f$ of the convex hull of the seven wall points, define $B_f=\prod_{(i,j)\in\partial f}(-K_{ij})$ and $H_f=B_f/|B_f|$ wherever the product is nonzero. Each closed product is invariant under vertex rephasing. There are four triangular faces and three quadrilaterals. [Effective couplings and wall-face orientations](ch39-shell-schur-flux.py)

At every clock point with three light levels at each of the five specified charges, all seven products satisfy
$$
 |B_f|>1/2,\qquad 8|\operatorname{Im} B_f|<|\operatorname{Re} B_f|.
$$
Use the same clocks for the cut and the unit-conductance Schur matrix. To check the bounds, retain every one of the 948 possible generation squares at resolution $256^2$. The matrix entries of $-K$ are Laurent polynomials in the two clock phases: each mixed block has only constant, first-clock and second-clock terms. Evaluate the coefficients by interval inversion of $M_{II}$ and enclose each monomial over the entire square. Form the bond products in the given orientations. All 948 squares pass both inequalities on all seven faces. At $(0,0),(0,\pi),(\pi,0)$ direct solution in the full matrix gives the same effective bonds as the Laurent representation within interval precision. [Generation cover](ch39-gauge-selected-triality.md) · [Complete sector and direct-solve checks](ch39-gauge-selected-schur-triality.py)

Each $H_f$ lies within $\arctan(1/8)$ of one of the two real directions. Its allowed sectors and their simultaneous third-turn translates have angular gap at least $\pi/3-2\arctan(1/8)>45.74^\circ$. Also
$$
 \operatorname{Re}(H_f^2)=
 \frac{(\operatorname{Re}B_f)^2-(\operatorname{Im}B_f)^2}
 {(\operatorname{Re}B_f)^2+(\operatorname{Im}B_f)^2}>\frac{63}{65}.
$$
Thus every normalized probability weighting on the selected clocks has a charged second harmonic of modulus greater than $63/65$ on each face. The one-face law has total variation discrepancy one under a third-turn. This statement concerns phases of effective Gaussian couplings on a specific boundary. Deducing the primary baryon-violating contact coefficient requires a separate current-to-coupling map.
