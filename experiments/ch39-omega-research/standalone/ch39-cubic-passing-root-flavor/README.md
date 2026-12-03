# Positive-family flavor at the passing gauge root

The same 49-point cubic that gives nine heavy bridge masses in the physical window yields three positive, distinct light Yukawa singular values in each charged sector. At the pinned $u=1$ root, both Higgs derivatives give CKM and Yukawa readouts outside the 1 TeV benchmark. All nine within-sector mass ratios miss in both cases. A constant rescaling of any sector preserves those discrepancies. The evidence is a written derivation and outward Arb/Acb certificate for the stipulated finite model. [Gauge anchor][anchor] · [Certificate](certificate.json) · [Replay](replay.py)

## Common inputs and the two Higgs derivatives

Use the nineteen lattice sites of squared radius 867, grounded at $(17,17,17)$, with the full degrees and the published Berry and clock data. For a directed edge, put
\[
 H_q[\mathrm{end},\mathrm{start}]
   =-g_{\mathrm{end},\mathrm{start}}^{\,q}
        e^{iq(n_{724}a+n_{804}b)} .
\]
The replay matches all 270 directed records, including the primitive Berry numerator and clock signs, between the selector and the physical Higgs source. Take the six-dimensional $R=\omega$ compression, where $R(x,y,z)=(y,z,x)$ and $\omega=e^{2\pi i/3}$. Denote the compressed blocks at $(a,b)$ and $(-a,-b)$ by $A_q$ and $B_q$. Reflection followed by site conjugation preserves the character and takes $A_q$ to $B_q$. The gauge certificate fixes $u=1$ and the unique root near $(2.45184315645915346,-0.25942912575946915)$. [Gauge anchor][anchor] · [Shell orientation and locking][higgs]

Recompute $p(t)=t^3+c_2t^2+c_1t$ by minimizing the weighted mean squared directed response on the $7\times7$ grid with the pinned heavy charges and multiplicities. The coefficients lie in the gauge anchor's intervals, with $c_2\simeq-40.2404526977040$ and $c_1\simeq515.231725327827$. Set $D_q=p(A_q)-p(B_q)$. Each $q\in\{1,-4,2,-3,6\}$ has three negative and three positive eigenvalues. For $q=-4,6,1$, the three positive blocks reproduce the gauge anchor's spectral enclosures. Its common mass unit and threshold calculation supply the heavy-side conclusion. [Independent selector][selector] · [Gauge anchor][anchor]

Let $C$ project onto $R=\omega$ and $x=3Ce_6$ in the published zero-based site order. The physical all-left Higgs insertion is $-5\operatorname{diag}(x)$, with the overall sector couplings suppressed as in the source. In the orthonormal six-orbit coordinates $U$, the orbit of $e_6$ has phases $1,\bar\omega,\omega$ in $x$ and the same phases divided by $\sqrt3$ in its column of $U$. The all-left compression uses $U^T$ and $U$, so the phases cube to one. The source is exactly $S=-5ee^T$ for the coordinate vector $e$ of that orbit. The pinned reflection fixes the site and sends $x$ to itself after conjugation. [Physical Higgs insertion and free kinetic convention][higgs]

For each ordered all-left pair $(q_L,q_R)\in\{(1,-4),(1,2),(-3,6)\}$ put $L=A_{q_L}^{T}$ and $T=A_{q_R}$. The derivative with respect to the real locked Higgs coordinate $h$ of the upper block of $p\!\left(\begin{smallmatrix}L&hS\\hS^\dagger&T\end{smallmatrix}\right)$ at zero is
\[
 W(A)=L^2S+LST+ST^2+c_2(LS+ST)+c_1S .
\]
The three cubic terms follow by placing the differentiated block in each factor. Both hypotheses use the same positive frames $E_q$ of $D_q$ at $h=0$, held fixed under differentiation.

| Hypothesis | All-left family matrix |
| --- | --- |
| Differentiate before reflection subtraction | $Y=E_{q_L}^T W(A)E_{q_R}$ |
| Differentiate after reflection subtraction | $Y=E_{q_L}^T[W(A)-W(B)]E_{q_R}$ |

The phases in $W(B)$ use the reflected clocks for both charges, and the source remains $S$. The $c_1S$ terms cancel after subtraction. The $c_2$ placements remain in the formula. The Dirac matrix is $\overline Y$ in the pinned mass convention, so its left mass-squared operator is $\bar Y Y^T$. With the free canonical kinetic term, the weak current uses the same $E_1$ for both quark sectors. The CKM matrix is the overlap between their Dirac left singular vectors. Its signed CP invariant is $\Im(V_{ud}\overline{V_{cd}}V_{cs}\overline{V_{us}})$. [Dirac and weak-current conventions][higgs]

## Outward certification

The gauge replay reproduces the anchor certificate byte for byte. The flavor replay consumes the anchor's outward root and refines it using the same contraction. If $P$ is the anchor's two-component gauge residual and $M$ its preconditioner, then
\[
 x_* = x_0-MP(x_0)
       +\int_0^1 (I-MDP(x_0+t(x_*-x_0)))(x_*-x_0)\,dt .
\]
The published center correction, root square and row-norm bounds enclose the right-hand side. The resulting intervals cover the same exact root. Each ensuing computation encloses the entire refined box. [Original contraction and root certificate][anchor]

For a Hermitian matrix $K$ in a ball enclosure, take an exact Hermitian midpoint $K_0$ and bound $\|K-K_0\|_2\le\varepsilon$ by the Frobenius norm of the entrywise absolute upper bounds. Certified FLINT eigenvalue balls for $K_0$, enlarged by $\varepsilon$, enclose the corresponding ordered eigenvalues of $K$ by Weyl's inequality. The enlarged intervals are pairwise disjoint. If $u_i$ is an exact midpoint eigenvector with eigenvalue $\lambda_i^0$ and $g_i$ bounds below the distance from $\lambda_i^0$ to every other eigenvalue of $K$, expanding the residual $(K-\lambda_i^0)u_i$ in the eigenbasis of $K$ gives $\|(I-P_i)u_i\|\le\varepsilon/g_i$. For rank-one orthogonal projectors this sine is $\|P_i-P_i^0\|_2$.

Summing these bounds over the positive indices gives $\|P-P_0\|_2\le\eta$ for the shell projector. For the midpoint positive frame $E_0$, $\|(I-P)E_0\|_2\le\eta$, so the singular values of $PE_0$ are at least $\sqrt{1-\eta^2}$. Its polar factor is an orthonormal frame of the exact positive space and lies within $2\eta$ of $E_0$ in operator norm. In particular the small positive $q=1$ eigenvalue stays near $2.07936\times10^{-11}$, with a midpoint operator perturbation bound below $1.11\times10^{-21}$.

Apply the same Hermitian enclosure to the dilation $\left(\begin{smallmatrix}0&M_D\\M_D^\dagger&0\end{smallmatrix}\right)$ for $M_D=\bar Y$. Its positive eigenvalues are the singular values. Their strictly positive lower bounds and pairwise gaps certify full rank and simple left and right singular spaces in all six sector-and-hypothesis combinations. After choosing the phase of a true dilation eigenvector to align with its midpoint counterpart, their Euclidean distance is at most $\sqrt2\,\varepsilon/g_i$. The normalized left singular vector is $\sqrt2$ times the upper block. These vector enclosures give CKM overlaps directly. The replay uses the equivalent quartet $(u,t;d,b)$ for $J$. Switching to $(u,c;d,s)$ preserves its imaginary part by CKM unitarity, since both the row and column pair orientations change. [Interval data](certificate.json)

## 1 TeV comparison

The Yukawa triples are in increasing mass order and use the model units of the fixed insertion. The printed triples are rounded. All interval comparisons use the certificate's outward bounds. The target is the pinned Standard Model $\overline{\mathrm{MS}}$ benchmark of Antusch, Hinze and Saad at 1 TeV. This direct comparison uses the tree-level readout with canonical free kinetic terms and unit overall coefficient, with no scale evolution or threshold matching of the flavor operators. [Pinned benchmark values][higgs] · [Table 2][benchmark] · [Interval data](certificate.json)

| Sector | Before subtraction | After subtraction |
| --- | ---: | ---: |
| Up | $(0.215810,\ 2.187779,\ 135.532199)$ | $(0.0936442,\ 15.280559,\ 32.145363)$ |
| Down | $(0.119560,\ 3.850227,\ 135.027627)$ | $(0.157848,\ 18.686130,\ 28.053210)$ |
| Charged leptons | $(0.494135,\ 2.124567,\ 129.100612)$ | $(0.140452,\ 18.366606,\ 52.026390)$ |

The approximate CKM moduli have rows $(u,c,t)$ and columns $(d,s,b)$.
\[
 |V|_{\rm before}\simeq
 \begin{pmatrix}
 0.94067&0.33916&0.01025\\
 0.33931&0.94038&0.02338\\
 0.00176&0.02546&0.99967
 \end{pmatrix},
 \qquad
 |V|_{\rm after}\simeq
 \begin{pmatrix}
 0.99996&0.00417&0.00820\\
 0.00782&0.84757&0.53063\\
 0.00484&0.53067&0.84756
 \end{pmatrix}.
\]
The respective $J$ intervals are contained in $[3.66,3.74]\times10^{-6}$ and $[3.87,3.93]\times10^{-6}$, below $[3.15,3.31]\times10^{-5}$. All nine direct Yukawas, all nine CKM moduli, all three CKM angles, $\delta$ and $J$ are disjoint from their benchmark enclosures in each hypothesis. The CKM modulus benchmark bounds are obtained by interval substitution of the angle and phase marginals in the standard three-angle parametrization. [Interval data](certificate.json)

All nine within-sector mass ratios are disjoint from their target intervals. This includes the six ratios to the heaviest state and the three lightest-to-middle ratios. For example, $u/t$ is about $1.5923\times10^{-3}$ before subtraction and $2.9132\times10^{-3}$ after, compared with a target below $7.34\times10^{-6}$. All 27 cross-sector mass ratios are also disjoint under a common overall normalization. The cross-sector comparison assumes equal sector coefficients, while the within-sector exclusion permits separate coefficients for the three sectors. [Interval data](certificate.json)

## Scope within the four questions

| Original question | Result at the pinned root and remaining derivation |
| --- | --- |
| Q1. Gauge matching and Higgs scale | The anchor certifies the nine heavy masses and gauge matching in its stipulated truncation. The microscopic selection of the phase and mass unit, higher heavy and mixed matching, the Higgs potential, electroweak scale and Higgs pole mass remain open. |
| Q2. Interacting Weyl operator and three generations | Five six-mode shell blocks have three positive modes each. A four-dimensional interacting chiral operator, its Weyl measure, mirror exclusion and a unique three-family index remain open. |
| Q3. Yukawas, mixing and proton decay | The same polynomial, orientation and gauge root give a full-rank charged flavor matrix under each derivative. Both prescriptions fail the direct and scale-independent comparison. A common action must still fix the Higgs kernel, kinetic normalization and scheme matching and derive charged and neutrino flavor and the baryon-violating coefficient or selection rule. |
| Q4. Gravity and vacuum term | Lorentzian helicity two, Newton normalization and the positive vacuum term remain open. |

The test is on the exact limiting torus root. The gauge anchor separately certifies a positive lower density of actual zero ordinates satisfying fixed gauge tolerances. Establishing flavor bounds across that actual-ordinate window would require a uniform calculation on the larger domain. No original question is closed by this shared-data test. [Gauge anchor][anchor] · [Original four questions][questions]

## Replay

With Python 3.12, python-flint 0.9.0 and FLINT 3.6.0, run from this directory. The default entry fetches individual immutable sources and checks their SHA-256 digests. Use the same entry with `--repo PATH` to read the inputs from an existing Git object database.

~~~sh
set -o pipefail
python3 -B replay.py | diff -u certificate.json -
~~~

[anchor]: https://github.com/the-omega-institute/trureturing-experiments/blob/dddd962e13793d2321c3d68979c9350863ba709d/experiments/ch39-omega-research/standalone/ch39-cubic-absolute-gauge-masses/README.md
[higgs]: https://github.com/the-omega-institute/trureturing-experiments/blob/44565c709255232978daa86b7b553019b312918c/experiments/ch39-omega-research/standalone/ch39-cubic-shell-higgs-yukawa/README.md
[selector]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd7587830b7c503ea0de44bab3559ddb54503f08/experiments/ch39-omega-research/standalone/ch39-finite-cubic-selector/README.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/a4b3894f05eb16900a34c1659435818c0482380a/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[benchmark]: https://arxiv.org/html/2510.01312v2#Sx1.T2
