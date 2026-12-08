# Free-energy bounds for the classical marked quartic after Wick ordering

Use the fourth-degree conformal Hamiltonian of the regular marked ADM radiation chart, restricted to its scalar canonical input directions. Apply the same fixed linear scalar oscillator coordinates as for the cubic. In the resulting polynomial replace each classical monomial by its normal-ordered operator monomial of degree four. The free frequencies are \(c|k|\), \(c=1/\sqrt3\), on the nonzero lattice modes, with \(H_0=d\Gamma(c|k|)\) and \(W=1+H_0\). The cutoff restricts external modes to \(|k|\le R\) and keeps all the intermediate Fourier sums in the classical trace recursion, including zero. Let \(T_{4,R}\) be the interaction-picture quartic integrated against a real nonzero \(g\in C_c^\infty((0,\infty))\). [Classical fourth-degree constraint jet](https://github.com/the-omega-institute/trureturing-experiments/blob/3c5167241d8781eb5fc4d76409361b7f7b03894c/experiments/quantum-geometry/marked-radiation-quartic-jet/README.md)

For each \(m\ge0\), \(T_{4,R}\) has a cutoff-uniform bound and a strong limit from \(D(W^{m+23})\) to \(D(W^m)\). The compression to the two-particle sector has sharp graph loss \(14\), for every choice of nonzero window \(g\). Thus the sufficient full Fock loss is \(23\), and the necessary full Fock loss is at least \(14\). This ordering isolates the degree-four Wick term. A conversion from Weyl quantization that retains lower-degree contractions gives a different second-order subtraction problem.

## Highest spatial degree

Write \(t\) for conformal time from the bang, \(a=a_{\rm rad}t\), \({\cal H}=1/t\), \(h={\cal H}/a\), \(V=a^3\), \(s=4M^2a{\cal H}^2\), and \(d=M^2 a/(2h)\). All constants are positive on a fixed compact time window. For a signed scalar leg at wave vector \(k\), use \(Q_k=3\widehat k\widehat k^{\mathsf T}-I\), scalar shape amplitude \(u_k\), and \(W_k=-Z(u_k+{\cal H}\xi_k)\), \(Z=3M^2a^2{\cal H}\). Here \(\xi_k\) includes the oscillator normalization, proportional to \(|k|^{-1/2}\), and \(u_k=(\pm i c|k|-2{\cal H})\xi_k\). The linear trace and the canonical momentum are
\[
 T_{1,k}=-d|k|^2u_k,\qquad P_k=(W_k-T_{1,k})Q_k/6.
\]
Since \(k^{\mathsf T}Q_k=2k^{\mathsf T}\), the first material momentum source is \(C_{1,k}=-(2/3)ikW_k\). This is the exact cancellation used when estimating the quartic. [Cubic normalization and scalar trace row](https://github.com/the-omega-institute/trureturing-experiments/blob/b954957520092aaef66e47856612e039e71251f2/experiments/quantum-geometry/marked-radiation-nonplanar-symbol/README.md)

Let \(L\ge1\) bound the external radii. For normalized slots, the amplitudes \(u_k,W_k\) are \(O(L^{1/2})\), \(T_1,P\) are \(O(L^{5/2})\), and \(C_1\) is \(O(L^{3/2})\). A product of a fixed number of modes can have an output radius at most a fixed multiple of \(L\). The symmetric bilinear part of \(T_2\) of highest momentum degree before the oscillator factors is
\[
 (T_{2,\mathrm{lead}})_{k,\ell}
 =\frac{d^2}{4hM^2 V}\,|k\times\ell|^2 u_k u_\ell .
\]
Indeed the shape contraction in the leading part of \(2\operatorname{tr}(P_kP_\ell)-T_{1,k}T_{1,\ell}/3\) gives \(-d^2 |k\times\ell|^2u_ku_\ell/2\). The trace equation divides its negative by \(2hM^2V\). The full quadratic trace differs from this leading part by \(O(L^3)\), from lower \(W\) terms, the quadratic Ricci term and \(C_1^2\). Therefore \(T_2=O(L^5)\) and
\[
 C_2=-\tfrac23\nabla T_{2,\mathrm{lead}}+O(L^4).
\]
The other \(C_2\) contributions come from a commutator of the shape with \(P\) and a connection term, each having at most order \(L^4\). The third trace recurrence gives \(T_3=O(L^{15/2})\) using \(T_1T_2\) and \(C_1C_2\), and \(C_3=O(L^{17/2})\).

The quartic constraint calculation now gives \(O(L^{12})\) for each quartic coefficient. Only \(|C_2|^2\) reaches degree \(12\). Its leading conformal Hamiltonian contribution is
\[
 \frac{2}{9sa}\int_{\mathbb T^3}|\nabla T_{2,\mathrm{lead}}|^2\,d^3x.
\]
For four radii comparable to \(N\), replace each \(u_k\) by its leading imaginary frequency multiplier times \(\xi_k\). This gives an \(O(N^{11})\) error. These bounds hold after any fixed number of time derivatives with the free phases factored out, on the support of the window. The recurrence involves no division by an intermediate momentum. This is important when a pair of external momenta sums to zero.

For an explicit number diagonal set \(k=Ne_1,\ell=Ne_2\). With a unit complex oscillator input \(z_j\), the real shape wave for mode \(j\) is \(u_j=b_N z_j e^{ij\cdot x}+\mathrm{c.c.}\), where \(b_N=L_\xi(-icN-2{\cal H})/\sqrt{2{\cal V}cN}\), \(L_\xi=(3Mc a_{\rm rad})^{-1}\), and \({\cal V}=(2\pi)^3\). The leading quadratic trace is \(d^2 N^4u_ku_\ell/(2hM^2V)\) since parallel and self pairs have zero area. The spatial mean of \(|\nabla(u_ku_\ell)|^2\) is \(8N^2|b_N|^4|z_k|^2|z_\ell|^2\). Thus for the normalized two-phonon state \(|k,\ell\rangle\) the instantaneous quartic diagonal is
\[
 \frac{t^{10}}{15552 M^2 a_{\rm rad}^2{\cal V}}\ N^{12}+O(N^{11}).
\]

## Graph convergence on Fock space

After smearing, a fixed normal-ordered monomial with exterior maximum radius \(L\) has coefficient bounded by \(C_J L^{12}(1+|j|)^{-J}\) on the signed energy-gap bin \([j,j+1)\). This follows by integrating by parts against its exterior free phase. Momentum conservation gives at most \(O(L^9)\) four-slot keys at maximum dyadic radius \(L\); three momentum labels determine the fourth. On the unit input energy bin \([b,b+1)\), the four ladder factors have total operator bound \(O((1+b)^2)\). Each key acts as a weighted partial shift of the occupation basis. The free energy bound on active legs gives \(L\lesssim 1+b+|j|\), and the output energy weight is at most \(O_m((1+b)^m(1+|j|)^m)\). Dyadic summation and then summation over the signed bins give loss \(12+9+2=23\), since a fixed signed gap bin connects at most two output bins per input bin and vice versa. For finite occupation input, a finite range of output energies has finitely many entries, which exactly stabilize. The large output energy tail tends uniformly to zero by the rapid gap decay, and density extends the convergence in the stated graph norms.

## Sharp two-particle exponent

Compression to the two-particle sector keeps exactly the two-creation, two-annihilation terms. Total momentum is conserved, so use its orthogonal fibers. In the fiber with total momentum \(v\), a pair is labeled by \(p,v-p\) up to its finite ordering multiplicity. In each unit energy bin its number of lattice labels is \(O((1+b)^2)\), uniformly in \(v\). To see this, the sublevel set of \(x\mapsto |x|+|v-x|\) is an ellipsoid of volume \((\pi/6) E(E^2-|v|^2)\) for \(E\ge |v|\), and zero below. Expanding the radial shell by the fixed Lipschitz variation across a lattice cell yields \(O((1+b)^2)\) by subtracting those volumes, including bins meeting the degenerate ellipsoid. The factor \(c\) only rescales the width by a fixed constant. The two-particle ladder factors are uniformly bounded. In each input/output energy block the Hilbert–Schmidt bound multiplies the size \(O(L^{12})\) of a single entry by the square root of the product of the two bin counts. This costs \(O((1+b)^2)\) with any extra powers of the signed gap absorbed by smoothing. The same summation and density argument gives graph loss \(14\) on the compressed sector.

For the lower bound take pairs \(p,-p\) and \(q,-q\) from two small angular caps about orthogonal axes. Use gaps \(\Delta=2c(|q|-|p|)\). In the leading pressure square, the parallel pairing has zero scalar area. Both crossed pairings carry the same positive sign because the two annihilation and two creation leading frequency factors multiply to a positive real factor. Their geometric part is proportional to
\[
 |p\times q|^4\bigl(|p+q|^2+|p-q|^2\bigr).
\]
For radii comparable to \(N\), this expression together with the four normalized frequency factors has size at least a positive constant times \(N^{12}\) uniformly on the caps. The time dependence of the leading symbol is a positive constant times \(t^{10}\), from the radiation background and the four oscillator factors. The remainder is uniformly \(O(N^{11})\) on the support of \(g\).

The Fourier transform of the nonzero compactly supported function \(t^{10}g(t)\) is nonzero at some real \(\Delta_*\). Multiply by a constant unit complex phase so its real part is positive throughout a fixed small interval about \(\Delta_*\). Choose a narrow fixed radial band at \(N\) for the first cap and one at \(N+\Delta_*/(2c)\) for the second cap so every pair-to-pair gap is in this interval. Each cap contains at least a constant times \(N^2\) lattice labels for large \(N\), by the weighted shell limit with a nonnegative smooth test supported in the interior of the cap and band. The caps avoid antipodal duplication of unordered pair states. [Weighted affine-lattice shell estimate](https://github.com/the-omega-institute/trureturing-experiments/blob/a979b5e8859443ab9393b7de6db39c02c00de513/experiments/quantum-geometry/marked-radiation-cutoff-surface/README.md)

Use normalized constant-amplitude packets on these two sets of pair states. Every matrix element in the resulting rectangular block contributes a common real lower bound of order \(N^{12}\) after the constant phase rotation. Normalizing both packets still leaves an inner product of order at least \(N^{14}\), whereas their free energies are comparable to \(N\). This proves sharpness even for a window with vanishing tenth moment. The argument uses only finitely many relevant exterior entries at each \(N\), so it also obstructs cutoff-uniform bounds with smaller loss on the full Fock space.

## The connected second phase

Add \(T_{4,R}\) at coupling order two. Its contributions to the vacuum diagonal, the one-particle diagonal and the vacuum-to-pair coefficient vanish at each cutoff. A nonzero number-preserving quartic part contains two annihilators, and any quartic part acting on the vacuum has four creators. Thus the sharp-cutoff relative \(R^9\) obstruction persists under this ordering of the genuine fourth-degree vertex. The quartic gives an additional norm-convergent term in the second-order Dyson coefficient after the exact scalar and quadratic subtraction of the two-cubic commutator. Full propagation with all scalar and tensor vertices remains open. [Absolute subleading phase](https://github.com/the-omega-institute/trureturing-experiments/blob/14cb32ca53b23291ed0040b84e55789824d0ae73/experiments/quantum-geometry/marked-radiation-absolute-sharp/README.md) · [Exact second-order cubic subtraction](https://github.com/the-omega-institute/trureturing-experiments/blob/99c278b57a01f862f74a603dc020c2b4f59e0cbe/experiments/quantum-geometry/marked-radiation-weak-second-order/README.md)

## Replay

    python3 -B ch39-marked-radiation-quartic-wick.py

The script uses NumPy and mpmath, and pins the [canonical nonplanar tensor replay](https://github.com/the-omega-institute/trureturing-experiments/blob/b954957520092aaef66e47856612e039e71251f2/experiments/quantum-geometry/marked-radiation-nonplanar-symbol/ch39-marked-radiation-nonplanar-symbol.py). From a standalone copy, supply that script's path as the sole argument. The replay evaluates the full fourth-order constraint jet at three pairs of nonparallel directions and explicitly tests opposite-pair scattering. At \(N=256\) the selected full scattering coefficient agrees with the leading formula to \(4.6\times10^{-5}\) relative. The exact occupation calculation checks the diagonal and vacuum-to-pair selection rules. The shell counting and coherent lower bound are proved above.
