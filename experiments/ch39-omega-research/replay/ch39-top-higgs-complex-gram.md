# Complex Gram slack across the light and heavy bands

The squared Cauchy–Schwarz deficit of two vectors in an orthogonal light/heavy split has three nonnegative parts. The contribution from minors with indices in different bands measures both an imbalance of the two band amplitudes and a relative phase loss. The accompanying Lean proof establishes the finite identity and an ordered inequality retaining that contribution. The experiment specializes the split to a site and its complement to check a rational vector built from the published nineteen-site top witness. [Lean source](Ch39TopHiggsComplexGram.lean) · [Original top witness][leak] · [Higgs mass calculation][mass]

## The two-block identity

For finite complex coordinate vectors \(a,b\), set \(c=\langle a,b\rangle=\sum_i\bar a_i b_i\) and \(G(a,b)=\|a\|^2\|b\|^2-|c|^2\). Write the coordinates in orthonormal bases of the light and heavy sectors \(L,H\). With \(A_J=\|a_J\|^2\), \(B_J=\|b_J\|^2\), \(c_J=\langle a_J,b_J\rangle\), the result is

\[
\begin{aligned}
G(a,b)&=G(a_L,b_L)+C_{LH}+G(a_H,b_H),\\
C_{LH}&=\sum_{i\in L,\,j\in H}|a_i b_j-a_j b_i|^2\\
 &=A_LB_H+A_HB_L-2\operatorname{Re}(\bar c_L c_H),\\
|c|^2+C_{LH}&\le (A_L+A_H)(B_L+B_H).
\end{aligned}
\]

Lean proves the first line for a commutative ring with the stated equality laws and complex coordinates defined by a formal square root of \(-1\). It partitions the sum of minors from OmegaMath's Lagrange–Gram theorem on the concatenated sequence. The ordered inequality uses rational coordinates and the nonnegativity of the two within-band sums of squares. The displayed expression for \(C_{LH}\) in terms of \(c_L,c_H\) follows by expanding each squared minor and summing. For complex entries over the reals, the same identity is a polynomial identity in real and imaginary parts, and all the squared minors are nonnegative. The block quantities are invariant under changes of the orthonormal basis within either block. [OmegaMath complex Gram source][omega]

The cross term resolves phase information absent from the separate Cauchy–Schwarz upper bounds. In the nineteen-coordinate checks, \(a_i=1/2\) and \(b_i=i/2\), where \(i\) in the value denotes the imaginary unit. With the first coordinate forming one block and the other eighteen forming the second, the inner product is \(19i/4\) and both the full gap and the cross term are zero. Reversing the sign of \(b\) on the first coordinate gives \(17i/4\), with unchanged coordinate moduli. Each of the eighteen cross minors has squared modulus \(1/4\). The gap and cross term are both \(9/2\) and the refined inequality is an equality. The ordinary Cauchy–Schwarz inequality has strictly positive slack in this second case.

## Real and interval use on the nineteen-site shell

The original vertex is \(T=\sum_j u_j v_j h_j\) on the 135-edge, nineteen-point shell at positive zeta zero ordinal \(2{,}852{,}211{,}511\). All three legs have unit counting norm. In the all-left convention the light projection of the left fermion is \(P=\mathbf 1_{(-\infty,9)}(L_1)\), and the right projection is \(Q=\mathbf 1_{(-\infty,9)}(L_{-4})\). The ordinary complex inequality applied to \((\bar h,u\odot v)\) gives \(|T|^2\le\sum_j|u_j|^2|v_j|^2\). Applied to the projected pairs of \(a=e_j,b=u\), it gives \(|c_L|\le\sqrt{p_j(1-x^2)}\), \(|c_H|\le\sqrt{(1-p_j)x^2}\), where \(p_j=P_{jj}\), \(x=\|(I-P)u\|\). Adding amplitudes recovers the original site cap. The cross term above quantifies the additional deficit when these two overlaps have different complex phases. The spectral projectors, their diagonal enclosures, the common-site optimization and the floor \(S=x^2+z^2\ge0.54268165140716\) at the named target come from the original Arb argument. [Projection and joint leakage proof][leak]

In the Dirac convention of the Higgs calculation, the right state and projector are conjugated, \(Y=\operatorname{diag}(\bar h)\), and \(\alpha=u^*Yv=\bar T\). Use the block identity on \((u,Yv)\) in the left light/heavy bases and \((v,Y^*u)\) in the right bases. Since \(u,v\) are unit vectors, their two Gram deficits are exactly \(\|f\|^2,\|g\|^2\) for \(f=Yv-\alpha u\) and \(g=Y^*u-\bar\alpha v\). Each residual energy therefore includes the corresponding calculable cross minors and two within-band deficits. This holds before any eigenvalue estimate or singular-value differentiation.

With \(M(t)=M_0+tY\), a square heavy block \(D\) of \(M_0\) with minimum singular value \(M\), and \(H_L=I-P,\ H_R=I-\bar Q\), the projected paired singular-vector equations give
\[
 M\sqrt S\le |m-t\alpha|\sqrt S+
 t\sqrt{\|H_L f\|^2+\|H_R g\|^2},\qquad t=v_{\rm EW}/\sqrt 2 .
\]
The Hilbert–Schmidt first-row/first-column argument in the original proof gives \(\|f\|^2+\|g\|^2\le 1-|\alpha|^2\) for the unit onsite Higgs profile. For scalar-only matching with \(m=t\alpha\) and \(\alpha\ge0.862106278470\), the upper cap is \(v_{\rm EW}\sqrt{(1-0.862106278470^2)/(2\cdot0.54268165140716)}\). The replay independently brackets this cap by \([119.759572961,119.759572962]\) GeV at \(v_{\rm EW}=246.22\) GeV using exact rational squares. The projection inequalities, Hilbert–Schmidt argument, tree matching, and source Arb inputs are external to the kernel certificate. The complex match's \(138.394\) GeV ceiling additionally uses the original 2,048-cell bound. [Mass model and assumptions][mass]

## A check on the published site witness

Take the charge-one state at the target midpoint from the published component intervals, together with the site vector \(e_j\) at \(j=(1,29,5)\). In the original one-leg optimum the right fermion and Higgs are \(e_j\), hence \(Yv=e_j\). For this check the two coordinate blocks are \(\{j\}\) and its eighteen-site complement. With the first vector scaled by \(1000\) and rounded to the closest integer in each component, Lean checks all nineteen entries. The norm product is \(999626\), the squared overlap is \(743044\), and all \(256582\) units of slack occur in cross minors. The rounding is part of the exact fixture. The replay checks every fixture coordinate against the pinned interval midpoints and uses the unrounded component intervals to enclose the actual cross slack in \([0.256772764619,0.256772764620]\). This instance verifies the one-leg geometry in site coordinates. Applying the two-block residual formula in spectral coordinates requires the light/heavy projections of each vector. [Original witness intervals][leakjson]

## Scope of the four questions

1. The calculation checks the finite overlap algebra that enters a conditional upper bound on a Higgs-induced mixing mechanism for the reference top input. A common action still needs an electroweak potential, kinetic normalization, thresholds and higher-loop matching.
2. The argument takes the light/heavy splitting as input. A four-dimensional chiral operator and a dynamical selection of three generations remain open.
3. The result concerns the original unit onsite top vertex. A full Yukawa sector, mixing, neutrino operator and baryon selection rule still need derivations from the same action.
4. Lorentzian spin-two propagation, Newton normalization and vacuum energy require their own common-action derivations.

The kernel checks finite coordinates, with the zero index and reported intervals supplied from the published experiments. The single-action score remains \(0/4\). [Original problems][four]

## Replay and package status

In the replay directory, retain the two existing JSON certificates alongside the Lean source and run the following command with Python 3.9 or newer and the installed Lean toolchain. The argument is a fresh scratch directory. The script looks up the pin's toolchain, checks the Lean release commit, retrieves only the transitive project sources using the established `--src-deps` approach, and builds them in a fresh output tree. [Earlier 34-module replay][previous]

~~~sh
python3 -B replay-ch39-top-higgs-complex-gram.py path-to-new-scratch
~~~

The replay builds 38 Omega modules from source under `leanprover/lean4:v4.35.0` at Lean commit `eb6cafb7290e8bd5f2937522d8d804f58f02bafc`. Lean uses its bundled Init artifacts and the project closure has no Mathlib. The actual `#print axioms` reports `[propext]` for the upstream rational Cauchy–Schwarz and the new ordered block inequality. It reports no axioms for the upstream identity, the new block identity, and the three concrete checks.

The independent OmegaMath `dev` pin is `c57a65d755fae6bbd7324b6c93b43e5032f66652`, merged in PR #99. The released package `v0.2.2` and the manifest at `trureturing@624b4fc9057975fc8ec7b665122ac4b61979111d` still identify `c64650600c048fead65474535c97ea3586d63c28`. This experiment is an independent source replay, with no frozen trureturing declaration. [OmegaMath PR #99][pr] · [Release][release] · [trureturing manifest][manifest]

[omega]: https://github.com/the-omega-institute/OmegaMath/blob/c57a65d755fae6bbd7324b6c93b43e5032f66652/src/OmegaMath/Matrix/LagrangeSchur/ComplexGram.lean
[pr]: https://github.com/the-omega-institute/OmegaMath/pull/99
[release]: https://github.com/the-omega-institute/OmegaMath/releases/tag/v0.2.2
[manifest]: https://github.com/the-omega-institute/trureturing/blob/624b4fc9057975fc8ec7b665122ac4b61979111d/lake-manifest.json
[leak]: https://github.com/the-omega-institute/trureturing-experiments/blob/ee71494d2519ba25a5d556633d86c2fc6d3a045c/experiments/ch39-omega-research/replay/ch39-native-top-heavy-probability.md
[leakjson]: https://github.com/the-omega-institute/trureturing-experiments/blob/ee71494d2519ba25a5d556633d86c2fc6d3a045c/experiments/ch39-omega-research/replay/ch39-native-top-heavy-probability.json
[mass]: https://github.com/the-omega-institute/trureturing-experiments/blob/8aa283503fa3f3ad32f6739004b53ebd3734ca21/experiments/ch39-omega-research/replay/ch39-native-top-higgs-mass.md
[previous]: https://github.com/the-omega-institute/trureturing-experiments/blob/1aa5ed9e85041d544a3741fc3c9f77232cba5364/experiments/ch39-omega-research/replay/replay-ch39-equal-action-omega.py
[four]: https://github.com/the-omega-institute/trureturing-books/blob/6d786e27c663a92af0dddfb1cdd271e193efbe7f/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#L585
