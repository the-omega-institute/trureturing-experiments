# Coherent recoding on the marked three-qubit cut

The exact replay uses the Chapter 39 cut in \(A,B,S=(0,32,16)\) order. It reconstructs both standalone depolarizing averages and the full matched four-label channel on all 64 original computational matrix units per map. In each set, 32 units are off-diagonal in the physical spectator. The resulting complex-linear identities also hold with a reference system. The replay pins the source and output digests of the two sibling experiments. [Source pins](replay.py#L247)

## Encoding and serial maps

Let \(P\) be the projector onto the normalized Dicke kets \(d_0,\ldots,d_3\) in increasing excitation order, and put \(Q=I-P\). On \(AB\) use \(t_+=|00\rangle,\ t_0=(|01\rangle+|10\rangle)/\sqrt2,\ t_-=|11\rangle,\ s=(|01\rangle-|10\rangle)/\sqrt2\). Write \(hi=h\otimes|i\rangle_S\), \(q_1=(\sqrt2\,t_+1-t_00)/\sqrt3\) and \(q_2=(\sqrt2\,t_-0-t_01)/\sqrt3\). The columns of \(W\) are

| Input \(h\) | \(W(h0)\) | \(W(h1)\) |
| --- | --- | --- |
| \(t_+\) | \(d_0\) | \(q_1\) |
| \(t_0\) | \(d_1\) | \(-q_2\) |
| \(t_-\) | \(d_2\) | \(s0\) |
| \(s\) | \(d_3\) | \(s1\) |

Use \(J_i h=W(hi)\). The replay checks unitarity, \(J_0J_0^\dagger=P\), \(J_1J_1^\dagger=Q\), and \(W(I_{AB}\otimes Z_S)W^\dagger=P-Q\). For each \(AB\) Kraus operator \(L_\alpha\), the coded operator is \(J_0L_\alpha J_0^\dagger+J_1L_\alpha J_1^\dagger\). It commutes with \(P\), and the completeness sum is \(I_8\) by \(J_i^\dagger J_k=\delta_{ik}I_4\). Pairing the same \(\alpha\) in both sectors sends \(J_iMJ_k^\dagger\) to \(J_i\Phi(M)J_k^\dagger\) for the branch channel \(\Phi\), for all four pairs \((i,k)\). The same calculation gives the matching rule for composition through both stages.

The release frame is \(U=Z_A\otimes X_B\otimes I_S\). Use \(WU^\dagger\) on a released input and \(W^\dagger\) for output in the original chart. Use \(UW^\dagger\) for a return in release coordinates, with the final \(U^\dagger\) pullback. The replay exercises both charts.

The #3689 certificate supplies four equiprobable retained labels \(j\), with first-stage \(A_j\) and second-stage \(B_j\). For \(D(M)=\operatorname{tr}(M)I_4/4\) and \(T_\ell=[\sigma_\ell,\cdot]/(2i)\), the reconstructed maps are
\[
(\tfrac14\sum_j A_j)\otimes\mathrm{id}_S=D\otimes\mathrm{id}_S,\qquad
(\tfrac14\sum_j B_j)\otimes\mathrm{id}_S=D\otimes\mathrm{id}_S,\qquad
(\tfrac14\sum_j B_jA_j)\otimes\mathrm{id}_S=\Lambda_*\otimes\mathrm{id}_S,
\]
where \(\Lambda_*=D+\sum_\ell (K_*)_{\ell\ell}T_\ell\otimes T_\ell\) with \(K_*=\operatorname{diag}(6/41,6/41,23/164)\) in \(X,Y,Z\) order.

The exact proof uses the encoder's complete orthogonal partition and the decoder's certified reset equations for the standalone averages. For the matched map it takes the 110 specified Choi equations, recovers the 16 entries of the first row and column by the known common kernel, and recovers the ten remaining upper-triangle entries by trace preservation. The kernel comes from the orthogonality of each encoder column to its decoder's complementary columns, with the inverse diagonal factor in the decoder cancelling the kernel's diagonal entries. The replay checks the exact completed Choi matrix against the pinned target and the decoded eight-dimensional output against a direct Pauli computation. It also contracts the four actual branch formulas at the rational certificate center, checking all 256 Choi entries per map to a strict rational bound of \(10^{-12}\). The certificate's fixed point and Gram correction supply the exact branch equalities. [Four-label certificate](../ch39-four-label-serial/README.md) · [Exact replay](replay.py)

## Physical availability

One sufficient extra operation is the calibrated, coherent selective swap \(B\) of \(d_3=|111\rangle\) with \(s0\), fixing their orthogonal complement. The replay synthesizes \(W\) with a single \(B\) and two plane rotations. Each rotation uses \(B\) twice together with a rotation within \(P\) and a swap within \(Q\). In the ordered plane \((d,q)\) write \(R(d,q;c,r)\) for the matrix \(\bigl(\begin{smallmatrix}c&-r\\r&c\end{smallmatrix}\bigr)\). The circuit, in right-to-left order, is
\[
R(d_1,q_1;\sqrt{2/3},1/\sqrt3)\,R(d_2,q_2;1/\sqrt3,-\sqrt{2/3})\,B.
\]
The inverse reverses this circuit. This is a sufficient gate recipe using five calls to \(B\) per direction.

Operational use on the folded apparatus is conditional on coherent access to the *marked physical* \(S\) at site 16 jointly with the marked \(AB\) payloads, or phase-preserving transport and storage that enable the same joint operations and return. It requires the calibrated swap (or equivalent coherent sector mixing) at the coding and decoding boundaries, calibrated intra-sector controls and preparations/effects, and the same input-independent retained label at both stages. Each stage uses a fresh ready environment shared coherently across the two sectors in the same Kraus basis. Environments of dimensions four and twelve suffice for the two stages. Any route, storage, and return needed to reach the physical interfaces must preserve cut coherences and correlations with references. The recorded chart supplies a conditional coherent route for \(A\) to the joint \(AB\) analyzer at site 32, with \(S\) at site 16 and a classical matcher there. Coherent coupling or delivery of \(S\) for this recoding is an additional MODEL premise. [Calibration checks](replay.py#L117)

Inside the code the identity spectator is the algebra \(W(I_{AB}\otimes M_2)W^\dagger\). At the reconstructed endpoints it is the literal marked \(S\). The boundary action \(W(s0)=|111\rangle\) changes the physical spectator and takes a \(Q\)-supported state into \(P\). A preparation/measurement interface supplied directly on \(P\) can use the four-dimensional \(J_0\) corner for a fixed logical spectator. Arbitrary cut states require both sectors and their coherences. Direct projection of the physical \(S=0\) slice has Gram eigenvalues \(1,2/3,1/3,0\), so that projection loses the singlet even with heralding.

On \(|000\rangle\), both coded resets have \(Q\)-probability \(0\) and physical \(S=1\) probability \(1/2\). The coded matched map gives \(0\) and \(37/82\), respectively. Each decoded reset gives \(Q\)-probability \(1/2\) and marked \(AB\) singlet probability \(1/4\). The decoded matched map gives \(37/82\) and \(29/164\). The decoded spectator is still \(S=0\) on this input. In #3696 every endpoint that preserves \(P\) and acts as \(\Phi\otimes\mathrm{id}_S\) fixes all \(P\)-supported operators. The decoded leakage demonstrates exactly where its sector-preservation hypothesis fails. [Obstruction and exact leakage](../ch39-symmetric-sector-spectator/README.md)

## Reproduce

With assertions enabled, run from this directory using Python 3.11, SymPy 1.14.0, NumPy 2.4.6, and mpmath 1.3.0. The run recorded here used Python 3.11.18.

~~~sh
python3 -IB replay.py
~~~

The replay runs the two sibling experiments and verifies their output digests before comparing the coded maps. The new replay uses rational and algebraic arithmetic. The #3689 replay proposes inverse matrices with floating point and checks their certification bounds exactly. The command prints the interference, leakage, and matrix-unit comparison results as JSON.

The [retained-memory bound](retained-memory.md) determines the minimum under a pure four-dimensional encoder discard cap. It also replays the obstruction to merging any pair of these fixed encoders and using an arbitrary decoder for the grouped label.

The [common Bell-shift basis bound](common-bell-shift.md) excludes three-public realizations whose encoders mix one common Bell-shift unitary basis. The replay includes overlapping atom supports and arbitrary CPTP decoders.

With arbitrary Kraus supports, every public weight in an exact three-label realization exceeds \(13967/100000\). The same model implies encoder and decoder Choi ranks of at least three at each label. [Proof and exact replay](arbitrary-encoder-weights.md)

The uniform trine lift realizes both standalone resets, the prescribed matched payload kernel with Choi rank 15, and singlet return \(153/328\) with three CPTP branch pairs. Its full matched payload Choi matrix differs from the calibrated endpoint in 39 entries. [Construction and exact discrepancy](uniform-trine-kraus-lift.md)

In the same decoded model the two-sided bound gives \(14061/100000<p_j<12019/25000\) at each label. If the largest weight is at least \(12/25\), the smallest lies in \((39/250,113/500)\) and the middle lies in \((7331/25000,91/250)\). The full three-label feasibility problem remains open. [Proof and exact replay](arbitrary-weight-tight-interval.md)

The R457 cross-label rotation decreases the squared input-Bell-3 error below the fixed transported block floor by more than \(3/500000\) and improves the full squared payload residual over the specific R456 point by more than \(19971/10^9\). The general three-label target remains open. [Construction and exact replay](trine-cross-label-rotation.md)

The R459 correction lowers the full squared payload error from the R458 witness by more than \(4648/10^7\) and the Bell-1/2 coherence contribution by more than \(9255/10^9\). Both endpoints have the same 63 discrepancies while preserving both resets, rank 15, and singlet return \(153/328\). [Endpoint construction and exact replay](trine-second-bell-pair.md)
