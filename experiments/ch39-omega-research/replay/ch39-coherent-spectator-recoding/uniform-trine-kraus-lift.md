# Uniform trine Kraus lift

On the calibrated cut \((A,B,S)=(0,32,16)\), the R454 construction and R455 audit lift the compressed trine of #3715 to three pairs of CPTP branches. Each public label has weight \(1/3\) and selects the encoder and decoder together. In the decoded chart each branch acts on the calibrated \(AB\) Bell payload in order \((s,X,Y,Z)\), tensored with \(\mathrm{id}_S\). Each stage uses a fresh environment, independent conditional on the public label. [Compressed trine and calibrated endpoint](arbitrary-encoder-weights.md)

## Kraus factors and exact checks

Use \(v_j=(1,0),(-1/2,\sqrt3/2),(-1/2,-\sqrt3/2)\) in public label order. The two internal branch coordinates are a control and a multiplicity index. Each reduced motif has four control vectors \(r_i\), one per Bell row. For multiplicity index \(k=0,1\) its Kraus row \(i\) is \((\sqrt3/2)r_i^{\mathsf T}\otimes (M_i)_{k,:}\), with \((M_i)=(I,X,Z,XZ)\). Transpose the decorated encoder motifs to obtain the encoder Kraus matrices. The replay specifies the three encoder and five decoder motifs and rotates their control directions by the trine angles. [Exact construction](uniform-trine-kraus-lift.py)

- The Kraus completeness sums are \(I_4\) for both stages at every label. Each encoder has Choi rank 6 and each decoder has rank 10.
- Both uniform standalone averages have payload Choi matrix \(I_{16}/4\), the exact Choi matrix of \(D(M)=\operatorname{tr}(M)I_4/4\). The replay checks \(D\otimes\mathrm{id}_S\) on all 64 decoded matrix units per stage, including the 32 off-diagonal in \(S\).
- The singlet compressions of the \(4p_j\)-weighted effects are \((2/3)P_j\) for the encoder and \((71/123)P_j+(11/246)I_4\) for the decoder, with \(P_j=v_jv_j^{\mathsf T}\otimes I_2\).
- With \(H=\operatorname{diag}(-30,64,64,66)\), all 180 matched Kraus products satisfy \(\operatorname{tr}(H B_{jb} A_{ja})=0\). The matched payload Choi matrix has a positive principal determinant on indices \(0,\dots,14\), with residue \(75\bmod 101\). Its rank is 15 and its kernel is exactly \(\mathbb{C}\operatorname{vec}(H)\).
- The singlet return is \(153/328=9gc/8\) at each label and in the matched average, with \(g=2/3\) and \(c=51/82\).

## Full endpoint discrepancy

Use the unnormalized reference-first Choi matrix, where zero-based indices \(4x+a,4y+b\) record \(\langle a|\Phi(|x\rangle\langle y|)|b\rangle\). The matched lift differs from the calibrated endpoint in 39 of 256 ordered payload entries. In particular, the singlet-to-\(Z\) entry \((3,3)\) is \(1/4\) for the lift and \(59/328\) for the target, a lift-minus-target difference of \(23/328\). The coherence entries \((0,5)\) and \((0,10)\) are zero for the lift and \(3/41\) for the target. The full symmetric difference is specified by the 27 upper-triangle entries in the receipt. It has zero output partial trace and annihilates \(\operatorname{vec}(H)\). Tensoring with the spectator gives 156 differing Choi entries in the Bell and spectator chart, or 512 in the decoded computational and spectator chart. [Exact receipt](uniform-trine-kraus-lift.json)

## Reproduce

With SymPy 1.14.0 and assertions enabled, run from this directory.

~~~sh
python3 -IB uniform-trine-kraus-lift.py
~~~

The replay uses exact rationals and radicals and reconstructs the target with the sibling #3715 replay. It checks the target's pinned numerator digest and computes the discrepancy from the Kraus products. [Pinned target replay](https://github.com/the-omega-institute/trureturing-experiments/blob/0ee0a2dd4bd0d92b81ffaa29c239f8c23d441a51/experiments/ch39-omega-research/replay/ch39-coherent-spectator-recoding/arbitrary-encoder-weights.py)

The symbolic replay follows the SymPy procedure in Kassis, Agarwal, He, Patel, and Brueckner (2026). [Scientific Agent Skills](https://doi.org/10.48550/arXiv.2609.00065)
