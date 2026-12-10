# Sharp PPT purity at block degree at most three

Let \(C\) be a real symmetric raw Gram on \(\mathbb R^5\otimes\mathbb R^5\), positive semidefinite with positive complex second-factor partial transpose. Assume \((x\otimes y)^TC(x\otimes y)=\|x\|^2\|y\|^2\) for every real \(x,y\). Write \(X=C-I\). The product-coordinate diagonal gives \(\operatorname{tr}C=25\), and double polarization gives \(X\in\Lambda^2\mathbb R^5\otimes\Lambda^2\mathbb R^5\). In particular \(X^\Gamma=-X\), so the PSD and PPT conditions together are equivalent to \(-I\preceq X\preceq I\). The raw purity is \(25+\|X\|_F^2\).

Assume that in some real orthonormal first-factor basis each block row of \(X\) has at most three nonzero \(5\times5\) blocks. Form the support graph in this basis on five first-factor indices. All edge blocks \(X_{ij}\) are arbitrary real skew matrices, with \(X_{ji}=-X_{ij}\). The bounds allow arbitrary second-factor block ranks and support. The result is
\[
   \max\operatorname{tr}C^2=45,\qquad
   \max\operatorname{tr}\big((C/25)^2\big)=9/125 .
\]

## Reducing the support graph

The complement of the support graph has no isolated vertex. Delete complement edges as long as this remains true. In the resulting edge-minimal graph each edge has a degree-one endpoint, so each connected component is a star. The component sizes are either \(5\) or \(3,2\). The support graph is contained, up to relabeling, in one of these two graphs:

- \(K_4\) and an isolated vertex.
- \(K_{3,2}\) plus one edge inside its part of size three.

The first pattern confines \(X\) to a 20-dimensional active space, so the contraction gives \(\|X\|_F^2\le20\).

## The weighted Schur bound

For the second pattern let left vertices be \(0,1,2\) and right vertices be \(3,4\), with the extra edge \(12\). Write
\[
   X=\begin{pmatrix}T&Y\\Y^T&0\end{pmatrix},\qquad
   T=\begin{pmatrix}0&0&0\\0&0&B\\0&-B&0\end{pmatrix},
   \qquad Q=I_5+B^2=I_5-B^TB .
\]
Here \(B\) is skew, \(0\preceq Q\preceq I_5\), and every \(Y_{ij}\) is skew. Set \(S_0=\sum_{j=3,4}Y_{0j}^TY_{0j}\). The skewness of each \(Y_{0j}\) and the \(00\) block of \(I-X^2\succeq0\) give \(S_0\preceq I_5\).

First take \(\|B\|_{\rm op}<1\). The two Schur complements of \(I\pm X\) over \(I_{15}\pm T\) give \(Y^T(I_{15}\pm T)^{-1}Y\preceq I_{10}\). Average them. Since the average of the inverses is \((I_{15}-T^2)^{-1}\), this yields
\[
   Y^T M Y\preceq I_{10},\qquad M=\operatorname{diag}(I_5,Q^{-1},Q^{-1}).
\]
If \(V=\ker Q\), then the sum of the kernels of \(I_{15}+T\) and \(I_{15}-T\) is the direct sum of the copies of \(V\) in rows 1 and 2. Positivity of \(I\pm X\) forces \(Y^T\) to vanish on that sum because a vector with zero quadratic form in a PSD matrix lies in its kernel. Thus \(Y_{ij}\) for \(i=1,2\) has range in \(V^\perp\) and, by skewness, kills \(V\). Restrict the left space to the orthogonal complement of those two copies of \(V\). The same averaging gives \(Y^TMY\preceq I_{10}\) with \(M=\operatorname{diag}(I_5,Q^\dagger,Q^\dagger)\), where \(Q^\dagger\) is the inverse on \(V^\perp\) and zero on \(V\).

Take the trace against \(Q\oplus Q\). The left side becomes
\[
  \operatorname{tr}(Q S_0)+
     \sum_{i=1,2;\,j=3,4}
       \| (Q^\dagger)^{1/2}Y_{ij} Q^{1/2}\|_F^2 .
\]
Each squared norm in the sum is at least \(\|Y_{ij}\|_F^2\). In an orthonormal eigenbasis of \(Q\), the two entries of a skew matrix belonging to indices \(\alpha<\beta\) have the same squared magnitude. Their joint weight is \(q_\beta/q_\alpha+q_\alpha/q_\beta\ge2\) when both eigenvalues are positive. Entries on \(\ker Q\) vanish by the preceding argument. Therefore
\[
\begin{split}
  \|Y\|_F^2
  &\le 2\operatorname{tr}Q+\operatorname{tr}\big((I_5-Q)S_0\big)\\
  &\le 5+\operatorname{tr}Q=10-\|B\|_F^2,\\
  \|X\|_F^2&=2\|Y\|_F^2+2\|B\|_F^2\le20.
\end{split}
\]
In particular the total deficit of the two right block rows, \(\operatorname{tr}(I_{10}-Y^TY)\), is at least \(\|B\|_F^2\). Simultaneous saturation of the right rows forces \(B=0\).

Half of the centered energy deficit \(20-\|X\|_F^2\) splits into three nonnegative terms:
\[
\begin{split}
10-\|B\|_F^2-\|Y\|_F^2
={}& \operatorname{tr}\big((Q\oplus Q)(I_{10}-Y^TMY)\big)\\
 &+\operatorname{tr}\big((I_5-Q)(I_5-S_0)\big)\\
 &+\sum_{i=1,2;\,j=3,4}\sum_{\substack{\alpha<\beta\\q_\alpha q_\beta>0}}
 \frac{(q_\alpha-q_\beta)^2}{q_\alpha q_\beta}|(Y_{ij})_{\alpha\beta}|^2 .
\end{split}
\]
In the last term the entries are taken in the eigenbasis of \(Q\). For feasible \(X\), equality is equivalent to the averaged Schur slack vanishing on the two right copies of \(\operatorname{im} Q\), the row-zero slack vanishing on \(\operatorname{im}B\), and the four blocks in the sum commuting with \(Q\).

## Strictness on an isolated-vertex pattern

For equality on \(K_4\) and an isolated vertex, the 20-dimensional active restriction would have to square to identity. Identify the first-factor four-space with the real quaternions. Let \(L_1,L_2,L_3\) and \(R_1,R_2,R_3\) be left and right multiplication by the imaginary units. They are skew, anticommute within each triple, and commute across triples. They span \(\mathfrak{so}(4)\), and \(I,L_a,R_b,L_aR_b\) form a basis of real \(4\times4\) matrices.

Write the active restriction as \(\sum_a L_a\otimes F_a+\sum_b R_b\otimes G_b\), with \(F_a,G_b\) skew on \(\mathbb R^5\). Reading the coefficients of its square in that basis shows that squaring to identity forces
\[
   [F_a,F_c]=[G_b,G_d]=0,\qquad F_aG_b+G_bF_a=0,\qquad
   -\sum_a F_a^2-\sum_b G_b^2=I_5 .
\]
A commuting triple of real skew matrices on an odd-dimensional space has an odd-dimensional common kernel. The commuting normal matrices have a joint orthonormal eigenbasis over \(\mathbb C\), and their nonzero joint eigenvalue tuples occur in conjugate pairs of equal multiplicity. The common kernel of the \(F_a\) is preserved by each \(G_b\) by anticommutation. The \(G_b\) restricted to this odd-dimensional kernel commute and remain skew, so they have a common kernel there. A nonzero vector in that joint kernel contradicts the scalar-basis coefficient above. By compactness of the contractions with this fixed pattern, its maximum is strictly below 45.

## Sharpness and a local obstruction

Put \(J_{ij}=e_i e_j^T-e_j e_i^T\), with indices modulo five. The five-rectangle contraction \(\sum_i J_{i,i+1}\otimes J_{i+2,i+4}\) gives 10 disjoint product-coordinate edges of magnitude one. It has \(X^2\) equal to a rank-20 projection, with first-factor support a five-cycle. The cycle can be labeled \(0,3,1,2,4,0\) inside the second maximal pattern. Its \(B\) has rank two and both nonzero singular values equal one, so this also attains the weighted right-row deficit bound with nonzero \(B\).

The degree-two row bound \(\operatorname{tr}(X^2)_{ii}\le4\) fails at degree three. Consider a first-factor star centered at 0 and set its three outgoing blocks to
\[
   (J_{01}+J_{34})/\sqrt 2,\qquad J_{12}/\sqrt 2,\qquad
   (J_{20}+J_{34})/\sqrt 2 .
\]
The concatenated row \(U\) has \(UU^T=I_5\). Since \(X\) is the symmetric dilation of \(U\), it is a contraction, has \(\|X\|_F^2=10\), and has raw purity 35. Its center has row energy five. The extension to raw 45 therefore relies on the cross-block PSD constraints.

## Equality with a different kernel

Use indices from zero to four. For \(a<b\), write \(J_{ab}=e_ae_b^{\mathsf T}-e_be_a^{\mathsf T}\) on the factor indicated by its position. In the upper off-diagonal blocks of \(X\), use the following skew matrices. The lower blocks are their transposes and all omitted blocks vanish.

| Block | Second-factor matrix |
| --- | --- |
| \(03\) | \((J_{02}+J_{13})/\sqrt2\) |
| \(04\) | \((-J_{03}+J_{12})/\sqrt2\) |
| \(12\) | \(J_{01}\) |
| \(13\) | \(-J_{34}/\sqrt2\) |
| \(14\) | \(J_{24}/\sqrt2\) |
| \(23\) | \(J_{24}/\sqrt2\) |
| \(24\) | \(J_{34}/\sqrt2\) |

Write \(X=B_0+S/\sqrt2\), with \(B_0\) the symmetric dilation of block \(12\) and \(S\) the integer matrix from all the other blocks. The exact replay verifies \(B_0S=SB_0=0\), \(B_0^3=B_0\) and \(S^3=2S\). Consequently \(X^3=X\), so its eigenvalues are in \(\{-1,0,1\}\). Also \(\operatorname{tr}(B_0^2)=4\) and \(\operatorname{tr}(S^2)=32\), giving \(\operatorname{tr}(X^2)=20\). The two Grams \(I\pm X\) are real product-flat PPT and reach raw purity 45.

Write \(ij\) for \(e_i\otimes e_j\), with the second \(e\) taken in the second factor. The replay verifies that the projector \(I-X^2\) is the sum of the normalized projectors on the following five orthogonal vectors:
\[
04,\quad 12-23,\quad 13+22,\quad 31+40,\quad -30+41 .
\]
A nonzero combination of the middle two vectors has a rank-two coefficient submatrix on rows \(1,2\) and columns \(2,3\). The absolute value of its determinant is the sum of the two coefficient squares. The last pair gives the same absolute determinant on rows \(3,4\) and columns \(0,1\). Thus the kernel contains exactly one real product line. The five-rectangle witness and its negative each have five product lines in their centered kernels, which an independent local orthogonal conjugation preserves. [The signed five-rectangle orbits](flat-product-ppt-signed-orbits.md)

The degree-five crossed trace from that result equals \(-10\) on \(X\). In the expansion on the nine rectangle terms, exactly forty contributions survive. Each uses block \(12\)'s term once and four scaled terms, with contribution \(-1/4\). Odd homogeneity gives \(+10\) on \(-X\). Together with the kernel test this gives at least four local orthogonal orbits at raw purity 45 in the block-degree-three class. Its full equality classification is open.

## Exact replay

The replay enumerates the five-vertex graphs, checks rational examples of the weighted Schur deficit, and verifies the stated polynomial, kernel and crossed trace evidence for the additional witness.

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-ppt-degree-three.py
~~~

The full five-by-five PPT maximum still lies in \([9/125,(469+6\sqrt{11})/6250)\) in trace-one units. Any feasible raw purity above 45 requires a first-factor vertex of degree four in every real orthonormal block basis. Applying the bound after swapping local factors gives the same conclusion about the second factor. [Full-model strict bound](flat-product-ppt-strict-gap.md)
