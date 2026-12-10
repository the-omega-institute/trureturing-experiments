# A fixed local herald for the five-by-five octonion Gram

Take the eight-output multiplication factor \(G\) given by the canonical signed octonion product restricted on both inputs to \(e_0,\ldots,e_4\). Write \(C=G^{\mathsf T}G\) and \(\rho=C/25\), and use its complexification on \(\mathbb C^5\otimes\mathbb C^5\). The octonion norm law gives exact real product flatness. The product table gives raw trace 25 and raw purity 89. [Canonical norm-composition factor](https://github.com/the-omega-institute/trureturing/blob/b4ab34a0138a599860855a554bc8bbf5bffb47bc/D5/S3/Quantum/AURICOmega/Klein64OctantFixedFrames/RealCompositionCompression.lean#L196)

Let \(A\) and \(B\) have the following ordered columns, each divided by \(\sqrt2\).
\[
 A_0=e_0+i e_1,\quad A_1=e_2+i e_3,\qquad
 B_0=e_2-i e_3,\quad B_1=e_0+i e_1.
\]
The resulting \(A\) and \(B\) are isometries from \(\mathbb C^2\) into \(\mathbb C^5\). Their adjoints are the fixed local success maps. For \(v=e_0+i e_1\) and \(w=(0,1,-1,0)^{\mathsf T}\), the unnormalized products in order \(00,01,10,11\) are \(0,2v,-2v,0\). Including both isometry normalizations gives \(G(A\otimes B)=v w^{\mathsf T}\). Writing \(W=A\otimes B\), the success branch is
\[
 W^\dagger\rho W=\frac2{25}ww^\dagger .
\]
Its trace is \(4/25\), and its normalized state is the singlet \(|\psi^-\rangle=(|01\rangle-|10\rangle)/\sqrt2\).

## Optimality for one product success branch

For arbitrary complex local success contractions, let \(A,B\) be their adjoints and let \(p\) be the trace of their success output. Suppose the output upon success is exactly the singlet. Exact real product flatness of the real symmetric raw Gram gives \(C^\Gamma=2I-C\) by double polarization. The replay also checks this equality entry by entry. If \(Q(x,y)=(x\otimes y)^\dagger C(x\otimes y)\), the partial-transpose identity gives \(Q(x,y)+Q(x,\overline y)=2\|x\|^2\|y\|^2\). Each term is nonnegative because \(C\succeq0\). Thus the \(01\) diagonal entry of the normalized-input success output is at most \(2/25\), using \(\|A_0\|,\|B_1\|\le1\). Exact singlet output makes that entry \(p/2\). Therefore \(p\le4/25\), with equality for the fixed maps above.

The two success maps can act before the choices of local Pauli directions. In this finite tensor product model, the conditional correlator is \(-a\cdot b\). The directions \(a_0=z\), \(a_1=x\), \(b_0=(z+x)/\sqrt2\), and \(b_1=(z-x)/\sqrt2\) give absolute CHSH value \(2\sqrt2\). The chapter's remaining geometric task is to construct the two local instruments in distinct spacelike regions and preserve the singlet under preparation and transport. [Chapter composition issue](https://github.com/the-omega-institute/trureturing-books/issues/8449)

~~~sh
python3 -B experiments/quantum-geometry/replay/flat-product-fixed-herald-singlet.py
~~~
