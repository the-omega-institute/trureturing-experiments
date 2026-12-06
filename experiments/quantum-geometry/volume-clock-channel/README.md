# Volume-clock jitter as a channel

With input-independent common jitter in the controlled-sign volume-clock model, the half-diamond distance to the closest mixture of local evolutions at a shared time is \(|a+b|/4\). Selecting the first system's energy label can change the second system's output by trace distance up to \(|a+b|/2\). Both quantities use the equal-volume two-factor algebra and physical norm. [Research issue #1495](https://github.com/the-omega-institute/trureturing-experiments/issues/1495) · [Landed state calculation](https://github.com/the-omega-institute/trureturing-experiments/blob/803e3e52b3fff233758938d010e3a65f19231759/experiments/quantum-geometry/volume-clock-jitter/README.md)

## Channel and shared time

Use the ordered joint energy basis \((00,01,10,11)\) and square-root frequencies \((1,5,5,7)\). At dimensionless clock reading \(\pi/2+X\), the diagonal unitary has entries \((1,e^{-4iX},e^{-4iX},-e^{-6iX})\) up to an overall phase. Its conjugation averaged over the real offset \(X\) is the Schur channel \(\Phi(\rho)=M\odot\rho\), with entrywise multiplication \(\odot\) and
\[
 M=\begin{pmatrix}
 1&a&a&-c\\
 \bar a&1&1&-b\\
 \bar a&1&1&-b\\
 -\bar c&-\bar b&-\bar b&1
 \end{pmatrix},
 \qquad
 a=\mathbb E e^{4iX},\quad b=\mathbb E e^{2iX},\quad c=\mathbb E e^{6iX}.
\]
It follows that \(M=4\Phi(|++\rangle\langle++|)\). The same identity holds for every shared-time channel, which averages conjugations by \(D\otimes D\) for \(D=\operatorname{diag}(1,h)\), \(|h|=1\). Equal nonzero local energy gaps let one shared time realize every \(h\). The mask determines the full channel, since its action on each computational matrix unit is multiplication by the corresponding entry.

Put \(z=a+b\). Define \(\Psi\) by the mask with moments \((a',b',c')=((a-b)/2,-(a-b)/2,c)\). The landed state calculation gives this mask as four times a realizable shared-time output on \(|++\rangle\). In particular, it is obtained by averaging the original density with its entrywise conjugate after exchanging both local energy labels, and the zero-sum moment condition gives the shared-time realization. Equality of the masks then realizes \(\Psi\) on every input. The same state calculation gives trace distance \(|z|/4\) from \(\Phi(|++\rangle\langle++|)\) to the entire shared-time state family. This is a lower bound on \(\tfrac12\|\Phi-\Theta\|_\diamond\) for every shared-time channel \(\Theta\). [State realization and distance proof](https://github.com/the-omega-institute/trureturing-experiments/blob/803e3e52b3fff233758938d010e3a65f19231759/experiments/quantum-geometry/volume-clock-jitter/README.md#distance-from-shared-classical-time)

## Exact diamond distance

Let \(P_{\mathrm e}\) project to \((00,11)\) and \(P_{\mathrm o}\) to \((01,10)\). The difference of the two masks vanishes within both parity blocks. Its even-to-odd block, in those orders, is
\[
\frac12\begin{pmatrix}z&z\\-\bar z&-\bar z\end{pmatrix}.
\]
Assume \(z\ne0\), and let \(U_{\mathrm e}=\operatorname{diag}(z/|z|,-\bar z/|z|)\) on the even subspace. Tensor the projections and \(U_{\mathrm e}\) with the identity on any reference system. For a density matrix \(\omega\) on the joint system and reference, the even-to-odd block of the output difference is \((|z|/2)U_{\mathrm e}P_{\mathrm e}\omega P_{\mathrm o}\). The other block is its adjoint. The Hermitian matrix with off-diagonal blocks \(N,N^\dagger\) and zero diagonal blocks has trace norm \(2\|N\|_1\), by the singular-value decomposition. Factoring through \(\sqrt{\omega}\) gives
\[
 \|P_{\mathrm e}\omega P_{\mathrm o}\|_1
 \le \|P_{\mathrm e}\sqrt{\omega}\|_2\|\sqrt{\omega}P_{\mathrm o}\|_2
 =\sqrt{\operatorname{tr}(P_{\mathrm e}\omega)
              \operatorname{tr}(P_{\mathrm o}\omega)}
 \le \tfrac12.
\]
Here \(\|\cdot\|_2\) is the Hilbert–Schmidt norm. The stabilized trace-distance maximum over states gives half the diamond norm of a channel difference. The parity bound holds for every finite reference and extends to \(z=0\) by the vanishing difference mask. The probe \(|++\rangle\) attains the bound because both parity probabilities are \(1/2\) and its cross block is rank one. Consequently,
\[
 \min_{\Theta\ \mathrm{shared\ time}}\tfrac12\|\Phi-\Theta\|_\diamond
 =\tfrac12\|\Phi-\Psi\|_\diamond=\frac{|z|}{4}.
\]
In particular, the full channel is a shared-time mixture exactly when \(z=0\). [Watrous, channel distinguishability and the diamond norm](https://theoryofcomputing.org/articles/v005a011/v005a011.pdf)

## Influence on the other subsystem

Write \(A\) for the system selecting an energy label and \(B\) for the system being read out. Fix the input state \(\omega\) of \(B\) and a possible reference, and vary the input of \(A\) between its two energy eigenvectors. In the energy basis of \(B\), the induced channels preserve the diagonal blocks of \(\omega\). They multiply the upper off-diagonal block \(C\) by \(a\) for label \(0\) and by \(-b\) for label \(1\). The trace distance between the outputs is therefore \(|z|\|C\|_1\). The same block inequality bounds this by \(|z|/2\), and \(B\) in \(|+\rangle\) with no reference attains it. For equal prior probabilities, the maximum success probability for telling the labels apart from this output is \(1/2+|z|/4\), by the trace-distance formula for binary discrimination. [Watrous, distinguishing quantum channels](https://cs.uwaterloo.ca/~watrous/TQI-notes/TQI-notes.20.pdf)

The bound also holds for two arbitrary joint inputs with the same input \(B\)-reference marginal. Let \(C_0,C_1\) be the upper \(B\)-off-diagonal blocks within the two diagonal \(A\)-blocks of the first input, with \(D_0,D_1\) the corresponding blocks for the second. Tracing out \(A\) fixes \(C_0+C_1=D_0+D_1\), and after the channel the difference of those marginal blocks is \(z(C_0-D_0)\). The total diagonal \(B\)-blocks still agree. If \(p_j,q_j\) are the input probabilities of \(A=j\), the block inequality gives \(\|C_j\|_1\le p_j/2\) and \(\|D_j\|_1\le q_j/2\). Since \(C_0-D_0=-(C_1-D_1)\),
\[
 \|C_0-D_0\|_1\le \tfrac12\min(p_0+q_0,p_1+q_1)\le\tfrac12.
\]
The earlier product pair attains \(|z|/2\) in this larger class too. At \(z=0\) each output marginal is a function of its own input marginal alone, on either side by exchange symmetry.

These quantities compare input preparations and conditional readings at one relational volume in the reduced model. A physical spacelike signaling test would also require spacetime localization and an intervention model.

## Exact replay

For deterministic \(Y=e^{2iX}=(7+24i)/25\), \(|z|=8/5\). For the optimizing shared-time mask, let the conjugate local phase \(\Lambda\) have values \(\lambda\) and \(-\lambda\) with weights \(4/5,1/5\), where \(\lambda=(5/3)a'\). Then \(|\lambda|=1\), \(\mathbb E\Lambda=a'\), and \(\mathbb E\Lambda^2=\lambda^2=-c\). The replay verifies half-diamond distance \(2/5\) and conditional trace distance \(4/5\) using exact rational arithmetic. It checks the attaining product input, an entangled reference input and a correlated pair with the same \(B\) marginal. Symmetric offsets \(X=\pm\pi/6\) yield exact shared-time channel equality and zero conditional distance.

~~~sh
python3 ch39-volume-clock-channel.py
~~~
