# Exact complex readout for a rank-five graph projector

On \(\mathbb C^5\otimes\mathbb C^5\), write \(q(\rho)\) for the largest expectation on a complex unit product and \(b=1/25+\epsilon\) for the cap. The state \(\rho\) must be positive semidefinite with trace one. At zero slack the state is \(I_{25}/25\) by the landed theorem, so every rank-five orthoprojector has readout \(1/5\). For \(\epsilon>0\), write
\[
T=\frac{bI-\rho}{25\epsilon},\qquad
\operatorname{Tr}T=1,\qquad
0\le\langle x\otimes y,T(x\otimes y)\rangle,\qquad
T\preceq L I,\quad L=\frac{b}{25\epsilon}.
\]
Then \(\operatorname{Tr}(P\rho)=5b-25\epsilon\operatorname{Tr}(PT)\). The PSD condition on \(\rho\) is exactly the displayed bound on \(T\). [Landed zero endpoint, commit 5418493513a97139c139f7530365e7f72a0ec90d](https://github.com/the-omega-institute/trureturing/blob/5418493513a97139c139f7530365e7f72a0ec90d/D5/S3/Quantum/Information/GramGeometry/ComplexProductCapEndpoint.lean)

## Exact finite-slack continuation

Let \(f_{ij}=(|ij\rangle-|ji\rangle)/\sqrt 2\), \(G=\{12,13,14,23,24\}\), \(P_*=\sum_{ij\in G}|f_{ij}\rangle\langle f_{ij}|\), \(r=(1+\sqrt{17})/2\), and \(c_*=r/2\). The trace-one block-positive witness below gives the slope \(\kappa_*=5+25c_*\) through
\[
\epsilon_*=\frac{357-25\sqrt{17}}{42950}\doteq0.00591205 .
\]
The exact optimum at **this fixed projector**, over all physical trace-one complex states with \(q(\rho)\le b\), is
\[
F_{P_*}(\epsilon)=
\begin{cases}
1/5+\kappa_*\epsilon,&0\le\epsilon\le\epsilon_*,\\
6b+4\sqrt{b(23b-1)/2},&\epsilon_*\le\epsilon\le4/525,\\
10b,&4/525\le\epsilon\le3/50,\\
1,&\epsilon\ge3/50.
\end{cases}
\]
Each value is a lower bound for the unrestricted rank-five readout. The middle branch gives an affine constructive continuation from \(F_{P_*}(\epsilon_*)\) through \(\epsilon_1=4/525\) with slope \(21\sqrt{17}-53\doteq33.5852\). Mixing the two states at those endpoints attains the secant. The curved branch gives strictly larger readout at interior slack. Its second derivative with respect to \(b\) is negative, since for \(h(b)=\sqrt{Ab^2-Bb}\) one has \(h''(b)=-B^2/(4h(b)^3)\).

For \(t\in[2/r,1]\), put \(w=(1,1,t,t,0)\), \(D=2(1+t^2)\), and
\[
S_w|ij\rangle=w_iw_j|ji\rangle,\qquad
\rho_t=\frac{I-S_w}{25-D},\qquad
b=\frac1{25-D},\quad \epsilon=\frac{D}{25(25-D)}.
\]
Here \(S_w\) acts on singleton \(|ii\rangle\) by \(w_i^2\) and on each \((|ij\rangle,|ji\rangle)\) by \(w_iw_j\) times the swap. Hence \(\lambda_{\max}(S_w)=1\), \(\operatorname{Tr}S_w=D\), and \(\rho_t\) is PSD with trace one. The product expectation of \(S_w\) is \(\left|\sum_i w_i \bar x_i y_i\right|^2\). The coordinate product \(|12\rangle\) gives zero, so \(q(\rho_t)=b\). The five lowest eigenvalues of \(S_w\) are \(-1,-t,-t,-t,-t\), with the \(t=1\) tie allowing the same five modes. The readout is \((6+4t)b\) and \(t^2b=(23b-1)/2\). At \(t=2/r\) this is the endpoint witness at its PSD boundary, and at \(t=1\) it gives \(b=1/21\) and readout \(10/21\).

For a rational instance take \(t=4/5\). Equivalently use \(a=(5,5,4,4,0)\) and
\[
 \rho|ij\rangle=\frac{25|ij\rangle-a_i a_j|ji\rangle}{543}.
\]
Its slack is \(82/13575\), its exact cap is \(25/543\), its rank is 22, and its five leading eigenvalues are \(50/543,45/543,45/543,45/543,45/543\). The rank-five projector \(P_*\) therefore reads \(230/543\). The secant from \(\epsilon_*\) to this rational example has slope \((543\sqrt{17}-845)/38\doteq36.6802\).

For the upper certificate in the curved interval define \(c=1/t\) and \(p=1/2+t-1/t\ge0\). For each \(ij\in G\), set \(s=w_j/w_i\) and define the product vector
\[
v_\zeta=(\sqrt s\,e_i+\zeta e_j)\otimes(\sqrt s\,e_i-\zeta e_j),
\quad \zeta\in\{1,-1,i,-i\}.
\]
The sum \(\sum_\zeta |v_\zeta\rangle\langle v_\zeta|/(8s)\) contributes \(s/2,1/(2s),1/2,1/2\) on \(ii,jj,ij,ji\), respectively, and \(-1/2\) at \((ij,ji)\) and its conjugate. Across the five edges the \(|ii\rangle\) costs are \(1/2+t,1/2+t,1/t,1/t,0\). The edge terms and the nonnegative remaining coordinate diagonals therefore give the separable operator
\[
P_*+cI+p\bigl(|11\rangle\langle11|+|22\rangle\langle22|\bigr).
\]
Pair with \(T\), using \(T\preceq L I\), to obtain \(-\operatorname{Tr}(P_*T)\le c+2pL\). For the constructed state \(T=S_w/D\) and \(L=1/D\), and the bound equals \((1+4t)/D\). Taking \(t=2/r\) instead gives \(p=0\) and an affine upper bound for this projector at all positive slack. The fixed \(T\) meets the PSD restriction through \(\epsilon_*\).

For the \(10b\) bound, take the edge terms alone at \(t=1\). They sum to \(P_*+\sum_i(\deg_G(i)/2)|ii\rangle\langle ii|\). This is separable, so \(-\operatorname{Tr}(P_*T)\le5L\), giving \(5b+25\epsilon(5L)=10b\). Mix \(\rho_1\) with \(P_*/5\) to attain this bound on \(1/21\le b\le1/10\). Both endpoint states give their caps on \(|12\rangle\), and \(q(P_*/5)=1/10\) because \(P_*\) is dominated by the orthoprojector onto \(\wedge^2\mathbb C^5\), whose largest product expectation is \(1/2\). Use \(P_*/5\) for every \(b\ge1/10\).

## Exact exclusion for five antisymmetric modes on a common four-dimensional support

Let \(K\subseteq\mathbb C^5\) have dimension four and let \(P\) project onto a five-dimensional subspace of \(\wedge^2 K\). Up to a common local unitary, write \(K=A\oplus B\) with \(A=\operatorname{span}(e_1,e_2)\), \(B=\operatorname{span}(e_3,e_4)\). The projector has form
\[
P=P_{\mathrm{cross}}+|\alpha f_{12}+\beta f_{34}\rangle
                          \langle\alpha f_{12}+\beta f_{34}|,
\qquad \alpha,\beta\ge0,\quad \alpha^2+\beta^2=1,
\]
where \(P_{\mathrm{cross}}\) projects onto the four antisymmetric cross pairs. Indeed the orthogonal complement of the range in \(\wedge^2 K\) is a single two-form. Its complex skew coefficient matrix \(M\) can be reduced to two skew \(2\times2\) blocks by unitary congruence. To see this, the antilinear map \(v\mapsto M\bar v\) squares to \(-MM^*\) and preserves each eigenspace of \(MM^*\). On a positive eigenspace it is a scalar times an antiunitary, and there it pairs any unit \(v\) with an orthogonal \(M\bar v/\|M\bar v\|\), because \(\bar v^{\mathsf T}M\bar v=0\). Remove the pair and repeat in its orthogonal complement. The zero eigenspace supplies zero blocks. Independent phases of the two coordinate planes absorb the sign between the coefficients of the complementary line.

In this family the exact least \(c\) for which \(cI+P\) is separable is
\[
 c(\alpha,\beta)=\frac{1+\sqrt{17-4\alpha^2\beta^2}}{4}.
\]
For necessity, compress \((cI+P)^{\Gamma_B}\) to the span of \((|11\rangle+|22\rangle)/\sqrt2\) and \((|33\rangle+|44\rangle)/\sqrt2\). The compression is \(\begin{pmatrix}c-\alpha^2/2&-1\\-1&c-\beta^2/2\end{pmatrix}\). A separable matrix has positive partial transpose, requiring \(c\ge c(\alpha,\beta)\).

For sufficiency take \(c=c(\alpha,\beta)\), \(k_A=2c-\alpha^2\), \(k_B=2c-\beta^2\), so \(k_A,k_B>0\) and \(k_A k_B=4\). Let \(\Phi\) average product projectors under \(U\otimes U\) for \(U=U_A\oplus U_B\), with \(U_A,U_B\) independent in the 24-element group
\[
\left\{ Q C^j \ \middle|\ Q\in\{\pm I,\pm iX,\pm iY,\pm iZ\},\quad
 j=0,1,2\right\},\qquad C=(I+iX+iY+iZ)/2 ,
\]
where \(X,Y,Z\) are the Pauli matrices. Use \(Ue_5=e_5\) for the ambient extension. Write \(p_A,p_B\) for the singlet projectors, \(s_A,s_B\) for the symmetric three-dimensional projectors on \(A^{\otimes2},B^{\otimes2}\), \(D_\times\) for the identity on \((A\otimes B)\oplus(B\otimes A)\), \(J_\times\) for swap on that cross space, and \(O=|f_{12}\rangle\langle f_{34}|+|f_{34}\rangle\langle f_{12}|\).

- Average the outer product of \((k_A^{1/4}e_1+k_B^{1/4}e_3)\otimes(k_A^{1/4}e_1-k_B^{1/4}e_3)\). This gives \(k_A s_A/3+k_B s_B/3+(D_\times-J_\times)/2\).
- Average twice the outer product of \((\sqrt\alpha e_1+\sqrt\beta e_3)\otimes(\sqrt\alpha e_2+\sqrt\beta e_4)\). This gives \(\alpha^2(p_A+s_A/3)+\beta^2(p_B+s_B/3)+\alpha\beta(O+D_\times/2)\).
- Average \(2c\) times each of the coordinate product projectors \(|12\rangle\langle12|\), \(|34\rangle\langle34|\). The resulting terms are \(c(p_A+s_A/3)\) and \(c(p_B+s_B/3)\).
- Add \((c-\alpha\beta/2)D_\times\) and \(c\) times each coordinate product projector with at least one index 5.

The coefficient \(c-\alpha\beta/2\) is nonnegative, and the terms sum entrywise to \(cI+P\). This gives a finite certificate with at most \(4\cdot576+17=2321\) product terms. The symbolic four-seed averages and the PPT compression are replayed in [verify.py](verify.py).

By pairing the certificate with any trace-one block-positive \(T\), the affine coefficient at \(P\) is at most \(5+25c(\alpha,\beta)\). It is attained by the partial transpose of a pure projector for the null eigenvector of the displayed compression at \(c=c(\alpha,\beta)\), as that vector has zero pairing with \((cI+P)^{\Gamma_B}\). The corresponding \(T\) has largest eigenvalue at most one, so it is physically admissible at least through \(\epsilon=1/600\). For \(\alpha\beta>0\), the resulting slope is strictly below the graph value. For \(\alpha=\beta=1/\sqrt2\), the exact slope is \(145/4\).


The same finite sum also computes the physical readout in this family through \(\epsilon_1=4/525\). Swap the planes if needed to arrange \(d=\beta^2\le1/2\). Let \(t_d>0\) solve \(t_d-1/t_d+1/2-d=0\), so \(2/r\le t_d\le1\). For \(t\in[t_d,1]\) use
\[
 c_t=1/t+d/2,\qquad p_t=t-1/t+1/2-d,\qquad k_A=2t,\qquad k_B=2/t .
\]
Keep the same four seeds and the same remaining coordinate terms, with \(c_t\) in place of \(c\). The sum is now \(P+c_t I+(2p_t/3)s_A\), with all coefficients nonnegative. Pairing with \(T\preceq L I\) gives \(m\le c_t+2p_tL\). At the slack \(\epsilon(t)=2(1+t^2)/[25(23-2t^2)]\), the state \(\rho_t\) above attains that bound for this \(P\), since \(L=1/[2(1+t^2)]\) and the readout on its five specified modes is
\[
 \operatorname{Tr}(P\rho_t)=b\bigl[5+(1-d)+dt^2+4t\bigr].
\]
Here the cross modes have \(S_w\)-eigenvalue \(-t\), and the oblique line has \(S_w\)-expectation \(-(1-d)-dt^2\). At \(t=t_d\), \(p_t=0\) and \(c_t=c(\alpha,\beta)\), so the same block-positive \(T=S_w/[2(1+t_d^2)]\) gives the exact fixed-projector affine line from zero to \(\epsilon(t_d)\). This explicitly certifies the physical interval for that slope. From \(\epsilon(t_d)\) to \(\epsilon_1\) the graph projector reads at least as much, since its curved-branch value exceeds the oblique value by \(bd(1-t^2)\). Between \(\epsilon_*\) and \(\epsilon(t_d)\) the difference between the graph and oblique values is concave, with nonnegative values at both endpoints. Before \(\epsilon_*\) the graph slope is at least the oblique slope. Thus the graph maximizes the physical readout in this common-support class throughout \(0\le\epsilon\le4/525\).

## Exact replay

The four branches give the optimum for the specified projector. The proof also compares all projectors with five antisymmetric modes on a common four-dimensional support for \(0\le\epsilon\le4/525\). The optimum over arbitrary rank-five projectors remains open.

Run the symbolic replay in an environment with Python, NumPy and SymPy. The recorded execution used NumPy 2.4.6 and SymPy 1.14.0.

    python3 -IB verify.py

The replay checks the rational spectral example, the matching graph duals, the symbolic finite product-state averages and the partial-transpose compression. [Recorded result](replay.txt)
