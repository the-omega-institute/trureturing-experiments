# Phase dependence of the shortest coefficient-optimal Pell histories

Use the fixed native laboratory model at trureturing revision `33b070763fe518b562f133e8d4abe9b2ea54f734`. The seed is \(ww^{\mathsf T}/10\) with \(w=(2,1,1,-2)^{\mathsf T}\). Every beat uses the same \(c=1-\eta\), followed by coordinate pinching and normalized squaring. The fixed Bell reader has norm \(L=2\sqrt2\). Allow any finite chronological word of native gates. Write
\[
a=\frac{1+c}{2c},\qquad d=2\log a+\log c,\qquad
H=\frac{\log(4/3)}{\log a},\qquad T_*=2\log(4/3).
\]
Let \(\eta\downarrow0\) along any sequence with \(\{H\}\to\theta\in(0,1)\). Among families whose loss is \((7L/32)\eta^2+o(\eta^2)\), the optimal scaled length is \(T_*+6\theta\). Every such family has \(\liminf\eta n\ge T_*+6\theta\). A positive-scoring family has \(\eta n\to T_*+6\theta\) and achieves loss \((7L/32)\eta^2+O(\eta^3)\).

## Necessary length

Let \(U\) be the chronological gate product at a given prefix. Conjugate the density matrix back by \(U^{\mathsf T}\). Pulling the laboratory diagonal back gives one of the three model frame diagonals. The finite arithmetic script checks the 576 cumulative products against all 64 gates, classifies each frame, and checks the signed action on the nine matrices used by the reader. [Frame checks](verify_phase_frames.py) · [Exact output](exact-frames.json)

In the ordered orthonormal basis
\[
\frac1{\sqrt2}(e_0-e_3,\ e_1+e_2,\ e_0+e_3,\ e_1-e_2),
\]
write the two blocks as \((pI+uX+vZ)/2\) and \((qI+tZ)/2\). Here \(X=\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)\), \(Z=\operatorname{diag}(1,-1)\), and \(p+q=1\). The seed has \((p,q,u,v,t)=(1,0,4/5,3/5,0)\). On these five coordinates, the three pullback diagonals have the following images.

| Row | Image of \((p,q,u,v,t)\) |
| --- | --- |
| \(0\) | \((1/2,1/2,0,(v+t)/2,(v+t)/2)\) |
| \(1\) | \((1/2,1/2,0,(v-t)/2,(t-v)/2)\) |
| \(2\) | \((p,q,u,0,0)\) |

The frame check verifies these linear maps on the five coordinate vectors, with \(1/2\) interpreted as \((p+q)/2\) before normalizing. Form the convex combination of the inlet and its diagonal with weights \(1-\eta,\eta\). If tildes denote these mixed coordinates, squaring and normalizing multiplies \(\tilde u,\tilde v\) by the same positive factor \(\tilde p/\operatorname{tr}(M^2)\), for \(M\) the mixed matrix.

For \(0<\eta\le1/10\), the mass outside the dominant eigenvalue of each normalized output is at most \(2\eta^2\). The seed starts at zero minor mass. At the next beat \(M\succeq(1-\eta)Y\) for trace-one inlet \(Y\), so the minor mass before normalization is \(\tau\le \eta+2\eta^2\). After squaring it is at most \(\tau^2/(1-\tau)^2\le2\eta^2\). The dominant eigenvalue stays in the plus block since that block contains a precursor eigenvalue at least \((1-\eta)(1-2\eta^2)>1/2\). Thus \(q\le2\eta^2\), \(|t|\le2\eta^2\) and \(1-4\eta^2\le r\le1\), for \(r=\sqrt{u^2+v^2}\).

On \(n\eta\le K\), both \(u\) and \(v\) have a positive lower bound depending on \(K\) for sufficiently small \(\eta\). The normalizing multiplier \(\tilde p/\operatorname{tr}(M^2)\) lies between \(1-2\eta\) and \(2\), using \(\operatorname{tr}(M^2)\le1\) and \(\operatorname{tr}(M^2)\ge(1-\tau)^2\). The table gives \(u'\ge(1-3\eta)u\) and \(v'\ge(1-3\eta)v-2\eta^3\) while \(u,v\ge0\). Iteration keeps \(v\ge(1-3\eta)^n(3/5)-2K\eta^2>0\) and gives the corresponding bound for \(u\). Define \(R=v/u\), with initial value \(3/4\). The exact ratio gains at rows \(0,1,2\) are \(a(1+\eta t/((1+c)v)),a(1-\eta t/((1+c)v)),c\). The two side-row log corrections are \(O_K(\eta^3)\) at every beat. If \(m\) counts row \(2\), summing gives
\[
\log R=(n-3m-H)\log a + m d + O(\eta^2),
\]
On a bounded scaled horizon, for a score of magnitude approaching \(L\), the pulled-back reader must be \(+B\) or \(-B\). Its signed cross has one of the centers in the nine-matrix square checked by the script. The plus-block restrictions of the nine matrices, row by row, are \((0,0,Z),(0,0,-Z),(X,X,I)\). A cross centered at \((2,2)\) has coefficients in \(\{-2,0,2\}\) on \(X,Z\). A center in row 2 alone gives absolute plus-block trace at most \(p+u\le2\), a center in column 2 alone at most \(p+v\le2\), and a center outside both at most \(u+v\le\sqrt2\). The minus-block contribution has absolute value at most \(Lq\). On a bounded scaled horizon \(u,v>0\), so only the two same-sign coefficient choices \(\pm2(X+Z)\) can approach \(L\). Their plus-block eigenvalues are \(\pm L\), which exhaust the extreme eigenvalues of the full reader. The eigenvectors attain the corresponding Rayleigh bounds in the full space, so they also diagonalize the full reader and its remaining two eigenvalues are zero. Thus the reader is \(\pm B\).

Let \(y=\log R\) and \(\alpha=\arctan(e^y)-\pi/4\). For the two admissible signs the normalized absolute score is \(r\cos\alpha\). Loss \(O(\eta^2)\) gives \(y=O(\eta)\). To extract its angle contribution, let \(E\) be the top eigenprojector of the signed laboratory reader \(\sigma B\), \(\sigma\in\{1,-1\}\), and \(T=I-E\), \(J=I-\sigma B/L\). The output dominant eigenprojector \(P_*\) has angle \(|\alpha|/2\) from \(E\) and lies in the two Bell rays. With \(Y\) the last pre-pinch matrix and \(M=cY+\eta\operatorname{diag}(Y)\), we have \(\|Y-M\|\le 2\eta\) and \(\|M-P_*\|=O(\eta)\). With \(\|P_*-E\|=O(\eta)\), this gives \(\|Y-E\|=O(\eta)\). The dominant projector \(P_Y\) of \(Y\) obeys \(\|Y-P_Y\|\le 2\eta^2\), so \(\|P_Y-E\|=O(\eta)\) and \(\|TP_YT\|=O(\eta^2)\). Thus \(TYT=O(\eta^2)\). Hence
\[
TMT=\eta D_0+O(\eta^2),\qquad D_0=T\operatorname{diag}(E)T.
\]
In the other Bell ray and the two kernel rays, \(J\) has eigenweights \(2,1,1\) and \(D_0\) has eigenvalues \(1/8,(1+z)/4,(1-z)/4\), where \(z=\sigma/\sqrt2\). Indeed the two laboratory diagonal pairs of \(E\) have entries \((1+z)/4\) and \((1-z)/4\). They act as those scalars on the kernel pair. On the other Bell ray the swapped squared plus amplitudes give \((1-z^2)/4\). This yields \(\operatorname{tr}(JD_0^2)=7/32\).

For a unit eigenvector \(x\) spanning \(P_*\), its projection \(Tx\) is on the opposite Bell ray, with norm squared \(\sin^2(\alpha/2)=y^2/16+O(y^4)\). The projected eigenvector equation is \(TME\,Ex=(\lambda I-TMT)Tx\), with \(\lambda=1+O(\eta)\). Since \(E\) has rank one and \(\|Ex\|^2=1+O(y^2)\), this gives \(\operatorname{tr}\bigl(J(TME)(TME)^{\mathsf T}\bigr)=y^2/8+O_K(\eta^3)\). Using \(TM^2T=(TMT)^2+(TME)(TME)^{\mathsf T}\) and \(\operatorname{tr}(M^2)=1+O(\eta)\), the normalized loss satisfies
\[
1-|S|/L=(7/32)\eta^2+y^2/8+O_K(\eta^3).
\]
Coefficient-optimality therefore implies \(y=o(\eta)\). Conversely, for a word with pulled-back reader \(B\) and \(y=o(\eta)\), the same estimate gives the optimal quadratic coefficient. The resulting necessary length condition is
\[
n-3m-H+m d/\log a=o(1).
\]
Put \(Q=\lfloor H\rfloor\) and \(z=n-3m-Q\in\mathbb Z\). Since \(m d/\log a\ge0\) and \(\theta<1\), \(z\le0\) eventually on every bounded scaled-length subsequence. Thus \(m d/\log a\ge\{H\}-o(1)\). The expansions \(d/\log a=\eta/2+O(\eta^2)\) and \(\eta H\to T_*\) give \(\liminf\eta m\ge2\theta\) and \(\eta(n-3m)\to T_*\). These imply the stated lower bound. Divergent scaled-length subsequences preserve this lower bound.

## Attaining family

Use \(A=(0,10)\), \(F=(11,16,11,16,0,10)\), and the native gate \(G_2\) at address 2. The pair and cycle have identity gate products and use zero and two central pullback rows, respectively. Exact matrix multiplication gives \(G_2^{\mathsf T} B G_2=B\), and its pullback is a side row. The accompanying exact matrix replay identifies this gate directly and checks the count in the pinned native matrices.

Let \(\varepsilon=Q\bmod 2\), \(k=(Q-\varepsilon)/2\), and choose \(j\) to be a nearest integer to \((H-Q)\log a/(2d)\). Use \(A^kF^j\), followed by address \(2\) if \(\varepsilon=1\). This has \(m=2j\), \(n=Q+6j\), and a final gate product preserving the positive reader. The rounding error is at most \(d=O(\eta^2)\), so the recurrence gives \(\log R=O(\eta^2)\) and \(\eta n\to T_*+6\theta\).

The word has \(n\eta<7\) for sufficiently small \(\eta\). Its reader and ratio just verified give the normalized loss \((7/32)\eta^2+O(\eta^3)\) by the preceding estimate.

## Approaching an integer

If \(\{H\}\to0\) or \(\{H\}\to1\), choose the nearest integer to \(H\) for \(Q\) and use \(A^{(Q-\varepsilon)/2}\) followed by the same optional gate, with no fine cycle. Then \(y=o(\eta)\) and \(\eta n\to T_*\). In both cases the necessary length condition gives \(\eta(n-3m)\to T_*\) on bounded scaled subsequences, so every coefficient-optimal family has \(\liminf\eta n\ge T_*\). The nearest-integer word has cubic error whenever \(\operatorname{dist}(H,\mathbb Z)=O(\sqrt\eta)\), since \(y=(Q-H)\log a+O(\eta^2)\). If that distance tends to zero more slowly than \(\sqrt\eta\), its angle term \(y^2/8\) dominates the cubic error. When \(\{H\}\to1\) from below, the floor-based family still gives cubic error with scaled length tending to \(T_*+6\).
