# Oriented Wigner rest scalars on a finite qubit loop

[Chapter 39 roadmap (#8453)](https://github.com/the-omega-institute/trureturing-books/issues/8453) · [Finite filter transport (#8477)](https://github.com/the-omega-institute/trureturing-books/issues/8477)

A closed compatible normalized spin transport acts on the basepoint rest space by a rotation $R$. The inverse traversal acts by $R^{\mathsf T}$ and has the same rotation conjugacy invariants. Two ordered vector marks $u,v$ give a scalar
$$
A_R(u,v)=\frac{v\cdot Ru-u\cdot Rv}{2}
$$
that changes sign under reversal. On the rational coupled face $0\to2\to1\to3\to0$, the two full-rank probes at rest amplitude $1/3$ along $(e_x,e_z)$ give a half-difference of $-9520/28561$ forward and $+9520/28561$ in reverse.

## Compatible spin transport

At each vertex $i$ take a positive-definite trace-one Hermitian qubit density $X_i$. Supply an edge lift $g_{ji}\in\mathrm{SL}(2,\mathbb C)$ for $i\to j$. For a positive-definite trace-one probe $T$, define
$$
F_g(T)=\frac{gTg^\dagger}{\operatorname{tr}(gTg^\dagger)},
\qquad F_{g_{ji}}(X_i)=X_j.
$$
The equality on the right is edge compatibility. A reversed edge uses $g_{ji}^{-1}$. Set $\delta_i=\sqrt{\det X_i}$ and $B_i=(X_i/\delta_i)^{1/2}$ with the positive square root. Then $B_i$ is positive with determinant one, and $F_{B_i}(I/2)=X_i$.

For the fixed lift and compatible endpoints, the accepted #43538 theorems give
$$
g_{ji}=B_j U_{ji} B_i^{-1},\qquad U_{ji}\in\mathrm{SU}(2),
\qquad \operatorname{tr}(g_{ji}X_i g_{ji}^\dagger)=\frac{\delta_i}{\delta_j}.
$$
The middle factor is unique for that lift. [Fixed-lift factorization and trace factor](https://github.com/the-omega-institute/trureturing/blob/161296a1dd0b21b69463bd6b0aeae39ad62ae632/D5/S3/Geometry/Lorentz/NormalizedQubitSpinLink.lean#L223-L237)

In Pauli order $(\sigma_x,\sigma_y,\sigma_z)$, let $b_i(T)=\operatorname{Bloch}(F_{B_i^{-1}}(T))$. The positive trace factors cancel in $F_h\circ F_g=F_{hg}$. Therefore the intermediate boosts cancel on a path and
$$
 b_j(F_{g_{ji}}(T))=R_{ji}b_i(T),\qquad
 U_{ji}(w\cdot\sigma)U_{ji}^\dagger=(R_{ji}w)\cdot\sigma.
$$
The reference-density trace factors telescope to one. The filter on each physical probe uses its own trace at every step. [Normalized-filter composition and trace positivity](https://github.com/the-omega-institute/trureturing/blob/161296a1dd0b21b69463bd6b0aeae39ad62ae632/D5/S3/Geometry/Hyperbolic/BlochBallKleinModel.lean#L443-L472)

In the Hermitian Pauli model, $X_i/\delta_i=B_iB_i^\dagger$ represents a future unit vector $n_i$. The trace factor gives $g_{ji}(X_i/\delta_i)g_{ji}^\dagger=X_j/\delta_j$. The induced Lorentz action carries $n_i$ to $n_j$ and restricts to an isometry $n_i^\perp\to n_j^\perp$ for the positive rest metric $-\eta_{\mathrm M}$, where $\eta_{\mathrm M}=\operatorname{diag}(1,-1,-1,-1)$. In the boost frames the four-dimensional action is $L(B_j)^{-1}L(g_{ji})L(B_i)=L(U_{ji})=\operatorname{diag}(1,R_{ji})$. Fixing the time vector and preserving the Minkowski form give the orthogonal spatial block. The ambient determinant is one, so $R_{ji}\in\mathrm{SO}(3)$. [Pauli action and multiplication](https://github.com/the-omega-institute/trureturing/blob/161296a1dd0b21b69463bd6b0aeae39ad62ae632/D5/S3/Geometry/Lorentz/SL2CLorentzCover4D.lean#L132-L155) · [Minkowski preservation](https://github.com/the-omega-institute/trureturing/blob/161296a1dd0b21b69463bd6b0aeae39ad62ae632/D5/S3/Geometry/Lorentz/SL2CLorentzCover4D.lean#L174-L185) · [Proper orthochronous action](https://github.com/the-omega-institute/trureturing/blob/161296a1dd0b21b69463bd6b0aeae39ad62ae632/D5/S3/Geometry/Lorentz/SL2CLorentzCover4D.lean#L534-L545)

The Wigner rest rotation $R$ of the closed path is the ordered product of these rotations. At base $x$, the total lift is $B_x U B_x^{-1}$ with $U$ the corresponding product. Reversing the order and inverting each lift gives the inverse total lift and hence $R^{\mathsf T}$.

## Oriented readout and exchange of probes

In an oriented orthonormal chart of the rest space, $\det[a;b;w]=(a\times b)\cdot w$, with the three vectors as rows. In the fixed base chart, for a Hermitian traceless $H$, define $\beta\in\mathbb R$ and $h\in\mathbb R^3$ by
$$
B_x^{-1}HB_x^{-\dagger}=\delta_x(\beta I+h\cdot\sigma).
$$
Because $B_x^{-1}X_x B_x^{-\dagger}=\delta_x I$, the rest coordinates of the affine input $X_x+tH$ are $t h/(1+t\beta)$ wherever this input is positive definite. The oriented readout on the loop output is thus
$$
q_R(t)=\det[a;b;R\,b_x(X_x+tH)]
       =\frac{t}{1+t\beta}\det[a;b;Rh],\qquad
q'_R(0)=D_R(a,b,h)=\det[a;b;Rh].
$$
With a fixed oriented volume form this is a scalar. If a passive orthogonal chart change $Q$ uses the coordinate determinant anew, $D_{QRQ^{\mathsf T}}(Qa,Qb,Qh)=\det(Q)D_R(a,b,h)$. For a fixed physical volume form use its transformed components in that chart. An ordered reference triple $(p,q,r)$ with nonzero volume also gives a chart-invariant ratio $D_R/\det[p;q;r]$.

Write $D_\pm=\det[a;b;(R\pm R^{\mathsf T})h/2]$. The forward and inverse slopes are $D_++D_-$ and $D_+-D_-$. They agree exactly when $D_-=0$, and they are negatives of each other exactly when $D_+=0$. The common slope in the equality case can be nonzero.

For a common signed rest amplitude $t$, choose $|t|\max(\|u\|,\|v\|)<1$ and prepare
$$
T_u=F_{B_x}\!\left(\frac{I+t\,u\cdot\sigma}{2}\right),
\qquad
T_v=F_{B_x}\!\left(\frac{I+t\,v\cdot\sigma}{2}\right).
$$
The rest preparations have eigenvalues $(1\pm |t|\|u\|)/2$ and $(1\pm |t|\|v\|)/2$ and the filter preserves positive definiteness and normalizes their traces. Measure $v$ on the first rest output and $u$ on the second. The readings are $a=t\,v\cdot Ru$ and $b=t\,u\cdot Rv$. With the same preparations and marks the inverse gives $(b,a)$. Hence the half-difference is $tA_R$ forward and $-tA_R$ in reverse. The first cross-readout differs between traversals exactly when $tA_R\ne0$, since its forward-minus-inverse difference is $2tA_R$. The ordered normals $(a\times b)$ in the oriented readouts can realize these same readout marks in the fixed Pauli chart.

From the skew part of the axis-angle rotation, $(R-R^{\mathsf T})u=2\sin\theta\,n\times u$, one gets $A_R(u,v)=\sin\theta\,n\cdot(u\times v)$. The value vanishes for dependent marks, an axis-containing mark plane, or a self-inverse rotation. With zero marks every $R$ is conjugate to its inverse by a proper half-turn about an axis perpendicular to $n$. With just one ordinary vector in the metric-only $O(3)$ model, a reflection through a plane containing that vector and $n$ fixes the mark and conjugates $R$ to $R^{\mathsf T}$. Thus two selectable ordinary vectors are minimal for a specified $R\ne R^{\mathsf T}$ in that model. If a volume orientation is already supplied, one ordinary vector with nonzero axial projection suffices by pairing it with the axial vector of $(R-R^{\mathsf T})/2$.

## Exact two-probe counterexample

Use the coupled face $0\to2\to1\to3\to0$ of the released sample $(\lambda,\eta)=(50875/14196,1)$. The two forward path products $0\to2\to1$ and $0\to3\to1$ in the Pauli convention above are
$$
J=i\sigma_y=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\quad
q_1=\frac{5I+12J}{13},\quad q_2=\frac{-5I+12J}{13}.
$$
The release constructs the links on this face with
$$
B_0=I,\quad B_1=\operatorname{diag}(2,1/2),\quad
B_2=\frac14\begin{pmatrix}5&3\\3&5\end{pmatrix},\quad
B_3=\operatorname{diag}(1/2,2)
$$
and $X_i=B_i^2/\operatorname{tr}B_i^2$. The forward rest lifts in traversal order are $(I,q_1,q_2^{-1},I)$, with $g_{ji}=B_j U_{ji} B_i^{-1}$ on each edge. [Face order](https://github.com/the-omega-institute/trureturing-experiments/blob/7099b397ffd94f3a87759615eb5e019b71a24be6/experiments/quantum-geometry/lorentz-spin-link-identifiability/replay-two-face-release.py#L21-L23) · [Released sample inputs](https://github.com/the-omega-institute/trureturing-experiments/blob/7099b397ffd94f3a87759615eb5e019b71a24be6/experiments/quantum-geometry/lorentz-spin-link-identifiability/replay-two-face-release.py#L307-L312) · [Released boosts and links](https://github.com/the-omega-institute/trureturing-experiments/blob/7099b397ffd94f3a87759615eb5e019b71a24be6/experiments/quantum-geometry/lorentz-spin-link-identifiability/replay-two-face-release.py#L146-L188)

The forward reference trace factors are $(17/8,1,1,8/17)$, and the inverse traversal has the same ordered list. At $X_0=I/2$ the two total lifts are $q_2^{-1}q_1=(119I-120J)/169$ and its inverse $(119I+120J)/169$. Their Pauli actions are $R$ and $R^{\mathsf T}$ with
$$
 R=\begin{pmatrix}c&0&s\\0&1&0\\-s&0&c\end{pmatrix},
 \qquad c=-239/28561,\qquad s=28560/28561 .
$$
The axis is $e_y$ in this positive-sine convention, so $A_R(u,v)=-s(u_xv_z-u_zv_x)$. Conjugation by the proper matrix $\operatorname{diag}(1,-1,-1)$ takes this $R$ to $R^{\mathsf T}$. Both directions return the unmarked density $I/2$ with total reference trace factor one. The common rotation trace is $28083/28561$. The four-dimensional Lorentz trace is $1+\operatorname{tr}R=56644/28561$, and the face cost is $1-(119/169)^2=14400/28561$. [Released exact face record](https://github.com/the-omega-institute/trureturing-experiments/blob/7099b397ffd94f3a87759615eb5e019b71a24be6/experiments/quantum-geometry/lorentz-spin-link-identifiability/two-face-release.replay.json#L1213-L1247)

Now fix $(u,v)=(e_x,e_z)$ and $t=1/3$. The two preparations are
$$
T_u=\begin{pmatrix}1/2&1/6\\1/6&1/2\end{pmatrix},
\qquad T_v=\operatorname{diag}(2/3,1/3).
$$
Both have determinant $2/9$. The two oriented settings in the Pauli chart use the ordered planes $(e_x,e_y)$ and $(e_y,e_z)$, with normals $e_z$ and $e_x$, respectively. Here $e_y=e_z\times e_x$ follows from the ordered unit marks and the chart. The two forward Bloch outputs are $(c,0,-s)/3$ and $(s,0,c)/3$. The inverse flips the $z$ component of the first output and the $x$ component of the second. The forward slopes are $(-s,s)$ and the inverse slopes $(s,-s)$.

| Marks or control | Forward $(a,b,(a-b)/2)$ | Inverse $(a,b,(a-b)/2)$ |
| --- | --- | --- |
| $(e_x,e_z)$ | $(-9520/28561,\ 9520/28561,\ -9520/28561)$ | $(9520/28561,\ -9520/28561,\ 9520/28561)$ |
| $(e_x+e_y,e_y)$ | $(1/3,\ 1/3,\ 0)$ | $(1/3,\ 1/3,\ 0)$ |
| $(e_x,2e_x)$ | $(-478/85683,\ -478/85683,\ 0)$ | $(-478/85683,\ -478/85683,\ 0)$ |
| $(e_x+e_y,e_y+e_z)$ | $(1/85683,\ 57121/85683,\ -9520/28561)$ | $(57121/85683,\ 1/85683,\ 9520/28561)$ |
| Half-turn, $(e_x,e_z)$ | $(0,\ 0,\ 0)$ | $(0,\ 0,\ 0)$ |

The transverse pair refutes reversal blindness of the marked scalar even when the unmarked loop invariants agree. The mixed pair refutes universal sign reversal of an individual oriented cross-readout since its forward and inverse readings are both positive. An exact reversal-even single slope on this same face is $D_R(e_y,e_z,e_x)=c=D_{R^{\mathsf T}}(e_y,e_z,e_x)$. The half-turn control uses rest links $(I,J,I,I)$. The forward and inverse lifts are $J$ and $-J$, which both act as $\operatorname{diag}(-1,1,-1)$ on rest vectors.

Under the passive chart $Q=-I_3$ the entries of $R$ are unchanged, but the forward coordinate determinant $D_R(e_x,e_y,e_x)=-28560/28561$ becomes $+28560/28561$ with the transformed arguments. The reference volume $\det[e_x;e_y;e_z]$ changes from $+1$ to $-1$, so the calibrated ratio remains $-28560/28561$. The metric scalar $A_R$ also retains its value in that chart when both marks co-transform. Reversal in a fixed chart takes $A_R$ to $+28560/28561$.

## Chart changes and rebasing

For independent orthogonal charts $Q_i$ at the vertices, $R_{ji}$ is represented by $Q_jR_{ji}Q_i^{\mathsf T}$, whose determinant is $\det Q_j\det Q_i$. The interior factors cancel and the closed product is proper. The two marked dot products are invariant when both marks transform by the base chart. For a different physical base $y$, split the forward loop at $x$ into a prefix $C:x\to y$ and a remainder $D:y\to x$. Let $P$ and $S$ be their rest transports. Traversal order gives $R_x=SP$ and $R_y=PS=PR_xP^{\mathsf T}$. Carry both physical probes through $C$ and use $Pu,Pv$ as the marks at $y$ for both directions. The amplitude is preserved and the readings are the same because $P^{\mathsf T}P=I$. A compatible connecting path gives the same identity on the loop at $y$ that follows $C^{-1}$, the loop at $x$, then $C$. In changed charts use $Q_yP Q_x^{\mathsf T}$.

At vertex $1$ on the coupled face, the chart swapping $x,y$ makes the first cross-readout zero if the old numerical $e_x,e_z$ are reused for preparation and measurement in that chart. The carried pair still gives $-9520/28561$ forward and $+9520/28561$ in reverse at $t=1/3$. The raw forward total-lift trace of the transported $e_x$ probe there is $98905553/99192353$. The raw trace on the reference is one.

## Reproduction and scope

The argument covers finite discrete normalized transport of full-rank trace-one qubits by compatible supplied lifts, inverse traversal, and ordered calibrated marks. The cited Lean declarations supply the factorization, normalized composition and ambient Lorentz action. The marked and rebasing identities above follow by matrix algebra.

The Python 3.10+ standard-library replay uses real rational spin matrices acting on Hermitian probes, including probes with a nonzero $\sigma_y$ component. It checks compatibility and positivity, four mark pairs at $t=1/3$ in both directions at all four cyclic bases of each fixture, and the coordinate and volume-calibrated signs for $Q=-I_3$. It also checks the coupled-face cost and trace and the vertex $1$ diagnostics. Run from the directory containing these files. [Replay script](replay-marked-wigner.py) · [Exact output](marked-wigner.replay.json)

~~~sh
set -o pipefail
python3 -IBS replay-marked-wigner.py | cmp - marked-wigner.replay.json
~~~
