# The marked radiation tensor-to-two-sound resonance

On the radiation shell where one tensor frequency equals the sum of two sound frequencies, the geometric momentum and second-trace terms cancel at degree six in the unnormalized cubic. A degree-five term survives for tensor polarizations with nonzero contraction against the daughters' transverse momenta. [Research issue #2202](https://github.com/the-omega-institute/trureturing-experiments/issues/2202) · [Nonplanar trace row](https://github.com/the-omega-institute/trureturing-experiments/pull/2199)

## Marked variables and the shell

Use pure ADM gravity coupled to the marked radiation barotrope with fixed material density and rest law \(\rho(n)=C_{\rm mat}n^{4/3}\). Take the homogeneous log-volume clock on the expanding flat three-torus and the logarithmic metric shape \(\gamma=a^2e^S\). Write \(M=M_P\), \(V=a^3\), \(H={\cal H}=ah>0\), \(A=M^2a/2\), \(d=A/h\), \(Z=3M^2 Vh\), and \(s=4M^2 Vh^2\). Fix the time and evaluate the cubic trace-row formula on linear scalar and tensor modes of this canonical chart.

Let \(k=p+q\) be the incoming tensor momentum and \(K=|k|,\ P=|p|,\ Q=|q|\). The sound speed is \(c=1/\sqrt3\). For each scalar daughter of momentum \(b\), define \(Q_b=3bb^T/|b|^2-I\) and use \(S_b=u_b Q_b,\ \Pi_b=p_b Q_b/6\), where \(\Pi\) is the momentum conjugate to the logarithmic shape and \(p_b\) denotes its scalar amplitude. Work first with unit scalar amplitudes \(\xi_b\) in \(\xi=L\chi\), \(L=(3McaH)^{-1}\), where \(\chi\) is the canonical curvature variable. On annihilation modes \(u_b=-ic|b|-2H\), \(W_b=-Z(u_b+H)\), \(p_b=d|b|^2u_b+W_b\), \(T_{1,b}=-d|b|^2u_b\), and \(C_{1,b}=-2i b W_b/3\). [Curvature chart](https://github.com/the-omega-institute/trureturing-experiments/pull/2149)

For the incoming tensor's conjugate slot the signed momentum is \(\tau=-k\). Use a real symmetric tensor \(E\) with \(E k=0\), \(\operatorname{tr}E=0\), and \(\operatorname{tr}(E^2)=1\). The quadratic kinetic and Ricci terms yield the tensor action \(M^2a^2\int(S_{t}'^{\,2}-|\nabla S_t|^2)/8\), contracting the tensor indices. With the unit canonical tensor amplitude \(v\), the tensor leg is \(S_t=g E v,\ \Pi_t=E(v'-Hv)/g\), where \(g=2/(Ma)\). The radiation background has \(a''=0\), so the free tensor has frequency \(K\) and the conjugate slot has \(v'=iK v\). Transversality and the trace condition give \(T_{1,t}=C_{1,t}=0\). Set \(v=1\) in the polarized cubic.

The shell is \(K=c(P+Q)\). For fixed nonzero \(k\) it is the ellipsoid of points whose distances to \(0\) and \(k\) sum to \(K/c\). The reverse energy ordering with an incoming scalar and a tensor among the daughters has a strict gap, since \(cP+Q\ge cK+(1-c)Q\) when \(Q\) is the tensor radius. The tensor decay shell contains exact lattice examples. With \(k=(2,0,0)\), \(p=(1,1,1)\), and \(q=(1,-1,-1)\), the daughter lengths are both \(\sqrt3\). With \(k=(4,0,0)\), \(p=(-1,1,1)\), and \(q=(5,-1,-1)\), they are \(\sqrt3,3\sqrt3\). Every positive integer dilation of either example stays on the shell.

## The two leading dilation orders

Use the cubic \(H_{\eta,3}=a\int B_3\,d^3x\) with the full trace and momentum row. Let \(F=p^TEp=q^TEq\). The equality follows from \(Ek=0\). Track the coefficient of the product of three independent labeled amplitudes per coordinate volume, without dividing by two. Degree counts a common dilation of all input momenta at fixed time.

The cubic curvature term and the inverse-metric correction to the pressure term have degree at most four. The degree-six and degree-five terms come from \(C_1\cdot C_2\) and the integrated \(T_2\) feedback. In the connection term, contraction with the differentiated skew commutator vanishes against \(C_{1,b}\) because it is longitudinal. The remaining mixed derivative is \(i(k_c)_i\operatorname{tr}(\Pi_b S_c)\). For a scalar leg \(b\) of radius \(r_b\) the two possible traces are
\[
 \operatorname{tr}(\Pi_b S_t)=\frac{g p_b F}{2r_b^2},\qquad
 \operatorname{tr}(\Pi_t S_b)=\frac{3(iK-H)u_b F}{g r_b^2}.
\]
Integration by parts in the \(T_2\) terms combines the scalar outer leg into \(-4\Delta_x(W+Zu)/(9sa^2)\) inside \(B_3\), with \(W+Zu=-ZH\xi\). The quadratic source with one scalar and one tensor has kinetic trace \(4\operatorname{tr}(\Pi_b\Pi_t)/(M^2 V)\) in the full two-label polarization and no quadratic pressure contribution since \(C_{1,t}=0\).

It follows that the degree-six coefficient is
\[
 \frac{a g d Z}{9sa^2}\,F K P Q\,[c(P+Q)-3c^2 K].
\]
The geometric term uses the two scalar outer gradients and \(\sum_{b=p,q}b\cdot\tau=-K^2\). The term with the highest scalar momentum in the kinetic trace supplies the \(c(P+Q)\) factor. On the radiation shell the bracket is zero because \(3c^2=1\).

For the next order, the mixed quadratic Ricci coefficient for scalar \(b\) and tensor \(\tau\) is
\[
 R_{2,b t}=\frac{g u_b F}{a^2}
       \left(2+\frac{3 b\cdot\tau}{2r_b^2}\right).
\]
To compute it expand \(e^S=I+S+S^2/2+\cdots\) in the fixed-determinant Ricci formula. At quadratic order the three terms are \(-\partial_i\partial_j(S^2)_{ij}/2\), \(\partial_kS_{ij}\Gamma^k_{ij,1}\), and \(-\Gamma^k_{j\ell,1}\Gamma^\ell_{jk,1}\), with the common \(a^{-2}\) factor. Polarizing them and applying \(E\tau=0\) yields the expression above.

On the shell set \(s_0=P+Q\), \(e=PQ\), \(s_2=P^2+Q^2\), and \(J=p\cdot q=e-s_0^2/3\). Divide the degree-five coefficient by \(i a g d Z H F\,c s_0/(sa^2)\), or compare the factors of this expression when \(F=0\). In the full polarization the two connection contractions and the two parts of the trace feedback contribute
\[
 \begin{array}{c|l}
 \text{contraction}&\text{coefficient after dividing}\\ \hline
 C_{1,b}\text{ with scalar }\Pi\text{ and tensor }S
   & s_2/3\\
 C_{1,b}\text{ with tensor }\Pi\text{ and scalar }S
   & J s_2/(3e)\\
 T_2\text{ from the mixed kinetic trace}
   &(-2s_2+e)/9\\
 T_2\text{ from mixed }R_2
   &e/9-J(s_0^2-3e)/(3e)
 \end{array}
\]
Their sum is \(e/3\), using \(s_0^2=s_2+2e\) and the shell identity for \(J\). Thus the first surviving coefficient under dilation is
\[
 \frac{iMa}{4H}\,KPQ\,F .
\]
This formula is for the stated full labeled normalization. The coefficient at either exact example depends on the orientation of \(E\). The cross polarization \(E_{yz}=E_{zy}=1/\sqrt2\) has \(F=\sqrt2\), while the diagonal choice \(E_{yy}=-E_{zz}=1/\sqrt2\) has \(F=0\).

To restore oscillator normalization, the product of mode amplitudes contributes \(L^2/(2c\sqrt{2{\cal V}}\sqrt{KPQ})\), with \({\cal V}=(2\pi)^3\). The normalized full distinct-pair coefficient on the shell is therefore
\[
 \frac{iMaL^2}{8cH\sqrt{2{\cal V}}}\,F\sqrt{KPQ}
       +O(K^{5/2})
\]
along each fixed resonant dilation ray. The displayed term has degree \(7/2\). This coefficient uses the fixed linear canonical chart and specified TT polarization. The number and distribution of near-resonant mixed modes in a smooth window, operator domains for mixed polarizations, and coupled nonlinear evolution remain open here.

## Replay

    python3 -B ch39-marked-radiation-mixed-shell.py

The Python replay uses NumPy and mpmath and reads the adjacent pinned nonplanar constraint script. Its optional first argument sets that script path. It reconstructs the cubic constraint and extracts the dilation polynomial on exact shell and off-shell rays. At \(M=a=H=1\) and unit cross polarization the resonant degree-five coefficients are \(3i/\sqrt2\) and \(18i/\sqrt2\). The degree-six coefficient vanishes on these rays and agrees with the analytic formula off the shell. The shell and non-shell zero-projection controls both give a vanishing mixed cubic. Removing the second-order trace response changes the resonant coefficient.
