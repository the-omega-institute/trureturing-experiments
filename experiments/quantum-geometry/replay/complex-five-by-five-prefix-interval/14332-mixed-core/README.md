# A mixed fourth-minor exclusion at the 14.332 trial

At trial \(3583/250\) and mark \(s=5427/20000\), the mixed bottom-axis and kernel part of the quadratic fourth-minor coefficient gives a latitude excess of at least \(320087811/10^{12}\) on
\[
[339999/10^6,340001/10^6]\times
[19999/10^9,20001/10^9]\times
[489999/10^6,490001/10^6]
\]
in \((y,f,q)\), for all \(0\le L=\delta+z/2+4\Delta/5\le47/4000\) and all physical shifted deficits. A marked crossing requires \(\mathcal E\le0\). This is a local result under the inherited raw complex Gram crossing and latitude reductions. The global \(3583/250\) trial and native Chapter 39 interface remain open. ·

## One pencil and the trace budget

Use the cap-preserving rank-five truncation of the Hermitian PSD product-cap Gram. Select the least-spread coefficient orientation once. Write \(m=\tau/5=3-a\), \(0\le a\le A=167/1250\), \(h_i=5y^2/4\) for its squared marginal spread, and \(\Delta=h_j+h_k-2h_i\) for the other two spreads. For the reference levels \(2097/10000\), \(3727/10000\), \((1-A-y)/2\), and the mark \(s\), the cap and Haar loss force the constant gap count, if a level is avoided, to lie strictly between two and four. The complex rank-three bundle obstruction over \(\mathbb{CP}^4\) rules out that gap. The references use common \(a,y,\Delta\) in the selected pencil, with a potentially different direction at each level. The replay checks the strict count margins and the positive lower bound \(1-A-y-u\) for unmarked excess at each invoked level \(u\) on the whole box. [Accepted analytic reductions](../../../raw-14333-public-root.08xpbu7V/landed-replay.nVmB9od3/residual-gram-crossing-14334.md) ·

Write \(P(w_0)=D\oplus k\) with \(D=\operatorname{diag}(\sqrt{r_1},\sqrt{r_2},\sqrt{s},\sqrt{r_3})\), \(k=\sqrt f\), and \(p=(\det D)^2\). On \(w_0^\perp\) use \(P(v)=\begin{pmatrix}M_v&U_v\\ V_v&\ell_v\end{pmatrix}\), with \(\ell_v=\sqrt q\,e^*v\) for the unit bottom axis \(e\) and \(K=e^\perp\) within \(w_0^\perp\). The physical cap is \(q\le1-f\). The shifted deficits lie in \([0,\kappa]\) for \(\kappa=1-q/(1-f)\). The lower bounds for \(1-f-q\) and \(\kappa\) over the box are \(509978999/10^9\) and \(509978999/999979999\), respectively. The two sides of the seam \(q=49/100\) use the same local R266 inequalities, with the shifted-cap and trace guards verified on the closed box.

Let \(T(v)=\|P(v)\|_F^2\), \(d=z-(A-a)\), and \(x=-y+d\). The exact marked trace is \(T(w_0)=m+x\), with \(0\le d\le z\). The compression of the centered coefficient Gram to \(w_0^\perp\) has trace \(-x\). Its squared Frobenius norm after centering by \(-x/4\) is at most \(5(y^2-x^2)/4\) by dropping the off-diagonal blocks in the full centered norm. Pairing with a traceless rank-one projector on the four-plane therefore gives
\[
T(e)\le m-x/4+\sqrt{15(y^2-x^2)/16}.
\]
For an orthonormal basis \(v_1,v_2,v_3\) of \(K\), the exact trace identity and the preceding upper bound yield
\[
\overline T_K=\frac{5m-T(w_0)-T(e)}{3}
\ge m+\frac{y-d}{4}-\frac13\sqrt{\frac{15}{16}(2yd-d^2)}.
\]
At \(a=A,\ y=17/50,\ z=0\), the perpendicular trace is exactly \(14757/1250\) and each perpendicular direction has \(T(v)=14757/5000\). The replay records the exact Haar mean of \(T-\operatorname{tr}[(P^*P)^2]\) using \(a-(10a^2+2h_i+\Delta)/30\). It equals \(2212819/18750000\) at either zero-slack point.

## Mixed cofactor inequality

Put \(H_2(v)=[t^2]\operatorname{adj}(P(w_0)+tP(v))\) and let \(H_{ev}=[tu]\operatorname{adj}(P(w_0)+tP(e)+uP(v))\). Polarizing the retained-block identity for \(H_2\) gives
\[
\|H_{ev}\|_F\ge \sqrt p\,\|Q_0(e,v)+kR(e,v)\|_F,\qquad v\in K,
\]
where
\[
Q_0(e,v)=U_eV_v+U_vV_e-\sqrt q\,M_v,\qquad
R(e,v)=M_eD^{-1}M_v+M_vD^{-1}M_e-t_eM_v-t_vM_e,\qquad
t_j=\operatorname{tr}(D^{-1}M_j).
\]
In detail, set \(Y=D^{1/2}(H_{ev})_{1:4,1:4}D^{1/2}\). The linear extraction \(Y-(\operatorname{tr}Y+k(H_{ev})_{55})I/3\) equals \(\sqrt p D^{-1/2}(Q_0+kR)D^{-1/2}\). It fixes the traceless part and sends the unit-normalized trace coordinate \(c=\operatorname{tr}Y/2\) to \(-(c+2k(H_{ev})_{55})/3\), whose squared functional norm is \((1+4f)/9\le1\). Multiplication by \(D^{1/2}\) contracts the Frobenius norm. The replay checks the polarized identity by direct rational expansion of the adjugate minors at two test matrices with \(k=0\) and \(k=1/100\).

For \(\omega=\sqrt q\), the matrix
\[
A_v=\binom{U_v}{0}(V_e,\omega)+\binom{U_e}{\omega}(V_v,0)
\]
has rank at most two, and \(\omega P(v)-A_v=(-Q_0(e,v))\oplus0\). Project the image of this residual onto the orthogonal complement of the image of \(A_v\). Since \(P(v)P(v)^*\preceq I\) for unit \(v\), the removed trace is at most two. Thus \(\|Q_0(e,v)\|_F^2\ge q(T(v)-2)\). Also, \(\|M_j\|_{\rm op}\le1\) and \(\|M_j\|_F\le2\) for unit \(j\), so
\[
\|R(e,v)\|_F\le 4\|D^{-1}\|_{\rm op}+2(|t_e|+|t_v|).
\]
Use common bounds \(I_D,T_e^+,T_K^+\) on \(\|D^{-1}\|_{\rm op}, |t_e|, |t_v|\), with \(v\) unit in \(K\). The retained trace bounds are the [centered trace and bottom shift bounds](signed-floor.md). The reverse triangle inequality in the direct sum over \(v_1,v_2,v_3\) bounds the summed mixed norm from below.

The degree-two monomials \(e v_j\) in the four-dimensional coefficient space are mutually orthogonal and orthogonal to \(e^2\) and all kernel quadratics. Each has squared Haar weight \(1/20\). For the mixed part of \(J_2=\mathbb E\|H_2\|_F^2\) this proves
\[
J_{2,\mathrm{mixed}}\ \ge\ \frac{3p}{20}
\left[
 \sqrt{q(\overline T_K-2)}
 -\sqrt f\big(4 I_D+2(T_e^++T_K^+)\big)
\right]_+^2 .
\]
The contribution is additive to the [signed latitude floor](signed-floor.md), which uses the \(e^2\) and kernel restrictions of the same quadratic. In the latitude formula multiply the mixed bound by \(5\rho(y)\). The replay uses \(p\ge s(h-y_{\rm hi}-f_{\rm hi})\), \(h=11901/20000\), and the directed lower weight \(\rho(y_{\rm lo})p_{\rm lo}\). The exact closed slack bands share both endpoints. Each uses one full normalized-deficit tile \([0,1]^2\), with ordered deficits by the row-column symmetry.

| Closed \(L\) band | Signed floor rounded down | Combined floor rounded down |
| --- | ---: | ---: |
| \([0,1/1000]\) | \(-3190878431\) | \(320087811\) |
| \([1/1000,1/200]\) | \(-2440928785\) | \(965605271\) |
| \([1/200,47/4000]\) | \(559028196\) | \(3861484754\) |

The table uses units of \(10^{-12}\) in latitude excess. The three closed bands meet at shared endpoints and cover the entire stated slack interval. On the two exact diagnostics the directed combined numerators are \(3564772341\) at \((\delta,z,\Delta)=(0,0,0)\) and \(3564985109\) at \((10^{-6},10^{-6},10^{-6})\). The separate saturated-deficit point \((y,f,q)=(17/50,1/20000,49/100)\), \((a_U,a_V)=(0,1457/2857)\), \((\delta,z,\Delta)=(0,0,0)\) has combined numerator \(3233896750\). Its physical shifted-deficit saturation is included, with \(1-f-q=10199/20000>0\). Each point's preliminary scalar budget and exact cap slacks are in the fixture.

## Exact replay

Run from this directory using Python 3.10 or later with assertions enabled.

~~~sh
set -o pipefail
python3 -IBS verify_mixed_core.py | cmp - exact.json
~~~

The replay checks the inherited file digests, two exact mixed-minor expansions, the threshold-crossing and physical-cap inequalities, and all three closed slack bands. The smallest certified latitude excess is $320087811/10^{12}$. In addition to the regional box, the exact fixture evaluates one saturated-deficit boundary point at $(y,f,q)=(17/50,1/20000,49/100)$ with zero slack. Its directed floor is $3233896750/10^{12}$. The general $14.332$ bound and the exact maximum remain open. [Exact replay](exact.json) · [Input digests](inputs.json)

The analytic reduction uses the least-spread pencil and reference crossings for the hypothesized trial counterexample. The arithmetic checks that the reference levels have positive count and trace margins on the stated box. The constraints for shifted deficits and the orthogonal Haar groups come from the contraction and fourth-minor identities. [Accepted 14.333 reduction](../residual-gram-crossing-14333.md) · [Shifted deficit and cofactor derivation](../residual-gram-crossing-14334.md) · [Reciprocal latitude inequality](../adjugate-cutoff.md)
