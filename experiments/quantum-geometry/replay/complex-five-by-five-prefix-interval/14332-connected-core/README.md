# Connected regional exclusion at the 14.332 trial

At trial \(3583/250\) and marked square \(s=5427/20000\), the two closed boxes below have a positive latitude excess \(\mathcal E\) for every \(L=\delta+z/2+4\Delta/5\in[0,47/4000]\) and every pair of physical shifted deficits \(a_U,a_V\in[0,1-q/(1-f)]\).

- The narrow-\(f\) box has \(y\in[61/200,173189999/500000000]\), \(f\in[19999/10^9,20001/10^9]\) and \(q\in[12/25,13/25]\).
- The broad-\(f\) box has \(y\in[339999/10^6,340001/10^6]\), \(f\in[0,9/2500]\) and \(q\in[489999/10^6,490001/10^6]\).

Their intersection is the earlier mixed-minor tile. A marked crossing in the least-spread complex contraction pencil requires \(\mathcal E\le0\), so the bound excludes such crossings throughout the union. The global \(3583/250\) trial remains open. [Previous tile and scope](../14332-mixed-core/README.md) · [Crossing reduction](../residual-gram-crossing-14334.md)

| Region | Closed \(q\) interval | Lower bound on \(10^{12}\mathcal E\) |
| --- | --- | ---: |
| Narrow \(f\), lower \(q\) | \([12/25,489999/10^6]\) | 19,085,854 |
| Narrow \(f\), middle \(q\) | \([489999/10^6,1/2]\) | 109,262,405 |
| Narrow \(f\), upper \(q\) | \([1/2,13/25]\) | 245,778,500 |
| Broad \(f\) | \([489999/10^6,490001/10^6]\) | 1,003,902 |

## Components of the floor

Use the cap-preserving rank-five truncation of a raw Hermitian PSD Gram on \(\mathbb C^5\otimes\mathbb C^5\) with unit complex product cap. Select the least-spread pencil once. In the notation of the previous tile, \(P(w_0)=D\oplus k\), \(k=\sqrt f\), \(p=(\det D)^2\), \(T(v)=\|P(v)\|_F^2\), and \(K\) is the complex three-plane perpendicular to the bottom axis \(e\) in \(w_0^\perp\). The signed latitude floor and polarized adjugate extraction apply in this one pencil. The verifier checks the four reference levels and strict count, unmarked excess and entry-cap margins. Continuing the admissible \(q\) endpoint to \(13/25\) for the narrow-\(f\) upper panels keeps the signed-floor spectral order, shifted cap and trace guards. The smallest extra narrow-\(f\) trace margin is \(1/(2\cdot10^9)\). [Signed latitude floor](../14332-mixed-core/signed-floor.md) · [Polarized extraction](../14332-mixed-core/README.md#mixed-cofactor-inequality)

Write \(g_i=\kappa-a_i\), where \(\kappa=1-q/(1-f)\), for the two axial channel masses and \(\tau_i\) for their respective kernel traces. With \(A=167/1250\), the interval calculation uses
\[
2-A-y-f-\frac{2\Delta}{5y}+\frac{fq}{1-f}+a_i
\le \tau_i \le
\min\{3,m+\sqrt{y^2+4\Delta/5}-f-q-g_i\}.
\]
The lower bound is the shifted marginal estimate. The side marginal has trace \(5m\) and centered squared Frobenius norm at most \(5y^2/4+\Delta\). Pairing its centered part with the centered bottom-coordinate projection gives the upper bound after subtracting the three bottom-entry and axial-mass terms. The exact mean kernel retained trace is \(\overline T_K-(\tau_U+\tau_V)/3\). The exact axis retained trace is \(T(e)-q-g_U-g_V\). The centered coefficient estimates from the previous tile bound both \(T(e)\) and \(\overline T_K\). Let \(F_K^+,F_e^+\) bound the root mean square kernel and axis retained Frobenius norms, \(T_K^+,T_e^+\) bound the corresponding retained trace functionals, and \(I_D\) bound \(\|D^{-1}\|_{\rm op}\). In the mixed term of the polarized adjugate the remainder has root mean square bounded by
\[
R^+=(2I_D+T_e^+)F_K^++T_K^+F_e^+.
\]
This follows by applying \(M_eD^{-1}\) and \(D^{-1}M_e\) to the kernel retained blocks, using \(\|M_e\|_{\rm op}\le1\), and summing the remainder terms by Minkowski's inequality.

For the middle and upper narrow-\(f\) regions, projecting away the rank-two part of the mixed term gives a mean squared signal at least \(q C_K\) with \(C_K=\overline T_K-2\). For the broad-\(f\) and lower-\(q\) regions, use both one-sided projections as well. In the row-space projection, keep the direction of \((V_v,0)\) and orthogonalize \((V_e,\sqrt q)\) against it. The remaining direction has angle sine at most \(\eta_V=\sqrt{g_V/(q+g_V)}\) to the bottom coordinate. For any positive contraction the expectations on those two rank-one projections differ by at most \(\eta_V\), the positive eigenvalue of their difference. For \(P(v)^*P(v)\) the removed trace is therefore at most \(1+\|U_v\|^2+\eta_V\), including the case in which the first direction vanishes. The column projection gives the exchanged bound. Averaging over a kernel basis gives
\[
 C_K=\max\{\overline T_K-2,\ \overline T_K-1-\tau_U/3-\eta_V,\
                        \overline T_K-1-\tau_V/3-\eta_U\}.
\]
The mixed degree-two monomials have Haar weight \(1/20\) and are orthogonal to the axis square and the kernel quadratics in the signed floor. The three monomials thus add at least \((3/4)\rho(y)p[\sqrt{q C_K}-\sqrt f\,R^+]_+^2\) to \(\mathcal E\). The broad-\(f\) replay includes a leaf where the rank-two-only lower bound is negative and the one-sided projections give a positive floor.

## First-order retained entries at lower \(q\)

For the lower-\(q\) region also use the twelve off-diagonal retained entries of \(H_1(v)=[u]\operatorname{adj}(P(w_0)+uP(v))\). Write \(r_i=D_{ii}^2\) over the four retained indices. Direct expansion gives
\[
(H_1(v))_{ij}=-k\sqrt p\,(M_v)_{ij}/\sqrt{r_i r_j}\quad(i\ne j).
\]
The three unchanged diagonal positions in this minor give the displayed coefficient. Haar averaging on the perpendicular four-plane gives the weight \(1/4\) on each squared linear functional. These entries are separate matrix coordinates from the principal and bottom-axis entries of \(H_1\) used in the signed floor. They are also separate from the degree-two mixed contribution.

Put \(d=z-(A-a)\), \(w=11901/20000-y-f\), \(\mu=\sqrt{y^2+4\Delta/5}\) and \(\nu=\sqrt{3y^2/2+6\Delta/5}\). The bottom diagonal of either side marginal is at most \(m+\mu\) and its trace on the two low retained coordinates is at least \(2m-\nu\). These follow by pairing the centered marginal with the centered rank-one and rank-two projections of squared Frobenius norm \(4/5\) and \(6/5\), respectively. Subtracting the bottom-entry and the two channel masses from the perpendicular trace \(4m+y-d\) bounds the total retained mass below by \(2m+y-d+2f+q-2\mu\). The scalar entry cap bounds its diagonal part by \(2-s-w-z\), giving
\[
B_0=[2m+y-d+2f+q-2\mu-(2-s-w-z)]_+.
\]
In each low row the corresponding diagonal and bottom entries cost at most one each on the full coefficient space. The two low rows therefore give an off-diagonal mass of at least \(B_{\rm low}=[2m-\nu-4]_+\). The two low columns give the same lower bound. Use \(1/(r_i r_j)\ge 1+(1/r_i-1)+(1/r_j-1)\) to count both increments when an entry is in a low row and low column. With \(r_*=\max(s,r_3)\) the added latitude floor is at least
\[
\frac{\rho(y)pf}{4}\left[B_0+2(1/r_*-1)B_{\rm low}\right].
\]
The exact replay also compares all 25 first-order coefficients with direct minor expansions at a rational input.

## Closed coverage and replay

For each \(q\) piece the narrow box uses eleven closed \(y\) panels and three closed \(L\) bands. The middle and upper pieces use the full deficit square in every panel. The lower piece uses a complete binary subdivision of that square in each of its 33 panels, with 39 certified leaves and maximum tree depth two. The broad box uses nine closed \(f\) and four closed \(L\) bands. The adaptive trees use the same complete splitting check. Transposition exchanges the deficits without changing the contraction condition or the floor, so the tree evaluations may clip to the ordered triangle. Shared faces remain included. The coordinate map \(a_i=\kappa t_i\) for \(t_i\in[0,1]\) includes zero and saturation.

Use Bash and Python 3.10 or later with assertions enabled. From this directory run

~~~sh
set -o pipefail
python3 -IBS verify.py | cmp - exact.json
~~~

The replay loads the earlier signed floor and mixed extraction directly and matches the earlier tile transcript byte for byte. The joint transcript gives the closed domains, directed interval brackets, every outer panel, and the digest and depth of each verified subdivision tree. The square-root grid is \(10^{-14}\), and floor numerators have units of \(10^{-12}\). [Verifier](verify.py) · [Exact transcript](exact.json)
