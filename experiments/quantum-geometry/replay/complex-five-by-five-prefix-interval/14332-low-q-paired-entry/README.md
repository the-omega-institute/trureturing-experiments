# Low-\(q\) paired-entry exclusion at \(3583/250\)

Let \(I_y=[2827/8000,283/800]\) and \(I_L=[0,1/16000]\). The certificate excludes the marked crossing \(s=5427/20000\) on the closed set, in coordinate order \((y,f,q,L)\),
\[
 I_y\times\Big(
 ([0,139/40000]\times[1/4,65/256])
 \ \cup\
 ([139/40000,9/2500]\times[1/4,129/512])
 \Big)\times I_L.
\]
It covers both orders of the normalized shifted deficits in \([0,1]^2\). The corner \(139/40000<f\le9/2500,\ 129/512<q\le65/256\) lies outside this certificate. The global \(3583/250\) trial remains open.

## Fixed pencil and signed floor

Truncate a hypothetical raw Hermitian PSD Gram in PSD order to its largest five modes. The truncation retains the objective \(\tau\ge3583/250\) and inherits the unit complex product cap. Factoring the modes and applying complex Euclidean duality gives a trilinear form bounded by the product of its three input norms. Fix a coefficient orientation of least centered marginal spread. Its pencil obeys \(\|P(w)\|\le\|w\|\), and its three marginal Grams are contractions of that same tensor, with common trace \(\tau\). Write \(m=\tau/5=3-a\), \(A=167/1250\), \(h_i=5y^2/4\) for the coefficient spread and \(\Delta=h_U+h_V-2h_i\ge0\) for the excess side spread. The inherited Haar identities give \(0\le a\le A\). At the reference levels \(2097/10000,\ 3727/10000,\ (1-A-y)/2,\ s\) the checked strict count margins force rank three if a gap exists. The rank-three Chern obstruction over \(\mathbb{CP}^4\) uses the tautological-line twist between the right and left spectral bundles. Each rank-two complement satisfies \((2c-3b^2)^2=5b^4\) integrally and thus has vanishing first Chern class, incompatible with the twist. The reference directions can differ within the fixed pencil. [Crossing reduction](../residual-gram-crossing-14334.md)

In singular-vector bases at the marked direction \(w_0\), put \(P(w_0)=D\oplus\sqrt f\) with \(D^2=\operatorname{diag}(r_1,r_2,s,r_3)\). Use \(h=11901/20000\), \(R=r_1+r_2+r_3+f-2=h-y+z\), \(W=R-f\), \(\delta=2-r_1-r_2\) and \(L=\delta+z/2+4\Delta/5\), with each slack nonnegative. At transverse \(v\perp w_0\), \(U,V\) are the bottom column and row maps into the four retained coordinates and the bottom entry is \(\ell(v)=\sqrt q\,e^*v\). Applying the cap to the full bottom row or column as a function of the coefficient vector and taking the Schur complement at \(1-f\) gives \(0\preceq G_i\preceq I-b ee^*\) for \(i=U,V\), where \(G_i\) is the transverse map Gram and \(b=q/(1-f)\). The shifted deficit is \(a_i=1-b-e^*G_i e=(1-b)\alpha_i\). The boxes keep \(f+q<1\), and all four retained squares are positive, including on \(f=0\).

In pinned notation set \(B=27889/93750,\ \gamma=25/24\),
\[
 S=\gamma y^2-B+5\Delta/6+F_4+2sR,\qquad
 N=e_4/5+J_1+5J_2,\qquad
 \mathcal E=S+\rho(y)N,
 \qquad
 \rho(y)=\frac{5}{9(3+7/40+(B-\gamma y^2)/(21/20))}.
\]
Here \(e_4\) is evaluated at the marked direction and \(J_j\) is the transverse Haar mean squared Frobenius norm of the degree-\(j\) adjugate coefficient. Thus \(N\ge0\). The proof uses the archived analytic signed-floor inequalities for the first-minor, shared-allocation and cofactor terms under their spectral, shifted-deficit, trace and moment guards. The replay checks those guards on the stated panels and uses the shared evaluator. [Pinned signed-floor derivation](../14332-mixed-core/signed-floor.md)

## Finite radius and the side trace

Write \(D_0=P(w_0)\), \(\lambda=(r_1,r_2,s,r_3,f)\), \(\eta=1-r_1\le\delta/2\), \(C=P(v)\) for unit \(v\perp w_0\), and \(\xi=1/200\). Test the two positive cap matrices \((1+\xi)I-(D_0\pm\sqrt{\xi}e^{i\theta}C)^*(D_0\pm\sqrt{\xi}e^{i\theta}C)\) on \(e_1\pm\sqrt{\xi}u\) for \(u\perp e_1\). Average over the signs and divide by \(\xi\). The result is
\[
 0\le 1+\eta/\xi-\|Ce_1\|^2
       +u^*Qu-2\Re(u^*A_\theta e_1)-\xi\|Cu\|^2,
\]
where \(Q=((1+\xi)I-D_0^*D_0)|_{e_1^\perp}>0\) and \(A_\theta=e^{i\theta}D_0^*C+e^{-i\theta}C^*D_0\). Drop the last term and take \(u=Q^{-1}\operatorname{proj}_{e_1^\perp}A_\theta e_1\). Phase averaging gives the numerator \(\lambda_j|C_{j1}|^2+r_1|C_{1j}|^2\) from \(|(A_\theta)_{j1}|^2\). Averaging with the transposed pencil and discarding the nonnegative \(11\) term yields
\[
 \sum_{j>1}\frac{|C_{j1}|^2+|C_{1j}|^2}{1-\lambda_j+\xi}
 \le b_\xi,\qquad b_\xi=\frac{2(1+\eta/\xi)}{2+\xi-\eta}.
\]
The positive radius keeps all denominators positive even at \(r_1=1\).

On the transverse four-plane the weighted pair Grams sum to at most \(b_\xi I\). Their total trace is at most \(4b_\xi\), and the \(j=5\) pair has rank at most two and trace at most \(2b_\xi\). Undo the weights using \(\lambda_j\ge r_3\) for \(2\le j\le4\) and \(\lambda_5=f\le r_3\). The full \(11\) functional has squared norm at most one by the entry cap, so
\[
 H_U(1,1)+H_V(1,1)\le 2+b_\xi[4-2(r_3+f)+4\xi].
\]
Put \(Y=y+2\Delta/(5y)\). Least spread gives \(h_U,h_V\le5y^2/4+\Delta\le5Y^2/4\). For \(\varepsilon_i=H_i(5,5)-(m-Y)\), project the centered side Gram on \(P_5-I/5\) and on the orthogonal \(P_1-(I-P_5)/4\), with squared norms \(4/5\) and \(3/4\). The first projection contributes \((Y-\varepsilon_i)/4\) to the top coordinate and leaves squared norm at most \(5(2Y\varepsilon_i-\varepsilon_i^2)/4\). Sum the two sides and use Cauchy–Schwarz and \(\varepsilon_U^2+\varepsilon_V^2\ge\varepsilon^2/2\). The top sum is at least
\[
 2(m+Y/4)-\varepsilon/4-\sqrt{15Y\varepsilon/4-15\varepsilon^2/16},
 \qquad \varepsilon=\varepsilon_U+\varepsilon_V\in[0,4Y].
\]
For both low-\(f\) bands the upper top sum is \(17828707/3207950\) and \(Y\le800241/2261600\). Use \(m\ge3-A,\ Y\ge y_l\) in the positive term. On \([0,87/1000]\) the two debit terms are bounded above by their values at \(87/1000\) with the upper \(Y\). The gap before the debits is at least \(g=1805813481/5132720000\). The replay checks \(g>87/4000\) and the squared margin after that linear debit, \(45052278010509305907/74476790869676800000000>0\). Hence \(\varepsilon>87/1000\).

The identity \(H_i(5,5)=f+q+\operatorname{tr}G_i\) lifts the baseline for \(T_\Sigma=(\operatorname{tr}G_U+\operatorname{tr}G_V)/4\) by \(\varepsilon/4\). In the bottom-linked part of \(J_1\), differentiation of a fourth minor gives squared weight \(p/\lambda_j\) at retained index \(j\), with \(p=sr_1r_2r_3\) and Haar factor \(1/4\). Use \(p\) as the weight on the top two modes and \(M_*=r_1r_2\min(s,r_3)\) on the other two. The lower bound is
\[
 p+M_*(T_\Sigma-1)+(M_*-p)(1-Q_H).
\]
Here \(Q_H\) is the sum of the two top-output traces divided by four. Only the middle term uses the increased side trace. The shared allocation still pays for \(1-Q_H\), and the cofactor bounds still use their original lower traces. Since \(M_*\ge(1-L_{\rm hi})r_{3,\rm lo}\), the signed floor increases by at least \(4413756123/5121690620000\) on both low-\(f\) panels. The high-\(f\) neighbor uses zero paired credit.

## Latitude and signed reweighting

For \(X=P(w)^*P(w)\), write \(T=\operatorname{tr}X\) and \(F=2+(T-2)^2-\operatorname{tr}(X^2)\). The spectral-cube inequality \(F\ge2e_4-4e_5\ge0\) follows by multi-affine interpolation at Boolean vertices. At the mark \(F(w_0)=F_4+2sR\), with
\[
 F_4=2fW+2\delta(1-r_3)+2(1-r_1)(1-r_2).
\]
The Haar moments give \(25\mathbb E F=50a^2/3-\gamma y^2-5\Delta/6\). Phase averaging makes the latitude mean quadratic in squared latitude. In complex dimension five the degree-two quadrature has nodes \(1,1/6\) and weights \(1/25,24/25\). It gives \(24\mathbb E_{1/6}F\le -S\). At this node the three equally spaced phases average all Fourier modes of orders one and two to zero, so each point is bounded by three times its phase mean. For each transverse direction, the phase mean is bounded by sixteen times its transverse Haar mean using the degree-two quadrature in dimension four (nodes \(1,1/5\), weights \(1/16,15/16\)). Both comparisons use nonnegativity. Thus \(F\le 48\mathbb E_{1/6}F\le-2S\) pointwise on the node.

Let \(Z\) be the centered coefficient marginal. Its distance squared from \(-5y(P_{w_0}-I/5)/4\) is \((5y/2)(y+T(w_0)-m)\le5yz/2\). Pairing the difference with a centered rank-one projector bounds the node trace error about \(m+y/24\) by \(\sqrt{2yz}\). Also \(3-A\le m\le3-A+z\). The resulting trace enclosure satisfies \(2+2u\le T\le3+u\), taking \(u=9/200\) on the low-\(f\) panels and \(u=21/500\) on the high-\(f\) panel. If the smallest two squares summed to at least \(u\), the vector \((1,1,T-2-u,u,0)\) would majorize the spectrum by its prefix sums. Karamata's inequality for the square would give \(F\ge2u(T-2-u)\). The directed lower bound for this expression exceeds the directed pointwise upper bound for \(F\) by \(15004107894281/10^{16}\) on the low-\(f\) panels and \(2403044201239/25000000000000000\) on the high-\(f\) panel. Hence the tail sum is strictly below \(u\). On a positive spectrum the reciprocal sum is at least \(3+4/u\), giving \(e_5/e_4\le 1/(3+4/u)\). At a singular spectrum \(e_5=0\) gives the same defect estimate \(F\ge c_u e_4\), with \(c_u=2-4/(3+4/u)\).

Since \(e_4(X)=\|\operatorname{adj}P(w)\|_F^2\), phase orthogonality at \(t=1/6\) weights adjugate degrees \(j=0,1,2\) by \(24t^{4-j}(1-t)^j\), namely \(1/54,5/54,25/54\). Dropping the higher nonnegative degrees yields the necessary \(\mathcal E_{\rm new}=S+\rho_{\rm new}N\le0\) with \(\rho_{\rm new}=5c_u/54\). Let \(k=\rho_{\rm new}/\rho(y_{\rm hi})>1\). Because \(\rho\) is increasing here, \(N\ge0\) and \(S\le S_{\rm up}\) give
\[
 \mathcal E_{\rm new}-k\mathcal E
  =(1-k)S+(\rho_{\rm new}-k\rho(y))N
  \ \ge\ -(k-1)S_{\rm up}.
\]
Thus for any directed signed leaf floor \(d\) and paired credit \(c\), the new floor is \(k(d+c)-(k-1)S_{\rm up}\). This inequality applies to negative \(d\) as well. The directed upper bounds \(S_{\rm up}\) are \(-326726423/9600000000\) on the low-\(f\) panels and \(-326146103/9600000000\) on the high-\(f\) panel. They follow by enclosing \(R\) between \(h-y_{\rm hi}\) and \(h-y_{\rm lo}+2L_{\rm hi}\), using \(F_4\le2fW+2\delta\), which holds here because \(r_3\ge\delta/4\).

## Closed replay and scope

The three rows share \(I_y\) and \(I_L\). Floors are numerators in units of \(10^{-12}\) for the panel's \(\mathcal E_{\rm new}\).

| \(f\) | \(q\) | Positive leaves | Minimum floor |
| --- | --- | ---: | ---: |
| \([0,139/40000]\) | \([1/4,129/512]\) | 15 | 156532823 |
| \([0,139/40000]\) | \([129/512,65/256]\) | 15 | 156645937 |
| \([139/40000,9/2500]\) | \([1/4,129/512]\) | 5 | 58619622 |

Each complete binary tree bisects the closed deficit square. Clipping encloses each leaf's ordered part, and transposition supplies the reverse order. This includes ties and saturation. The closed seams are \(f=139/40000\) through \(q=129/512\) and \(q=129/512\) through \(f=139/40000\). Every covered leaf contradicts the necessary nonpositive excess.

The inherited signed-floor result uses the spectral, trace, and moment
guards checked on these panels. The replay also includes a latitude-only
control on each low-f panel. In both cases that control leaves four
deficit subrectangles unresolved at depth eight.

~~~sh
set -o pipefail
python3 -IBS verify.py | cmp - exact.jsonl
~~~

[Verifier](verify.py) · [Exact transcript](exact.jsonl)

## Extending the certificate to a closed rectangle

The same marked crossing is excluded throughout \(f\in[0,29/8000]\)
and \(q\in[1/4,65/256]\) on the original \(y,L\) ranges. Three
additional cells fill the former high-\(f\) corner and extend the upper
\(f\) face. The combined six cells have 50 positive deficit leaves.
The minimum directed excess is \(58619622/10^{12}\).

The added cells use the latitude cutoff \(21/500\) and zero
paired-entry credit. The replay pins both files of the preceding
certificate, reproduces their exact result, and checks both incident
trees on every piece of the \(f=139/40000\), \(q=129/512\), and
\(f=9/2500\) seams. The global trial remains open.

~~~sh
set -o pipefail
python3 -IBS verify_rectangle.py | cmp - exact-rectangle.json
~~~

[Rectangle verifier](verify_rectangle.py) · [Exact rectangle transcript](exact-rectangle.json)
