# Common-label sensitivity on a transverse boundary strip

Run the Python 3 standard-library replay from this directory.

```sh
python3 -IB oblique-single-boundary-strip-check.py
python3 -IB oblique-single-boundary-strip-check.py | diff -u oblique-single-boundary-strip-check.txt -
```

The replay uses exact rational arithmetic, including Gaussian rationals for complex states, coefficients, and lattice phases. [Saved replay output](oblique-single-boundary-strip-check.txt)

## Scope of the strip estimate

Use the bare minimally coupled model at fixed preparation volume \(x=1\) with the instantaneous state prescribed for each charge. Fix \(R\) and the exact inverse-affine label \(\zeta\in[1,2]\) when differentiating over \(p\in[1,2]\), with \(\ell=p/R\) and matching parameter \(b_c=1\). The ray momentum is chosen from the balance point at each charge. The two energy forms use \(q_L\) and \(q_L-q_T/2\) for the longitudinal observable and the matched combination.

Let \(h=|n_1|\), \(m=n_2\), \(k=n_3\), and \(\delta=1/256\). The strip is defined by \(R/4\le h\le R/3\), \(|m|\le W\), and \(\delta R\le |k|\le2\delta R\) for integer \(0\le W\le\lfloor\delta R/2\rfloor\). Count \(m=0\) once and use a factor of four for the signs of \(n_1,n_3\). The widened working box has \(h/R\in[1/5,3/8]\), \(|m|/R\le\delta\), and \(k/R\in[\delta/2,3\delta]\) on the positive \(k\) side. Its maximum squared radius ratio is \(4613/32768\). The exact lattice fixtures include \(W=0\), fractional \(R\), and the shifted \(k\)-boundary rows.

For the normalized strip residual \(D_j=R^{-3}\sum(e_j-\mathcal F_j(b_R h/R))\), the matching and lattice estimates give, for sufficiently large real \(R\) and both energy forms,
\[
|\partial_p D_j|
 \ \lesssim\ \frac{\min(W+1,\sqrt R)}{R}
     + \frac{(W+1)\log(2+R)}{R^2}
 \ \lesssim\ \frac{\min(W+1,\sqrt R)}{R}.
\]
The bound also holds for the derivative of the absolute contribution \(R^{-3}\sum e_j\). At a common \(\zeta\), integration over \(p\) multiplies the residual bound by \(|p_2-p_1|\), uniformly for positive gaps of any size in the charge interval. The strip contributes \(O(R^{-1/2})\) to the off-plane Lipschitz bound. The rest of the off-plane sphere still needs its own estimate.

## Compact slice and reflected derivative

The landed slow-window inequalities give \(0<\ell\le1/12\), \(\lambda\ge7/18\) and \(x_+/x_c\ge(14/9)^{12}>64\) for \(R\ge256\) in the retained compact regime. At \(\tau=x_R/x_c=64\), the normalized affine integral is at least \(161/54>2\). Monotonicity therefore brackets the inverse label in \(1\le\tau\le64\) and gives \(1\le b_R=\tau^\ell<3/2\). With \(F_g=(y/L)f^{-2}\), the averaging formula for \(E_g\) gives \(1/2\le E_g\le9/4\) from the bounds on \(F_g^{-1}\). Thus \(z_R=(h/R)b_R E_g\) lies in \([1/10,81/64]\) on the widened box. The rational affine primitive in the replay exercises differentiation of a normalized inverse at fixed \(\zeta\). The bounds for the physical affine density and its derivatives come from the analytic proof.

The conformal residual through \(x_m=R^{-24}\) has integrated powers at least \(43\) and \(15\) from the transverse and geometry terms, respectively. The differentiated estimate allows a loss of two powers, giving \(41\) and \(13\). The optical transport and moving-endpoint estimates provide the analytic bounds on the matching errors.

For the reflected cross term write \(B_{\rm refl}=A\overline B C_j\), \(\theta=2\Theta\), and \(\Theta=-\arg G_-(z_m)+\Phi(0)\). Its derivative is
\[
2\operatorname{Re}\big(e^{i\theta}[\partial_p B_{\rm refl}+i\theta_p B_{\rm refl}]\big).
\]
Here \(\Theta_p=-(4/9)hR/p^2+O(\log^2 R)\), and the leading matching term is independent of \(m,k\). The replay uses rational current-one reference states and matching coefficients, differentiates the two quadratic energy forms directly, and compares with the diagonal and reflected expansion, including the \(1/\ell\) weight. In all six comparisons, dropping only the matching rotation changes the result. The analytic oscillator proof supplies the uniform remainder and the physical phase asymptotic. The corresponding phase rotation scale in momentum is \(|p_2-p_1|\asymp R^{-2}\).

## One separated direction and the width transition

The separated signed-band experiment uses a uniform angular lower bound in **both** transverse directions. In the strip the \(k\) phase has a uniform lower bound, while the \(m\) phase is even and has curvature comparable to \(R^{-1}\). For the leading doubled phase, the compact frequency and geometry bounds yield
\[
 \frac{49}{589824}\le \partial_k\theta_{\rm lead}
        \le\frac{3645}{9856},\qquad
 R\partial_m^2\theta_{\rm lead}\ge \frac{2401}{37324800}.
\]
The asymptotic matching bound allows phase corrections of at most half the displayed lower bounds for sufficiently large \(R\), with the curvature correction scaled by \(R\). The replay checks the rational margins under those guards. It also builds even Gaussian-rational phases with a separated \(k\) step, a first slow step of order \(1/R\), and increasing positive slow steps proportional to \((m+1/2)/R\). The upper bound on the slow steps keeps them in a single branch. For these phases it checks reciprocal variation, the sign and both boundary rows of sharp \(k\)-Abel summation, and weighted Abel summation in \(m\).

On a positive dyadic interval of size \(M\), the monotone reciprocal identity
\[
(e^{iu}-1)^{-1}=-\tfrac12-\tfrac i2\cot(u/2)
\]
bounds consecutive unweighted slow sums by \(O(R/M)\), including both endpoints. Evenness handles the negative interval. Counting gives \(O(M)\), so after the \(k\) and \(h\) accounting and \(R^{-3}\) normalization the oscillatory bound is \(O(\min(M/R,1/M))\), with equality of the two rates exactly at \(M^2=R\). Counting the central interval and using the first-difference bound on the two tails gives the \(O(\min(W+1,\sqrt R)/R)\) estimate. The normalized error term follows from \(O(R^2(W+1))\) entries and an \(O(\log(2+R)/R)\) per-entry derivative bound. The replay tests widths on either side of the exact equality and a central coherence guard by rational arithmetic. Physical sharpness of the full weighted sum would require a lower bound that includes the oscillatory weights and other lattice directions.

The model is described in [Moving cutoff](moving-cutoff.md), [Oblique borderline](oblique-borderline.md), and [Compact remainder](oblique-compact-remainder.md).
