# Relative dynamical logarithmic phase at the first radiation quartic threshold

Use the one-standing-mode quartic restriction of the inversion-even, zero-circulation marked ADM radiation model on the flat coordinate \(2\pi\)-torus. Keep the fixed linear comoving-curvature oscillator of the prior scalar calculation, with the positive free oscillator and pure degree-four Wick term at fixed nonzero real coupling \(\lambda\). The two simple real characteristic directions just above the first critical background \(X_1\simeq0.109821497\) move in this chart. We examine the formal time-dependent tail expansion of the instantaneous fourth-order polynomial expression. [Quartic and root classification](https://github.com/the-omega-institute/trureturing-experiments/blob/7d368e095daf704ab6fdaf58b83363f429dc1967/experiments/quantum-geometry/radiation-single-standing-quartic/README.md) · [Critical root enclosures](https://github.com/the-omega-institute/trureturing-experiments/blob/1f4124a64621ed9daf6dc1c24177843545fdbf56/experiments/quantum-geometry/radiation-standing-critical/README.md) · [Research issue](https://github.com/the-omega-institute/trureturing-experiments/issues/2453)

For a simple real direction \(y_j(t)\) of the canonical quartic symbol, the time-dependent Schrödinger equation changes the formal logarithmic exponent from its frozen value \(\mu_j\) by
\[
 \nu_j-\mu_j=-\frac{\dot y_j}{2p_{4,t}'(y_j)}.
\]
In the actual radiation chart, the two corrections share the same leading divergence of order \((X-X_1)^{-1}\). Their relative correction still diverges as \((X-X_1)^{-1/2}\) with a strictly negative coefficient when the directions are ordered as below. The sign follows from the rational quartic table. In particular the leading common divergence cancels from the relative phase, and the next coefficient has a certified nonzero sign. This is a formal asymptotic coefficient calculation in the specified chart. Existence of trajectories with these asymptotic tails and convergence of the fourth-order cutoff dynamics remain open.

## Fixed curvature oscillator normalization

Use units \(\hbar=1\), conformal time \(t>0\), \(a=a_{\rm rad}t\), \(h=(a_{\rm rad}t^2)^{-1}\), and \({\cal H}=ah=1/t\). Let \(M=M_P\), \(c=1/\sqrt3\), \({\cal V}=(2\pi)^3\), and take the standing wave along the first axis of integer wave number \(N>0\). Then
\[
 X=N^2t^2,\qquad \Pi_*=M^2a^3h,\qquad
 ah\Pi_*=M^2a_{\rm rad}^2 .
\]
The normalized real Fourier function is \(e_N(x)=\sqrt{2/{\cal V}}\cos(Nx^1)\). The fixed linear curvature mode is the canonical pair \((\chi,\pi_\chi)\) with free frequency \(\omega=cN\). Its dimensionless oscillator coordinates \((q,\xi)\) are \(\chi=q/\sqrt\omega\), \(\pi_\chi=\sqrt\omega\,\xi\).

The marked scalar readout of the prior coupled formal calculation is
\[
 \xi_{\rm raw}=L\chi,\qquad
 u=\xi_{\rm raw}'-2{\cal H}\xi_{\rm raw},\qquad
 p=d N^2u-Z_{\rm b}(u+{\cal H}\xi_{\rm raw}),
\]
where \(L=(3Mc a{\cal H})^{-1}=(3Mc a_{\rm rad})^{-1}\),
\(d=M^2a/(2h)\), and \(Z_{\rm b}=3M^2a^3h=3\Pi_*\). This chart gives the exact constant-frequency linear curvature oscillator in the radiation case. [Canonical curvature chart and formal coupled normalization](https://github.com/the-omega-institute/trureturing-experiments/blob/dedef9f0f41040ac88bc062ab6ca4ca86a491/experiments/quantum-geometry/marked-radiation-coupled-formal/README.md)

In the one-standing-mode convention of the quartic table, \(u=A\cos(Nx^1)\) and \(p/\Pi_*=B\cos(Nx^1)\), with \(W=B-XA/2\) the dimensionless shifted momentum amplitude. Here the first trace correction is \(T_1=-d N^2u\), since \(dN^2/\Pi_*=X/2\). Thus \(W\cos(Nx^1)=(p+T_1)/\Pi_*=-3(u+{\cal H}\xi_{\rm raw})\). Define the positive constant \(\alpha=L\sqrt{2/{\cal V}}\) and the positive time-dependent number \(b(t)=1/(\omega t)\). The resulting oscillator substitution is
\[
 A=\alpha\sqrt\omega(\xi-2bq),\qquad
 W=-3\alpha\sqrt\omega(\xi-bq).
\]
The raw \(\xi_{\rm raw}\) readout and the canonical momentum \(\xi\) refer to different variables.

Use \(F_X(A,W)\) for the homogeneous quartic conformal Hamiltonian divided by \(ah\Pi_*{\cal V}\), as computed from the exact planar trace jet. Write \(F(X,r)=F_X(1,r)\). Its coefficients in ascending powers of \(r\) are
\[
\begin{split}
F(X,r)={}&-X/16-307X^2/1536+55X^3/1152\\
&+(-77X^2/576-77X^3/3456)r\\
&+(29X/288+5X^2/1152+5X^3/1728)r^2\\
&+(X/108+X^2/432-X^3/15552)r^3\\
&+(-1/288+X/2592-X^2/5184-X^3/46656)r^4 .
\end{split}
\]
The pure Wick-to-Weyl conversion changes the lower-degree terms and preserves the principal quartic. Including the factor \(\lambda^2\), define
\[
 K=\lambda^2 M^2a_{\rm rad}^2 {\cal V}\alpha^4\omega^2>0 .
\]
In the fixed oscillator variables, with \(y=\xi/q\), the principal symbol \(P_{4,t}\) obeys
\[
 p_{4,t}(y):=P_{4,t}(1,y)=K(y-2b)^4 F(X,r),
 \qquad
 r=-3\frac{y-b}{y-2b},\qquad
 y=b\frac{2r+3}{r+3}.
\]
The expression is understood as its homogeneous polynomial continuation where a displayed projective coordinate is singular. Near the first merger the critical \(r\) is finite and positive, and the coordinate changes in these equations are nonsingular. Since \(dy/dr=3b/(r+3)^2>0\), increasing order of the two nearby roots in \(r\) agrees with increasing order in \(y\).

At a root \(r_j(X)\) of \(F\), the chain rule gives
\[
 p_{4,t}'(y_j)=\frac{27K b^3}{(r_j+3)^2}F_r(X,r_j).
\]
Indeed \(y_j-2b=-3b/(r_j+3)\) and \(dr/dy=3b/(y-2b)^2\), while the derivative of the prefactor in \(p_{4,t}\) is multiplied by the vanishing \(F\). Using \(\dot b=-b/t\) and \(\dot X=2X/t\), one therefore has the exact expression
\[
 R_j:=\frac{\dot y_j}{p_{4,t}'(y_j)}
   =\frac{6X\,\partial_X r_j-(2r_j+3)(r_j+3)}
          {27K b^2t\,F_r(X,r_j)} .
\]
For a simple \(r_j\) the root derivative is \(\partial_Xr_j=-F_X(X,r_j)/F_r(X,r_j)\), where \(F_X\) denotes a partial derivative in this formula.

## Formal time-dependent tail coefficient

Let the real Weyl symbol of the full degree-four one-mode expression be
\[
 P_{4,t}(q,\xi)+P_{2,t}(q,\xi)+g_t,\qquad
 p_{2,t}(y)=P_{2,t}(1,y).
\]
Here the quadratic part contains the free oscillator and the Wick correction. We compare the \(q^2\) coefficients relative to a formal nonzero leading factor on \(q>0\) of the form
\[
 u_j(t,q)=C_j(t)q^\gamma e^{iy_j(t)q^2/2},
 \qquad \gamma=-3/2+i\nu_j(t).
\]
Time derivatives of the coefficient and of the logarithmic exponent supply constant or logarithmic terms relative to the factor. The \(q^2\) term from \(i\partial_t u_j\) is \(-\dot y_j/2\). The leading \(q^4\) term of the spatial expression vanishes because \(p_{4,t}(y_j)=0\).

For \(D=-i\partial_q\), the first subleading action of the monomial \(q^{4-m}\xi^m\) has relative coefficient
\[
 -iy_j^{m-1}\big(m\gamma+m(m-1)/2+m(4-m)/2\big)q^2 .
\]
The first two terms come from repeated differentiation of the oscillatory factor and its amplitude. The last term is the first Weyl ordering correction. Thus the total relative \(q^2\) coefficient on the spatial side is
\[
 p_{2,t}(y_j)-i p_{4,t}'(y_j)(\gamma+3/2)
      =p_{2,t}(y_j)+p_{4,t}'(y_j)\nu_j .
\]
For the frozen zero-energy homogeneous equation the coefficient vanishes, yielding \(\mu_j=-p_{2,t}(y_j)/p_{4,t}'(y_j)\). Balancing the corresponding coefficients in the formal time-dependent equation gives
\[
 p_{2,t}(y_j)+p_{4,t}'(y_j)\nu_j=-\dot y_j/2,\qquad
 \nu_j-\mu_j=-R_j/2 .
\]
In particular the dynamical correction alone is independent of the precise quadratic Weyl coefficient once the principal symbol and canonical chart are fixed. This coefficient matching concerns the formal leading tail. Completing it to a time-dependent asymptotic solution would require estimates on further terms and on the time derivative of the remainder.

## Relative correction near the merger

Let \(X_c=X_1\), \(t_c=\sqrt{X_c}/N\), \(b_c=b(t_c)\), and \(r_0\) the double root of \(F(X_c,r)\). Put \(\delta=X-X_c>0\). All partial derivatives in the next definitions are evaluated at \((X_c,r_0)\). Define
\[
 D_*=F_{rr}<0,\qquad T_*=F_{rrr},\qquad
 A_*=-2F_X/D_*>0,\qquad a_*=\sqrt{A_*}.
\]
The signs and the simple discriminant crossing follow from the prior exact root classification and the derivative enclosures below. The two branches \(r_\pm\) have the convergent local Puiseux expansions
\[
 r_\pm=r_0\pm a_*\sqrt\delta+d_*\delta+O(\delta^{3/2}),\qquad
 d_*=-F_{Xr}/D_*-T_*A_*/(6D_*).
\]
For example the coefficients of \(\delta\) and \(\delta^{3/2}\) in \(F(X,r_\pm)=0\) give these two identities directly. The convergence of the expansions follows by factoring the merging quadratic near the ordinary double root and taking the square root of its discriminant, which vanishes simply. Equivalently, substitute \(r=r_0+\sqrt\delta\,z\) and divide \(F\) by \(\delta\), then apply the analytic implicit function theorem at the two distinct limiting roots \(z=\pm a_*\). In terms of \(s=\sqrt\delta\) the two branches are related by \(r_-(s)=r_+(-s)\).

Differentiation of \(F\) and the expansion for \(r_\pm\) give
\[
 F_r(X,r_\pm)=\pm D_*a_* \sqrt\delta+\tfrac13 T_*A_*\delta+O(\delta^{3/2}),
 \qquad
 \partial_X r_\pm=\pm \frac{a_*}{2\sqrt\delta}+d_*+O(\sqrt\delta).
\]
Insert these into the exact expression for \(R_\pm\). Both ratios have the same leading term
\[
 R_\pm=\frac{X_c}{9K b_c^2 t_c D_*}\delta^{-1}
                 +O(\delta^{-1/2}).
\]
For the next coefficient set
\[
 {\cal B}=6X_c\left(\frac{F_{Xr}}{D_*}
                       +\frac{T_*A_*}{3D_*}\right)
                 +(2r_0+3)(r_0+3).
\]
Expansion of the numerator and reciprocal denominator in \(R_j\) gives
\[
 R_+-R_-
     =-\frac{2{\cal B}}{27K b_c^2 t_c D_* a_*}\delta^{-1/2}
                       +O(\delta^{1/2}).
\]
To verify the coefficient, the numerator of \(R_\pm\) is
\(\pm 3X_c a_*\delta^{-1/2}+6X_cd_*-(2r_0+3)(r_0+3)+O(\delta^{1/2})\).
Dividing by \(F_r\) contributes the additional odd coefficient from \(T_*A_*\delta/3\) in the denominator. Its combination with \(6X_cd_*\) is
\(6X_c(d_*-T_*A_*/(6D_*))\), giving the displayed \({\cal B}\). The even powers in the Laurent expansion in \(s\) cancel exactly from the difference, so the next remainder has order \(s=\sqrt\delta\). The time factors \(b,t\) are analytic in \(X\) near the positive value \(X_c\).

Consequently the relative correction to the logarithmic exponents is
\[
 (\nu_+-\mu_+)-(\nu_- -\mu_-)
  =\frac{{\cal B}}{27K b_c^2 t_c D_* a_*}\delta^{-1/2}
                 +O(\delta^{1/2}).
\]
The coefficient is strictly negative, as certified below.

## Exact rational enclosure

Use the integer polynomial \(P(X,r)=-746496F(X,r)\). This normalization leaves all derivative ratios in \(A_*\) and \({\cal B}\) unchanged. The earlier exact critical-root calculation applies 112 rational bisections of its discriminant in the isolating interval \((0.109821495,0.109821498)\), followed by interval polynomial division against its derivative. The common root is enclosed by the unique linear remainder. This yields, in decimal notation for orientation, \(X_c\simeq0.10982149673046324\), \(r_0\simeq1.3567394332200529\). Evaluating the partial derivatives of \(P\) on the resulting exact rational intervals gives
\[
\begin{array}{c|c}
 \text{quantity} & \text{strict rational bounds}\\ \hline
 P_{rr} & (33652,33653)\\
 P_X & (-50200,-50199)\\
 P_{Xr} & (-226401,-226400)\\
 P_{rrr} & (78748,78749)\\
 A_* & (2983/1000,2984/1000)\\
 {\cal B} & (2199/100,22)
\end{array}
\]
These enclosures certify \(D_*<0,A_*>0,{\cal B}>0\). In particular the relative logarithmic correction has an unavoidable nonzero coefficient in this fixed curvature chart. The common leading divergence in the individual corrections cancels in that relative quantity.

For reproducibility, the following standard-library calculation uses the exact interval type and root-enclosure functions of the two pinned preceding experiments. Its arguments are the paths to their existing Python scripts, first the standing-critical script and then the single-standing-quartic script. It evaluates the partial derivative polynomials directly and proves the displayed inequalities using only rational interval operations. No floating-point roots enter the assertions. [Pinned critical enclosure code](https://github.com/the-omega-institute/trureturing-experiments/blob/1f4124a64621ed9daf6dc1c24177843545fdbf56/experiments/quantum-geometry/radiation-standing-critical/ch39-radiation-standing-critical.py) · [Pinned quartic table code](https://github.com/the-omega-institute/trureturing-experiments/blob/7d368e095daf704ab6fdaf58b83363f429dc1967/experiments/quantum-geometry/radiation-single-standing-quartic/ch39-radiation-single-standing-quartic.py)

~~~python
from fractions import Fraction
from runpy import run_path
from sys import argv

critical = run_path(argv[1])
quartic = run_path(argv[2])
pt = critical["Interval"].point
X = critical["bisect"](
    quartic["discriminant"](), critical["BRACKETS"][0], quartic["evaluate"]
)
rows = quartic["ROWS"]
coefficients = [critical["horner"](row, X) for row in rows]
r, _, _ = critical["enclose_double_direction"](coefficients)

def derivative(a, b):
    result = pt(0)
    for j, row in enumerate(rows):
        for k, coefficient in enumerate(row):
            if k < a or j < b:
                continue
            factor = 1
            for l in range(a):
                factor *= k - l
            for l in range(b):
                factor *= j - l
            term = pt(coefficient * factor)
            for _ in range(k - a):
                term *= X
            for _ in range(j - b):
                term *= r
            result += term
    return result

d = derivative(0, 2)
e = derivative(1, 0)
f = derivative(1, 1)
g = derivative(0, 3)
a2 = -pt(2) * e / d
B = pt(6) * X * (f/d + g*a2/(pt(3)*d)) + (pt(2)*r + pt(3))*(r + pt(3))
assert 33652 < d.lower < d.upper < 33653
assert -50200 < e.lower < e.upper < -50199
assert -226401 < f.lower < f.upper < -226400
assert 78748 < g.lower < g.upper < 78749
assert Fraction(2983, 1000) < a2.lower < a2.upper < Fraction(2984, 1000)
assert Fraction(2199, 100) < B.lower < B.upper < 22
~~~

The logarithmic correction in the reduced moving-phase transport model similarly enters its weak time-dependent evolution through a connection term. The present calculation identifies the corresponding formal coefficient for both actual real rays of the fourth-order radiation quartic. A dynamical selection rule for reflected or coupled boundary phases, the occupation cutoff limit, and unitary or norm-losing weak propagation of the fourth-order family remain open. [Exact reduced transport model](https://github.com/the-omega-institute/trureturing-experiments/issues/2451) · [Weak Galerkin framework](https://github.com/the-omega-institute/trureturing-experiments/issues/2446)
