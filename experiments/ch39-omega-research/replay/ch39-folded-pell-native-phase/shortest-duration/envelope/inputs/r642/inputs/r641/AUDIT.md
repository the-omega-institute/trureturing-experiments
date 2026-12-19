# R640 shortest native duration and physical loss audit

At \(\eta=2^{-30}\) the closed phase band \(|y|\le\eta^2/5\) has minimum native length \(6{,}940{,}592{,}359\). At that length the band forces \(m=2{,}107{,}599{,}938\) center rows and \(k=n-3m=617{,}792{,}545\). The two R640 witnesses have these counts, a positive terminal reader, and common winning C38 and C39 suffixes. Replacing \(2^{28}\) of the last \(A\) pairs by \(F\) pairs increases both signed and absolute physical loss by strictly more than \(\eta^4/2048\). The experiment and audit belong in the chapter 39 research area of the-omega-institute/trureturing-experiments. [R640 experiment](inputs/r640/README.md) · [Independent guard](guard.py) · [Exact output](runs/guard/stdout)

## Exact phase guard

The guard uses the pinned seed \(ww^\mathsf T/10\), \(w=(2,1,1,-2)^\mathsf T\), the reader \(B=ZZ+ZX+XZ-XX\), and the 64 native gates with shared retention \(1-\eta\). It reads the rational matrices from the pinned Lean blob and multiplies gates in chronological order, with each new gate acting on the left. The signed phase estimate in R639 yields

\[
-H+k(\ell-\mu)+m(\Delta-2\mu)
\ \le y\le\
-H+k(\ell+\mu)+m(\Delta+2\mu),\qquad
\mu=\eta^3/8+(8/5)\eta^4.
\]

Here \(H=\log(4/3)\), \(\ell=\log((1-\eta/2)/(1-\eta))\) and \(\Delta=2\ell+\log(1-\eta)\). For any cap \(N\), the upper bound for \(k\le Q-1\) with \(Q=\lfloor H/\ell\rfloor\) increases in \(k\) after substituting \(m\le(N-k)/3\). Its maximum is at \(Q-1\). For \(k\ge Q+1\) the lower bound is at least \(-H+(Q+1)(\ell-\mu)\), since \(\Delta>2\mu\). At \(k=Q\) the upper bound for a smaller center count uses \(m=2{,}107{,}599{,}937\). The rational log intervals use the positive inverse-hyperbolic-tangent series with its geometric tail. [Signed phase proof](inputs/r640/originals/r639/pell-shortest-audit/AUDIT.md#signed-phase-estimate)

At \(N=6{,}940{,}592{,}359\), the following bounds use units of \(\eta^2/10^9\). The band has endpoints \(\pm200{,}000{,}000\) in these units.

| Candidate at \(n\le N\) | Outward bound on \(y/(\eta^2/10^9)\) |
| --- | ---: |
| \(k\le Q-1\) | \(\le -536{,}870{,}912{,}254{,}019{,}306\) |
| \(k\ge Q+1\) | \(\ge 9{,}970{,}926{,}787{,}378{,}616\) |
| \(k=Q,\ m\le2{,}107{,}599{,}937\) | \(\le -212{,}352{,}639\) |

At the surviving counts, the compressed witnesses have signed lags \(4{,}509{,}604{,}111\) and \(3{,}435{,}862{,}287\). Both start with a center cluster that returns the cumulative product to identity and ends in row 0. The two types of identity-returning pairs contribute \(+2\) or \(-2\) to the lag and both end in row 0. The final attachment and its junction supply the remaining lag. The replacement shifts the leading phase by exactly \(-\eta^2/8\). Adding the signed remainder gives the closed phase enclosures \([-7,7]\) and \([-125000007,-124999993]\) in the table's units. Direct matrix products verify the shared positive reader and the attachment before the jet tables certify the suffixes. The same code verifies the other four dyadic minima by cap exclusion at each band's upper endpoint and a native witness at its lower endpoint. [Guard output](runs/guard/stdout)

## Physical-loss propagation check

Using the phase check as a physical-loss acceptance test admits the alternate word. Its common depth-38 suffix \(s\) has a pure reference \(F_s(\eta,y)\), and the matched jet at \(Y_{20}\) gives \(P_{39}\) through degree 39. The audit reuses R635's matched-suffix transfer and analytic bounds and tests their hypotheses at the dyadic point. Each word has transfer error at most \(9\cdot3^{38}\eta^{40}\). The centered reference differs from \(P_{39}\) by at most \(6(\eta/r)^{40}\) with \(r=2^{-16}\). Its centered slope is at most \(768(\eta/r)^{21}\) in modulus and its curvature lies in \([1/8,3/8]\) on both phase segments. [Matched-reference bounds](inputs/r640/originals/r639/pell-shortest-audit/inputs/r638/pell-native-shortest/inputs/R635-C39-lower.md#uniform-control-at-depth-38)

With \(f\) and \(g\) the lower and upper bounds on the alternate's distance from \(Y_{20}\), \(b\) the upper bound for the original, \(L\) the dyadic slope bound and \(T\) the transfer plus centered-reference error, the guard evaluates

\[
D_{\rm alt}-P_{39}\ge f^2/16-Lg-T,\qquad
D_{\rm orig}-P_{39}\le 3b^2/16+Lb+T .
\]

The first lower bound and the difference between these bounds are each strictly greater than \(\eta^4/2048\). The positive degree-39 coefficient also gives \(D_{\rm alt}-P_{38}>\eta^4/2048\). Thus the alternate fails the respective closed physical-loss windows \(|D-P_{39}|\le M\eta^{40}\) for every \(0\le M\le 2^{1069}\) and \(|D-P_{38}|\le M\eta^{39}\) for every \(0\le M\le 2^{1039}\). This tests one concrete propagation error for one word and both loss conventions. Its proof uses the matched-suffix geometry at this point. The archived all-word C39 ordering theorem has the smaller defect cap \(1/(2^{30}39^2\,124^{39})\). [Exact loss inequalities](runs/guard/stdout)

## Scope and replay

The R640 asymptotic argument uses the signed estimate for its necessary count bound and the native lag grid for existence. The latter has spacing \(\eta^3/2\) and requires the stated tolerance hypothesis \(\tau\ge20\eta^3\) eventually. The C38 and C39 loss windows retain their separate eventual duration bounds. At the specified dyadic defect, a physical-loss minimum for a given budget, fine coverage at the first viable counts, and the global fixed-retention crossing remain open. [R639 asymptotic proof](inputs/r640/originals/r639/pell-shortest-audit/AUDIT.md#sharp-asymptotic-phase-length-law)

From the audit directory, run the standard-library guard with Python 3.11 or later.

    python3 -I -B guard.py

The archived experiment is retained under [inputs/r640](inputs/r640). To point the guard at an equivalent staged copy, pass its shortest-duration directory via the optional argument shown below.

    python3 -I -B guard.py --r640-root inputs/r640

The R640 replay verified 202 original files. Four computations reproduced the original streams and exits byte for byte, and the R640 independent certificate also reproduced byte for byte. The audit retains all replay invocations, inputs, streams, and exits. [R640 replay records](runs/r640) · [Independent guard record](runs/guard)
