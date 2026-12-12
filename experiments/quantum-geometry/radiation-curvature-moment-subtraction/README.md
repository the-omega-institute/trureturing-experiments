# Positive scalar cut with preserved local curvature moments

Take a finite signed list of scalar fields. Use \(x_i=4m_i^2\), \(u_i=2(1-6\xi_i)\), and \(U(s)=\sum_i c_i(x_i+u_i s)^2(1-x_i/s)_+^{1/2}\) in the flat scalar cut. Assume all massive terms begin at or after \(m>0\), the massless field is conformally coupled, and the negative part of \(U\) is bounded by \(N\). Pick \(a>0\), \(d>0\) with \(a+2d\le m\) and set \(x_j=a+jd\), \(L_j=D(1,-2,1)_j\). At each \(x_j\), add weights \(+1,-1\) at \(u_+=-1-L_j/4,\ u_-=-1+L_j/4\).

The pure mass moments and the TT cut cancel at each threshold. The signed changes \(\Delta u=-L_j/2\), \(\Delta (u^2)=L_j\) show that the total \(\sum c u,\sum c xu,\sum c u^2,\sum c xu^2\) are preserved. By subtracting the two squared affine terms the scalar change is \(D s^2\) times the second difference of \((1-x/s)_+^{3/2}\). Using the locally integrable second derivative and two integrations,
\[
\Delta U(s)=\frac{3D}{4}\int_{[0,d]^2\cap\{a+r+t<s\}}
                      (1-(a+r+t)/s)^{-1/2}\,dr\,dt.
\]
It is strictly positive above \(a\); on \(s\ge m\) its exact infimum is \(3Dd^2/4\), since the full square contributes at least its measure and the integrand tends uniformly to one. Thus \(D>4N/(3d^2)\) suffices. On \(s\ge m\) the original gapped scalar and the added correction are bounded whenever the original massive list is conformal. The construction does not require anything beyond the bounded negative part for positivity, but cannot change a negative divergent ultraviolet term. On any finite pure mass list preserving the two moments \(\sum L_j,\sum x_j L_j\), two distinct positive thresholds allow only zero aggregated \(\Delta u,\Delta(u^2)\). Hence three thresholds are minimal for a nonzero correction under these four mixed-moment constraints and cancellation at each threshold. [Flat scalar and tensor cuts](https://github.com/the-omega-institute/trureturing-experiments/blob/160439b307e0d0312dad86d3515bb1e48a508849/experiments/quantum-geometry/radiation-cross-channel-subtraction/README.md)

For general such pairs at positive thresholds, put \(b_j=\Delta u\), \(e_j=\Delta(u^2)\). The added scalar numerator is \(\sum_j (2x_j b_j s+e_j s^2)(1-x_j/s)_+^{1/2}\). The weighted integral against \(s^{-3}\) equals \(\sum_j[(4/3)b_j-e_j\log(x_j/x_{\rm ref})]\). This follows by cutoff at a common upper endpoint: the \(b_j\) terms integrate directly and the \(e_j\) terms have the same finite part after subtracting \(\log(\Lambda/x_j)\), canceled by \(\sum e_j=0\). Opposite-coupling pairs with \(e_j=0\) have zero weighted integral under \(\sum b_j=0\), so a nonnegative nonzero change is impossible in that subclass. For the displayed pairs the weighted integral is \(D\log[(a+d)^2/(a(a+2d))]\).

For local bulk heat coefficients on a smooth boundaryless Riemannian four-manifold and the scalar operator \(-\Delta+m_i^2+\xi_i R\), set \(E_i=-m_i^2-R/6+u_iR/12\). Ignoring the common heat prefactor, the diagonal coefficients at orders zero, one and two involve geometric coefficients multiplied by \(1,E_i,\Delta E_i,E_i^2\). Mass moments and the four mixed moment identities preserve them. At order three only the \(E^3/6\) term can change, because all other terms are of degree at most two in \(E\) and its derivatives. The nonzero signed differences are \(\Delta\sum c m_i^4 u_i=-Dd^2/16\) and \(\Delta\sum c u_i^3=3D^3/16\). Hence the leading local difference allowed by this construction is \(-Dd^2R/384+D^3R^3/55296\) at order three. The Lorentzian stress variation and a self-consistent regulated background require a causal calculation on a common geometry. [Bulk heat coefficients, Vassilevich Eqs. (4.26)–(4.29)](https://arxiv.org/pdf/hep-th/0306138)

## Replay

Run the script from this directory.

    python3 ch39-radiation-curvature-moment-subtraction.py

The replay checks the mixed-moment cancellations and the changed cubic heat coefficient with rational data. It compares the signed scalar sum with the finite difference and checks the lower bound in a fixed example.
