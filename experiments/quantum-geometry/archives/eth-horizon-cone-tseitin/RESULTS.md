# Cycle 21 Phase 1 verification

The [frozen signatures](FROZEN-SIGNATURES.md) come from the local upstream `origin/dev` at `a14594fdbd6c637806da1bd7d7106c4f90969612`. The Python and Lean scripts check the numerical enclosures and finite instances. The general derivations below supply the connection between the certificates and the real-variable or combinatorial statements.

## Lambert crossover

For $u=\log_2 n>1$ and $c,\theta>0$, let $f(u)=\log_2 u/\sqrt u$. Its derivative is $(2-\ln u)/(2\ln(2)u^{3/2})$. The derivative changes sign only at $u=e^2$, and $f$ tends to zero at both ends of the domain. Thus the peak is $f(e^2)=2/(e\ln 2)$ at $n=2^{e^2}$. The identities $4^2=2^4$ and $16^4=2^{16}$ give $f(4)=f(16)=1$, so $f(\log_2 n)>1$ precisely for $16<n<65536$.

Write $t=\tfrac12\ln u$. The level equation is $te^{-t}=\theta\ln 2/(2c)$. The branches coalesce at $c_{\mathrm{crit}}=\theta e\ln 2/2$. Above that value the later crossing uses $t=-W_{-1}(-\theta\ln 2/(2c))>1$, so $u=e^{2t}$ and $n=\exp((\ln 2)e^{2t})$. Since $d\ln c/dt=1-1/t$, the elasticity $d\ln u/d\ln c=2t/(t-1)>2$.

For exact $\theta=193/500$, the critical coefficient is approximately 0.363644691375198. At $u=266$, $f(266)\approx0.493901055186805$ and the coefficient giving equality there is $\theta/f(266)\approx0.781533053931229$. The separately tabulated decimal coefficient 0.781725 crosses at $u\approx266.203628714222$. [Exact 256-bit and 320-bit dyadic interval endpoints](verification.json)

| Coefficient | Descending crossover $u$ | Ceiling | $\log_{10} n$ | Elasticity |
| ---: | ---: | ---: | ---: | ---: |
| 0.4 | 20.1762779510510157 | 21 | 6.07366486412016666 | 5.98205068573492319 |
| 0.5 | 57.1711268617329231 | 58 | 17.2102240712923807 | 3.95498739678873542 |
| 0.6 | 111.940326870961725 | 112 | 33.6973961125902457 | 3.47168879148845433 |
| 0.75 | 233.763429605796392 | 234 | 70.3698042006302613 | 3.15797378948354895 |
| 0.781725 | 266.203628714222356 | 267 | 80.1352771975784158 | 3.11598999075825415 |
| 1.0 | 559.078227266929845 | 560 | 168.299316329990184 | 2.92457984793039210 |
| 1.25 | 1058.83170063413303 | 1059 | 318.740102250778900 | 2.80565222883424667 |
| 1.5 | 1753.60506882281027 | 1754 | 527.887726264066021 | 2.73133777023294170 |
| 2.0 | 3795.33288952989811 | 3796 | 1142.50904327855045 | 2.64086877155980905 |

The perfect-square bracket comes from $23^{1000}>2^{4439}$ and $24^{1000}<2^{4632}$, using $u=23^2,24^2$. For a general integer $u$, compare $f(u)$ with $p/500$, using $p=193$ for $c=1$ and $p=386$ for $c=1/2$.

| $u$ | Exact square comparison | Exact power comparison |
| ---: | --- | --- |
| 559 | $559\cdot59^2<1395^2$ | $559^{5900}>2^{53847}$ |
| 560 | $544^2<560\cdot23^2$ | $560^{2875}<2^{26248}$ |
| 57 | $57\cdot9^2<68^2$ | $57^{1125}>2^{6562}$ |
| 58 | $38^2<58\cdot5^2$ | $58^{625}<2^{3667}$ |

For an upper square-root bound $a/b$, $u^{500b}>2^{pa}$ implies $f(u)>p/500$. The lower-bound comparison reverses both inequalities. Common factors in the exponents can be canceled. For each denominator $b$, the strongest upper numerator is $\lfloor\sqrt{ub^2}\rfloor+1$ and the strongest lower numerator is $\lfloor\sqrt{ub^2}\rfloor$ for these nonsquares. Exhausting smaller positive denominators with integer arithmetic proves minimality. These inequalities, together with strict decrease after $u=e^2$, give $559<u_{\mathrm{cross}}(1,0.386)<560$ and $57<u_{\mathrm{cross}}(1/2,0.386)<58$.

## Four cuts and the golden cone

For $0<a\le b$, division by $a^2$ gives $x^2-3x+1\le0$ with $x=b/a\ge1$. The smaller root is below 1, so the relevant boundary is $\varphi^2=(3+\sqrt5)/2\approx2.618033988749895$. Let $P(x,y)=x^2+y^2-3xy$. The Fibonacci recurrence and the polynomial identity $P(x,x+y)=-P(y,x+2y)$ give $P(F_k,F_{k+2})=(-1)^k$, starting with $P(1,2)=-1$. Hence each odd-indexed pair is strictly inside the cone and each even-indexed pair is strictly outside.

For positive ordered dimensions, $C_1=3ac,C_2=ad,C_3=bc,C_4=3bd$. The ordering gives $C_4\ge3\max(C_2,C_3)>\min(C_2,C_3)$. The two cone inequalities imply $b<3a$ and $d<3c$, so inside the cone $C_1>\max(C_2,C_3)$. In general write $r=b/a,s=d/c$. The minimum cut divided by $ac$ is $\min(3,r,s)$. The bridge strictly wins if both ratios exceed 3, ties if the smaller ratio equals 3, and otherwise the outer cuts determine the minimum. The comparison of $r$ with $s$ identifies which outer cut attains it.

The exhaustive counts in the 12-by-12 ordered-pair grid are 2,916 in the cone, 2,684 outside with the outer minimum strictly below $3ac$, 160 tied, and 324 with a strict bridge win. The cone, outside outer, tie, and bridge witnesses are respectively $(2,3,2,3),(3,8,3,8),(1,3,1,4),(1,4,1,4)$. Their cut vectors in order are $(12,6,6,27),(27,24,24,192),(3,4,3,36),(3,4,4,48)$. Only the cone result here supplies the equality of maximum rank with minimum cut.

## Encoding, modes and depth

For $N=\alpha n^\beta$ the rate per original variable is

$$
\widetilde r(n)=c\alpha n^{\beta-1} f\bigl(\log_2\alpha+\beta\log_2 n\bigr).
$$

For $\beta>1$ and fixed $c,\alpha>0$, this tends to infinity because $n^{\beta-1}\log_2\log_2 n/\sqrt{\log_2 n}\to\infty$. At $\beta=2,\alpha=c=1$, the values at $n=16,256,2^{16},2^{133}$ are approximately 16.9705627484771, exactly 256, approximately 57926.1875148020, and approximately $5.37810624267888\times10^{39}$.

For arbitrary encoded size $N(n)>2$, put $L(n)=n\sqrt{\log_2 n}/\log_2\log_2 n$ and $G(x)=x f(\log_2 x)$. Then $G(\lambda L(n))/n\to\lambda$ for every fixed $\lambda>0$, since $\log_2(\lambda L(n))/\log_2 n\to1$. Also $G$ is increasing for $x>2$: with $u=\log_2 x$, the logarithmic derivative with respect to $u$ is $\ln 2+1/(u\ln u)-1/(2u)>0$. Comparison with $\lambda L(n)$ for arbitrarily small positive $\lambda$, in both directions, gives

$$
cG(N(n))=o(n)\quad\Longleftrightarrow\quad N(n)=o(L(n)).
$$

This threshold concerns the displayed exponent scale at fixed $c>0$. A running-time transfer additionally accounts for encoding and other overhead.

The four-gate full-adder fragment has three inputs, four uniquely determined gate variables and 14 clauses of width at most three. It retains the two carry terms, whose OR is the carry output. The clause set has exactly one satisfying extension for each input. In the variable order $x_1,x_2,x_3,s_1,\mathrm{sum},c_1,c_2$, the extensions are `0000000`, `0010100`, `0101100`, `0111001`, `1001100`, `1011001`, `1100010`, `1110110`. Adding a named OR output as a fifth gate would introduce an eighth variable and three more clauses.

For the spectrum bound, every finite subset of threshold modes contributes at least its cardinality times $\tau$ to the nonnegative sum $RW/\pi$. This forces the threshold set to be finite and gives the frozen bound $RW/(\pi\tau)$. The scalar-sequence model attains equality at $\tau=1/4,R=\pi,W=3/4$ with spectrum $(1/4,1/4,1/4,0,\ldots)$. The finite-memory capacity theorem separately requires a perfectly distinguishing POVM and trace-one positive semidefinite states. It attains $N=d$ on basis states and their basis-projector measurement.

For the upstream open circuit, gate conflicts occur between consecutive positions on the path from 0 to $N$. The orientation of each edge records whether its right endpoint is in the selected $\kappa$-site set. Depth is one plus the longest directed edge run. Distributing the $N-\kappa$ unselected edges among the $\kappa+1$ gaps gives a lower bound of $\lceil(N-\kappa)/(\kappa+1)\rceil=\lfloor N/(\kappa+1)\rfloor$ on this run. For $1\le\kappa$ and $2\kappa\le N$ one can balance the gaps and isolate every selected edge: $N-\kappa\ge\kappa$ allows all interior gaps to be nonempty. This attains the bound and yields $D_{\min}=\lfloor N/(\kappa+1)\rfloor+1$. Python independently assigns earliest layers from overlapping supports for all permitted $(N,\kappa)$ with $2\le N\le12$.

## Finite semantic diagonal

With identity latent map on `Fin 4`, the decoder rows are $(0,1,2,3),(1,2,3,0),(2,3,0,1),(3,0,1,2)$. Their diagonal values are $(0,2,0,2)$ and twisting by $v\mapsto(v+1)\bmod4$ gives $(1,3,1,3)$. This differs from row $i$ at index $i$. The catalog covers four of the $4^4=256$ functions. The frozen target-inadequacy theorem requires a surjective catalog.

## Replay

Run `sh replay.sh` inside the bundle directory with the specified CPython and Lean installations available. The script regenerates `verification.json`, `lean-check.txt` and `SHA256SUMS`. The JSON lists each interval endpoint as the exact dyadic pair `[m,e]` for $m2^e$. The standalone Lean theorem has zero explicit imports and uses `by decide +kernel`.
