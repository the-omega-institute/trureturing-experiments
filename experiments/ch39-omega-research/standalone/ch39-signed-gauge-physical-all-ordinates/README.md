# Signed gauge residual over all actual positive ordinates

Use the fixed 49-point Behrend-shell cubic, the pinned central bare Regge normalization and coupled light gauge running. On every draw require all nine heavy Dirac masses in the strict interval $1\,\mathrm{TeV}<m<\sqrt{4\pi}\,v$. At every actual positive zeta ordinate $\gamma$ the logarithmic gauge residual satisfies

$$
 r(\gamma)-\log R(\gamma)\ \ge\ \frac{53}{50}\left(\frac{127}{100}-b(\gamma)\right).
$$

The finite proof isolates all 49,395 ordinates through height 40,000 with directed Arb arithmetic and full critical-strip counts. An angle-independent mass bound proves the tail. The evidence is a conditional written proof with an executable numerical certificate. [49-point cubic][selector] · [Physical heavy matching][anchor] · [Certificate](certificate.json)

## Pinned residual and bare coefficient

Let $m_X,m_E,m_C$ be the geometric means of the three positive masses in each sector. Use $R=m_Xm_E^{23/67}/m_C^{90/67}$. In the absolute-mass calculation $Y_i=2\pi\alpha_i^{-1}$ in GUT-normalized $U(1),SU(2),SU(3)$ order, $L=(115,-333,218)$, and $\delta=Y^{\mathrm{coupled}}(v)-Y^{\mathrm{one\,loop}}(v)$. With the cubic chord response $\epsilon=E_3(1-2/(4\gamma^2+1))$, put

$$
 r=-\log\epsilon-\frac{L\cdot\delta}{804},\qquad
 b=\frac{4\pi}{3\sqrt5}
      \left(\frac{v}{M_Pg_{\mathrm{low}}}\right)^2
      \left(\gamma^2+\frac{1823}{60}\right).
$$

The high-side plus heavy thresholds minus upward-evolved low-side vector $H$ then has $L\cdot H=804(r-\log R)$. The scale is the pinned one-loop reference scale at each height. The low-scale gauge couplings are $(0.467453,0.63811,1.0583)$, with $g_{10}/g_5=1$ and $M_P=1.22089\times10^{19}\,\mathrm{GeV}$. The replay reduces both references to the same linear matching forms and encloses the coupled light displacement over the corresponding scale interval. [Matching projection and reference scale][anchor] · [Bare Regge term][regge]

## Determinant and finite verification

At opposite clock angles use the pinned six-dimensional $\omega$-sector compressions $A,B$, with charges $(-4,6,1)$ in $X,E,C$ order. The angles are $\gamma(\theta_{724}-\theta_{244},\theta_{804}-\theta_{244})$, where $\theta_d=\arccos(1-d/1734)$. Let $e=e_2$ with zero-based indexing, $d=(A-B)e$, and $P=A-15I$. The product of the three positive eigenvalues of the monic comparison $p(A)-p(B)$ is $|F|=|\det[e,d,Pe,Pd,P^2e,P^2d]|$. The rank-two identity gives $\det(p(A)-p(B))=-|F|^2$, and the antiunitary comparison pairs the eigenvalues by opposite signs. Shifting $A$ by $15I$ preserves the Krylov determinant by triangular column operations. For a common positive mass unit within each draw, the determinant gives

$$
 \log R=\frac{1}{3}\left(\log|F_X|+
                  \frac{23\log|F_E|-90\log|F_C|}{67}\right).
$$

The mass unit cancels because $1+23/67-90/67=0$. The fixed algebraic 49-point rule selects the cubic coefficients before either gauge or gravity averaging. The same product identity applies to every real monic cubic on these blocks. [Product identity and selector][selector] · [Absolute matching][anchor]

The clock terms touch only the two arms at $e$. Delete row 2 and column 0 in the determinant expansion along $e$. Let $Q$ be the constant block of $P$ away from $e$, $h$ the projected column $Pe$, and $d'$ the projected vector $d$. Since $e^\dagger d=0$, terms in the last two columns that are multiples of $h$ drop out. The result is $\det[d',h,Qd',Qh,Q^2d']$. By multilinearity this is a homogeneous cubic in the two nonzero components of $d'$ and a quadratic in the two variable components of $h$ and $1$. The replay generates these coefficients from the pinned shell, checks the compressed result against the direct six-column form at three ordinates, and certifies nonzero determinants before taking logarithms. Each finite check evaluates both the determinant and the uniform mass cap. The determinant alone certifies the line at all 49,395 points. The smallest certified finite margin is greater than $0.0021881$ and comes from ordinal 4,847. [Replay](replay.py) · [Certificate](certificate.json)

FLINT isolates the ordinates in blocks. The disjoint directed boxes each contain a critical-line zero. Exact dyadic separators between blocks give the corresponding integer counts for the full critical strip. The equal exact counts at 40,000 and just above it close the last block. The number of disjoint boxes equals the full count with multiplicities, proving coverage through the cutoff. The proof beyond this interval depends only on the height. [Zero verifier](zeros.py) · [FLINT zero routines][flint]

## Analytic tail and ensemble consequence

All three geometric means lie between $1000\,\mathrm{GeV}$ and $\sqrt{4\pi}v$. The positive coefficients in $\log R$ sum to $90/67$, and the negative coefficient is $-90/67$. Hence

$$
 |\log R|<\frac{90}{67}\log\left(\frac{\sqrt{4\pi}v}{1000\,\mathrm{GeV}}\right)<39 .
$$

The replay encloses $r>8.94$ on the tail and bounds the coefficient of $\gamma^2+1823/60$ from below for all $\gamma\ge40{,}000$, giving $b>30$. In particular $8.94-39+(53/50)(30-127/100)>0$. The sharper interval calculation gives a tail margin greater than $1.26$. These bounds are uniform over phases, with no assumption about the real parts of higher zeros. [Certificate](certificate.json)

For any probability distribution on the actual ordinates and any allowed draw-dependent mass unit, $r-\log R$ is bounded by the reference and mass intervals. For finite $\mathbb E b$, integrating the pointwise bound gives

$$
 \mathbb E[r-\log R]\ \ge\ \frac{53}{50}\left(\frac{127}{100}-\mathbb E b\right).
$$

If $\mathbb E b<1+4.4\times10^{-7}$, then $\mathbb E[r-\log R]>0.2861995$. Within the pinned parity-even local heat prescription with zero bare volume, measured Newton normalization plus nonnegative vacuum curvature implies the required cap on $\mathbb E b$. The common cutoff law may depend on the ordinate. The pinned estimate uses nonnegative field mass squares and the fixed heat census, so it applies to the physical nine-mass prescription. [Local Einstein and vacuum bound][window]

The prescribed $W$ and $WP_{19}$ marginals from the prime-19 experiment fix the ordinate weights before matching. Their certified bare means are each below $0.020192$, so any implementation of either marginal obeying the per-draw mass window has $\mathbb E[r-\log R]>1.3247$. The signed bound also excludes cancellation by weights chosen after fitting the Newton or gauge target, provided the same pointwise model and bare-mean cap apply. [Fixed weights and all-height bounds][window] · [Certificate](certificate.json)

## Scope for the four questions

For Q1 and Q4 this gives a joint obstruction to averaged gauge matching and the specified local Einstein and vacuum coefficients. A common-action derivation still needs the heavy scales and the Higgs sector, heavy and mixed higher-loop matching, gravitational normalization, the curved background equations, and Lorentzian helicity-two propagation. Q2 needs an interacting chiral operator and a mechanism selecting the light families. Q3 needs light Yukawa and neutrino predictions and the proton-decay coefficient or an exact selection rule. The exclusion concerns the pinned model and central inputs. Complete solutions to the original four questions remain at $0/4$. [Original questions][questions] · [Central inputs and Regge sensitivity][regge]

## Replay

Run from this directory with Python 3.12, python-flint 0.9.0, NumPy 2.5.4 and SymPy 1.14.0. The checker reads immutable public inputs with SHA-256 verification, regenerates all finite ordinate boxes and counts, and prints the certificate. The offline option `--pins DIRECTORY` reads inputs under their fixed commit IDs and paths relative to `experiments/ch39-omega-research`. The zero generator also runs directly with `python3 -B zeros.py` and emits dyadic height endpoints in units of $2^{-44}$ in one record per block.

~~~sh
set -o pipefail
python3 -B replay.py | diff -u certificate.json -
~~~

[selector]: https://github.com/the-omega-institute/trureturing-experiments/blob/dd7587830b7c503ea0de44bab3559ddb54503f08/experiments/ch39-omega-research/standalone/ch39-finite-cubic-selector/README.md
[anchor]: https://github.com/the-omega-institute/trureturing-experiments/blob/dddd962e13793d2321c3d68979c9350863ba709d/experiments/ch39-omega-research/standalone/ch39-cubic-absolute-gauge-masses/README.md
[regge]: https://github.com/the-omega-institute/trureturing-experiments/blob/4c266e926d0d54246296dd8eaa7aae0e52ff6aff/experiments/ch39-omega-research/standalone/ch39-regge-all-actual-zeros/README.md
[window]: https://github.com/the-omega-institute/trureturing-experiments/blob/48eca43c1ecb0f793d7bcca4fc68da3d6d388a71/experiments/ch39-omega-research/standalone/ch39-prime-window-regge/README.md
[questions]: https://github.com/the-omega-institute/trureturing-books/blob/884e2b35cf9b4309568b0c0f0f76d3080f21d004/books/quantum-geometry/en/ch39-s11-af-gut-arc-field-grand-unification.md#prob-ch39-af-gut-threshold-and-proton-stability
[flint]: https://flintlib.org/doc/acb_dirichlet/zeta-zeros.html
