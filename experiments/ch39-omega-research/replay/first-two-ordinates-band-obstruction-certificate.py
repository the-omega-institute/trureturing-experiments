#!/usr/bin/env python3
"""
Ball-arithmetic certificate (python-flint 0.9.0): localisation windows for the first two ordinates of zeta
cannot have Fourier support in [-B, B] with B <= B0, where

    second box (default)   (L, U) = (21.022039636, 21.022039642)   B0 = 3727/2000 = 1.8635
    first box (--preset first)   (L, U) = (14.134725139, 14.134725145)   B0 = 3527/2000 = 1.7635
    --B0 log5 (either box)       B0 = log 5 = 1.6094...  (the earlier log 5 theorem, now including B = log 5)

Theorem (one run = one box and one B0).  Let H be an even entire function, real on the real line,
satisfying the test-function conditions of the Guinand-Weil formula (GW) below, with hat H supported in
[-B, B] for some B <= B0.  Suppose H <= 0 on the positive half-line outside the open box (L, U) and
H(L) = H(U) = 0.  Then S(H) = sum_{gamma > 0} H(gamma) <= 0 (sum over the positive ordinates of zeta).

(GW)  S(H) = H(i/2) + (1/4 pi) int H(r) Omega(r) dr - (1/2 pi) sum_{n >= 2} Lambda(n) n^(-1/2) hat H(log n),
      Omega(r) = Re psi(1/4 + i r/2) - log pi,  hat H(x) = int H(u) e^(-ixu) du.
Only the prime side is used; no zero of zeta enters.  The prime powers in the sum are those with
log n < B0 (hat H(log n) = 0 for log n > B0, and hat H is continuous, so hat H(log n) = 0 when log n = B0):
{2, 3, 4} for B0 = log 5 and {2, 3, 4, 5} for log 5 < B0 < log 7 (Lambda(6) = 0).

The proof (see first-two-ordinates-band-obstruction.md in this directory) reduces the theorem to the
inequality (C)  w sqrt(mu0 mu1) Q(psi0)^+ < 1 - (w/2) Phi1, with tau = B0/2,
    V(r) = Omega(r) - 2 sum_{log n < B0} Lambda(n) n^(-1/2) cos(r log n),  W = -q V,
    q(u) = (u^2 - L^2)(U^2 - u^2),  p = (L^2 + 1/4)(U^2 + 1/4),
and the program checks, in this order:
  A1  v_R = min( inf_[R, R1] V , Omega(R1) - c2 ) > 0  (exact dyadic bisection of [R, R1]; Omega is
      increasing), hence W/(4 pi) >= c_R r^4 for |r| >= R with c_R = (1 - L^2/R^2)(1 - U^2/R^2) v_R/(4 pi);
  A2  the section matrices of the lower form b in the basis e_n = sqrt((2n+1) tau/pi) j_n(tau u), n >= 2,
      by Gauss-Legendre quadrature (unit segments on [0, s1), segments of length ell on [s1, R)) with a
      rigorous error bound per entry: (64/15) M rho^(2-2N)/(rho^2 - 1) on the Bernstein ellipse, where
      M <= sup |W~| sup |e_n(z)/z^2|^2 and W~ = W/(4 pi) - c_R z^4 is analytic on a neighbourhood of every
      enclosing rectangle, so sup |W~| is the maximum over boxes covering the rectangle's boundary;
  A3  positive definiteness of T - (delta1 + lam0) I in each parity sector (approximate congruence Z,
      eta = |Z A Z^T - I|_inf < 1 in ball arithmetic) and the constants m0, m1, mu0, mu1;
  B   psi0 >= 1 on the box, Phi1, and an upper bound of Q(psi0) = p psi0(i/2)^2 + (1/4pi) int W psi0^2
      (quadrature on [0, R2] with the same error bound, closed-form tail beyond R2);
  C   the inequality (C).
Every supremum is the maximum of exact upper endpoints of finite balls, every infimum the minimum of exact
lower endpoints; a non-finite enclosure anywhere stops the program with an AssertionError.

Usage:
  python3 -B first-two-ordinates-band-obstruction-certificate.py                     # second box, 3727/2000
  python3 -B first-two-ordinates-band-obstruction-certificate.py --preset first      # first box, 3527/2000
  python3 -B first-two-ordinates-band-obstruction-certificate.py --B0 log5 [--preset first]
Optional, for control runs: --box L U, --B0 p/q (log 2 < p/q < log 7), --R n, --R1 n,
  --mutate noP|drop5|half5|logpi|nofarerr|notail (deliberately wrong mathematics; such a run never prints
  CERTIFIED: if it passes every check it ends with a CONTROL line and exit status 3).
Exit status 0 and a final line starting with 'CERTIFIED' on success; exit status 1 (AssertionError) otherwise.
Needs Python 3 and python-flint 0.9.0; reads no files.
"""
import sys, time, argparse, math
from flint import arb, acb, arb_mat, ctx, fmpq, fmpq_poly

# ---------------------------------------------------------------- psi0 data (exact rationals)
# band psi0: tau0, mexp, xswitch and the coefficients a_k of Gp(s) = (1 - s^2)^mexp sum_k a_k P_2k(s)
PSI0_BAND = {
'second': ('9/10', 5, 24, """
1777172064462455314133534631795500432533149699/10000000000000000000000000000000000000000000
9332413505468869781593928518704581314190821231/100000000000000000000000000000000000000000000
-3575339030162937229839643437263405269656247331/5000000000000000000000000000000000000000000
3616403846176725675882015462418069712010410017/5000000000000000000000000000000000000000000
-12512149044811347122686171654498725111942337/62500000000000000000000000000000000000000
-149903637939427909740380614703582606677409909/1562500000000000000000000000000000000000000
823454007611323218611844754323021023828485089/5000000000000000000000000000000000000000000
-1464854240041341117257123614306647221161109437/25000000000000000000000000000000000000000000
788402668800491189116276206055340033056463417/20000000000000000000000000000000000000000000
1017212491019144166671225345015186650285501443/100000000000000000000000000000000000000000000
683718277635437604769174109808234138436817387/50000000000000000000000000000000000000000000
296604635545463556868096536612548121941990187/25000000000000000000000000000000000000000000
253554860535742259633225087413029524051057611/25000000000000000000000000000000000000000000
8715656118177867267425487324785460173085137989/1000000000000000000000000000000000000000000000
7255781285261480395035622098992326886141608329/1000000000000000000000000000000000000000000000
1490634246725238369950801701463299282159343093/250000000000000000000000000000000000000000000
4797642062416518079147089444864573123129048107/1000000000000000000000000000000000000000000000
29597501849725024309263810655607008913845061/7812500000000000000000000000000000000000000
293121938432694925355421630004454918763721633/100000000000000000000000000000000000000000000
2219827960884823259407569092265697485719588789/1000000000000000000000000000000000000000000000
65738951502210814756901577705210907522052457/40000000000000000000000000000000000000000000
593640013536695821637779545386097731631200717/500000000000000000000000000000000000000000000
8352746231545895901588469761677030307679006839/10000000000000000000000000000000000000000000000
5707537078057823363875711620617863113112369447/10000000000000000000000000000000000000000000000
377600120319619602318305269214698460159668289/1000000000000000000000000000000000000000000000
1204590986501541417330407989156302089380835497/5000000000000000000000000000000000000000000000
1475136514767956850491489876373946120475018831/10000000000000000000000000000000000000000000000
8613929652617254074714604475184237951382993121/100000000000000000000000000000000000000000000000
4758650831602114885772182971765550475789963481/100000000000000000000000000000000000000000000000
615127359724446110625672756965831167891361893/25000000000000000000000000000000000000000000000
586828150692119448900138728817586417603154401/50000000000000000000000000000000000000000000000
505804361311582106844240647219166656180078543/100000000000000000000000000000000000000000000000
476686735516487963264005592052171955825776211/250000000000000000000000000000000000000000000000
5951669278127966320907831028573442441480842799/10000000000000000000000000000000000000000000000000
1383504788013911719980121851837523311343386199/10000000000000000000000000000000000000000000000000
360355173637527774360609409781789042748378723/20000000000000000000000000000000000000000000000000
"""),
'first': ('17/20', 5, 24, """
-538448378328906325918072741452709817570992751/12500000000000000000000000000000000000000000
597089995626956083391976728691474986913726333/25000000000000000000000000000000000000000000
914292389673766216757234145556593018776861863/20000000000000000000000000000000000000000000
-8440706525727057650134270546276256392244765373/100000000000000000000000000000000000000000000
3156403459379575155209511944108924711928939011/100000000000000000000000000000000000000000000
-532240127572793415770184668150414542815494497/20000000000000000000000000000000000000000000
-9408374624396658526218978839522520049030010573/1000000000000000000000000000000000000000000000
-1238225799711045154303226588556349952091954511/100000000000000000000000000000000000000000000
-1132696209030194316887486586587583370645287879/100000000000000000000000000000000000000000000
-1051678588991468194524955205112256344608306963/100000000000000000000000000000000000000000000
-1180169220069288262803897077370715664214829021/125000000000000000000000000000000000000000000
-8336099237700775586848458356953411301547829519/1000000000000000000000000000000000000000000000
-7192380172943129102037021440029153580953041351/1000000000000000000000000000000000000000000000
-3044321350785903850524036384366753670036956741/500000000000000000000000000000000000000000000
-1262652826817334550467813362350834749396827227/250000000000000000000000000000000000000000000
-4107407863907124697849161471321229584678230439/1000000000000000000000000000000000000000000000
-3272771975498352389539659829980140766863786663/1000000000000000000000000000000000000000000000
-2553414403017969118713414184308667566308159231/1000000000000000000000000000000000000000000000
-389762377382164719015628971339105270893461921/200000000000000000000000000000000000000000000
-90818213428981512632148849763222975463459317/62500000000000000000000000000000000000000000
-211364495731136633968669952397044268271274063/200000000000000000000000000000000000000000000
-3741079393806210459968482365962585869419659789/5000000000000000000000000000000000000000000000
-2572018122361802812153907643317407430032554367/5000000000000000000000000000000000000000000000
-3423827390244526855086746582209543540250642763/10000000000000000000000000000000000000000000000
-2197883045038639629193584126118676414860408909/10000000000000000000000000000000000000000000000
-270871656430970898265577615670495974307542747/2000000000000000000000000000000000000000000000
-1991103550425230102909808898018058193532205133/25000000000000000000000000000000000000000000000
-4436815226162582726029916167438694258782362019/100000000000000000000000000000000000000000000000
-1159798569171904461658146985484839612604187587/50000000000000000000000000000000000000000000000
-224823173100035038848412256346430699909003973/20000000000000000000000000000000000000000000000
-2482167587287569908026103567723795252915847127/500000000000000000000000000000000000000000000000
-194879953850038855662346473257189920558124459/100000000000000000000000000000000000000000000000
-3269564418360279335915402380171956545272238911/5000000000000000000000000000000000000000000000000
-351802653209873106453423914366352822941181621/2000000000000000000000000000000000000000000000000
-1665196482617138095307928128928058979670306753/50000000000000000000000000000000000000000000000000
-3164611454608816499394892856962088054126486027/1000000000000000000000000000000000000000000000000000
"""),
}
# log 5 psi0 (tau0 = 4/5): the 14 coefficients of the log 5 certificate, multiplied by the fixed rational scale
# below (the scale that certificate applied at run time so that psi0 >= 1 on the box)
PSI0_LOG5 = {
'second': ('1028880932887/1000000000000', """
4521351675371596816934833009533517493/15625000000000000000000000000000000
6584601991242080290294695199602578551/15625000000000000000000000000000000
-728366204773487346194889868609597657913/1000000000000000000000000000000000000
414782521430218228893704831759536635487/1000000000000000000000000000000000000
40581847049671366001633294613938878781/250000000000000000000000000000000000
-123486656604178999388042061423756263437/1000000000000000000000000000000000000
91825698702350026865128913178278199487/1000000000000000000000000000000000000
-8963430988010665857819923009622830969/1000000000000000000000000000000000000
1719961394052362364363883235268559657/250000000000000000000000000000000000
1194885018571649773873129173134126091/1000000000000000000000000000000000000
-96940021985689064831912366893299/1000000000000000000000000000000000000
-42089776671919838805756928119307619/1000000000000000000000000000000000000
-48817280605399914386504338991120613/500000000000000000000000000000000000
-8172201104110921017847687467587609/1000000000000000000000000000000000000
"""),
'first': ('200061522977/200000000000', """
-26068172731936820864162625075342069791/1000000000000000000000000000000000000
-26749989678211061555689652021137464793/1000000000000000000000000000000000000
80797463842184076909035691868840865257/1000000000000000000000000000000000000
-18765784415633971865133857738101926241/250000000000000000000000000000000000
13091440574299675819556284413580050243/500000000000000000000000000000000000
-9216199897875440350688199328842399309/1000000000000000000000000000000000000
-99317346394946317594499110302215043/1000000000000000000000000000000000000
-71683039226068247622637842152320219/100000000000000000000000000000000000
-103216000032613838382763409010743269/500000000000000000000000000000000000
-91884926898937506070919283560315133/1000000000000000000000000000000000000
-458540108255380030497107253792487/200000000000000000000000000000000000
792779306904973035702737810828567/250000000000000000000000000000000000
5210529009286147280027158941641263/1000000000000000000000000000000000000
624393030885942480074747967761429/1000000000000000000000000000000000000
"""),
}

ap = argparse.ArgumentParser(description='band obstruction certificate for the first two ordinates of zeta')
ap.add_argument('--preset', default='second', choices=['second', 'first'])
ap.add_argument('--B0', default=None, help='log5 or a rational p/q (default 3727/2000 second, 3527/2000 first)')
ap.add_argument('--box', nargs=2, default=None, help='decimal box endpoints (control runs)')
ap.add_argument('--R', type=int, default=None, help='tail radius R (control runs)')
ap.add_argument('--R1', type=int, default=None, help='end of the bisection interval [R, R1] (control runs)')
ap.add_argument('--Mh', type=int, default=None, help='basis functions per sector')
ap.add_argument('--prec', type=int, default=None, help='working precision in bits')
ap.add_argument('--mutate', default='none', choices=['none', 'noP', 'drop5', 'half5', 'logpi', 'nofarerr', 'notail'])
args = ap.parse_args()
BOXES = {'second': ('21.022039636', '21.022039642'), 'first': ('14.134725139', '14.134725145')}
B0_DEFAULT = {'second': '3727/2000', 'first': '3527/2000'}
box = tuple(args.box) if args.box is not None else BOXES[args.preset]
B0s = args.B0 if args.B0 is not None else B0_DEFAULT[args.preset]
LOG5 = (B0s == 'log5')
# fixed numerical parameters of the proof (one set per mode)
if LOG5:
    PAR = dict(R=256, R1=256, Mh=185, N=64, far=None, prec=600, R2=400, N2=96, lam0='1e-20')
else:
    PAR = dict(R=496, R1=704, Mh=360, N=64, far=(16, 8, 48, 10), prec=900, R2=800, N2=64, lam0='1e-26')
if args.R is not None: PAR['R'] = args.R
if args.R1 is not None: PAR['R1'] = args.R1
if args.Mh is not None: PAR['Mh'] = args.Mh
if args.prec is not None: PAR['prec'] = args.prec
MUT = args.mutate
ctx.prec = PAR['prec']
T0 = time.time(); C0 = time.process_time()
def log(*a):
    print('[%7.1fs]' % (time.time() - T0), *a, flush=True)

# ---------------------------------------------------------------- guarded helpers
def up(x):
    """exact upper endpoint of a finite ball; a non-finite enclosure is an error"""
    x = arb(x)
    assert x.is_finite(), 'non-finite enclosure'
    return x.upper()
def lo(x):
    """exact lower endpoint of a finite ball; a non-finite enclosure is an error"""
    x = arb(x)
    assert x.is_finite(), 'non-finite enclosure'
    return x.lower()
def smax(a, b):
    """maximum of two exact finite reals (radius-0 balls)"""
    assert a.is_finite() and b.is_finite() and a.rad() == 0 and b.rad() == 0
    return a if a >= b else b
def smin(a, b):
    """minimum of two exact finite reals (radius-0 balls)"""
    assert a.is_finite() and b.is_finite() and a.rad() == 0 and b.rad() == 0
    return a if a <= b else b
def rat(s):
    s = s.strip()
    if '/' in s:
        a, b = s.split('/'); return fmpq(int(a), int(b))
    if '.' in s:
        a, b = s.split('.'); return fmpq(int(a + b), 10 ** len(b))
    return fmpq(int(s))

# ---------------------------------------------------------------- constants
Lq, Uq = rat(box[0]), rat(box[1])
assert 0 < Lq < Uq
L = arb(Lq); U = arb(Uq); w = U - L; xm = (L + U) / 2
pi = arb.pi()
if LOG5:
    tau = arb(5).log() / 2; B0ball = 2 * tau; B0q = None
else:
    B0q = rat(B0s); tau = arb(B0q / 2); B0ball = arb(B0q)
    assert B0ball > arb(2).log() and B0ball < arb(7).log(), 'B0 must lie in (log 2, log 7)'
LOGPI = pi.log() if MUT != 'logpi' else -pi.log()
PSIGN = 0 if MUT == 'noP' else 1
lam = []   # (n, weight) with weight = Lambda(n) for every prime power n with log n < B0
for n, pr in ((2, 2), (3, 3), (4, 2), (5, 5)):
    if B0q is None:
        inside = n < 5
    else:
        ln = arb(n).log()
        assert ln < B0ball or ln > B0ball, 'cannot decide log %d < B0' % n
        inside = bool(ln < B0ball)
    if not inside:
        continue
    wt = arb(pr).log()
    if n == 5 and MUT == 'drop5':
        continue
    if n == 5 and MUT == 'half5':
        wt = wt / 2
    lam.append((n, wt))
COS = [(2 * l / arb(n).sqrt(), arb(n).log()) for n, l in lam]     # V = Omega - sum k cos(r ell)
c2 = sum(k for k, _ in COS)
p = (L * L + arb(1) / 4) * (U * U + arb(1) / 4)                   # -q(i/2) > 0
log('box', L.str(12), U.str(12), ' w', w.str(5), ' B0', B0s, '=', B0ball.str(12),
    ' prime powers', [n for n, _ in lam], ' c2', c2.str(10), ' mutation', MUT)

def q(z): return (z * z - L * L) * (U * U - z * z)
def Omega(r):                         # real ball r
    return acb(arb(1) / 4, r / 2).digamma().real - LOGPI
def V(r):
    s = Omega(r)
    for k, ell_ in COS:
        s -= k * (r * ell_).cos()
    return s
def W(r): return -q(r) * V(r)
def digamma_box(a):
    """psi on a complex box a that contains no pole 0, -1, -2, ... (in the far rectangles Re a goes down to
    -4.75, but there |Im a| >= 4.6): psi(a) = psi(a + K) - sum_{k<K} 1/(a + k) moves the box to Re > 2, where
    the library's enclosure is finite (it returns nan on boxes with small or negative real part).  A box that
    did meet a pole would give a non-finite ball, which stops the program."""
    lre = a.real.lower()
    if lre > 2:
        return a.digamma()
    K = int(math.ceil(2 - float(lre))) + 1
    s = acb(0)
    for k in range(K):
        s += 1 / (a + k)
    return (a + K).digamma() - s
def Wt_box(z, cR):
    """the analytic function W~(z) = W(z)/(4 pi) - cR z^4 on a complex box z"""
    a = acb(arb(1) / 4) + acb(0, 1) * z / 2
    b = acb(arb(1) / 4) - acb(0, 1) * z / 2
    Vz = (digamma_box(a) + digamma_box(b)) / 2 - LOGPI
    for k, ell_ in COS:
        Vz -= k * (z * ell_).cos()
    return -q(z) * Vz / (4 * pi) - cR * z ** 4

# ---------------------------------------------------------------- rectangles and Gauss-Legendre data
B_ELL = arb(fmpq(2, 5))                # semi-minor axis of the Bernstein ellipse of a unit segment
RECT = [0]                             # boxes evaluated
def side_sup(fixed, a, b, cR, step, horizontal):
    """sup |W~| on {x + i fixed : a <= x <= b} (horizontal) or {fixed + i y : a <= y <= b}: equal pieces whose
    endpoint balls are shared by neighbours; each piece is the union of its endpoint balls, so the pieces
    cover the side.  The maximum is taken over exact upper endpoints of finite enclosures."""
    n = max(1, int(math.ceil(float(up(b - a)) / float(step))))
    best = arb(0)
    for i in range(n):
        lo_ = a + (b - a) * i / n; hi_ = a + (b - a) * (i + 1) / n
        z = acb(lo_.union(hi_), fixed) if horizontal else acb(fixed, lo_.union(hi_))
        best = smax(best, up(abs(Wt_box(z, cR))))
        RECT[0] += 1
    return best
def rect_sup(xc, ax, by, cR, step):
    """upper bound of sup |W~| on the closed rectangle [xc - ax, xc + ax] x [-by, by].  The caller guarantees
    that W~ is analytic on a neighbourhood of it (|Im z| <= by < 1/2, or Re z >= xc - ax > 0): the poles of
    Omega are z = +-i(2k + 1/2).  By the maximum modulus principle the sup is attained on the boundary."""
    old = ctx.prec; ctx.prec = 64
    try:
        xl = arb(xc) - ax; xr = arb(xc) + ax; byb = arb(by)
        best = arb(0)
        for v in (side_sup(byb, xl, xr, cR, step, True), side_sup(-byb, xl, xr, cR, step, True),
                  side_sup(xl, -byb, byb, cR, step, False), side_sup(xr, -byb, byb, cR, step, False)):
            best = smax(best, v)
    finally:
        ctx.prec = old
    return best
def gl_data(N, ell, b):
    """N-point Gauss-Legendre nodes, the semi-major axis (r-units) of the Bernstein ellipse of a segment of
    length ell with semi-minor axis b, and the error factor (64/15) rho^(2-2N)/(rho^2 - 1):
    f analytic on the ellipse E_rho with |f| <= M has Chebyshev coefficients |a_k| <= 2 M rho^-k; the rule is
    exact to degree 2N-1, odd T_k integrate to 0 under both, and for even k >= 4
    |int T_k - I_N(T_k)| <= 2/(k^2-1) + 2 <= 32/15; summing over even k >= 2N gives the factor."""
    assert N >= 2
    nodes = [arb.legendre_p_root(N, k, weight=True) for k in range(N)]
    t = 2 * b / ell
    rho = t + (t * t + 1).sqrt()       # (rho - 1/rho) ell/4 = b
    semi = ell * (rho + 1 / rho) / 4
    fac = arb(64) / 15 * rho ** (2 - 2 * N) / (rho * rho - 1)
    return nodes, semi, fac

# ================================================================= Part A
R = PAR['R']; R1 = PAR['R1']; Rb = arb(R); Mh = PAR['Mh']; N = PAR['N']
assert R >= 1 and R1 >= R, 'need R1 >= R'
# A1: tail.  V >= best on [R, R1] (bisection with exact dyadic endpoints), V >= Omega(R1) - c2 beyond R1.
old = ctx.prec; ctx.prec = 128
h0 = fmpq(1, 64); vtol = arb(fmpq(1, 1000))
stack = []
a_ = fmpq(R)
while a_ < fmpq(R1):
    b_ = min(a_ + h0, fmpq(R1)); stack.append((a_, b_)); a_ = b_
best = None; nev = 0
while stack:
    a_, b_ = stack.pop()
    ball = arb(a_).union(arb(b_))            # contains [a_, b_]; endpoints are exact dyadics
    val = V(ball); nev += 1
    l_ = lo(val)
    if l_ > 0:
        if (up(val) - l_) > vtol and (best is None or l_ < best) and (b_ - a_) > fmpq(1, 2 ** 30):
            m_ = (a_ + b_) / 2; stack.append((a_, m_)); stack.append((m_, b_)); continue
        best = l_ if best is None else smin(best, l_)
    else:
        assert (b_ - a_) > fmpq(1, 2 ** 30), 'V is not certified positive near r = %s' % float(a_)
        m_ = (a_ + b_) / 2; stack.append((a_, m_)); stack.append((m_, b_))
vmon = Omega(arb(R1)) - c2
ctx.prec = old
assert vmon > 0, 'Omega(R1) - c2 must be > 0'
vR = lo(vmon) if best is None else smin(best, lo(vmon))
assert vR > 0
cR = (1 - L * L / (Rb * Rb)) * (1 - U * U / (Rb * Rb)) * vR / (4 * pi)
assert cR > 0
log('A: V >=', 'n/a' if best is None else best.str(10), 'on [%d,%d] (%d ball evaluations);' % (R, R1, nev),
    'Omega(R1)-c2 >=', lo(vmon).str(10), '=> v_R =', vR.str(10), ' c_R =', cR.str(12))
log('A: v_R (exact dyadic, 40 digits) =', vR.str(40), ' c_R =', cR.str(40))

# A2: section matrices
nmax = 2 * Mh + 2
idxs = [list(range(2, nmax, 2)), list(range(3, nmax, 2))]
cn = [((2 * n + 1) * tau / pi).sqrt() for n in range(nmax + 3)]
def dfact(n):
    d = arb(1)
    for m in range(1, 2 * n + 2, 2): d *= m
    return d
def jseries(n, x):
    """j_n(x) = x^n/(2n+1)!! sum_k (-x^2/2)^k / (k! (2n+3)(2n+5)...(2n+2k+1)), x > 0 real ball; the series is
    alternating and, once the term ratio is < 1, decreasing (the ratios decrease), so the remainder is at most
    the next term."""
    x2 = x * x / 2
    t = arb(1); s = arb(1); k = 0
    while True:
        k += 1
        t = -t * x2 / (k * (2 * n + 2 * k + 1))
        s += t
        ratio = x2 / ((k + 1) * (2 * n + 2 * k + 3))
        if k > 2 and ratio < 1 and abs(t).upper() < arb(2) ** (-(ctx.prec + 30)):
            break
    nxt = abs(t) * ratio
    return x ** n / dfact(n) * (s + arb(0, up(nxt)))
def jvec(x, top):
    """j_0 .. j_{top+1}(x), x > 0 real ball with x < top: series for the two highest orders, then the
    downward recurrence j_{n-1} = (2n+1)/x j_n - j_{n+1}"""
    assert x < top
    j = [None] * (top + 2)
    j[top + 1] = jseries(top + 1, x); j[top] = jseries(top, x)
    for n in range(top, 0, -1):
        j[n - 1] = (2 * n + 1) / x * j[n] - j[n + 1]
    assert j[0].is_finite()
    return j
def E2(b):
    """sup |e_n(z)/z^2| over |Im z| <= b, n >= 2: e_n/z^2 is the Fourier transform of an H^2_0 function"""
    return (tau * b).exp() * 4 * tau * tau * (4 * pi * tau).sqrt() / (2 * pi)

nodes, a_half, glfac = gl_data(N, 1, B_ELL)
by_u = up(B_ELL); ax_u = up(a_half)
assert by_u < arb(1) / 2
Bm = [arb_mat(Mh, Mh) for s in (0, 1)]
quad_err = arb(0)
CH = 4                                  # unit segments per matrix product
far = PAR['far']
s1 = far[0] if far is not None else R
assert 0 < s1 <= R and s1 % CH == 0
for s0 in range(0, s1, CH):
    rows = [[], []]; wts = []
    for s in range(s0, min(s1, s0 + CH)):
        for (xk, wk) in nodes:
            r = arb(s) + (xk + 1) / 2
            j = jvec(tau * r, nmax + 1); r2 = r * r
            wts.append(wk * (W(r) / (4 * pi) - cR * r2 * r2))       # jacobian 1/2 times symmetry 2
            for sec in (0, 1):
                rows[sec].append([cn[n] * j[n] / r2 for n in idxs[sec]])
    for sec in (0, 1):
        E = arb_mat(rows[sec]); nr = len(wts)
        Bm[sec] += E.transpose() * arb_mat([[wts[i] * E[i, c] for c in range(Mh)] for i in range(nr)])
    for s in range(s0, min(s1, s0 + CH)):
        quad_err += glfac * rect_sup(fmpq(2 * s + 1, 2), ax_u, by_u, cR, fmpq(1, 100)) * E2(B_ELL) ** 2
    if s0 % 64 == 0:
        log('  near segments assembled up to', min(s1, s0 + CH))
err_far = arb(0)
if far is not None:
    ell, Nf, bf = far[1], far[2], arb(far[3])
    assert (R - s1) % ell == 0
    nodes_f, a_f, glfac_f = gl_data(Nf, ell, bf)
    ax_f = up(a_f)
    segs = list(range(s1, R, ell)); per = max(1, 256 // Nf)
    for b0 in range(0, len(segs), per):
        rows = [[], []]; wts = []
        for s in segs[b0:b0 + per]:
            for (xk, wk) in nodes_f:
                r = arb(s) + ell * (xk + 1) / 2
                j = jvec(tau * r, nmax + 1); r2 = r * r
                wts.append(wk * ell * (W(r) / (4 * pi) - cR * r2 * r2))   # jacobian ell/2 times symmetry 2
                for sec in (0, 1):
                    rows[sec].append([cn[n] * j[n] / r2 for n in idxs[sec]])
        for sec in (0, 1):
            nr = len(wts)
            E = arb_mat(rows[sec])
            EW = arb_mat([[wts[i] * x for x in rows[sec][i]] for i in range(nr)])
            Bm[sec] += E.transpose() * EW
        for s in segs[b0:b0 + per]:
            c = fmpq(2 * s + ell, 2)
            assert arb(c) - ax_f > 0, 'far rectangle reaches Re z <= 0'
            err_far += ell * glfac_f * rect_sup(c, ax_f, bf, cR, fmpq(1, 50)) * E2(bf) ** 2
    if MUT == 'nofarerr':
        err_far = arb(0)
    log('A: far quadrature on [%d,%d]: ell %d, Nf %d, bf %s, rho %s, error contribution <=' %
        (s1, R, ell, Nf, bf.str(3), (2 * bf / ell + ((2 * bf / ell) ** 2 + 1).sqrt()).str(6)), err_far.str(5))
quad_err += err_far
assert quad_err.is_finite()
log('A: quadrature error per entry <=', quad_err.str(5), ' (rectangle boxes so far %d)' % RECT[0])

# P term: e_n(i/2) = c_n i^n i_n(tau/2), i_n the modified spherical Bessel function (positive series)
def iseries(n, y):
    y2 = y * y / 2
    t = arb(1); s = arb(1); k = 0
    while True:
        k += 1
        t = t * y2 / (k * (2 * n + 2 * k + 1)); s += t
        if k > 2 and t.upper() < arb(2) ** (-(ctx.prec + 30)):
            break
    assert y2 / ((k + 1) * (2 * n + 2 * k + 3)) < arb(1) / 2     # later ratios are smaller: remainder <= t
    return y ** n / dfact(n) * (s + arb(0, up(2 * t)))
iv = [cn[n] * iseries(n, tau / 2) for n in range(nmax)]
def Pmat(m, n):   # 16 p Re(e_m(i/2) e_n(i/2)),  i^(m+n) = (-1)^((m+n)/2) for equal parity
    return 16 * p * PSIGN * (-1) ** ((m + n) // 2) * iv[m] * iv[n]
Sa = sum(iv[n] ** 2 for n in range(nmax))
for sec in (0, 1):
    for a_, m in enumerate(idxs[sec]):
        Bm[sec][a_, a_] += cR
        for b_, n in enumerate(idxs[sec]):
            Bm[sec][a_, b_] += Pmat(m, n) + arb(0, up(quad_err))

# tail constants of the finite section
def tail_sum(term, n0):
    """sum_{n >= n0} term(n) for positive terms whose ratio term(n+1)/term(n) decreases in n (true for every
    call below: each ratio is a rational function of n decreasing to 0): six terms plus a geometric tail"""
    s = arb(0)
    for n in range(n0, n0 + 6): s += term(n)
    ratio = term(n0 + 6) / term(n0 + 5)
    assert ratio < 1
    return s + term(n0 + 6) / (1 - ratio)
qabs_max = smax(smax(up(abs(q(arb(0)))), up(abs(q(Rb)))), up(((U * U - L * L) / 2) ** 2))
Om0 = Omega(arb(0)); OmR = Omega(Rb)
Hmax = arb(qabs_max) * (arb(smax(up(-Om0), up(OmR))) + c2) / (4 * pi) + cR * Rb ** 4
eps_t = 2 * Hmax * tail_sum(lambda n: (2 * n + 1) * tau / pi * tau ** (2 * n) * Rb ** (2 * n - 3) / ((2 * n - 3) * dfact(n) ** 2), nmax)
CA = Hmax * (2 * tau / pi) ** 4
epsP = tail_sum(lambda n: (2 * n + 1) * tau / pi * (tau / 2) ** (2 * n) * tau.exp() / dfact(n) ** 2, nmax)
delta1 = (CA * eps_t).sqrt() + 16 * p * (Sa * epsP).sqrt()
delta2 = eps_t + 16 * p * epsP
cprime = cR - delta1 - delta2
lam0 = arb(PAR['lam0'])
assert cprime > lam0
log('A: Hmax', Hmax.str(5), ' eps_t', eps_t.str(5), ' epsP', epsP.str(5), ' delta1', delta1.str(5), ' delta2', delta2.str(5))

# point functionals at the box midpoint
jx = jvec(tau * xm, nmax + 1)
kx = []; dx = []
for n in range(nmax):
    en = cn[n] * jx[n]
    jd = (n * jx[n - 1] - (n + 1) * jx[n + 1]) / (2 * n + 1) if n > 0 else -jx[1]
    kx.append(-en / xm ** 2); dx.append(-cn[n] * tau * jd / xm ** 2 + 2 * en / xm ** 3)
x_ = tau * xm
eps_k = tail_sum(lambda n: (2 * n + 1) * tau / pi * x_ ** (2 * n) / dfact(n) ** 2, nmax) / xm ** 4
eps_d = 2 * tail_sum(lambda n: (2 * n + 1) * tau / pi * (tau * x_ ** (n - 1) / dfact(n - 1)) ** 2, nmax) / xm ** 4 \
      + 2 * tail_sum(lambda n: (2 * n + 1) * tau / pi * (2 * x_ ** n / dfact(n)) ** 2, nmax) / xm ** 6

# A3: positive definiteness and the constants m0, m1
def approx_congruence(A):
    """Z (exact floating entries) with Z A Z^T ~ I, from an LDL^T computed in midpoint arithmetic"""
    n_ = len(A)
    Am = [[A[i][j].mid() for j in range(n_)] for i in range(n_)]
    Lm = [[arb(0)] * n_ for _ in range(n_)]; D = [arb(0)] * n_
    for i in range(n_):
        for j in range(i + 1):
            s = Am[i][j]
            for k in range(j): s = (s - Lm[i][k] * Lm[j][k] * D[k]).mid()
            if i == j:
                D[i] = s; Lm[i][i] = arb(1)
            else:
                Lm[i][j] = (s / D[j]).mid()
    if not all(d.mid() > 0 for d in D):
        return None
    Li = [[arb(0)] * n_ for _ in range(n_)]
    for i in range(n_):
        Li[i][i] = arb(1)
        for j in range(i):
            s = arb(0)
            for k in range(j, i): s = (s - Lm[i][k] * Li[k][j]).mid()
            Li[i][j] = s
    return arb_mat([[(Li[i][j] / D[i].sqrt()).mid() for j in range(n_)] for i in range(n_)])
def approx_congruence_block(A, base=48):
    """Z = [[Z1, 0], [-Z2 M21 Z1, Z2]] with Z1 A11 Z1^T ~ I, M21 = A21 Z1^T, Z2 (A22 - M21 M21^T) Z2^T ~ I,
    in midpoint arithmetic.  Only an approximation: Z A Z^T is recomputed rigorously below."""
    n_ = len(A)
    if n_ <= base:
        return approx_congruence(A)
    h_ = n_ // 2
    Z1 = approx_congruence_block([[A[i][j] for j in range(h_)] for i in range(h_)], base)
    if Z1 is None: return None
    A21 = arb_mat([[A[i][j].mid() for j in range(h_)] for i in range(h_, n_)])
    M21 = (A21 * Z1.transpose()).mid()
    A22 = arb_mat([[A[i][j].mid() for j in range(h_, n_)] for i in range(h_, n_)])
    S22 = (A22 - M21 * M21.transpose()).mid()
    Z2 = approx_congruence_block([[S22[i, j] for j in range(n_ - h_)] for i in range(n_ - h_)], base)
    if Z2 is None: return None
    Z21 = (-(Z2 * (M21 * Z1))).mid()
    Z = arb_mat(n_, n_)
    for i in range(h_):
        for j in range(h_): Z[i, j] = Z1[i, j]
    for i in range(n_ - h_):
        for j in range(h_): Z[h_ + i, j] = Z21[i, j]
        for j in range(n_ - h_): Z[h_ + i, h_ + j] = Z2[i, j]
    return Z
m0 = arb(0); m1 = arb(0)
for sec in (0, 1):
    A = [[Bm[sec][a_, b_] - ((delta1 + lam0) if a_ == b_ else 0) for b_ in range(Mh)] for a_ in range(Mh)]
    for row_ in A:
        for e in row_:
            assert e.is_finite(), 'non-finite matrix entry'
    Z = approx_congruence_block(A)
    assert Z is not None, 'sector %d: midpoint LDL of B-(delta1+lam0)I has a non-positive pivot' % sec
    S = Z * arb_mat(A) * Z.transpose()                 # rigorous (ball) congruence
    eta = arb(0)
    for i in range(Mh):
        row = arb(0)
        for j in range(Mh):
            row += abs(S[i, j] - (1 if i == j else 0))
        eta = smax(eta, up(row))                       # every row is finite (up asserts it)
    log('A: sector', ['even', 'odd'][sec], '|Z A Z^T - I|_inf <=', eta.str(5))
    assert eta < 1, 'sector %d: B - (delta1+lam0) I not certified positive definite' % sec
    k = arb_mat([[kx[n]] for n in idxs[sec]]); d = arb_mat([[dx[n]] for n in idxs[sec]])
    zk = Z * k; zd = Z * d
    nk = sum(zk[i, 0] ** 2 for i in range(Mh)); nd = sum(zd[i, 0] ** 2 for i in range(Mh))
    m0s = nk / (1 - eta) + eps_k / cprime          # k^T A^-1 k = (Zk)^T S^-1 (Zk) <= |Zk|^2/(1-eta)
    m1s = nd / (1 - eta) + eps_d / cprime
    log('A: sector', ['even', 'odd'][sec], 'positive definite; m0 <=', up(m0s).str(8), ' m1 <=', up(m1s).str(8))
    m0 += arb(up(m0s)); m1 += arb(up(m1s))
# from the midpoint to the box:  |F''(y)| <= C2 |Gamma|,  |Gamma|^2 <= b/lam0
C2 = (2 * tau ** 5 / 5).sqrt() * (2 * tau / pi) ** 2 * (2 * pi).sqrt() / (2 * pi)
sq_mu1 = m1.sqrt() + w / 2 * C2 / lam0.sqrt()
sq_mu0 = m0.sqrt() + w / 2 * sq_mu1
log('A: mu0 <=', (sq_mu0 ** 2).str(8), ' mu1 <=', (sq_mu1 ** 2).str(8))

# ================================================================= Part B
def legendre_q(n):
    P0 = fmpq_poly([1]); P1 = fmpq_poly([0, 1])
    if n == 0: return P0
    for k in range(1, n):
        P0, P1 = P1, (fmpq_poly([0, 2 * k + 1]) * P1 - k * P0) / (k + 1)
    return P1
class Psi0:
    """psi0(u) = (tau0/pi) int_0^1 Gp(s) cos(tau0 u s) ds, Gp(s) = (1 - s^2)^mexp sum_k a_k P_2k(s): an even
    polynomial with rational coefficients and a zero of order mexp at s = 1"""
    def __init__(self, a, tau0, mexp, xswitch):
        self.tau0 = tau0; self.mexp = mexp; self.xswitch = xswitch
        base = fmpq_poly([1, 0, -1]) ** mexp
        Gp = fmpq_poly([0])
        for k, ak in enumerate(a): Gp += ak * base * legendre_q(2 * k)
        self.Gp = Gp; self.deg = Gp.degree()
        self.coeffs = [Gp[i] for i in range(self.deg + 1)]
        d = []; P_ = Gp
        for i in range(self.deg + 1): d.append(P_(1)); P_ = P_.derivative()
        self.d1 = d                                   # Gp^(i)(1)
        for i in range(mexp): assert d[i] == 0
        # int_0^1 |Gp| <= min(l1 bound, ||Gp||_2);  int_0^1 s |Gp| <= min(l1 bound, ||Gp||_2 / sqrt 3)
        l1 = arb(sum(abs(self.coeffs[i]) / (i + 1) for i in range(self.deg + 1)))
        l1s = arb(sum(abs(self.coeffs[i]) / (i + 2) for i in range(self.deg + 1)))
        P2 = Gp * Gp; I2 = sum(P2[i] / (i + 1) for i in range(P2.degree() + 1))     # int_0^1 Gp^2, exact
        self.G1 = arb(smin(up(l1), up(arb(I2).sqrt())))
        self.G1s = arb(smin(up(l1s), up((arb(I2) / 3).sqrt())))
        self._mom = {}
    def mom(self, m):   # int_0^1 Gp(s) s^m ds, exact rational
        if m not in self._mom:
            self._mom[m] = sum(self.coeffs[i] / (i + m + 1) for i in range(self.deg + 1) if self.coeffs[i] != 0)
        return self._mom[m]
    def C_small(self, x, hyper=False):
        """sum_m (+-1)^m x^(2m)/(2m)! mom(2m); |mom(2m)| <= G1; remainder <= 2 t G1 once the ratio is < 1/2"""
        s = arb(0); t = arb(1); m = 0; x2 = x * x
        while True:
            term = t * arb(self.mom(2 * m))
            s += term if (hyper or m % 2 == 0) else -term
            m += 1; t = t * x2 / ((2 * m - 1) * (2 * m))
            if m > 4 and up(t * self.G1) < arb(2) ** (-(ctx.prec + 10)) and up(x2 / ((2 * m + 1) * (2 * m + 2))) < arb(1) / 2:
                break
        return s + arb(0, up(2 * t * self.G1))
    def C_large(self, x):
        """int_0^1 Gp(s) cos(x s) ds by repeated integration by parts (exact, x != 0)"""
        sx = x.sin(); cx = x.cos(); s = arb(0); xp = x ** (self.mexp + 1)
        for i in range(self.mexp, self.deg + 1):
            sg = -1 if (i // 2) % 2 else 1
            s += sg * arb(self.d1[i]) * (sx if i % 2 == 0 else cx) / xp
            xp = xp * x
        return s
    def __call__(self, u):
        x = arb(self.tau0) * u
        if up(abs(x)) < self.xswitch: return arb(self.tau0) / pi * self.C_small(x)
        return arb(self.tau0) / pi * self.C_large(abs(x))
    def at_i(self, y):   # psi0(i y), real
        return arb(self.tau0) / pi * self.C_small(arb(self.tau0) * y, hyper=True)
    def strip_bound(self, b):   # |psi0(z)| for |Im z| <= b
        return arb(self.tau0) / pi * (arb(self.tau0) * b).exp() * self.G1
    def deriv_bound(self):      # sup over R of |psi0'|
        return arb(self.tau0) ** 2 / pi * self.G1s
    def tail_A(self, R2):       # |psi0(u)| <= A u^-(mexp+1) for u >= R2
        x0 = arb(self.tau0) * R2; s = arb(0)
        for i in range(self.mexp, self.deg + 1):
            s += abs(arb(self.d1[i])) * x0 ** (self.mexp - i)
        return arb(self.tau0) / pi * s / arb(self.tau0) ** (self.mexp + 1)

if LOG5:
    TAU0, MEXP, XSW = fmpq(4, 5), 5, 8
    scale = rat(PSI0_LOG5[args.preset][0])
    coef = [rat(t) * scale for t in PSI0_LOG5[args.preset][1].split()]
    assert 2 * arb(TAU0) < B0ball, 'psi0 must have type tau0 <= B0/2'
else:
    t0, MEXP, XSW, data = PSI0_BAND[args.preset]
    TAU0 = rat(t0)
    coef = [rat(t) for t in data.split()]
    assert 2 * TAU0 <= B0q, 'psi0 must have type tau0 <= B0/2'      # exact rational comparison
P0 = Psi0(coef, TAU0, MEXP, XSW)
boxball = L.union(U)                                   # contains [L, U]
assert boxball.contains(L) and boxball.contains(U)
direct = P0(boxball)                                   # closed form on the ball
mv = P0(xm) + arb(0, up((w / 2 + xm.rad()) * P0.deriv_bound()))     # mean value theorem
psi_box = direct.intersection(mv)                      # both enclose psi0([L, U])
assert psi_box.is_finite() and lo(psi_box) >= 1, 'psi0 >= 1 on the box failed'
Phi1 = 2 * abs(psi_box) * P0.deriv_bound()
log('B: psi0 type tau0', TAU0, ' mexp', MEXP, ' coefficients', len(coef), ' degree', P0.deg,
    ' int|Gp| <=', P0.G1.str(6), ' int s|Gp| <=', P0.G1s.str(6))
log('B: psi0 on box in', psi_box.str(12), ' Phi1 <=', Phi1.str(5))
R2 = PAR['R2']; N2 = PAR['N2']
nodes2, a2, glfac2 = gl_data(N2, 1, B_ELL)
ax2 = up(a2)
SB = P0.strip_bound(B_ELL)
Qint = arb(0); Qerr = arb(0)
for s in range(R2):
    for (xk, wk) in nodes2:
        r = arb(s) + (xk + 1) / 2
        Qint += wk / 2 * W(r) * P0(r) ** 2 / (2 * pi)              # (1/4pi) * 2 * int_0^R2
    Qerr += glfac2 * rect_sup(fmpq(2 * s + 1, 2), ax2, by_u, arb(0), fmpq(1, 100)) * SB * SB
A6 = P0.tail_A(arb(R2))
OmR2 = Omega(arb(R2))
assert OmR2 > 0
Ctail = OmR2 + arb(fmpq(13, 10)) / R2 + c2    # |V(u)| <= Omega(R2) + log(u/R2) + 1.3/R2 + c2  (u >= R2)
kt = 2 * MEXP - 3
assert kt >= 1
tail = A6 ** 2 / (2 * pi) * (Ctail / (kt * arb(R2) ** kt) + 1 / (kt * kt * arb(R2) ** kt))
if MUT == 'notail':
    tail = arb(0)
Ppsi = p * PSIGN * P0.at_i(arb(1) / 2) ** 2
for v in (Qint, Qerr, tail, Ppsi):
    assert v.is_finite()
Qpsi = Ppsi + Qint + arb(0, up(Qerr + tail))
log('B: P(psi0)', Ppsi.str(12), ' integral', Qint.str(12), ' quad err', Qerr.str(3), ' tail', tail.str(3))
log('B: Q(psi0) in', Qpsi.str(10), ' (rectangle boxes %d)' % RECT[0])

# ================================================================= Part C
Qplus = smax(up(Qpsi), arb(0))
lhs = w * sq_mu0 * sq_mu1 * Qplus
rhs = 1 - w / 2 * Phi1
log('C: w sqrt(mu0 mu1) Q(psi0)^+ <=', up(lhs).str(6), '  1-(w/2)Phi1 >=', lo(rhs).str(12))
assert lhs < rhs, 'final inequality fails'
log('time: wall %.1f s, CPU %.1f s' % (time.time() - T0, time.process_time() - C0))
if MUT != 'none':
    log('CONTROL (mutation %s): every check passed, but the mutated statement is not the theorem; '
        'this is not a certificate' % MUT)
    sys.exit(3)
if LOG5:
    stmt = 'B <= log 5 (prime powers 2, 3, 4)'
else:
    stmt = 'B <= B0 = %s (prime powers %s)' % (B0s, ', '.join(str(n) for n, _ in lam))
log('CERTIFIED: every even entire H, real on R, admissible for (GW), with hat H supported in [-B, B], %s, '
    'H <= 0 on (0, oo) outside the box (%s, %s) and H(L) = H(U) = 0, has S(H) <= 0' % (stmt, box[0], box[1]))
