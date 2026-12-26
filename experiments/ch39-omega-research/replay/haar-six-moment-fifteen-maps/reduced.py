"""a reduction of the moment problem that does not use harmonic polynomials.

Every one of the nine maps is, on rays, h = u g u' with u, u' in {i, j, k}  (v g conj(v) = -v g v and
v g conj(v) w = -+ v g (v w)).  The map  s(x) = u x u'  sends the ten label rays to themselves: it swaps g and h and
permutes the eight old labels.  An address x conj(y) goes to u (x conj(y)) conj(u).  So a law may be averaged over
{1, s} x {1, transposition}; the average is again a law with total weight one that has the Haar sixth moments.
It is enough to test it against the sextic forms that are invariant under  q -> u q conj(u)  and  q -> conj(q).

For u = i these are spanned by the 30 monomials with m0 even, m1 even, m2 + m3 even.  The addresses fall into
   6 classes inside T  (1, i, j, k and two classes of (1 +- i +- j +- k)/2),
   8 classes  g conj(c),  c an old label,       1 class  g conj(h).
Let F_T be the space of invariant sextics that vanish on T; dim F_T = 24.  For F in F_T the moment equation is
   sum_c w_c F(g conj(c)) + w_0 F(g conj(h)) = int F dHaar .                                        (*)
Conversely a solution w of (*) extends to a full law, because weights on T are free.
Basis of F_T: F_0 with int F_0 = 1, and F_1..F_23 with int F_i = 0.  A law exists iff some w satisfies
F_i-rows w = 0 (i = 1..23) and F_0-row w != 0.
"""
from flint import fmpq, fmpq_mat, fmpz_mat, fmpz
from book_defs import EXP, HAAR, OLD, ONE, QI, QJ, QK, mul, conj, monomials, n2
from math import gcd

IDX = [k for k, m in enumerate(EXP) if m[0] % 2 == 0 and m[1] % 2 == 0 and (m[2] + m[3]) % 2 == 0]
assert len(IDX) == 30
EXP30 = [EXP[k] for k in IDX]
HAAR30 = [HAAR[k] for k in IDX]
T_REPS = [ONE, QI, QJ, QK, (1, 1, 1, 1), (1, 1, 1, -1)]      # one ray in each class of T


def inv_mono(q, one=1):
    """the 30 invariant monomials at q (these are invariant functions, no averaging is needed)"""
    m = monomials(q, one)
    return [m[k] for k in IDX]


def nullspace_basis():
    """rational basis of F_T with int F_0 = 1, int F_i = 0 (i > 0), integral coefficients for i > 0"""
    M = fmpq_mat(6, 30, [fmpq(int(x)) for q in T_REPS for x in inv_mono(q)])
    R, r = M.rref()
    assert r == 6
    piv = []
    for i in range(6):
        for j in range(30):
            if R[i, j] != 0:
                piv.append(j)
                break
    free = [j for j in range(30) if j not in piv]
    vec = []
    for f in free:
        v = [fmpq(0)] * 30
        v[f] = fmpq(1)
        for i, p in enumerate(piv):
            v[p] = -R[i, f]
        vec.append(v)
    integ = [sum((a * b for a, b in zip(v, HAAR30)), fmpq(0)) for v in vec]
    k0 = next(k for k, x in enumerate(integ) if x != 0)
    f0 = [x / integ[k0] for x in vec[k0]]
    out = [f0]
    for k, v in enumerate(vec):
        if k == k0:
            continue
        w = [x - integ[k] * y for x, y in zip(v, f0)]
        den = 1
        for x in w:
            den = den * int(x.q) // gcd(den, int(x.q))
        out.append([x * den for x in w])
    return out


BASIS = nullspace_basis()
assert len(BASIS) == 24
for _k, _v in enumerate(BASIS):
    assert sum((a * b for a, b in zip(_v, HAAR30)), fmpq(0)) == (1 if _k == 0 else 0)
    for _q in T_REPS:
        assert sum((a * int(b) for a, b in zip(_v, inv_mono(_q))), fmpq(0)) == 0
DEN0 = 1
for _x in BASIS[0]:
    DEN0 = DEN0 * int(_x.q) // gcd(DEN0, int(_x.q))
BASIS_INT = [[int(x * (DEN0 if k == 0 else 1)) for x in v] for k, v in enumerate(BASIS)]

TYPES = {'I': QI, 'II': QK}        # u' ; u = i in both cases.  I: v=i.  II: v=i, w=j


def partner(g, typ):
    return mul(mul(QI, g), TYPES[typ])


def mixed_addresses(g, typ):
    """eight g conj(c) with c = 2 u_alpha, then g conj(h)"""
    return [mul(g, conj(c)) for c in OLD] + [mul(g, conj(partner(g, typ)))]


def reduced_columns(g, typ, one=1):
    """list of 9 columns of length 24 (row 0 = DEN0 * F_0)"""
    out = []
    for q in mixed_addresses(g, typ):
        m = inv_mono(q, one)
        out.append([sum((c * x for c, x in zip(b, m) if c), 0 * one) for b in BASIS_INT])
    return out


def reduced_solvable(g, typ, want=False):
    cols = reduced_columns(g, typ)
    full = fmpz_mat(9, 24, [int(x) for c in cols for x in c])
    hom = fmpz_mat(9, 23, [int(x) for c in cols for x in c[1:]])
    r, rh = full.rank(), hom.rank()
    return (r > rh, r, rh) if want else r > rh


if __name__ == '__main__':
    import random
    from book_defs import solvable, full_system, MAPS, image, primitive, address_rays
    ok = True

    def check(name, cond):
        global ok
        ok &= bool(cond)
        print(('PASS ' if cond else 'FAIL ') + name)

    random.seed(184)

    def ray_eq(a, b):
        return primitive(a) == primitive(b)

    # the two representatives are v=i and (v,w)=(i,j)
    pts = [tuple(random.randint(-9, 9) for _ in range(4)) for _ in range(40)]
    pts = [q for q in pts if any(q)]
    check('type I  is h = i g conj(i)', all(ray_eq(partner(g, 'I'), image(g, ('i', None))) for g in pts))
    check('type II is h = i g conj(i) j', all(ray_eq(partner(g, 'II'), image(g, ('i', 'j'))) for g in pts))
    # each of the nine maps is h = u g u'
    pairs = {}
    U = {'i': QI, 'j': QJ, 'k': QK}
    for m in MAPS:
        hit = [(u, w) for u in U for w in U if all(ray_eq(image(g, m), mul(mul(U[u], g), U[w])) for g in pts)]
        check(f'map {m}: h = u g u\' with (u,u\') = {hit}', len(hit) == 1)
        pairs[m] = hit[0]
    check('the nine maps are exactly the nine pairs (u,u\')', len(set(pairs.values())) == 9)
    # conjugation by an octahedral element t carries every map to one of the two representatives and keeps the old
    # labels and the Haar moments
    O = [ONE, QI, QJ, QK] + OLD + [(1, 1, 0, 0), (1, -1, 0, 0), (1, 0, 1, 0), (1, 0, -1, 0), (1, 0, 0, 1),
         (1, 0, 0, -1), (0, 1, 1, 0), (0, 1, -1, 0), (0, 1, 0, 1), (0, 1, 0, -1), (0, 0, 1, 1), (0, 0, 1, -1)]
    olds = {primitive(x) for x in OLD}
    check('octahedral conjugations keep the old labels',
          all({primitive(mul(mul(t, x), conj(t))) for x in OLD} == olds for t in O))
    CONJ = {}
    for m in MAPS:
        typ = 'I' if m[1] is None else 'II'
        for t in O:
            if all(ray_eq(mul(mul(t, image(g, m)), conj(t)), partner(mul(mul(t, g), conj(t)), typ)) for g in pts):
                CONJ[m] = t
                break
        check(f'map {m}: conjugate by {CONJ.get(m)} to type {typ}', m in CONJ)
    # the reduction against the raw system: same verdict for many target vectors.
    # target = moment vector of an invariant measure on given rays; raw unknowns: 100 asymmetric addresses
    def raw_with_target(lab, target):
        cols = full_system(lab, True)
        A = fmpq_mat(len(cols), 84, [fmpq(int(x)) for c in cols for x in c])
        Ab = fmpq_mat(len(cols) + 1, 84, [fmpq(int(x)) for c in cols for x in c] + target)
        return A.rank() == Ab.rank()

    def red_with_target(g, typ, target30):
        cols = [inv_mono(q) for q in T_REPS + mixed_addresses(g, typ)]
        A = fmpq_mat(len(cols), 30, [fmpq(int(x)) for c in cols for x in c])
        Ab = fmpq_mat(len(cols) + 1, 30, [fmpq(int(x)) for c in cols for x in c] + target30)
        return A.rank() == Ab.rank()

    def orbit(q):
        c = [q, mul(mul(QI, q), conj(QI))]
        return c + [conj(x) for x in c]
    agree = True
    yes = no = 0
    for _ in range(60):
        g = tuple(random.randint(-3, 3) for _ in range(4))
        if not any(g):
            continue
        for typ in ('I', 'II'):
            lab = OLD + [g, partner(g, typ)]
            adr = address_rays(lab)
            for kind in range(3):
                tgt = [fmpq(0)] * 84
                rays = random.sample(adr, 2) if kind < 2 else [tuple(random.randint(1, 5) for _ in range(4))]
                if kind == 1:                                     # an address plus something on T: still solvable
                    rays.append((1, 1, 1, 1))
                for q in rays:
                    w = fmpq(random.randint(-5, 5) or 1)
                    for x in orbit(q):
                        nn = fmpq(1, int(n2(x))**3)
                        for r, z in enumerate(monomials(x)):
                            tgt[r] += w * nn * int(z)
                a = raw_with_target(lab, tgt)
                b = red_with_target(g, typ, [tgt[k] for k in IDX])
                agree &= a == b
                yes += a
                no += not a
    check(f'raw (100 unknowns, 84 equations) and reduced system give the same verdict: {yes} solvable, {no} not', agree and yes > 50 and no > 50)
    # and for the Haar target itself, on small rays: raw and reduced
    same = True
    cnt = 0
    for g in [(a, b, c, d) for a in range(0, 3) for b in range(-2, 3) for c in range(-2, 3) for d in range(-2, 3)]:
        if not any(g):
            continue
        for typ in ('I', 'II'):
            x, y = solvable(OLD + [g, partner(g, typ)]), reduced_solvable(g, typ)
            same &= x == y
            cnt += x
    check(f'Haar target, 0<=a<=2, |b|,|c|,|d|<=2: same verdict; solvable cases: {cnt}', same and cnt == 0)
    raise SystemExit(0 if ok else 1)
