"""exact verification of the two global certificates cert_I.json and cert_II.json.

Claim.  Let h = v g conj(v) or h = v g conj(v) w (nine maps) or h = v g (three more).  For every real quaternion g != 0
no real law of total weight one on the ten labels has the Haar sixth moments.

A certificate is a sextic form F_g(q) = sum_m Phi_m(a,b,c,d) q^m with integer polynomials Phi_m of degree 2K.
Verified here as polynomial identities in a, b, c, d (integer coefficients, full expansion, no sampling):
  (1) F_g(x conj(y)) = 0 for all 100 addresses (x, y) of the ten labels, for each of the twelve maps;
  (2) int F_g dHaar = C |g|^(2K-6) (|g|^6 - perm(|g|^2 R_g)),  C a positive integer;
  (3) 1 - perm(R_g)^2 = 15 sum_i (R_i0 R_i1 R_i2)^2 + sum_i (A_i)^2, so |perm(R_g)| <= 1, and perm(R_g) = 1 forces all
      squares to vanish, i.e. prod_j (sum_i R_ij x_i) = x0 x1 x2, so R_g is a signed permutation matrix with product of
      signs +1, hence g is one of the twelve Hurwitz rays T;
  (4) for g in T all addresses lie in T, and the sextic form |q|^6 - perm(|q|^2 R_q) vanishes on T and has integral 1.
A law p would give  0 = sum p(x,y) F_g(x conj(y)) / |x conj(y)|^6 = int F_g > 0 for g outside T, and 0 = 1 for g in T.

Uses only the definitions in book_defs.py (labels, addresses, monomials, Haar moments) and the certificate files.
Controls at the end must FAIL to verify.  Exit code 0 iff everything is as stated.
"""
import json
import sys
import time
from flint import fmpz_mpoly_ctx, Ordering, fmpq, fmpz
from book_defs import EXP, HAAR, OLD, MAPS, ONE, QI, QJ, QK, UNIT, mul, conj, n2, image, address_rays, primitive

T0 = time.time()
CTX = fmpz_mpoly_ctx.get(('a', 'b', 'c', 'd'), Ordering.lex)
G = CTX.gens()
ZERO, UNITP = CTX.constant(0), CTX.constant(1)
OK = True


def check(name, cond):
    global OK
    OK &= bool(cond)
    print(('PASS ' if cond else 'FAIL ') + name, flush=True)


def rotN(g):
    """|g|^2 R_g: columns g i conj(g), g j conj(g), g k conj(g)"""
    cols = [mul(mul(g, u), conj(g))[1:] for u in (QI, QJ, QK)]
    return [[cols[p][i] for p in range(3)] for i in range(3)]


def perm3(M):
    return (M[0][0]*M[1][1]*M[2][2] + M[0][0]*M[1][2]*M[2][1] + M[0][1]*M[1][0]*M[2][2] + M[0][1]*M[1][2]*M[2][0]
            + M[0][2]*M[1][0]*M[2][1] + M[0][2]*M[1][1]*M[2][0])


def load(typ):
    d = json.load(open(f'cert_{typ}.json'))
    phi = {}
    for e in d['phi']:
        phi[tuple(e['m'])] = [(int(t[0]), tuple(t[1:])) for t in e['terms']]
    return d['K'], phi


def polys(phi, sub=G):
    """the polynomials Phi_m evaluated at the quaternion sub (tuple of four polynomials or integers)"""
    top = max(max(e) for l in phi.values() for _, e in l)
    pw = []
    for x in sub:
        l = [UNITP]
        for _ in range(top):
            l.append(l[-1] * x)
        pw.append(l)
    if sub is G:
        return {m: CTX.from_dict({e: c for c, e in l}) for m, l in phi.items()}
    out = {}
    for m, l in phi.items():
        z = ZERO
        # Horner-free but grouped: linear substitution by the powers of the four forms
        for c, e in l:
            z += pw[0][e[0]] * pw[1][e[1]] * (pw[2][e[2]] * pw[3][e[3]]) * c
        out[m] = z
    return out


def form_at(Ph, q):
    """F at the quaternion q (entries polynomials in a,b,c,d or integers)"""
    pw = []
    for x in q:
        l = [UNITP]
        for _ in range(6):
            l.append(l[-1] * x)
        pw.append(l)
    z = ZERO
    for m, p in Ph.items():
        z += p * (pw[0][m[0]] * pw[1][m[1]] * (pw[2][m[2]] * pw[3][m[3]]))
    return z


def transported(Ph_t, t):
    """form q -> F(t q conj(t)) as a dict over all 84 monomials"""
    c4 = fmpz_mpoly_ctx.get(('w', 'x', 'y', 'z'), Ordering.lex)
    q = c4.gens()
    r = mul(mul(t, q), conj(t))
    pw = []
    for x in r:
        l = [c4.constant(1)]
        for _ in range(6):
            l.append(l[-1] * x)
        pw.append(l)
    out = {}
    for m, p in Ph_t.items():
        e = pw[0][m[0]] * pw[1][m[1]] * pw[2][m[2]] * pw[3][m[3]]
        for mon, c in zip(e.monoms(), e.coeffs()):
            k = tuple(int(z) for z in mon)
            out[k] = out.get(k, ZERO) + p * int(c)
    return {k: v for k, v in out.items() if v != 0}


HM = dict(zip(EXP, HAAR))


def integral(Ph):
    """integral of the form over the unit sphere, times 960*16 (integral)"""
    z = ZERO
    for m, p in Ph.items():
        z += p * int(HM[m] * 960 * 16)
    return z


SCALE = 960 * 16
assert all((h * SCALE).q == 1 for h in HAAR)

# conjugating octahedral elements: t h conj(t) = partner(t g conj(t)) up to sign
REP = {'I': ('i', None), 'II': ('i', 'j')}


def find_t(m):
    typ = 'I' if m[1] is None else 'II'
    cand = [ONE, (1, 1, 0, 0), (1, 0, 1, 0), (1, 0, 0, 1), (1, 1, 1, 1), (1, 1, 1, -1), (1, 1, -1, 1), (1, -1, 1, 1),
            (0, 1, 1, 0), (0, 1, 0, 1), (0, 0, 1, 1)]
    for t in cand:
        l = mul(mul(t, image(G, m)), conj(t))
        r = image(mul(mul(t, G), conj(t)), REP[typ])
        k = n2(t)
        # compare t h conj(t) with the partner of t g conj(t), up to sign
        if all(x == y for x, y in zip(l, r)) or all(x == -y for x, y in zip(l, r)):
            return typ, t
    raise SystemExit('no conjugating element')


def all_addresses_zero(F, h, stop=False):
    lab = [tuple(x * UNITP for x in o) for o in OLD] + [G, h]
    bad = []
    for i, x in enumerate(lab):
        for j, y in enumerate(lab):
            if form_at(F, mul(x, conj(y))) != 0:
                bad.append((i, j))
                if stop:
                    return bad
    return bad


N = n2(G)
permG = perm3(rotN(G))
cert = {t: load(t) for t in ('I', 'II')}


def main():
    for typ, (K, phi) in cert.items():
        P0 = polys(phi)
        check(f'type {typ}: {len(phi)} polynomials, homogeneous of degree {2*K}, {sum(len(l) for l in phi.values())} terms, '
              f'largest coefficient has {len(str(max(abs(c) for l in phi.values() for c, _ in l)))} digits',
              all(sum(e) == 2 * K for l in phi.values() for _, e in l) and all(sum(m) == 6 for m in phi))
    CONST = {}
    STORE = {}
    for m in MAPS:
        typ, t = find_t(m)
        K, phi = cert[typ]
        tg = mul(mul(t, G), conj(t))
        F = transported(polys(phi, tg) if t != ONE else polys(phi), t)
        h = image(G, m)
        STORE[m] = (F, h, typ, K)
        name = f'h = {m[0]} g {m[0]}^-1' + (f' {m[1]}' if m[1] else '')
        check(f'map {name} (type {typ}, conjugated by {t}): F_g = 0 on all 100 addresses, as polynomials in a,b,c,d',
              not all_addresses_zero(F, h))
        I = integral(F)
        target = N**(K - 3) * (N**3 - permG)
        q, r = divmod(I, target)
        C = int(q.leading_coefficient()) if q != 0 and q.is_constant() else 0
        check(f'map {name}: int F_g = ({C}/{SCALE}) |g|^{2*K-6} (|g|^6 - perm(|g|^2 R_g)), constant positive', r == 0 and C > 0)

    # the three maps h = v g are covered by the same certificates
    for v in 'ijk':
        F, _, typ, _ = STORE[(v, None)]
        check(f'map h = {v} g (certificate of {v} g {v}^-1): F_g = 0 on all 100 addresses, as polynomials in a,b,c,d',
              not all_addresses_zero(F, mul(UNIT[v], G)))

    # (3) the sum of squares
    r = rotN(G)
    A = []
    for i in range(3):
        i1, i2 = (i + 1) % 3, (i + 2) % 3
        # coefficient of x_i x_i1^2 minus coefficient of x_i x_i2^2 in prod_j (sum_i r_ij x_i)
        c1 = r[i][0]*r[i1][1]*r[i1][2] + r[i1][0]*r[i][1]*r[i1][2] + r[i1][0]*r[i1][1]*r[i][2]
        c2 = r[i][0]*r[i2][1]*r[i2][2] + r[i2][0]*r[i][1]*r[i2][2] + r[i2][0]*r[i2][1]*r[i][2]
        A.append(c1 - c2)
    rp = [r[i][0]*r[i][1]*r[i][2] for i in range(3)]
    check('|g|^12 - perm(|g|^2 R_g)^2 = 15 sum (row products)^2 + sum A_i^2, as polynomials',
          N**6 - permG**2 == 15 * (rp[0]**2 + rp[1]**2 + rp[2]**2) + A[0]**2 + A[1]**2 + A[2]**2)

    # (4) g in T
    T = address_rays(OLD)
    c4 = {m: 0 for m in EXP}
    PT = N**3 - permG                                      # as a sextic form in the coordinates of q
    FT = {tuple(int(z) for z in mo): int(c) for mo, c in zip(PT.monoms(), PT.coeffs())}


    def val(form, q):
        return sum(c * q[0]**m[0] * q[1]**m[1] * q[2]**m[2] * q[3]**m[3] for m, c in form.items())


    check('g in T: the twelve rays of T are closed under x conj(y)',
          len(T) == 12 and set(address_rays(T)) == set(T))
    check('|q|^6 - perm(|q|^2 R_q) vanishes on T and has integral 1',
          all(val(FT, q) == 0 for q in T) and sum((HM[m] * c for m, c in FT.items()), fmpq(0)) == 1)

    # controls: each of these must fail to verify
    print('controls (each must be refused):')
    m = ('i', 'j')
    F, h, typ, K = STORE[m]
    F2 = dict(F)
    k0 = sorted(F2)[3]
    F2[k0] = F2[k0] + G[0]**(2 * K)
    check('control: one coefficient changed -> an address is nonzero', all_addresses_zero(F2, h, True) != [])
    check('control: certificate of type II used for the type I partner', all_addresses_zero(F, image(G, ('i', None)), True) != [])
    F1, h1, _, _ = STORE[('i', None)]
    check('control: certificate of type I used for the type II partner', all_addresses_zero(F1, image(G, ('i', 'j')), True) != [])
    check('control: certificate of type I used for h = g j', all_addresses_zero(F1, mul(G, QJ), True) != [])
    # the octahedral pair g = 1+i, h = 1+j carries a law; so any form with nonzero integral must be nonzero on some address
    for mm in MAPS:
        F, h, typ, K = STORE[mm]
        g0 = (1, 1, 0, 0)
        num = {k: int(p(*g0)) for k, p in F.items()}
        lab = OLD + [g0, (1, 0, 1, 0)]
        integ = sum((HM[k] * c for k, c in num.items()), fmpq(0))
        nz = [(x, y) for x in lab for y in lab if val(num, mul(x, conj(y))) != 0]
        if not (integ > 0 and nz):
            check(f'control: octahedral pair against the certificate of {mm}', False)
            break
    else:
        check('control: at the octahedral pair (1+i, 1+j) every certificate has positive integral and is nonzero on some address', True)
    print('RESULT:', 'as stated' if OK else 'FAILED')
    return 0 if OK else 1


if __name__ == '__main__':
    sys.exit(main())
