"""exhaustive test of the quartic lemma over finite fields.

The hand proof uses the real numbers in one place only: al^3 = -be^3 implies al = -be.  Every other step holds over any field of
characteristic > 5.  So it predicts: for a prime p = 2 (mod 3), p > 5, the complete quartic system (35 equations, 41 points of A_g, no
symmetry reduction) is inconsistent for EVERY ray g of P^3(F_p) with |g|^2 != 0.  For p = 1 (mod 3) it predicts nothing.
p = 5: the only step that divides by 5 is the last one of case 2 (9/2 + 27/4 = 45/4), which is about the 16 rays with one coordinate 0 and
the other three equal up to sign.  So for p = 5 the proof predicts that consistent rays, if any, are among these 16.  They are
exactly these 16: the census does find solutions of the very same system where the proof allows them.
All rays are enumerated.  Control: the same code with the partner e g ebar, e = i + j, in place of i g must find consistent rays, among
them the octahedral one g = 1 + i.
usage: python3 lemma_census.py p1 p2 ...     (default 5 11 17 23 29 41 47 and, without prediction, 7 13 19 31 37)
Exit code 0 iff the prediction holds and the control finds solutions."""
import sys
import time
import numpy as np
from book_defs import OLD, haar

T0 = time.time()
M4 = [(a, b, c, 4 - a - b - c) for a in range(5) for b in range(5 - a) for c in range(5 - a - b)]
H4 = [haar((m[0] + 2, *m[1:])) for m in M4]


def rays(p):
    r = np.arange(p)
    out = [np.array([[0, 0, 0, 1]])]
    out.append(np.column_stack([np.zeros((p, 2), int), np.ones(p, int), r]))
    a, b = (x.ravel() for x in np.meshgrid(r, r, indexing='ij'))
    out.append(np.column_stack([np.zeros(p * p, int), np.ones(p * p, int), a, b]))
    a, b, c = (x.ravel() for x in np.meshgrid(r, r, r, indexing='ij'))
    out.append(np.column_stack([np.ones(p**3, int), a, b, c]))
    g = np.concatenate(out).astype(np.int64)
    return g[(g * g).sum(axis=1) % p != 0]


def qm(p, q):
    a, b, c, d = np.moveaxis(p, -1, 0)
    e, f, g, h = np.moveaxis(q, -1, 0)
    return np.stack([a*e - b*f - c*g - d*h, a*f + b*e + c*h - d*g, a*g - b*h + c*e + d*f, a*h + b*g - c*f + d*e], -1)


CJ = np.array([1, -1, -1, -1])
U = np.array(OLD)
I = np.array([0, 1, 0, 0])
E = np.array([0, 1, 1, 0])


def consistent(g, partner, p, chunk=8000):
    inv = np.array([0] + [pow(x, -1, p) for x in range(1, p)], dtype=np.int32)
    h = np.array([int(x.p) * pow(int(x.q), -1, p) % p for x in H4], dtype=np.int32)
    out = np.zeros(len(g), dtype=bool)
    for s in range(0, len(g), chunk):
        x = g[s:s + chunk]
        y = partner(x) % p
        pts = [np.broadcast_to(np.concatenate([[[1, 0, 0, 0]], U]), (len(x), 9, 4))]
        for z in (x, y):
            a = qm(z[:, None, :], U[None])
            pts += [a, a * CJ]
        q = np.concatenate(pts, axis=1) % p                             # n x 41 x 4
        pw = np.ones(q.shape + (5,), dtype=np.int64)
        for k in range(1, 5):
            pw[..., k] = pw[..., k - 1] * q % p
        A = np.stack([pw[:, :, 0, m[0]] * pw[:, :, 1, m[1]] % p * (pw[:, :, 2, m[2]] * pw[:, :, 3, m[3]] % p) % p for m in M4], axis=-1).astype(np.int32)
        n = len(x)
        R = np.broadcast_to(h, (n, 35)).copy()
        used = np.zeros((n, 41), dtype=bool)
        ix = np.arange(n)
        for c in range(35):
            cand = (A[:, :, c] != 0) & ~used
            has = cand.any(axis=1)
            piv = cand.argmax(axis=1)
            row = A[ix, piv] * inv[A[ix, piv, c]][:, None] % p          # normalised pivot row (garbage where has is False)
            row[~has] = 0
            used[ix[has], piv[has]] = True
            f = np.where(used, 0, A[:, :, c])
            A = (A - f[:, :, None] * row[:, None, :]) % p
            R = (R - R[:, c][:, None] * row) % p
        out[s:s + chunk] = ~R.any(axis=1)
    return out


ok = True
PR = [int(x) for x in sys.argv[1:]] or [5, 11, 17, 23, 29, 41, 47, 7, 13, 19, 31, 37]
for p in PR:
    g = rays(p)
    hit = consistent(g, lambda x: qm(I, x), p)
    ctrl = consistent(g, lambda x: qm(qm(E, x), E * CJ), p) if p <= 23 else None
    line = f'p = {p:2d} = {p % 3} mod 3: {len(g):6d} rays, consistent {int(hit.sum()):5d}'
    if p == 5:
        sq = np.sort(g * g % p, axis=1)                                 # one square 0, the other three equal and not 0
        sixteen = (sq[:, 0] == 0) & (sq[:, 1] != 0) & (sq[:, 1] == sq[:, 2]) & (sq[:, 2] == sq[:, 3])
        good = int(sixteen.sum()) == 16 and np.array_equal(hit, sixteen)
        line += '   exactly the 16 rays (0, +-1, +-1, +-1) in any order: ' + ('PASS' if good else 'FAIL')
        ok &= good
    elif p % 3 == 2:
        good = not hit.any()
        line += '   predicted 0: ' + ('PASS' if good else 'FAIL')
        ok &= good
    else:
        line += '   no prediction'
    if ctrl is not None:
        w = np.flatnonzero((g == np.array([1, 1, 0, 0])).all(axis=1))[0]
        good = bool(ctrl[w])
        line += f';   control partner e g ebar: consistent {int(ctrl.sum())}, g = 1 + i among them: ' + ('PASS' if good else 'FAIL')
        ok &= good
    print(line, flush=True)
    print(f'   p = {p} done [{time.time()-T0:.0f}s]', file=sys.stderr, flush=True)
print('RESULT:', 'as stated' if ok else 'FAILED')
sys.exit(0 if ok else 1)
