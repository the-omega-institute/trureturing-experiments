"""The 11 rows of N_m as A-anti-invariant functionals of L_g(Z), common factors N removed (exact polynomials)."""
from nice import *
FM = {}
for al, nm in ((0, '2'), (1, '3'), (2, '4')):
    FM['d%s' % nm] = functional({rowS(al, 0, 0): 1, rowS(al, 1, 1): -1})
    FM['r%s' % nm] = functional({rowS(al, 0, 2): 1, rowS(al, 1, 2): 1})
FM['dm'] = functional({rowM(0, 0): 1, rowM(1, 1): 1})
FM['m22'] = functional({rowM(2, 2): 1})
FM['km'] = functional({rowM(0, 1): 1, rowM(1, 0): 1})
FM['rm1'] = functional({rowM(0, 2): 1, rowM(1, 2): -1})
FM['rm2'] = functional({rowM(2, 0): 1, rowM(2, 1): -1})
def check_minus(A):
    ok = True
    for v in FM.values():
        vA = [sum((v[r]*A[r, c] for r in range(27) if v[r]), fmpq(0)) for c in range(27)]
        ok &= vA == [fmpq(-x) for x in v]
    return ok and fmpq_mat([[fmpq(x) for x in v] for v in FM.values()]).rank() == 11
RM = {k: apply_fun(v)[:6] for k, v in FM.items()}
def redN(rw):
    rw = list(rw); k = 0
    while True:
        qs = []
        for e in rw:
            q_, r_ = divmod(e, N)
            if r_ != 0: return rw, k
            qs.append(q_)
        rw = qs; k += 1
def content(rw):
    import math
    g = 0
    for e in rw:
        if e != 0: g = math.gcd(g, int(e.content()))
    return g
def combM(*terms): return [sum((RM[k][c]*w for w, k in terms), ZERO) for c in range(6)]
if __name__ == '__main__':
    print('11 functionals anti-invariant and independent:', check_minus(st.Stratum(5).A))
    for k in FM:
        rw, j = redN(RM[k]); g = content(rw)
        print(k, 'N-power', j, 'content', g, 'degrees', sorted({int(e.total_degree()) for e in rw if e != 0}), 'terms', [len(e.to_dict()) if e != 0 else 0 for e in rw], 'factored:', ['0' if e == 0 else ' * '.join('(%s)%s' % (f if len(f.to_dict()) < 9 else '%dt' % len(f.to_dict()), '' if m == 1 else '^%d' % m) for f, m in e.factor()[1]) for e in rw][:6])
