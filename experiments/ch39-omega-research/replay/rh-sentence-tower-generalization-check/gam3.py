"""第 2.7 节（续）：燃料足够时自反，类别、前驱、编码，(N0)–(N3)，以及四条输出性质。"""
from gam2 import *

def withk(M, goal, body):                        # 从 succ M ≤ k 得 k = succ k2，M ≤ k2；body(k2, M ≤ k2) : goal (succ k2)
    def go(k, h): return exE(h, goal(k), lambda d, e: tr(trans(sym(s_add(M, d)), e), goal, ascribe(body(add(M, d), leI(M, add(M, d), d, rfl(add(M, d)))), goal(su(add(M, d))))))
    return lamN(Nat, lambda k: LE(su(M), k), go)
def s3(a, b, r): return add(add(szg(a), szg(b)), szg(r))
def lea(a, b, r): return leI(szg(a), s3(a, b, r), add(szg(b), szg(r)), sym(assoc(szg(a), szg(b), szg(r))))
def leb(a, b, r): return leI(szg(b), s3(a, b, r), add(szg(a), szg(r)), trans(sym(assoc(szg(b), szg(a), szg(r))), cong(lambda x: add(x, szg(r)), comm(szg(b), szg(a)))))
def ler(a, b, r): return leI(szg(r), s3(a, b, r), add(szg(a), szg(b)), comm(szg(r), add(szg(a), szg(b))))
def same(k, a, b, n, m, r, s, ea, eb, en, er):   # cmpF (succ k) (v a b n r) (v a b m s)，两个首项相同
    i = lambda x, y: cmpF(k, x, y); P0 = Pg(a, b); h1 = trans(cong(lambda x: cPc(x, i(b, P0), i(b, b), i(P0, b)), ea), ascribe(eb, eq(cPc(ce, i(b, P0), i(b, b), i(P0, b)), ce)))
    if er is None: return trans(cong(lambda x: thn(x, thn(cmpN(n, m), i(r, s))), h1), cong(lambda x: thn(ce, thn(x, i(r, s))), en))      # cmpN n m = lt
    return thn2(cP(i, a, b, a, b), cmpN(n, m), i(r, s), h1, en, er)
RF = lambda a: pi(Nat, lambda k: arr(LE(szg(a), k), eq(cmpF(k, a, a), ce)))
grefl = ThmN('grefl', Gx, RF, lambda a: grec(RF, withk(Z, lambda k: eq(cmpF(k, Og, Og), ce), lambda k, _: rfl(ce)),
    lambda a, b, n, r, ha, hb, hr: withk(s3(a, b, r), lambda k: eq(cmpF(k, Vg(a, b, n, r), Vg(a, b, n, r)), ce), lambda k, l: (lambda S_: same(k, a, b, n, n, r, r,
        ha(k, le_trans(szg(a), S_, k, lea(a, b, r), l)), hb(k, le_trans(szg(b), S_, k, leb(a, b, r), l)), cmpN_refl(n), hr(k, le_trans(szg(r), S_, k, ler(a, b, r), l))))(s3(a, b, r))),
    lambda x: withk(Z, lambda k: eq(cmpF(k, Ag(x), Ag(x)), ce), lambda k, _: hX2(x)), a))
Rg = RELN('Rg', Gx, cmpG, png)

# --- 类别与前驱 ---
# 看最后一项。φ̄_0(o)·(n+1) 与 φ̄_0(a x)·(n+1) 是后继，前驱把这一项的一份换成 o 或 a x；其余末项是极限。类别 1 另要通过 gam4.py 里的核对。
kdG = Def('kdG', lam(Gx, lambda a: grec(lambda _: Nat, Z, lambda a, b, n, r, _1, _2, hr:
    gcase(lambda _: Nat, gcase(lambda _: Nat, gcase(lambda _: Nat, one_, lambda *_: two_, lambda _: one_, b), lambda *_: two_, lambda _: two_, a), lambda *_: hr, lambda _: two_, r), lambda _: two_, a)))
pdG = Def('pdG', lam(Gx, lambda a: grec(lambda _: Gx, Og, lambda a, b, n, r, _1, _2, hr:
    gcase(lambda _: Gx, gcase(lambda _: Gx, gcase(lambda _: Gx, natrec(lambda _: Gx, Og, lambda m, _: Vg(Og, Og, m, Og), n), lambda *_: Og, lambda x: natrec(lambda _: Gx, Ag(x), lambda m, _: Vg(Og, Ag(x), m, Ag(x)), n), b),
        lambda *_: Og, lambda _: Og, a), lambda *_: Vg(a, b, n, hr), lambda _: Og, r), lambda _: Og, a)))
