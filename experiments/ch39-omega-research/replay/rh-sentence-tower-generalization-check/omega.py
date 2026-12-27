"""长度为 ω 的最自然的系统：ix ≡ true，≺ 是自然数的 <，kd 0 = 0，kd (n+1) = 1，pd (n+1) = n。条件 (N4) 也成立。
它用来检验层方程的写法：若对具体系统直接用自反性证明层方程，会展开定理的检查器在这个系统上拒绝；对变元陈述再代入则通过。"""
from eps0 import *
ixo = Def('ixo', lam(Nat, lambda _: tt)); lto = Def('lto', lamN(Nat, Nat, lambda q, p: isLt(cmpN(q, p))))
kdo = Def('kdo', lam(Nat, lambda p: natrec(lambda _: Nat, Z, lambda k, _: one, p))); pdo = Def('pdo', lam(Nat, lambda p: natrec(lambda _: Nat, Z, lambda k, _: k, p)))
RO = lam(Nat, lambda q: lam(Nat, lambda p: eq(lto(q, p), tt)))
O0a, O0b = rfl(tt), rfl(Z)
O1 = ThmN('O1', Nat, lambda p: C('Acc', 1)(Nat, RO, p), lambda p: accE(Nat, LN, lambda p: C('Acc', 1)(Nat, RO, p),
    lambda p, ih: accI(Nat, RO, p, lambda q, h: ih(q, ascribe(isLt1(cmpN(q, p), h), LN(q, p)))), p, accN(p)))
_t = lambda p: arr(eq(ixo(p), tt), eq(kdo(p), one), eq(lto(pdo(p), p), tt))
O2 = Thm('O2', pi(Nat, _t), lam(Nat, lambda p: natrec(_t, lamN(eq(ixo(Z), tt), eq(kdo(Z), one), lambda a, h: bot(succ_ne_zero(Z, sym(h)), eq(lto(pdo(Z), Z), tt))),
    lambda k, _: lamN(eq(ixo(su(k)), tt), eq(kdo(su(k)), one), lambda a, h: ascribe(cong(lambda x: isLt(x), cmpN_succ(k)), eq(lto(pdo(su(k)), su(k)), tt))), p)))
O3a, O3b, O3c = rfl(tt), rfl(one), rfl(Z)
