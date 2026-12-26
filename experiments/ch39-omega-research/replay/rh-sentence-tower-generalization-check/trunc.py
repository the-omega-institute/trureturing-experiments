"""第 1.1 节：层记号系统在 p₀ 处的截段仍是层记号系统。条件：0 ≺ p₀，1 ≺ p₀。"""
import tower as W
from eps0 import band, b1, b2, b3, bnd, accI, accE
from lib import *
ix, lt, kd, pd, N1, N2 = W.ix, W.lt, W.kd, W.pd, W.N1, W.N2
p0 = assume('p0', Nat); H0 = assume('H0', eq(lt(Z, p0), tt)); H1 = assume('H1', eq(lt(one, p0), tt))
ix2 = Def('ix2', lam(Nat, lambda p: band(ix(p), lt(p, p0)))); lt2 = Def('lt2', lamN(Nat, Nat, lambda q, p: band(lt(q, p), lt(p, p0))))
M0a = Thm('M0a', eq(ix2(Z), tt), b3(ix(Z), lt(Z, p0), W.N0a, H0))
M3a = Thm('M3a', eq(ix2(one), tt), b3(ix(one), lt(one, p0), W.N3a, H1))
R2 = lam(Nat, lambda q: lam(Nat, lambda p: eq(lt2(q, p), tt)))
M1 = ThmN('M1', Nat, lambda p: C('Acc', 1)(Nat, R2, p), lambda p: accE(Nat, W.Rn, lambda p: C('Acc', 1)(Nat, R2, p),
    lambda p, ih: accI(Nat, R2, p, lambda q, h: ih(q, b1(lt(q, p), lt(p, p0), ascribe(h, eq(lt2(q, p), tt))))), p, N1(p)))
M2 = ThmN('M2', Nat, lambda p: eq(ix2(p), tt), lambda p, h: eq(kd(p), one), lambda p, h, k: eq(lt2(pd(p), p), tt), lambda p, h, k:
    (lambda h: b3(lt(pd(p), p), lt(p, p0), N2(p, b1(ix(p), lt(p, p0), h), k), b2(ix(p), lt(p, p0), h)))(ascribe(h, eq(ix2(p), tt))))
