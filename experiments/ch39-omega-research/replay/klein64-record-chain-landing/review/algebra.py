#!/usr/bin/env python3
"""algebra.py -- 自己乘开核对说明里的恒等式与代数不等式（sympy，精确）。

与 recheck.py 的阶段 A 不同：那里对 m=2..6 逐个核对；这里把槽 3 当作“通用的第 j 个对手”，
其余对手只通过 s = sum' u_k 与 t = sum' u_k^2 进入（独立变量，D 作用其上为零），
所以每条恒等式一次对任意槽数成立。

第二部分把情形 B 用到的每条不等式写成“各项都明显非负”的多项式，或给出差的显式分解。
末行 RESULT: as stated / RESULT: FAILED
"""
import sys
import sympy as sp

FAILS = []


def zero(name, expr):
    """expr 化为既约分式后分子是否恒为零"""
    num, _ = sp.fraction(sp.together(expr))
    ok = sp.expand(num) == 0
    print(('  [ok] ' if ok else '  [FAILED] ') + name, flush=True)
    if not ok:
        FAILS.append(name)


def pos(name, expr, *gens):
    """expr 展开后各系数是否都 >= 0（变量都取非负值时推出 expr >= 0）"""
    p = sp.Poly(sp.expand(expr), *gens)
    ok = all(c >= 0 for c in p.coeffs())
    print(('  [ok] ' if ok else '  [FAILED] ') + name + '：展开后 %d 项，系数全部非负' % len(p.coeffs()), flush=True)
    if not ok:
        FAILS.append(name)


q, u1, u2, uj, s, t = sp.symbols('q u1 u2 uj s t', positive=True)
e = 1 - q
U = u1 + u2 + uj + s                      # s：其余对手的权重和
S2 = u1**2 + u2**2 + uj**2 + t            # t：其余对手的权重平方和
Q = lambda x, tot=U: q * tot + e * x
R1, R2, Rj = u1 * Q(u1), u2 * Q(u2), uj * Q(uj)
Rrest = q * U * s + e * t                 # 其余对手的 sum u_k Q_k
D = R1 + R2 + Rj + Rrest
De, Si = u1 - u2, u1 + u2
T = q * U + e * Si                        # 齐次写法；U=1 时是说明里的 T
dd = lambda F: u1 * sp.diff(F, u1) - u2 * sp.diff(F, u2)    # 说明里的 D 算子

print('一、第 1 节的记号')
zero('D = sum u_j Q_j = q U^2 + eps sum u_j^2', D - (q * U**2 + e * S2))
for nm, x in (('1', u1), ('2', u2), ('j', uj)):
    zero('读到 %s 之后总和 = Q_%s/q' % (nm, nm), U + (1 / q - 1) * x - Q(x) / q)
zero('Q_1 - Q_2 = eps (u_1-u_2)', Q(u1) - Q(u2) - e * De)
zero('U - Q_1 = eps (U-u_1)，Q_1 - qU = eps u_1', (U - Q(u1) - e * (U - u1))**2 + (Q(u1) - q * U - e * u1)**2)
# 与书页的归一化写法比较：p_j = w_j Z_j / Zbar，w'_j = w_j/Z_j，w'_k = c^2 w_k/Z_j
w1, wj = u1 / U, uj / U
Z = lambda w: q + e * w
Zbar = sum(x / U * Z(x / U) for x in (u1, u2, uj)) + q * s / U + e * t / U**2
zero('书页的 p_1 = P_1', w1 * Z(w1) / Zbar - R1 / D)
zero('书页的 w_1\'（读到 1）= u^(1) 归一', w1 / Z(w1) - (u1 / q) / (U + (1 / q - 1) * u1))
zero('书页的 w_j\'（读到 1）= u^(1) 归一', q * wj / Z(w1) - uj / (U + (1 / q - 1) * u1))
zero('书页的 Zbar = c^2+(1-c^2) sum w_k^2', Zbar - (q + e * S2 / U**2))

print('二、(5)：g_j = D ln R_j')
g1 = 1 + (u1 - q * u2) / Q(u1)
g2 = -1 + (q * u1 - u2) / Q(u2)
gj = q * (u1 - u2) / Q(uj)
zero('g_1', dd(R1) - R1 * g1)
zero('g_2', dd(R2) - R2 * g2)
zero('g_j (j>=3)', dd(Rj) - Rj * gj)
zero('其余对手合计 D(sum R_k) = q (u_1-u_2) s', dd(Rrest) - q * De * s)
zero('D P_1 = P_1 (g_1 - gbar)', dd(R1 / D) - R1 / D * (g1 - dd(D) / D))
zero('D P_j = P_j (g_j - gbar)', dd(Rj / D) - Rj / D * (gj - dd(D) / D))
pos('Q_1 - (u_1+q u_2) >= 0', Q(u1) - u1 - q * u2, u1, u2, uj, s, q)
pos('Q_2 - (u_2+q u_1) >= 0', Q(u2) - u2 - q * u1, u1, u2, uj, s, q)
E = sp.symbols('E', positive=True)        # E 代表 eps=1-q，当作非负量
pos('Q_j - q(u_1+u_2) >= 0', sp.expand(q * (uj + s)) + E * uj, uj, s, q, E)
zero('  （上一条的展开式确是 Q_j - q(u_1+u_2)）', (q * (uj + s) + e * uj) - (Q(uj) - q * Si))
zero('D w_1 = w_1(1-w_1) + w_1 w_2', dd(u1 / U) - (u1 / U * (1 - u1 / U) + u1 * u2 / U**2))

print('三、(8)、(9)、T Q_3')
zero('u_1Q_1 - u_2Q_2 = Delta T', R1 - R2 - De * T)
zero('(8) R_1 g_1 + R_2 g_2 = Delta (T + Sigma)', R1 * g1 + R2 * g2 - De * (T + Si))
zero('(8) sum R_j g_j = D(D) = 2 Delta T', dd(D) - 2 * De * T)
zero('(8) j>=3 合计 q Delta (U - Sigma)', Rj * gj + q * De * s - q * De * (U - Si))
gbar = 2 * De * T / D
zero('(9) P_j (gbar - g_j) = (Delta/D) u_j (2 T Q_j/D - q)', Rj / D * (gbar - gj) - De / D * uj * (2 * T * Q(uj) / D - q))
zero('三个槽：T Q_3 = q U^2 + eps^2 u_3 Sigma', (T * Q(uj) - (q * U**2 + e**2 * uj * Si)).subs({s: 0, t: 0}))
zero('U^2 - D = eps (U^2 - sum u^2)', U**2 - D - e * (U**2 - S2))
zero('Sigma T - U (R_1+R_2) = 2 eps u_1u_2（U=1）', (Si * T - (R1 + R2) - 2 * e * u1 * u2).subs(s, 1 - u1 - u2 - uj))

print('四、情形 B 的代数（U = 1）')
one = {s: 1 - u1 - u2 - uj}
D1, T1 = sp.expand(D.subs(one)), sp.expand(T.subs(one))
# u^(1) = (u_1/q, u_2, ...)
UU = U + (1 / q - 1) * u1
D_after = q * UU**2 + e * (S2 + (1 / q**2 - 1) * u1**2)
P11 = (u1 / q) * (q * UU + e * u1 / q) / D_after
zero('D(u^(1)) = D + 2 eps u_1 + eps^2 (1+2q) u_1^2/q^2', D_after.subs(one) - (D1 + 2 * e * u1 + e**2 * (1 + 2 * q) * u1**2 / q**2))
br = (1 + q) * D1 - 2 * q**2 - e * (1 + 2 * q) * u1
lhs = (P11 - u1 / D).subs(one) * D_after.subs(one) * D1 * q**2
zero('(12) D q^2 D(u^(1)) (P_1(u^(1)) - u_1/D) = u_1 * eps u_1 [ ... ]', lhs - u1 * e * u1 * br)
de = sp.symbols('de', positive=True)      # D = 2T + de，de>0 就是 (10)
zero('(12) 的方括号 = 2q + eps u_1 + 2 eps(1+q) u_2 + (1+q) de，其中 D = 2T+de',
     ((1 + q) * (2 * T1 + de) - 2 * q**2 - e * (1 + 2 * q) * u1) - (2 * q + e * u1 + 2 * e * (1 + q) * u2 + (1 + q) * de))
# C 的下界里的求和恒等式
Dsym, r12 = sp.symbols('Dsym r12', positive=True)
Ts, Sg = sp.symbols('T Sigma', positive=True)
zero('A 的写法：(1/D)[Delta(T+Sigma) - gbar (R_1+R_2)] = (Delta/D)[T+Sigma-2T(R_1+R_2)/D]',
     (De * (Ts + Sg) - 2 * De * Ts / Dsym * r12) / Dsym - De / Dsym * (Ts + Sg - 2 * Ts * r12 / Dsym))
zero('2T Q_j/D - q = 2T eps u_j/D - q(1-2T/D)', 2 * Ts * (q + e * uj) / Dsym - q - (2 * Ts * e * uj / Dsym - q * (1 - 2 * Ts / Dsym)))
zero('最后：T+Sigma-Sigma T - T(1-Sigma) = Sigma', Ts + Sg - Sg * Ts - Ts * (1 - Sg) - Sg)
zero('引理 3 与 (12) 合成 (11)：q u_1/(eps u_j) * D/u_1 = q D/(eps u_j)', q * u1 / (e * uj) * Dsym / u1 - q * Dsym / (e * uj))

print('五、7.4 与 7.3')
V = sp.symbols('V', positive=True)
zero('7.4：q(u_1+V)+eps V = V+q u_1，q(u_1+V)+eps u_1 = u_1+qV', (q * (u1 + V) + e * V - V - q * u1)**2 + (q * (u1 + V) + e * u1 - u1 - q * V)**2)
zero('7.4：d/dV (V+q u_1)/(u_1+qV) = u_1(1-q^2)/(u_1+qV)^2', sp.diff((V + q * u1) / (u1 + q * V), V) - u1 * (1 - q**2) / (u1 + q * V)**2)

print('六、放大检查：故意写错的恒等式要被识破')
bad = 0
for nm, ex in (('(8) 右边 Sigma 系数改成 2', R1 * g1 + R2 * g2 - De * (T + 2 * Si)),
               ('(12) 方括号里 2q^2 改成 3q^2', lhs - u1 * e * u1 * (br - q**2)),
               ('(9) 的 q 改成 q^2', Rj / D * (gbar - gj) - De / D * uj * (2 * T * Q(uj) / D - q**2))):
    n, _ = sp.fraction(sp.together(ex))
    hit = sp.expand(n) != 0
    bad += not hit
    print(('  [ok] 识破：' if hit else '  [FAILED] 没有识破：') + nm)
if bad:
    FAILS.append('放大检查')
print('RESULT: FAILED' if FAILS else 'RESULT: as stated')
sys.exit(bool(FAILS))
