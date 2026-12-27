"""故意改错的对照：在临时副本里改动一处，相应的核对必须失败。用法：python3 mutate.py [proofs] [kernel] [text]，不带参数时三组都做。
proofs：陈述或证明改错，类型检查必须拒绝。kernel：检查器放宽一处，自测必须报告失败。text：公理的代码改得与正文不同，陈述核对必须报告不符。"""
import os, shutil, subprocess, sys, tempfile
here = os.path.dirname(os.path.abspath(__file__))
PROOFS = [   # (文件, 目标, 原文, 改成, 说明)：陈述或证明改错一处，run.py <目标> 必须以 kernel.Err 失败
 ('reduce.py', 'abstract', "Iff(mem(natD(k), setD(P_)), P_(k)), lambda P_, k: iffI(mem(natD(k)", "Iff(mem(natD(su(k)), setD(P_)), P_(k)), lambda P_, k: iffI(mem(natD(k)", 'P_mem 的陈述移一位'),
 ('axioms.py', 'abstract', "lambda n, s, h, m, s2, h2: eqv(succD(n), succD(m)), lambda n, s, h, m, s2, h2, e:", "lambda n, s, h, m, s2, h2: eqv(succD(n), m), lambda n, s, h, m, s2, h2, e:", '(T2b) 前提改错'),
 ('axioms.py', 'abstract', "def T4cH(l, x, k, x2, k2): return all_and(Lim(l), natP(l), Lv(x, k), prec(k, l), Lv(x2, k2), prec(k2, l),", "def T4cH(l, x, k, x2, k2): return all_and(Lim(l), natP(l), Lv(x, k), prec(l, k), Lv(x2, k2), prec(k2, l),", '(T4c) 的序写反'),
 ('axioms.py', 'abstract', "c = lambda a: And(eq(f1(a), pd(p)), And(SD(a), G(a)))", "c = lambda a: And(eq(f1(a), p), And(SD(a), G(a)))", 'compD_mem 的层写错'),
 ('tower.py', 'abstract', "cong(lambda s: powL(s), trans(ext_pos(p, LAY(p), pd(p), N2(p, pr1(h), pr2(h)))", "cong(lambda s: powL(s), trans(ext_pos(p, LAY(p), p, N2(p, pr1(h), pr2(h)))", '(U1) 用错前驱'),
 ('tower.py', 'abstract', "J2 = Thm('J2', jq(lambda p, hp, q, hq, v: Iff(cS(Ly(p), inj(p, hp, q, hq, v)), cS(Ly(q), v)))", "J2 = Thm('J2', jq(lambda p, hp, q, hq, v: Iff(cS(Ly(p), inj(p, hp, q, hq, v)), T))", '(J2) 结论改弱成 True'),
 ('atoms.py', 'abstract', "arr(SD(a), SD(b), nn(mem(a, b)), mem(a, b)))),", "arr(SD(a), nn(mem(a, b)), mem(a, b)))),", 'mem 稳定去掉 SD b'),
 ('layers.py', 'abstract', "lam(cC(A), lambda x: lam(cS(A, x), lambda sx: iff_symm(h(x, sx))))", "lam(cC(A), lambda x: lam(cS(A, x), lambda sx: h(x, sx)))", '幂的对称性不翻转'),
 ('eps0.py', 'eps0', "lambda k: IHn(n1, ascribe(k, LN(n1, n)), r1, ny2)", "lambda k: IHn(n, ascribe(k, LN(n1, n)), r1, ny2)", 'A1 的归纳假设用错系数'),
 ('eps0b.py', 'eps0', "natrec(lambda _: Cn, O, lambda m, _: W(O, m, O), n)", "natrec(lambda _: Cn, O, lambda m, _: W(O, su(m), O), n)", '前驱的系数错一'),
 ('epsx2.py', 'closure', "xcase(lambda _: Cx, Ax(x), lambda e2, n2, r2: Wx(Ax(x), Z, Wx(e2, n2, r2))", "xcase(lambda _: Cx, Wx(Ax(x), Z, Ox), lambda e2, n2, r2: Wx(Ax(x), Z, Wx(e2, n2, r2))", '前驱不归并 w (a x) 0 o'),
 ('gam.py', 'gamma', "cprec(lambda _: Cp, f1x(u), v, f2x(w), x)))      # 看", "cprec(lambda _: Cp, cl, v, f2x(w), x)))      # 看", 'Veblen 记号：a < c 时不再比较 b'),
 ('gam.py', 'gamma', "band(ha, band(hb, band(hr, hdg(r, a, b))))", "band(ha, band(hb, band(hr, tt)))", 'Veblen 记号：去掉降序条件'),
 ('trunc.py', 'trunc', "M2 = ThmN('M2', Nat, lambda p: eq(ix2(p), tt)", "M2 = ThmN('M2', Nat, lambda p: eq(ix(p), tt)", '截段 (N2) 的前提改弱'),
 ('jrec.py', 'jrec', "cncase(lambda _: Cn, W(O, su(n), O)", "cncase(lambda _: Cn, W(O, n, O)", '后继记号不加一'),
 ('trees2.py', 'trees', "return EQi(b, a, k, tE(A, w, vy, x, sE(A, vy, w, e3)", "return EQi(b, a, k, tE(A, w, vy, x, e3", 'eqv 对称的证明少一次翻转'),
 ('trees.py', 'trees', "def powmap(A, B, back): return lamN(arr(cC(A), Prop), cC(B), lambda X, y: And(cS(B, y), X(back(y))))", "def powmap(A, B, back): return lamN(arr(cC(A), Prop), cC(B), lambda X, y: X(back(y)))", '搬运不限制到 S'),
 ('vsets.py', 'sets', "add_ind('V', 0, 0, lambda: Type1,", "add_ind('V', 0, 0, lambda: Type,", 'V 放在 Type 中'),
 ('vsets3.py', 'sets', "def PREC(x): return lam(Vt, lambda q: eqV(fhat2(ltN, q, x), oneV))", "def PREC(x): return lam(Vt, lambda q: eqV(fhat2(ltN, x, q), oneV))", '(Z7) 的序写反'),
 ('vsets2.py', 'sets', "lambda f, m: eqV(fhat(f, num(m)), num(f(m)))", "lambda f, m: eqV(fhat(f, num(m)), num(m))", '(Z6) 的值写错'),
 ('logic2.py', 'logic', ["arr(p(Fimp(shft(b), a)), p(Fimp(b, Fall(a))))", "lambda a, b: Pf(ax, Fimp(shft(b), a)), lambda a, b, x: SOUND(Fimp(shft(b), a)),"], ["arr(p(Fimp(b, a)), p(Fimp(b, Fall(a))))", "lambda a, b: Pf(ax, Fimp(b, a)), lambda a, b, x: SOUND(Fimp(b, a)),"], '(G∀) 去掉变元条件'),
 ('logic2.py', 'logic', ["p(Fimp(fsb(a, inst1(t)), Fex(a)))", "w(Fimp(fsb(a, inst1(t)), Fex(a)), lambda r, o: lam(s(fsb(a, inst1(t)), r)"], ["p(Fimp(a, Fex(a)))", "w(Fimp(a, Fex(a)), lambda r, o: lam(s(a, r)"], '(Q2) 不作代入'),
 ('logic.py', 'logic', "tv(Z), lambda k, _: tsb(shf, s(k)), n)", "tv(Z), lambda k, _: s(k), n)", '过量词的代入不加移位'),
 ('logic3.py', 'logic', "natrec(lambda _: Tm, v(2), lambda m, __: tv(su(su(su(m)))), k)", "natrec(lambda _: Tm, v(1), lambda m, __: tv(su(su(su(m)))), k)", '(T5) 让 X 出现在 φ 中'),
 ('logic3.py', 'logic', "'T4b': (fA(2, Fimp(Fand(fLim(v(1)), Flv(v(0), v(1))), fEn(Fex(fcj(fpr(v(1), v(3))", "'T4b': (fA(2, Fimp(Fand(fLim(v(1)), Flv(v(0), v(1))), fEn(Fex(fcj(fpr(v(3), v(1))", '(T4b) 公式里的序写反'),
 ('axioms.py', 'logic', "addN(mulN(addN(a, b), addN(a, b)), a)))", "mulN(addN(a, b), addN(a, b))))", '配对函数不是单射'),
 ('rpsi.py', 'logic', "pw = Def('r_pw', lamN(Nat, Nat, lambda a, k: natrec(lambda _: Nat, one, lambda k, i: mu(i, a), k)))", "pw = Def('r_pw', lamN(Nat, Nat, lambda a, k: natrec(lambda _: Nat, one, lambda k, i: mu(i, su(a)), k)))", 'Rψ 的幂与公式不同'),
 ('phi.py', 'logic', "le_(A, A.times(A.S(w), A.S(w)), A.S(u)), u, w)", "le_(A, A.times(w, A.S(w)), A.S(u)), u, w)", 'Φ 的平方根条件写错'),
 ('phi.py', 'logic', "cm_(A, m, l), le_(A, A.times(f, l), r))", "cm_(A, m, l), le_(A, r, A.times(f, l)))", 'Φ 的不等号写反'),
 ('phi2.py', 'logic', "natrec(lambda m: it(Rpsi(m)), rfl(tt)", "natrec(lambda m: it(core(m)), rfl(tt)", '末步的谓词换掉'),
 ('zsyn3.py', 'ztax', "lambda c, d, a, ih: tt if c[0] == 'y' else ff, s)))", "lambda c, d, a, ih: tt, s)))", '(Q1) 允许代入公式'),
 ('zsyn3.py', 'ztax', "natrec(lambda _: Sy, yv(Z), lambda k, _: ren(SUCC, s(k)), n)", "natrec(lambda _: Sy, yv(Z), lambda k, _: s(k), n)", '类项过量词的代入不加移位'),
 ('zsyn3.py', 'ztax', "natrec(lambda _: Nat, Z, lambda k, _: su(r(k)), n)", "natrec(lambda _: Nat, Z, lambda k, _: r(k), n)", '类项过量词的改名不加移位'),
 ('zcalc.py', 'ztax', ["arr(p(zi(shY(b), a)), p(zi(b, zq(a))))", "lambda a, b: PfZ(ax, zi(shY(b), a)), lambda a, b, x: SND(zi(shY(b), a)),"], ["arr(p(zi(b, a)), p(zi(b, zq(a))))", "lambda a, b: PfZ(ax, zi(b, a)), lambda a, b, x: SND(zi(b, a)),"], 'ZT 的 (G∀) 去掉变元条件'),
 ('zax.py', 'ztax', "Rn1('rz2', one, 2)", "Rn1('rz2', Z, 2)", '(Z2) 分离写成 φ(s)'),
 ('zax.py', 'ztax', "ze(y2(ltN, w_(0), w_(1)), z1)", "ze(y2(ltN, w_(1), w_(0)), z1)", '(Z7) 公式里的序写反'),
 ('zax.py', 'ztax', "lambda t: yi(w_(0), yr(ren(r24, t), w_(0)))", "lambda t: yi(w_(0), yr(ren(r24, t), w_(1)))", '(Z5) 递归到自身'),
 ('zmain.py', 'zt', "yo if a[2] == Ast.zero else yw(yo)", "yo", 'Φ^set 的集合量词限制到 ω'),
 ('gam4.py', 'gamma', "kf(ltg(pdg(n), n), kdG(dcG(n)))", "kdG(dcG(n))", 'Veblen 记号：类别里去掉“前驱在它之前”的检查'),
 ('tower.py', 'abstract', "eq(layA(p, h), step(p, LAYg(wf, p))))), lam(WFT", "eq(layA(p, h), step(su(p), LAYg(wf, su(p)))))), lam(WFT", '层方程的层号错一'),
 ('omega.py', 'omega', "natrec(lambda _: Nat, Z, lambda k, _: k, p)", "natrec(lambda _: Nat, Z, lambda k, _: su(k), p)", 'ω 系统：前驱取成自己'),
]
KERNEL = [   # (原文, 改成, 说明)：检查器 kernel.py 放宽一处，selftest.py 必须报告失败
 ("if v != 0 and not large(*lv): raise", "if False: raise", '不查消去范围'),
 ("if len(ctors) != 1: return not ctors", "if len(ctors) != 1: return True", '有两个构造子的命题也可大消去'),
 ("return all(sortof(x.b) == 0 or any(u is x for u in ra[np:]) for x in xs)", "return True", '带数据字段的命题也可大消去'),
 ("if s.a > 0 and sortof(x.b) > s.a: raise", "if False: raise", '不查字段的宇宙'),
 ("if any(occurs(y.b) for y in ra2[0]) or any(occurs(u) for u in ra2[1]): raise", "if False: raise", '递归字段的自变量里允许出现自己'),
 ("elif occurs(x.b): raise", "elif False: raise", '非递归字段里允许出现自己'),
 ("if any(u is not v for u, v in zip(ra2[1][:np], ps)): raise", "if False: raise", '参数可以在递归字段里改变'),
 ("if type(n) is not int or n < 0: raise", "if type(n) is not int: raise", '允许负层级'),
 ("    if name in ENV: raise Err('duplicate ' + name)\n    if ty.lb or ty.mf", "    if ty.lb or ty.mf", 'assume 可以覆盖已有的名字'),
 ("        if 'ind' in e: ensure(e['ind'], c.b[1:] if 'rec' in e else c.b)      # 先核对，通过之后才记下类型\n", "", '带层级的归纳类型，实例使用前不核对'),
 ("    except BaseException:                        # 撤销登记；之后同名声明从头核对\n        for x in own: del ENV[x]\n", "    except BaseException:\n", '没有通过核对的归纳类型不撤销登记'),
 ("if other.mf >= x.a and abst(other, x) is not other:", "if False:", '打开绑定子时不换新变元'),
 ("if is_prop(ta) and defeq(ta, infer(b)):", "if defeq(ta, infer(b)):", '证明无关性用到命题以外'),
 ("if is_prop(ta) and defeq(ta, infer(b)):", "if is_prop(ta) and is_prop(infer(b)):", '不同命题的证明也相同'),
 ("r = S(0 if s2 == 0 else max(s1, s2))", "r = S(s2)", 'Π 的宇宙只看值域'),
 ("if not defeq(at, ft.a):", "if False:", '不查自变量的类型'),
 ("if not defeq(vt, ty): raise", "if False: raise", '不查定义的类型'),
 ("if thm and not is_prop(ty): raise", "if False: raise", '定理可以不是命题'),
 ("if ty.lb or val.lb or ty.mf or val.mf: raise", "if ty.lb or val.lb: raise", '定义里允许自由变元'),
 ("if occurs(c, lv): raise", "if False: raise", '在自己的声明里可以换层级'),
 ("if not 0 <= np <= len(ix): raise", "if False: raise", '参数个数可以多于类型的自变量个数'),
 (["if lv not in nix: nix[lv] = len(", "return nix[lv]"], ["if not nix: nix[0] = len(", "return nix[0]"], '指标个数只按第一次用到的层级计算'),
 ("if late(c, name): raise", "if False: raise", '构造子可以提到更晚登记的类型'),
]
TEXT = [     # (文件, 原文, 改成, 说明)：公理的代码与正文不同而证明仍然通过，statements.py 必须报告不符
 ('logic3.py', "N2_ = t1(SUC, N1_)", "N2_ = tc(nl(2))", '公理里的 2 用数字常元'),
 ('logic3.py', "N1_ = t1(SUC, tc(Z))", "N1_ = tc(nl(1))", '公理里的 1 用数字常元'),
]
def attempt(files, cmd):                         # 在临时副本里改动并运行，返回 (原文是否恰好出现一次, 标准输出, 标准错误)
    with tempfile.TemporaryDirectory() as d:
        for x in os.listdir(here):
            if x.endswith('.py'): shutil.copy(os.path.join(here, x), d)
        for f, a, b in files:
            p = os.path.join(d, f); s = open(p, encoding='utf-8').read()
            for x, y in zip(*(([a], [b]) if isinstance(a, str) else (a, b))):
                if s.count(x) != 1: return False, '', '原文出现 %d 次：%s' % (s.count(x), x[:60])
                s = s.replace(x, y)
            open(p, 'w', encoding='utf-8').write(s)
        r = subprocess.run([sys.executable, '-B'] + cmd, cwd=d, capture_output=True, text=True, timeout=500); return True, r.stdout, r.stderr
def main(groups):
    jobs = []
    if 'proofs' in groups: jobs += [('证明', [(f, a, b)], ['run.py', w], why, True) for f, w, a, b, why in PROOFS]
    if 'kernel' in groups: jobs += [('检查器', [('kernel.py', a, b)], ['selftest.py'], why, False) for a, b, why in KERNEL]
    if 'text' in groups: jobs += [('陈述', [(f, a, b)], ['statements.py'], why, False) for f, a, b, why in TEXT]
    bad = 0
    for kind, files, cmd, why, err in jobs:
        ok, out, e = attempt(files, cmd); last = out.strip().split('\n')[-1]; hit = ok and last == 'RESULT: FAILED' and (not err or 'kernel.Err' in e); bad += not hit
        print('发现' if hit else '没有发现', kind, files[0][0], why, '' if hit else (last, e[-300:]), flush=True)
    print('改动 %d 处，没有被发现的 %d 处' % (len(jobs), bad)); print('RESULT: FAILED' if bad or not jobs else 'RESULT: as stated'); return 1 if bad or not jobs else 0
if __name__ == '__main__': sys.exit(main(sys.argv[1:] or ['proofs', 'kernel', 'text']))
