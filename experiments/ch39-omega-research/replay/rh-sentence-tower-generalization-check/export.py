"""把 run.py 的一个目标里的全部声明导出成文本，交给另写的检查器 rc.rs 从头核对。由 run.py 调用：python3 run.py <目标> <输出文件>。
做法：载入各模块之前替换 kernel 的 add_ind、define、assume，记下每次调用的参数（项本身），调用照常进行。
带层级参数的归纳类型，把实际出现的每个实例各导出一份。导出的只有名字、项（de Bruijn 写法）和声明的种类；
类型推断、归纳类型的核对、递归子的类型与归约规则都不导出，由 rc.rs 自己算。"""
import kernel as K
REC, IND, CTOR, DECL = [], {}, {}, {}
def attach():
    r_add, r_def, r_ass = K.add_ind, K.define, K.assume
    def add_ind(name, nl, np, ity, ctors):
        r_add(name, nl, np, ity, ctors); IND[name] = (nl, np, ity, ctors); CTOR.update({cn: name for cn, _ in ctors}); REC.append(('I', name))
    def define(name, ty, val, thm=False): r = r_def(name, ty, val, thm); DECL[name] = ('T' if thm else 'D', ty, val); REC.append(('D', name)); return r
    def assume(name, ty): r = r_ass(name, ty); DECL[name] = ('X', ty, None); REC.append(('D', name)); return r
    K.add_ind, K.define, K.assume = add_ind, define, assume
def write(out):
    w = open(out, 'w', encoding='utf-8'); names, tid, done, busy = {}, {}, set(), set()
    def nm(s):
        if s not in names: names[s] = len(names); w.write('n %d %s\n' % (names[s], s))
        return names[s]
    def cname(c): return c.a + ('.{%s}' % ','.join(map(str, c.b)) if c.b else '')      # 实例名：层级写在后面
    def consts(t):
        st, seen, cs = [t], set(), []
        while st:
            u = st.pop()
            if u.i in seen: continue
            seen.add(u.i)
            if u.t == 'c': cs.append(u)
            elif u.t in 'alp': st += [u.a, u.b]
            elif u.t == 'f': raise SystemExit('导出的项含自由变元')
        return cs
    def term(t):                                 # 后序写出全部子项，返回编号
        st = [t]
        while st:
            u = st[-1]
            if u.i in tid: st.pop(); continue
            if u.t in 'alp':
                m = [x for x in (u.a, u.b) if x.i not in tid]
                if m: st += m; continue
                l = '%s %d %d' % (u.t, tid[u.a.i], tid[u.b.i])
            elif u.t in 'vs': l = '%s %d' % (u.t, u.a)
            elif u.t == 'c': l = 'c %d' % nm(cname(u))
            else: raise SystemExit('项的种类')
            tid[u.i] = len(tid); w.write(l + '\n'); st.pop()
        return tid[t.i]
    def need(c):                                 # 保证常量（实例）已经写出
        n, lv = c.a, c.b
        if n.endswith('.rec') and n[:-4] in IND:
            ind(n[:-4], lv[1:]); key = ('R', n, lv)
            if key not in done: done.add(key); w.write('R %d %d %d\n' % (nm(cname(c)), nm(cname(K.C(n[:-4], *lv[1:]))), lv[0]))
        elif n in IND: ind(n, lv)
        elif n in CTOR: ind(CTOR[n], lv)
        elif n in DECL: decl(n)
        else: raise SystemExit('未知常量 ' + n)
    def ind(n, lv):
        key = ('I', n, lv)
        if key in done: return
        done.add(key); nl, np, ity, ctors = IND[n]; own = {n} | {cn for cn, _ in ctors}; ty, cts = ity(*lv), [(cn, ct(*lv)) for cn, ct in ctors]
        for t in [ty] + [ct for _, ct in cts]:
            for c in consts(t):
                if c.a not in own: need(c)
        a = term(ty); b = [(nm(cname(K.C(cn, *lv))), term(ct)) for cn, ct in cts]
        w.write('I %d %d %d %d %s\n' % (nm(cname(K.C(n, *lv))), np, a, len(b), ' '.join('%d %d' % x for x in b)))
        w.write('# large %s %d\n' % (cname(K.C(n, *lv)), K.ENV[n]['large'](*lv)))      # kernel.py 算出的消去范围，供 rc.rs 对照
    def decl(n):
        if n in done: return
        if n in busy: raise SystemExit('循环 ' + n)
        busy.add(n); k, ty, val = DECL[n]
        for t in (ty, val):
            if t is not None:
                for c in consts(t): need(c)
        done.add(n); a = term(ty)
        if k == 'X': w.write('X %d %d\n' % (nm(n), a))
        else: b = term(val); w.write('%s %d %d %d\n' % (k, nm(n), a, b))
    for k, n in REC:
        if k == 'D': decl(n)
        elif IND[n][0] == 0: ind(n, ())
    w.close(); count = lambda k: sum(v[0] == k for v in DECL.values())
    print('  导出：定理 %d，定义 %d，假设 %d，归纳类型 %d，项 %d' % (count('T'), count('D'), count('X'), len(IND), len(tid)))
