"""U3（ContinuityAtlas.lean 91-99）与它的下游，写成玩具检查器的骨架；另查说明第 3.3 节 w 的公式与第 2 节的几条代价。
只用标准库；不写文件，不联网，不起子进程。借用上一级目录里的 rh-sentence-level-functions-check（hotspots.py 等，未改动）。

骨架保留的只有类型层：哪个量词量在哪个 Type 上，哪个环由哪些环造出。下面这些写成局部假设：
  Rep D a b    环 b 表示函子 D 沿 h_a 的拉回；
  Q J n D      连续性对系统 D 的结论，次数 n；
  bcRep        P5 加 P2：X x_{h_R} h_S' 沿 h_a 的拉回由张量积 a (x) S' 表示；
  of_atlas     只取陈述（它的证明在归档骨架 atlas、atlas_full 里查过，那里 T 是常量，这里 T 是变元）；
  ptRep        P7：h_T' -> Z 沿 h_a 的拉回由 T' (x) a 的局部化的商表示，这里写成 T' (x) a；
  clo、relL、relA、relB   子幺半群的闭包、局部化的等价关系、商环的等价关系、张量积的等价关系。它们都是命题值的，
               载体的写法（局部化是 R x S 的商，张量积是有限列表的商）凭记忆。
通过与拒绝只说明这些骨架，不是对真实源码的检查。
用法：python3 -B u3_skeleton.py
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'rh-sentence-level-functions-check'))
from hotspots import *                                           # noqa: E402,F401,F403

RESULTS.clear()
app_ = lambda f, *xs: app(C(f), *xs)
PF = C('PF')
List = lambda X: app(C('List'), X)


def tens_prod(kit, a, b):
    """张量积写成载体的乘积（归档骨架的写法）。"""
    return tensor(kit, a, b)


def tens_quot(kit, a, b):
    """张量积写成 a x b 的有限列表的商，与库里“自由加法幺半群的商”更近。"""
    S = List(prod(kit.car(a), kit.car(b)))
    return kit.mk(app(C('Quot'), S, lam('x', S, lambda x: lam('y', S, lambda y: TRUE))))


class U3:
    """一份环境。kit：环的写法；tens：张量积的写法；on：添不添层变元（不添时见证都标成站点的级，只用来比较文字）。"""

    def __init__(self, e, kit, tens, on=True):
        self.e, self.kit, self.tens, self.ob, self.on = e, kit, tens, kit.ob, on
        OB, car = kit.ob, kit.car
        LV(e)
        kit.declare(e)
        e.axiom('PF', Ty(w(2)))
        e.axiom('Rep', arrow(PF, OB, OB, PROP))
        e.axiom('Q', pi('J', FIN, lambda J: arrow(NAT, arrow(J, PF), PROP)))
        e.axiom('bc', arrow(OB, PF))
        e.axiom('bcRep', pi('s', OB, lambda s: pi('a', OB, lambda a: app_('Rep', app_('bc', s), a, tens(kit, a, s)))))
        e.axiom('fin', pi('A', OB, lambda A: arrow(pow_(car(A)), PROP)))
        e.axiom('gen', pi('S', OB, lambda S: pi('A', OB, lambda A: arrow(pow_(car(A)), pow_(car(A))))))

    # ---- 相对仿射、系统、连续性：说明第 5.4.2 节的写法，层变元 v ----
    def wit(self, a, v):
        """见证的类型：代价 v。"""
        return self.kit.le(L(0, rk(a), v)) if self.on else self.ob

    def at(self, D, v):
        return pi('a', self.ob, lambda a: exq(self.wit(a, v), lambda b: app_('Rep', D, a, b)))

    def sys_(self, v, J, D):
        return pi('j', J, lambda j: self.at(app(D, j), v))

    def cont(self):
        return pi('J', FIN, lambda J: pi('n', NAT, lambda n: lvar(self.on, 'Pi', lambda v: pi('D', arrow(J, PF), lambda D: arrow(
            self.sys_(v, J, D), app_('Q', J, n, D))))))

    def use(self, h, J, n, v, D, proof):
        """把连续性 h 用在系统 D 上，公共的界是 v。"""
        return app(lapp(self.on, app(h, J, n), v), D, proof)

    # ---- T 的有限子集、adjoin S t、U3 的系统 ----
    def index(self, A):
        return members(pow_(self.kit.car(A)), app_('fin', A))

    def adjoin(self, S, A, t):
        X = self.kit.car(A)
        return self.kit.mk(app(C('Subtype'), X, lam('x', X, lambda x: app_('gen', S, A, t, x))))

    def family(self, S, A):
        J, val, _ = self.index(A)
        return J, (lambda j: self.adjoin(S, A, val(j)))

    def witness(self, v, J, F):
        """系统 j |-> bc (F j) 逐个相对仿射，代价 v；F j 是环。"""
        def one(j, a):
            W, p = self.wit(a, v), lambda b: app_('Rep', app_('bc', F(j)), a, b)
            return exists_intro(W, p, self.tens(self.kit, a, F(j)), app_('bcRep', F(j), a))
        return lam('j', J, lambda j: lam('a', self.ob, lambda a: one(j, a)))

    def goal(self, S, A, n):
        J, F = self.family(S, A)
        return app_('Q', J, n, lam('j', J, lambda j: app_('bc', F(j))))

    def u3_type(self):
        return pi('S', self.ob, lambda S: pi('A', self.ob, lambda A: pi('n', NAT, lambda n: self.goal(S, A, n))))

    def u3(self, bound):
        """isFilteredColimit_adjoin : 连续性 -> 对一切 S、T、n，系统 t |-> bc (adjoin S t) 的结论。bound(S, T) 是公共的界。"""
        def prf(h, S, A, n):
            J, F = self.family(S, A)
            v = bound(S, A)
            return self.use(h, J, n, v, lam('j', J, lambda j: app_('bc', F(j))), self.witness(v, J, F))
        self.e.define('adjoin_lemma', arrow(self.cont(), self.u3_type()), lam('h', self.cont(), lambda h: lam('S', self.ob, lambda S: lam(
            'A', self.ob, lambda A: lam('n', NAT, lambda n: prf(h, S, A, n))))))


def only_u3(bound, kit=Bare, tens=tens_prod, before=None, on=True):
    def build(e):
        x = U3(e, kit, tens, on)
        if before:
            before(e, x)
        x.u3(bound)
    return build


def any_family(bounded, v, kit=Bare):
    """对照：族不是同一个 T 的子代数，而是任意一族环 F : J -> 站点。bounded：F 标成有界族 (J -> 站点)|<w>。"""
    def build(e):
        x = U3(e, kit, tens_prod)
        FT = lambda J: Res(arrow(J, x.ob)) if bounded else arrow(J, x.ob)

        def prf(h, J, F, n):
            return x.use(h, J, n, v(F), lam('j', J, lambda j: app_('bc', app(F, j))), x.witness(v(F), J, lambda j: app(F, j)))
        e.define('any_family', arrow(x.cont(), pi('J', FIN, lambda J: pi('F', FT(J), lambda F: pi('n', NAT, lambda n: app_(
            'Q', J, n, lam('j', J, lambda j: app_('bc', app(F, j)))))))), lam('h', x.cont(), lambda h: lam('J', FIN, lambda J: lam(
                'F', FT(J), lambda F: lam('n', NAT, lambda n: prf(h, J, F, n))))))
    return build


def chain(w_, kit=Bare, tens=tens_prod, on=True):
    """从真性到 U3 的两处调用。真性的第二个分量是 exists T', good T'。
      isCohomContinuous（PF 94-96）：取出 T'，of_atlas 的假设 r 用 P7，代价 w_(T')；
      field_extension（FE 58）、galois（CR 89，T = Omega 是一个写定的类型）：只引用 U3，一处级也不写；
      of_isPullback（PF 44）：从 P7 解构出见证环，当作纤维积的 T'，不需要界。"""
    def build(e):
        x = U3(e, kit, tens, on)
        OB = x.ob
        x.u3(lambda S, A: rk(A))
        e.axiom('RepQ', arrow(OB, OB, OB, PROP))
        e.axiom('good', arrow(OB, PROP))
        e.axiom('ptRep', pi('t', OB, lambda t: pi('a', OB, lambda a: app_('RepQ', t, a, x.tens(kit, t, a)))))
        affq = lambda u, t: pi('a', OB, lambda a: exq(x.wit(a, u), lambda b: app_('RepQ', t, a, b)))
        e.axiom('of_atlas', lvar(on, 'Pi', lambda u: pi('t', OB, lambda t: arrow(affq(u, t), app_('good', t), x.cont()))))
        proper = exq(OB, lambda t: app_('good', t))

        def atlas_at(t, hg):
            u = w_(t)
            r = lam('a', OB, lambda a: exists_intro(x.wit(a, u), lambda b: app_('RepQ', t, a, b), x.tens(kit, t, a), app_('ptRep', t, a)))
            return app(lapp(on, C('of_atlas'), u), t, r, hg)
        e.define('isCohomContinuous', arrow(proper, x.cont()), lam('h', proper, lambda h: exists_elim(
            OB, lambda t: app_('good', t), x.cont(), atlas_at, h)))
        e.define('field_extension', arrow(proper, x.u3_type()), lam('h', proper, lambda h: lam('S', OB, lambda S: lam('A', OB, lambda A: lam(
            'n', NAT, lambda n: app(C('adjoin_lemma'), app_('isCohomContinuous', h), S, A, n))))))
        e.define('Omega', OB, kit.mk(app(C('Quot'), List(pow_(NAT)), lam('x', List(pow_(NAT)), lambda _: lam('y', List(pow_(NAT)), lambda _: TRUE)))))
        Om = C('Omega')
        e.define('galois', arrow(proper, pi('S', OB, lambda S: pi('n', NAT, lambda n: x.goal(S, Om, n)))), lam('h', proper, lambda h: lam(
            'S', OB, lambda S: lam('n', NAT, lambda n: app(C('adjoin_lemma'), app_('isCohomContinuous', h), S, Om, n)))))
        e.axiom('good2', arrow(OB, PROP))
        e.axiom('mk2', pi('t', OB, lambda t: pi('a', OB, lambda a: pi('b', OB, lambda b: arrow(app_('RepQ', t, a, b), app_('good2', b))))))
        g2 = lambda b: app_('good2', b)
        e.define('of_isPullback', lvar(on, 'Pi', lambda u: pi('t', OB, lambda t: pi('a', OB, lambda a: arrow(affq(u, t), exq(OB, g2))))), lvar(
            on, 'Lam', lambda u: lam('t', OB, lambda t: lam('a', OB, lambda a: lam('r', affq(u, t), lambda r: exists_elim(
                x.wit(a, u), lambda b: app_('RepQ', t, a, b), exq(OB, g2), lambda b, hb: exists_intro(OB, g2, b, app_('mk2', t, a, b, hb)), app(r, a)))))))
    return build


def cover(w_, index=lambda J: J, closed=False, kit=Bare, tens=tens_prod, on=True, by_ring=False, inline=False):
    """ValuativeDensity.lean 559-564：V_i 有公共的代价 v，B_i 是 V_i 在点 y : h_A -> Y 处的见证，i 跑遍 index(J)（源码里是任意一个有限的 Type）。
    hp 是环映射 A -> prod_i B_i 给出的 h -> h_A，代价 w_(v, J, A)：对每个环 a，a (x) prod_i B_i 在 Type<rk a + w> 中。
    closed：index 是写定的类型，不再量 J（归档骨架用 Nat，而且只要求乘积回到站点）。
    by_ring：代价不展开，直接写成 rk (prod_i B_i)。照源码的写法：先有一条对环变元 C 陈述的 map（P5，代价 rk C），再用在 C := prod_i B_i 上。
      inline=True 是对照：不经过那条引理，当场给出 a (x) prod_i B_i。检查器只对被检查的项本身用 (K-E)，不对乘积里的复合类型用，所以误拒。"""
    def build(e):
        x = U3(e, kit, tens, on)
        OB = x.ob
        fam = lambda I: arrow(I, PF)
        r_ = lambda v, I, V: pi('i', I, lambda i: x.at(app(V, i), v))
        cost = (lambda v, J, A, P: rk(P)) if by_ring else (lambda v, J, A, P: w_(v, J, A))

        def ring(v, I, V, r, A):
            return pi_ring(kit, 'i', I, lambda i: pick(x.wit(A, v), lambda b: app_('Rep', app(V, i), A, b), app(r, i, A)))

        def tail(v, J):
            I = index(J)
            return pi('V', fam(I), lambda V: pi('r', r_(v, I, V), lambda r: pi('A', OB, lambda A: x.at(app_('bc', ring(v, I, V, r, A)), cost(v, J, A, ring(v, I, V, r, A))))))

        def body(v, J):
            I = index(J)

            def one(V, r, A, a):
                P = ring(v, I, V, r, A)
                return exists_intro(x.wit(a, cost(v, J, A, P)), lambda b: app_('Rep', app_('bc', P), a, b), x.tens(kit, a, P), app_('bcRep', P, a))
            return lam('V', fam(I), lambda V: lam('r', r_(v, I, V), lambda r: lam('A', OB, lambda A: lam('a', OB, lambda a: one(V, r, A, a)))))
        if by_ring and not inline:
            e.define('map', pi('C', OB, lambda R: x.at(app_('bc', R), rk(R))), lam('C', OB, lambda R: lam('a', OB, lambda a: exists_intro(
                x.wit(a, rk(R)), lambda b: app_('Rep', app_('bc', R), a, b), x.tens(kit, a, R), app_('bcRep', R, a)))))
            body = lambda v, J: lam('V', fam(index(J)), lambda V: lam('r', r_(v, index(J), V), lambda r: lam('A', OB, lambda A: app_(
                'map', ring(v, index(J), V, r, A)))))
        T_ = (lambda v: tail(v, None)) if closed else (lambda v: pi('J', FIN, lambda J: tail(v, J)))
        B_ = (lambda v: body(v, None)) if closed else (lambda v: lam('J', FIN, lambda J: body(v, J)))
        e.define('affine_cover', lvar(on, 'Pi', T_), lvar(on, 'Lam', B_))
    return build


def product_only(common, kit=Bare):
    """归档骨架的那条结论：一族见证的乘积回到站点。指标不写死成 Nat，改成任意层数有限的类型 J。
    common：有对全体 i 公共的 v；否则每个 i 各有一个 v。"""
    def build(e):
        x = U3(e, kit, tens_prod)
        OB = x.ob
        one = lambda V, i, v: exq(x.wit(C('A0'), v), lambda b: app_('Rep', app(V, i), C('A0'), b))
        e.axiom('A0', OB)
        if common:
            hyp = lambda v, J, V: pi('i', J, lambda i: one(V, i, v))
            e.define('product', pi('lv', NAT, lambda v: pi('J', FIN, lambda J: pi('V', arrow(J, PF), lambda V: arrow(hyp(v, J, V), OB)))), lam(
                'lv', NAT, lambda v: lam('J', FIN, lambda J: lam('V', arrow(J, PF), lambda V: lam('r', hyp(v, J, V), lambda r: pi_ring(
                    kit, 'i', J, lambda i: pick(x.wit(C('A0'), v), lambda b: app_('Rep', app(V, i), C('A0'), b), app(r, i))))))))
        else:
            free = lambda J, V: pi('i', J, lambda i: exq(OB, lambda b: app_('Rep', app(V, i), C('A0'), b)))
            e.define('product', pi('J', FIN, lambda J: pi('V', arrow(J, PF), lambda V: arrow(free(J, V), OB))), lam(
                'J', FIN, lambda J: lam('V', arrow(J, PF), lambda V: lam('r', free(J, V), lambda r: pi_ring(
                    kit, 'i', J, lambda i: pick(OB, lambda b: app_('Rep', app(V, i), C('A0'), b), app(r, i)))))))
    return build


def by_choice(N, insert=True, kit=Bare):
    """说明第 5.4.3 节的写法：不添层变元，级写 L(D) := eps (fun N => P(D, N))。U3 要插一步 P(D, N) -> P(D, L(D))，N 是写明的界。"""
    def build(e):
        x = U3(e, kit, tens_prod)
        e.axiom('eps', arrow(arrow(NAT, PROP), NAT))
        e.axiom('eps_spec', pi('p', arrow(NAT, PROP), lambda p: pi('N', NAT, lambda m: arrow(app(p, m), app(p, app_('eps', p))))))
        P = lambda J, D: lam('N', NAT, lambda m: x.sys_(m, J, D))
        e.define('L', pi('J', FIN, lambda J: arrow(arrow(J, PF), NAT)), lam('J', FIN, lambda J: lam('D', arrow(J, PF), lambda D: app_('eps', P(J, D)))))
        cont = pi('J', FIN, lambda J: pi('n', NAT, lambda n: pi('D', arrow(J, PF), lambda D: arrow(x.sys_(app_('L', J, D), J, D), app_('Q', J, n, D)))))

        def prf(h, S, A, n):
            J, F = x.family(S, A)
            D = lam('j', J, lambda j: app_('bc', F(j)))
            m = N(S, A)
            step = app_('eps_spec', P(J, D), m, x.witness(m, J, F)) if insert else x.witness(app_('L', J, D), J, F)
            return app(h, J, n, D, step)
        e.define('adjoin_lemma', arrow(cont, x.u3_type()), lam('h', cont, lambda h: lam('S', x.ob, lambda S: lam('A', x.ob, lambda A: lam(
            'n', NAT, lambda n: prf(h, S, A, n))))))
    return build


# ====================== 第 2 节的代价 ======================

def costs(kit=Bare, p1=0, p5=None, p7=None, free_index=False):
    """P1：R 的局部化再取商，R、A、N 任意，级 rk R + p1，A、N 只写在命题里。
      P5：a (x)_B C，级 rk a + p5(C)，B 只写在关系里。P7：(T (x) a) 的局部化再取商，级 rk a + p7(T)。
      free_index：对照，分母取自任意一个类型 I，不是 R 的子集。"""
    def build(e):
        LV(e)
        kit.declare(e)
        OB, car = kit.ob, kit.car
        e.axiom('clo', pi('R', OB, lambda R: arrow(pow_(car(R)), pow_(car(R)))))
        pre = lambda R, N: prod(car(R), app(C('Subtype'), car(R), app_('clo', R, N)))
        e.axiom('relL', pi('R', OB, lambda R: pi('N', pow_(car(R)), lambda N: arrow(pre(R, N), pre(R, N), PROP))))
        loc = lambda R, N: app(C('Quot'), pre(R, N), app_('relL', R, N))
        e.axiom('relA', pi('R', OB, lambda R: pi('A', pow_(car(R)), lambda A: pi('N', pow_(car(R)), lambda N: arrow(loc(R, N), loc(R, N), PROP)))))
        locquo = lambda R, A, N: kit.mk(app(C('Quot'), loc(R, N), app_('relA', R, A, N)))
        sub = lambda R: pow_(car(R))
        if free_index:
            pre_ = lambda R, I: prod(car(R), I)
            e.define('P1', pi('R', OB, lambda R: pi('I', FIN, lambda I: kit.le(L(p1, rk(R))))), lam('R', OB, lambda R: lam('I', FIN, lambda I: kit.mk(app(
                C('Quot'), pre_(R, I), lam('x', pre_(R, I), lambda _: lam('y', pre_(R, I), lambda _: TRUE)))))))
            return
        e.define('P1', pi('R', OB, lambda R: pi('A', sub(R), lambda A: pi('N', sub(R), lambda N: kit.le(L(p1, rk(R)))))), lam(
            'R', OB, lambda R: lam('A', sub(R), lambda A: lam('N', sub(R), lambda N: locquo(R, A, N)))))
        words = lambda a, c_: List(prod(car(a), car(c_)))
        e.axiom('relB', pi('B', OB, lambda B: pi('a', OB, lambda a: pi('c', OB, lambda c_: arrow(words(a, c_), words(a, c_), PROP)))))
        tens = lambda B, a, c_: kit.mk(app(C('Quot'), words(a, c_), app_('relB', B, a, c_)))
        three = lambda G: pi('B', OB, lambda B: pi('a', OB, lambda a: pi('c', OB, lambda c_: G(B, a, c_))))
        lam3 = lambda G: lam('B', OB, lambda B: lam('a', OB, lambda a: lam('c', OB, lambda c_: G(B, a, c_))))
        if p5:
            e.define('P5', three(lambda B, a, c_: kit.le(L(0, rk(a), p5(c_)))), lam3(tens))
        if p7:
            two = lambda k, G: k('T', OB, lambda t: k('a', OB, lambda a: k('A', sub(tens(a, t, a)), lambda A: k('N', sub(tens(a, t, a)), lambda N: G(t, a, A, N)))))
            e.define('P7', two(pi, lambda t, a, A, N: kit.le(L(0, rk(a), p7(t)))), two(lam, lambda t, a, A, N: locquo(tens(a, t, a), A, N)))
    return build


CS = (0, 1, 2, 3, 5, 9, 20)


def refused(title, make, reason):
    """一串常数都要拒绝，而且理由里要有 reason。"""
    res = [(c, run(make(c))) for c in CS]
    bad = [c for c, (a, why) in res if a is not None or reason not in why]
    RESULTS.append(not bad)
    print('%s  %-66s %s' % ('FAIL' if bad else 'ok  ', title, '不符：%s' % bad if bad else '%d 个常数全部拒绝' % len(CS)))
    why = res[3][1][1] or ''
    i = why.rfind('的层数是')
    print('        c = 3 时：%s' % (why[i:i + 150] if i >= 0 else why[:150]))


KITS = [('裸类型', Bare), ('打包的结构', Alg)]
TENS = [('乘积', tens_prod), ('列表的商', tens_quot)]
AA = {'裸类型': 'max(rk A, rk a)', '打包的结构': 'X => X A)'}        # 拒绝的理由里要看见 T（骨架里叫 A）的层数
plus = lambda c: (lambda S, A: add(rk(A), num(c)) if c else rk(A))
const = lambda c: (lambda S, A: num(c))
print('界里的常数 c 取 %s' % '、'.join(map(str, CS)))

print('\n== 一、U3 自己：系统 t |-> X x_{h_R} h_{adjoin S t}，t 跑遍 T 的有限子集 ==')
for kn, kit in KITS:
    for tn, tens in TENS:
        case('环写成%s，张量积写成%s：界 rk T' % (kn, tn), only_u3(plus(0), kit, tens), True)
        case('    界 rk T + 3', only_u3(plus(3), kit, tens), True)
        refused('    界是不依赖 T 的常数 c', lambda c: only_u3(const(c), kit, tens), AA[kn])
        case('    界写成底环的层数 rk S + 3', only_u3(lambda S, A: add(rk(S), num(3)), kit, tens), False, reason=AA[kn])
case('界写成另一个环 T0 的层数 rk T0 + 3', only_u3(lambda S, A: add(rk(C('T0')), num(3)), before=lambda e, x: e.axiom('T0', x.ob)), False, reason=AA['裸类型'])
same_text('添层变元与不添层变元，擦掉以后相同', only_u3(plus(3)), only_u3(plus(3), on=False))

print('\n== 二、对照：族不是同一个 T 的子代数 ==')
refused('任意一族环 F : J -> 站点，界是常数 c', lambda c: any_family(False, lambda F: num(c)), 'rk (F j)')
case('    界写成 rk F：F 没有公共的有限界，rk F 不许写', any_family(False, lambda F: rk(F)), False, reason='rk 只给层数有限的项：F')
case('有界族 F : (J -> 站点)|<w>，界 rk F', any_family(True, lambda F: rk(F)), True)
case('    打包的结构', any_family(True, lambda F: rk(F), Alg), True)

print('\n== 三、从真性到 U3 的两处调用（T\' 从存在量词取出），连同 PF 44 的解构 ==')
for kn, kit in KITS:
    case('环写成%s：of_atlas 的 r 的代价 rk T\'' % kn, chain(lambda t: rk(t), kit), True)
    refused('    代价是不依赖 T\' 的常数 c', lambda c: chain(lambda t: num(c), kit), 'isCohomContinuous')
same_text('添层变元与不添层变元，擦掉以后相同', chain(lambda t: rk(t)), chain(lambda t: rk(t), on=False))

print('\n== 四、说明第 3.3 节的 w：环映射 A -> prod_i B_i，i 跑遍 J ==')
full = lambda c: (lambda v, J, A: add(add(rk(A), rk(J)), add(v, num(c))))
noJ = lambda c: (lambda v, J, A: add(rk(A), add(v, num(c))))
setJ = lambda J: arrow(J, J, PROP)                                  # NormalizationPullback 325：指标是 J -> Set J
for kn, kit in KITS:
    case('环写成%s，J 是任意层数有限的类型：w = rk A + rk J + v' % kn, cover(full(0), kit=kit), True)
    refused('    漏掉 rk J：w = rk A + v + c', lambda c: cover(noJ(c), kit=kit), 'rk J + 1')
    case('    指标是 J -> Set J：w = rk A + rk J + v + 1', cover(full(1), setJ, kit=kit), True)
    refused('    指标是 J -> Set J，漏掉 rk J', lambda c: cover(noJ(c), setJ, kit=kit), 'rk J + ')
    case('    指标写定为 Nat（归档骨架的写法）：w = rk A + v + 1', cover(noJ(1), lambda J: NAT, True, kit), True)
    case('    指标写定为 Bool（ProperBaseChange 56、121）：w = rk A + v + 1', cover(noJ(1), lambda J: C('Bool'), True, kit), True)
for kn, kit in KITS:
    case('环写成%s：经过引理 map，w 直接写成 rk (prod_i B_i)' % kn, cover(None, kit=kit, by_ring=True), True)
    case('    指标是 J -> Set J 时同样', cover(None, setJ, kit=kit, by_ring=True), True)
    case('    不经过引理 map（检查器的误拒，不是演算的结论）', cover(None, kit=kit, by_ring=True, inline=True), False, reason='rk J + 1')
    case('    归档骨架的结论（乘积回到站点），J 是任意层数有限的类型，v 公共', product_only(True, kit), True)
    case('    同一条结论，各 i 的界不公共', product_only(False, kit), False)
same_text('添层变元与不添层变元，擦掉以后相同', cover(full(0)), cover(full(0), on=False))

print('\n== 五、说明第 5.4.3 节的写法：级写成选择定义的 L(D) ==')
for kn, kit in KITS:
    case('环写成%s：插一步 P(D, rk T) -> P(D, L(D))' % kn, by_choice(plus(0), kit=kit), True)
    case('    不插那一步', by_choice(plus(0), False, kit), False, reason=AA[kn])
    refused('    插的那一步里界写成常数 c', lambda c: by_choice(const(c), kit=kit), AA[kn])

print('\n== 六、说明第 2 节的代价（库的构造凭记忆写成商） ==')
for kn, kit in KITS:
    case('环写成%s，P1：A、N 是 R 的任意子集，级 rk R' % kn, costs(kit), True)
    refused('    对照：分母取自任意类型 I，级 rk R + c', lambda c: costs(kit, p1=c, free_index=True), 'rk I')
    case('    P5：a (x)_B C 的级 rk a + rk C，与 B 无关', costs(kit, p5=lambda c_: rk(c_)), True)
    refused('    P5 的代价写成常数 c', lambda c: costs(kit, p5=lambda c_: num(c)), 'P5')
    case('    P7：(T (x) a) 的局部化再取商，级 rk a + rk T', costs(kit, p7=lambda t: rk(t)), True)
    refused('    P7 的代价写成常数 c', lambda c: costs(kit, p7=lambda t: num(c)), 'P7')
finish('项核对')
