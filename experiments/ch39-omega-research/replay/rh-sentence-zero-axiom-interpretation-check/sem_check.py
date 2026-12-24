"""在标准模型里对 Φ_ar 的语法树求值：对小的 m 验证 R_ar(m) 为真。只用标准库。

目的：防止 Φ_ar 被写错成一句假话（那样“T ⊢ Φ_ar”就不可能成立）。
另一个方向（Φ_ar 推出 ∀ m, Rψ m = true）已由 60_arith.mini 证明，不在这里查。

求值规则：
  ∃：代入一个见证后求值，得真就是真。图像公式的见证是 β 编码：按步骤公式逐步造出序列，再编码。
  ∀：只处理三种前件，范围都被前件完全限定，所以没有漏掉的取值：
     u < k；1 ≤ j ≤ m；Bt(c,d,u,w) 与 Bt(c,d,Su,w')（w、w' 由余数唯一确定）。
  遇到别的形状就报错，不猜。
用法：python3 -I sem_check.py [m 的上界]
"""
import math
import os
import sys
import threading

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import instances as I


def tree():
    """取出 instances.phi_ar 里构造的公式，不经过类型检查器。"""
    got = []
    I.chk = lambda *a: None
    I.size = lambda f: got.append(f) or 0
    out, sys.stdout = sys.stdout, open(os.devnull, "w")
    try:
        I.phi_ar()
    finally:
        sys.stdout.close()
        sys.stdout = out
    return got[-1]


def tm(t, e):
    if isinstance(t, str):
        return e[t]
    if t == I.Z:
        return 0
    if t[0] == "S":
        return tm(t[1], e) + 1
    a, b = tm(t[1], e), tm(t[2], e)
    return a + b if t[0] == "+" else a * b


# ---------------------------------------------------------------- 识别缩写的语法形状；认不出就返回 None
def exn(f):                                   # ∃ⁿx A -> (x, A)
    if f[0] == "ex" and f[2][0] == "and" and f[2][1] == I.Nat(f[1]):
        return f[1], f[2][2]


def alln(f):                                  # ∀ⁿx A -> (x, A)
    if f[0] == "all" and f[2][0] == "imp" and f[2][1] == I.Nat(f[1]):
        return f[1], f[2][2]


def le(f):                                    # x ≤ y -> (x, y)
    p = exn(f)
    if p and p[1][0] == "eq" and p[1][1][0] == "+" and p[1][1][2] == p[0] and p[0] not in I.tv(p[1][1][1]) | I.tv(p[1][2]):
        return p[1][1][1], p[1][2]


def bt(f):                                    # Bt(c,d,i,w) -> (c, 模数项, w)
    if f[0] != "and":
        return None
    a, q = le(f[1]), exn(f[2])
    if not a or not q or a[0][0] != "S" or q[1][0] != "eq":
        return None
    w, m = a[0][1], a[1]
    if q[1][1] == I.add(I.mul(q[0], m), w) and q[0] not in I.tv(m) | I.tv(w) | I.tv(q[1][2]):
        return q[1][2], m, w


def graph(f):                                 # Gr_ar(k,y) -> 各部分
    p = exn(f)
    q = p and exn(p[1])
    if not q or q[1][0] != "and" or not bt(q[1][1]) or q[1][2][0] != "and" or not bt(q[1][2][1]):
        return None
    c, d = p[0], q[0]
    (_, m0, g0), (_, mk, y) = bt(q[1][1]), bt(q[1][2][1])
    assert m0 == I.S(I.mul(I.S(I.Z), d)) and mk[0] == "S" and mk[1][0] == "*" and mk[1][1][0] == "S" and mk[1][2] == d
    u, b1 = alln(q[1][2][2])
    assert b1[0] == "imp" and le(b1[1]) == (I.S(u), mk[1][1][1])
    w, b2 = alln(b1[2])
    w1, b3 = alln(b2)
    return c, d, g0, mk[1][1][1], y, u, w, w1, b3[2][2], q[1]


# ---------------------------------------------------------------- 求值
MEMO, FV, STAT = {}, {}, {"Gr": 0, "∀": 0}


def free(f):
    if id(f) not in FV:
        FV[id(f)] = (sorted(I.fv(f)), f)
    return FV[id(f)][0]


def encode(seq):
    """β 编码：d = (长度)!·(max+1)，再逐个作中国剩余。"""
    d = math.factorial(len(seq)) * (max(seq) + 1)
    c, p = 0, 1
    for i, a in enumerate(seq):
        m = 1 + (i + 1) * d
        c += p * ((a - c) * pow(p, -1, m) % m)
        p *= m
    return c, d


def gr(f, g, e):
    c, d, g0, k, y, u, w, w1, st, body = g
    key = (id(f),) + tuple(e[v] for v in free(f))
    if key not in MEMO:
        seq, res = [tm(g0, e)], True
        for n in range(tm(k, e)):
            v = seq[-1]
            step = [x for x in guess(st, w1, dict(e, **{u: n, w: v})) if ev(st, dict(e, **{u: n, w: v, w1: x}))]
            if not step:
                res = False
                break
            seq.append(step[0])
        if res:
            res = seq[-1] == tm(y, e)
        if res:
            cc, dd = encode(seq)
            STAT["Gr"] += 1
            res = ev(body, dict(e, **{c: cc, d: dd}))          # 把码代回原公式，逐项求值
        MEMO[key] = res
    return MEMO[key]


def guess(st, w1, e):
    """步骤公式里所有形如 w1 = t 的右端，逐个求值作候选。带内层 ∃z 的先求出 z。"""
    k = st[0]
    if k == "eq" and st[1] == w1:
        return [tm(st[2], e)]
    if k == "ex" and exn(st) and not le(st) and not graph(st):
        z, b = exn(st)
        return guess(b, w1, dict(e, **{z: power(b[1], e)}))
    if k in ("and", "imp"):
        return guess(st[1], w1, e) + guess(st[2], w1, e)
    return []


def power(f, e):
    """Gr_pw(底, 指数, z) 里 z 的候选值：底^指数，底从步骤公式 w' = w·底 里读出。"""
    g = graph(f)
    assert g[8][0] == "eq" and g[8][1] == g[7] and g[8][2][0] == "*" and g[8][2][1] == g[6]
    return tm(g[8][2][2], e) ** tm(g[3], e)


def ev(f, e):
    k = f[0]
    if k == "eq":
        return tm(f[1], e) == tm(f[2], e)
    if k == "bot":
        return False
    if k == "imp":
        return not ev(f[1], e) or ev(f[2], e)
    if k == "and":
        b = bt(f)
        if b:
            c, m, w = (tm(t, e) for t in b)
            return w < m and c % m == w
        return ev(f[1], e) and ev(f[2], e)
    if k == "ex":
        a = le(f)
        if a:
            return tm(a[0], e) <= tm(a[1], e)
        x, body = exn(f)
        if body[0] == "eq" and body[1][0] == "*" and body[1][1] == x:                  # ∃q q·j = l
            j, l = tm(body[1][2], e), tm(body[2], e)
            return l == 0 if j == 0 else l % j == 0
        g = graph(f)
        return gr(f, g, e) if g else ev(body, dict(e, **{x: power(body[1], e)}))       # 后者是 A、bl 步骤里的 ∃z
    x, body = alln(f)
    STAT["∀"] += 1
    if body[0] == "imp" and le(body[1]) and le(body[1])[0] == I.S(x):                  # u < k
        return all(ev(body[2], dict(e, **{x: n})) for n in range(tm(le(body[1])[1], e)))
    if body[0] == "imp" and le(body[1]) == (I.S(I.Z), x) and le(body[2][1])[0] == x:   # 1 ≤ j ≤ m
        return all(ev(body[2][2], dict(e, **{x: n})) for n in range(1, tm(le(body[2][1])[1], e) + 1))
    y, b3 = alln(body)                                                                 # ∀w ∀w' (Bt → Bt → …)
    g1, g2 = bt(b3[1]), bt(b3[2][1])
    assert g1[2] == x and g2[2] == y and not {x, y} & (I.tv(g1[0]) | I.tv(g1[1]) | I.tv(g2[0]) | I.tv(g2[1]))
    return ev(b3[2][2], dict(e, **{x: tm(g1[0], e) % tm(g1[1], e), y: tm(g2[0], e) % tm(g2[1], e)}))


def go(code):
    top = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    m, body = alln(tree())
    assert body[0] == "imp" and le(body[1]) == (I.S(I.Z), m)
    ok = True
    for n in range(1, top + 1):
        i, b = math.isqrt(n), n.bit_length()
        E = n + i * b * b
        f = math.factorial(2 * E)
        r = sum(E ** j * (f // math.factorial(j)) for j in range(2 * E + 1))
        l = math.lcm(*range(1, n + 1))
        env, g = {m: n}, body[2]
        for v in (i, b, f, r, l):
            x, g = exn(g)
            env[x] = v
        good = ev(g, env)
        bad = [x for x in "ibfr" if ev(g, dict(env, **{x: env[x] + 1}))]
        ok = ok and good and not bad
        print("m = %d：E = %d，2E = %d，l = %d；R_ar(m) 为真：%s；把 i、b、f、r 之一加 1 后仍为真的：%s" % (n, E, 2 * E, l, good, "、".join(bad) or "无"), flush=True)
    print("代入编码求值的图像公式 %d 个，∀ 求值 %d 次" % (STAT["Gr"], STAT["∀"]))
    code.append(0 if ok else 1)


if __name__ == "__main__":
    sys.setrecursionlimit(100000)
    threading.stack_size(1 << 28)
    code = []
    th = threading.Thread(target=go, args=(code,))
    th.start()
    th.join()
    sys.exit(code[0] if code else 2)
