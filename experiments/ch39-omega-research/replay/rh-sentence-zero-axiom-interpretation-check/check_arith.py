# 有限核对（只用标准库）。用法：python3 -I check_arith.py [N]不替代任何证明，只核对证明里用到的有限算术事实与构造。
# 1) 配对 pr(a,b) = (a+b)^2 + a 在 0..N 上单射；P1 证明里的三条不等式。
# 2) O9 的恒等式：a + d = s 时 succ(s*s + a) + (d + s) = succ s * succ s。
# 3) O8 的展开：(a+d)^2 = a^2 + (d*a + (a*d + d*d))。
# 4) beta 函数：按接口证明骨架里的构造（公倍数 D、模数 1+(i+1)D、逐个 CRT）编码有限序列，
#    并核对“延长引理”的构造（旧码 (c,d) 加新值 w 得新码 (c',d')）。
# 5) 用 beta 码核对五个图像的步骤关系（幂、阶乘、有限和、平方根取整、位长）对小 k 成立，
#    并核对“沿码归纳”给出的值等于递归定义的值。
import sys, itertools, math, random

def pr(a, b):
    return (a + b) * (a + b) + a

def check_pairing(N):
    seen = {}
    for a in range(N + 1):
        for b in range(N + 1):
            v = pr(a, b)
            if v in seen:
                return ("collision", seen[v], (a, b))
            seen[v] = (a, b)
    # P1 证明的三条不等式：s < s' 时 (s+1)^2 <= s'^2 <= s'^2 + a'，且 s^2 + a + 1 <= (s+1)^2（a <= s）
    for s in range(N + 1):
        for a in range(s + 1):
            assert s * s + a + 1 <= (s + 1) * (s + 1)
        for s2 in range(s + 1, N + 1):
            assert (s + 1) * (s + 1) <= s2 * s2
    return "ok"

def check_O9(N):
    for s in range(N + 1):
        for a in range(s + 1):
            d = s - a
            assert (s * s + a + 1) + (d + s) == (s + 1) * (s + 1)
    return "ok"

def check_O8(N):
    for a in range(N + 1):
        for d in range(N + 1):
            assert (a + d) * (a + d) == a * a + (d * a + (a * d + d * d))
    return "ok"

# beta(c, d, i) = c mod (1 + (i+1) d)
def beta(c, d, i):
    return c % (1 + (i + 1) * d)

def common_multiple(n):
    # 骨架里的 (c)：对 n 归纳，D_0 = 1，D_{n+1} = D_n * (n+1)；即 n!（只需 1..n 都整除它）
    D = 1
    for j in range(1, n + 1):
        D = D * j
    return D

def egcd(a, b):
    if b == 0:
        return (a, 1, 0)
    g, x, y = egcd(b, a % b)
    return (g, y, x - (a // b) * y)

def encode(seq):
    # 骨架里的构造：B 上界；D 为 1..B 的公倍数；模数 m_i = 1 + (i+1) D 两两互素；逐个 CRT
    k = len(seq) - 1
    # D 满足骨架的两个条件：(i) 1..k+1 都整除 D；(ii) 每个值 <= D（于是值 < 1+(i+1)D）
    B = max(seq) + 1
    D = common_multiple(k + 1) * B
    mods = [1 + (i + 1) * D for i in range(k + 1)]
    for i in range(k + 1):
        for j in range(i + 1, k + 1):
            assert math.gcd(mods[i], mods[j]) == 1, (i, j)
        assert seq[i] < mods[i]
    c, P = 0, 1          # 不变式：c 对前 j 个模数余数正确，P 是前 j 个模数的公倍数（此处取乘积）
    for i in range(k + 1):
        m = mods[i]
        # 找 t 使 (c + t P) mod m = seq[i]；P 与 m 互素，用 Bezout 求 P 的逆
        g, x, _ = egcd(P % m, m)
        assert g == 1
        t = ((seq[i] - c) * x) % m
        c = c + t * P
        P = P * m
    for i in range(k + 1):
        assert beta(c, D, i) == seq[i]
    return c, D

def extend(c, d, k, w):
    # 延长引理：旧码 (c, d) 的前 k+1 个值加新值 w
    old = [beta(c, d, i) for i in range(k + 1)]
    c2, d2 = encode(old + [w])
    for i in range(k + 1):
        assert beta(c2, d2, i) == beta(c, d, i)
    assert beta(c2, d2, k + 1) == w
    return c2, d2

def check_beta(maxlen, maxval, trials):
    n = 0
    for L in range(1, maxlen + 1):
        for seq in itertools.product(range(maxval + 1), repeat=L):
            encode(list(seq))
            n += 1
    rnd = random.Random(152)
    for _ in range(trials):
        k = rnd.randint(0, 3)
        seq = [rnd.randint(0, 6) for _ in range(k + 1)]
        c, d = encode(seq)
        w = rnd.randint(0, 9)
        extend(c, d, k, w)
    return n

# 五个函数（与 m2-proof.md 第 9.1 节的递归式一致）
def pw(a, k):
    r = 1
    for _ in range(k):
        r = r * a
    return r
def fact(k):
    r = 1
    for i in range(k):
        r = r * (i + 1)
    return r
def rhsA(e, n):
    r = 1
    for i in range(n):
        r = (i + 1) * r + pw(e, i + 1)
    return r
def isq(k):
    s = 0
    for u in range(k):
        s = (s + 1) if (s + 1) * (s + 1) <= u + 1 else s
    return s
def bl(k):
    t = 0
    for u in range(k):
        t = (t + 1) if pw(2, t) <= u + 1 else t
    return t

# 步骤关系 StepRel(u, w, w')（接口骨架里 Gr^ar 的第三个合取项）
def step_pw(a):
    return lambda u, w, w2: w2 == w * a
def step_fact(u, w, w2):
    return w2 == w * (u + 1)
def step_A(e):
    return lambda u, w, w2: w2 == (u + 1) * w + pw(e, u + 1)
def step_isq(u, w, w2):
    return w2 == ((w + 1) if (w + 1) * (w + 1) <= u + 1 else w)
def step_bl(u, w, w2):
    z = pw(2, w)
    return w2 == ((w + 1) if z <= u + 1 else w)

def check_graphs(K):
    cases = [("pw2", 1, step_pw(2), lambda k: pw(2, k)),
             ("pw3", 1, step_pw(3), lambda k: pw(3, k)),
             ("fact", 1, step_fact, fact),
             ("rhsA2", 1, step_A(2), lambda k: rhsA(2, k)),
             ("isq", 0, step_isq, isq),
             ("bl", 0, step_bl, bl)]
    for name, g0, step, G in cases:
        for k in range(K + 1):
            seq = [G(u) for u in range(k + 1)]
            c, d = encode(seq)
            # 码满足 Gr^ar(k, G k) 的三个合取项
            assert beta(c, d, 0) == g0
            for u in range(k):
                assert step(u, beta(c, d, u), beta(c, d, u + 1)), (name, k, u)
            # 沿码归纳：任何满足步骤关系的码，其值都等于 G（步骤关系是函数式的）
            vals = [beta(c, d, u) for u in range(k + 1)]
            assert vals == seq
            # 反例式检查：把最后一个值改掉，步骤关系必然在某处失败
            if k >= 1:
                bad = seq[:-1] + [seq[-1] + 1]
                c2, d2 = encode(bad)
                assert not all(step(u, beta(c2, d2, u), beta(c2, d2, u + 1)) for u in range(k))
    return "ok"

if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    print("pairing injective on 0..%d and P1 inequalities:" % N, check_pairing(N))
    print("O9 identity on s <= %d:" % N, check_O9(N))
    print("O8 expansion on a,d <= %d:" % N, check_O8(N))
    n = check_beta(4, 4, 300)
    print("beta encode: all %d sequences of length 1..4 with values 0..4 decode correctly; 300 random extensions ok" % n)
    print("graphs via beta codes, k <= 7:", check_graphs(7))
