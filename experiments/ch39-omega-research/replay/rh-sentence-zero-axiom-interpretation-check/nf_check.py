"""用独立的规范形算法裁决检查器的定义等式。只用标准库。

对随机公式 A、项 t、变元 x，比较两个命题：
  左：A* 里把 x 正确地（不约束）代成 [[t]]        右：在语法上直接代换（可能约束变元）后再翻译
检查器说“定义相等”当且仅当下面的规范形相同，两边必须逐例一致。
规范形只按原文第 2 节的定义手工写出，不调用 kernel.py 的任何归约。
用法：python3 -I nf_check.py [例数] [种子]
"""
import os
import random
import sys
import threading

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import elab
import instances as I
import kernel as K


# ---------------------------------------------------------------- 论域元素与自然数的规范形
def tn(a):                      # toNat
    if a[0] == "nat":
        return a[1]
    if a[0] == "lim":           # <(true,0), <0,n>>：第二座塔，toNat = 0
        return 0
    return ("tn", a)            # 变元或卡住的 iota


def plus(n, m):                 # 对第二参数递归
    if m == 0:
        return n
    if isinstance(m, tuple) and m[0] == "s":
        return ("s", plus(n, m[1]))
    return ("+", n, m)


def times(n, m):
    if m == 0:
        return 0
    if isinstance(m, tuple) and m[0] == "s":
        return plus(times(n, m[1]), n)
    return ("*", n, m)


def io(a):                      # iotaD _ a：不看第一参数
    if a[0] == "nat":
        return ("lim", a[1])
    if a[0] == "lim":
        return ("nat", 0)
    return ("io", a)


def val(t, env):
    if isinstance(t, str):
        return env[t]
    if t == I.Z:
        return ("nat", 0)
    if t[0] == "S":
        return ("nat", ("s", tn(val(t[1], env))))
    if t[0] == "+":
        return ("nat", plus(tn(val(t[1], env)), tn(val(t[2], env))))
    if t[0] == "*":
        return ("nat", times(tn(val(t[1], env)), tn(val(t[2], env))))
    return io(val(t[2], env))


def idx(a):                     # a.1
    return {"nat": "(false,0)", "lim": "(true,0)"}.get(a[0], a)


def nf(f, env, l):
    k = f[0]
    if k == "in":
        u = val(f[2], env)
        return "False" if u[0] in ("nat", "lim") else ("in", val(f[1], env), u)
    if k == "eq":
        return ("eq", val(f[1], env), val(f[2], env))
    if k in ("L0", "L1"):       # u.1 = (false,0) ∧ t.1 = (i, toNat u)：只看 t 的指标
        u = val(f[2], env)
        return (k, idx(u), tn(u), idx(val(f[1], env)))
    if k == "bot":
        return "False"
    if k in ("all", "ex"):
        return (k, nf(f[2], dict(env, **{f[1]: ("var", l)}), l + 1))
    return (k, nf(f[1], env, l), nf(f[2], env, l))


def go(code):
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    for p in I.FILES[:4]:
        elab.run(os.path.join(I.HERE, p), lambda *a: None)
    R = random.Random(seed)
    vs = I.POOL
    env = {v: ("var", i) for i, v in enumerate(vs)}
    tab = {}
    bad = 0
    done = 0
    while done < n:
        A, t, x = I.rform(R, 3), I.rterm(R, 2), R.choice(vs)
        B = I.sub(A, t, x)
        if B == A:
            continue
        done += 1
        want = nf(A, dict(env, **{x: val(t, env)}), len(vs)) == nf(B, env, len(vs))
        ty = I.db(I.clo(vs, I.P("_", I.tr(I.All(x, A)), I.tr(B))))
        tm = I.db(I.lams(vs, I.L("f", I.ap(I.V("f"), I.tt(t), I.sd(t)))))
        try:
            K.check(K.EMPTY, tm, K.ev(None, ty))
            got = True
        except K.KernelError:
            got = False
        key = ("可代入" if I.ok_sub(A, t, x) else "变元被约束", want, got)
        tab[key] = tab.get(key, 0) + 1
        bad += want != got
    for k in sorted(tab):
        print("%s：规范形%s，检查器%s：%d" % (k[0], "相同" if k[1] else "不同", "接受" if k[2] else "拒绝", tab[k]))
    print("例数 %d，种子 %d，两种算法不一致 %d 个" % (n, seed, bad))
    code.append(1 if bad else 0)


if __name__ == "__main__":
    sys.setrecursionlimit(1000000)
    threading.stack_size(1 << 29)
    code = []
    th = threading.Thread(target=go, args=(code,))
    th.start()
    th.join()
    sys.exit(code[0] if code else 2)
