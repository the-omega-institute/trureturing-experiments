"""变异测试：故意改坏模型的一处定义或少用一条前提，看检查器在哪一条引理上拒绝。只用标准库。
用法：python3 -I mutate.py"""
import os
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
FILES = ["00_prelude.mini", "10_model.mini", "20_lemmas.mini", "30_axioms.mini", "40_nat.mini", "50_repr.mini"]
M, Lm, Ax, Nt = FILES[1], FILES[2], FILES[3], FILES[4]
CASES = [
    ("S 去掉子句 1（只含经典元素）", M, "((x : A) → X x → S p x) ∧", "((x : A) → X x → True) ∧"),
    ("S 去掉子句 2（稳定）", M, "((x : A) → S p x → ¬ ¬ X x → X x) ∧", "((x : A) → S p x → X x → X x) ∧"),
    ("S 去掉子句 3（对 E 封闭）", M, "((x : A) → (y : A) → S p x → S p y → E p x y → X x → X y)", "((x : A) → (y : A) → S p x → S p y → E p x y → X x → X x)"),
    ("E 不限于经典元素", M, "(fun X Y => (x : A) → S p x → (X x ↔ Y x))", "(fun X Y => (x : A) → True → (X x ↔ Y x))"),
    ("层 0 的 E 换成恒真", M, "(pair (fun _ => True) (fun x y => x = y))", "(pair (fun _ => True) (fun x y => True))"),
    ("Lv0 去掉 IsNat k", M, "def Lv0 (a : D) (k : D) : Prop := IsNat k ∧", "def Lv0 (a : D) (k : D) : Prop := True ∧"),
    ("ι 把一切送到同一个对象", M, "(fun v => ⟨(true, zero), ⟨j, v⟩⟩)", "(fun v => ⟨(true, zero), ⟨zero, zero⟩⟩)"),
    ("乘法的后继方程写错", M, "(fun _ r => r + n) m", "(fun _ r => r + r) m"),
    ("mem_left 不用容器的子句 3", Lm, "And.r (And.r sb) v v' sa sa' e x", "x"),
    ("T4c 里不去掉自环搬运", Ax, "subst {Sigma N} (fun t => E (seM zero) t ⟨toNat k', v'⟩) (trTy_self {(true, zero)} h0 ⟨toNat k, v⟩) e0", "e0"),
    ("O9 的差取错一项", Nt, "fun ⟨d, h⟩ => ⟨d + s,", "fun ⟨d, h⟩ => ⟨d + a,"),
    ("P1 少用三分的第三支", Nt, "(fun hs => False.elim (P1lt {a'} {a' + b'} {a} {a + b} (O1b a' b') (symm h) hs))", "(fun hs => False.elim (P1lt {a} {a + b} {a'} {a' + b'} (O1b a b) h hs))"),
    ("isq 的进位条件写错", Nt, "cnd (leb (succ r * succ r) (succ k)) (succ r) r", "cnd (leb (succ r * r) (succ k)) (succ r) r"),
]

bad = 0
for label, f, old, new in CASES:
    with tempfile.TemporaryDirectory(dir=HERE) as d:
        for g in FILES:
            s = open(os.path.join(HERE, g), encoding="utf-8").read()
            if g == M:                          # 去掉 DF1–DF12 的自检，让错误在用到它的引理处暴露
                s = s[:s.index("theorem DF1a")]
            if g == f:
                if s.count(old) not in (1, 2):
                    sys.exit("pattern count %d for %s" % (s.count(old), label))
                s = s.replace(old, new)
            open(os.path.join(d, g), "w", encoding="utf-8").write(s)
        r = subprocess.run([sys.executable, "-I", os.path.join(HERE, "run.py")] + [os.path.join(d, g) for g in FILES],
                           capture_output=True, text=True, timeout=300)
    e = [x for x in r.stdout.splitlines() if x.startswith("ERROR")]
    m = re.search(r"([0-9a-z_]+\.mini).*?(?:theorem|def) ([A-Za-z0-9_.']+)", e[0]) if e else None
    print("%s -> %s" % (label, "拒绝于 %s 的 %s" % m.groups() if m else ("拒绝：" + e[0][-160:] if e else "没有被拒")), flush=True)
    bad += r.returncode == 0
print("变异 %d 个，未被发现 %d 个" % (len(CASES), bad))
