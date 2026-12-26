"""对照，必须失败的一侧由 rc.rs 判断：把第 3.3 节的层方程直接对具体系统（自然数的 <）用自反性证明，不先对变元 wf 陈述。
kernel.py 不展开定理，所以接受；rc.rs 加 --thm（归约时展开定理）后拒绝。Lean 内核是否展开，只凭记忆，所以正文改用 lay_eqg 再代入的写法。"""
from tower import *
lay_direct = Thm('lay_direct', pi(Nat, lambda p: eq(lay(p), step(p, LAY(p)))), lam(Nat, lambda p:
    accrec(lam(Nat, lambda p: lam(Acc(p), lambda h: eq(layA(p, h), step(p, LAY(p))))),
           lambda x, h1, ih: ascribe(rfl(step(x, LAY(x))), eq(layA(x, C('Acc.intro', 1)(Nat, Rn, x, h1)), step(x, LAY(x)))), p, N1(p), 0)))
