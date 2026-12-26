"""从头检查一组引理。用法：python3 run.py <目标> [导出文件]。目标见 MODES；不带参数时列出全部目标。给出导出文件时，另把全部声明写成 rc.rs 的输入。
abstract：第 3–7 节的塔，任意层记号系统，(N0)–(N3) 作假设。omega、eps0、eps1、gam0：代入四个具体系统（自然数的 <，第 2.5、2.6、2.7 节），不留假设。
logic…：再加第 5 节的语法与定理 S、第 7 节的末步和端到端的定理 A（MAIN、ThmA、ThmA2；MAIN0 是代入具体系统后的闭命题）。
closure、gamma：第 2.6、2.7 节，任意 X。trunc：第 1.1 节的截段。direct：层方程的直接写法，只作对照（见 direct.py）。jrec：第 3.6 节。trees：第 9.1 节。sets：第 9.2 节的语义。coll：第 9.3 节。
ztax：定理 B 的语法一级，假设只有 lt 与 (N1)。zt…：再加 Φ^set 与 Φ 的等价和端到端的定理 B（MAINZ、ThmB、ConZ、ThmB2；MAINZ0 是闭命题）。
最后一行：没有报错、留下的假设恰是表中所列、所说的结论都已声明，才打印 RESULT: as stated。"""
import os, sys, time, traceback
N_ = 'ix lt kd pd N0a N0b N1 N2 N3a N3b N3c'; X_ = 'X cmpX nfX cdX dcX hX1 hX2 hX3 hX4'
A_ = 'axS PHI_iff MAIN ThmA Con ThmA2'; B_ = 'axSZ PHI_same PHIz_sat PHI_tr MAINZ ThmB ConZ ThmB2'; T_ = 'lay_eqg lay_eq U1 U2 U3 J1 J2 J3 T0 T3 T4a T4b T4c T5 T6 T7 T8'
MODES = {   # 目标: (载入的模块, 记号系统, 是否用证明无关性, 应留下的假设, 应声明的结论)
    'abstract': ('reduce', '', 1, N_, T_), 'omega': ('reduce', 'omega', 1, '', T_), 'eps0': ('reduce', 'eps0', 1, '', T_), 'eps1': ('reduce', 'eps1', 1, '', T_), 'gam0': ('reduce', 'gam0', 1, '', T_),
    'logic': ('phi3', '', 1, N_, A_), 'logicn': ('phi3', 'omega', 1, '', A_ + ' MAIN0'), 'logic0': ('phi3', 'eps0', 1, '', A_ + ' MAIN0'), 'logic1': ('phi3', 'eps1', 1, '', A_ + ' MAIN0'), 'logicg': ('phi3', 'gam0', 1, '', A_ + ' MAIN0'),
    'direct': ('direct', 'omega', 1, '', 'lay_direct'), 'trunc': ('trunc', '', 1, N_ + ' p0 H0 H1', 'M0a M1 M2 M3a'), 'trees': ('trees2', '', 1, '', 'L123 L4 L5'), 'sets': ('vsets3', '', 1, 'lt N1', 'F_eqg F_eq Z7'), 'ztax': ('zax', '', 1, 'lt N1', 'axSZ ThmB ConZ ThmB2'),
    'zt': ('zmain', '', 1, N_, B_), 'ztn': ('zmain', 'omega', 1, '', B_ + ' MAINZ0'), 'zt0': ('zmain', 'eps0', 1, '', B_ + ' MAINZ0'), 'zt1': ('zmain', 'eps1', 1, '', B_ + ' MAINZ0'), 'ztg': ('zmain', 'gam0', 1, '', B_ + ' MAINZ0'),
    'closure': ('epsx2', '', 0, X_, 'X1 X2'), 'gamma': ('gam4', '', 0, X_, 'G1 G2 kfix'), 'jrec': ('jrec', '', 0, '', 'J_succ J_lim layS_succ layS_lim scpd'), 'coll': ('coll', '', 0, '', 'P93a BColl Repl_of_desc')}
def main(which, out=None):
    import kernel as K
    if out: import export; export.attach()
    mod, sys_, pi, hyp, concl = MODES[which]; os.environ['NOTATION'] = sys_; K.OPT['PI'] = bool(pi)
    real, used, last = K.define, [], [0]
    def logged(name, ty, val, thm=False):        # 记录哪些声明的检查用到证明无关性
        r = real(name, ty, val, thm)
        if K.STAT['pi'] > last[0]: used.append(name)
        last[0] = K.STAT['pi']; return r
    K.define = logged; t0 = time.time(); __import__(mod); E = K.ENV; ass = [n for n, e in E.items() if e.get('assumed')]
    print('%s：定理 %d，定义 %d，用时 %.1f s，证明无关性%s' % (which, sum(1 for e in E.values() if e.get('thm')), sum(1 for e in E.values() if e.get('val') is not None), time.time() - t0, '开' if pi else '关'))
    print('  留下的假设：', ' '.join(ass) or '没有'); print('  检查时用到证明无关性的声明：', ' '.join(used) or '没有')
    miss = [n for n in concl.split() if not E.get(n, {}).get('thm')]
    if miss: print('  没有声明：', miss)
    if out: export.write(out)
    return sorted(ass) == sorted(hyp.split()) and not miss
if __name__ == '__main__':
    if len(sys.argv) not in (2, 3) or sys.argv[1] not in MODES: print(__doc__); print('目标：', ' '.join(MODES)); sys.exit(2)
    try: ok = main(*sys.argv[1:])
    except Exception: traceback.print_exc(); ok = False
    sys.stderr.flush(); print('RESULT: as stated' if ok else 'RESULT: FAILED'); sys.exit(0 if ok else 1)
