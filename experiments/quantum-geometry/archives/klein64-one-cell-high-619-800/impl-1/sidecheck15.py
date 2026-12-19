# 精确有理数核对 cert15 各矩形的附加条件与覆盖（第 4 步）。用法: python3 sidecheck15.py C_LO C_HI [文件...]
# 默认读当前目录下全部 cert15_*.out（跳过 _TIMEOUT、_FAIL、_MUT），只接受结论行为 PASS、无 MUTATION、无 l 片的输出。
import sys, re, glob
from fractions import Fraction as Fr
from win import omega_exact

def parse(fn):
    txt = open(fn).read()
    m = re.search(r'c in \[(\d+)/(\d+),(\d+)/(\d+)\] k=(\d+)/(\d+) TH=(\d+)/(\d+) rho=(\d+)/(\d+) xlo=(\d+)/(\d+) W=(\d+)/(\d+) LW=(\d+)/(\d+)', txt)
    if not m: return None, 'no header'
    v = [int(t) for t in m.groups()]
    R = dict(ca=Fr(v[0], v[1]), cb=Fr(v[2], v[3]), k=Fr(v[4], v[5]), TH=Fr(v[6], v[7]), g=Fr(v[8], v[9]),
             xlo=Fr(v[10], v[11]), W=Fr(v[12], v[13]), LW=Fr(v[14], v[15]), fn=fn)
    if 'MUTATION' in txt: return None, 'mutation run'
    if 'l piece' in txt: return None, 'l piece (not used here)'
    if not re.search(r'failed 0, \d+s -> PASS', txt): return None, 'not PASS'
    if 'fine (P\') check on' not in txt or 'box contraction on' not in txt: return None, 'flags'
    return R, ''

def dyadic(q): d = q.denominator; return d & (d - 1) == 0

def checks(R):
    ca, cb, k, TH, g, xlo, W, LW = (R[t] for t in ('ca', 'cb', 'k', 'TH', 'g', 'xlo', 'W', 'LW'))
    eps_a = 1 - ca
    out = []
    out.append(('LW > 5', LW > 5, float(LW - 5)))
    om = omega_exact(ca, 1 / LW)       # omega_{c_a}(1/LW) >= 0  =>  1/LW <= U_c(c_a) <= U_c(c)
    out.append(('omega_{c_a}(1/LW) >= 0', om >= 0, float(om)))
    out.append(('W >= 4(LW-1-3xlo)', W >= 4 * (LW - 1 - 3 * xlo), float(W - 4 * (LW - 1 - 3 * xlo))))
    out.append(('k > 1', k > 1, float(k - 1)))
    out.append(('g > 1', g > 1, float(g - 1)))
    out.append(('TH > 0', TH > 0, float(TH)))
    s = 1 - cb * cb - k * eps_a * eps_a
    out.append(('1-c_b^2-k(1-c_a)^2 > 0', s > 0, float(s)))
    dd = 2 * ca - (k - 1) * eps_a
    out.append(('2c_a-(k-1)(1-c_a) > 0', dd > 0, float(dd)))
    out.append(('0 < xlo < c_a', 0 < xlo < ca, float(ca - xlo)))
    out.append(('xlo >= 3c_b/8', xlo >= Fr(3, 8) * cb, float(xlo - Fr(3, 8) * cb)))
    bx = xlo * (ca * (2 + 3 * xlo) - 1 - 4 * xlo * xlo) / (1 + 4 * xlo * xlo)
    out.append(('b_x >= 0', bx >= 0, float(bx)))
    out.append(('0 < c_a < c_b < 1', 0 < ca < cb < 1, float(cb - ca)))
    out.append(('dyadic constants', all(dyadic(R[t]) for t in ('k', 'TH', 'g', 'xlo', 'W', 'LW')), 0.0))
    return out

def main():
    clo, chi = Fr(sys.argv[1]), Fr(sys.argv[2])
    files = sys.argv[3:] or sorted(f for f in glob.glob('cert15_*.out') if not re.search(r'_(TIMEOUT|FAIL|MUT)', f))
    rects, ok = [], True
    for fn in files:
        R, why = parse(fn)
        if R is None: print('SKIP', fn, why); continue
        res = checks(R)
        bad = [n for n, b, _ in res if not b]
        if bad: ok = False
        print('%-44s [%s, %s] k=%s TH=%s g=%s xlo=%s W=%s LW=%s  %s' % (fn, R['ca'], R['cb'], R['k'], R['TH'], R['g'], R['xlo'], R['W'], R['LW'], 'OK' if not bad else 'BAD ' + ','.join(bad)))
        rects.append((R, res))
    # 最紧的几项
    names = [n for n, _, _ in rects[0][1]] if rects else []
    for i, n in enumerate(names):
        if n in ('dyadic constants', '0 < c_a < c_b < 1', 'k > 1', 'g > 1', 'TH > 0', 'LW > 5'): continue
        mn = min(rects, key=lambda z: z[1][i][2])
        print('  min %-28s %.6g  (%s)' % (n, mn[1][i][2], mn[0]['fn']))
    # c 的覆盖：按端点切成小区间，每个小区间要有一个含它的 PASS 矩形（每个矩形是整条 l 范围，无 l 片）
    pts = sorted({clo, chi} | {R['ca'] for R, _ in rects if clo < R['ca'] < chi} | {R['cb'] for R, _ in rects if clo < R['cb'] < chi})
    gaps = []
    for a, b in zip(pts, pts[1:]):
        cover = [R for R, _ in rects if R['ca'] <= a and b <= R['cb']]
        if not cover: gaps.append((a, b))
    print('elementary intervals', len(pts) - 1, 'uncovered', [(str(a), str(b)) for a, b in gaps])
    ok = ok and not gaps
    print('SIDECHECK', 'PASS' if ok else 'FAIL', 'on [%s, %s]' % (clo, chi))

main()
