#!/usr/bin/env python3
"""r19 的附加条件核对（精确有理数），只依据 s17 PROOF.md 第 1、3、4 节与 s15 PROOF.md 第 1、2、5 节的文字。

用法：python3 -I side19.py PARAMS [CERTDIR]
  PARAMS：s17 的 params17.txt 格式（名 ca cb kappa xlo W LamW Theta g，各为分子 分母）。
  CERTDIR：可选，cert15 输出目录；给出时核对每个矩形的 PASS 片覆盖 [c_a,c_b] x [0, W/4]。
判定全部用 fractions.Fraction；只有 Lambda_W - 1/U_c(c_a) 的报告值用 mpmath（50 位），不参与判定。
"""
import os, re, sys
from fractions import Fraction as F
from math import floor, ceil

def dyadic(q):
    d = q.denominator
    return d & (d - 1) == 0

def vs(U):
    return F(1, 4) * (1 - U) ** 2 + U ** 2

def omega(c, U):
    s = vs(U)
    return 2 * c * s + (1 - c) * s * s - (1 + c) * U

def xplus_floor256(c):
    # 最大的整数 i，使 x=i/256 满足 c(2+3x)-1-4x^2 >= 0 且 x >= 3c/8
    best = None
    for i in range(0, 257):
        x = F(i, 256)
        if x >= F(3, 8) * c and c * (2 + 3 * x) - 1 - 4 * x * x >= 0:
            best = i
    return best

def Gamma(c):
    return c * c * (1 - c * c) ** 2 / ((1 + c * c) * (1 + 4 * c * c))

def read_params(fn):
    rows = []
    for line in open(fn):
        t = line.split()
        if not t:
            continue
        v = list(map(int, t[1:]))
        q = [F(v[2 * i], v[2 * i + 1]) for i in range(8)]
        rows.append(dict(name=t[0], ca=q[0], cb=q[1], k=q[2], xlo=q[3], W=q[4], LW=q[5], TH=q[6], g=q[7]))
    return rows

def Uc_inv(c):
    import mpmath as mp
    mp.mp.dps = 50
    cc = mp.mpf(c.numerator) / c.denominator
    f = lambda U: 2 * cc * (mp.mpf(1) / 4 * (1 - U) ** 2 + U ** 2) + (1 - cc) * (mp.mpf(1) / 4 * (1 - U) ** 2 + U ** 2) ** 2 - (1 + cc) * U
    U = mp.findroot(f, (mp.mpf('0.0001'), mp.mpf(1) / 5), solver='bisect')
    return 1 / U

def main():
    rows = read_params(sys.argv[1])
    certdir = sys.argv[2] if len(sys.argv) > 2 else None
    ok_all = True
    mins = {}
    def rec(key, val, name):
        if key not in mins or val < mins[key][0]:
            mins[key] = (val, name)
    print('name ca cb k kmax k/kmax Theta g xlo(j) W LW | omega_ca(1/LW) LW-1/Uc(ca) start lemB bx c_a-xlo')
    for i, r in enumerate(rows):
        ca, cb, k, xlo, W, LW, TH, g = (r[s] for s in ('ca', 'cb', 'k', 'xlo', 'W', 'LW', 'TH', 'g'))
        errs = []
        # 1. 二进有理、范围
        for nm in ('k', 'xlo', 'W', 'LW', 'TH', 'g'):
            if not dyadic(r[nm]):
                errs.append(f'{nm} not dyadic')
        if not (0 < ca < cb < 1): errs.append('c range')
        if not k > 1: errs.append('k<=1')
        if k.denominator != 1: errs.append('k not integer (rule)')
        if not g > 1: errs.append('g<=1')
        if not TH > 0: errs.append('TH<=0')
        # 2. 窗口
        om = omega(ca, 1 / LW)
        if not LW > 5: errs.append('LW<=5')
        if not om >= 0: errs.append('omega<0')
        if not W >= 4 * (LW - 1 - 3 * xlo): errs.append('W too small')
        # 3. 起点与引理 B
        st = 1 - cb * cb - k * (1 - ca) ** 2
        lb = 2 * ca - (k - 1) * (1 - ca)
        if not st > 0: errs.append('start')
        if not lb > 0: errs.append('lemma B')
        # kappa 上界：min((1-cb^2)/(1-ca)^2, (1+ca)/(1-ca))，前者恒不大于后者
        k1 = (1 - cb * cb) / (1 - ca) ** 2
        k2 = (1 + ca) / (1 - ca)
        if not k1 <= k2: errs.append('identity k1<=k2 broken')
        if k2 - k1 != (cb - ca) * (ca + cb) / (1 - ca) ** 2: errs.append('identity')
        kmax = min(k1, k2)
        if not k < kmax: errs.append('k >= kmax')
        # 4. 引理 M
        bx = xlo * (ca * (2 + 3 * xlo) - 1 - 4 * xlo * xlo) / (1 + 4 * xlo * xlo)
        if not (0 < xlo < ca): errs.append('xlo range')
        if not bx >= 0: errs.append('bx<0')
        if not xlo >= F(3, 8) * cb: errs.append('xlo<3cb/8')
        # 5. 取法规则（与证明无关，只核对 s17 是否照所述规则取常数）
        rule = []
        i256 = xplus_floor256(ca)
        j = i256 - xlo * 256
        jexp = 4 if i < 46 else 2
        if j != jexp: rule.append(f'j={j}')
        n = LW * 4096
        if n.denominator != 1: rule.append('LW not n/4096')
        elif omega(ca, 1 / (LW - F(1, 4096))) >= 0: rule.append('LW not minimal')
        if W != F(ceil(256 * (LW - 1 - 3 * xlo)), 64): rule.append('W rule')
        if not (F(65, 128) <= TH <= F(17, 32) and 2048 % TH.denominator == 0): rule.append('Theta rule')
        gexp = F(1025, 1024) if i < 46 else F(65537, 65536)
        if g != gexp: rule.append('g rule')
        if errs: ok_all = False
        import mpmath as _mp; d = float(_mp.mpf(LW.numerator) / LW.denominator - Uc_inv(ca))
        rec('LW-5', LW - 5, r['name']); rec('omega', om, r['name']); rec('Wslack', W - 4 * (LW - 1 - 3 * xlo), r['name'])
        rec('start', st, r['name']); rec('lemB', lb, r['name']); rec('ca-xlo', ca - xlo, r['name']); rec('bx', bx, r['name'])
        rec('xlo-3cb/8', xlo - F(3, 8) * cb, r['name']); rec('kmax-k', kmax - k, r['name'])
        rec('LW-1/Uc(ca) [float]', d, r['name'])
        print(f"{r['name']} {ca} {cb} {k} {float(kmax):.4f} {float(k/kmax):.4f} {TH} {g} {xlo}({j}) {W} {LW} | "
              f"{float(om):.3e} {d:.3e} {float(st):.3e} {float(lb):.4f} {float(bx):.5f} {float(ca-xlo):.5f}"
              + (' ERR ' + ','.join(errs) if errs else '') + (' RULE ' + ','.join(rule) if rule else ''))
    # 6. 覆盖
    cov = True
    rs = sorted(rows, key=lambda r: r['ca'])
    if rs[0]['ca'] != F(619, 800) or rs[-1]['cb'] != F(39, 40): cov = False
    for a, b in zip(rs, rs[1:]):
        if a['cb'] != b['ca']: cov = False; print('gap/overlap', a['name'], b['name'])
    print('coverage of [619/800, 39/40]:', 'OK' if cov else 'FAIL')
    print('minima:')
    for kk, (v, nm) in mins.items():
        print(f'  {kk}: {v} ~ {float(v):.6g} ({nm})')
    ok_cert = True
    if certdir:
        ok_cert = certcov(rows, certdir)
    print('SIDE19', 'PASS' if (ok_all and cov and ok_cert) else 'FAIL')

def certcov(rows, d):
    """读 cert15 输出，核对每个矩形的 PASS 片（常数与 params 一致）覆盖 [c_a,c_b] x [0,W/4]。"""
    pat = re.compile(r'c in \[(\d+)/(\d+),(\d+)/(\d+)\] k=(\d+)/(\d+) TH=(\d+)/(\d+) rho=(\d+)/(\d+) xlo=(\d+)/(\d+) W=(\d+)/(\d+) LW=(\d+)/(\d+)')
    byrect = {r['name']: [] for r in rows}
    bad = []
    stats = {r['name']: dict(pieces=0, boxes=0, sec=0, depth=0) for r in rows}
    for fn in sorted(os.listdir(d)):
        if not fn.endswith('.out') or '.cap' in fn:
            continue
        txt = open(os.path.join(d, fn)).read()
        if '-> PASS' not in txt:
            continue
        name = fn.split('_')[0]
        r = next((x for x in rows if x['name'] == name), None)
        m = pat.search(txt)
        if r is None or m is None:
            bad.append(fn); continue
        v = list(map(int, m.groups()))
        q = [F(v[2 * i], v[2 * i + 1]) for i in range(8)]
        cons = (q[2] == r['k'] and q[3] == r['TH'] and q[4] == r['g'] and q[5] == r['xlo'] and q[6] == r['W'] and q[7] == r['LW'])
        clean = ('rc=0' in txt and 'failed 0,' in txt and 'MUTATION' not in txt and 'SUBBOX' not in txt and 'USIDE' not in txt
                 and 'CEX' not in txt)
        if not (cons and clean and r['ca'] <= q[0] < q[1] <= r['cb']):
            bad.append(fn); continue
        lm = re.search(r'l piece (\d+)/(\d+)', txt)
        lo, hi = (F(0), F(1)) if not lm else (F(int(lm.group(1)), int(lm.group(2))), F(int(lm.group(1)) + 1, int(lm.group(2))))
        byrect[name].append((q[0], q[1], lo, hi))
        bm = re.search(r'boxes evaluated (\d+), .* max depth (\d+), failed 0, (\d+)s -> PASS', txt)
        s = stats[name]; s['pieces'] += 1; s['boxes'] += int(bm.group(1)); s['sec'] += int(bm.group(3)); s['depth'] = max(s['depth'], int(bm.group(2)))
    ok = not bad
    if bad:
        print('rejected files:', bad)
    print('cert15 coverage per rectangle (c pieces x l pieces, exact):')
    for r in rows:
        P = byrect[r['name']]
        pts = sorted({r['ca'], r['cb']} | {p[0] for p in P} | {p[1] for p in P})
        pts = [x for x in pts if r['ca'] <= x <= r['cb']]
        rect_ok = bool(P)
        for a, b in zip(pts, pts[1:]):
            ls = sorted((lo, hi) for (c0, c1, lo, hi) in P if c0 <= a and b <= c1)
            cur = F(0)
            for lo, hi in ls:
                if lo <= cur:
                    cur = max(cur, hi)
            if cur < 1:
                rect_ok = False
        s = stats[r['name']]
        print(f"  {r['name']}: {'COVERED' if rect_ok else 'NOT COVERED'} pieces {s['pieces']} boxes {s['boxes']} sec {s['sec']} maxdepth {s['depth']}")
        ok = ok and rect_ok
    return ok

if __name__ == '__main__':
    main()
