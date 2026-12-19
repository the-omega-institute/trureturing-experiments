#!/usr/bin/env python3
"""cert15 的变异检验：在原证书 PASS 的同一批片上，换一处常数或去掉一条约束重跑（限时）。
用法：python3 -I mut.py MUTATION RECT BUDGET_SEC [PER_PIECE_SEC]
MUTATION：now2 | thm1（Theta 降 1/2048）| khalf（kappa = floor(kmax/2)）| g10（g = 1025/1024）| none（对照）
输出：runs/mut/<MUTATION>_<片名>.out；汇总追加到 runs/mut/summary.txt。已有输出的片跳过。
"""
import json, os, re, subprocess, sys, time
from fractions import Fraction as F
from math import floor

HERE = os.path.dirname(os.path.abspath(__file__))

def params():
    P = {}
    for line in open(os.path.join(HERE, 'params17_copy.txt')):
        t = line.split()
        if t:
            v = list(map(int, t[1:]))
            P[t[0]] = [F(v[2 * i], v[2 * i + 1]) for i in range(8)]
    return P

def main():
    mut, rect, budget = sys.argv[1], sys.argv[2], float(sys.argv[3])
    per = float(sys.argv[4]) if len(sys.argv) > 4 else 45
    P = params()[rect]
    ca, cb, k, xlo, W, LW, TH, g = P
    env = dict(os.environ, SPLITMODE='1', CEX='1')
    if mut == 'now2':
        env.update(BIN='./src/cert15m', NOW2='1')
    elif mut == 'thm1':
        t = TH - F(1, 2048); env.update(TN=str(t.numerator), TD=str(t.denominator))
    elif mut == 'khalf':
        kmax = (1 - cb * cb) / (1 - ca) ** 2
        kk = floor(kmax / 2); env.update(KN=str(kk), KD='1')
    elif mut == 'g10':
        env.update(GN='1025', GD='1024')
    elif mut == 'none':
        pass
    else:
        sys.exit('bad mutation')
    S = json.load(open(os.path.join(HERE, 'runs', 'state_main.json')))
    pieces = [p for p in S['pieces'] if p['rect'] == rect and p['status'] == 'PASS']
    os.makedirs(os.path.join(HERE, 'runs', 'mut'), exist_ok=True)
    T0 = time.time()
    for p in pieces:
        a, b = F(p['ca']), F(p['cb'])
        name = f"{mut}_{rect}_{a.numerator}o{a.denominator}_{b.numerator}o{b.denominator}" + (('_L' + p['L'].replace('/', 'o')) if p['L'] else '')
        out = os.path.join(HERE, 'runs', 'mut', name + '.out')
        if os.path.exists(out):
            continue
        rem = budget - (time.time() - T0)
        if rem < per + 30:
            print('budget used; stop'); break
        e = dict(env)
        if p['L']:
            e['LSPLIT'] = p['L']
        t0 = time.time()
        subprocess.run([os.path.join(HERE, 'runone.sh'), rect, str(a.numerator), str(a.denominator), str(b.numerator),
                        str(b.denominator), str(int(per)), out], env=e)
        txt = open(out).read()
        st = 'PASS' if '-> PASS' in txt else 'TIMEOUT' if '-> TIMEOUT' in txt else 'FAIL' if '-> FAIL' in txt else 'ERROR'
        ncex = txt.count('COUNTEREXAMPLE')
        hdr = re.search(r'c in .*', txt).group(0) if re.search(r'c in .*', txt) else ''
        line = f"{name}: {st} cex_lines={ncex} {time.time()-t0:.1f}s | {hdr}"
        print(line, flush=True)
        open(os.path.join(HERE, 'runs', 'mut', 'summary.txt'), 'a').write(line + '\n')
        if st == 'FAIL' and os.environ.get('STOPFAIL'):
            print('first FAIL; stop'); break

if __name__ == '__main__':
    main()
