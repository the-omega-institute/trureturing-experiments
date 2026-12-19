#!/usr/bin/env python3
"""按片顺序跑 cert15（单线程、一次一个进程），直到本次调用的时间预算用完。

用法：python3 -I drive.py STATE.json BUDGET_SEC [--init RECTS] [--mode SPLITMODE]

片 = (矩形, c 子段 [ca,cb]（精确有理数）, l 片 LSPLIT=i/n 或整条)。
- 每片先用 cap 秒跑；PASS 记下。
- FAIL（深度上限）或在完整 cap 内 TIMEOUT：c 段对半切（c 宽度 > 矩形宽度/MAXCSPLIT 时）；
  否则 cap 提到 BIGCAP；BIGCAP 仍 TIMEOUT 时把 l 对半切。
- 若 maxsec 被预算截短而 TIMEOUT，片保持待跑，下次调用重跑。
输出：runs/cert/<片名>.out；状态写回 STATE.json。
"""
import json, os, subprocess, sys, time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
CAP0 = 30
BIGCAP = 560
MAXCSPLIT = 64

def params():
    P = {}
    for line in open(os.path.join(HERE, 'params17_copy.txt')):
        t = line.split()
        if t:
            P[t[0]] = t[1:]
    return P

def piece_name(p):
    ca, cb = F(p['ca']), F(p['cb'])
    s = f"{p['rect']}_{ca.numerator}o{ca.denominator}_{cb.numerator}o{cb.denominator}"
    if p.get('L'):
        s += '_L' + p['L'].replace('/', 'o')
    if p.get('tag'):
        s += '_' + p['tag']
    return s

def run_piece(p, maxsec, mode, extra_env):
    ca, cb = F(p['ca']), F(p['cb'])
    out = os.path.join(HERE, 'runs', 'cert', piece_name(p) + '.out')
    env = dict(os.environ)
    env['SPLITMODE'] = str(mode)
    env.update(extra_env)
    env.pop('LSPLIT', None)
    if p.get('L'):
        env['LSPLIT'] = p['L']
    cmd = [os.path.join(HERE, 'runone.sh'), p['rect'], str(ca.numerator), str(ca.denominator),
           str(cb.numerator), str(cb.denominator), str(int(maxsec)), out]
    t0 = time.time()
    subprocess.run(cmd, env=env)
    dt = time.time() - t0
    txt = open(out).read()
    if '-> PASS' in txt and 'rc=0' in txt:
        st = 'PASS'
    elif '-> TIMEOUT' in txt:
        st = 'TIMEOUT'
    elif '-> FAIL' in txt:
        st = 'FAIL'
    else:
        st = 'ERROR'
    return st, dt, out

def main():
    state_f = sys.argv[1]
    budget = float(sys.argv[2])
    mode = 1
    extra = {}
    args = sys.argv[3:]
    if '--mode' in args:
        mode = int(args[args.index('--mode') + 1])
    if '--env' in args:
        for kv in args[args.index('--env') + 1].split(','):
            if kv:
                k, v = kv.split('=', 1)
                extra[k] = v
    P = params()
    if os.path.exists(state_f):
        S = json.load(open(state_f))
    else:
        rects = args[args.index('--init') + 1].split(',') if '--init' in args else sorted(P)
        S = {'pieces': [], 'log': []}
        for r in rects:
            a = P[r]
            S['pieces'].append({'rect': r, 'ca': str(F(int(a[0]), int(a[1]))), 'cb': str(F(int(a[2]), int(a[3]))),
                                'L': None, 'cap': CAP0, 'status': 'pending', 'tag': extra.get('TAG', '')})
    os.makedirs(os.path.join(HERE, 'runs', 'cert'), exist_ok=True)
    T0 = time.time()
    while True:
        pend = [p for p in S['pieces'] if p['status'] == 'pending']
        if not pend:
            break
        p = pend[0]
        rem = budget - (time.time() - T0)
        ms = min(p['cap'], rem - 30)
        if ms < 20:
            break
        st, dt, out = run_piece(p, ms, mode, extra)
        S['log'].append({'piece': piece_name(p), 'maxsec': ms, 'status': st, 'sec': round(dt, 1)})
        full = ms >= p['cap']
        if st == 'PASS':
            p['status'] = 'PASS'; p['out'] = os.path.relpath(out, HERE)
        elif st == 'ERROR':
            p['status'] = 'ERROR'; p['out'] = os.path.relpath(out, HERE)
        elif st == 'TIMEOUT' and not full:
            pass  # 预算截短，下次重跑
        else:
            # FAIL 或满 cap 的 TIMEOUT：先切 c，再提 cap，再切 l
            a = P[p['rect']]
            W = F(int(a[2]), int(a[3])) - F(int(a[0]), int(a[1]))
            ca, cb = F(p['ca']), F(p['cb'])
            p['status'] = 'split'; p['why'] = st; p['out'] = os.path.relpath(out, HERE)
            kids = []
            if st == 'TIMEOUT' and p['cap'] < 240:
                q = dict(p); q['cap'] = min(4 * p['cap'], 480); q['status'] = 'pending'; q.pop('why', None); q.pop('out', None)
                os.rename(out, out[:-4] + f".cap{p['cap']}.out"); p['out'] = os.path.relpath(out[:-4] + f".cap{p['cap']}.out", HERE)
                p['dup'] = 1
                kids.append(q)
            elif cb - ca > W / MAXCSPLIT:
                mid = (ca + cb) / 2
                for lo, hi in ((ca, mid), (mid, cb)):
                    kids.append({'rect': p['rect'], 'ca': str(lo), 'cb': str(hi), 'L': p['L'], 'cap': p['cap'],
                                 'status': 'pending', 'tag': p.get('tag', '')})
            elif p['cap'] < BIGCAP:
                q = dict(p); q['cap'] = BIGCAP; q['status'] = 'pending'; q.pop('why', None); q.pop('out', None)
                os.rename(out, out[:-4] + f".cap{p['cap']}.out"); p['out'] = os.path.relpath(out[:-4] + f".cap{p['cap']}.out", HERE)
                p['dup'] = 1
                kids.append(q)
            else:
                i, n = (0, 1) if not p['L'] else map(int, p['L'].split('/'))
                for j in (2 * i, 2 * i + 1):
                    kids.append({'rect': p['rect'], 'ca': p['ca'], 'cb': p['cb'], 'L': f'{j}/{2*n}', 'cap': BIGCAP,
                                 'status': 'pending', 'tag': p.get('tag', '')})
            idx = S['pieces'].index(p)
            S['pieces'][idx + 1:idx + 1] = kids
        json.dump(S, open(state_f, 'w'), indent=1)
        print(f"{piece_name(p)} maxsec={ms:.0f} -> {st} ({dt:.1f}s)", flush=True)
    json.dump(S, open(state_f, 'w'), indent=1)
    n = {}
    for p in S['pieces']:
        n[p['status']] = n.get(p['status'], 0) + 1
    print('summary', n, 'elapsed', round(time.time() - T0, 1))

if __name__ == '__main__':
    main()
