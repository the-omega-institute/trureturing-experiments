"""独立核对 30：重建与重抽的产物同作者存档逐字节比较。
    python3 r30_repro.py 作者的check目录 作者的run_ids.txt
auth/ 里的产物由作者源码的副本重新跑出：top35s.bin（mk_boxes.sh）、run/acc_起_止.f64（cert 的四段）、xbar_re.f64（pairs）。
"""
import glob, hashlib, os, re, sys
C, ids = sys.argv[1], open(sys.argv[2]).read(); bad = 0
def rep(ok, text):
    global bad
    bad += not ok; print(f"[{'ok' if ok else 'FAILED'}]   {text}", flush=True)
h = hashlib.sha256()
with open('auth/top35s.bin', 'rb') as f:
    for b in iter(lambda: f.read(1 << 24), b''): h.update(b)
rep(h.hexdigest() in ids, f'顶层盒清单的 sha256 {h.hexdigest()[:16]}… 出现在作者的运行记录里')
B = open(os.path.join(C, 'base_points.f64'), 'rb').read(); nb = np_ = 0
for p in sorted(glob.glob('auth/run/acc_*.f64'), key=lambda s: int(re.findall(r'_(\d+)_', s)[0])):
    a, b = map(int, re.findall(r'acc_(\d+)_(\d+)', p)[0]); d = open(p, 'rb').read(); i = B.find(d); nb += b - a; np_ += len(d) // 80
    rep(i >= 0 and i % 80 == 0 and len(d) % 80 == 0, f'盒 {a}..{b - 1}：{len(d) // 80} 点，与 base_points.f64 第 {i // 80} 行起的一段逐字节相同')
rep(nb == 42091 and np_ == 5784, f'合计 {nb} 个盒（{100 * nb / 1093061:.2f}%），{np_} 点')
rep(open('auth/xbar_re.f64', 'rb').read() == open(os.path.join(C, 'xbar.f64'), 'rb').read(), '配对一步重跑：xbar 逐字节相同')
rep(open('auth/pairs_re.txt', 'rb').read() == open(os.path.join(C, 'pairs_out.txt'), 'rb').read(), '配对一步重跑：文字输出逐字节相同')
print('RESULT: as stated' if not bad else 'RESULT: FAILED'); sys.exit(bad > 0)
