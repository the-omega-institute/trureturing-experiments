"""独立核对 25：顶层盒清单本身。盒两两不重叠（否则同一块质量会算两次），每个锥内点恰好落在一个盒里。
    python3 r25_boxes.py auth/top35s.bin w0long.f64 conepts.f64
坐标次序是作者的：0 AP,1 AB,2 AQ,3 AR,4 PB,5 PQ,6 PR,7 BQ,8 BR,9 QR；q_PQ=1，q_PR<=1。我的点按 PQ PR PA PB QR QA QB RA RB AB 存。
"""
import sys
import numpy as np
bad = 0
def rep(ok, text):
    global bad
    bad += not ok; print(f"[{'ok' if ok else 'FAILED'}]   {text}", flush=True)
T = np.fromfile(sys.argv[1]).reshape(-1, 20); lo, hi = T[:, :10], T[:, 10:]; n = len(T); K = [0, 1, 2, 3, 4, 6, 7, 8, 9]
rep(n == 1093061, f'{n} 个盒')
rep((lo[:, 5] == 1).all() and (hi[:, 5] == 1).all() and (hi[:, 6] <= 1).all(), 'q_PQ 恒为 1，q_PR 的上端不超过 1')
rep((lo >= 1 / 16 - 1e-12).all() and (hi <= 16 + 1e-12).all() and (lo[:, K] < hi[:, K]).all(), '每个盒都在 [1/16,16]^9 里，边长为正')
w = np.log(hi[:, K] / lo[:, K]); cw = np.array([1, .75, 1, 1, 1, 1, 1, 1, 1]); rep((w * cw).max() <= .35, f'对数宽（AB 方向乘 0.75）至多 {(w * cw).max():.4f}')
u = np.unique(T.round(12), axis=0); rep(len(u) == n, f'没有重复的盒（{len(u)} 个互不相同）')
MAPA = [5, 6, 0, 4, 9, 2, 7, 3, 8, 1]          # 我的第 k 个坐标是作者的第 MAPA[k] 个
R = [4, 1, 8, 7, 0, 6, 5, 3, 2, 9]              # 对换 A<->B、Q<->R：0<->4，2<->8，3<->7，5<->6，1 与 9 不动
LK, HK = np.ascontiguousarray(lo[:, K].T), np.ascontiguousarray(hi[:, K].T)
for f, m in ((sys.argv[2], 1500), (sys.argv[3], 1500)):
    P = np.fromfile(f).reshape(-1, 10); P = P[np.random.default_rng(25).permutation(len(P))[:m]]; A = np.empty_like(P); A[:, MAPA] = P
    sw = A[:, 6] > A[:, 5]; A[sw] = A[sw][:, R]; A /= A[:, [5]]; assert (A[:, 6] <= 1).all(); c = np.zeros(len(A), int)
    for i, p in enumerate(A[:, K]):
        k = np.flatnonzero((LK[0] <= p[0]) & (p[0] <= HK[0]))
        for j in range(1, 9): k = k[(LK[j][k] <= p[j]) & (p[j] <= HK[j][k])]
        c[i] = len(k)
    rep((c == 1).all(), f'{f}：{len(A)} 个点各恰好落在一个盒里（计数最小 {c.min()}，最大 {c.max()}）')
print('RESULT: as stated' if not bad else 'RESULT: FAILED'); sys.exit(bad > 0)
