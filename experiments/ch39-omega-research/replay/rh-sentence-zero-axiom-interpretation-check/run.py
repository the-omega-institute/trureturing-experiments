"""用法：python3 -I run.py 文件.mini ...   依次细化并检查；任何一条被拒就以非零状态退出。"""
import os
import sys
import threading
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import elab
import kernel as K


def go(code):
    t0 = time.time()
    try:
        for p in sys.argv[1:]:
            r = elab.run(p, print)
            c = {}
            for x in r:
                c[x[0]] = c.get(x[0], 0) + 1
            print("%s: %s  (%.1fs)" % (os.path.basename(p), ", ".join("%s %d" % kv for kv in sorted(c.items())), time.time() - t0), flush=True)
        print("switches: ETA=%s PROOF_IRREL=%s; eta used %d, proof irrelevance used %d" % (K.ETA, K.PROOF_IRREL, K.STATS["eta"], K.STATS["pi"]))
        code.append(0)
    except (elab.ElabError, K.KernelError) as e:
        print("ERROR", p, e, flush=True)
        code.append(1)


if __name__ == "__main__":
    sys.setrecursionlimit(1000000)
    threading.stack_size(1 << 29)
    code = []
    th = threading.Thread(target=go, args=(code,))
    th.start()
    th.join()
    sys.exit(code[0] if code else 2)
