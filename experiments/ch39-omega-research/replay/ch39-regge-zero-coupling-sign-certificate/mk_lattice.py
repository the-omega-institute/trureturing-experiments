"""Writes the two tables that ais/reg.h and check/checks.py read.

usage: python3 -B mk_lattice.py OUTDIR

OUTDIR/simp.i32  6144 rows of ten int32: the edge of each vertex pair of each four-simplex
OUTDIR/val.i32   ten int32: the valence of the hinge opposite to each vertex pair

The lattice is built by ../ch39-regge-zero-coupling-threshold.py.  The sha256 of both files is printed;
the runs recorded in check/ read files with
  simp.i32  3038db942118109fad6aa66b41749ae331a7f2d2b6abac312323a3f6570f23c9
  val.i32   7d6ade62d83d40f04aa5f31045277cb9e3bcea698729b33bf734d5b95ee03d86
"""
import hashlib
import importlib.util
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('zct', os.path.join(HERE, '..', 'ch39-regge-zero-coupling-threshold.py'))
zct = importlib.util.module_from_spec(spec)
spec.loader.exec_module(zct)

out = sys.argv[1]
sites, maps, verts = zct.build()
P = zct.PAIRS
simp = np.array([[maps[s, i, j] for i, j in P] for s in range(zct.N_SIMP)], dtype=np.int32)
val = np.array([zct.VALENCE[p] for p in P], dtype=np.int32)
simp.tofile(os.path.join(out, 'simp.i32'))
val.tofile(os.path.join(out, 'val.i32'))
want = {'simp.i32': '3038db942118109fad6aa66b41749ae331a7f2d2b6abac312323a3f6570f23c9',
        'val.i32': '7d6ade62d83d40f04aa5f31045277cb9e3bcea698729b33bf734d5b95ee03d86'}
ok = True
for name in ('simp.i32', 'val.i32'):
    h = hashlib.sha256(open(os.path.join(out, name), 'rb').read()).hexdigest()
    ok = ok and h == want[name]
    print(h, name, 'as recorded' if h == want[name] else 'DIFFERENT')
print('RESULT: as stated' if ok else 'RESULT: FAILED')
sys.exit(0 if ok else 1)
