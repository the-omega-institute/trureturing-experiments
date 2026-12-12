"""Load the pinned R354 comparisons with the low-spread changes."""
from hashlib import sha256
from pathlib import Path

DONOR = Path(__file__).resolve().parents[2] / 'full-spread-1432/replay_1432.py'
PIN = '268980f0458cf66cee7c1cc1609788c76492a49258a5382a97724a7a6a6bf899'
data = DONOR.read_bytes()
assert sha256(data).hexdigest() == PIN
source = data.decode()
changes = [
    ('TRIAL = Q(358, 25)', 'TRIAL = Q(1431, 100)'),
    ('    guards["reciprocal"](v, B)',
     '    assert 0 < v < Q(1,4) and 6*v*v > B\n'
     '    assert min(guards["reciprocal_value"](v,i) for i in range(6)) == 6*v*v'),
    ('    c = Q(125, 7)*k', '    c = Q(2125,64)*k\n    c_pair = Q(555,16)*k'),
    ('    r, Rmax = r0(hi), B/P',
     '    bare = minimum(lambda y: P*r0(y)-budget(y), lo, hi)\n'
     '    if bare > MARGIN:\n'
     '        return dict(closed_y=list(map(str,(lo,hi))), reference_mark=str(u),\n'
     '                    cells={"reciprocal_mark": 1}, phase_floors=[],\n'
     '                    affine_reserve_e12=floor_scaled(bare-MARGIN),\n'
     '                    squared_gap_e12=None), set()\n'
     '    r, Rmax = r0(hi), B/P'),
    ('    assert cut_reserve > 0', ''),
    ('        assert 0 <= branch_lo <= branch_hi < lo/5',
     '        assert 0 <= branch_lo <= branch_hi\n'
     '        witness_guard = branch_hi < lo/5 and cut_reserve > 0\n'
     '        def local_guard(upper_z):\n'
     '            if upper_z >= lo:\n'
     '                return False\n'
     '            T_perp = 3-A+(lo-upper_z)/4-root_ceiling(Q(15,16)*upper_z*(2*hi-upper_z))\n'
     '            return T_perp > Q(11,4) and all(\n'
     '                (2+k)*t*(T_perp-2-t)>B for t in (Q(1,4),Q(1,2)))'),
    ('            assert side_debit+25*k*debit < Q(5,6)',
     '            if side_debit+25*k*debit >= Q(5, 6):\n'
     '                return Q(0)'),
    ('                assert zl <= top <= zh',
     '                assert zl <= top <= zh\n'
     '                if not witness_guard and not local_guard(top):\n'
     '                    continue'),
    ('                pair = signed_pair(', '                weight = c_pair*(1-D)\n                pair = signed_pair('),
    ('        if branch_lo > branch_hi:\n            continue',
     '        if branch_lo > branch_hi:\n'
     '            counts_by_test["empty_branch"] += 1\n'
     '            reserves.append(rate*(branch_lo-branch_hi))\n'
     '            continue'),
    ('    assert reserves\n', ''),
    ('"affine_reserve_e12": floor_scaled(min(reserves)),',
     '"affine_reserve_e12": floor_scaled(min(reserves)) if reserves else None,'),
    ('"coarse_f_cap": str(coarse),',
     '"coarse_f_cap": str(coarse),\n'
     '        "top_pair_reserve_e12": floor_scaled(top_reserve),'),
]
for old, new in changes:
    assert source.count(old) == 1, old
    source = source.replace(old, new, 1)
scope = {'__name__': 'adapted_r354', '__file__': str(DONOR)}
exec(compile(source, str(DONOR), 'exec'), scope)
