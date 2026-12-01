"""同一第 34 枚方盒上的三挠中心色链。默认复算严格证书，--scan 浮点遍历。"""
import os

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

from argparse import ArgumentParser
from collections import Counter
from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, acb_mat, arb, ctx, fmpz_mat

ROOT = Path(__file__).resolve().parent
BASE = run_path(str(ROOT / "ch39-closed-five-link-three-clock38.py"))
N, STEPS, shift = (BASE[key] for key in ("N", "STEPS", "shift"))
ZERO = (0, 0, 0, 0)
TWISTS = tuple(product(range(3), repeat=4))
BITS = 42
SCALE = 1 << BITS
ROW_SCALE = 1 << 32
REPS = (("Q", 1, (1, -1), 1, 3), ("L", -3, (1, -1), 0, 1),
        ("u^c", -4, (0,), -1, 3), ("d^c", 2, (0,), -1, 3),
        ("e^c", 6, (0,), 0, 1))


def signed_twist(a, triality):
    return tuple(triality * j % 3 for j in a)


def weight_lines(a):
    for name, q, weights, triality, colors in REPS:
        assert (2 * triality + 3 * (len(weights) - 1) + q) % 6 == 0
        assert all((q+s) % 2 == 0 for s in weights)
        yield name, [((q+s)//2, signed_twist(a, triality)) for s in weights], colors


def integer_product(left, right):
    a, b = (fmpz_mat(v.tolist()) for v in left)
    c, d = (fmpz_mat(v.tolist()) for v in right)
    ac, bd = a*c, b*d
    real = ac-bd
    imag = (a+b)*(c+d)-ac-bd
    return real.entries(), imag.entries()


def weighted_product_norm(left, right, size):
    # 用整数平方根向上包住乘积的每个复绝对值。权重只由浮点运算提名。
    real, imag = integer_product(left, right)
    shift_bits = 2*BITS-32
    upper_entries = [(isqrt(x*x+y*y) >> shift_bits)+1
                     for x, y in zip(map(int, real), map(int, imag))]
    upper = np.array(upper_entries, dtype=np.int64).reshape(size, size)
    approximate = upper / ROW_SCALE
    weights = np.ones(size)
    for _ in range(20):
        weights = 1 + approximate @ weights
    weights = np.maximum(1, np.rint(10000*weights/weights.min())).astype(np.int64)
    w_min, w_max = int(weights.min()), int(weights.max())
    assert size*max(upper_entries)*w_max < 2**63
    row_sums = upper @ weights
    norm = max((arb(int(total))/(ROW_SCALE*int(w))).upper()
               for total, w in zip(row_sums, weights))
    return norm, arb(w_max)/w_min


def scaled_row_norm(parts):
    real, imag = map(np.abs, parts)
    assert len(real)*(int(real.max())+int(imag.max())) < 2**63
    return arb(int((real+imag).sum(axis=1).max()))/SCALE


class Experiment:
    def __init__(self):
        ctx.prec = 128
        ctx.threads = 1
        edges, sites = BASE["paths"]()
        assert len(edges) == 425 and len(sites) == 259
        self.sites = np.array(sites)
        ids = {x: i for i, x in enumerate(sites)}
        self.edges = [(ids[x], ids[shift(x, STEPS[j])], j, p, q)
                      for (x, j), (p, q) in edges.items()]
        lifts = (self.sites+6) % N-6
        assert all(tuple(lifts[j]-lifts[i]) == STEPS[k] for i, j, k, _, _ in self.edges)
        starts, ends, self.dirs, p, q = np.array(self.edges).T
        self.rows = 4*starts[:, None, None] + np.arange(4)[None, :, None]
        self.cols = 4*ends[:, None, None] + np.arange(4)[None, None, :]
        self.angles = BASE["prior"]["search"]["clocks"](34)
        self.angle_midpoints = p*float(self.angles[0]) + q*float(self.angles[1])
        _, raw = BASE["prior"]["original"]["source"]["transport"](None)
        self.hops = [acb_mat([[h[2*i, 2*j] for j in range(4)] for i in range(4)])
                     for h in raw]
        self.spin = [acb_mat(np.diag([1, 1, -1, -1]).tolist()),
                     *[1j*(h-h.conjugate().transpose()) for h in self.hops]]
        self.float_hops = np.array([h.tolist() for h in self.hops], dtype=complex)
        self.float_spin = np.array([h.tolist() for h in self.spin], dtype=complex)
        self.diff = (self.sites[:, None] - self.sites[None, :]) % N
        differences = lifts[:, None]-lifts[None, :]
        self.deltas, delta_ids = np.unique(differences.reshape((-1, 4)), axis=0,
                                           return_inverse=True)
        self.delta_ids = delta_ids.reshape((len(self.sites),)*2)
        self.grid = np.moveaxis(np.indices((N,)*4), 0, -1) * (2*np.pi/N)
        self.roots = [acb(0, 2*arb.pi()*j/(3*N)).exp() for j in range(3*N)]
        self.transform = acb_mat([[self.roots[3*(i*j % N)]/N for j in range(N)]
                                  for i in range(N)])

    def float_green(self, a):
        p = self.grid + np.array(a) * (2*np.pi/3)
        p = np.concatenate((p, -p.sum(axis=-1, keepdims=True)), axis=-1)
        sins = np.sin(p)
        scalar = 61/40 - np.cos(p).sum(axis=-1)
        norm2 = scalar**2 + np.sum((sins-sins.mean(axis=-1, keepdims=True))**2, axis=-1)
        symbols = np.concatenate((scalar[..., None], sins), axis=-1) / norm2[..., None]
        green = np.fft.ifftn(symbols, axes=(0, 1, 2, 3))
        selected = green[tuple(self.diff.transpose(2, 0, 1))]
        blocks = np.einsum("ijf,fst->isjt", selected, self.float_spin)
        return blocks.reshape(4*len(self.sites), -1)

    def float_defect(self, base, power, a):
        phases = np.exp(2j*np.pi/3 * np.array((*a, -sum(a))))
        change = phases[self.dirs] * (np.exp(1j*power*self.angle_midpoints)-1)
        hops = self.float_hops[self.dirs] * change[:, None, None]
        modified = base.copy()
        modified[self.rows, self.cols] += hops
        modified[self.cols, self.rows] += hops.conj()
        return modified

    def ball_blocks(self, a):
        # Fourier 核用周期字符。只有 Wilson 符号使用偏移后的动量。
        roots = self.roots
        entries = []
        for k in product(range(N), repeat=4):
            labels = [3*j+N*t for j, t in zip(k, a)]
            z = [roots[j % (3*N)] for j in (*labels, -sum(labels))]
            scalar = arb(61)/40 - sum(w.real for w in z)
            sins = [w.imag for w in z]
            mean = sum(sins)/5
            centered = [s-mean for s in sins]
            norm2 = scalar*scalar + sum(s*s for s in centered)
            assert norm2 > 0
            entries.extend(value/norm2 for value in (scalar, *sins))

        for _ in range(4):
            data = self.transform*acb_mat(N, N**3*6, entries)
            entries = [data[i, 6*((j*N+k)*N+l)+f]
                       for j, k, l, i in product(range(N), repeat=4) for f in range(6)]

        blocks = []
        for delta in self.deltas:
            x, y, z, w = delta % N
            offset = 6*(((x*N+y)*N+z)*N+w)
            block = sum((h*entries[offset+f] for f, h in enumerate(self.spin)), acb_mat(4, 4))
            # 在局部支撑的提升坐标上消去边中心相位，Green 块则带这项共轭。
            gauge = roots[N*(int(delta @ a) % 3)]
            blocks.append(block*gauge if a != ZERO else block)
        return blocks

    def ball_green(self, blocks):
        d = 4*len(self.sites)
        result = acb_mat(d, d)
        for (i, j), block_id in np.ndenumerate(self.delta_ids):
            block = blocks[block_id]
            for s, t in product(range(4), repeat=2):
                result[4*i+s, 4*j+t] = block[s, t]
        return result

    def ball_base(self, green):
        inverse = np.linalg.inv(np.array(green.tolist(), dtype=complex))
        candidate = acb_mat(((inverse + inverse.conj().T)/2).tolist())
        residual = -(green*candidate)
        for i in range(green.nrows()):
            residual[i, i] += 1
        norm = BASE["inf_norm"]
        error = norm(residual)
        assert error < arb("1e-8")
        return candidate, norm(candidate)*error/(1-error)

    def ball_defect(self, base, power, a):
        phases = [acb(0, 2*arb.pi()*(j % 3)/3).exp() for j in (*a, -sum(a))]
        values = {}
        modified = base*1
        for i, j, direction, p, q in self.edges:
            key = (direction, p, q)
            if key not in values:
                angle = power*(p*self.angles[0]+q*self.angles[1])
                values[key] = self.hops[direction]*phases[direction]*(acb(0, angle).exp()-1)
            hop = values[key]
            for s, t in product(range(4), repeat=2):
                modified[4*i+s, 4*j+t] += hop[s, t]
                modified[4*j+t, 4*i+s] += hop[s, t].conjugate()
        return modified

    def certify_baseline(self, green):
        base, error = self.ball_base(green)
        inertia = BASE["prior"]["inertia_gap"]
        free, gap = inertia(base)
        assert gap > error and free == [518, 518]
        print("自由 Schur 惯性与隙下界", free, (gap-error).lower().str(8), flush=True)
        indices = {0: 0}
        for power in (1, 2, 3):
            counts, gap = inertia(self.ball_defect(base, power, ZERO))
            strict_gap = gap-error
            assert strict_gap > 0
            indices[power] = counts[0]-free[0]
            if power == 2:
                assert strict_gap > arb(9)/100
            print("单位色线幂、惯性、指数、Schur 隙下界", power, counts, indices[power],
                  strict_gap.lower().str(8), flush=True)
        baseline = [sum(indices[abs(power)] for power, _ in lines)
                    for _, lines, _ in weight_lines(ZERO)]
        assert baseline == [3, 3, 0, 3, 3]
        print("单位色五表示", baseline, flush=True)

    def scattering_matrix(self, green):
        # T = (I+VG_0)^(-1)V。这里 V 是消去局部中心相位后的二倍荷改边。
        d = green.nrows()
        defect = self.ball_defect(acb_mat(d, d), 2, ZERO)
        v = np.array(defect.tolist(), dtype=complex)
        g = np.array(green.tolist(), dtype=complex)
        candidate = np.linalg.solve(np.eye(d)+v@g, v)
        real = np.rint(SCALE*candidate.real).astype(np.int64)
        imag = np.rint(SCALE*candidate.imag).astype(np.int64)
        assert int(abs(real).max()) < 2**53 and int(abs(imag).max()) < 2**53
        t = acb_mat((real/SCALE+1j*(imag/SCALE)).tolist())
        residual = defect*(green*t)+t-defect
        norm = BASE["inf_norm"]
        # (I+VG_0)^(-1) = I-V(G_0^(-1)+V)^(-1)。
        error = norm(residual)*(1 + norm(defect)*arb(d).sqrt()/(arb(9)/100))
        assert error < arb("1e-3"), error
        print("二倍荷矩阵 T 的误差上界", error.upper().str(10), flush=True)
        return (real, imag), error

    def quantize_difference(self, blocks, baseline):
        parts = np.empty((2, len(blocks), 4, 4), dtype=np.int64)
        for ix, (block, reference) in enumerate(zip(blocks, baseline)):
            for i, j in product(range(4), repeat=2):
                entry = block[i, j]-reference[i, j]
                for index, component in enumerate((entry.real, entry.imag)):
                    numerator = round(float(component)*SCALE)
                    assert abs(component-arb(numerator)/SCALE) < arb(1)/SCALE
                    parts[index, ix, i, j] = numerator
        d = 4*len(self.sites)
        return tuple(part[self.delta_ids].transpose(0, 2, 1, 3).reshape(d, d)
                     for part in parts)

    def certify(self):
        base_blocks = self.ball_blocks(ZERO)
        green = self.ball_green(base_blocks)
        self.certify_baseline(green)
        t, t_error = self.scattering_matrix(green)
        size = green.nrows()
        rounded_t_norm = scaled_row_norm(t)
        worst = arb(0)
        for a in TWISTS:
            if a == ZERO:
                continue
            delta = self.quantize_difference(self.ball_blocks(a), base_blocks)
            bound, weight_ratio = weighted_product_norm(delta, t, size)
            delta_norm = scaled_row_norm(delta)
            delta_error = arb(2*size)/SCALE
            bound += weight_ratio*(delta_error*rounded_t_norm
                                   + (delta_norm+delta_error)*t_error)
            assert bound < 1, (a, bound)
            worst = max(worst, bound.upper())
            print(a, "u^c 指数 0，范数上界", bound.upper().str(8), flush=True)
        print("严格排除", len(TWISTS), "最大范数上界", worst.str(8), flush=True)

    def scan(self):
        counts = Counter()
        hits = []
        for a in TWISTS:
            inverse = np.linalg.inv(self.float_green(a))
            base = (inverse + inverse.conj().T)/2
            free = np.count_nonzero(np.linalg.eigvalsh(base) < 0)
            indices = [int(np.count_nonzero(np.linalg.eigvalsh(
                self.float_defect(base, power, a)) < 0)-free) for power in (1, -1, 2)]
            q, d, u = indices
            counts[tuple(indices)] += 1
            print(a, "Q,d^c,u^c", *indices, flush=True)
            if q == d == u == 3:
                hits.append(a)
        print("扫描总数与分布", sum(counts.values()), sorted(counts.items()), flush=True)
        print("有色三项候选", hits, flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--scan", action="store_true")
    args = parser.parse_args()
    if args.scan:
        Experiment().scan()
    else:
        Experiment().certify()
