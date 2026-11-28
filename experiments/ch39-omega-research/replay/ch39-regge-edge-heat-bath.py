"""Sample a full physical squared-edge conditional using a piecewise exponential envelope."""
from dataclasses import dataclass
from math import ceil, log, sqrt
from pathlib import Path
import runpy

import numpy as np

lattice = runpy.run_path(str(Path(__file__).with_name("ch39-regge-lattice-sampler.py")))


@dataclass
class EdgeStar:
    base_det: np.ndarray
    height_product: np.ndarray
    center: np.ndarray
    largest_fixed: np.ndarray

    @classmethod
    def from_cells(cls, q, maps, edge):
        # Reorder each simplex so that 0,1,2 form the opposite fixed triangle.
        positions = (maps == edge).any(axis=2)
        assert np.all(positions.sum(axis=1) == 2)
        order = np.argsort(positions, axis=1, kind="stable")
        edges = q[maps[np.arange(len(maps))[:, None, None], order[:, :, None], order[:, None, :]]]
        gram = (edges[:, 0, 1:, None] + edges[:, 0, None, 1:] - edges[:, 1:, 1:]) / 2
        base = gram[:, :2, :2]
        cross = gram[:, :2, 2:]
        projections = cross.swapaxes(1, 2) @ np.linalg.solve(base, cross)
        heights = gram[:, 2:, 2:].diagonal(axis1=1, axis2=2) - projections.diagonal(axis1=1, axis2=2)
        if not np.all(heights > 0):
            raise ValueError("Degenerate exterior simplex")
        center = edges[:, 0, 3] + edges[:, 0, 4] - 2 * projections[:, 0, 1]
        edges[:, 3, 4] = edges[:, 4, 3] = 0
        return cls(np.linalg.det(base), heights.prod(axis=1), center, edges.max(axis=(1, 2)))

    def determinants(self, value):
        return self.base_det * (self.height_product - ((value - self.center) / 2)**2)

    def valid(self, value):
        return value > 0 and np.all(self.determinants(value) >= np.maximum(self.largest_fixed, value)**4 / 16)

    def volume(self, value):
        return np.sqrt(self.determinants(value)).sum() / 24

    def interval(self, inside):
        if not self.valid(inside):
            raise ValueError("Expected a feasible starting edge")
        radii = 2 * np.sqrt(self.height_product)
        outer = (max(0., np.max(self.center - radii)), np.min(self.center + radii))
        ends = []
        for outside in outer:
            good = inside
            for _ in range(56):
                mid = (good + outside) / 2
                if self.valid(mid):
                    good = mid
                else:
                    outside = mid
            ends.append(good)
        if ends[0] >= ends[1]:
            raise ValueError("Zero-width conditional interval")
        return ends


class Conditional:
    def __init__(self, star, interval, pieces):
        if pieces < 1:
            raise ValueError("Expected at least one secant")
        self.star = star
        left, right = interval
        self.nodes = np.linspace(left, right, pieces + 1)
        self.values = np.array([star.volume(q) for q in self.nodes])
        self.diffs = np.diff(self.values)
        spans = np.abs(self.diffs)
        factors = np.ones_like(spans)
        np.divide(-np.expm1(-spans), spans, out=factors, where=spans != 0)
        low = np.minimum(self.values[:-1], self.values[1:])
        masses = np.diff(self.nodes) * np.exp(low.min() - low) * factors
        self.log_normalizer = log(masses.sum()) - low.min()
        self.cumulative = np.cumsum(masses / masses.sum())
        self.cumulative[-1] = 1.
        self.log_loss = len(star.center) * np.max(np.diff(self.nodes))**2 / 48

    def draw(self, rng):
        trials = 0
        while True:
            trials += 1
            j = np.searchsorted(self.cumulative, rng.random(), side="right")
            span = abs(self.diffs[j])
            u = rng.random()
            part = -np.log1p(u * np.expm1(-span)) / span if span else u
            frac = part if self.diffs[j] >= 0 else 1 - part
            t = self.nodes[j] + frac * (self.nodes[j+1] - self.nodes[j])
            chord = self.values[j] + frac * self.diffs[j]
            if rng.exponential() >= self.star.volume(t) - chord:
                return t, trials


def refresh_layer(q, layer, edges, rng, tol=log(2)):
    """Refresh 256 conditionally independent edges; tol bounds each log rejection loss."""
    if tol <= 0:
        raise ValueError("Expected a positive log loss")
    _, owners, maps = edges
    proposals = 0
    for owner in range(256):
        edge = layer * 256 + owner
        star = EdgeStar.from_cells(q, maps[owners == owner], edge)
        left, right = star.interval(q[edge])
        pieces = max(1, ceil((right-left) * sqrt(len(star.center)/(48*tol))))
        draw, trials = Conditional(star, (left, right), pieces).draw(rng)
        q[edge] = draw
        proposals += trials
    return proposals


def check():
    sites, maps, groups = lattice["triangulation"]()
    rng = np.random.default_rng(56101)
    # Compare with an independent Gram-determinant integrand, including all
    # incident simplices. Each draw below uses the same fixed exterior.
    for profile, layer in [("equilateral", 6), ("positive", 0), ("negative", 14)]:
        q = lattice["initial"](sites, profile)
        _, volume = lattice["curvature"](q, maps)
        q *= sqrt(1920 / volume)
        edge = 256 * layer
        _, owners, group_maps = groups[layer]
        cells = group_maps[owners == 0]
        star = EdgeStar.from_cells(q, cells, edge)
        cond = Conditional(star, star.interval(q[edge]), 8)
        left, right = cond.nodes[[0, -1]]
        def direct(t):
            local = q[cells]
            local[cells == edge] = t
            _, det, cutoff = lattice["geometry"](local)
            assert np.all(det >= cutoff * (1-1e-11))
            return np.sqrt(det).sum() / 24

        nodes, weights = np.polynomial.legendre.leggauss(64)
        pts = (left + right) / 2 + nodes * (right-left) / 2
        vol = np.array([direct(t) for t in pts])
        assert np.max(np.abs(vol - [cond.star.volume(t) for t in pts])) < 1e-10
        gap = vol - np.interp(pts, cond.nodes, cond.values)
        assert gap.min() > -1e-11 and gap.max() <= cond.log_loss + 1e-11
        weighted = weights * np.exp(vol.min() - vol)
        log_normalizer = log(weighted.sum() * (right-left) / 2) - vol.min()
        acceptance = np.exp(log_normalizer - cond.log_normalizer)
        assert np.exp(-cond.log_loss) - 1e-11 <= acceptance <= 1 + 1e-11
        mean = np.average(pts, weights=weighted)
        var = np.average((pts - mean)**2, weights=weighted)
        draws, trials = np.array([cond.draw(rng) for _ in range(8192)]).T
        assert np.all((left <= draws) & (draws <= right))
        assert abs(draws.mean() - mean) < 6 * sqrt(var / len(draws))
        observed = len(draws) / sum(trials)
        assert abs(observed - acceptance) < 6 * sqrt(acceptance * max(0., 1-acceptance) / len(draws)) + 1 / len(draws)
        print(f"{profile}: cells={len(cells)} interval=[{left:.7f},{right:.7f}] "
              f"guarantee={np.exp(-cond.log_loss):.7f} quadrature_acceptance={acceptance:.7f} acceptance={observed:.7f} "
              f"quadrature_mean={mean:.7f} sampled_mean={draws.mean():.7f}")
        proposals = refresh_layer(q, layer, groups[layer], rng)
        lattice["curvature"](q, maps)
        print(f"{profile}: 256 refreshed edges, {proposals} proposals, all 6144 simplices checked")


if __name__ == "__main__":
    check()
