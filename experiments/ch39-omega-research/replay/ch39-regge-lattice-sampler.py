"""Explore the physical squared-edge Regge shape law on the full periodic lattice."""

import argparse
from itertools import combinations, permutations, product
from math import factorial, pi

import numpy as np


def triangulation():
    sites = list(product(range(4), repeat=4))
    ranks = {site: i for i, site in enumerate(sites)}
    maps = []
    groups = [[] for _ in range(15)]
    for site in sites:
        for steps in permutations(range(4)):
            path = [site]
            for axis in steps:
                nxt = list(path[-1])
                nxt[axis] = (nxt[axis] + 1) % 4
                path.append(tuple(nxt))
            # Reserve a sentinel at the end of the edge vector for the diagonal.
            edges = np.full((5, 5), 3840, dtype=np.int32)
            for i, j in combinations(range(5), 2):
                mask = sum(1 << k for k in steps[i:j])
                owner = ranks[path[i]]
                edges[i, j] = edges[j, i] = (mask - 1) * 256 + owner
                groups[mask - 1].append((len(maps), owner))
            maps.append(edges)
    maps = np.array(maps)
    layers = []
    for rows in groups:
        cells, owners = np.array(rows).T
        assert len(set(cells)) == len(cells)
        assert len(set(owners)) == 256
        layers.append((cells, owners, maps[cells]))
    return sites, maps, layers


def geometry(edges):
    gram = (edges[:, 0, 1:, None] + edges[:, 0, None, 1:] - edges[:, 1:, 1:]) / 2
    determinant = np.linalg.det(gram)
    cutoff = edges.max(axis=(1, 2))**4 / 16
    return gram, determinant, cutoff


def curvature(q, maps):
    edges = q[maps]
    gram, det, cutoff = geometry(edges)
    np.linalg.cholesky(gram)
    assert np.all(det >= cutoff)
    volume = np.sqrt(det).sum() / 24
    change = np.vstack((-np.ones(4), np.eye(4)))
    normals = change @ np.linalg.inv(gram) @ change.T
    action = 0.
    for i, j in combinations(range(5), 2):
        a, b, c = sorted(set(range(5)) - {i, j})
        valence = factorial(b-a)*factorial(c-b)*factorial(5-c+a)
        x, y, z = edges[:, a, b], edges[:, a, c], edges[:, b, c]
        area = np.sqrt(4*x*y - (x+y-z)**2)/4
        cosine = -normals[:, i, j] / np.sqrt(normals[:, i, i]*normals[:, j, j])
        action += (area*(2*pi/valence - np.arccos(cosine))).sum()
    return action/np.sqrt(volume), volume


def initial(sites, profile):
    q = np.zeros(3841)
    levels, amplitude = {
        'equilateral': ([1, 1, 1, 1], 0),
        'positive': ([1, 1.3, 1.475, 1.2], .11),
        'negative': ([1, 1, .3242533, 1], 0),
    }[profile]
    for mask in range(1, 16):
        j = mask.bit_count()
        for i, site in enumerate(sites):
            q[256*(mask-1)+i] = levels[j-1]*(1+amplitude*(-1)**sum(site)*(1+(-1)**j))
    return q


def sample(seed, profile, sweeps, thin, width):
    sites, maps, layers = triangulation()
    rng = np.random.Generator(np.random.PCG64(seed))
    q = initial(sites, profile)
    start, volume = curvature(q, maps)
    bounds = {'positive': (2.23, 2.231), 'negative': (-153.826, -153.825),
              'equilateral': (-20.281, -20.280)}
    assert bounds[profile][0] < start < bounds[profile][1]
    q *= np.sqrt(1920 / volume)
    volumes = np.sqrt(geometry(q[maps])[1])/24
    print('sweep,T,volume,acceptance')
    print(f'0,{start:.11g},1920,0', flush=True)
    accepted = 0
    for sweep in range(1, sweeps+1):
        for layer in rng.permutation(15):
            cells, owners, local_map = layers[layer]
            begin = 256 * layer
            block = q[begin:begin+256]
            previous = block.copy()
            delta = rng.uniform(-width, width, 256)
            block[:] = previous * np.exp(delta)
            _, det, cutoff = geometry(q[local_map])
            assert np.isfinite(det).all()
            invalid = np.bincount(owners, det < cutoff, minlength=256) > 0
            proposal = np.sqrt(np.maximum(0, det))/24
            cost = np.bincount(owners, proposal-volumes[cells], minlength=256)
            keep = ~invalid & (np.log(rng.random(256)) < delta-cost)
            accepted += np.count_nonzero(keep)
            block[~keep] = previous[~keep]
            volumes[cells] = np.where(keep[owners], proposal, volumes[cells])
        radial = rng.gamma(1920.)
        factor = radial / volumes.sum()
        q *= np.sqrt(factor)
        volumes *= factor
        if sweep % thin == 0:
            shape, volume = curvature(q, maps)
            assert abs(volume-radial) < 1e-8
            print(f'{sweep},{shape:.11g},{volume:.11g},{accepted/(3840*thin):.7f}', flush=True)
            accepted = 0


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('profile', choices=['positive', 'negative', 'equilateral'])
    parser.add_argument('seed', type=int)
    parser.add_argument('--sweeps', type=int, default=2048)
    parser.add_argument('--thin', type=int, default=8)
    parser.add_argument('--width', type=float, default=.2)
    args = parser.parse_args()
    assert args.sweeps > 0 and args.thin > 0 and args.width > 0
    sample(args.seed, args.profile, args.sweeps, args.thin, args.width)
