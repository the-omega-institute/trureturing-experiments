"""A periodic monotone trace with nonzero curl in all three coordinates."""

from math import pi

import numpy as np


def constitutive(k):
    z = k*(2+k)+k/(1+k)
    energy = 9+12*k+3*k*(2+k)/(1+k)**2
    return z, energy


def energy_from_z(z):
    lower = np.zeros_like(z)
    upper = np.maximum(1.0, np.sqrt(z))
    for _ in range(44):
        midpoint = (lower+upper)/2
        below = constitutive(midpoint)[0] < z
        lower = np.where(below, midpoint, lower)
        upper = np.where(below, upper, midpoint)
    return constitutive((lower+upper)/2)[1]


def solve(cells, alpha, beta, gamma):
    points = np.arange(cells)*2*pi/cells
    x, y, z = np.meshgrid(points, points, points, indexing="ij", sparse=True)
    potential = 12*(alpha**2*np.cos(x)**2+beta**2*np.cos(y)**2+
                    gamma**2*np.cos(z)**2)
    shift = [3*gamma*np.sin(z),3*alpha*np.sin(x),3*beta*np.sin(y)]
    h = 2*pi/cells
    barrier = -np.sqrt(9+potential)
    values = barrier.copy()

    def stencil(center, neighbors):
        squared = np.zeros_like(center)
        for dimension, (left, right) in enumerate(neighbors):
            component = np.maximum(
                0, np.maximum((center-left)/h-shift[dimension],
                              (center-right)/h+shift[dimension]))
            squared += component*component/36
        return squared

    def adjacency(table):
        return [(np.roll(table,1,axis=i),np.roll(table,-1,axis=i))
                for i in range(3)]

    for iteration in range(1, 801):
        neighbors = adjacency(values)
        low = np.zeros_like(values)
        high = 1+np.sqrt(stencil(barrier,neighbors))
        for _ in range(45):
            k = (low+high)/2
            moment, energy = constitutive(k)
            midpoint = -np.sqrt(potential+energy)
            below = moment < stencil(midpoint,neighbors)
            low = np.where(below,k,low)
            high = np.where(below,high,k)
        new = -np.sqrt(potential+constitutive((low+high)/2)[1])
        assert np.max(new-values) < 3e-12
        diff = np.max(np.abs(new-values))
        values = new
        if diff < 2e-13:
            break
    else:
        raise RuntimeError("monotone iteration failed to converge")
    moment = stencil(values,adjacency(values))
    residual = np.max(np.abs(energy_from_z(moment)+potential-values**2))
    assert np.max(values-barrier) < 1e-12
    assert np.min(-values) >= 3-1e-12
    return values, moment, residual, iteration


def main():
    previous = None
    for cells in (8, 16, 32, 64):
        values, momentum, residual, iterations = solve(cells,0.12,0.09,0.07)
        difference = (np.max(np.abs(values[::2,::2,::2]-previous))
                      if previous is not None else float("nan"))
        print(f"N={cells:3d}: mean(-t)={-values.mean():.9f}, max z={momentum.max():.9f}, "
              f"residual={residual:.3g}, shared-node diff={difference:.4g}, iterations={iterations}")
        assert residual < 1e-8
        previous = values


if __name__ == "__main__":
    main()
