#!/usr/bin/env python3
"""Check finite Fourier sampling and the conditional phase-volume estimate."""
import argparse
from fractions import Fraction
from hashlib import sha256
from math import cos, exp, log1p, pi, prod, sin, sqrt
from pathlib import Path

SOURCE = "radiation-areal-reciprocal-quantization"
DIGEST = "5d91a6b6c834db633c94de12cfc943df16c82158e49298f9bc27631a6080689a"


def check_frequencies():
    count = 0
    for n in range(1, 32):
        length = 2*n+1
        for k in range(-2*n, 2*n+1):
            assert (k % length == 0) == (k == 0)
            count += 1
        assert Fraction(length, length-1) > 1
    return count


def check_sampling():
    count = 0
    for n in (1, 2, 5, 10, 30):
        length = 2*n+1
        grid = [2*pi*j/length for j in range(length)]
        fine = [2*pi*j/8192 for j in range(8192)]
        for mean in (-5, 0, 3):
            for phase in (0.1, 1.2):
                def profile(x):
                    return mean+sum(cos(k*x+phase)/sqrt(k) for k in range(1,n+1))
                q = [profile(x) for x in grid]
                observed = 2*pi*sum(v*v for v in q)/length
                exact = 2*pi*mean*mean+pi*sum(1/k for k in range(1,n+1))
                assert abs(observed-exact) < 1e-9
                samples_exp = sum(exp(v) for v in q)/length
                assert abs(sum(q)-length*mean) < 1e-9
                bound = 2*length*log1p(samples_exp*exp(-mean))
                assert sum(abs(v-mean) for v in q) <= bound+1e-8
                integral = sum(exp(profile(x)) for x in fine)/len(fine)
                shifted = [sum(exp(profile(x+theta)) for x in grid)/length
                           for theta in fine[::32]]
                assert abs(sum(shifted)/len(shifted)-integral) < 1e-7*integral
                assert sum(value <= 2*integral for value in shifted)*2 >= len(shifted)
                count += 1
    return count


def check_conditional_momentum():
    count = 0
    samples = 8192
    grid = [2*pi*j/samples for j in range(samples)]
    for n in (1, 3, 7):
        for mean_q in (-4, 0, 3):
            q = [mean_q+0.2*cos(n*x)+0.3*sin(x) for x in grid]
            r = [exp(v) for v in q]
            for mean_p in (-8, 0, 4):
                p1 = [mean_p+cos(n*x) for x in grid]
                p2 = [mean_p-0.3*sin(n*x) for x in grid]
                u1 = [p/v for p,v in zip(p1,r)]
                u2 = [p/v for p,v in zip(p2,r)]
                f1 = [u-2*v/3 for u,v in zip(u1,q)]
                f2 = [u-2*v/3 for u,v in zip(u2,q)]
                tv1 = sum(abs(f1[i]-f1[i-1]) for i in range(samples))
                tv2 = sum(abs(f2[i]-f2[i-1]) for i in range(samples))
                for i in range(0,samples,32):
                    assert abs(p1[i]-p2[i]) <= (tv1+tv2)*r[i]+1e-9
                count += 1
    return count


def determinant(matrix):
    rows = [list(row) for row in matrix]
    value = Fraction(1)
    for j in range(len(rows)):
        pivot = next((i for i in range(j,len(rows)) if rows[i][j]), None)
        if pivot is None:
            return Fraction(0)
        if pivot != j:
            rows[j], rows[pivot] = rows[pivot], rows[j]
            value = -value
        entry = rows[j][j]
        value *= entry
        for i in range(j+1,len(rows)):
            scale = rows[i][j]/entry
            for k in range(j+1,len(rows)):
                rows[i][k] -= scale*rows[j][k]
            rows[i][j] = Fraction(0)
    return value


def check_weighted_difference():
    count=0
    for length in (3,5,9,17):
        for weights in ([Fraction(1)]*length,
                        [Fraction(i+1, i+2) for i in range(length)],
                        [Fraction((i%3)+1, i+1) for i in range(length)]):
            total=sum(weights)
            matrix = []
            for j in range(length-1):
                matrix.append([weights[j]*(int(k<j)-sum(weights[k+1:])/total)
                               for k in range(length-1)])
            assert abs(determinant(matrix)) == prod(weights)/total
            count += 1
    return count


def phase_volume_example():
    for n in (100, 1000, 10000, 100000):
        energy = 0.1*n
        base = energy*energy/(n*n)
        assert base < 1
        print("N =", n, "cell-volume base =", f"{base:.7g}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    args = parser.parse_args()
    assert sha256((args.source_directory/SOURCE/"README.md").read_bytes()).hexdigest() == DIGEST
    print("Pinned sources: 1")
    print("Exact discrete frequency checks:", check_frequencies())
    print("Configuration sampling fixtures:", check_sampling())
    print("Conditional momentum fixtures:", check_conditional_momentum())
    print("Weighted-difference determinant fixtures:", check_weighted_difference())
    phase_volume_example()


if __name__ == "__main__":
    main()
