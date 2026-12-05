"""Check the four analytic target charts against the valuation-two residue screen."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path


ROOT = Path(__file__).resolve().parent


def check_mounting(positions, mounting):
    exact = positions['EXACT']
    start, end, (_, normal) = positions['FIXED']['direct']['geometry'](Q(3, 14), mounting, exact['core'])
    dot, cross = exact['dot'], exact['cross']
    h, w, nu = (dot(end, axis) for axis in (start, cross(start, normal), normal))
    reduce = positions['reduce']
    assert reduce(h, 8) == 4 and reduce(w, 2) == 1 and reduce(nu, 32) == 16
    previous = positions['target_words'](h, w, nu, 128)
    odd_first = {word for word in previous if word[0][0] % 2}

    computed = set()
    for control, antipode, radius_sign in product(range(0, 16, 4), (-1, 1), (-1, 1)):
        cosine, sine = (antipode*x for x in exact['cosine_sine'](Q(control)))
        k, last_sine = h*cosine+w*sine, h*sine-w*cosine
        square = reduce(1+(nu/k)**2, 64)
        root, = [value for value in range(1, 32, 4) if value*value % 64 == square]
        radius_ratio = radius_sign*root
        middle_cosine = pow(radius_ratio, -1, 32)
        middle_sine = reduce(-nu/k, 32)*middle_cosine % 32
        last_cosine = reduce(k, 32)*radius_ratio % 32
        word = ((reduce(cosine, 32), reduce(sine, 32)), (middle_cosine, middle_sine),
                (last_cosine, reduce(last_sine, 32)))
        computed.add(word)
    assert computed == odd_first and len(computed) == 16
    print(f'Mounting {mounting:+d}: all sixteen odd-first target words come from the four analytic charts.')


if __name__ == '__main__':
    positions = run_path(str(ROOT/'waist-three-five-dyadic-positions.py'))
    for mounting in (-1, 1):
        check_mounting(positions, mounting)
