"""Prepare the 64 disjoint waist circles with two common added gates."""

from collections import deque
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from pathlib import Path
from runpy import run_path


waist = run_path(str(Path(__file__).with_name("orthogonal-native-waist-address-circles-replay.py")))
history = waist["history"]
catalogue = waist["full_clock"]["catalogue"]
action = history["action"]
multiply = history["multiply"]
conjugate = history["conjugate"]
one, axis_i, axis_j, axis_k = history["native"]["basis"]
dot = waist["dot"]
add = waist["add"]
scale = waist["scale"]

seed_gate = 7
bridge_numerator = add(one, axis_i)
left_words = {one: (), axis_i: (1, 14), axis_j: (2, 37), axis_k: (1, 22)}


def side_swap(address):
    left, right = divmod(address, 8)
    return 8 * right + left


def word_factors(word):
    left = right = one
    for address in word:
        a, b = catalogue[address]
        left, right = multiply(a, left), multiply(b, right)
    return left, right


def parity_bridge(circle):
    # Multiplication by (1+i)/sqrt(2) is represented by its rational
    # numerator together with the changed squared length.
    vectors = tuple(multiply(bridge_numerator, vector) for vector in circle[:4])
    return waist["Circle"](*vectors, 2 * circle.squared_normal_length)


def registered_circle(circle, left, right, orientation):
    vectors = tuple(action(left, right, vector) for vector in circle[:4])
    if orientation == -1:
        center, cosine, sine, axis = vectors
        vectors = (center, cosine, scale(-1, sine), axis)
    return waist["Circle"](*vectors, circle.squared_normal_length)


def coordinate_gate_parity():
    inv = scale(Q(1, 2), conjugate(bridge_numerator))
    bridge_conjugation = {}
    for address, (left, right) in enumerate(catalogue):
        rotated_left = multiply(multiply(bridge_numerator, left), inv)
        image = catalogue.index((rotated_left, right))
        assert (bin(image).count("1") - bin(address).count("1")) % 2
        bridge_conjugation[address] = image
    assert len(set(bridge_conjugation.values())) == 64
    return bridge_conjugation[seed_gate]


def selections_for(odd_gate, even_gate):
    options = {}
    for template_gate, orientation in product((odd_gate, even_gate), (1, -1)):
        left, right = catalogue[template_gate if orientation == 1 else template_gate ^ 63]
        for a, b in product(left_words, repeat=2):
            left_image = multiply(multiply(a, left), conjugate(a))
            right_image = multiply(multiply(b, right), conjugate(b))
            address = catalogue.index((left_image, right_image))
            word = left_words[a] + tuple(side_swap(letter) for letter in left_words[b])
            assert word_factors(word) == (a, b)
            options[address] = (template_gate == even_gate, orientation, a, b, word)
    assert len(options) == 64
    return options


@lru_cache(maxsize=1)
def native_graph():
    units = tuple(scale(sign, vector) for vector, sign in
                  product(history["native"]["basis"], (-1, 1)))
    units += tuple(tuple(Q(component, 2) for component in signs)
                   for signs in product((-1, 1), repeat=4))
    return {(a, b): tuple((multiply(left, a), multiply(right, b))
                          for left, right in catalogue)
            for a, b in product(units, repeat=2)}


@lru_cache(maxsize=None)
def guarded_native_words(start):
    graph = native_graph()
    normals = {state: action(*state, start) for state in graph}
    squared_length = dot(start, start)
    identity = (one, one)
    paths = {identity: ()}
    pending = deque([identity])
    while pending:
        source = pending.popleft()
        for address, target in enumerate(graph[source]):
            if target in paths:
                continue
            if 0 < dot(normals[source], normals[target]) < squared_length:
                paths[target] = paths[source] + (address,)
                pending.append(target)
    return paths


def main():
    even_gate = coordinate_gate_parity()
    options = selections_for(seed_gate, even_gate)
    forward = waist["advance"](seed_gate, axis_i)
    reverse = waist["advance"](seed_gate ^ 63, axis_i)
    center = scale(Q(1, 3), add(axis_i, add(forward, reverse)))
    seed = waist["Circle"](center, add(axis_i, scale(-1, center)),
                            add(forward, scale(-1, reverse)), add(axis_j, scale(-1, axis_k)), 1)
    waist["check_circle"](seed_gate, seed)
    # Reapplying this step uses the same skew generator. The ordered
    # center and axis are transported by a rotation of their plane.
    next_seed = waist["rotate_center"](seed, 1)
    assert dot(seed.center, next_seed.center) / dot(seed.center, seed.center) == Q(-1, 7)
    selected = []
    powers = []
    longest_word = 0
    longest_guarded_word = 0
    for address in range(64):
        even, orientation, a, b, word = options[address]
        template = seed
        for power in range(4 * address + 1):
            source = parity_bridge(template) if even else template
            candidate = registered_circle(source, a, b, orientation)
            if all(not waist["projection_may_hit"](candidate, old) for old in selected):
                waist["check_circle"](address, candidate)
                selected.append(candidate)
                powers.append(power)
                longest_word = max(longest_word, power + int(even) + len(word))
                input_normal = add(source.center, source.cosine)
                guarded = guarded_native_words(input_normal)[(a, b)]
                assert word_factors(guarded) == (a, b)
                longest_guarded_word = max(longest_guarded_word, power + int(even) + len(guarded))
                break
            template = waist["rotate_center"](template, 1)
        else:
            raise AssertionError(f"Could not prepare disjoint circle for address {address}")
    assert len(selected) == 64
    print("PASS. One reference mounting and two fixed added maps prepare 64 disjoint waist circles.")
    print(f"Largest number of applications of T: {max(powers)}. Longest word: {longest_word}.")
    print(f"Longest word with strictly acute native steps: {longest_guarded_word}.")
    print("PASS. The fixed quadratic bridge switches the guard parity and is used only at even addresses.")


if __name__ == "__main__":
    main()
