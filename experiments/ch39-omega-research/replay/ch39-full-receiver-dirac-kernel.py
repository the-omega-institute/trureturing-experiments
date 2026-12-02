"""Exact parity and signed-index certificates for the labelled receiver space."""

from functools import cache
from hashlib import sha256
import json
from math import comb, factorial, prod


@cache
def partitions(size, cap):
    if size == 0:
        return ((),)
    return tuple(
        (first,) + rest
        for first in range(min(size, cap), 0, -1)
        for rest in partitions(size - first, first)
    )


def hooks(shape):
    return [
        width - col + sum(lower > col for lower in shape[row + 1:])
        for row, width in enumerate(shape)
        for col in range(width)
    ]


def valuation2(integer):
    return (integer & -integer).bit_length() - 1


def hook_content_odd(shape, b):
    numerator = sum(
        valuation2(b + col - row)
        for row, width in enumerate(shape)
        for col in range(width)
    )
    return numerator == sum(map(valuation2, hooks(shape)))


def jacobi_trudi_odd(shape, b):
    def complete_odd(degree):
        return degree >= 0 and (degree & (b - 1)) == 0

    rows = [
        sum(int(complete_odd(width - row + col)) << col for col in range(len(shape)))
        for row, width in enumerate(shape)
    ]
    pivots = {}
    for row in rows:
        while row:
            pivot = row.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = row
                break
            row ^= pivots[pivot]
        else:
            return False
    return True


@cache
def remove_box(shape):
    parents = []
    for row, width in enumerate(shape):
        if row + 1 < len(shape) and width == shape[row + 1]:
            continue
        shortened = shape[:row] + (width - 1,) + shape[row + 1:]
        parents.append(shortened if shortened[-1] else shortened[:-1])
    return tuple(parents)


def restrict_odd(odd):
    parents = set()
    for shape in odd:
        parents.symmetric_difference_update(remove_box(shape))
    return parents


def induce_odd(odd, size):
    return {
        shape for shape in partitions(size, size)
        if sum(parent in odd for parent in remove_box(shape)) % 2
    }


def stirling_parities(n, r):
    row = [1] + [0] * r
    for _ in range(n):
        row = [0] + [
            row[k - 1] ^ ((k % 2) * row[k])
            for k in range(1, r + 1)
        ]
    return row


def by_stirling(odd, r, exponent):
    result = set()
    restricted = odd
    for k, coefficient in enumerate(stirling_parities(exponent, r)):
        if coefficient:
            induced = restricted
            for size in range(r - k + 1, r + 1):
                induced = induce_odd(induced, size)
            result.symmetric_difference_update(induced)
        if k < r:
            restricted = restrict_odd(restricted)
    return result


def by_tensor_steps(odd, r, exponent):
    for _ in range(exponent):
        odd = induce_odd(restrict_odd(odd), r)
    return odd


def reduce_exponent(r, exponent):
    odd_count = (r + 1) // 2
    period = 1 << (odd_count - 1).bit_length()
    preperiod = r + 1 - odd_count
    if exponent < preperiod:
        return exponent
    return preperiod + (exponent - preperiod) % period


def specht_dimension(shape):
    return factorial(sum(shape)) // prod(hooks(shape))


def require(condition, explanation):
    if not condition:
        raise ValueError(explanation)


def s3_character_check():
    # Class order: identity, transposition, 3-cycle. Rows: (3), (2,1), (1,1,1).
    classes = [(1, 3, 3), (3, 1, 2), (2, 0, 1)]
    characters = {(3,): (1, 1, 1), (2, 1): (2, 0, -1), (1, 1, 1): (1, -1, 1)}
    for b in range(3, 10):
        shapes = partitions(3, 3)
        hook_odd = {shape for shape in shapes if hook_content_odd(shape, b)}
        jt_odd = {shape for shape in shapes if jacobi_trudi_odd(shape, b)}
        for n in range(10):
            direct = set()
            for shape, character in characters.items():
                numerator = sum(
                    size * fixed**n * b**cycles * coefficient
                    for (size, fixed, cycles), coefficient in zip(classes, character)
                )
                require(numerator % 6 == 0, "nonintegral S3 character inner product")
                if (numerator // 6) % 2:
                    direct.add(shape)
            require(
                by_stirling(hook_odd, 3, n)
                == by_tensor_steps(jt_odd, 3, reduce_exponent(3, n))
                == direct,
                f"S3 character mismatch at b={b}, n={n}",
            )


def compute_main():
    r, marks = 29, 609
    b, exponent = 19**marks, 21 * marks
    shapes = partitions(r, r)
    hook_odd = {shape for shape in shapes if hook_content_odd(shape, b)}
    jt_odd = {shape for shape in shapes if jacobi_trudi_odd(shape, b)}
    require(hook_odd == jt_odd, "initial Schur multiplicity parity mismatch")
    stirling_odd = by_stirling(hook_odd, r, exponent)
    reduced = reduce_exponent(r, exponent)
    tensor_odd = by_tensor_steps(jt_odd, r, reduced)
    require(stirling_odd == tensor_odd, "final multiplicity parity mismatch")
    weights = {shape: specht_dimension(shape) for shape in shapes}
    branching = {(): 1}
    for size in range(1, r + 1):
        branching = {
            shape: sum(branching[parent] for parent in remove_box(shape))
            for shape in partitions(size, size)
        }
    require(weights == branching, "hook and Young branching dimensions differ")
    require(sum(weight**2 for weight in weights.values()) == factorial(r),
            "Specht dimensions fail regular character check")
    return shapes, len(jt_odd), stirling_odd, weights, reduced


def unit_index_witness(odd, weights, r, b):
    hooks = {shape for shape in odd if len(shape) == r - shape[0] + 1}
    sign = (1,) * r
    require(sign in hooks, "sign representation must have odd multiplicity")
    require(comb(b, r) >= 17, "insufficient guaranteed sign multiplicity")
    residues = {shape: weights[shape] % r for shape in odd}
    require(
        all(residues[shape] == (r - 1 if (len(shape) - 1) % 2 else 1)
            for shape in hooks)
        and all(residues[shape] == 0 for shape in odd - hooks),
        "unexpected hook or nonhook dimension residue",
    )
    require(len(hooks) == 12, "unexpected count of odd hook multiplicities")
    # An even number of signed hook copies can give +1 modulo 29
    # only with at least 28 copies. Use 16 extra copies of the sign type.
    imbalances = {shape: 1 for shape in odd}
    for shape in hooks:
        imbalances[shape] = -1 if residues[shape] == 1 else 1
    imbalances[sign] = -17

    hook_index = sum(weights[shape] * imbalances[shape] for shape in hooks)
    regular = sorted((weights[shape] // r, shape) for shape in odd - hooks)
    regular_dimension = r * sum(weight for weight, _ in regular)
    target, remainder = divmod(regular_dimension + hook_index - 1, 2 * r)
    require(remainder == 0, "nonhook subset target must be integral")

    # Order by (dimension, partition). Reserve the first 32 small nonhooks.
    reserved = regular[:32]
    held_back = sum(weight for weight, _ in reserved) // 2
    residual = target - held_back
    negative_types = set()
    for weight, shape in reversed(regular[32:]):
        if weight <= residual:
            residual -= weight
            negative_types.add(shape)
    reserved_indices = (2, 4, 5, 10, 11, 12, 13, 14, 15, 17, 18, 19, 21, 22, 24, 25, 26, 27)
    require(sum(reserved[index][0] for index in reserved_indices) == residual + held_back,
            "reserved nonhook subset has wrong weight")
    negative_types.update(reserved[index][1] for index in reserved_indices)
    require(sum(weights[shape] // r for shape in negative_types) == target,
            "nonhook subset certificate fails")
    for shape in negative_types:
        imbalances[shape] = -1

    positive = sum(weights[shape] * delta for shape, delta in imbalances.items() if delta > 0)
    negative = -sum(weights[shape] * delta for shape, delta in imbalances.items() if delta < 0)
    require(positive - negative == 1, "signed grading misses index +1")
    require(positive + negative == sum(weights[shape] for shape in odd) + 16,
            "signed grading misses the lower bound")
    return {
        "odd_hook_multiplicities": len(hooks),
        "odd_hooks_of_dimension_1_mod_29": sum(residues[shape] == 1 for shape in hooks),
        "signed_hook_index": hook_index,
        "negative_nonhook_types": sum(delta < 0 for shape, delta in imbalances.items()
                                      if shape not in hooks),
        "negative_nonhook_scaled_weight": target,
        "kernel_positive": positive,
        "kernel_negative": negative,
        "minimum_kernel": positive + negative,
    }


def main():
    s3_character_check()
    shapes, initial_count, odd, weights, reduced = compute_main()
    kernel = sum(weights[shape] for shape in odd)
    require((len(shapes), initial_count, len(odd), kernel, reduced)
            == (4565, 136, 1150, 22406631069732323, 21),
            "unexpected main replay result")
    signed = unit_index_witness(odd, weights, 29, 19**609)
    odd_bytes = json.dumps(sorted(odd), separators=(",", ":")).encode("ascii")
    print(json.dumps({
        "partitions": len(shapes),
        "S3_character_cases": 70,
        "initial_odd_multiplicities": initial_count,
        "odd_multiplicities": len(odd),
        "odd_partitions_sha256": sha256(odd_bytes).hexdigest(),
        "reduced_tensor_exponent": reduced,
        "unrestricted_minimum_kernel": kernel,
        "one_positive_chirality_at_minimum_index": kernel,
        "unrestricted_minimum_with_three_geometric_modes": 3 * kernel,
        "cyclic_C29_minimum_kernel": 29,
        "internal_index_plus_one": signed,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
