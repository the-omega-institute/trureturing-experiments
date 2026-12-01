"""Exclude a three-cell copy table using only its two heaviest atoms."""


def exclude_three_cells():
    scale = 4096

    def visit(lower, upper):
        while True:
            old_lower, old_upper = lower.copy(), upper.copy()
            for start in range(0, 12, 3):
                lower_sum = sum(lower[start:start + 3])
                upper_sum = sum(upper[start:start + 3])
                if lower_sum > scale or upper_sum < scale:
                    return 1
                for i in range(start, start + 3):
                    lower[i] = max(lower[i], scale - upper_sum + old_upper[i])
                    upper[i] = min(upper[i], scale - lower_sum + old_lower[i])
            # A common permutation of the three cells orders the first simplex.
            for i in range(2):
                lower[i] = max(lower[i], lower[i + 1])
                upper[i + 1] = min(upper[i + 1], upper[i])
            for i in range(3):
                for j in range(3):
                    indices = (i, 3 + j, 6 + i, 9 + j)
                    a, b, c, d = (lower[k] for k in indices)
                    budget = (30 if i == j else 10) * scale**2
                    first = budget - 33 * c * d
                    second = budget - 84 * a * b
                    if first < 84 * a * b:
                        return 1
                    for k, num, den in zip(indices, (first, first, second, second),
                                           (84 * b, 84 * a, 33 * d, 33 * c), strict=True):
                        if den:
                            upper[k] = min(upper[k], (num + den - 1) // den)
            if any(a > b for a, b in zip(lower, upper, strict=True)):
                return 1
            if lower == old_lower and upper == old_upper:
                break
        k = max(range(12), key=lambda i: upper[i] - lower[i])
        assert upper[k] - lower[k] >= 2, ("unresolved box", lower, upper)
        # Closed halves cover the real box, including its shared midpoint.
        mid = (upper[k] + lower[k]) // 2
        left = upper.copy()
        left[k] = mid
        right = lower.copy()
        right[k] = mid
        return 1 + visit(lower.copy(), left) + visit(right, upper.copy())

    return visit([0] * 12, [scale] * 12)


if __name__ == "__main__":
    print("excluded boxes visited", exclude_three_cells())
