"""Exact Pluecker/Schur certificate at Toeplitz bandwidth ratio 24/25."""

from collections import namedtuple
from fractions import Fraction
from itertools import accumulate


RECIPROCAL_SCALE = 10**10
TRANSFER_SCALE = 10**4
INITIAL_WEIGHT = 10**15
ORDER = 300_000
Grid = namedtuple("Grid", "size twice_min_depth difference_count sum_count peaks")


def ceil_ratio(numerator, denominator):
    return (numerator + denominator - 1) // denominator


def prefix(values):
    return list(accumulate(values, initial=0))


def sum_layers(reciprocal_weights, peaks, subtract):
    return (
        prefix(reciprocal_weights),
        prefix(x * (y - subtract) for x, y in zip(reciprocal_weights, peaks)),
    )


def difference_mass(weight_prefix, depth_prefix, depth, middle_start, middle_end, left, right):
    middle_left = max(left, middle_start)
    middle_right = min(right, middle_end)
    result = depth_prefix[right] - depth_prefix[left]
    if middle_left < middle_right:
        result += (
            depth * (weight_prefix[middle_right] - weight_prefix[middle_left])
            - (depth_prefix[middle_right] - depth_prefix[middle_left])
        )
    return result


def same_sum_mass(weight_prefix, depth_prefix, depth, difference, left, right):
    middle = min(right, max(left, difference))
    return (
        depth * (weight_prefix[middle] - weight_prefix[left])
        + depth_prefix[right]
        - depth_prefix[middle]
    )


def pure_schur_bound(grid, reciprocals, gap):
    sums = grid.sum_count
    twice_min_depth = grid.twice_min_depth
    central_intervals = [
        (
            max(gap, level - twice_min_depth - 1),
            min(sums - gap, 2 * grid.size - twice_min_depth - level + 1),
        )
        for level in grid.peaks
    ]
    weights = [0] * gap + [INITIAL_WEIGHT] * (sums - 2 * gap) + [0] * gap
    for _ in range(12):
        weighted = [a * w for a, w in zip(reciprocals[gap], weights)]
        prefix_w, prefix_t = sum_layers(weighted, grid.peaks, gap)
        update = [0] * sums
        for k in range(gap, sums - gap):
            left, right = central_intervals[k]
            update[k] = ceil_ratio(
                difference_mass(
                    prefix_w, prefix_t, grid.peaks[k] - gap, left, right, gap, sums - gap
                ),
                RECIPROCAL_SCALE,
            )
        lower = weights
        weights = update
    return max(
        Fraction(weights[k], lower[k]) for k in range(gap, sums - gap)
    )


def gap_profile(grid, reciprocals, pure_cap, stride):
    position = 0
    level = 0
    breaks = []
    while position < grid.difference_count:
        bound = pure_schur_bound(grid, reciprocals, position)
        cap = pure_cap * TRANSFER_SCALE / bound
        new_level = min(TRANSFER_SCALE, cap.numerator // cap.denominator)
        if new_level > level and position:
            breaks.append((position, new_level - level))
        level = max(level, new_level)
        assert level * bound <= pure_cap * TRANSFER_SCALE
        if level == TRANSFER_SCALE:
            break
        position += ceil_ratio(position + grid.twice_min_depth, stride)
    return level, breaks


def verify():
    size, min_depth = 300, 12
    pure_cap, mixed_bound = Fraction(74, 100), Fraction(199, 200)
    stride = 9
    twice_min_depth = 2 * min_depth
    differences = size - min_depth
    sums = 2 * differences
    peaks = [
        min(twice_min_depth + k + 1, 2 * size - twice_min_depth - k) for k in range(sums)
    ]
    grid = Grid(size, twice_min_depth, differences, sums, peaks)
    reciprocals = [
        [
            ceil_ratio(RECIPROCAL_SCALE, (twice_min_depth + k) ** 2 - (j + 1) ** 2)
            if j <= k < sums - j
            else 0
            for k in range(sums)
        ]
        for j in range(differences)
    ]
    final_transfer, breaks = gap_profile(grid, reciprocals, pure_cap, stride)
    assert len(breaks) == 13
    central_intervals = [
        (level - twice_min_depth - 1, 2 * size - twice_min_depth - level + 1)
        for level in peaks
    ]
    sum_intervals = [
        [(delta, max(0, k - 2 * q), min(sums, k + 2 * q + 1)) for q, delta in breaks]
        for k in range(sums)
    ]
    difference_intervals = [
        [
            (
                delta,
                max(0, j - 2 * q + 1),
                min(differences, j + 2 * q),
                max(0, min(differences, 2 * q - 1 - j)),
            )
            for q, delta in breaks
        ]
        for j in range(differences)
    ]
    denominator = RECIPROCAL_SCALE * TRANSFER_SCALE

    def upper_step(weights):
        weighted = [
            [a * w for a, w in zip(reciprocals[j], weights[j])]
            for j in range(differences)
        ]
        sum_prefix = []
        for k in range(sums):
            column = [weighted[j][k] for j in range(differences)]
            sum_prefix.append(
                (prefix(column), prefix(value * (peaks[k] - j) for j, value in enumerate(column)))
            )
        next_weights = []
        for j in range(differences):
            next_row = [0] * sums
            prefix_w_diff, prefix_t_diff = sum_layers(weighted[j], peaks, j)
            for k in range(j, sums - j):
                depth = peaks[k] - j
                middle_start, middle_end = central_intervals[k]
                diff_args = prefix_w_diff, prefix_t_diff, depth, middle_start, middle_end
                diff_num = (TRANSFER_SCALE - final_transfer) * difference_mass(
                    *diff_args, j, sums - j
                )
                diff_num += sum(
                    delta * difference_mass(*diff_args, low, high)
                    for delta, low, high in sum_intervals[k]
                )

                prefix_w_sum, prefix_t_sum = sum_prefix[k]
                same_sum_args = prefix_w_sum, prefix_t_sum, depth, j
                sum_num = 2 * final_transfer * same_sum_mass(*same_sum_args, 0, differences)
                sum_num -= sum(
                    delta * (
                        same_sum_mass(*same_sum_args, same_low, same_high)
                        + same_sum_mass(*same_sum_args, 0, opposite_high)
                    )
                    for delta, same_low, same_high, opposite_high in difference_intervals[j]
                )
                next_row[k] = ceil_ratio(diff_num, denominator) + ceil_ratio(sum_num, denominator)
            next_weights.append(next_row)
        return next_weights

    weights = [
        [0] * j + [INITIAL_WEIGHT] * (sums - 2 * j) + [0] * j for j in range(differences)
    ]
    for _ in range(9):
        weights = upper_step(weights)
    after = upper_step(weights)
    assert all(
        0 < weights[j][k]
        and mixed_bound.denominator * after[j][k] <= mixed_bound.numerator * weights[j][k]
        for j in range(differences)
        for k in range(j, sums - j)
    )
    lattice_factor = 1 + Fraction(2 * size, ORDER)
    assert lattice_factor * max(pure_cap, mixed_bound) < Fraction(997, 1000)
    print(f"Verified {differences * (differences + 1)} cells and {len(breaks)} gap thresholds.")
    print("The SOS multiplier is below 997/1000 for n >= 300000 and b/n <= 24/25.")


if __name__ == "__main__":
    verify()
