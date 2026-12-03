"""Check the refinement identities directly on physical integer Toeplitz matrices."""

from fractions import Fraction
from itertools import combinations

import numpy as np


def gram_pair(n, b, k, profile, side=1):
    # Object arrays keep all matrix products in arbitrary-precision integers.
    N = n * k
    offset = np.subtract.outer(np.arange(N, dtype=object), np.arange(N, dtype=object))
    if profile == "step":
        cells = offset // k if side > 0 else (offset - 1) // k
        matrices = [(cells == i).astype(object) * 1 for i in range(-b, b)]
        denominator = N
    elif profile == "parity":
        matrices = [np.maximum(2 * k - abs(offset - i * k), 0) * ((offset - i) % 2 == 0)
                    for i in range(-b, b + 1)]
        denominator = 2 * N * k
    elif profile == "hat":
        matrices = [np.maximum(k - abs(offset - i * k), 0) for i in range(-b, b + 1)]
        denominator = N * k
    else:
        raise ValueError(f"Unknown profile {profile!r}")
    pairs = list(combinations(range(len(matrices)), 2))
    commutators = [matrices[i] @ matrices[j] - matrices[j] @ matrices[i] for i, j in pairs]
    inner = [[int((x * y).sum()) for y in matrices] for x in matrices]
    result = []
    for ix, (i, j) in enumerate(pairs):
        for iy, (u, v) in enumerate(pairs[:ix + 1]):
            c = int((commutators[ix] * commutators[iy]).sum())
            d = inner[i][u] * inner[j][v] - inner[i][v] * inner[j][u]
            result.append((Fraction(c, 2 * denominator**4), Fraction(d, denominator**4)))
    return result


def step_average(n, b, k):
    plus = gram_pair(n, b, k, "step")
    minus = gram_pair(n, b, k, "step", side=-1)
    return [((c + e) / 2, (d + f) / 2) for (c, d), (e, f) in zip(plus, minus)]


def interpolation_weights(orders, k):
    z = Fraction(1, k * k)
    nodes = [Fraction(1, t * t) for t in orders]
    weights = []
    for i, x in enumerate(nodes):
        w = Fraction(1)
        for j, y in enumerate(nodes):
            if i != j:
                w *= (z - y) / (x - y)
        weights.append(w)
    return weights


def check(n, b, name, evaluate, orders, held_out):
    snapshots = [evaluate(n, b, k) for k in orders]
    for k in held_out:
        weights = interpolation_weights(orders, k)
        direct = evaluate(n, b, k)
        for row, actual in enumerate(direct):
            for column in range(2):
                expected = sum(w * value[row][column] for w, value in zip(weights, snapshots))
                assert actual[column] == expected, (name, k, row, column)
    print(f"{name} at n={n}, b={b}: both Grams, {len(snapshots[0])} entries "
          f"each, exact at held-out refinement factors {held_out}.")


if __name__ == "__main__":
    for k in (1, 2, 4, 8):
        z = Fraction(1, k * k)
        energy = (Fraction(3179, 816480) + Fraction(211, 58320) * z
                  + Fraction(353, 116640) * z**2 + Fraction(41, 22680) * z**3)
        metric = (16 + 16 * z + 4 * z**2) / 729
        # Pair index (0, 2) is the second wedge. Its diagonal is triangular entry 2.
        assert gram_pair(3, 1, k, "hat")[2] == (energy, metric)
    check(5, 2, "Step profiles", step_average, (1, 2), (3, 5, 7, 9))
    check(5, 2, "Nodal profiles", lambda n, b, k: gram_pair(n, b, k, "hat"),
          (1, 2, 4, 8), (3, 5, 7, 9))
    check(5, 2, "Parity-preserving nodal profiles", lambda n, b, k: gram_pair(n, b, k, "parity"),
          (2, 4, 8, 16), (6, 10, 12))
