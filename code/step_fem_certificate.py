"""Exact rational tests for step-profile Toeplitz SOS obstructions.

Input JSON uses strings for rational endpoints and matrix entries. With
no arguments run two exact examples. With a filename, read "intervals"
and optionally "dual". Without a dual, output the exact wedge Gram data.
"""

import json
import sys
from fractions import Fraction
from itertools import combinations
from math import lcm
from pathlib import Path


def scaled_grams(intervals):
    """Return wedge pairs, metric diagonal, half-commutator, common scale."""
    cells = [tuple(Fraction(x) for x in interval) for interval in intervals]
    if len(cells) < 2 or any(not -1 <= a < b <= 1 for a, b in cells):
        raise ValueError("Use at least two intervals inside [-1,1] with positive length")
    if any(cells[k][1] > cells[k + 1][0] for k in range(len(cells) - 1)):
        raise ValueError("List disjoint intervals in increasing order")
    q = lcm(*(x.denominator for interval in cells for x in interval))
    cells = [(int(a*q), int(b*q)) for a, b in cells]
    masses = [2*q*(b-a) - b*abs(b) + a*abs(a) for a, b in cells]
    pairs = list(combinations(range(len(cells)), 2))
    metric = [12*masses[i]*masses[j] for i, j in pairs]
    active = [k for k, (i, j) in enumerate(pairs)
              if not (cells[i][0] >= 0 or cells[j][1] <= 0)]
    gram = [[0]*len(pairs) for _ in pairs]

    def product_length(i, j, x, y):
        lo_i, hi_i = cells[i]
        lo_j, hi_j = cells[j]
        return max(0, min(q, x-lo_i, y+hi_j) - max(0, x-hi_i, y+lo_j))

    def row(x):
        def value(k, y):
            i, j = pairs[k]
            return product_length(i, j, x, y) - product_length(j, i, x, y)
        return [[value(k, y) for k in active] for y in range(q+1)]

    left = row(0)
    for x in range(q):
        right = row(x+1)
        for y in range(q):
            for base, tip, end in ((left[y], right[y], right[y+1]),
                                   (left[y], left[y+1], right[y+1])):
                totals = [a+b+c for a, b, c in zip(base, tip, end)]
                for i, ki in enumerate(active):
                    for j in range(i+1):
                        gram[ki][active[j]] += (totals[i]*totals[j] + base[i]*base[j]
                                                + tip[i]*tip[j] + end[i]*end[j])
        left = right
    for i in range(len(pairs)):
        for j in range(i):
            gram[j][i] = gram[i][j]
    return pairs, metric, gram, 48*q**4


def is_psd(matrix):
    """Exact Schur elimination for symmetric matrices, including zero pivots."""
    m = [row.copy() for row in matrix]
    for i in range(len(m)):
        pivot = m[i][i]
        if pivot < 0:
            return False
        if not pivot:
            if any(m[i][j] for j in range(i+1, len(m))):
                return False
            continue
        for j in range(i+1, len(m)):
            for k in range(j, len(m)):
                m[j][k] -= m[i][j]*m[i][k]/pivot
    return True


def dual_margin(intervals, dual):
    pairs, metric, gram, scale = scaled_grams(intervals)
    m = len(pairs)
    b = [[Fraction(x) for x in line] for line in dual]
    if len(b) != m or any(len(row) != m for row in b):
        raise ValueError("Dual must be square on the lexicographic wedge pairs")
    if any(b[i][j] != b[j][i] for i in range(m) for j in range(i)):
        raise ValueError("Dual must be symmetric")
    if not is_psd(b):
        raise ValueError("Dual fails positive semidefiniteness")
    index = {pair: k for k, pair in enumerate(pairs)}
    for i, j, k, l in combinations(range(len(intervals)), 4):
        if (b[index[i,j]][index[k,l]] - b[index[i,k]][index[j,l]]
                + b[index[i,l]][index[j,k]]):
            raise ValueError("Dual fails a four-label Pluecker equation")
    energy = sum(b[i][j]*gram[i][j] for i in range(m) for j in range(m))
    norm = sum(b[i][i]*metric[i] for i in range(m))
    return (energy-norm)/scale


def examples():
    # A negative and a positive full half-interval. The kernel of the
    # commutator is 1-x-y, up to an overall orientation.
    cells = [("-1","0"), ("0","1")]
    _, d, c, scale = scaled_grams(cells)
    assert Fraction(c[0][0], scale) == Fraction(1, 12)
    assert Fraction(d[0], scale) == Fraction(1, 4)
    # A split partition represents the same two operators by summation.
    cells = [("-1","-1/3"), ("-1/3","0"), ("0","1/2"), ("1/2","1")]
    pairs, _, _, _ = scaled_grams(cells)
    v = [int(i < 2 <= j) for i, j in pairs]
    assert dual_margin(cells, [[u*w for w in v] for u in v]) == Fraction(-1, 6)
    print("Two exact Volterra and partition-refinement checks passed.")

    cells = [("-127/128", "-15/16"), ("-15/16", "-1/2"),
             ("1/2", "15/16"), ("15/16", "127/128")]
    _, d, c, _ = scaled_grams(cells)
    natural = [[Fraction(4, 5)*(d[i] if i == j else 0) - c[i][j]
                for j in range(len(d))] for i in range(len(d))]
    assert is_psd(natural)
    assert max(Fraction(c[i][i], d[i]) for i in range(len(d))) == Fraction(154, 243)
    print("Four corner profiles at 127/128: restricted multiplier in [154/243, 4/5].")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        examples()
    else:
        data = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"), parse_float=Fraction)
        if "dual" in data:
            margin = dual_margin(data["intervals"], data["dual"])
            print("Commutator energy minus wedge metric =", margin)
            print("Strict obstruction verified." if margin > 0 else "Strict test did not pass.")
        else:
            pairs, metric, gram, scale = scaled_grams(data["intervals"])
            print(json.dumps(dict(pairs=pairs, metric=metric, half_commutator=gram,
                                  common_denominator=scale)))
