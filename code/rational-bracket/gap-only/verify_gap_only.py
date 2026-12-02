"""Exact verification of a universal obstruction to gap-only transfers."""

import argparse
import gzip
import json
import math
from fractions import Fraction

import numpy as np


def read_certificate(path):
    with gzip.open(path, "rt", encoding="utf-8") as source:
        return json.load(source)


def pure_cap(weights, start, stride, upper, gap):
    if not weights:
        return Fraction(1)
    events = {}
    norm_times_six = 0
    end = upper - gap
    center = end // 2
    if end % 2:
        raise ValueError("Fold center must be on the doubled lattice")

    def add(lo, hi, weight):
        if lo < hi:
            events[lo] = events.get(lo, 0) + weight
            events[hi] = events.get(hi, 0) - weight

    for i, weight in enumerate(weights):
        lo = start + i * stride
        hi = lo + stride
        norm_times_six += weight**2 * (2*(hi**3 - lo**3) + 3*gap*(hi**2 - lo**2))
        add(lo, min(hi, center), weight)
        add(end-hi, end-max(lo, center), weight)
    energy_times_three = 0
    amount = 0
    height = 0
    coords = sorted(events, reverse=True)
    for hi, lo in zip(coords, coords[1:]):
        height -= events[hi]
        next_amount = amount + (hi-lo)*height
        energy_times_three += (hi-lo)*(amount**2+amount*next_amount+next_amount**2)
        amount = next_amount
    if energy_times_three == 0:
        return Fraction(1)
    return min(Fraction(1), Fraction(norm_times_six, 2*energy_times_three))


def verify(certificate, multiplier=Fraction(1)):
    if multiplier < 1:
        raise ValueError("The proposed multiplier must be at least one")
    minimum = Fraction(certificate["minimum"])
    raw_mixed = certificate["mixed"]
    size = len(raw_mixed)
    pure = certificate["pure"]
    if not (0 < minimum < 1 and size and all(len(row) == size for row in raw_mixed)
            and len(pure) == size):
        raise ValueError("Malformed witness")
    if (any(not isinstance(v, int) or v < 0 for row in raw_mixed for v in row)
            or any(len(row) != size-j-1 or any(not isinstance(v, int) or v < 0 for v in row)
                   for j, row in enumerate(pure))):
        raise ValueError("Expected nonnegative integer step weights on the stated grid")
    mesh = (1 - minimum) / size
    upper = 2 * math.lcm(mesh.denominator, minimum.denominator)
    base = int(upper * minimum)
    width = int(upper * mesh)
    squares = sum(v*v for row in raw_mixed for v in row)
    # In each nonnegative array sum, 2ab <= a^2+b^2 bounds the total product
    # weight by the sum of squared weights over the full grid.
    if squares == 0 or 4 * upper * squares >= 2**63:
        raise ValueError("Exact 64-bit sum bound exceeded")
    mixed = np.asarray(raw_mixed, dtype=np.int64)
    coords = base + width * np.arange(size+1, dtype=np.int64)
    score_without_scale = Fraction(0)
    for j in range(size):
        allowance = min(Fraction(1), multiplier * pure_cap(pure[j], base, width, upper, (j+1)*width))
        energies = [[0]*4 for _ in range(2)]
        for shift_r in (0, 1):
            for shift_s in (0, 1):
                end_r = size - j - shift_r
                end_s = size - j - shift_s
                if min(end_r, end_s) <= 0:
                    continue
                old = mixed[:end_r,:end_s] * mixed[j+shift_r:,j+shift_s:]
                received = mixed[:end_r,j+shift_s:] * mixed[j+shift_r:,:end_s]
                for endpoint in (0, 1):
                    degree = shift_r + shift_s + endpoint
                    gap = (j+endpoint)*width

                    def depth_corners(count, switch):
                        # At delta=0: switch 0 has the full cell, switch 1 the right edge.
                        # At delta=1: switch 0 has the left edge, switch 1 the full cell.
                        lo = coords[:count] + switch * (1-endpoint)*width
                        hi = coords[:count] + (1 - (1-switch)*endpoint)*width
                        return np.minimum(lo, upper-gap-lo), np.minimum(hi, upper-gap-hi)

                    ends_r = depth_corners(end_r, shift_r)
                    ends_s = depth_corners(end_s, shift_s)
                    corner_sum = sum(np.minimum.outer(left, right) for left in ends_r for right in ends_s)
                    energies[0][degree] += int(np.sum(corner_sum * old))
                    energies[1][degree] += int(np.sum(corner_sum * received))
        for degree, coefficient in enumerate((3, 1, 1, 3)):
            old, received = energies[0][degree], energies[1][degree]
            score_without_scale += coefficient * (old + allowance*min(0, received-old))
    masses = [int(hi)**2-int(lo)**2 for lo, hi in zip(coords, coords[1:])]
    norm_without_scale = sum(int(mixed[i,j])**2*masses[i]*masses[j]
                             for i in range(size) for j in range(size))
    ratio = score_without_scale * width**3 / (6*norm_without_scale)
    bound = (10_000*ratio.numerator)//ratio.denominator
    print(f"Universal lower bound on a norm-one mixed test at depth {minimum}: {bound}/10000.")
    if ratio <= multiplier:
        raise ArithmeticError("This witness gives no obstruction")
    print(f"The exact lower bound exceeds proposed multiplier {multiplier}.")
    return ratio

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", help="Path to a gzip-compressed JSON certificate")
    parser.add_argument("--multiplier", type=Fraction, default=Fraction(1),
                        help="Proposed Gram multiplier (default: 1)")
    args = parser.parse_args()
    verify(read_certificate(args.certificate), args.multiplier)
