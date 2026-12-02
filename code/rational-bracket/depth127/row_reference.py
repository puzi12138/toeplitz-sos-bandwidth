"""Exact mixed Schur row for a depth-dependent Plücker transfer.

The return value is four times the unscaled numerator. Compare it with
lambda * (s*s - d*d) * z(s, d), for normalized Schur weight sqrt(p*q)*z.
"""

from bisect import bisect_right
from fractions import Fraction


# Positive rational weights at the five interior nodes. Symmetry and the
# moments of (t - 1/2)**2 and (t - 1/2)**4 give degree-five exactness.
_NODES = tuple(Fraction(i, 10) for i in (1, 3, 5, 7, 9))
_WEIGHTS = (275, 100, 402, 100, 275)


def _interpolate(x, y, mesh, weights):
    """Bilinear interpolation of z, indexed as weights[d_index][s_index]."""
    def cell(value, last):
        scaled = mesh * value
        index = min(last - 1, max(0, scaled.numerator // scaled.denominator))
        return index, scaled - index

    i, xi = cell(x, 2 * mesh)
    j, eta = cell(y, mesh)
    lower = (1 - xi) * weights[j][i] + xi * weights[j][i + 1]
    upper = (1 - xi) * weights[j + 1][i] + xi * weights[j + 1][i + 1]
    return (1 - eta) * lower + eta * upper


def _integrate(interior, begin, end, mesh, integrand):
    if end <= begin:
        return Fraction(0)
    begin_index = begin * mesh
    first = begin_index.numerator // begin_index.denominator + 1
    end_index = end * mesh
    last = -(-end_index.numerator // end_index.denominator)
    knots = sorted({begin, end, *(t for t in interior if begin < t < end),
                    *(Fraction(index, mesh) for index in range(first, last))})
    total = Fraction(0)
    for left, right in zip(knots, knots[1:]):
        width = right - left
        total += width * sum(weight * integrand(left + node * width)
                             for node, weight in zip(_NODES, _WEIGHTS))
    return total / 1152


def raw_row(s, d, c, breaks, cutoffs, power, mesh, weights):
    """Return the exact scaled mixed row integral at rational (s,d).

    p=(s+d)/2 and q=(s-d)/2 have c <= q <= p <= 1. The residual
    transfer is f(g,m)=min(1,(m/D(g))**power) at gap g and maximum m
    of the two starting depths. `breaks` gives interval starts, including
    zero. The paired `cutoffs` give D, with None representing f=0.
    With `power` in {1,2,3}, every integrand piece has degree at most five.

    Rectangular weight data covers 0<=s<=2 and 0<=d<=1, mesh subdivisions
    per unit. Node values may be supplied outside the physical depth
    triangle. The integration domain itself stays inside that triangle.
    """
    s, d, c = map(Fraction, (s, d, c))
    assert mesh >= 1 and power in (1, 2, 3)
    assert 0 <= c < 1 and 0 <= d <= min(s - 2 * c, 2 - s)
    assert len(breaks) == len(cutoffs) and breaks[0] == 0
    assert all(left < right for left, right in zip(breaks, breaks[1:]))
    assert all(cutoff is None or cutoff > 0 for cutoff in cutoffs)

    def residual(gap, depth):
        cutoff = cutoffs[bisect_right(breaks, gap) - 1]
        if cutoff is None:
            return 0
        return min(1, (depth / cutoff) ** power)

    fold = min(s, 2 - s)
    positive_cutoffs = [value for value in cutoffs if value is not None]

    difference_knots = [fold, 2 - fold, s]
    difference_knots.extend(s + 2 * sign * gap for gap in breaks for sign in (-1, 1))
    difference_knots.extend(2 * cutoff - d for cutoff in positive_cutoffs)

    def fixed_difference(t):
        length = min(fold, t, 2 - t) - d
        fraction = residual(abs(s - t) / 2, (min(s, t) + d) / 2)
        return length * fraction * _interpolate(t, d, mesh, weights)

    result = _integrate(difference_knots, d + 2 * c, 2 - d, mesh, fixed_difference)
    target_limit = min(s - 2 * c, 2 - s)

    for sign in (-1, 1):
        if sign == 1:
            sum_knots = [d, *(d + 2 * direction * gap for gap in breaks
                              for direction in (-1, 1))]
        else:
            sum_knots = [d, *(2 * gap - d for gap in breaks)]
        sum_knots.extend(sign * (2 * cutoff - s) for cutoff in positive_cutoffs)

        def fixed_sum(e):
            length = fold - max(d, e)
            fraction = residual(abs(d - sign * e) / 2, (s + sign * min(d, e)) / 2)
            return length * (1 - fraction) * _interpolate(s, e, mesh, weights)

        result += _integrate(sum_knots, Fraction(0), target_limit, mesh, fixed_sum)
    return result
