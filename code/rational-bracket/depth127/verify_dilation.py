"""Check the rational endpoint from a previously verified Schur weight table."""

import argparse
from fractions import Fraction
import json
from pathlib import Path


def metric_bound(data):
    mesh = data["mesh"]
    c = Fraction(data["band"])
    weights = data["weights"]
    if mesh != 128 or c != Fraction(1, 128):
        raise ValueError("Expected the certificate grid with c = 1/128")
    if len(weights) != mesh + 1 or any(len(row) != 2 * mesh + 1 for row in weights):
        raise ValueError("Unexpected weight table dimensions")
    if any(type(value) is not int for row in weights for value in row):
        raise ValueError("Weight table entries must be integers")

    bound_numerator = 0
    cells = 0
    for j in range(mesh):
        for i in range(2 * mesh):
            # The rectangle meets the physical triangle iff its bottom edge does.
            left = max(i, j + 2)
            right = min(i + 1, 2 * mesh - j)
            if left > right:
                continue
            weight_bound = max(*weights[j][i:i+2], *weights[j+1][i:i+2])
            bound_numerator = max(bound_numerator, ((i+1)**2 - j*j) * weight_bound)
            cells += 1
    return c, cells, Fraction(bound_numerator, mesh**2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("weights", type=Path)
    args = parser.parse_args()
    data = json.loads(args.weights.read_text(encoding="utf-8-sig"))
    c, cells, metric = metric_bound(data)
    assert cells == 16511
    assert metric == Fraction(59844097137, 1024)

    # The residual lower bound comes from the full triangle verification.
    residual = Fraction(10420266960, 629145600)
    beta = max(Fraction(255, 256), Fraction(9999, 10000) - residual / metric)
    assert beta == Fraction(6382730215169747, 6383370361280000)

    a = 1 - c
    r = Fraction(99218827, 100000000)
    alpha = 1 - a / r
    assert 0 < alpha < min(c, Fraction(1, 4))
    cutoff = a * (a + beta * c) / (a*a + beta * (1 - a*a))
    bound = beta * (1 + alpha / (a * (c - alpha)))
    assert a < r < cutoff < 1 and bound < 1

    print(f"Metric bound on {cells} intersecting cells: {metric}")
    print(f"Common norm bound: {beta}")
    print(f"Endpoint cutoff: {cutoff}")
    print(f"Multiplier at {r} is at most {bound} < 1")
    print(f"Explicit interval width: {1-r}")

    normalized_slack = Fraction(2968061191, 160186779234560)
    normalized_cap = Fraction(9999, 10000) - normalized_slack
    assert normalized_cap > Fraction(255, 256)
    r = Fraction(99218841, 100000000)
    alpha = 1 - a / r
    assert 0 < alpha < min(c, Fraction(1, 4))
    bound = normalized_cap * (1 + alpha / (a * (c - alpha)))
    assert bound == Fraction(50456075830603144451127463, 50456086297339151153504000) < 1
    print(f"Coefficientwise dilation bound at {r}: {bound} < 1")
    print(f"Final interval width: {1-r}")


if __name__ == "__main__":
    main()
