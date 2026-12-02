"""Exact collocation-to-Bernstein transform and the chamber triangulation."""

from fractions import Fraction
from math import factorial, gcd, lcm


def conversion(degree):
    """Return barycentric indices and a common positive multiple of the inverse."""
    indices = [(i, j, degree-i-j) for i in range(degree+1) for j in range(degree-i+1)]
    size = len(indices)
    matrix = []
    for row, x in enumerate(indices):
        basis = [
            Fraction(factorial(degree), factorial(a)*factorial(b)*factorial(c))
            * Fraction(x[0]**a*x[1]**b*x[2]**c, degree**degree)
            for a,b,c in indices
        ]
        matrix.append(basis + [Fraction(j == row) for j in range(size)])
    for k in range(size):
        pivot = next(i for i in range(k, size) if matrix[i][k])
        matrix[k], matrix[pivot] = matrix[pivot], matrix[k]
        factor = matrix[k][k]
        matrix[k] = [v / factor for v in matrix[k]]
        for i in range(size):
            if i != k and (entry := matrix[i][k]):
                matrix[i] = [u-entry*v for u,v in zip(matrix[i], matrix[k])]
    inverse = [row[size:] for row in matrix]
    multiplier = lcm(*(x.denominator for row in inverse for x in row))
    integer_rows = [[int(multiplier*x) for x in row] for row in inverse]
    assert all(sum(row) == multiplier for row in integer_rows)
    return indices, multiplier, integer_rows


def chamber_mesh(weight_mesh, minimum, gaps, depths):
    """All univariate break constants are integer multiples of 1/M."""
    constants = [Fraction(2)*minimum, *(2*g for g in gaps),
                 *(2*d for d in depths if d is not None)]
    return lcm(weight_mesh, *(v.denominator for v in constants))


def triangles(mesh, minimum):
    """Yield vertices (s,d) in units of 1/(2M), counterclockwise."""
    twice = 2*mesh
    lower_intercept = minimum*2*twice
    assert lower_intercept.denominator == 1
    for j in range(twice):
        for i in range(j + int(lower_intercept), 2*twice-j):
            a,b,c,d = (i,j),(i+1,j),(i+1,j+1),(i,j+1)
            for tri in (((a,b,c),(a,c,d)) if (i+j)%2==0 else ((a,b,d),(b,c,d))):
                if all(y + lower_intercept <= x <= 2*twice-y for x,y in tri):
                    yield tri


if __name__ == "__main__":
    p = 6
    labels, factor, matrix = conversion(p)
    print("Degree", p, "nodes", len(labels), "inverse scale", factor)
    for M, cutoff in [(16,Fraction(1,16)), (128,Fraction(1,128))]:
        assert sum(1 for _ in triangles(M, cutoff)) == 8*(M-M*cutoff)**2
    print("The checkerboard triangles have the total area of the physical domain.")
