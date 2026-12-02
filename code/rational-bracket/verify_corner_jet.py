"""Exact tests for the first angular Taylor block of the corner kernel."""

from fractions import Fraction


WEIGHTS = (
    1024, 608, 411, 301, 231, 184, 151, 126, 108, 93, 81, 71, 63,
    57, 51, 46, 42, 38, 35, 32, 30, 28, 26, 24, 22, 21, 20, 18,
    17, 16, 15, 15, 14, 13, 12, 12, 11, 11, 10, 10, 9, 9, 8,
    8, 8, 7, 7, 7, 7, 6, 6, 6,
)


def verify():
    w = WEIGHTS
    diagonal = sum(2*i*(i+1)*v*v for i, v in enumerate(w, 1))
    cumulative = sum(sum(w[k:])**2 for k in range(len(w)))
    assert len(w) == 52 and sum(w) == 4186
    assert diagonal-cumulative == -160853
    assert diagonal-cumulative + Fraction(sum(w)**2, 128) < 0
    cauchy_weight = sum(v * 2**(2*i-1) for i, v in enumerate(w, 1))
    assert cauchy_weight == 81341752562942977450748646413024
    assert cauchy_weight**2 < 2**213
    assert diagonal-cumulative + 2**17 == -29781
    # min(i,j) has inverse tridiagonal with final diagonal one.
    pivot = None
    for i in range(1, 53):
        pivot = 2 - Fraction(1, 2*i*(i+1)) - (1/pivot if pivot is not None else 0)
        assert pivot > 0
        if i < 52:
            assert pivot-1 > 0
        else:
            assert pivot-1 < 0
    assert (1024**2)*3 < 1875**2
    assert Fraction(4096, 7875) < Fraction(8124, 15379)
    assert (Fraction(414, 1000) + Fraction(3, 32)) / (
        1 - Fraction(414, 1000)*Fraction(3, 32)
    ) == Fraction(8124, 15379)
    print("First angular block: sizes 1 through 51 positive definite; size 52 indefinite.")
    print("Integer quadratic value -160853, weight one-norm 4186; entry tolerance 1/128.")
    print("Weighted Cauchy error < 131072, final quadratic value < -29781.")


if __name__ == "__main__":
    verify()
